library(DESeq2)
library(edgeR)
library(limma)
library(tidyverse)
library(rafalib)
library(pheatmap)
library(RColorBrewer)
library(clusterProfiler)
library(org.Mm.eg.db)
library(gridExtra)

# Parameters
EXP_NAME <- "PFF" # "A30P", "MPTP", "PFF"
HEIGHT_CUT <- 4     # 4, 2, 4
if (EXP_NAME == "MPTP") HEIGHT_CUT <- 2
WORK_DIR <- "./"
OUT_DIR  <- file.path(WORK_DIR, "results", "Figure2_time_series", "cluster", EXP_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Load temporal Genes
gene_file <- file.path(OUT_DIR, "overlap_gene.csv")
if (!file.exists(gene_file)) stop("Overlap gene list not found.")
gene_list <- read.csv(gene_file, stringsAsFactors = FALSE)
target_genes <- gene_list$x 

# Load data
meta_file <- file.path(WORK_DIR, "mouse_meta.csv")
meta <- read.csv(meta_file, row.names = 1)
rownames(meta) <- meta$Sample
counts_file <- file.path(WORK_DIR, "countsM", "allcounts.csv")
raw_data <- read.csv(counts_file, row.names = 1)
raw_data <- column_to_rownames(raw_data, var = 'Geneid')

raw_data <- raw_data[, rownames(meta)]
raw_data <- raw_data[, match(rownames(meta), colnames(raw_data))]

dge <- DGEList(counts = raw_data)
keep <- rowSums(cpm(dge) > 0) > round(ncol(raw_data) * 0.2)
counts_matrix <- raw_data[keep, ]
counts_matrix <- as.matrix(counts_matrix)

meta$Model <- factor(meta$Model)
meta$Group <- factor(meta$Group)
meta$Library_batch   <- factor(meta$Library_batch)
meta$Library_quality <- factor(meta$Library_quality)
meta$RIN    <- scale(as.numeric(meta$RIN))
meta$Hba_a1 <- scale(as.numeric(counts_matrix["ENSMUSG00000069919", ])) 
meta$mt_Co1 <- scale(as.numeric(counts_matrix["ENSMUSG00000064351", ]))

dds <- DESeqDataSetFromMatrix(countData = counts_matrix, colData = meta, design = ~ 1)
vst_data <- vst(dds, blind = TRUE)
vst_mat <- assay(vst_data)

design_bio <- model.matrix(~ Model + Age, data = meta)
mat_corrected <- removeBatchEffect(vst_mat,
                                   batch  = meta$Library_batch,
                                   batch2 = meta$Library_quality,
                                   covariates = model.matrix(~ Hba_a1 + RIN + mt_Co1, data = meta)[, -1],
                                   design = design_bio)

if (EXP_NAME == "A30P") {
  time_points <- c(3, 6, 9, 12)
  treat_prefix <- "A30P"; ctrl_prefix <- "WT"
} else if (EXP_NAME == "PFF") {
  time_points <- c(4, 5, 6, 7)
  treat_prefix <- "PFF"; ctrl_prefix <- "PBS_M"
} else if (EXP_NAME == "MPTP") {
  time_points <- c("1w", "2w", "3w", "4w")
  treat_prefix <- "MPTP"; ctrl_prefix <- "PBS"
}

logfc_df <- data.frame(row.names = rownames(mat_corrected))

for (tp in time_points) {
  grp_treat <- paste0(treat_prefix, "_", tp)
  grp_ctrl  <- paste0(ctrl_prefix, "_", tp)
  
  col_name <- paste0(treat_prefix, "_", tp) # e.g., A30P_3
  
  if (grp_treat %in% meta$Group && grp_ctrl %in% meta$Group) {
    # Extract samples
    samps_treat <- rownames(meta)[meta$Group == grp_treat]
    samps_ctrl  <- rownames(meta)[meta$Group == grp_ctrl]
    
    mean_treat <- rowMeans(mat_corrected[, samps_treat, drop=F])
    mean_ctrl  <- rowMeans(mat_corrected[, samps_ctrl, drop=F])
    logfc_df[[col_name]] <- mean_treat - mean_ctrl
  }
}

logfc_subset <- logfc_df[rownames(logfc_df) %in% target_genes, ]

scale_row_01 <- function(x) (x - min(x)) / (max(x) - min(x))
mat_scaled <- t(apply(as.matrix(logfc_subset), 1, scale_row_01))

dist_mat <- as.dist((1 - cor(t(mat_scaled))^3) / 2)
hc_tree <- hclust(dist_mat, method = "ward.D2")

groups <- cutree(hc_tree, k = NA, h = HEIGHT_CUT)
n_clusters <- length(unique(groups))

cluster_df <- data.frame(GeneID = names(groups), Cluster = groups)
write.csv(cluster_df, file.path(OUT_DIR, "gene_clusters.csv"), row.names = FALSE)

pdf(file.path(OUT_DIR, "cluster_dendrogram.pdf"), width = 6, height = 8)
plot(hc_tree, labels = FALSE, main = "Gene Clustering Dendrogram")
abline(h = HEIGHT_CUT, col = "red", lty = 2)
dev.off()

if (EXP_NAME == "MPTP") {
  num_times <- as.numeric(gsub("w", "", time_points)) 
} else {
  num_times <- as.numeric(time_points)
}

cluster_peak_order <- sapply(unique(groups), function(g) {
  cluster_genes <- names(groups)[groups == g]
  avg_profile <- colMeans(mat_scaled[cluster_genes, , drop=FALSE])
  which.max(avg_profile)
})

cluster_info <- data.frame(
  Cluster = unique(groups),
  PeakIdx = cluster_peak_order
)
cluster_info <- cluster_info[order(cluster_info$PeakIdx), ]
ordered_clusters <- cluster_info$Cluster

row_order <- order(match(groups, ordered_clusters)) 
mat_ordered <- mat_scaled[row_order, ]
groups_ordered <- groups[row_order]

ann_row <- data.frame(Cluster = factor(paste0("C", groups_ordered), 
                                       levels = paste0("C", ordered_clusters)))
rownames(ann_row) <- rownames(mat_ordered)

cl_colors <- brewer.pal(min(n_clusters, 8), "Set2")
if (n_clusters > 8) cl_colors <- colorRampPalette(cl_colors)(n_clusters)
names(cl_colors) <- levels(ann_row$Cluster)
ann_colors <- list(Cluster = cl_colors)

pdf(file.path(OUT_DIR, "cluster_heatmap.pdf"), width = 6, height = 8)
pheatmap(mat_ordered,
         cluster_rows = FALSE, cluster_cols = FALSE,
         annotation_row = ann_row, annotation_colors = ann_colors,
         show_rownames = FALSE,
         gaps_row = cumsum(table(groups_ordered)[as.character(ordered_clusters)]), # Logic fix
         col = colorRampPalette(c("navy", "white", "firebrick3"))(100),
         breaks = seq(0, 1, length.out = 101),
         main = paste(EXP_NAME, "Time Series Clusters")
)
dev.off()

pdf(file.path(OUT_DIR, "cluster_curves.pdf"), width = 12, height = 6)
par(mfrow = c(3, ceiling(n_clusters/3)), mar = c(3, 3, 2, 1))

x_vals <- num_times
x_dense <- seq(min(x_vals), max(x_vals), length.out = 50)

for (cl in ordered_clusters) {
  cl_genes <- names(groups)[groups == cl]
  sub_mat <- mat_scaled[cl_genes, , drop=FALSE]
  
  mean_profile <- colMeans(sub_mat)
  smooth_fit <- spline(x_vals, mean_profile, xout = x_dense)
  y_smooth <- smooth_fit$y
  plot(x_vals, mean_profile, type = "n", ylim = c(0, 1.1), 
       xlab = "Time", ylab = "Scaled LogFC", main = paste0("Cluster ", cl))

  polygon(c(x_dense, rev(x_dense)), c(y_smooth, rep(0, length(y_smooth))),
          col = adjustcolor(cl_colors[which(ordered_clusters == cl)], alpha.f = 0.3), border = NA)
  
  lines(x_dense, y_smooth, col = cl_colors[which(ordered_clusters == cl)], lwd = 2)
  points(x_vals, mean_profile, pch = 19, col = "black")
}
dev.off()

# Functional Enrichment
background_genes <- rownames(counts_matrix)
run_enrichment <- function(genes, universe) {
  # GO BP
  ego <- enrichGO(gene = genes, universe = universe, OrgDb = org.Mm.eg.db,
                  keyType = "ENSEMBL", ont = "BP", pAdjustMethod = "BH", 
                  pvalueCutoff = 1, qvalueCutoff = 1)
  
  # KEGG 
  tryCatch({
    ids_gene <- bitr(genes, fromType="ENSEMBL", toType="ENTREZID", OrgDb=org.Mm.eg.db)
    ids_univ <- bitr(universe, fromType="ENSEMBL", toType="ENTREZID", OrgDb=org.Mm.eg.db)
    
    ekegg <- enrichKEGG(gene = ids_gene$ENTREZID, universe = ids_univ$ENTREZID,
                        organism = "mmu", pvalueCutoff = 1)
    
    list(GO = ego, KEGG = ekegg)
  }, error = function(e) {
    message("Error in KEGG mapping: ", e$message)
    list(GO = ego, KEGG = NULL)
  })
}

res_enrich <- list()
for (cl in ordered_clusters) {
  cl_genes <- names(groups)[groups == cl]
  res_enrich[[paste0("C", cl)]] <- run_enrichment(cl_genes, background_genes)
}

saveRDS(res_enrich, file.path(OUT_DIR, "enrichment_results.rds"))

plot_top_terms <- function(enrich_obj, title, color_fill) {
  if (is.null(enrich_obj) || nrow(enrich_obj) == 0) return(NULL)
  
  df <- as.data.frame(enrich_obj) %>%
    arrange(pvalue) %>%
    head(10) %>%
    mutate(Description = factor(Description, levels = rev(Description)))
  
  ggplot(df, aes(x = -log10(pvalue), y = Description)) +
    geom_bar(stat = "identity", fill = color_fill, width = 0.7) +
    labs(title = title, x = "-log10(pvalue)", y = NULL) +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 8))
}

pdf(file.path(OUT_DIR, "enrichment_plots.pdf"), width = 10, height = 4)
for (cl_name in names(res_enrich)) {
  # GO
  p1 <- plot_top_terms(res_enrich[[cl_name]]$GO, paste(cl_name, "GO:BP"), "steelblue")
  # KEGG
  p2 <- plot_top_terms(res_enrich[[cl_name]]$KEGG, paste(cl_name, "KEGG"), "firebrick")
  
  if (!is.null(p1) || !is.null(p2)) {
    grid.arrange(grobs = list(p1, p2)[!sapply(list(p1, p2), is.null)], 
                 ncol = 2, top = paste("Cluster", cl_name))
  }
}
dev.off()