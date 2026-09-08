library(clusterProfiler)
library(ggplot2)
library(rstatix)
library(ggpubr)
library(enrichplot)
library(dplyr)
library(rtracklayer)

branch          <- "SNCA" # MPTP
gtf_file        <- "./GRCh38p12/gencode.v29.annotation.gtf"
input_dir       <- "./" 
output_dir      <- paste0("./results/", branch, "/")
top_n_genes     <- 200
num_folds       <- 5

gtf <- rtracklayer::import(gtf_file) %>%
  as.data.frame() %>%
  filter(type == 'gene')

features_list <- lapply(0:(num_folds - 1), function(fold) {
  read.csv(file.path(input_dir, branch, paste0("test_fold_", fold, "_all_rna_importance.csv")), row.names = 1)
})

common_features <- Reduce(intersect, lapply(features_list, colnames))
features_list   <- lapply(features_list, function(x) x[, common_features])

fold_mean_abs_mat <- do.call(cbind, lapply(features_list, function(x) colMeans(abs(x), na.rm = TRUE)))

feature_importance <- data.frame(
  feature = rownames(fold_mean_abs_mat),
  mean_importance = apply(fold_mean_abs_mat, 1, mean, na.rm = TRUE)
)

# Annotate genes
feature_importance_annotated <- merge(
  feature_importance, 
  gtf[, c("gene_id", "gene_name", "gene_type")],
  by.x = "feature", by.y = "gene_id"
) %>%
  arrange(desc(mean_importance))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(feature_importance_annotated, file.path(output_dir, "5_fold_feature_importance_mean.csv"), row.names = FALSE)

# Select top N protein-coding genes
top_genes <- feature_importance_annotated %>%
  filter(gene_type == "protein_coding") %>%
  head(top_n_genes)

entrez_ids <- bitr(top_genes$gene_name, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

# enrich 
go_results <- enrichGO(
  gene = top_genes$gene_name,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  qvalueCutoff = 1
)@result

kegg_results <- enrichKEGG(
  gene = entrez_ids,
  organism = 'hsa',
  pvalueCutoff = 1
)@result

write.csv(go_results, file.path(output_dir, paste0("GO_top", top_n_genes, "_mean.csv")), row.names = FALSE)
write.csv(kegg_results, file.path(output_dir, paste0("KEGG_top", top_n_genes, "_mean.csv")), row.names = FALSE)

# plot
kegg_top10 <- kegg_results %>%
  as.data.frame() %>%
  arrange(pvalue) %>%
  head(10) %>%
  mutate(Description = factor(Description, levels = rev(Description)))

kegg_plot <- ggplot(kegg_top10, aes(x = -log10(pvalue), y = Description)) +
  geom_segment(aes(x = 0, xend = -log10(pvalue), y = Description, yend = Description),
               color = "grey85", linewidth = 1.1) +
  geom_point(aes(size = Count, color = -log10(pvalue)), alpha = 0.9) +
  geom_text(aes(label = Count), color = "black", hjust = -0.5, size = 3) +
  scale_color_gradient(low = "#E5C1AE", high = "#A54123") +
  scale_size_continuous(range = c(4, 10)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_classic2(base_size = 12) +
  labs(
    x = expression(-log[10](p-value)),
    y = NULL,
    size = "Gene Count",
    color = expression(-log[10](p-value)),
    title = paste("Top 10 KEGG Pathways for", branch)
  ) +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(
  filename = file.path(output_dir, paste0("KEGG_top", top_n_genes, "_mean.pdf")),
  plot = kegg_plot,
  width = 7,
  height = 5
)