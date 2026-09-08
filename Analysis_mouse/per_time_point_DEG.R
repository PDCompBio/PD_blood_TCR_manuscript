library(tidyverse)
library(DESeq2)
library(edgeR)
library(rtracklayer)
library(RColorBrewer)
library(pheatmap)
library(BiocParallel)

# Input file paths
metadata_file   <- "./mouse_meta.csv" 
counts_file     <- "./allcounts.csv"  
gtf_file        <- "./Mus_musculus.GRCm39.107.gtf"   
ortholog_file   <- "./orthologs.txt"  
base_output_dir <- "./Figure2_time_series_analysis/deg/"
num_cores <- 4  
experiments_to_run <- c("PFF", "MPTP", "A30P") 
analysis_types     <- c("Naive", "ICFR-main", "ICFR-fine")

# Define contrasts 
contrasts_list <- list(
  A30P = c("A30P_3", "WT_3",
           "A30P_6", "WT_6",
           "A30P_9", "WT_9",
           "A30P_12", "WT_12"),
  MPTP = c("MPTP_1w", "PBS_1w",
           "MPTP_2w", "PBS_1w",
           "MPTP_3w", "PBS_3w",
           "MPTP_4w", "PBS_4w",
           "MPTP_5w", "PBS_5w"),
  PFF = c("PFF_4", "PBS_M_4",
          "PFF_5", "PBS_M_5",
          "PFF_6", "PBS_M_6",
          "PFF_7", "PBS_M_7",
          "PFF_8", "PBS_M_8",
          "PFF_9", "PBS_M_9")
)

register(MulticoreParam(num_cores))
meta <- read.csv(metadata_file)
rownames(meta) <- meta$Sample
raw_counts <- read.csv(counts_file, row.names = 1) %>%
  column_to_rownames(var = 'Geneid')

pheno_samples <- rownames(meta)
raw_counts <- raw_counts[, colnames(raw_counts) %in% pheno_samples]
raw_counts <- raw_counts[, match(pheno_samples, colnames(raw_counts))]

model_group <- factor(meta$Experiment, levels = c('PFF', 'A30P', 'MPTP'))
keep_by_expr <- edgeR::filterByExpr(raw_counts, group = model_group, min.prop = 0.1, min.count = 2)
raw_counts <- raw_counts[keep_by_expr, ]

gtf_data <- as.data.frame(rtracklayer::import(gtf_file)) %>%
  filter(type == "gene", gene_id %in% rownames(raw_counts)) %>%
  select(gene_id, gene_biotype)

# Define gene biotypes to exclude
# excluded_biotypes <- c(grep('pseudogene', unique(gtf_data$gene_biotype), value = TRUE),
#                        "Mt_rRNA", "Mt_tRNA", "rRNA", "TEC")
# genes_to_keep_biotype <- gtf_data$gene_id[!gtf_data$gene_biotype %in% excluded_biotypes]
# raw_counts <- raw_counts[rownames(raw_counts) %in% genes_to_keep_biotype, ]

# meet human data
orthologs <- read.table(ortholog_file, header = TRUE, sep = '\t')
genes_with_orthologs <- rownames(raw_counts) %in% orthologs$Gene.stable.ID
raw_counts <- raw_counts[genes_with_orthologs, ]
raw_counts <- raw_counts[order(rownames(raw_counts)), ]

# pca
dds_pca <- DESeqDataSetFromMatrix(countData = raw_counts, colData = meta, design = ~ 1)
vst_data <- vst(dds_pca, blind = TRUE)
pca_result <- prcomp(t(assay(vst_data)))
pca_data <- as.data.frame(pca_result$x)
pca_data$Group <- meta$Experiment[match(rownames(pca_data), rownames(meta))]

percent_var <- round(100 * (pca_result$sdev^2) / sum(pca_result$sdev^2), 1)

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) +
  labs(
    title = "PCA of VST-transformed Data by Experiment",
    x = paste0("PC1 (", percent_var[1], "% variance)"),
    y = paste0("PC2 (", percent_var[2], "% variance)")
  ) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5), legend.title = element_blank())

pca_output_dir <- file.path(base_output_dir, "QC")
dir.create(pca_output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(pca_output_dir, "PCA_by_experiment.pdf"), pca_plot, width = 7, height = 5)

# Run DESeq2 
run_deseq_analysis <- function(exp, analysis_type) {
  output_dir <- file.path(base_output_dir, exp, analysis_type)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  sub_meta <- meta[meta$Experiment == exp, ]
  sub_counts <- raw_counts[, rownames(sub_meta)]

  sub_meta$RIN <- scale(sub_meta$RIN)
  sub_meta$"Hba_a1" <- scale(as.numeric(sub_counts["ENSMUSG00000069919", ]))
  sub_meta$"mt_Co1" <- scale(as.numeric(sub_counts["ENSMUSG00000064351", ]))

  for (col in c("Experiment", "Age", "Library_quality", "Library_batch","Group", "Model")) {
    if (col %in% colnames(sub_meta)) {
      sub_meta[[col]] <- factor(sub_meta[[col]])
    }
  }
  
  base_design <- "~ Library_quality + RIN + Library_batch + Hba_a1 + mt_Co1"
  
  design_formula_str <- switch(
    analysis_type,
    "Naive" = paste(base_design, "+ Group"),
    "ICFR-main" = paste(base_design, "+ Myeloid.Cells + Lymphocytes + Group"),
    "ICFR-fine" = paste(base_design, "+ Granulocytes + Monocyte.Macrophage + Dendritic.Cells + B.Cells + T.Cells + NK.Cells + Group")
  )

  design_formula <- as.formula(design_formula_str)

  dds <- DESeqDataSetFromMatrix(countData = sub_counts,
                                colData = sub_meta,
                                design = design_formula)
  dds <- dds[rowVars(counts(dds)) > 0, ]
  dds <- DESeq(dds, parallel = TRUE)
  
  dds_output_path <- file.path(output_dir, paste0("dds_object_", exp, ".rds"))
  saveRDS(dds, file = dds_output_path)
  
  # save res
  contrasts <- contrasts_list[[exp]]
  
  for (i in seq(1, length(contrasts), by = 2)) {
    contrast_case <- contrasts[i]
    contrast_control <- contrasts[i+1]
    
    res <- results(dds, contrast = c("Group", contrast_case, contrast_control))
    
    output_filename <- file.path(output_dir, paste0(contrast_case, '_vs_', contrast_control, '.deg.tsv'))
    write.table(as.data.frame(res), file = output_filename, quote = FALSE, sep = '\t', row.names = TRUE)
  }
}

for (exp in experiments_to_run) {
  for (atype in analysis_types) {
    run_deseq_analysis(exp, atype)
  }
}