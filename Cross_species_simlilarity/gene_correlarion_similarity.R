library(dplyr)
library(tidyverse)
library(ggplot2)
library(scico)
library(ComplexHeatmap)
library(circlize) 

human_base_dir <- "./human_deg" 
mouse_base_dir <- "./Figure2_time_series_analysis/deg/" 
ortholog_file <- "./Ensembl_othologue_one2one.txt"
pd_gene_file  <- "./PD_related_human_gene.rds"   # KEGG PD pathway genes

output_pdf <- "./results/expression_similarity/Correlation_heatmap.pdf"
human_cohorts <- c("SNCA", "PDBP", "PPMI")
mouse_models  <- c("PFF", "A30P", "MPTP")
cell_groups   <- c("Naive", "ICFR-main", "ICFR-fine")


load_human_deg <- function(study, cell_type, base_dir) {
  path <- switch(
    study,
    "PDBP" = file.path(base_dir, 'PDBP', cell_type, 'Male_celltype_sampleage_deseq2_hc_IPD_full.tsv'),
    "PPMI" = file.path(base_dir, 'PPMI', cell_type, 'Male_celltype_sampleage_deseq2_hc_IPD_full.tsv'),
    "SNCA" = file.path(base_dir, 'SNCA', cell_type, 'Male_celltype_sampleage_deseq2_hc_IPD_full.tsv')
  )
  
  if (is.null(path) || !file.exists(path)) {
    stop("File path not found for study: ", study, " and cell_type: ", cell_type)
  }
  
  df <- read.table(path, sep = '\t', header = TRUE)
  df$gene_id <- gsub("\\..*$", '', df$gene_id)
  return(df)
}

get_mouse_deg_path <- function(model, cell_type, base_dir) {
  relative_path <- switch(
    model,
    "PFF"  = file.path(model, cell_type, 'PFF_7_vs_PBS_M_7.deg'),
    "A30P" = file.path(model, cell_type, 'A30P_12_vs_WT_12.deg'),
    "MPTP" = file.path(model, cell_type, 'MPTP_4w_vs_PBS_4w.deg')
  )
  return(file.path(base_dir, relative_path))
}

orthologs <- read.table(ortholog_file, sep = '\t', header = TRUE) %>%
  filter(Human.homology.type == "ortholog_one2one")

pd_gene_list <- readRDS(pd_gene_file)
pd_kegg_genes <- pd_gene_list[[1]][[2]]
pd_kegg_orthologs_ensembl <- orthologs$Human.gene.stable.ID[orthologs$Human.gene.name %in% pd_kegg_genes]

combinations <- expand.grid(
  human_group = human_cohorts,
  mouse_group = mouse_models,
  group       = cell_groups,
  stringsAsFactors = FALSE
)

results_list <- list()

for (i in 1:nrow(combinations)) {
  human_study <- combinations$human_group[i]
  mouse_model <- combinations$mouse_group[i]
  cell_type   <- combinations$group[i]

  hdeg <- load_human_deg(human_study, cell_type, human_base_dir)
  
  mouse_filepath <- get_mouse_deg_path(mouse_model, cell_type, mouse_base_dir)
  if (!file.exists(mouse_filepath)) {
    warning("Skipping combination, mouse file not found: ", mouse_filepath)
    next
  }
  mdeg <- read.table(mouse_filepath, sep = '\t', header = TRUE) %>%
    rownames_to_column(var = "Gene.stable.ID")
  
  # Merge Data based on Orthologs
  mdeg_human_ortho <- merge(mdeg, orthologs, by = "Gene.stable.ID")

  logfc_merged <- merge(
    mdeg_human_ortho[, c("Human.gene.stable.ID", "log2FoldChange")],
    hdeg[, c("gene_id", "log2FoldChange")],
    by.x = "Human.gene.stable.ID", by.y = "gene_id"
  )
  colnames(logfc_merged)[2:3] <- c("mouse_log2FC", "human_log2FC")

  df_filtered <- logfc_merged %>%
    filter(Human.gene.stable.ID %in% pd_kegg_orthologs_ensembl)
  
  # Apply specific log2FC range filters to optimianze single correlation plot
  # if (human_study == "SNCA") {
  #   df_filtered <- df_filtered %>%
  #     filter(between(mouse_log2FC, -2, 2), between(human_log2FC, -2.5, 2.5))
  # } else {
  #   df_filtered <- df_filtered %>%
  #     filter(between(mouse_log2FC, -2, 2), between(human_log2FC, -0.1, 0.1))
  # }
  

  if (nrow(df_filtered) < 3) {
    cor_res <- list(estimate = NA, p.value = NA)
  } else {
    cor_res <- cor.test(df_filtered$mouse_log2FC, df_filtered$human_log2FC, method = "spearman")
  }

  results_list[[i]] <- data.frame(
    human_group = human_study,
    mouse_group = mouse_model,
    group       = cell_type,
    cor_r       = cor_res$estimate,
    cor_p       = cor_res$p.value
  )
}

all_results <- dplyr::bind_rows(results_list)

all_results <- all_results %>%
  mutate(mouse_group_full = paste0(mouse_group, "_", group))

cor_matrix <- all_results %>%
  select(human_group, mouse_group_full, cor_r) %>%
  pivot_wider(names_from = mouse_group_full, values_from = cor_r) %>%
  column_to_rownames("human_group") %>%
  as.matrix()

p_matrix <- all_results %>%
  select(human_group, mouse_group_full, cor_p) %>%
  pivot_wider(names_from = mouse_group_full, values_from = cor_p) %>%
  column_to_rownames("human_group") %>%
  as.matrix()

sig_matrix <- case_when(
  p_matrix <= 0.001 ~ "***",
  p_matrix <= 0.01  ~ "**",
  p_matrix <= 0.05  ~ "*",
  TRUE              ~ ""
)
dim(sig_matrix) <- dim(p_matrix)
dimnames(sig_matrix) <- dimnames(p_matrix)

col_order <- c(
  "PFF_Naive", "PFF_ICFR-main", "PFF_ICFR-fine",
  "A30P_Naive", "A30P_ICFR-main", "A30P_ICFR-fine",
  "MPTP_Naive", "MPTP_ICFR-main", "MPTP_ICFR-fine"
)

# Ensure matrices are in the correct order
cor_matrix <- cor_matrix[, col_order]
sig_matrix <- sig_matrix[, col_order]

row_split_labels <- ifelse(rownames(cor_matrix) == "SNCA", "SNCA", "iPD")
col_split_labels <- factor(sapply(strsplit(colnames(cor_matrix), "_"), `[`, 1), levels = mouse_models)

dir.create(dirname(output_pdf), recursive = TRUE, showWarnings = FALSE)

cell_width <- unit(8, "mm")
cell_height <- unit(8, "mm")
heatmap_width <- cell_width * ncol(cor_matrix)
heatmap_height <- cell_height * nrow(cor_matrix)
color_fun <- colorRamp2(seq(-1, 1, length.out = 11), rev(scico(11, palette = 'roma')))

ht <- Heatmap(
  cor_matrix,
  name = "Spearman's ρ",
  col = color_fun,
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(sig_matrix[i, j], x, y, gp = gpar(fontsize = 10))
  },
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_order = col_order, 
  row_split = row_split_labels,
  column_split = col_split_labels,
  show_column_names = TRUE,
  show_row_names = TRUE,
  column_title_gp = gpar(fontsize = 10, fontface = "bold"),
  row_title_gp = gpar(fontsize = 10, fontface = "bold"),
  heatmap_legend_param = list(title = "Correlation (ρ)"),
  width = heatmap_width,
  height = heatmap_height
)

pdf(file = output_pdf, width = 6, height = 4)
draw(ht)
dev.off()