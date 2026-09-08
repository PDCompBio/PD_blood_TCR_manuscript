library(dplyr)
library(ggplot2)
library(tidyverse)
library(DESeq2)
library(edgeR)
library(BiocParallel)

counts_file     <- "releases_2023_v4release_1027_rnaseq-WB-RWTS_subread_feature-counts_matrix.featureCounts.tsv"
snca_meta_file  <- "./human_deg/SNCA_sample_meta.csv"
ppmi_meta_file  <- "./human_deg/PPMI_sample_meta.csv"
base_output_dir <- "./results/human_deg/SNCA/"

num_cores <- 4 
gender_to_analyze <- "Male"
age_term_to_use   <- "sample_age"
cell_type_config <- list(
  c("Naive", ""), 
  c("ICFR-main", "Myeloid.Cells + Lymphocytes"),
  c("ICFR-fine", "Granulocytes + Monocyte.Macrophage + Dendritic.Cells + B.Cells + T.Cells + NK.Cells")
)
register(MulticoreParam(num_cores))

counts <- read.table(counts_file, sep = "\t", header = TRUE, check.names = FALSE, row.names = 1)

snca_meta <- read.csv(snca_meta_file, row.names = 1)
colnames(snca_meta)[11] <- "DIAGNOSIS"
snca_cases <- snca_meta %>% filter(DESCRP_CAT == "SNCA+", DIAGNOSIS == "PD")

ppmi_meta <- read.csv(ppmi_meta_file, row.names = 1)
ppmi_controls <- ppmi_meta %>% filter(DIAGNOSIS == "HC")

final_sample_meta <- rbind(snca_cases, ppmi_controls)

final_sample_meta$DIAGNOSIS <- if_else(final_sample_meta$DIAGNOSIS == 'HC', 'Control', 'IPD')

final_sample_meta <- final_sample_meta %>% filter(sex == gender_to_analyze)

build_design_formula <- function(age_term, cell_covariates) {
  design_parts <- c("0", "PCT_USABLE_BASES", "RIN_Value", age_term)
  if (nzchar(cell_covariates)) {
    design_parts <- c(design_parts, cell_covariates)
  }

  design_parts <- c(design_parts, "DIAGNOSIS")
  
  formula_str <- paste("~", paste(design_parts, collapse = " + "))
  return(as.formula(formula_str))
}

run_deseq_analysis <- function(counts_subset, meta_subset, design_formula, output_prefix) {
  disease_group <- factor(meta_subset$DIAGNOSIS, levels = c("Control", "IPD"))
  genes_to_keep <- filterByExpr(counts_subset, group = disease_group, min.count = 20)
  counts_subset <- counts_subset[genes_to_keep, ]
  
  meta_subset$DIAGNOSIS    <- factor(meta_subset$DIAGNOSIS, levels = c("Control", "IPD"))
  meta_subset$Plate        <- factor(meta_subset$Plate)
  meta_subset$agebin       <- factor(meta_subset$agebin)
  meta_subset$sample_age   <- scale(meta_subset$sample_age)
  meta_subset$RIN_Value    <- scale(meta_subset$RIN_Value)

  dds <- DESeqDataSetFromMatrix(countData = counts_subset, colData = meta_subset, design = design_formula)
  dds <- DESeq(dds, parallel = TRUE)
  saveRDS(dds, file = paste0(output_prefix, "ddsMat.rds"))

  res <- results(dds, contrast = c("DIAGNOSIS", "IPD", "Control")) %>%
    as.data.frame() %>%
    mutate(expression = case_when(
      log2FoldChange > 0.1 & padj < 0.05 ~ "up",
      log2FoldChange < -0.1 & padj < 0.05 ~ "down",
      .default = "no-sig"
    )) %>%
    rownames_to_column(var = 'gene_id')
  
  write.table(res, paste0(output_prefix, 'deseq2_IPD_vs_Control_full.tsv'), sep = '\t', row.names = FALSE)
  
  volcano_plot <- ggplot(res, aes(log2FoldChange, -log10(pvalue))) +
    geom_point(aes(color = expression), size = 1.0) +
    geom_vline(xintercept = c(-0.1, 0.1), lty = "dashed", col = "grey50") +
    scale_color_manual(values = c("up" = "#E64B35", "down" = "#3C5488", "no-sig" = "grey")) +
    labs(x = expression("log"[2]*" Fold Change"), y = expression("-log"[10]*" P-value")) +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5))
  
  ggsave(filename = paste0(output_prefix, 'deseq2_IPD_vs_Control_volcano.pdf'), plot = volcano_plot)
}

for (cell_info in cell_type_config) {
  cell_analysis_name <- cell_info[1]
  cell_covariate_str <- cell_info[2]
  use_cell_correction <- nzchar(cell_covariate_str)

  output_subdir <- file.path(base_output_dir, cell_analysis_name)
  dir.create(output_subdir, recursive = TRUE, showWarnings = FALSE)
  
  file_prefix_parts <- c(
    paste0(gender_to_analyze, "_"),
    ifelse(use_cell_correction, "celltype_", ""),
    ifelse(age_term_to_use == 'sample_age', "sampleage_", "agebin_")
  )
  output_file_prefix <- file.path(output_subdir, paste(file_prefix_parts, collapse=""))

  meta_subset <- final_sample_meta
  counts_subset <- counts[, colnames(counts) %in% meta_subset$sample_id]
  counts_subset <- counts_subset[, match(meta_subset$sample_id, colnames(counts_subset))]

  design_formula <- build_design_formula(
    age_term = age_term_to_use,
    cell_covariates = cell_covariate_str
  )
  
  run_deseq_analysis(
    counts_subset = counts_subset,
    meta_subset = meta_subset,
    design_formula = design_formula,
    output_prefix = output_file_prefix
  )
}