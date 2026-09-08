library(dplyr)
library(ggplot2)
library(tidyverse)
library(DESeq2)
library(edgeR)
library(BiocParallel)

counts_file   <- "./releases_2023_v4release_1027_rnaseq-WB-RWTS_subread_feature-counts_matrix.featureCounts.tsv"
metadata_file <- "./human_deg/PPMI_sample_meta.csv"
base_output_dir <- "./results/human_deg/PPMI/"
num_cores <- 4 

genders_to_analyze <- c("Male")
cell_correction_to_run <- c(TRUE)  
age_term_to_use <- c("sample_age")

cell_type_config <- list(
  c("Naive", ""), # No cell type correction
  c("ICFR-main", "Myeloid.Cells + Lymphocytes"),
  c("ICFR-fine", "Granulocytes + Monocyte.Macrophage + Dendritic.Cells + B.Cells + T.Cells + NK.Cells")
)

register(MulticoreParam(num_cores))

counts <- read.table(counts_file, sep = "\t", header = TRUE, check.names = FALSE, row.names = 1)
sample_meta <- read.csv(metadata_file, row.names = 1)
colnames(sample_meta)[11] <- "DIAGNOSIS"
sample_meta$DIAGNOSIS <- if_else(sample_meta$DIAGNOSIS == 'HC', 'Control', 'IPD')

build_design_formula <- function(use_sex, age_term, cell_covariates) {
  design_parts <- c("0", "PCT_USABLE_BASES", "RIN_Value")

  design_parts <- c(design_parts, age_term)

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

  meta_subset$sex          <- factor(meta_subset$sex)
  meta_subset$DIAGNOSIS    <- factor(meta_subset$DIAGNOSIS, levels = c("Control", "IPD"))
  meta_subset$Plate        <- factor(meta_subset$Plate)
  meta_subset$agebin       <- factor(meta_subset$agebin)
  meta_subset$sample_age   <- scale(meta_subset$sample_age)
  meta_subset$RIN_Value    <- scale(meta_subset$RIN_Value)

  dds <- DESeqDataSetFromMatrix(
    countData = counts_subset, 
    colData = meta_subset, 
    design = design_formula
  )
  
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
    geom_vline(xintercept = c(-0.1, 0.1), lty = 4, col = "black", lwd = 0.4) +
    scale_color_manual(values = c("up" = "red", "down" = "steelblue", "no-sig" = "grey")) +
    labs(x = expression("log"[2]*" Fold Change"), y = expression("-log"[10]*" P-value")) +
    theme_bw() +
    theme(
      panel.border = element_blank(),
      panel.grid = element_blank(),
      axis.line = element_line(colour = "black"),
      plot.title = element_text(hjust = 0.5)
    )
  
  ggsave(filename = paste0(output_prefix, 'deseq2_IPD_vs_Control_volcano.pdf'), plot = volcano_plot)
}

analysis_combinations <- expand.grid(
  gender_group = genders_to_analyze, 
  use_cell_correction = cell_correction_to_run, 
  age_type = age_term_to_use,
  stringsAsFactors = FALSE
)

for (cell_info in cell_type_config) {
  cell_analysis_name <- cell_info[1]
  cell_covariate_str <- cell_info[2]

  is_naive_analysis <- (cell_analysis_name == "Naive")

  for (i in 1:nrow(analysis_combinations)) {

    current_gender <- analysis_combinations$gender_group[[i]]
    current_age_type <- analysis_combinations$age_type[i]
    output_subdir <- file.path(base_output_dir, cell_analysis_name)
    dir.create(output_subdir, recursive = TRUE, showWarnings = FALSE)
    
    gender_prefix <- ifelse(length(current_gender) > 1, "mix_gender_", paste0(current_gender, "_"))
    cell_prefix <- ifelse(nzchar(cell_covariate_str), "celltype_", "")
    age_prefix <- ifelse(current_age_type == 'sample_age', "sampleage_", "agebin_")
    
    output_file_prefix <- file.path(output_subdir, paste0(gender_prefix, cell_prefix, age_prefix))

    meta_subset <- sample_meta %>% filter(sex %in% current_gender)

    counts_subset <- counts[, colnames(counts) %in% meta_subset$sample_id]
    counts_subset <- counts_subset[, match(meta_subset$sample_id, colnames(counts_subset))]

    design_formula <- build_design_formula(
      use_sex = (length(current_gender) > 1),
      age_term = current_age_type,
      cell_covariates = cell_covariate_str
    )
    
    run_deseq_analysis(
      counts_subset = counts_subset,
      meta_subset = meta_subset,
      design_formula = design_formula,
      output_prefix = output_file_prefix
    )
  }
}