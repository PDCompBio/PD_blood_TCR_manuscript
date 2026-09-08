# logFC is used to calculate the pathway enrichment for each sample by gsea
# gsea runs in the command-line version
library(dplyr)
library(DESeq2)
library(edgeR)
library(limma)
library(BiocParallel)

counts_file     <- "./releases_2023_v4release_1027_rnaseq-WB-RWTS_subread_feature-counts_matrix.featureCounts.tsv"
metadata_file   <- "./human_deg/PPMI/PPMI_sample_meta.csv"
base_output_dir <- "./results/human_deg/PPMI/persample_logfc/"
num_cores       <- 36
genders_to_analyze <- c("Male")
age_term_to_use    <- "sample_age"

cell_type_config <- list(
  c("Naive", ""),
  c("ICFR-main", "Myeloid.Cells + Lymphocytes"),
  c("ICFR-fine", "Granulocytes + Monocyte.Macrophage + Dendritic.Cells + B.Cells + T.Cells + NK.Cells")
)

register(MulticoreParam(num_cores))

counts <- read.table(counts_file, sep = "\t", header = TRUE, check.names = FALSE, row.names = 1)
meta   <- read.csv(metadata_file, row.names = 1) %>%
  mutate(DIAGNOSIS = if_else(DIAGNOSIS == 'HC', 'Control', 'IPD'))

build_design_formula <- function(age_term, cell_covariates, use_sex) {
  design_parts <- c("0", "PCT_USABLE_BASES", "Plate", "RIN_Value")
  if (use_sex) design_parts <- c(design_parts, "sex")
  design_parts <- c(design_parts, age_term)
  if (nzchar(cell_covariates)) design_parts <- c(design_parts, cell_covariates)
  design_parts <- c(design_parts, "DIAGNOSIS")
  formula_str <- paste("~", paste(design_parts, collapse = " + "))
  return(as.formula(formula_str))
}

calculate_and_save_logfc <- function(counts_subset, meta_subset, design_formula, output_prefix, full_output_dir) {
  disease_group <- factor(meta_subset$DIAGNOSIS, levels = c("Control", "IPD"))
  genes_to_keep <- filterByExpr(counts_subset, group = disease_group)
  counts_subset <- counts_subset[genes_to_keep, ]
  
  meta_subset <- meta_subset %>%
    mutate(
      sex = factor(sex),
      DIAGNOSIS = factor(DIAGNOSIS, levels = c("Control", "IPD")),
      Plate = factor(Plate),
      agebin = factor(agebin),
      sample_age = scale(sample_age),
      RIN_Value = scale(RIN_Value)
    )
  
  dds <- DESeqDataSetFromMatrix(countData = counts_subset, colData = meta_subset, design = design_formula)
  vsd <- vst(dds, blind = FALSE)
  
  formula_vars <- all.vars(design_formula)
  covariate_names <- setdiff(formula_vars, "DIAGNOSIS")
  covariate_matrix <- data.matrix(as.data.frame(colData(vsd))[, covariate_names, drop = FALSE])
  main_effect_mm <- model.matrix(~DIAGNOSIS, colData(vsd))
  
  corrected_vst_matrix <- limma::removeBatchEffect(
    x = assay(vsd),
    covariates = covariate_matrix,
    design = main_effect_mm
  )
  
  control_samples <- meta_subset$sample_id[meta_subset$DIAGNOSIS == 'Control']
  ipd_samples     <- meta_subset$sample_id[meta_subset$DIAGNOSIS == 'IPD']
  
  mean_vst_control <- rowMeans(corrected_vst_matrix[, control_samples, drop = FALSE])
  mean_vst_ipd     <- rowMeans(corrected_vst_matrix[, ipd_samples, drop = FALSE])
  
  logfc_ipd     <- sweep(corrected_vst_matrix[, ipd_samples, drop = FALSE], 1, mean_vst_control, "-")
  logfc_control <- sweep(corrected_vst_matrix[, control_samples, drop = FALSE], 1, mean_vst_ipd, "-")
  
  all_logfc <- cbind(logfc_ipd, logfc_control)

  pd_dir <- file.path(full_output_dir, "PD_logfc")
  all_dir <- file.path(full_output_dir, "all_logfc")
  dir.create(pd_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(all_dir, showWarnings = FALSE, recursive = TRUE)
  
  csv_basename <- paste0(basename(output_prefix), "persample_logfc.csv")
  write.csv(all_logfc, file.path(all_dir, csv_basename))
  write.csv(logfc_ipd, file.path(pd_dir, csv_basename))
}

analysis_combinations <- expand.grid(
  gender_group = genders_to_analyze,
  age_type = age_term_to_use,
  stringsAsFactors = FALSE
)

for (cell_info in cell_type_config) {
  cell_analysis_name <- cell_info[1]
  cell_covariate_str <- cell_info[2]
  
  for (i in 1:nrow(analysis_combinations)) {
    current_gender <- analysis_combinations$gender_group[[i]]
    current_age_type <- analysis_combinations$age_type[i]
    
    output_subdir <- file.path(base_output_dir, cell_analysis_name)
    dir.create(output_subdir, recursive = TRUE, showWarnings = FALSE)
    
    use_cell_correction <- nzchar(cell_covariate_str)
    file_prefix_parts <- c(
      paste(current_gender, collapse = "&"), "_", 
      ifelse(use_cell_correction, "celltype_", ""),
      ifelse(current_age_type == 'sample_age', "sampleage_", "agebin_")
    )
    output_file_prefix <- file.path(output_subdir, paste(file_prefix_parts, collapse=""))
    
    meta_subset <- meta %>% filter(sex %in% current_gender)
    counts_subset <- counts[, colnames(counts) %in% meta_subset$sample_id, drop = FALSE]
    counts_subset <- counts_subset[, match(meta_subset$sample_id, colnames(counts_subset))]
    
    design_formula <- build_design_formula(
      age_term = current_age_type,
      cell_covariates = cell_covariate_str,
      use_sex = (length(current_gender) > 1)
    )
    
    calculate_and_save_logfc(
      counts_subset = counts_subset,
      meta_subset = meta_subset,
      design_formula = design_formula,
      output_prefix = output_file_prefix,
      full_output_dir = base_output_dir
    )
  }
}