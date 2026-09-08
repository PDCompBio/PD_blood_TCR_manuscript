library(maSigPro)
library(edgeR)
library(tidyverse)

# Parameters
exp_name <- "PFF" # A30P, MPTP
target_treatment <- c("A30P", "MPTP", "PFF")
specific_genes <- c(Hba_a1 = "ENSMUSG00000069919", mt_Co1 = "ENSMUSG00000064351")
work_dir <- "./"
data_dir <- file.path(work_dir, "data") # Assumed structure
out_dir  <- file.path(work_dir, "results", "Figure2_time_series", "cluster", exp_name)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load data
meta_file <- file.path(work_dir, "mouse_meta.csv") 
meta <- read.csv(meta_file, row.names = 1)
meta$Model <- ifelse(meta$Model %in% target_treatment, "Treatment", "Control")
rownames(meta) <- meta$Sample
counts_file <- file.path(work_dir, "countsM", "allcounts.csv")
raw_data <- read.csv(counts_file, row.names = 1)
raw_data <- column_to_rownames(raw_data, var = 'Geneid')

raw_data <- raw_data[, rownames(meta)]

dge <- DGEList(counts = raw_data)
keep <- rowSums(cpm(dge) > 0) >= round(ncol(raw_data) * 0.2)
dge <- dge[keep, , keep.lib.sizes = FALSE]

dge <- calcNormFactors(dge, method = "TMM")
counts_norm <- cpm(dge, log = FALSE, prior.count = 2)
if (specific_genes["Hba_a1"] %in% rownames(counts_norm)) {
  meta$Hba_a1 <- scale(as.numeric(counts_norm[specific_genes["Hba_a1"], ]))
} else {
  warning("Hba_a1 gene not found in counts. Setting to 0.")
  meta$Hba_a1 <- 0
}

if (specific_genes["mt_Co1"] %in% rownames(counts_norm)) {
  meta$mt_Co1 <- scale(as.numeric(counts_norm[specific_genes["mt_Co1"], ]))
} else {
  warning("mt_Co1 gene not found in counts. Setting to 0.")
  meta$mt_Co1 <- 0
}

maSigPro_wrapper <- function(norm_counts, meta_df, output_path) {
  norm_counts <- norm_counts[, rownames(meta_df)]
  meta_df$Time <- as.numeric(meta_df$Age - min(meta_df$Age))
  meta_df$rpe <- as.numeric(as.factor(meta_df$Group))
  design_df <- data.frame(
    Time = meta_df$Time,
    Replicate = meta_df$rpe,
    Treatment = ifelse(meta_df$Model == "Treatment", 1, 0),
    Control   = ifelse(meta_df$Model == "Control", 1, 0),
    Library_quality = as.numeric(as.factor(meta_df$Library_quality)),
    Library_batch   = as.numeric(as.factor(meta_df$Library_batch)),
    RIN             = as.numeric(scale(meta_df$RIN)),
    Hba_a1          = as.numeric(meta_df$Hba_a1),
    mt_Co1          = as.numeric(meta_df$mt_Co1),
    row.names = rownames(meta_df)
  )
  
  d <- make.design.matrix(design_df, degree = 2, group.cols = c(3, 4))
  fit_p <- p.vector(norm_counts, d, counts = FALSE, Q = 0.05, MT.adjust = "BH")
  fit_t <- T.fit(fit_p, alfa = 0.05)
  res_sigs <- get.siggenes(fit_t, rsq = 0, vars = "groups")
  saveRDS(res_sigs, file.path(output_path, "maSigPro_resdata.rds"))
  if ("ControlvsTreatment" %in% names(res_sigs$sig.genes)) {
    de_table <- res_sigs$sig.genes$ControlvsTreatment$sig.pvalues
  } else {
    de_table <- res_sigs$sig.genes[[1]]$sig.pvalues
  }
  de_table_sig <- subset(de_table, `p-value` < 0.05)

  influential_genes <- colnames(fit_t$influ.info)
  de_table_clean <- subset(de_table_sig, !rownames(de_table_sig) %in% influential_genes)
  
  return(de_table_clean)
}

final_res <- maSigPro_wrapper(counts_norm, meta, out_dir)

out_txt <- file.path(out_dir, "maSigPro_res.txt")
write.table(final_res, file = out_txt, sep = "\t", quote = FALSE)