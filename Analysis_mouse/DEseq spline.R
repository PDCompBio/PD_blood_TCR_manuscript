library(splines)
library(DESeq2)
library(edgeR)
library(tidyverse)
library(BiocParallel)

# Parameters
EXP_NAME <- "PFF_M" # A30P, MPTP
N_CORES  <- 10
SPLINE_DF <- 3
MARKER_GENES <- c(Hba_a1 = "ENSMUSG00000069919", mt_Co1 = "ENSMUSG00000064351")
register(MulticoreParam(N_CORES))
WORK_DIR <- "./"
OUT_DIR  <- file.path(WORK_DIR, "results", "Figure2_time_series", "cluster", EXP_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Load data
meta_file <- file.path(WORK_DIR, "mouse_meta.csv") 
meta <- read.csv(meta_file, row.names = 1)
rownames(meta) <- meta$Sample
counts_file <- file.path(WORK_DIR, "countsM", "allcounts.csv")
raw_data <- read.csv(counts_file, row.names = 1)

raw_data <- column_to_rownames(raw_data, var = 'Geneid')
raw_data <- raw_data[, rownames(meta)]
raw_data <- raw_data[, match(rownames(meta), colnames(raw_data))]

counts_cpm <- edgeR::cpm(raw_data)
keep_idx <- rowSums(counts_cpm > 0) > round(ncol(raw_data) * 0.2)
counts_filtered <- raw_data[keep_idx, ]
counts_matrix <- as.matrix(counts_filtered)

if (MARKER_GENES["Hba_a1"] %in% rownames(counts_norm)) {
  meta$Hba_a1 <- scale(as.numeric(counts_norm[MARKER_GENES["Hba_a1"], ]))
} else {
  warning("Hba_a1 gene not found in counts. Setting to 0.")
  meta$Hba_a1 <- 0
}

if (MARKER_GENES["mt_Co1"] %in% rownames(counts_norm)) {
  meta$mt_Co1 <- scale(as.numeric(counts_norm[MARKER_GENES["mt_Co1"], ]))
} else {
  warning("mt_Co1 gene not found in counts. Setting to 0.")
  meta$mt_Co1 <- 0
}

covar_df <- data.frame(
  row.names       = rownames(meta),
  Model           = factor(meta$Model),
  Library_batch   = factor(meta$Library_batch),
  Library_quality = factor(meta$Library_quality),
  RIN             = scale(as.numeric(meta$RIN)),
  Hba_a1          = meta$Hba_a1,
  mt_Co1          = meta$mt_Co1
)

spline_basis <- ns(meta$Age, df = SPLINE_DF)
colnames(spline_basis) <- paste0("spline", 1:SPLINE_DF)
df_design <- cbind(covar_df, spline_basis)

covariates_formula <- "Library_quality + Library_batch + RIN + Hba_a1 + mt_Co1"

spline_terms <- paste(colnames(spline_basis), collapse = " + ")

reduced_formula <- as.formula(paste("~", covariates_formula, "+", spline_terms))
full_formula <- as.formula(paste("~", covariates_formula, "+", spline_terms, "+ Model +", 
                                 paste(paste0("Model:", colnames(spline_basis)), collapse = " + ")))

dds <- DESeqDataSetFromMatrix(
  countData = counts_matrix,
  colData = df_design,
  design = full_formula
)

dds <- DESeq(dds, test = "LRT", reduced = reduced_formula, parallel = TRUE)
conv_mask <- mcols(dds)$betaConv
if (sum(!conv_mask) > 0) {
  warning(paste(sum(!conv_mask), "genes ignored due to non-convergence."))
}

res <- results(dds)
res_df <- as.data.frame(res) %>%
  rownames_to_column("gene_id") %>%
  filter(padj < 0.05) %>% 
  filter(gene_id %in% rownames(dds)[conv_mask]) %>% # 
  arrange(pvalue)

save_path <- file.path(OUT_DIR, "DEseq2spline_res.rds")
saveRDS(res_df, save_path)