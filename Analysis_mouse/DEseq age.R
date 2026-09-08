library(DESeq2)
library(edgeR)
library(tidyverse)
library(BiocParallel)

# Analysis Parameters
EXP_NAME <- "PFF" # "A30P", "MPTP", "PFF"
N_CORES  <- 10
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

cpm_vals <- edgeR::cpm(raw_data)
keep_idx <- rowSums(cpm_vals > 0) > round(ncol(raw_data) * 0.2)
counts_filtered <- raw_data[keep_idx, ]

# Covariates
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

design_data <- data.frame(
  row.names       = rownames(meta),
  Model           = factor(meta$Model),
  Age             = as.numeric(meta$Age), 
  Library_quality = factor(meta$Library_quality),
  Library_batch   = factor(meta$Library_batch),
  RIN             = scale(as.numeric(meta$RIN)),
  Hba_a1          = meta$Hba_a1,
  mt_Co1          = meta$mt_Co1
)

full_design    <- ~ Library_quality + Library_batch + RIN + Hba_a1 + mt_Co1 + Age + Model + Age:Model
reduced_design <- ~ Library_quality + Library_batch + RIN + Hba_a1 + mt_Co1 + Age

dds <- DESeqDataSetFromMatrix(
  countData = as.matrix(counts_filtered),
  colData   = design_data,
  design    = full_design
)
 
dds <- DESeq(dds, test = "LRT", reduced = reduced_design, parallel = TRUE)
res_lrt <- results(dds)

res_df <- as.data.frame(res_lrt) %>%
  rownames_to_column("gene_id") %>%
  arrange(padj)

save_path <- file.path(OUT_DIR, "DEseq2Age_res.rds")
saveRDS(res_df, save_path)