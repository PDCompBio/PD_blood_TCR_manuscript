library(turboGliph)
library(immunarch)
library(scales)
library(tidyverse)

# Parameters
Locus <- "TRB"
target_sex <- "Male"
min_age <- 50
n_cores <- 60  
work_dir <- "./"  # Set project root
data_dir <- file.path(work_dir, "immunarch_result", Locus)
out_root <- file.path(work_dir, "results", "GLIPH2_analysis")

out_sub_dir <- file.path(out_root, paste0(Locus, "_", target_sex, "_Gliph_default_ref"))
dir.create(out_sub_dir, recursive = TRUE, showWarnings = FALSE)

meta_path <- file.path(work_dir, "airr_for_immunarch", "metadata.txt")
meta <- read.table(meta_path, sep = '\t', header = TRUE)

meta$case <- meta$DIAGNOSIS
meta <- meta %>% 
  filter(sex == target_sex) %>%
  filter(sample_age >= min_age)

# Load Sequence
pd_file <- file.path(data_dir, "Gliph_gene_family", "all_sample_PD.csv")
hc_file <- file.path(data_dir, "Gliph_gene_family", "all_sample_HC.csv")

PD.sample <- read.csv(pd_file, check.names = FALSE, row.names = 1)
HC.sample <- read.csv(hc_file, check.names = FALSE, row.names = 1)

PD.sample <- PD.sample[PD.sample$patient %in% meta$Sample, ]
HC.sample <- HC.sample[HC.sample$patient %in% meta$Sample, ]

total_seqs <- rbind(PD.sample, HC.sample)

gliph_out_dir <- file.path(out_sub_dir, "AMP_PD_HC_PD_global")
dir.create(gliph_out_dir, showWarnings = FALSE, recursive = TRUE)
res_global <- turboGliph::gliph2(
  cdr3_sequences = total_seqs,
  accept_sequences_with_C_F_start_end = FALSE,
  sim_depth = 10000,
  refdb_beta = "gliph_reference", 
  result_folder = gliph_out_dir,
  n_cores = n_cores
)

message("Analysis complete. Results saved to: ", gliph_out_dir)