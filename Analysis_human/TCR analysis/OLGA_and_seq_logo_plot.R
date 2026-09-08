library(immunarch)
library(tidyverse)
library(scales)
library(ggrepel)
library(Biostrings)
library(msa)
library(ggseqlogo)
library(patchwork)

# Parameters
Locus      <- "TRB"
Target_Sex <- "Male"
Min_Age    <- 50
work_dir     <- "./"
data_dir     <- file.path(work_dir, "airr_for_immunarch")
results_dir <- file.path(work_dir, "result", "GLIPH2_analysis",
                         "TRB_Male_Gliph_default_ref", "AMP_PD_HC_PD_global")
olga_model_path <- "./olga/defaults_models/human_T_beta/model_params.txt"

dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# Prepare Data for OLGA
immdata_path <- file.path(data_dir, paste0(Locus, "_immdata.rds"))
immdata <- readRDS(immdata_path)

meta <- read.table(file.path(data_dir, "metadata.txt"), sep = '\t', header = TRUE)

meta <- meta %>%
  filter(sex == Target_Sex,
         sample_age >= Min_Age) %>%
  mutate(case = DIAGNOSIS)

sampnames <- names(immdata$data)
clonedf_list <- lapply(sampnames, function(isamp) {
  sampdata <- immdata$data[[isamp]]
  total_counts <- sum(sampdata$Clones)
  data.frame(
    CDR3b = sampdata$CDR3.aa,
    TRBV = sampdata$V.name,
    TRBJ = sampdata$J.name,
    CDR3a = NA,
    patient = isamp,
    counts = sampdata$Clones,
    freq = sampdata$Clones / total_counts,
    stringsAsFactors = FALSE
  )
})
clonedf <- bind_rows(clonedf_list)
all_seq <- clonedf %>% filter(patient %in% meta$Sample)

# Load GLIPH2 Results
cat("Loading GLIPH2 results...\n")
cluster_mem <- read_tsv(file.path(results_dir, "cluster_member_details.txt"), show_col_types = FALSE)
loc_motif   <- read_tsv(file.path(results_dir, "convergence_groups.txt"), show_col_types = FALSE)

sig_motifs <- loc_motif %>%
  filter(fisher.score < 0.05, 
         vgene.score < 0.05, 
         cdr3.length.score < 0.05,
         cluster_size >= 3)

loc_patient <- cluster_mem %>%
  filter(tag %in% sig_motifs$tag) %>%
  mutate(study = case_when(
    grepl("^(iPD_PP-|iPD_PD-)", patient) ~ "PD",
    grepl("^(HC_PD-|HC_PP-)", patient)   ~ "HC",
    TRUE ~ NA_character_
  )) %>%
  mutate(clean_patient = gsub("iPD_|HC_", "", patient))

all_seq_unique <- all_seq %>% 
  distinct(CDR3b, patient, counts, TRBV, TRBJ, freq)

cluster_mem_updated <- loc_patient %>%
  left_join(all_seq_unique, 
            by = c("CDR3b" = "CDR3b", "clean_patient" = "patient", "counts" = "counts"),
            suffix = c("", "_new")) %>%
  mutate(
    TRBV = coalesce(TRBV_new, TRBV),
    TRBJ = coalesce(TRBJ_new, TRBJ)
  ) %>%
  select(-TRBV_new, -TRBJ_new)

if (file.exists(olga_model_path)) {
  model_par  <- read.table(olga_model_path, sep = ';', skip = 1, nrows = 107)
  model_genes <- gsub("%", "", model_par$V1)
  
  cluster_mem_valid <- cluster_mem_updated %>%
    filter(TRBV %in% model_genes, TRBJ %in% model_genes)
  
  cat(paste("Removed", nrow(cluster_mem_updated) - nrow(cluster_mem_valid), 
            "sequences with incompatible V/J genes.\n"))
} else {
  warning("OLGA model file not found. Skipping V/J verification.")
  cluster_mem_valid <- cluster_mem_updated
}

# Export for OLGA Input
olga_input_file <- file.path(results_dir, "OLGA_sig_motif_seq_input.tsv")
write.table(cluster_mem_valid[, c("CDR3b", "TRBV", "TRBJ", "counts")], 
            file = olga_input_file, 
            row.names = FALSE, col.names = FALSE, sep = '\t', quote = FALSE)

write.csv(cluster_mem_valid, file = file.path(results_dir, "OLGA_ref.csv"))


# Run OLGA (shell Command) 
# olga-compute_pgen -i [input_file] --humanTRB -o [output_file] --v_in 1 --j_in 2

olga_out_file <- file.path(results_dir, "OLGA_out_pgen.tsv")

if (!file.exists(olga_out_file)) {
  stop("OLGA output file not found. Please run olga-compute_pgen first.")
}

# PGen Scores
olga_res <- read.table(olga_out_file, header = FALSE)
res_merged <- bind_cols(cluster_mem_valid, pgen = olga_res$V2)

pgen_stats <- res_merged %>%
  group_by(tag) %>%
  summarise(
    mean_pgen = mean(pgen, na.rm = TRUE),
    median_freq = median(freq, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  inner_join(sig_motifs, by = "tag") %>%
  mutate(logpgen = -log10(mean_pgen))

enrich_res <- read.csv(file.path(results_dir, "enrich_tag_fisher_pvalue.csv"))
pd_tags <- enrich_res %>% filter(pvalue < 0.05, PD_in > HC_in) %>% pull(tag)
hc_tags <- enrich_res %>% filter(pvalue < 0.05, !tag %in% pd_tags) %>% pull(tag)

pgen_stats <- pgen_stats %>%
  mutate(Group = case_when(
    tag %in% pd_tags ~ "PD",
    tag %in% hc_tags ~ "HC",
    TRUE ~ "Other"
  ))

p_scatter <- ggplot(pgen_stats, aes(x = median_freq, y = logpgen, size = cluster_size)) +
  geom_point(shape = 1, stroke = 0.8, color = "gray60", alpha = 0.4) +
  geom_point(data = subset(pgen_stats, Group %in% c("HC", "PD")),
             aes(fill = Group, color = Group),
             shape = 21, stroke = 0.8, alpha = 0.8) +
  geom_text_repel(data = subset(pgen_stats, Group %in% c("HC", "PD")),
                  aes(label = tag, color = Group),
                  size = 3, box.padding = 0.5, point.padding = 0.5,
                  show.legend = FALSE, max.overlaps = 30) +
  scale_fill_manual(values = c("HC" = "#1f77b4", "PD" = "#d62728")) +
  scale_color_manual(values = c("HC" = "#1f77b4", "PD" = "#d62728")) +
  scale_x_log10(labels = scientific) + 
  theme_classic(base_size = 14) +
  labs(
    x = "Median Cluster Frequency",
    y = expression(-log[10]("Cluster pGen Score")),
    size = "Cluster Size"
  )

ggsave(filename = file.path(results_dir, "OLGA_pgen_scatter.pdf"), 
       plot = p_scatter, width = 6, height = 4.5)

# Motif Logos
target_motifs <- c("NHYG", "DSHT", "ALMN", "NEDT", "G%GQET")

target_motifs <- intersect(target_motifs, loc_motif$tag)

plot_list <- list()
for (m_tag in target_motifs) {
  seqs_str <- loc_motif %>% filter(tag == m_tag) %>% pull(members)
  seqs_vec <- unlist(strsplit(seqs_str, " "))
  
  aa_seqs <- Biostrings::AAStringSet(seqs_vec)
  aln <- msa(aa_seqs, method = "ClustalOmega", type = "protein")

  aln_char <- as.character(aln)

  p <- ggseqlogo(aln_char, method = "bits") +
    theme_bw(base_size = 8) +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
      axis.title.x = element_blank(),
      panel.grid = element_blank(),
      axis.line = element_line(color = "black")
    ) +
    labs(y = "Bits", title = m_tag)
  
  plot_list[[m_tag]] <- p
}

if (length(plot_list) > 0) {
  combined_plot <- wrap_plots(plot_list, ncol = 2)
  ggsave(filename = file.path(results_dir, "PD_Motif_LOGO.pdf"), 
         plot = combined_plot, width = 8, height = 10)
}
