library(tidyverse)
library(circlize)
library(ggrepel)
library(scales)

# Parameters
Locus      <- "TRB"
Target_Sex <- "Male"
Min_Age    <- 50
work_dir   <- "./"
results_dir <- file.path(work_dir, "result", "GLIPH2_analysis",
                         "TRB_Male_Gliph_default_ref", "AMP_PD_HC_PD_global")

meta_filter <- read.csv(file.path(work_dir, "sample_diff", "meta_for_MIL.csv"), row.names = 1)
meta <- read.table(file.path(work_dir, "airr_for_immunarch", "metadata.txt"), sep = '\t', header = TRUE)

meta <- meta %>%
  filter(sex == Target_Sex,
         rnaseq_WB_RWTS %in% meta_filter$participant_id,
         sample_age >= Min_Age) %>%
  mutate(case = DIAGNOSIS)

cluster_mem <- read_tsv(file.path(results_dir, "cluster_member_details.txt"), show_col_types = FALSE)

# Filter clusters
cluster_mem <- cluster_mem %>%
  inner_join(meta[, c("Sample", "DIAGNOSIS", "study")], by = c("patient" = "Sample"))

# Convergence groups (Motifs)
loc_motif <- read_tsv(file.path(results_dir, "convergence_groups.txt"), show_col_types = FALSE)

sig_motifs <- loc_motif %>%
  filter(fisher.score < 0.05, 
         vgene.score < 0.05, 
         cdr3.length.score < 0.05,
         cluster_size >= 3)

# Subset patient data for significant motifs
loc_patient <- cluster_mem %>% filter(tag %in% sig_motifs$tag)

# Fisher's Exact Test 
n_pd <- n_distinct(cluster_mem$patient[cluster_mem$DIAGNOSIS == "PD"])
n_hc <- n_distinct(cluster_mem$patient[cluster_mem$DIAGNOSIS == "HC"])

df_counts <- loc_patient %>%
  group_by(tag, DIAGNOSIS) %>%
  summarise(n_patient = n_distinct(patient), .groups = "drop") %>%
  pivot_wider(names_from = 'DIAGNOSIS', values_from = 'n_patient', values_fill = 0) %>%
  rename(HC_in = HC, PD_in = PD) %>%
  mutate(
    HC_out = n_hc - HC_in,
    PD_out = n_pd - PD_in
  )

df_fisher <- df_counts %>%
  rowwise() %>%
  mutate(
    fisher_res = list(fisher.test(matrix(c(HC_in, HC_out, PD_in, PD_out), nrow = 2))),
    pvalue     = fisher_res$p.value,
    odds_ratio = fisher_res$estimate,
    ci_lower   = fisher_res$conf.int[1],
    ci_upper   = fisher_res$conf.int[2]
  ) %>%
  ungroup() %>%
  select(-fisher_res) %>%
  arrange(pvalue)

write.csv(df_fisher, file.path(results_dir, "enrich_tag_fisher_pvalue.csv"), row.names = FALSE)

#Cross-group Volcano
subset_tags <- df_fisher %>% filter(pvalue <= 1) %>% pull(tag) # Keep broad set for context if needed

tag_study_pct <- loc_patient %>%
  filter(tag %in% subset_tags) %>%
  group_by(tag, study) %>%
  summarise(n = sum(counts), .groups = "drop") %>%
  group_by(tag) %>%
  mutate(pct = n / sum(n) * 100) %>%
  pivot_wider(names_from = study, values_from = pct, values_fill = 0) %>%
  column_to_rownames("tag")

# Volcano Plot 
df_plot <- df_fisher %>%
  mutate(
    prop_PD = PD_in / (PD_out + PD_in),
    prop_HC = HC_in / (HC_out + HC_in),
    fc      = log2((prop_PD + 1e-6) / (prop_HC + 1e-6)),
    logP    = -log10(pvalue),
    group   = case_when(
      pvalue < 0.05 & fc > 0 ~ "PD",
      pvalue < 0.05 & fc < 0 ~ "HC",
      TRUE ~ "NotSig"
    ),
    label   = ifelse(pvalue < 0.05, tag, NA)
  )

# Colors
vol_colors <- c("PD" = "#E64B35", "HC" = "#4DBBD5", "NotSig" = "#BEBEBE")
p <- ggplot(df_plot, aes(x = fc, y = logP)) +
  geom_point(aes(color = group), size = 2, alpha = 0.8, 
             position = position_jitter(width = 0.05, height = 0.05)) +
  scale_color_manual(values = vol_colors) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "grey30", linewidth = 0.5) +
  geom_text_repel(aes(label = label), size = 3.0, max.overlaps = 20, box.padding = 0.4) +
  labs(
    x = "Fold Change (PD vs HC, log2)", 
    y = expression(-log[10](p-value)),
    color = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.position = "top",
    legend.key.size = unit(1, "cm"),
    legend.text = element_text(size = 11)
  )
print(p)

ggsave(filename = file.path(results_dir, "sig_motif_volcano.pdf"), 
       plot = p, width = 5, height = 5)