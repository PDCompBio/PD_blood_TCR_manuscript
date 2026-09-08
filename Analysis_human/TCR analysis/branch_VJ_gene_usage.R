library(dplyr)
library(ggplot2)
library(rstatix)
library(ggpubr)

mptp_tcr_file <- "./MPTP_tcr_sequences_with_importance_all_folds.csv"
snca_tcr_file <- "./SNCA_tcr_sequences_with_importance_all_folds.csv"
metadata_file <- "../sample_diff/meta_for_MIL.csv"
output_dir    <- "./results/"
vj_usage_pdf  <- file.path(output_dir, "VJ_usage_highlighted.pdf")

meta <- read.csv(metadata_file, row.names = 1) %>% filter(label == 1)

mptp_tcr <- read.csv(mptp_tcr_file) %>% filter(sample_id %in% meta$participant_id)
snca_tcr <- read.csv(snca_tcr_file) %>% filter(sample_id %in% meta$participant_id)

tcr_all <- bind_rows(
  mutate(mptp_tcr, group = "MPTP"),
  mutate(snca_tcr, group = "SNCA")
) %>%
  mutate(vj_combin = paste0(v_call, "_", j_call))

calculate_usage_per_sample <- function(data, gene_col) {
  data %>%
    group_by(group, sample_id, {{ gene_col }}) %>%
    summarise(count = n(), .groups = "drop") %>%
    group_by(group, sample_id) %>%
    mutate(freq = count / sum(count)) %>%
    ungroup() %>%
    group_by({{ gene_col }}) %>%
    filter(n_distinct(group) > 0) %>%
    ungroup()
}

plot_usage_boxplot <- function(usage_data, gene_col, x_lab, plot_title) {
  ggplot(usage_data, aes(x = {{ gene_col }}, y = freq, fill = group)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_jitter(
      aes(color = group),
      position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
      size = 0.8, alpha = 0.6
    ) +
    stat_compare_means(aes(group = group), label = "p.signif") +
    theme_bw() +
    labs(x = x_lab, y = "Usage Frequency", title = plot_title) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1))
}

# V and J Gene Usage Analysis Per Sample
v_usage_sample <- calculate_usage_per_sample(tcr_all, v_call)
plot_usage_boxplot(v_usage_sample, v_call, "V Gene", "V Gene Usage Frequency (per Sample)")

j_usage_sample <- calculate_usage_per_sample(tcr_all, j_call)
plot_usage_boxplot(j_usage_sample, j_call, "J Gene", "J Gene Usage Frequency (per Sample)")

# VJ Combination Usage Analysis (Group Level)
vj_usage_group <- tcr_all %>%
  group_by(group, vj_combin) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(freq = count / sum(count)) %>%
  ungroup()

snca_rank <- vj_usage_group %>%
  filter(group == "SNCA") %>%
  arrange(desc(freq)) %>%
  mutate(snca_rank = row_number()) %>%
  select(vj_combin, snca_rank)

vj_usage_group_ranked <- vj_usage_group %>%
  left_join(snca_rank, by = "vj_combin") %>%
  mutate(snca_rank = ifelse(is.na(snca_rank), max(snca_rank, na.rm = TRUE) + 1, snca_rank)) %>%
  arrange(snca_rank, desc(freq)) %>%
  mutate(vj_combin = factor(vj_combin, levels = unique(vj_combin)))

# Plot VJ Combination Usage
highlight_vj <- c('TRBV14*01_TRBJ1-1*01', "TRBV14*01_TRBJ2-7*01",
                  "TRBV18*01_TRBJ1-5*01", "TRBV18*01_TRBJ1-2*01")

vj_plot <- ggplot(vj_usage_group_ranked, aes(x = vj_combin, y = freq, fill = group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = c("MPTP" = "#274475", "SNCA" = "#7E2D26")) +
  scale_x_discrete(breaks = highlight_vj, labels = highlight_vj) +
  labs(
    x = NULL,
    y = "Usage Frequency",
    title = "Usage of VJ Gene Combinations",
    fill = "Group"
  ) +
  theme_classic2(base_size = 14) +
  theme(
    axis.text.x = element_text(size = 8, angle = 45, hjust = 1, vjust = 1, color = "black"),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title.y = element_text(size = 13, face = "bold"),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, size = 14),
    panel.grid.major.y = element_line(color = "gray85", linewidth = 0.4)
  )

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(vj_usage_pdf, plot = vj_plot, width = 8, height = 5, dpi = 300, useDingbats = FALSE)