library(dplyr)
library(ggplot2)
library(ggpubr)
library(reshape2) 
setwd("./Fig3_mouse_human_similarity/integration/")

gene_umap_file <- "./logfc_umap_plot_data.csv"
kegg_umap_file <- "./KEGG_umap_plot_data.csv"
gobp_umap_file <- "./GO_BP_umap_plot_data.csv"

output_pdf_file <- "results/integration_level_comparison.pdf"

gene_data <- read.csv(gene_umap_file, row.names = 1)
kegg_data <- read.csv(kegg_umap_file, row.names = 1)
gobp_data <- read.csv(gobp_umap_file, row.names = 1)

calculate_cross_species_distances <- function(umap_plot_data) {
  mouse_coords <- umap_plot_data %>% filter(Species == "Mouse") %>% select(UMAP1, UMAP2)
  human_coords <- umap_plot_data %>% filter(Species == "Human") %>% select(UMAP1, UMAP2)
  
  full_dist_matrix <- as.matrix(dist(rbind(mouse_coords, human_coords), method = "euclidean"))
  
  mouse_indices <- 1:nrow(mouse_coords)
  human_indices <- (nrow(mouse_coords) + 1):(nrow(mouse_coords) + nrow(human_coords))
  
  mouse_to_human_distances <- full_dist_matrix[mouse_indices, human_indices]
  
  mean_distances <- rowMeans(mouse_to_human_distances)
  
  return(mean_distances)
}

dist_gene <- calculate_cross_species_distances(gene_data)
dist_kegg <- calculate_cross_species_distances(kegg_data)
dist_gobp <- calculate_cross_species_distances(gobp_data)

distance_df <- data.frame(
  "Gene Expression" = dist_gene,
  "KEGG Pathway" = dist_kegg,
  "GO:BP Pathway" = dist_gobp,
  check.names = FALSE
)

df_long <- melt(distance_df, variable.name = "Level", value.name = "Distance")

level_order <- c("KEGG Pathway", "Gene Expression", "GO:BP Pathway")
df_long$Level <- factor(df_long$Level, levels = level_order)

stat_comparisons <- list(
  c("Gene Expression", "KEGG Pathway"),
  c("Gene Expression", "GO:BP Pathway")
)

comparison_boxplot <- ggplot(df_long, aes(x = Level, y = Distance, fill = Level)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5, width = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 1.5) +
  stat_compare_means(
    comparisons = stat_comparisons,
    method = "t.test",
    paired = TRUE, # same sample compare
    label = "p.signif", 
    step.increase = 0.08
  ) +
  labs(
    title = "Comparison of Cross-Species Integration",
    x = NULL, 
    y = "Mean Distance in UMAP Space"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(size = 10),
    axis.title.y = element_text(size = 11),
    legend.position = "none" 
  )

dir.create(dirname(output_pdf_file), recursive = TRUE, showWarnings = FALSE)
ggsave(
  filename = output_pdf_file,
  plot = comparison_boxplot,
  width = 5,
  height = 5.5,
  device = cairo_pdf 
)