library(tidyverse)
library(dplyr)
library(uwot) 
library(tibble)

SEED <- 123
N_NEIGHBORS <- 15
MIN_DIST <- 0.1
WORK_DIR <- "./"
BASE_DIR <- file.path(WORK_DIR, "integration")
dir.create(BASE_DIR, showWarnings = FALSE, recursive = TRUE)

COLOR_MAP <- c(
  "A30P"  = "#6F95A0",
  "MPTP"  = "#E1714D",       
  "PFF_M" = "#30599F",
  "PDBP"  = "#26532F",
  "PPMI"  = "#BDD967"
)

meta_mouse_file <- "./mouse_meta.csv"
meta_mouse <- read.csv(meta_mouse_file, row.names = 1) %>%
  filter(Gender == "M") %>%
  select(Sample, Model) %>%
  mutate(Species = "Mouse")

format_human_meta <- function(sample_names, pdbp_cols, ppmi_cols) {
  meta <- data.frame(Sample = sample_names, Species = "Human")
  meta <- meta %>%
    mutate(Model = case_when(
      Sample %in% ppmi_cols ~ "PPMI",
      Sample %in% pdbp_cols ~ "PDBP",
      TRUE ~ NA_character_
    ))
  return(meta)
}

run_integration_analysis <- function(data_matrix, metadata, prefix) {

  scaled_data <- scale(t(data_matrix), center = TRUE, scale = TRUE)

  set.seed(SEED)
  umap_out <- umap(scaled_data, n_neighbors = N_NEIGHBORS, min_dist = MIN_DIST, metric = "euclidean")
  umap_df <- as.data.frame(umap_out)
  colnames(umap_df) <- c("UMAP1", "UMAP2")
  umap_df$SampleID <- rownames(scaled_data)

  plot_df <- merge(umap_df, metadata, by.x = "SampleID", by.y = "Sample")

  p <- ggplot(plot_df, aes(x = UMAP1, y = UMAP2, color = Model)) +
    geom_point(size = 1, alpha = 0.5, shape = 16) +
    labs(
      title = paste("UMAP:", prefix),
      x = "UMAP 1", 
      y = "UMAP 2",
      color = "Group"
    ) +
    scale_color_manual(values = COLOR_MAP) +
    theme_bw(base_size = 8) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right"
    ) +
    guides(color = guide_legend(override.aes = list(size = 3)))

  ggsave(file.path(BASE_DIR, paste0(prefix, "_umap.pdf")), plot = p, 
         width = 80/25.4, height = 60/25.4, device = cairo_pdf)
  
  write.csv(plot_df, file.path(BASE_DIR, paste0(prefix, "_umap_data.csv")))

  mouse_data <- plot_df %>% filter(Species == "Mouse") %>% select(UMAP1, UMAP2)
  human_data <- plot_df %>% filter(Species == "Human") %>% select(UMAP1, UMAP2)
  
  if (nrow(mouse_data) > 0 && nrow(human_data) > 0) {
    dist_mat <- as.matrix(dist(rbind(mouse_data, human_data)))
    idx_m <- 1:nrow(mouse_data)
    idx_h <- (nrow(mouse_data) + 1):(nrow(mouse_data) + nrow(human_data))
    
    mean_dist <- mean(dist_mat[idx_m, idx_h])
  } else {
    warning("  Cannot calculate distance: missing species group.")
  }
}

dir_mouse_logfc <- "./Figure2_time_series_analysis/deg/logFC/ICFR-fine/"
dir_pdbp_logfc  <- "../human_deg/PDBP/PD_logfc/"
dir_ppmi_logfc  <- "../human_deg/PPMI/PD_logfc/"
ortho_file <- "./Ensembl_othologue_250513.txt"

m_logfc <- read.csv(file.path(dir_mouse_logfc, 'Mouse_logFC.csv'), row.names = 1)
pdbp_logfc <- read.csv(file.path(dir_pdbp_logfc, 'ICFR-fine_Male_celltype_sampleage_IPD.csv'), row.names = 1, check.names = FALSE)
ppmi_logfc <- read.csv(file.path(dir_ppmi_logfc, 'ICFR-fine_Male_celltype_sampleage_IPD.csv'), row.names = 1, check.names = FALSE)

common_genes <- intersect(rownames(pdbp_logfc), rownames(ppmi_logfc))
h_logfc <- merge(pdbp_logfc[common_genes, ], ppmi_logfc[common_genes, ], by = 0)
h_logfc$Row.names <- gsub('\\..*', "", h_logfc$Row.names) # Clean IDs
h_logfc <- column_to_rownames(h_logfc, var = 'Row.names')

meta_human <- format_human_meta(colnames(h_logfc), colnames(pdbp_logfc), colnames(ppmi_logfc))

ortho <- read.table(ortho_file, sep = '\t', header = TRUE) %>%
  filter(Human.homology.type == "ortholog_one2one")

m_logfc_mapped <- merge(ortho[, c("Gene.stable.ID", "Human.gene.stable.ID")], m_logfc, 
                        by.y = 0, by.x = "Gene.stable.ID") %>%
  column_to_rownames("Human.gene.stable.ID") %>%
  select(-Gene.stable.ID)

all_logfc <- merge(h_logfc, m_logfc_mapped, by = 0, all = FALSE) %>%
  column_to_rownames("Row.names") %>%
  as.matrix()

meta_combined <- rbind(
  meta_mouse %>% filter(Sample %in% colnames(m_logfc_mapped)),
  meta_human
)

run_integration_analysis(all_logfc, meta_combined, "GeneExp_LogFC")


# KEGG NES
file_m_kegg    <- file.path(dir_mouse_logfc, '../logfc_GSEA_KEGG/ICFR-fine_NES_pathway.txt')
file_ppmi_kegg <- "../human_deg/PPMI/logfc_GSEA/ICFR-fine/Male_celltype_sampleage_NES_pathway.txt"
file_pdbp_kegg <- "../human_deg/PDBP/logfc_GSEA/ICFR-fine/Male_celltype_sampleage_NES_pathway.txt"

# Load
m_kegg    <- read_tsv(file_m_kegg, show_col_types = FALSE)
ppmi_kegg <- read_tsv(file_ppmi_kegg, show_col_types = FALSE)
pdbp_kegg <- read_tsv(file_pdbp_kegg, show_col_types = FALSE)

# Merge
all_kegg <- merge(m_kegg, pdbp_kegg, by.x = "mmu.kegg_pathway_ensemble.gmt", by.y = "hsa.kegg_pathway_ensemble.gmt")
all_kegg <- merge(all_kegg, ppmi_kegg, by.x = "mmu.kegg_pathway_ensemble.gmt", by.y = "hsa.kegg_pathway_ensemble.gmt")
all_kegg <- na.omit(all_kegg) %>% column_to_rownames("mmu.kegg_pathway_ensemble.gmt")

valid_cols <- intersect(colnames(all_kegg), meta_combined$Sample)
all_kegg_mat <- as.matrix(all_kegg[, valid_cols])
run_integration_analysis(all_kegg_mat, meta_combined, "KEGG_NES")


# GO BP NES 
file_m_go    <- file.path(dir_mouse_logfc, '../logfc_GSEA/ICFR-fine_NES_pathway.txt')
file_ppmi_go <- "../human_deg/PPMI/logfc_GSEA/ICFR-fine_GO_BP/Male_celltype_sampleage_NES_pathway.txt"
file_pdbp_go <- "../human_deg/PDBP/logfc_GSEA/ICFR-fine_GO_BP/Male_celltype_sampleage_NES_pathway.txt"

# Load
m_go    <- read_tsv(file_m_go, show_col_types = FALSE)
ppmi_go <- read_tsv(file_ppmi_go, show_col_types = FALSE)
pdbp_go <- read_tsv(file_pdbp_go, show_col_types = FALSE)

# Merge
join_key_m <- "GO_BP_mouse_pathway_ensemble_250824.gmt"
join_key_h <- "GO_BP_human_pathway_250824.gmt"

all_go <- merge(m_go, pdbp_go, by.x = join_key_m, by.y = join_key_h)
all_go <- merge(all_go, ppmi_go, by.x = join_key_m, by.y = join_key_h)
all_go <- na.omit(all_go) %>% column_to_rownames(join_key_m)

# Filter samples
valid_cols_go <- intersect(colnames(all_go), meta_combined$Sample)
all_go_mat <- as.matrix(all_go[, valid_cols_go])

# Run Pipeline
run_integration_analysis(all_go_mat, meta_combined, "GO_BP_NES")