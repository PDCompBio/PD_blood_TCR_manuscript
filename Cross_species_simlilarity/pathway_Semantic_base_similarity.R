library(tidyverse)
library(pheatmap)
library(gridExtra)
library(GOSemSim)
library(simAnn) 

GROUP     <- "ICFR-fine" # "Naive","ICFR-main","ICFR-fine"
PATHWAY   <- "GO_BP" # Options: "GO_BP", "KEGG"
CUTOFF    <- 0.25    # Adjusted P-value cutoff for pathway selection
PVAL_CUT  <- 0.05    # Raw P-value cutoff

H_STUDIES <- c("PPMI", "PDBP", "SNCA")
M_STUDIES <- c("MPTP", "PFF", "A30P")

# Directories
WORK_DIR <- "./"
DATA_DIR <- file.path(WORK_DIR, GROUP)
OUT_DIR  <- DATA_DIR 

if (!dir.exists(DATA_DIR)) stop("Data directory not found: ", DATA_DIR)

if (PATHWAY == "KEGG") {
  kegg_tree <- buildKEGGTree(species = "human", keytype = "SYMBOL", builtin = TRUE)
  kegg_sim_mat <- simterm(kegg_tree, terms = kegg_tree@termNames, method = "rel")
} else if (PATHWAY == "GO_BP") {
  hsGO <- godata('org.Hs.eg.db', ont = 'BP')
}


# Calculate BMA (Best-Match Average) for KEGG or custom matrix
calc_bma_custom <- function(ids1, ids2, sim_matrix) {
  ids1 <- gsub("hsa", "", ids1)
  ids2 <- gsub("hsa", "", ids2)
  
  common1 <- intersect(ids1, rownames(sim_matrix))
  common2 <- intersect(ids2, rownames(sim_matrix))
  
  if (length(common1) == 0 || length(common2) == 0) return(0)
  
  submat <- sim_matrix[common1, common2, drop = FALSE]
  
  if (nrow(submat) == 0 || ncol(submat) == 0) return(0)
  
  # Row-wise max and Col-wise max mean
  bma <- mean(c(apply(submat, 1, max, na.rm=TRUE), 
                apply(submat, 2, max, na.rm=TRUE)), na.rm=TRUE)
  return(bma)
}

# Wrapper for Similarity Calculation
get_similarity <- function(set1, set2, method, go_data = NULL, kegg_mat = NULL) {

  if (length(set1) == 0 || length(set2) == 0) return(NA)
  
  if (method == "GO_BP") {
    tryCatch({
      mgoSim(set1, set2, semData = go_data, measure = "Rel", combine = "BMA")
    }, error = function(e) { message("GO Sim Error: ", e$message); return(NA) })
    
  } else {
    calc_bma_custom(set1, set2, kegg_mat)
  }
}

results_list <- list()

for (m_s in M_STUDIES) {
  pat <- paste0(m_s, "_.*_stat_GSEA_pathway\\.rds$")
  fs <- list.files(path = DATA_DIR, pattern = pat)
  
  if (length(fs) == 0) {
    warning("No files found for ", m_s)
    next
  }
  m_data_list <- list()
  for (f in fs) {
    gse_name <- sub("_stat_GSEA_pathway\\.rds$", "", f)
    tmp <- readRDS(file.path(DATA_DIR, f))
    if (!is.null(tmp[[PATHWAY]])) {
      m_data_list[[gse_name]] <- tmp[[PATHWAY]]
    }
  }

  for (h_s in H_STUDIES) {
    h_file <- file.path(DATA_DIR, paste0(h_s, "_stat_GSEA_pathway.rds"))
    if (!file.exists(h_file)) next
    
    h_res <- readRDS(h_file)[[PATHWAY]]
    if (is.null(h_res)) next

    h_up   <- subset(h_res, NES > 0 & p.adjust < CUTOFF & pvalue < PVAL_CUT)$ID
    h_down <- subset(h_res, NES < 0 & p.adjust < CUTOFF & pvalue < PVAL_CUT)$ID

    for (tp_name in names(m_data_list)) {
      m_res <- m_data_list[[tp_name]]
      
      m_up   <- subset(m_res, NES > 0 & p.adjust < CUTOFF & pvalue < PVAL_CUT)$ID
      m_down <- subset(m_res, NES < 0 & p.adjust < CUTOFF & pvalue < PVAL_CUT)$ID

      sim_up <- get_similarity(h_up, m_up, PATHWAY, hsGO, kegg_sim_mat)

      sim_down <- get_similarity(h_down, m_down, PATHWAY, hsGO, kegg_sim_mat)

      vals <- c(sim_up, sim_down)
      vals <- vals[!is.na(vals)]
      sim_avg <- if(length(vals) > 0) mean(vals) else NA

      results_list[[length(results_list) + 1]] <- data.frame(
        m_study = m_s,
        h_study = h_s,
        gse_name = tp_name,
        sim_up = sim_up,
        sim_down = sim_down,
        sim_avg = sim_avg,
        stringsAsFactors = FALSE
      )
    }
  }
}

df_res <- bind_rows(results_list)
write.csv(df_res, file.path(OUT_DIR, paste0("all_similarity_", PATHWAY, ".csv")), row.names = FALSE)

time_map <- list(
  # A30P
  "A30P_tp_3" = 1, "A30P_tp_6" = 2, "A30P_tp_9" = 3, "A30P_tp_12" = 4,
  # MPTP
  "MPTP_tp_1w" = 1, "MPTP_tp_2w" = 2, "MPTP_tp_3w" = 3, "MPTP_tp_4w" = 4,
  # PFF
  "PFF_tp_4" = 1, "PFF_tp_5" = 2, "PFF_tp_6" = 3, "PFF_tp_7" = 4
)

df_plot <- df_res %>%
  filter(h_study %in% H_STUDIES) %>%
  mutate(timepoint = as.numeric(time_map[gse_name])) %>%
  filter(!is.na(timepoint)) %>% 
  filter(!is.na(sim_avg))

df_plot$h_study <- factor(df_plot$h_study, levels = H_STUDIES)

colors_mouse <- c("PFF" = "#4A7C85", "A30P" = "#6F95A0", "MPTP" = "#E1714D")

p_line <- ggplot(df_plot, aes(x = timepoint, y = sim_avg, color = m_study, group = m_study)) +
  geom_point(size = 3) +
  geom_line(linewidth = 1, alpha = 0.8) +
  scale_color_manual(values = colors_mouse) +
  scale_x_continuous(breaks = 1:4) + 
  facet_wrap(~ h_study, ncol = 1, scales = "free_y") +
  labs(
    title = paste("Time Course Similarity:", PATHWAY),
    subtitle = "Average of UP/DOWN Pathway Similarity",
    x = "Time Point (Rel.)",
    y = "Semantic Similarity Score",
    color = "Mouse Model"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(face = "bold"),
    legend.position = "right",
    panel.grid.major.y = element_line(color = "grey90", linetype = "dashed")
  )

out_line_pdf <- file.path(OUT_DIR, paste0("line_timecourse_", PATHWAY, "_similarity.pdf"))
ggsave(filename = out_line_pdf, plot = p_line, device = cairo_pdf, 
       width = 80/25.4, height = 120/25.4)