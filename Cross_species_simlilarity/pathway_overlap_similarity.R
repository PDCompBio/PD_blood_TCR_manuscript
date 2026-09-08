library(ggplot2)
library(dplyr)
library(tidyr)
library(scico)

# Parameters
CUTOFF    <- 0.25
DIRECTION <- "down" # Options: "up", "down"
TYPES     <- c("KEGG", "Reactome", "GO_BP")
GROUPS    <- c("Naive-1", "ICFR-main", "ICFR-fine")
GRP_NAMES <- c("Naive", "ICFR-main", "ICFR-fine") 
MOUSE_VEC <- c("A30P", "MPTP", "PFF") 
WORK_DIR <- "./"
DATA_DIR <- file.path(WORK_DIR, as.character(CUTOFF), DIRECTION)
OUT_DIR  <- DATA_DIR 

if (!dir.exists(DATA_DIR)) stop("Data directory not found: ", DATA_DIR)

my_palette <- scico(100, palette = 'roma', direction = -1, begin = 0, end = 0.5)

grp_map <- setNames(GRP_NAMES, GROUPS)

for (type in TYPES) {
  df_list <- list()
  
  for (i in seq_along(GROUPS)) {
    grp_id  <- GROUPS[i]
    grp_lbl <- GRP_NAMES[i]

    pattern <- paste0(grp_id, '_', type, '_overlap_index.csv')
    files   <- list.files(path = DATA_DIR, pattern = pattern, full.names = TRUE)
    
    if (length(files) == 1) {
      d <- read.csv(files[1], row.names = 1, check.names = FALSE)

      d <- d[rownames(d) %in% c("PDBP", "SNCA", "PPMI"), , drop = FALSE]
      
      if (nrow(d) > 0) {
        d$human_dataset <- rownames(d)
        d$condition     <- grp_lbl
        df_list[[grp_id]] <- d
      }
    } else {
      warning(paste("File for", grp_id, type, "not found or ambiguous."))
    }
  }
  
  if (length(df_list) == 0) {
    warning("No data found for ", type, ". Skipping.")
    next
  }

  df_combined <- do.call(rbind, df_list)
  rownames(df_combined) <- NULL

  avail_models <- intersect(colnames(df_combined), c("A30P", "PFF", "MPTP"))
  
  df_long <- pivot_longer(
    df_combined,
    cols      = all_of(avail_models),
    names_to  = "mouse_model",
    values_to = "overlap_index"
  )

  # Clip values for visualization contrast
  df_long$overlap_index[df_long$overlap_index > 0.67] <- 0.67

  df_long$mouse_model   <- factor(df_long$mouse_model, levels = c("A30P", "PFF", "MPTP"))
  df_long$condition     <- factor(df_long$condition, levels = GRP_NAMES)
  df_long$human_dataset <- factor(df_long$human_dataset, levels = c("SNCA", "PPMI", "PDBP")) 

  p <- ggplot(df_long, aes(x = condition, y = human_dataset, fill = overlap_index)) +
    geom_tile(color = "white", linewidth = 0.5) +
    facet_grid(. ~ mouse_model) +
    scale_fill_gradientn(
      colors = my_palette,
      name   = "Overlap\nIndex",
      limits = c(0, 0.67),
      breaks = c(0, 0.3, 0.6)
    ) +
    labs(
      x = NULL,
      y = NULL,
      title = paste0(type, " (", DIRECTION, ")")
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid      = element_blank(),
      strip.background = element_rect(fill = "grey95", color = NA),
      strip.text      = element_text(face = "bold", size = 8),
      axis.text.x     = element_text(angle = 45, hjust = 1, size = 8, color = "black"),
      axis.text.y     = element_text(size = 8, color = "black", face = "bold"),
      legend.position = "right",
      legend.title    = element_text(size = 8),
      legend.text     = element_text(size = 7),
      legend.key.height = unit(0.5, "cm"),
      plot.title      = element_text(size = 10, face = "bold", hjust = 0.5)
    )

  out_file <- file.path(OUT_DIR, paste0(type, '_', DIRECTION, '_allModels_comparison.pdf'))
  ggsave(filename = out_file, plot = p,
         width = 120/25.4, height = 45/25.4, units = "in",
         device = cairo_pdf)
}