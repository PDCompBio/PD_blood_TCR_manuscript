library(immunarch)
library(ggrepel)
library(scales)
library(ggpubr)
library(gridExtra)
library(fitdistrplus)
library(ggeffects)
library(patchwork)
library(dplyr)
library(readr)

<<<<<<< HEAD
# Define Parameters
=======
# Analysis Parameters
>>>>>>> 37930a8332eb7089c06c88b820f6ab7e936571f3
DIR_DATA        <- "./data"
DIR_METADATA    <- "./data/metadata"
DIR_IMMUNARCH   <- "./results/immunarch_result"
DIR_OUTPUT_BASE <- "./results/Gender_Analysis"
<<<<<<< HEAD
=======

>>>>>>> 37930a8332eb7089c06c88b820f6ab7e936571f3
LOCI_LIST <- c("TRA", "TRB", "TRD", "TRG")
GENDER    <- "Male" # Options: "All", "Male"
STUDY     <- "ALL" # Options: "ALL", "PPMI", "PDBP"

out_dir <- file.path(DIR_OUTPUT_BASE, paste0("Gender_", GENDER), "diversity")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Load metadata
all_meta_path <- file.path(DIR_METADATA, "AMP_PD_sample_meta.csv")
all.meta <- read.csv(all_meta_path, row.names = 1)

# Load sequencing depth information
seq_depth_path <- file.path(DIR_METADATA, "rnaseq-WB-RWTS_picard_metrics_aggregated.alignment_summary_metrics.tsv ")
seq.dep <- read_tsv(seq_depth_path, show_col_types = FALSE)

# Merge sequencing depth into metadata
all.meta <- merge(all.meta, seq.dep[, c("sample_id", "PF_READS_ALIGNED")], by = 'sample_id')
all.meta$seq_depth <- all.meta$PF_READS_ALIGNED / 1e8

get_glm_formula <- function(value_var, study, gender) {
  base_vars <- "sample_age + seq_depth + DIAGNOSIS"
  
  if (study %in% c("PPMI", "PDBP")) {
    if (gender != "All") {
      f <- paste0(value_var, " ~ sample_age + DIAGNOSIS + seq_depth")
    } else {
      f <- paste0(value_var, " ~ sample_age + seq_depth + sex + DIAGNOSIS")
    }
  } else {
    if (gender != "All") {
      f <- paste0(value_var, " ~ sample_age + study + seq_depth + DIAGNOSIS")
    } else {
      f <- paste0(value_var, " ~ sample_age + study + seq_depth + sex + DIAGNOSIS")
    }
  }
  return(as.formula(f))
}

<<<<<<< HEAD
# load metric file 
=======
# merge metadata
>>>>>>> 37930a8332eb7089c06c88b820f6ab7e936571f3
load_metric <- function(file_path, meta_df, log_transform = FALSE) {
  if (!file.exists(file_path)) return(NULL)
  
  df <- read.csv(file_path, row.names = NULL)
  if ("X" %in% colnames(df)) colnames(df)[colnames(df) == "X"] <- "Sample"
  if (rownames(df)[1] != "1" && !("Sample" %in% colnames(df))) {
    df <- read.csv(file_path, row.names = 1)
    df$Sample <- rownames(df)
  }

  if (!"Sample" %in% colnames(df)) colnames(df)[1] <- "Sample"

  df <- merge(df, meta_df, by = 'Sample')

  target_col <- setdiff(colnames(read.csv(file_path)), c("X", "Sample", rownames(read.csv(file_path))))[1]
  if(!is.na(target_col)) {
    colnames(df)[colnames(df) == target_col] <- "Value"
  } else {
    colnames(df)[2] <- "Value" 
  }
  
  if (log_transform) {
    df$Value <- log10(df$Value)
  }
  return(df)
}

for (Locus in LOCI_LIST) {
  message(paste0("Processing Locus: ", Locus))
  
  locus_out_dir <- file.path(out_dir, Locus)
  dir.create(locus_out_dir, showWarnings = FALSE, recursive = TRUE)

  meta_path <- file.path(DIR_METADATA, "airr_metadata.txt") 
  meta <- read.table(meta_path, sep = '\t', header = TRUE)

  meta <- merge(meta, all.meta[, c("sample_id", "T_cell", "seq_depth")], 
                by.x = 'rnaseq_WB_RWTS', by.y = "sample_id")
<<<<<<< HEAD

=======
  
  # Filter
>>>>>>> 37930a8332eb7089c06c88b820f6ab7e936571f3
  if (GENDER != "All") {
    meta <- meta[meta$sex == GENDER, ]
    if (GENDER == "Female") {
      meta <- meta[meta$sample_age > 50, ]
    } else {
      meta <- meta[meta$sample_age >= 50, ]
    }
  }

  if (STUDY %in% c("PPMI", "PDBP")) {
    meta <- meta[meta$study == STUDY, ]
  }

  filter_dir <- file.path(DIR_IMMUNARCH, "filter", Locus)
  base_dir   <- file.path(DIR_IMMUNARCH, Locus)

  counts_df <- load_metric(file.path(filter_dir, "counts.csv"), meta)
<<<<<<< HEAD

=======
  
  # metrics to load
>>>>>>> 37930a8332eb7089c06c88b820f6ab7e936571f3
  metrics_map <- list(
    counts        = list(path = file.path(filter_dir, "counts.csv"), log = FALSE),
    d50           = list(path = file.path(filter_dir, "d50.csv"), log = FALSE),
    top10         = list(path = file.path(filter_dir, "top_10.csv"), log = FALSE),
    top20         = list(path = file.path(filter_dir, "top_20.csv"), log = FALSE),
    chao1         = list(path = file.path(filter_dir, "chao1.csv"), log = TRUE), 
    gini          = list(path = file.path(filter_dir, "gini_simpson.csv"), log = FALSE),
    reverse       = list(path = file.path(filter_dir, "inverse_simpson.csv"), log = FALSE),
    volume        = list(path = file.path(filter_dir, "volume.csv"), log = FALSE),
    shannon       = list(path = file.path(filter_dir, "shannon.csv"), log = FALSE),
    Hill_evenness = list(path = file.path(filter_dir, "Hill_Evenness.csv"), log = FALSE)
  )
<<<<<<< HEAD

=======
  
  # Load data
>>>>>>> 37930a8332eb7089c06c88b820f6ab7e936571f3
  data_list <- list()
  for (m_name in names(metrics_map)) {
    cfg <- metrics_map[[m_name]]
    data_list[[m_name]] <- load_metric(cfg$path, meta, cfg$log)
  }

  plot_list <- list()
  
  for (dtname in names(data_list)) {
    dt <- data_list[[dtname]]
    if (is.null(dt)) next
    
    dt <- na.omit(dt)
    if (dtname != "counts") {
      dt <- merge(dt, counts_df[, c("Sample", "Value")], by = "Sample", all = FALSE, suffixes = c("", "_Counts"))
      colnames(dt)[ncol(dt)] <- "Counts"
    } else {
      dt$Counts <- dt$Value
    }
    
    dt$DIAGNOSIS <- factor(dt$DIAGNOSIS)
    if ("study" %in% colnames(dt)) dt$study <- factor(dt$study)

    if (min(dt$Value) <= 0) {
      dt$Value <- dt$Value - min(dt$Value) + 1e-6
    }

    fit_norm    <- tryCatch(fitdist(dt$Value, "norm"), error = function(e) NULL)
    fit_gamma   <- tryCatch(fitdist(dt$Value, "gamma"), error = function(e) NULL)
    fit_lognorm <- tryCatch(fitdist(dt$Value, "lnorm"), error = function(e) NULL)
    
    # best fit
    fits <- list(norm = fit_norm, gamma = fit_gamma, lnorm = fit_lognorm)
    fits <- fits[!sapply(fits, is.null)] 
    
    if (length(fits) > 0) {
      gof <- gofstat(fits)
      best_family <- names(which.min(gof$aic))
    } else {
      best_family <- "norm" # Fallback
    }

    if (best_family == "norm") {
      glm_family <- gaussian(link = "identity")
      value_var_name <- "Value"
    } else if (best_family == "gamma") {
      glm_family <- Gamma(link = "log")
      value_var_name <- "Value"
    } else if (best_family == "lnorm") {
      dt$log_value <- log(dt$Value + 1e-6)
      value_var_name <- "log_value"
      glm_family <- gaussian(link = "identity")
    }
<<<<<<< HEAD

=======
                            
   # GLM 
>>>>>>> 37930a8332eb7089c06c88b820f6ab7e936571f3
    glm_formula <- get_glm_formula(value_var_name, STUDY, GENDER)
    
    glm_model <- tryCatch({
      glm(glm_formula, family = glm_family, data = dt)
    }, error = function(e) {
      message("    GLM failed for ", dtname)
      return(NULL)
    })
    
    if (!is.null(glm_model)) {
      res <- summary(glm_model)$coefficients
      write.csv(res, file.path(locus_out_dir, paste0(STUDY, "_", dtname, "_glm_model_res.csv")))

<<<<<<< HEAD
=======
      # Plot
>>>>>>> 37930a8332eb7089c06c88b820f6ab7e936571f3
      p <- ggplot(dt, aes(x = DIAGNOSIS, y = Value, color = DIAGNOSIS, fill = DIAGNOSIS)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.4, position = position_dodge(0.8)) +
        geom_jitter(width = 0.2, alpha = 0.5) +
        scale_color_manual(values = c("#1f78b4", "#e31a1c")) + 
        scale_fill_manual(values = c("#1f78b4", "#e31a1c")) +
        labs(x = NULL, y = dtname, title = dtname) +
        theme_classic(base_size = 10) +
        theme(
          axis.text = element_text(color = "black"),
          legend.position = "none", 
          plot.title = element_text(hjust = 0.5, face = "bold")
        ) +
        stat_compare_means(comparisons = list(c("HC", "PD")), method = "t.test", label = "p.format")
      
      plot_list[[dtname]] <- p
    }
  }
  
  if (length(plot_list) > 0) {
    pdf_file <- file.path(locus_out_dir, paste0(STUDY, "_all_plots.pdf"))
    p_grid <- marrangeGrob(plot_list, ncol = 2, nrow = 3, top = paste("Diversity Metrics -", Locus))
    
    ggsave(filename = pdf_file, plot = p_grid, width = 8, height = 11)
    message(paste("  Plots saved to:", pdf_file))
  }
}
<<<<<<< HEAD
=======

message("Analysis Complete.")
>>>>>>> 37930a8332eb7089c06c88b820f6ab7e936571f3
