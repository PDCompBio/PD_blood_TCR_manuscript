library(dplyr)
library(ggplot2)
library(pROC)
library(grid)

test_name <- "AMP_PD_TCR"
models    <- c("ALL", "SNCA", "MPTP")
input_dir <- file.path("./", test_name)
output_pdf <- file.path(input_dir, "ROC_three_models_comparison.pdf")

color_palette <- c(ALL = "#009E73", SNCA = "#1C3D75", MPTP = "#872A20")

prediction_data <- lapply(models, function(m) {
  read.csv(file.path(input_dir, m, "test_cv_prediciton.csv"))
})
names(prediction_data) <- models

summarize_roc_cv <- function(df, n_grid = 101) {
  df       <- df %>% filter(!is.na(label), !is.na(prediction), !is.na(fold))
  df$label <- as.numeric(df$label)
  fpr_grid <- seq(0, 1, length.out = n_grid)
  by_fold  <- split(df, df$fold)
  by_fold  <- by_fold[vapply(by_fold, function(d) n_distinct(d$label) >= 2, logical(1))]
  if (length(by_fold) == 0) stop("No folds with multiple classes found.")
  
  tpr_mat <- vapply(by_fold, function(d) {
    ro <- pROC::roc(d$label, d$prediction, levels = c(0, 1), direction = "<", quiet = TRUE)
    agg <- aggregate(sensitivities ~ I(1 - specificities), data = ro, FUN = max)
    approx(x = agg[,1], y = agg[,2], xout = fpr_grid, ties = "ordered", rule = 2)$y
  }, numeric(n_grid))
  
  mean_tpr <- rowMeans(tpr_mat, na.rm = TRUE)
  sd_tpr   <- apply(tpr_mat, 1, sd, na.rm = TRUE)
  
  auc_each <- vapply(by_fold, function(d) {
    pROC::auc(d$label, d$prediction, levels = c(0, 1), direction = "<", quiet = TRUE)
  }, numeric(1))
  
  list(
    curve = tibble(fpr = fpr_grid, mean_tpr = mean_tpr, 
                   lower = pmax(0, mean_tpr - sd_tpr), 
                   upper = pmin(1, mean_tpr + sd_tpr)),
    auc_mean = mean(auc_each)
  )
}

roc_summaries <- lapply(prediction_data, summarize_roc_cv)

roc_df <- bind_rows(lapply(roc_summaries, `[[`, "curve"), .id = "model")

auc_labels <- sapply(models, function(m) {
  paste0(m, " (AUC = ", sprintf("%.3f", roc_summaries[[m]]$auc_mean), ")")
})

roc_df$model <- factor(roc_df$model, levels = models)

roc_plot <- ggplot(roc_df, aes(x = fpr, group = model)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = model), alpha = 0.2, color = NA) +
  geom_line(aes(y = mean_tpr, color = model), linewidth = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  coord_fixed(xlim = c(0, 1), ylim = c(0, 1), ratio = 1, expand = FALSE) +
  scale_color_manual(values = color_palette, labels = auc_labels) +
  scale_fill_manual(values = color_palette, guide = "none") +
  labs(
    x = "False Positive Rate", 
    y = "True Positive Rate",
    title = test_name
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.title = element_blank(),
    legend.key.size = unit(5, "mm"),
    legend.text = element_text(size = 9),
    axis.title = element_text(size = 10),
    axis.text  = element_text(size = 9),
    plot.title = element_text(hjust = 0.5)
  )

dir.create(dirname(output_pdf), showWarnings = FALSE, recursive = TRUE)
ggsave(
  output_pdf, 
  roc_plot, 
  width = 100/25.4, 
  height = 100/25.4,
  device = cairo_pdf, 
  dpi = 300
)