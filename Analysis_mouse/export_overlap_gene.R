library(tidyverse)
library(VennDiagram)
library(grid)

# Parameters
EXP_NAME <- "PFF" # A30P, MPTP 
THRES_MASIGPRO_RSQ <- 0.5 
THRES_DESEQ_PADJ   <- 0.01
WORK_DIR <- "./"
OUT_DIR  <- file.path(WORK_DIR, "results", "Figure2_time_series", "cluster", EXP_NAME)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
file_masigpro    <- file.path(OUT_DIR, "maSigPro_res.txt")
file_deseq_spline <- file.path(OUT_DIR, "DEseq2spline_res.rds")
file_deseq_age    <- file.path(OUT_DIR, "DEseq2Age_res.rds")

read_gene_list <- function(method_name) {
  genes <- character(0)
  
  if (method_name == "maSigPro" && file.exists(file_masigpro)) {
    df <- read.table(file_masigpro, sep = '\t', header = TRUE)
    if ("R.squared" %in% colnames(df)) {
      genes <- df %>% 
        rownames_to_column("gene_id") %>%
        filter(R.squared > THRES_MASIGPRO_RSQ) %>%
        pull(gene_id)
    }
    
  } else if (method_name == "DESeq2Spline" && file.exists(file_deseq_spline)) {
    df <- readRDS(file_deseq_spline)
    if ("padj" %in% colnames(df)) {
      genes <- df %>% filter(padj < THRES_DESEQ_PADJ) %>% pull(gene_id)
    }
    
  } else if (method_name == "DESeq2Age" && file.exists(file_deseq_age)) {
    df <- readRDS(file_deseq_age)
    if ("padj" %in% colnames(df)) {
      genes <- df %>% filter(padj < THRES_DESEQ_PADJ) %>% pull(gene_id)
    }
  } else {
    warning(paste("Result file for", method_name, "not found or format invalid."))
  }
  return(unique(as.character(genes)))
}

gene_lists <- list(
  maSigPro     = read_gene_list("maSigPro"),
  DESeq2Spline = read_gene_list("DESeq2Spline"),
  DESeq2Age    = read_gene_list("DESeq2Age")
)

sapply(gene_lists, length)
gene_lists <- gene_lists[sapply(gene_lists, length) > 0]

if (length(gene_lists) < 2) {
  stop("Not enough gene lists to perform overlap analysis.")
}

venn_colors <- c("#E41A1C", "#377EB8", "#4DAF4A")[1:length(gene_lists)]

venn_plot <- venn.diagram(
  x = gene_lists,
  filename = NULL,
  disable.logging = TRUE,
  fill = venn_colors,
  alpha = 0.5,     
  col = "black",      
  lwd = 1,
  cat.col = "black",
  cat.cex = 1.2,
  cat.fontface = "bold",
  margin = 0.05
)

pdf_file <- file.path(OUT_DIR, "overlap_gene_venn.pdf")
pdf(pdf_file)
grid.newpage()
grid.draw(venn_plot)
dev.off()

all_genes <- unique(unlist(gene_lists))

overlap_matrix <- data.frame(gene_id = all_genes)
for (method in names(gene_lists)) {
  overlap_matrix[[method]] <- overlap_matrix$gene_id %in% gene_lists[[method]]
}

overlap_matrix$Count <- rowSums(overlap_matrix[, -1])

confident_genes <- overlap_matrix %>% 
  filter(Count >= 2) %>%
  arrange(desc(Count))

overlap_csv <- file.path(OUT_DIR, "overlap_gene.csv")
write.csv(confident_genes$gene_id, overlap_csv, row.names = FALSE)