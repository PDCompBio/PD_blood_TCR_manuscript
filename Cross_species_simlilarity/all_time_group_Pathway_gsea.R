library(clusterProfiler)
library(ggplot2)
library(tidyverse)
library(org.Hs.eg.db)
library(conflicted)
library(msigdbr)

conflicted::conflict_prefer('select', 'dplyr')
conflicted::conflict_prefer('filter', "dplyr")
conflicts_prefer(base::intersect)
conflicts_prefer(base::union)
set.seed(42)

human_deg_dir <- "./human_deg"  
mouse_deg_dir <- "./Figure2_time_series_analysis/deg/" 
ortholog_file     <- "./Ensembl_othologue_one2one.txt"
reactome_path_file <- "./msig_reactome_pathway.rds" 

output_dir <- "./results/pathway_analysis"

group_name <- "Naive"       # "Naive", "ICFR-main", "ICFR-fine"
deg_stat_col <- "stat"
human_studies <- c("PPMI") #  c("PPMI", "SNCA", "PDBP")
mouse_studies <- c("A30P", "MPTP", "PFF")

mouse_time_points <- list(
  A30P  = c(3, 6, 9, 12),
  MPTP  = c("1w", "2w", "3w", "4w"),
  PFF = c(4, 5, 6, 7)
)

dir.create(file.path(output_dir, group_name), recursive = TRUE, showWarnings = FALSE)

orthologs <- read.table(ortholog_file, sep = '\t', header = TRUE)
orthologs <- orthologs %>%
  filter(Human.homology.type == "ortholog_one2one") %>%
  select(Gene.stable.ID, Human.gene.stable.ID)

colnames(orthologs)[colnames(orthologs) == 'Human.gene.stable.ID'] <- "gene_id"

human_id_map <- bitr(
  orthologs$gene_id,
  fromType = "ENSEMBL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db
)

# Load Reactome pathway data 
# msig_reactome <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME")
# term2gene_reactome <- msig_reactome %>% select(gs_name, entrez_gene) %>% distinct()
# saveRDS(term2gene_reactome, reactome_path_file)
term2gene_reactome <- readRDS(reactome_path_file)

read_human_deg <- function(study_name, group, base_dir) {
  file_path <- switch(
    study_name,
    "SNCA" = file.path(base_dir, 'huaman_deg/SNCA', group, 'Male_celltype_sampleage_deseq2_hc_IPD_full.tsv'),
    "PPMI" = file.path(base_dir, 'huaman_deg/PPMI', group, 'Male_celltype_sampleage_deseq2_hc_IPD_full.tsv'),
    "PDBP" = file.path(base_dir, 'huaman_deg/PDBP', group, 'Male_celltype_sampleage_deseq2_hc_IPD_full.tsv')
  )
  
  if (is.null(file_path) || !file.exists(file_path)) {
    stop("File path not found for study: ", study_name, ". Please check configuration.")
  }
  
  hdeg <- read.table(file_path, sep = '\t', header = TRUE)
  hdeg$gene_id <- gsub("\\..*$", '', hdeg$gene_id)
  return(hdeg)
}

prepare_gene_list <- function(df, stat_col) {
  if (!("ENTREZID" %in% colnames(df)) || !(stat_col %in% colnames(df))) {
    stop("Input data frame must contain 'ENTREZID' and '", stat_col, "' columns.")
  }
  gene_list <- df[[stat_col]]
  names(gene_list) <- df$ENTREZID
  gene_list <- sort(gene_list, decreasing = TRUE)
  gene_list <- na.omit(gene_list)
  gene_list <- gene_list[!duplicated(names(gene_list))]
  return(gene_list)
}

run_gsea_analyses <- function(ranked_genes, reactome_db) {
  gse_go_res <- gseGO(
    geneList     = ranked_genes,
    ont          = 'BP',
    OrgDb        = org.Hs.eg.db,
    pvalueCutoff = 1, 
    pAdjustMethod = "BH",
    verbose      = FALSE,
    seed         = TRUE
  )@result

  gse_kegg_res <- gseKEGG(
    geneList     = ranked_genes,
    organism     = 'hsa',
    pvalueCutoff = 1,
    verbose      = FALSE,
    seed         = TRUE
  )@result

  gse_react_res <- GSEA(
    geneList      = ranked_genes,
    TERM2GENE     = reactome_db,
    pvalueCutoff  = 1,
    verbose       = FALSE,
    seed          = TRUE
  )@result
  
  pathway_results <- list(
    GO_BP = gse_go_res,
    KEGG = gse_kegg_res,
    Reactome = gse_react_res
  )
  
  return(pathway_results)
}

#  Process Human Studies
if (length(human_studies) > 0) {
  for (study in human_studies) {

    deg_data <- read_human_deg(study, group_name, human_deg_dir)
    deg_data <- deg_data %>% filter(gene_id %in% orthologs$gene_id)

    deg_data_entrez <- merge(deg_data, human_id_map, by.x = "gene_id", by.y = "ENSEMBL")

    ranked_list <- prepare_gene_list(deg_data_entrez, deg_stat_col)
    gsea_results <- run_gsea_analyses(ranked_list, term2gene_reactome)

    output_filename <- file.path(output_dir, group_name, paste0(study, "_", deg_stat_col, "_GSEA_pathway.rds"))
    saveRDS(gsea_results, output_filename)
  }
}

if (length(mouse_studies) > 0) {
  for (study in mouse_studies) {
    times <- mouse_time_points[[study]]
    
    for (tp in times) {
      message(paste("  - Time point:", tp))
      mouse_file_path <- switch(study,
                                PFF = file.path(mouse_deg_dir, 'PFF', group_name, paste0('PFF_', tp, '_vs_PBS_M_', tp, '.deg')),
                                A30P  = file.path(mouse_deg_dir, 'A30P', group_name, paste0('A30P_', tp, '_vs_WT_', tp, '.deg')),
                                MPTP  = {
                                  if (tp == "2w") {
                                    file.path(mouse_deg_dir, 'MPTP', group_name, 'MPTP_2w_vs_PBS_1w.deg')
                                  } else {
                                    file.path(mouse_deg_dir, 'MPTP', group_name, paste0('MPTP_', tp, '_vs_PBS_', tp, '.deg'))
                                  }
                                }
      )
      
      if (!file.exists(mouse_file_path)) {
        warning("File not found, skipping: ", mouse_file_path)
        next 
      }

      deg_data <- read.table(mouse_file_path, sep = '\t', header = TRUE)
      deg_data <- deg_data %>%
        rownames_to_column(var = "Gene.stable.ID") %>%
        inner_join(orthologs, by = "Gene.stable.ID") %>%
        inner_join(human_id_map, by = "gene_id")

      ranked_list <- prepare_gene_list(deg_data, deg_stat_col)
      gsea_results <- run_gsea_analyses(ranked_list, term2gene_reactome)

      output_filename <- file.path(output_dir, group_name, paste0(study, "_tp_", tp, "_", deg_stat_col, "_GSEA_pathway.rds"))
      saveRDS(gsea_results, output_filename)
    }
  }
}