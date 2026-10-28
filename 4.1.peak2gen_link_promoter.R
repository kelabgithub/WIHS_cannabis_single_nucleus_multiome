############################################################
# Peak-to-gene linkage analysis
#
# Analysis:
#   1. Link peaks to genes using Signac::LinkPeaks()
#   2. Restrict links to DEGs and DARs
#
# Genome: hg38
############################################################
# 1. Load packages
############################################################

library(Seurat)
library(Signac)
library(dplyr)
library(tidyr)
library(tibble)
library(readxl)
library(writexl)
library(BSgenome.Hsapiens.UCSC.hg38)


############################################################
# 2. Define directories
############################################################

# Modify these paths according to the project structure.
# Relative paths are recommended for GitHub.

deg_dir <- "results/sc_DEG"
dar_dir <- "results/DAR"
scrna_dir <- "data/peak_to_gene_objects"

output_dir <- "results/peak2gene_link"

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}


############################################################
# 3. Define cell types
############################################################

cell_type <- c(
  "CD4+ T cells",
  "CD8+ T cells",
  "B cells",
  "NK cells",
  "Classical monocytes",
  "Non-classical monocytes",
  "cDC"
)


############################################################
# 4. Run peak-to-gene linkage analysis
############################################################

for (i in seq_along(cell_type)) {
  
  current_cell_type <- cell_type[i]
  
  message("Processing: ", current_cell_type)
  
  
  ##########################################################
  # Read DEG results
  ##########################################################
  
  deg_file <- file.path(
    deg_dir,
    paste0(
      "DEG_mast_fdr0.05_fc0.15_adjust_age_cocaine_CBU_",
      current_cell_type,
      ".xlsx"
    )
  )
  
  deg <- read_excel(deg_file)
  
  
  ##########################################################
  # Read DAR results
  ##########################################################
  
  dar_file <- file.path(
    dar_dir,
    paste0(
      "Peak_info_fdr0.05_fc0.15_adjust_age_nCount_cocaine_CBU_",
      current_cell_type,
      ".xlsx"
    )
  )
  
  dar <- read_excel(dar_file)
  
  
  ##########################################################
  # Read cell-type-specific Seurat object
  ##########################################################
  
  scrna_file <- file.path(
    scrna_dir,
    paste0(
      "scRNA_",
      current_cell_type,
      ".rds"
    )
  )
  
  scRNA <- readRDS(scrna_file)
  
  
  ##########################################################
  # Set peak assay
  ##########################################################
  
  DefaultAssay(scRNA) <- "peaks"
  
  
  ##########################################################
  # Calculate region statistics
  ##########################################################
  
  scRNA <- RegionStats(
    object = scRNA,
    genome = BSgenome.Hsapiens.UCSC.hg38
  )
  
  
  ##########################################################
  # Link peaks to genes
  #
  # distance = 3 kb
  # genes are restricted to the DEGs
  ##########################################################
  
  scRNA <- LinkPeaks(
    object = scRNA,
    peak.assay = "peaks",
    expression.assay = "SCT",
    distance = 3000,
    genes.use = deg$gene
  )
  
  
  ##########################################################
  # Extract peak-to-gene links
  ##########################################################
  
  p2g_link <- as.data.frame(
    Links(scRNA)
  )
  
  
  ##########################################################
  # Multiple-testing correction
  ##########################################################
  
  p2g_link$fdr <- p.adjust(
    p2g_link$pvalue,
    method = "fdr"
  )
  
  
  ##########################################################
  # Keep significant peak-to-gene links
  ##########################################################
  
  p2g_link <- p2g_link %>%
    filter(fdr < 0.05)
  
  
  ##########################################################
  # Restrict links to DARs
  ##########################################################
  
  p2g_link <- p2g_link %>%
    filter(peak %in% dar$DAR)
  
  
  ##########################################################
  # Standardize column names
  ##########################################################

