############################################################
# Enhancer-associated peak-to-gene linkage analysis

# Genome: hg38
############################################################


############################################################
# 1. Load packages
############################################################

library(readxl)
library(writexl)
library(dplyr)
library(tidyr)
library(Seurat)
library(Signac)
library(BSgenome.Hsapiens.UCSC.hg38)
library(ChIPseeker)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)
library(GenomicRanges)


############################################################
# 2. Define input and output directories
############################################################

deg_dir <- "results/sc_DEG"
dar_dir <- "results/DAR"
scrna_dir <- "data/peak_to_gene_objects"
coaccess_dir <- "results/coaccessibility"

output_dir <- "results/peak2gene_link"

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}


############################################################
# 3. Define cell types
############################################################

cell_type <- c(
  "B cells",
  "CD8+ T cells",
  "NK cells",
  "CD4+ T cells",
  "Non-classical monocytes",
  "Classical monocytes",
  "cDC"
)


############################################################
# 4. Genome annotation database
############################################################

txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene


############################################################
# 5. Run enhancer-associated peak-to-gene analysis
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
  # Read co-accessibility results
  ##########################################################
  
  conns_file <- file.path(
    coaccess_dir,
    paste0(
      "conns_all_",
      current_cell_type,
      ".txt"
    )
  )
  
  conns <- read.table(
    conns_file,
    header = TRUE
  )
  
  
  ##########################################################
  # 6. Filter co-accessible peak pairs

  ##########################################################
  
  conns <- conns %>%
    filter(
      abs(coaccess) > 0.01,
      Peak2 %in% dar$DAR
    )
  
  
  ##########################################################
  # 7. Extract Peak1 and annotate genomic regions
  ##########################################################
  
  peak1 <- data.frame(
    Peak1 = unique(conns$Peak1)
  )
  
  dar_data <- peak1 %>%
    separate(
      Peak1,
      into = c("chr", "start", "end"),
      sep = "-",
      convert = TRUE
    )
  
  ##########################################################
  # Create GRanges object for Peak1
  ##########################################################
  
  gr <- GRanges(
    seqnames = dar_data$chr,
    ranges = IRanges(
      start = dar_data$start,
      end = dar_data$end
    )
  )
  
  
  ##########################################################
  # 8. Annotate Peak1 relative to genes/TSS
  #
  # Promoter defined as ±3 kb around TSS
  ##########################################################
  
  peakAnno <- annotatePeak(
    peak = gr,
    tssRegion = c(-3000, 3000),
    TxDb = txdb,
    annoDb = "org.Hs.eg.db"
  )
  
  
  anno_peak <- as.data.frame(peakAnno)
  
  
  ##########################################################
  # Extract broad genomic annotation category
  ##########################################################
  
  anno_peak$Region <- sapply(
    anno_peak$annotation,
    function(x) {
      strsplit(x, split = " \\(|\\(")[[1]][1]
    }
  )
  
  ##########################################################
  # Reconstruct peak coordinates
  ##########################################################
  
  anno_peak$peak <- paste(
    anno_peak$seqnames,
    anno_peak$start,
    anno_peak$end,
    sep = "-"
  )
  
  
  ##########################################################
  # 9. Keep promoter Peak1 regions
  ##########################################################
  
  anno_peak <- anno_peak %>%
    filter(
      Region == "Promoter"
    )
  
  
  ##########################################################
  # Restrict co-accessibility pairs to promoter Peak1
  ##########################################################
  
  conns <- conns %>%
    filter(
      Peak1 %in% anno_peak$peak
    )
  
  
  ##########################################################
  # 10. Calculate peak-to-gene links
  ##########################################################
  
  DefaultAssay(scRNA) <- "peaks"
  
  
  scRNA <- RegionStats(
    object = scRNA,
    genome = BSgenome.Hsapiens.UCSC.hg38
  )
  
  
  scRNA <- LinkPeaks(
    object = scRNA,
    peak.assay = "peaks",
    expression.assay = "SCT",
    min.distance = 3000,
    genes.use = deg$gene
  )
  
  
  ##########################################################
  # Extract peak-to-gene links
  ##########################################################
  
  p2g_link <- as.data.frame(
    Links(scRNA)
  )
  
  
  ##########################################################
  # 11. Multiple-testing correction
  ##########################################################
  
  p2g_link$fdr <- p.adjust(
    p2g_link$pvalue,
    method = "fdr"
  )
  
  
  ##########################################################
  # Keep significant peak-to-gene links
  ##########################################################
  
  p2g_link <- p2g_link %>%
    filter(
      fdr < 0.05
    )
  
  
  ##########################################################
  # 12. Keep links involving DAR Peak2
  ##########################################################
  
  p2g_link <- p2g_link %>%
    filter(
      peak %in% conns$Peak2
    )
  
  
  ##########################################################
  # 13. Match promoter peaks to genes
  ##########################################################
  
  gene_promoter <- anno_peak %>%
    select(
      SYMBOL,
      peak
    ) %>%
    rename(
      gene = SYMBOL,
      promoter = peak
    ) %>%
    distinct()
  
  
  p2g_link <- p2g_link %>%
    inner_join(
      gene_promoter,
      by = "gene"
    )
  
  
  ##########################################################
  # 14. Create peak-pair identifiers
  ##########################################################
  
  conns <- conns %>%
    mutate(
      peak_pair = paste(
        Peak1,
        Peak2,
        sep = "+"
      )
    )
  
  
  p2g_link <- p2g_link %>%
    mutate(
      promoter_enhancer = paste(
        promoter,
        peak,
        sep = "+"
      )
    )
  
  
  ##########################################################
  # 15. Keep links supported by co-accessibility
  ##########################################################
  
  p2g_link <- p2g_link %>%
    filter(
      promoter_enhancer %in% conns$peak_pair
    )
  
  
 
}


