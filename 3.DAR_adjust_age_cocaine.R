library(Seurat)
library(dplyr)
library(writexl)

############################################################
# 1. Define cell type order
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
# 2. Define cell type and cannabis-use identities
############################################################

scRNA_annotated$cell_type_cbu <- paste(
  scRNA_annotated$Major_type,
  scRNA_annotated$Cannabis_use,
  sep = "_"
)

Idents(scRNA_annotated) <- "cell_type_cbu"


############################################################
# 3. Differential accessibility analysis
#    CBU vs NonCBU within each cell type
############################################################

dar_list <- list()

for (i in seq_along(cell_type)) {
  
  current_cell_type <- cell_type[i]
  
  message("Analyzing: ", current_cell_type)
  
  da_peaks <- FindMarkers(
    object = scRNA_annotated,
    ident.1 = paste0(current_cell_type, "_CBU"),
    ident.2 = paste0(current_cell_type, "_NonCBU"),
    slot = "data",
    fc.slot = "data",
    logfc.threshold = 0,
    min.pct = 0.1,
    test.use = "LR",
    assay = "peaks",
    latent.vars = c(
      "Age",
      "nCount_peaks",
      "Cocaine_use"
    ),
    verbose = FALSE
  )
  
  
  ##########################################################
  # 4. Multiple-testing correction
  ##########################################################
  
  da_peaks$fdr <- p.adjust(
    da_peaks$p_val,
    method = "fdr"
  )
  
  
  ##########################################################
  # 5. Add peak ID
  ##########################################################
  
  da_peaks$DAR <- rownames(da_peaks)
  
  
  ##########################################################
  # 6. Filter significant DARs
  #    FDR < 0.05 and |log2FC| > 0.15
  ##########################################################
  
  da_peaks <- da_peaks %>%
    filter(
      fdr < 0.05,
      abs(avg_log2FC) > 0.15
    )
  
  
  ##########################################################
  # 7. Store results
  ##########################################################
  
  da_peaks$cell_type <- current_cell_type
  
  dar_list[[current_cell_type]] <- da_peaks
}



