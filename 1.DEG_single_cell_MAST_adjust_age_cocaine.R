# Single-cell differential expression analysis using MAST
# Comparison: Cannabis users (CBU) vs. non-users (NonCBU)
# Covariates: Age and cocaine use

library(Seurat)

# Set the identity class to major cell type × cannabis-use group
scRNA_annotated$cell_type_cbu <- paste(
  scRNA_annotated$Major_type,
  scRNA_annotated$Cannabis_use,
  sep = "_"
)

Idents(scRNA_annotated) <- "cell_type_cbu"

# Prepare SCT assay for differential expression analysis
scRNA_annotated <- PrepSCTFindMarkers(
  scRNA_annotated,
  assay = "SCT",
  verbose = TRUE
)

# Obtain major cell types
cell_types <- unique(as.character(scRNA_annotated$Major_type))

# Run MAST separately for each major cell type
for (cell_type in cell_types) {

  # Compare cannabis users with non-users
  deg <- FindMarkers(
    object = scRNA_annotated,
    ident.1 = paste0(cell_type, "_CBU"),
    ident.2 = paste0(cell_type, "_NonCBU"),
    assay = "SCT",
    slot = "data",
    fc.slot = "data",
    test.use = "MAST",
    logfc.threshold = 0,
    min.pct = 0.1,
    latent.vars = c("Age", "Cocaine_use"),
    verbose = FALSE
  )

  # Adjust P values for multiple testing
  deg$FDR <- p.adjust(
    deg$p_val,
    method = "fdr"
  )

  # Define differentially expressed genes
  deg_sig <- deg[
    deg$FDR < 0.05 &
    abs(deg$avg_log2FC) > 0.15,
  ]

}

