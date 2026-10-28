# ============================================================
# Differential chromVAR motif activity analysis
#
# Compare motif activity between CBU and NonCBU cells
# within each major cell type.

# -----------------------------
# 1. Load packages
# -----------------------------

library(Seurat)
library(Signac)
library(JASPAR2020)
library(TFBSTools)
library(BSgenome.Hsapiens.UCSC.hg38)
library(ggplot2)
library(patchwork)
library(readxl)


# -----------------------------
# 2. Input / output settings
# -----------------------------

# Modify these paths for your local environment
input_file <- "path/to/scRNA_annotated.rds"
output_dir <- "results/chromVAR"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


# -----------------------------
# 3. Load Seurat object
# -----------------------------

scRNA_annotated <- readRDS(input_file)

DefaultAssay(scRNA_annotated) <- "peaks"


# -----------------------------
# 4. Define cell types
# -----------------------------

cell_types <- unique(as.character(scRNA_annotated$Major_type))


# -----------------------------
# 5. Load JASPAR motif matrix
# -----------------------------

pfm <- getMatrixSet(
  x = JASPAR2020,
  opts = list(
    species = 9606,
    all_versions = FALSE
  )
)


# -----------------------------
# 6. Run chromVAR analysis
# -----------------------------

differential_activity_list <- list()


for (cell_type in cell_types) {

  message("Processing: ", cell_type)


  # ---------------------------
  # Subset cells
  # ---------------------------

  sub_scRNA <- subset(
    scRNA_annotated,
    subset = Major_type == cell_type
  )


  # ---------------------------
  # Define comparison groups
  # ---------------------------

  sub_scRNA$cell_type_cbu <- paste(
    sub_scRNA$Major_type,
    sub_scRNA$Cannabis_use,
    sep = "_"
  )

  Idents(sub_scRNA) <- "cell_type_cbu"


  # ---------------------------
  # Add motif information
  # ---------------------------

  sub_scRNA <- AddMotifs(
    object = sub_scRNA,
    genome = BSgenome.Hsapiens.UCSC.hg38,
    pfm = pfm
  )


  # ---------------------------
  # Calculate chromVAR activity
  # ---------------------------

  sub_scRNA <- RunChromVAR(
    object = sub_scRNA,
    genome = BSgenome.Hsapiens.UCSC.hg38
  )


  DefaultAssay(sub_scRNA) <- "chromvar"


  # ---------------------------
  # Define identities
  # ---------------------------

  cbu_id <- paste0(cell_type, "_CBU")
  noncbu_id <- paste0(cell_type, "_NonCBU")


  # Check whether both groups are present
  if (!all(c(cbu_id, noncbu_id) %in% levels(Idents(sub_scRNA)))) {

    warning(
      "Skipping ", cell_type,
      ": CBU or NonCBU group is missing."
    )

    next
  }


  # ---------------------------
  # Differential motif activity
  # ---------------------------

  differential_activity <- FindMarkers(
    object = sub_scRNA,
    ident.1 = cbu_id,
    ident.2 = noncbu_id,
    mean.fxn = rowMeans,
    test.use = "LR",
    latent.vars = c(
      "nCount_peaks",
      "Cocaine_use"
    ),
    verbose = FALSE
  )


  # ---------------------------
  # Add motif names and FDR
  # ---------------------------

  differential_activity$motif <- rownames(
    differential_activity
  )

  differential_activity$fdr <- p.adjust(
    differential_activity$p_val,
    method = "fdr"
  )


  # ---------------------------
  # Store results
  # ---------------------------

}





