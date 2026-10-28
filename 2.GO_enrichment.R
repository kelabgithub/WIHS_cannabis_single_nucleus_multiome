# ============================================================
# GO Biological Process enrichment analysis
# of age- and cocaine-adjusted single-cell DEGs
#
# Comparison: CBU vs NonCBU
# DEG criteria: FDR < 0.05 and |log2FC| > 0.15
# ============================================================

library(readxl)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(writexl)

# ============================================================
# Cell types
# ============================================================

cell_type <- c(
    "CD4+ T cells",
    "CD8+ T cells",
    "B cells",
    "NK cells",
    "Classical monocytes",
    "Non-classical monocytes"
)

# ============================================================
# GO Biological Process enrichment
# ============================================================

for (ct in cell_type) {

    cat("\n========================================\n")
    cat("Processing:", ct, "\n")
    cat("========================================\n")

    # --------------------------------------------------------
    # Read DEG results
    # --------------------------------------------------------

    deg_file <- file.path(
        deg_dir,
        paste0(
            "DEG_mast_fdr0.05_fc0.15_adjust_age_cocaine_CBU_",
            ct,
            ".xlsx"
        )
    )

    deg <- read_excel(deg_file)

    # --------------------------------------------------------
    # Extract gene symbols
    # --------------------------------------------------------

    genes <- deg %>%
        filter(!is.na(gene)) %>%
        pull(gene) %>%
        unique()

    cat("Number of DEGs:", length(genes), "\n")

    # --------------------------------------------------------
    # Convert SYMBOL to ENTREZID
    # --------------------------------------------------------

    gene_df <- bitr(
        genes,
        fromType = "SYMBOL",
        toType = "ENTREZID",
        OrgDb = org.Hs.eg.db
    )

    gene_df <- gene_df %>%
        distinct(ENTREZID, .keep_all = TRUE)

    cat(
        "Genes mapped to Entrez IDs:",
        nrow(gene_df),
        "\n"
    )

    # --------------------------------------------------------
    # GO Biological Process enrichment
    # --------------------------------------------------------

    ego <- enrichGO(
        gene = gene_df$ENTREZID,
        OrgDb = org.Hs.eg.db,
        keyType = "ENTREZID",
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.05,
        readable = TRUE
    )

  
}



