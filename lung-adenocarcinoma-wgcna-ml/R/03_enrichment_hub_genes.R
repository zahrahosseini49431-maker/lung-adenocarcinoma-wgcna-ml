
# ==============================================================================
# Enrichment + Hub Gene Selection
# ==============================================================================

library(clusterProfiler)
library(org.Hs.eg.db)

# Load WGCNA results
module_labels <- read.table("WGCNA_modules.txt", header = TRUE, sep = "\t")
MEs <- read.table("WGCNA_MEs.txt", header = TRUE, sep = "\t", row.names = 1)

# Correlation of MEs with phenotype
metadata_wgcna <- metadata_filtered[rownames(MEs), ]
pheno <- ifelse(metadata_wgcna$TYPE == "Tumor", 1, 0)
MEs_cor <- cor(MEs, pheno, use = "p")
MEs_pval <- corPvalueStudent(MEs_cor, nrow(MEs))

ME_cor_table <- data.frame(
  Module = rownames(MEs_cor),
  Cor    = round(MEs_cor[, 1], 3),
  Pvalue = signif(MEs_pval[, 1], 3)
)
ME_cor_table <- ME_cor_table[order(-abs(ME_cor_table$Cor)), ]

# Significant modules
sig_modules <- as.numeric(gsub("ME", "", ME_cor_table$Module[ME_cor_table$Pvalue < 0.05]))
sig_modules <- sig_modules[sig_modules != 0]

# kME
kME <- signedKME(datExpr_f, MEs)

# KEGG enrichment
enrich_results <- list()
for(m in sig_modules){
  genes_m <- names(module_labels[module_labels == m])
  ek <- enrichKEGG(gene = genes_m, organism = "hsa",
                   keyType = "ncbi-geneid",
                   pvalueCutoff = 0.05, qvalueCutoff = 0.2)
  enrich_results[[paste0("Module_", m)]] <- ek
}

# Hub genes (2 per module, top pathway)
sig_modules <- sig_modules[sig_modules != 8]
hub_rows <- list()
for(m in sig_modules){
  ek <- enrich_results[[paste0("Module_", m)]]
  if(is.null(ek) || nrow(as.data.frame(ek)) == 0) next
  df <- as.data.frame(ek)
  genes_m <- names(module_labels[module_labels == m])
  kme_col <- paste0("kME", m)
  kme_m <- kME[genes_m, kme_col, drop = TRUE]
  names(kme_m) <- genes_m
  kme_m <- kme_m[is.finite(kme_m)]
  top2 <- names(sort(kme_m, decreasing = TRUE))[1:2]
  for(g in top2){
    hub_rows[[length(hub_rows) + 1]] <- data.frame(
      Module = m, PathwayID = df$ID[1], Pathway = df$Description[1],
      Gene = g, kME = round(kme_m[g], 4)
    )
  }
}
hub_table <- do.call(rbind, hub_rows)
write.table(hub_table, "Hub_Genes_per_Module_Pathway.txt",
            quote = FALSE, sep = "\t", row.names = FALSE)