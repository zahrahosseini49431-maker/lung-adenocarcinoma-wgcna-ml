
# ==============================================================================
# WGCNA: Module Identification
# ==============================================================================

library(WGCNA)
library(matrixStats)

allowWGCNAThreads()

# Load ComBat-corrected data
expr_combat <- read.table("expr_combat.txt", header = TRUE, sep = "\t", row.names = 1)
metadata <- read.table("Merging_Metadata.txt", header = TRUE, sep = "\t")

# Align
common_samples <- intersect(colnames(expr_combat), metadata[, 1])
expr_combat <- expr_combat[, common_samples]
metadata <- metadata[match(common_samples, metadata[, 1]), ]
rownames(metadata) <- metadata[, 1]

# Outlier removal (95% relative height cutoff per platform)
global_cut_fraction <- 0.95
keep_samples_list <- c()
platforms <- unique(metadata$Platforms)

for(p in platforms){
  samples_in_platform <- rownames(metadata[metadata$Platforms == p, ])
  if(length(samples_in_platform) > 1){
    platform_data <- t(expr_combat[, samples_in_platform])
    sample_dist <- dist(platform_data, method = "euclidean")
    sample_clust <- hclust(sample_dist, method = "average")
    max_h <- max(sample_clust$height)
    cut_h <- global_cut_fraction * max_h
    clusters <- cutree(sample_clust, h = cut_h)
    tab <- table(clusters)
    main_cluster <- names(tab)[which.max(tab)]
    valid_samples <- names(clusters[clusters == main_cluster])
    keep_samples_list <- c(keep_samples_list, valid_samples)
  }
}

expr_combat_filtered <- expr_combat[, keep_samples_list]
metadata_filtered <- metadata[keep_samples_list, ]

# Transpose for WGCNA (samples in rows, genes in columns)
datExpr <- t(expr_combat_filtered)

# MAD filter (remove 10% low-variance genes)
gene_mad <- rowMads(t(datExpr))
keep_mad <- is.finite(gene_mad) & gene_mad > quantile(gene_mad, 0.10, na.rm = TRUE)
datExpr_f <- datExpr[, keep_mad]

# Soft threshold
powers <- 1:20
sft <- pickSoftThreshold(datExpr_f, powerVector = powers,
                         verbose = 5, networkType = "signed")
best_power <- sft$powerEstimate

# Network construction
net <- blockwiseModules(
  datExpr_f,
  power = best_power,
  networkType = "signed",
  TOMType = "signed",
  minModuleSize = 30,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs = FALSE,
  verbose = 3
)

module_labels <- net$colors

# MEs
MEs <- moduleEigengenes(datExpr_f, module_labels)$eigengenes
MEs <- orderMEs(MEs)

# Save
write.table(data.frame(Gene = colnames(datExpr_f), Module = module_labels),
            "WGCNA_modules.txt", quote = FALSE, sep = "\t", row.names = FALSE)
write.table(MEs, "WGCNA_MEs.txt", quote = FALSE, sep = "\t")