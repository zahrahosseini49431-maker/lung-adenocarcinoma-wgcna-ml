
setwd('D:/H/lung-adenocarcinoma-wgcna-ml/R')

# ==============================================================================
# Data Integration + ComBat Batch Correction
# ==============================================================================

library(preprocessCore)
library(sva)
library(limma)

# Load normalized datasets (from previous preprocessing)
# final_GSE10072_qn, final_GSE40791_qn, final_GSE68465_log2, final_GSE32863_filtered

# Find shared genes
shared_genes1 <- intersect(rownames(final_GSE32863_filtered), rownames(final_GSE68465_log2))
shared_genes2 <- intersect(rownames(final_GSE10072_qn), rownames(final_GSE40791_qn))
final_shared_genes <- intersect(shared_genes1, shared_genes2)

# Subset
final_sub_GSE10072 <- final_GSE10072_qn[rownames(final_GSE10072_qn) %in% final_shared_genes, ]
final_sub_GSE32863 <- final_GSE32863_filtered[rownames(final_GSE32863_filtered) %in% final_shared_genes, ]
final_sub_GSE68465 <- final_GSE68465_log2[rownames(final_GSE68465_log2) %in% final_shared_genes, ]
final_sub_GSE40791 <- final_GSE40791_qn[rownames(final_GSE40791_qn) %in% final_shared_genes, ]

# Merge
Merging_tables <- cbind(final_sub_GSE10072, final_sub_GSE32863,
                        final_sub_GSE40791, final_sub_GSE68465)

# Metadata
Merging_Metadata <- rbind(final_Metadata_GSE10072, final_Metadata_GSE32863,
                          final_Metadata_GSE40791, final_Metadata_GSE68465)

# Alignment
selected <- intersect(colnames(Merging_tables), Merging_Metadata$ID)
select_Merging_tables <- Merging_tables[, selected]
Merging_Metadata <- Merging_Metadata[match(colnames(select_Merging_tables), Merging_Metadata$ID), ]

# ComBat
mod <- model.matrix(~ TYPE, data = Merging_Metadata)
expr_combat <- ComBat(
  dat       = as.matrix(select_Merging_tables),
  batch     = Merging_Metadata$Platforms,
  mod       = mod,
  par.prior = TRUE
)

write.table(expr_combat, "expr_combat.txt", quote = FALSE, sep = "\t")
write.table(Merging_Metadata, "Merging_Metadata.txt", quote = FALSE, sep = "\t")