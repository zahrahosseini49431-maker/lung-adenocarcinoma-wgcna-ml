# Lung Adenocarcinoma Classification via WGCNA and Machine Learning

## Overview
Integrated multi-platform transcriptomic data (microarray + RNA-seq) to identify a 12-gene diagnostic signature for lung adenocarcinoma (LUAD) and built a Random Forest classifier validated on an independent TCGA-LUAD cohort.

## Pipeline
1. Data integration (GPL96, GPL570, RNA-seq) + ComBat batch correction
2. WGCNA co-expression module identification (power = 16)
3. KEGG/GO/Reactome enrichment and hub gene selection (kME)
4. Machine learning models: Random Forest, k-TSP, XGBoost, Elastic Net
5. External validation on TCGA-LUAD (n=599)

## Key Results
- **AUC = 0.971** (Random Forest, TCGA-LUAD)
- **Sensitivity = 0.926**, **Specificity = 0.915** (threshold 0.70)
- **No overfitting** (Learning Curve Gap = 0.009)
- **5-fold CV AUC = 0.992 ± 0.010**
- 12-gene panel across 6 biological pathways

## Requirements
- R ≥ 4.2 (Bioconductor: TCGAbiolinks, WGCNA, sva, clusterProfiler, org.Hs.eg.db)
- Python ≥ 3.10 (scikit-learn, xgboost, pandas, matplotlib, seaborn)

## Data Availability
TCGA-LUAD: https://portal.gdc.cancer.gov/
GEO: GSE10072, GSE40791, GSE68465, GSE32863

## License
CC-BY-NC-4.0