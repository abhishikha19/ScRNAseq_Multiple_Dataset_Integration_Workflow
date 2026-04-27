# Single-Cell RNA-seq Integration & Batch Correction (Seurat)

## Overview
This project implements a complete single-cell RNA-seq (scRNA-seq) integration workflow using the Seurat (R) package to:

- Integrate multiple datasets across patients/samples  
- Correct batch effects  
- Identify cell populations  
- Explore tumor heterogeneity  

The analysis is based on hepatoblastoma scRNA-seq data (NCBI GEO: GSE180665).

## Objectives

- Identify distinct cell populations in tumor samples  
- Understand gene expression patterns  
- Study intra-tumor heterogeneity  
- Integrate multi-sample datasets  
- Correct batch effects across patients  

## Key Features

- Multi-sample scRNA-seq integration  
- Batch correction using Seurat anchors (CCA)  
- End-to-end pipeline (QC → clustering → UMAP → integration)  
- Visualization before vs after integration  
- Fully reproducible workflow  

## R Package Requirements

```r
install.packages("Seurat")
install.packages("tidyverse")
install.packages("ggplot2")
install.packages("gridExtra")
```

## How to Run

```r
source("scRNA-seq_horizontal_integration.R")
```

## Workflow Steps

Step 1. Data Loading  
Step 2. Data Merging  
Step 3. Metadata Processing  
Step 4. Quality Control  
Step 5. Preprocessing  
Step 6. Visualization  
Step 7. Integration  
Step 8. Post-Integration Analysis  


## Output

- UMAP plots  
- Cluster visualization  
- Batch correction results  


## Author

Dr. Abhishikha Sharma  


## License

MIT License
