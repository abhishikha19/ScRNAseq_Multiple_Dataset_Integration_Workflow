# 🧬 Single-Cell RNA-seq Integration & Batch Correction (Seurat)

## 📌 Overview
This project implements a complete single-cell RNA-seq (scRNA-seq) integration workflow using the Seurat (R) package to:

- Integrate multiple datasets across patients/samples  
- Correct batch effects  
- Identify cell populations  
- Explore tumor heterogeneity  

The analysis is based on hepatoblastoma scRNA-seq data (NCBI GEO: GSE180665).

---

## 🎯 Objectives

- Identify distinct cell populations in tumor samples  
- Understand gene expression patterns  
- Study intra-tumor heterogeneity  
- Integrate multi-sample datasets  
- Correct batch effects across patients  

---

## 🚀 Key Features

- Multi-sample scRNA-seq integration  
- Batch correction using Seurat anchors (CCA)  
- End-to-end pipeline (QC → clustering → UMAP → integration)  
- Visualization before vs after integration  
- Fully reproducible workflow  

---

## 📁 Project Structure

.
├── SS.R
├── data/
├── results/
└── README.md

---

## 🛠️ Requirements

```r
install.packages("Seurat")
install.packages("tidyverse")
install.packages("ggplot2")
install.packages("gridExtra")
```

---

## ▶️ How to Run

```r
source("SS.R")
```

---

## 🔬 Workflow Steps

1. Data Loading  
2. Data Merging  
3. Metadata Processing  
4. Quality Control  
5. Preprocessing  
6. Visualization  
7. Integration  
8. Post-Integration Analysis  

---

## 📈 Output

- UMAP plots  
- Cluster visualization  
- Batch correction results  

---

## 👩‍💻 Author

Abhishikha Sharma  

---

## 📜 License

MIT License
