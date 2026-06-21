# Microarray Differential Expression Analysis (Agilent Platform)

## Overview

This project presents a complete re-analysis of publicly available microarray gene expression data from the NCBI Gene Expression Omnibus (GEO) under accession **GSE251673**.

The dataset investigates differential gene expression in mouse skin samples exposed to UVB irradiation compared to non-irradiated controls. The analysis was performed using R and Bioconductor packages, with a focus on quality control, normalization, differential expression analysis, and data visualization.

This work is strictly a computational re-analysis of publicly available data and does not involve new experimental data generation.

---

## Dataset Information

- **GEO Accession:** GSE251673  
- **Platform:** GPL10787 (Agilent-028005 SurePrint G3 Mouse GE 8x60K Microarray)  
- **Organism:** *Mus musculus*  
- **Experimental Design:**  
  - Control group (no UVB exposure): 3 samples  
  - UVB-treated group: 3 samples  

---

## Objectives

- Quality control of raw microarray intensity data  
- Background correction and normalization  
- Identification of differentially expressed genes (DEGs)  
- Visualization of expression patterns and sample clustering  
- Biological comparison between UVB-exposed and control skin samples  

---

## Pipeline Overview

### 1. Data Acquisition
- Downloaded raw data from GEO using `GEOquery`
- Extracted Agilent `.txt` expression files

### 2. Preprocessing
- Background correction using **normexp method**
- Quantile normalization using `limma`
- Log2 transformation applied during QC steps

### 3. Quality Control
- Histogram analysis of raw and normalized intensities  
- Boxplots for expression distribution  
- Density plots for distribution comparison  
- Hierarchical clustering for sample similarity  

### 4. Probe Summarization
- Aggregation of probe-level data using `avereps`

### 5. Differential Expression Analysis
- Linear modeling using `limma`
- Empirical Bayes moderation
- Contrasts: UVB-treated vs control
- DEGs ranked by adjusted p-value (FDR)

### 6. Visualization
- Volcano plot (logFC vs adjusted p-value)
- PCA analysis (sample clustering)
- Heatmap of top 100 DEGs
- Correlation heatmap of samples

---

## Key R Packages Used

- GEOquery  
- limma  
- AgiMicroRna  
- R.utils  
- EnhancedVolcano  
- ggplot2  
- factoextra  
- pheatmap  
- RColorBrewer  
- gplots  

---

## Output Files

The pipeline generates:

- Normalized expression matrix  
- Differential expression results table  
- Top 100 DEGs matrix  
- QC plots (histogram, boxplot, density, clustering)  
- Volcano plot  
- PCA plot  
- Heatmaps  

---

## Biological Context

UVB radiation is a major environmental risk factor for skin damage and carcinogenesis. This dataset investigates UVB-induced transcriptional changes in mouse skin, with particular focus on identifying UVB-sensitive genes potentially involved in tumorigenesis and signaling pathway alterations.

---

## Notes

- This analysis is a **re-analysis of public data (GEO: GSE251673)**  
- No new experimental wet-lab data was generated  
- Probe-level data was used; gene-level summarization was performed computationally  
- Gene annotation depends on platform-provided metadata

---

## Reproducibility

To reproduce the analysis:

1. Clone repository  
2. Open R project  
3. Install required packages  
4. Run `analysis.R` script sequentially  

---

## Author

Bioinformatics re-analysis performed using R (limma-based workflow)

---

## License

For academic and research use only.