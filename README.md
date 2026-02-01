# ESCC Proteomics Analysis Code

This repository contains custom R scripts used for data processing, statistical analysis,
and figure generation in the study:

**“Proteomic analysis across Healthy–NAT–Tumor tissues uncovers clinically relevant biological events in esophageal squamous cell carcinoma.”**

---

## Description

All analyses were performed using a unified R script (`analysis_pipeline.R`), which includes:

- Processing and quality assessment of TMT-based proteomic data
- Differential expression analysis and functional enrichment analyses
- NAT-based proteomic subtype identification
- NAT-based immune subtype analysis
- Analysis of eight protein expression modes across Healthy, NAT, and Tumor tissues
- Construction and performance evaluation of prognostic models 

---

## Environment

- **R version** ≥ 4.4.0

---

## Main R Packages

- cluster  
- clusterProfiler  
- ConsensusClusterPlus  
- corrplot  
- DOSE  
- dplyr  
- enrichplot  
- eulerr  
- fmsb  
- ggplot2  
- ggbiplot  
- ggnewscale  
- ggpmisc  
- ggpubr  
- ggsankey  
- ggsci  
- glmnet  
- GSEABase  
- GSVA  
- gplots  
- gridExtra  
- limma  
- msigdbr  
- org.Hs.eg.db  
- pathview  
- pheatmap  
- RColorBrewer  
- readxl  
- ROCR  
- scales  
- survival  
- survcomp  
- survminer  
- tidyverse  
- timeROC  
- VennDiagram  
- WGCNA  
- xCell  

---

## Data Availability Notes

This repository contains **analysis code only**.

- Processed proteomic data are provided in the **Supplementary Tables** of the manuscript.
- Raw or intermediate data may be obtained from the corresponding author upon
  reasonable request, subject to institutional and ethical approvals.
- Users wishing to run the pipeline may replace input files with their own data,
  following the documented data structure in the script.