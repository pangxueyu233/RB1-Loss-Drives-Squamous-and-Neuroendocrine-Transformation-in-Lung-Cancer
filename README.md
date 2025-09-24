# **EGFR-TKI-Induced Lineage Plasticity via RB1 Loss Drives Squamous and Neuroendocrine Transformation in Lung Cancer** 

This page recorded the codes and data used and mentioned in [*xxx*](XXX). And you could downloaded this paper by clicking [here](pdf/XXX)

![image-20250917121954386](./README.assets/image-20250917121954386.png)

**Abstract**

Histologic transformation is a major resistance mechanism to EGFR-TKIs in lung adenocarcinoma (LUAD), though sequential transformation to multiple subtypes remains rare and poorly understood. Here, we document through multi-region longitudinal sequencing a unique case of advanced *EGFR*-mutant LUAD that underwent biphasic transformation—first to squamous cell carcinoma (SqCC) and subsequently to small cell lung cancer (SCLC)—following extended TKI exposure. Using multi-region longitudinal sequencing, we identified persistent *RB1* loss and eventual disappearance of the original *EGFR* mutation, representing a novel evolutionary pattern. We demonstrate that SqCC transformation was driven by acquired *PTEN/PIK3CA* mutations and *NOTCH* hyperactivation, while SCLC conversion exhibited *NOTCH* suppression and *ASCL1*-mediated neuroendocrine differentiation. Single-cell analysis further uncovered an immune-cold microenvironment and marked calcium signaling activation in SCLC, suggesting therapeutic potential for calcium channel blockers. Based on these findings, we propose a dual-fate model wherein *RB1* loss enables lineage plasticity and *NOTCH* signaling dictates squamous versus neuroendocrine fate. This study provides new insights into treatment-resistant lung cancer evolution and identifies subtype-specific therapeutic vulnerabilities.

# **1. Codes of analyzing and visualization**

**Introduction to Our Script Compilation for Analysis**

Targeted therapy with EGFR tyrosine kinase inhibitors (EGFR-TKIs) has dramatically improved outcomes for patients with *EGFR*-mutant lung adenocarcinoma (LUAD). Nevertheless, acquired resistance remains inevitable, and histologic transformation has emerged as one of the most challenging resistance mechanisms. While transformation from LUAD to either squamous cell carcinoma (SqCC) or small cell lung cancer (SCLC) has been documented, sequential evolution into multiple histologic subtypes within the same patient is exceedingly rare and poorly understood.

Here, we report a unique case of advanced *EGFR*-mutant LUAD that underwent biphasic histologic transformation—first into SqCC and subsequently into SCLC—following prolonged TKI exposure. Through multi-region longitudinal sequencing, we uncovered a novel evolutionary trajectory characterized by persistent *RB1* loss, loss of the founding *EGFR* mutation, and dynamic remodeling of the *NOTCH* signaling axis. Functional analyses further revealed that SqCC transformation was associated with *PTEN/PIK3CA* alterations and *NOTCH* activation, whereas SCLC conversion was marked by *NOTCH* suppression and *ASCL1*-driven neuroendocrine fate commitment.

To further dissect the cellular states and therapeutic vulnerabilities underlying the SCLC component, we applied single-cell RNA sequencing (scRNA-seq) to a 2024 chest wall metastasis specimen. This approach revealed an immune-cold tumor microenvironment and pronounced calcium signaling activation, pointing to potential benefit from calcium channel blockade.

In this repository, we provide the computational framework supporting these findings. The scripts are organized into modular chapters spanning raw data preprocessing, single-cell quality control, dimensionality reduction, clustering, and immune cell annotation. This reproducible workflow not only enables detailed dissection of tumor–immune interactions in this case but also provides a scalable platform for analyzing additional datasets and exploring resistance evolution in lung cancer more broadly.

- **[Chapter 0](Chapter0.md): Pre-processing of scRNA data**
  - This chapter includes scripts for initial processing of scRNA-seq datasets, such as file organization, Cell Ranger count and extraction of gene expression matrices.
- **[Chapter 1](Chapter1.md): scRNA-seq Analysis**
  - This section presents the full scRNA-seq analysis workflow, including data filtering (via `miQC`), normalization, dimensionality reduction (UMAP, tSNE, PHATE, ForceAtlas2), unsupervised clustering, and manual annotation using curated marker gene panels. 
  


This curated pipeline enables in-depth characterization of immune cell populations in the lung microenvironment and facilitates comparison across immunization strategies and genetic backgrounds.

# **2. Raw data and Processed Data download**

- **Description**: This section includes all the raw FASTQ files and the output files from Cell Ranger from our study. These files are crucial for in-depth data analysis and understanding the sequencing results from single-cell RNA.

- **Download**: You can access and download these files from the [GEO GSE279004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279004).

Below is a detailed annotation of the file structure and contents:

```shell
.
└── [   61]  Aden2SCLC
    ├── [   27]  Processed_datafiles
    │   └── [  154]  scRNA
    │       ├── [ 320M]  Aden2SCLC_scRNA.tar.gz
    │       ├── [   57]  Aden2SCLC_scRNA.tar.gz.md5
    │       ├── [ 654M]  Aden2SCLC_scRNA.v1.rds
    │       └── [   57]  Aden2SCLC_scRNA.v1.rds.md5
    └── [   27]  raw_data
        └── [  178]  scRNA
            ├── [  11G]  LC_1_S1_L001_R1_001.fastq.gz
            ├── [   63]  LC_1_S1_L001_R1_001.fastq.gz.md5
            ├── [  25G]  LC_1_S1_L001_R2_001.fastq.gz
            └── [   63]  LC_1_S1_L001_R2_001.fastq.gz.md5
5 directories, 8 files
```

- Contents
  - Each `_RNA.tar.gz` file includes the filtered_feature_bc_matrix output and loupe file from the Cell Ranger count model.
  - R Data Files Generated in This Study

# **Citation**

Our paper has been published in [*XXXX*](). For further reference and details, you can access the publication at the provided link.

The raw data supporting the findings of this study can be downloaded from the following repositories:

- **GEO Database**: Access our dataset by visiting [GEO GSExxx](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=xxx). This link will take you directly to the dataset's page.