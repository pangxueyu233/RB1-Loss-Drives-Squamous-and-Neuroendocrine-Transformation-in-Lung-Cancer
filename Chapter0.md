# Chapter 0: Pre-processing of scRNA data

This chapter includes scripts for initial processing of scRNA-seq datasets, such as file organization, Cell Ranger count and extraction of gene expression matrices.

~~~R
mkdir -p ./workshop/Aden2SCLC/scRNA
cd ./workshop/Aden2SCLC/scRNA/
./programme/cellranger-7.2.0/bin/cellranger count \
--id=Aden2SCLC1 --localcores 20 --sample=LC_1 --nosecondary --include-introns true \
--transcriptome=./programme/genome_index/refdata-cellranger-arc-GRCh38-2020-A-2.0.0 \
--fastqs=/workdir/Omics/scRNA/SCLC/user96493/LC-X20241111024-10X单细胞转录组测序+星云分析/2024-12-09_10:39:29/Data/CleanData/LC_1/
~~~

