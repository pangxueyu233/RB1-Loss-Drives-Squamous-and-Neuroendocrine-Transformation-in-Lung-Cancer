# Chapter 1: scRNA-seq Analysis

This section presents the full scRNA-seq analysis workflow, including data filtering (via `miQC`), normalization, dimensionality reduction (UMAP, tSNE, PHATE, ForceAtlas2), unsupervised clustering, and manual annotation using curated marker gene panels. 

~~~r

suppressPackageStartupMessages({
    library(dplyr)
    library(Seurat)
    library(Matrix)
    library(proxy)
    library(gplots)
    library(Rtsne)
    library(densityClust)
    library(irlba)
    library(monocle)
    library(plyr)
    library(DOSE)
    library(clusterProfiler)
    library(topGO)
    library(pathview)
    library(AnnotationDbi)
    library(cowplot)
    library(ggplot2)
    library(velocyto.R)
    library(trqwe)
    library(Rsamtools)
    library(GenomicFeatures)
    library(GenomicAlignments)
    library(BiocParallel)
    library(pheatmap)
    library(RColorBrewer)
    library(PoiClaClu)
    library(org.Mm.eg.db)
    library(org.Hs.eg.db)
    library(DESeq2)
    library(data.table)
    library(stringr)
    library(iTALK)
    library(nichenetr)
    library(tidyr)
    library(GenomicRanges)
    library(viridis)
    library(chromVAR)
    library(ggpubr)
    library(corrplot)
    library(SingleCellExperiment)
    library(scater)
    library(flexmix)
    library(splines)
    library(biomaRt)
    library(miQC)
    library(scales)
    library(BuenColors)
    library(PCAtools)
    library(Seurat)
    library(SeuratData)
    library(SeuratWrappers)
    library(flexmix)
})
source("./code/log-summery/MyBestFunction_scRNA.R.v4.R")
library(future)
library(future.apply)
options(future.globals.maxSize = 200 * 1024^3)
plan("multicore", workers = 60)
plan()
require(rJava)
require(xlsx)

counts <- Read10X(data.dir = "./projects/SCLC/scRNA_patients/Aden2SCLC1/filtered_feature_bc_matrix")
colnames(counts) <- paste("Aden2SCLC1",colnames(counts),sep="_")
scRNA_scRNA <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200,project = "Aden2SCLC1")
mito.features <- grep(pattern = "^MT-", x = rownames(x = scRNA_scRNA), value = TRUE)
percent.mt <- Matrix::colSums(x = GetAssayData(object = scRNA_scRNA, slot = "counts")[mito.features,])/Matrix::colSums(x = GetAssayData(object = scRNA_scRNA, slot = "counts"))
scRNA_scRNA[["percent.mt"]] <- percent.mt
scRNA_scRNA <- RunMiQC(scRNA_scRNA, percent.mt = "percent.mt", nFeature_RNA = "nFeature_RNA", posterior.cutoff = 0.90, model.slot = "flexmix_model", model.type = "spline")
scRNA_scRNA_filter <- subset(scRNA_scRNA,miQC.keep=="keep")
scRNA_scRNA_filter$sample <- "Aden2SCLC1"

reticulate::use_python("/usr/local/python3.8/bin/python3.8", required=T)
library(reticulate)
library(ReductionWrappers)
library(s2a)
scRNA_scRNA_filter <- scRNA_scRNA_filter %>%
    NormalizeData(verbose = FALSE) %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 4000) %>% 
    ScaleData(verbose = TRUE)
scRNA_scRNA_filter1 <- scRNA_scRNA_filter %>% 
    RunPCA(pc.genes = scRNA_scRNA_filter@var.genes, npcs = 30, verbose = FALSE) %>% 
    RunUMAP(dims = 1:25) %>% 
    RunTSNE(dims = 1:25) %>% 
    FindNeighbors(dims = 1:25) %>% 
    FindClusters(resolution = c(0.1,0.2,0.4,1)) %>%
    DoopenTSNE(reduction_save = "openTSNE",dims_use = 1:25)
library(SCP)
scRNA_scRNA_filter1 <- RunLargeVis(scRNA_scRNA_filter1,reduction = "pca",dims = 1:25,assay = "RNA",reduction.name = "largevis",verbose = TRUE)
mcsaveRDS(scRNA_scRNA_filter1,"./projects/SCLC/scRNA_patients/Aden2SCLC1/res/scRNA_filter_merge1.rds",mc.cores=20)


scRNA_scRNA_filter1$Cell_annotation <- as.character(scRNA_scRNA_filter1$RNA_snn_res.1)
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="0")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="1")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="2")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="3")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="4")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="5")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="6")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="7")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="8")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="9")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="10")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="11")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="12")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="13")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="14")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="15")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="16")] <- "T"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="17")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="18")] <- "Smooth_Muscle"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="19")] <- "Erythroid"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="20")] <- "SCLC"
scRNA_scRNA_filter1$Cell_annotation[which(scRNA_scRNA_filter1$Cell_annotation=="21")] <- "Macro"
scRNA_scRNA_filter1$Cell_annotation <- factor(scRNA_scRNA_filter1$Cell_annotation,levels=c("SCLC","T","Macro","Erythroid","Smooth_Muscle"))

SCLC <- c("ASCL1","CHGA","DDC","SOX1","STMN3","SYP","UCHL1","NCAM1","NFIB","DLL3")
T <- c("CD3E","CD3D","CD3G", "LCK")
Macro <- c("MARCO", "MSR1", "MCR1")
Erythroid <- c("HBB","HBA2")
Smooth_Muscle <- c("ACTA2", "CNN1", "TAGLN")
total_markers <- c(SCLC,T,Macro,Erythroid,Smooth_Muscle)
DotPlot(scRNA_scRNA_filter1, features = total_markers, cols=c("#ffffff", "#B30000"),scale = TRUE,col.min = 0,col.max = 5,group.by="Cell_annotation") + RotatedAxis()+labs(title="total_markers")

squa_marker <- c("KRT6A", "KRT14", "TGM1", "PI3", "DSC3", "GSDMC", "TP63", "KRT5", "KRT17", "KRT1", "CDH3", "KRT16", "KRT6B", "KRT6C")
squa_marker <- intersect(squa_marker,rownames(scRNA_scRNA_filter1))
FeaturePlot(object = scRNA_scRNA_filter1, features = squa_marker,ncol=6,pt.size=.1,reduction="openTSNE",label=FALSE,cols = CustomPalette(low ="#007BBF", mid = "#FFF485",high = "#FF0000"),raster=FALSE,order=TRUE)

Glandular_marker <- c("SOX2", "MUC5AC", "SCGB1A1", "SCGB3A2", "FOXJ1", "TUBB6", "ASCL1", "UCHL1", "NKX2-1", "GATA6", "FOXA1", "FOXA2", "SFTPB", "KRT7", "KRT8", "YAP1", "ERBB2", "MET")
Glandular_marker <- intersect(Glandular_marker,rownames(scRNA_scRNA_filter1))
FeaturePlot(object = scRNA_scRNA_filter1, features = Glandular_marker,ncol=6,pt.size=.1,reduction="openTSNE",label=FALSE,cols = CustomPalette(low ="#007BBF", mid = "#FFF485",high = "#FF0000"),raster=FALSE,order=TRUE)

speci_raw <- FetchData(object = scRNA_scRNA_filter1, vars = squa_marker,slot="data")
scRNA_scRNA_filter1[["squa_marker.sig"]] <- (rowSums(speci_raw))/length(squa_marker)
speci_raw <- FetchData(object = scRNA_scRNA_filter1, vars = Glandular_marker,slot="data")
scRNA_scRNA_filter1[["Glandular_marker.sig"]] <- (rowSums(speci_raw))/length(Glandular_marker)
~~~

~~~R
pal <- jdb_palette("corona")
DimPlot(object = scRNA_scRNA_filter1, reduction = "openTSNE",label=TRUE,group.by="Cell_annotation",cols=pal[c(2,1,3:length(pal))]) +NoLegend()+labs(title="openTSNE")
~~~

![image-20250924140452445](./Chapter1.assets/image-20250924140452445.png)

~~~R
SCLC <- c("ASCL1","CHGA","DDC","SOX1","STMN3","SYP","UCHL1","NCAM1","NFIB","DLL3")
T <- c("CD3E","CD3D","CD3G", "LCK")
Macro <- c("MARCO", "MSR1", "MCR1")
Erythroid <- c("HBB","HBA2")
Smooth_Muscle <- c("ACTA2", "CNN1", "TAGLN")
total_markers <- c(SCLC,T,Macro,Erythroid,Smooth_Muscle)
DotPlot(scRNA_scRNA_filter1, features = total_markers, cols=c("#ffffff", "#B30000"),scale = TRUE,col.min = 0,col.max = 5,group.by="Cell_annotation") + RotatedAxis()+labs(title="total_markers")
~~~

![image-20250924140549666](./Chapter1.assets/image-20250924140549666.png)

~~~	R
anti_angiogenesis_targets <- c(
  "VEGFA",   # 血管內皮生長因子 A，是最常見的靶點（如 Bevacizumab）
  "VEGFR1",  # VEGF receptor 1 / FLT1
  "VEGFR2",  # VEGF receptor 2 / KDR/FLK1
  "VEGFR3",  # VEGF receptor 3 / FLT4，常見於淋巴管生成
  "PDGFRA",   # 血小板衍生生長因子受體，與腫瘤間質相關（如 Olaratumab）
  "PDGFRB",   # 血小板衍生生長因子受體，與腫瘤間質相關（如 Olaratumab）
  "KIT","MET","RET",
  "FGFR1",   # 成纖維細胞生長因子受體 1
  "FGFR2",   # FGFR2 抑制也有抗血管生成效果
  "FGFR3", "FGFR4",
  "ANGPT1",  # 血管生成素 1，與 Tie2 受體共同調控血管穩定性
  "ANGPT2",  # 血管生成素 2，促進血管新生
  "TEK"      # Tie2 receptor，與 ANGPT1/2 相互作用
)
FeaturePlot(object = scRNA_scRNA_filter1, features = c("ASCL1","NEUROD1","POU2F3","YAP1","RB1","PDCD1","CD274","LAG3"),ncol=4,pt.size=.1,reduction="openTSNE",label=FALSE,cols = CustomPalette(low ="#007BBF", mid = "#FFF485",high = "#FF0000"),raster=FALSE,order=TRUE)
plot <- FeaturePlot(object = scRNA_scRNA_filter1, features = anti_angiogenesis_targets,ncol=6,pt.size=.1,reduction="openTSNE",label=FALSE,cols = CustomPalette(low ="#007BBF", mid = "#FFF485",high = "#FF0000"),raster=FALSE,order=TRUE)
# ggsave("./workshop/SCLC/res_svg/Fig5.anti_angiogenesis_scRNA.svg", plot=plot,width = 30, height = 12,dpi=300)
ggsave("./workshop/SCLC/res_svg/Fig5.anti_angiogenesis_scRNA.png", plot=plot,width = 30, height = 12,dpi=300)
~~~

![image-20250924140646481](./Chapter1.assets/image-20250924140646481.png)

~~~R
plot <- FeaturePlot(object = scRNA_scRNA_filter1, features = c("ASCL1","NEUROD1","POU2F3","YAP1"),ncol=4,pt.size=.1,reduction="umap",label=FALSE,cols = CustomPalette(low ="#007BBF", mid = "#FFF485",high = "#FF0000"),raster=FALSE,order=TRUE)

ggsave("./workshop/SCLC/res_svg/Fig5.SCLC_marker_scRNA.png", plot=plot,width = 20, height = 4,dpi=300)
~~~

![image-20250924140712124](./Chapter1.assets/image-20250924140712124.png)

~~~R
LUAD_HigherExpression <- c("TTF1", "NAPSA", "EGFR", "TP63", "FGFR1", "NOTCH1", "DLL3", "VEGFA")
plot <- FeaturePlot(object = scRNA_scRNA_filter1, features = LUAD_HigherExpression,ncol=4,pt.size=.1,reduction="umap",label=FALSE,cols = CustomPalette(low ="#007BBF", mid = "#FFF485",high = "#FF0000"),raster=FALSE,order=TRUE)
ggsave("./workshop/SCLC/res_svg/Fig5.SCLC_marker_scRNA.png", plot=plot,width = 20, height = 8,dpi=300)
~~~

![image-20250924140750965](./Chapter1.assets/image-20250924140750965.png)

~~~R
LUAD_HigherExpression <- c("CACNA1C","CACNA1D","CACNA1H","RYR1","RYR2","ORAI1","STIM1","CAMK2A","CAMK2B","CAMK2D","CALM1","CALM2","CALM3")
LUAD_HigherExpression <- c("CACNA1C","CACNA1D","CAMK2A","CALM1")
plot <- FeaturePlot(object = scRNA_scRNA_filter1, features = LUAD_HigherExpression,ncol=4,pt.size=.1,reduction="umap",label=FALSE,cols = CustomPalette(low ="#007BBF", mid = "#FFF485",high = "#FF0000"),raster=FALSE,order=TRUE)
ggsave("./workshop/SCLC/res_svg/Fig5.SCLC_marker_scRNA2.png", plot=plot,width = 20, height = 4,dpi=300)
~~~

![image-20250924140807650](./Chapter1.assets/image-20250924140807650.png)

~~~R
Sel_sig <- c("LAG3","TIGIT","PDCD1","CTLA4")
All_sum <- as.data.frame(FetchData(object = scRNA_scRNA_filter1, vars = c(Sel_sig,"Cell_annotation"),slot="data"))
my_pal <- jdb_palette("corona")
All_plots1 <- lapply(1:length(Sel_sig),function(x) {
    All_sum1 <- All_sum
    o <- as.data.frame(All_sum1 %>% group_by(Cell_annotation) %>% dplyr::summarize(Mean = mean(.data[[Sel_sig[x]]], na.rm=TRUE)))
    o <- o[order(o$Mean,decreasing=FALSE),]
    All_sum1$Cell_annotation <- factor(All_sum1$Cell_annotation,levels=as.character(o$Cell_annotation))
    p1 <- ggbarplot(All_sum1, x = "Cell_annotation", y = Sel_sig[x],add = c("mean_se"),legend = "none",rotate=FALSE,color = "Cell_annotation", fill = "Cell_annotation", alpha = 1,title=paste0(Sel_sig[x],".exp"))+
        stat_summary(fun.y = mean, geom="point",colour="darkred", size=3) + stat_summary(fun = mean, geom = "line",aes(group = 1),col = "red",size=1)+NoLegend()+
        theme(axis.text.x  = element_text(angle=45, vjust=1,hjust = 1))
  return(p1)
  })
plot <- CombinePlots(c(All_plots1),nrow=1)
ggsave("./workshop/SCLC/res_svg/Fig5.exhausted_marker_scRNA.svg", plot=plot,width = 8, height = 4,dpi=300)
~~~

![image-20250924140829254](./Chapter1.assets/image-20250924140829254.png)

~~~R
pal <- jdb_palette("corona")
plot <- DimPlot(object = scRNA_scRNA_filter1, reduction = "umap",label=TRUE,group.by="Cell_annotation",cols=pal[c(2,1,3:length(pal))]) +NoLegend()+labs(title="openTSNE")
ggsave("./workshop/SCLC/res_svg/Fig5.openTSNE_scRNA.svg", plot=plot,width = 8, height = 8,dpi=300)
~~~

![image-20250924140852484](./Chapter1.assets/image-20250924140852484.png)

