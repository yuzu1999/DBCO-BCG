---
html:
    toc: true
    # number_sections: true # 标题开头加上编号
    toc_depth: 6
    toc_float:
        collapsed: false # 控制文档第一次打开时目录是否被折叠
        smooth_scroll: true # 控制页面滚动时，标题是否会随之变化
--- 

[TOC]

# 1. 预处理

## 1.1 加载R包
```R
#install.packages('Seurat')
library(data.table)
library(tidyr)
library(Seurat)
library(dplyr)
library(patchwork)
library(Matrix)
set.seed(101)

packageVersion('Seurat')
#[1] ‘5.3.0’
packageVersion('SeuratObject')
#[1] ‘5.1.0’


rm(list=ls())
gc()
setwd("/home/luchun/scRNA/CHY/V2/01_Mye/")



color <- c("#8BC7EB","#CC9FF7","#2276B4","#683F94","#88C774","#E8D674","#E88443","#F04140","#F5A037","#B04848","#92863B","#BA9E9A","#B87354","#FD9A97","#FBBD00","#9D6D5B","#5D48A1","#FD9F00","#AF3E65","#E04D0F","#C597DE","#88AF00","#FF957A","#95290E","#0069B7","#6DBFA3","#F287AB","#008B58","#96C5F2","#C1B07B")

```



## 1.2 读入数据
```r
#obj_total <- obj_tmp

obj_total <- readRDS("/home/luchun/scRNA/CHY/V2/rds/01_total_umap.rds")

obj_subset <- subset(obj_total,subset= RNA_snn_res.0.4 %in% c(1,3,5,8,10:14,16))
obj_subset
#23647 features across 12997 samples within 1 assay


p1 <- DimPlot(obj_subset, reduction = "umap", group.by = "RNA_snn_res.0.4",pt.size=0.5, label = TRUE,cols=color,label.size=6)

jpeg("test.jpg")
p1
dev.off()


metadata <- obj_subset@meta.data
head(metadata)

metadata2 <- metadata[,c(1,4)]
head(metadata2)


obj <- CreateSeuratObject(counts = obj_subset[['RNA']]$counts,min.cells=3)
obj
#22717 features across 12997 samples within 1 assay

obj <- AddMetaData(obj,metadata=metadata2)
head(obj@meta.data)


```


## 3.2 降维聚类
```R

DefaultLayer(obj[["RNA"]]) 

obj[["RNA"]] <- split(obj[["RNA"]], f = obj$orig.ident)
obj


obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4)
#DefaultLayer(obj[["RNA"]]) 

obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)

all.genes <- rownames(obj)
obj <- ScaleData(obj, features = all.genes)

obj <- RunPCA(obj, features = VariableFeatures(object = obj))


jpeg("01-1_elbow.jpg")
ElbowPlot(obj, ndims=50, reduction="pca") 
dev.off()



PCs <- 1:30
#obj <- RunTSNE(obj,dims = PCs)
obj <- RunUMAP(obj,dims = PCs)

	
p1 <- DimPlot(obj, reduction = "umap", group.by = "orig.ident",pt.size=0.8,label = FALSE,cols=color)

jpeg("01-2_sample.jpg",width=500,height=400)
p1
dev.off()


p1 <- DimPlot(obj, reduction = "umap", group.by = "orig.ident",split.by="orig.ident",ncol=2,pt.size=1.5,label = FALSE,cols=color)

jpeg("01-3_sample.jpg",width=900,height=800)
p1
dev.off()


```

- 聚类
```r

obj <- FindNeighbors(obj, reduction = "pca", dims = PCs)

set.resolutions <- c(0.1,0.2,0.4,0.6,0.8,1,1.2,1.4)
obj <- FindClusters(obj, graph.name = "RNA_snn",resolution = set.resolutions)
	

library(clustree)

p2_tree <- clustree(obj@meta.data, prefix = "RNA_snn_res.")

jpeg("01-4_clustree.jpg",width=1000)
p2_tree 
dev.off()

```

## 3.3 查看marker基因表达

```r

library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)

clus <- "RNA_snn_res.0.6"


vp <- VlnPlot(obj,group.by=clus,features="nFeature_RNA",col=color,pt.size=0)


p1 <- DimPlot(obj, reduction = "umap", group.by = clus,pt.size=0.8, label = TRUE,cols=color,label.size=6)


jpeg("01-5_VlnPlot.jpg",width=1200)
plot_grid(vp,p1,rel_widths = c(1.5,1),ncol=2)
dev.off()



obj <- JoinLayers(obj)
obj

DefaultLayer(obj[["RNA"]])
#[1] "data"

##Dp——————————————————————————

Proliferating <- c('Mki67','Top2a','Pcna')
Immune <- c('Ptprc')
Monocyte <- c("Cd14","Vcan",'Fn1', 'F13a1',"Csf1r")
Macrophage <- c('Mrc1','C1qa', 'C1qb',"Adgre1",'Vcam1')
DC <- c('Itgax','H2-Aa','H2-Ab1','H2-Eb1','Cd74')
cDC1 <- c('Clec9a','Xcr1')
cDC2 <- c('Sirpa','Clec4a4')
pDC <- c('Siglech','Bst2','Tcf4')
Neutrophil <- c('Ly6g','S100a8', 'S100a9','Csf3r')
Basophil <- c('Cd200r3', 'Mcpt8')
T <- c('Cd3g','Cd3d')
CD4T <- c("Cd4")
Treg <- c('Foxp3','Il2ra')
CD8T <- c("Cd8a")
NKT <- c('Cd160','Cd226','Cxcr3','Cxcr6','Zbtb16')
NK <- c('Klrd1','Klrk1','Klrb1c','Ncr1')
B <- c('Cd79a','Cd19','Ms4a1', 'Cr2','Ebf1')
Plasma <- c('Sdc1','Xbp1')

Epithelial <- c('Epcam','Krt5','Krt14','Trp63','Entpd2','Tas1r1')
Endothelial <- c('Pecam1','Vwf','Cdh5')
Fibroblasts <- c('Fap', 'Col1a1','Pdgfra','Pdgfrb','S100a4', 'Vim')
Muscle <- c('Acta2','Myh11','Myh2','Myh7','Des' )
Chondrocyte <- c('Acan','Sox9')

Schwann <- c('S100b','Sox10','Mag','Mog')
Sensory <- c('P2rx2','Trpv1','Calb1')
Motor <- c('Chat','Isl1','Isl2')

genes_to_check <- list(
	Proliferating=Proliferating,
	Epithelial=Epithelial,
	Endothelial=Endothelial,
	Fibroblasts=Fibroblasts,
	Muscle=Muscle,
	Chondrocyte=Chondrocyte,
	Schwann=Schwann,
	Sensory=Sensory,
	Motor=Motor,
	Immune=Immune
)


mycolor <- rev(brewer.pal(11, "RdYlBu"))[2:10]
mycolor <- brewer.pal(8,"YlOrRd")[1:8]

dp <- DotPlot(obj, features = genes_to_check,group.by=clus,scale.min=5)+
  #coord_flip()+
  theme_bw()+RotatedAxis()+
  theme(panel.grid = element_blank(),
	#aspect.ratio = 1/5,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12))+
  labs(x=NULL,y=NULL)+
  guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = mycolor)
  
jpeg("01-6_DotPlot.jpg",height=500,width=1500)
plot_grid(dp,p1,rel_widths = c(2,1),ncol=2)
dev.off()


genes_to_check <- list(
	Immune=Immune,
	Proliferating=Proliferating,
	Monocyte=Monocyte,
	Macrophage=Macrophage,
	DC=DC,
	cDC1=cDC1,
	cDC2=cDC2,
	pDC=pDC,
	Neutrophil=Neutrophil,
	Basophil=Basophil,
	T=T,
	CD4T=CD4T,
	Treg=Treg,
	CD8T=CD8T,
	NKT=NKT,
	NK=NK,
	B=B,
	Plasma=Plasma
)


dp <- DotPlot(obj, features = genes_to_check,group.by=clus,scale.min=5)+
  #coord_flip()+
  theme_bw()+RotatedAxis()+
  theme(panel.grid = element_blank(),
	#aspect.ratio = 1/5,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12))+
  labs(x=NULL,y=NULL)+
  guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = mycolor)
  
  
jpeg("01-7_DotPlot.jpg",height=500,width=1500)
plot_grid(dp,p1,rel_widths = c(2,1),ncol=2)
dev.off()

```


# 2. 注释细胞类型
## 4.1 计算DEG
```r

library(EnsDb.Mmusculus.v79)
library(presto)
#BiocManager::install('EnsDb.Mmusculus.v79')
#devtools::install_github('immunogenomics/presto')

clus <- "RNA_snn_res.0.6"

Idents(obj) <- clus
levels(obj)

edb <- EnsDb.Mmusculus.v79
edb
#columns(edb)
#keytypes(edb)
keys <- keys(edb, keytype="GENEID")
## Get the data
gene2sym <- select(edb, keys=keys, 
  columns=c("SYMBOL","ENTREZID","GENEBIOTYPE",'GENENAME'),
  keytype="GENEID")
table(gene2sym$GENEBIOTYPE)

ncRNA = gene2sym$SYMBOL[which(gene2sym$GENEBIOTYPE %in% c('lincRNA','miRNA','snRNA','snoRNA','piRNA','siRNA'))]
nofilter = sort(setdiff(rownames(obj),as.character(unique(c(rownames(obj)[grep('^mt-|^Rp|^Atp|^Hb[^(p)]',rownames(obj))],ncRNA)))))

length(nofilter)
#[1] 21494

obj2 <- subset(obj,features=nofilter)
obj2
#12697 features across 1069 samples within 1 assay

levels(obj2)

obj.markers <- FindAllMarkers(
		obj2, min.pct = 0.1, logfc.threshold = 0.25,test.use = "wilcox",only.pos = TRUE
	)

head(obj.markers)
dim(obj.markers)
#[1] 9430    7

write.csv(obj.markers,'DEG_res_0.6.csv',quote=FALSE,row.names=FALSE)

```

## 4.2 DotPlot
```r
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)


deg <- read.csv("DEG_res_0.6.csv",header=TRUE)
head(deg)

library(dplyr)
top5 <- deg %>%
    group_by(cluster) %>%
    #dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 5) %>%
    ungroup()

unique(top5$cluster)

desired_order <- unique(deg$cluster)
top5$cluster <- factor(top5$cluster, levels = desired_order)

top5_ordered <- top5[order(top5$cluster), ]
genes <- unique(top5_ordered$gene)

unique(top5_ordered$cluster)


mycolor <- brewer.pal(8,"YlOrRd")[1:8]

dp <- DotPlot(obj, features = genes,group.by=clus,scale.min=5)+
  coord_flip()+
  theme_bw()+RotatedAxis()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 3/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12))+
  labs(x=NULL,y=NULL)+
  guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = mycolor)
  
  
jpeg("01-8_DotPlot_top10.jpg",height=1400,width=800)
dp
dev.off()
```



## 4.2 featureplot
```r

##fp——————————
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)


#mycolor2 <- rev(brewer.pal(11, "RdYlBu"))

mycolor2 <- c('lightgrey','red','darkred')

genes <- c("Csf1r",'Csf3r','Mrc1','C1qa', 'Vcam1',"Adgre1","Cd14","Vcan",'Fn1', 'Ccr2', 'F13a1','Lyve1','Ccr2','Chil3','Cxcl16','Arg1')

plt_lis <- list()

for(i in genes){

	plt_lis[[i]] <- FeaturePlot(obj,features=i,reduction="umap",pt.size=1.5,max.cutoff='q95') + scale_color_gradientn(
    colors =mycolor2, 
    #limits = c(0, max(obj2[["RNA"]]$data[i, ])),  
    na.value = mycolor2[length(mycolor2)]) +
	theme(legend.position = c(0.1,0.9))	

}

jpeg("01-9_fp.jpg",width=1600,height=1600)
plot_grid(plotlist=plt_lis,ncol=4)
dev.off()


```


# 3. 去除双胞与污染细胞
## 5.1 去除某些亚群
```r
obj_subset <- subset(obj, subset = RNA_snn_res.0.6 %in% c(2,6,8,9,10,12,13,14,15,16,17,18,19),invert=TRUE)
obj_subset
#22717 features across 7915 samples within 1 assay


p1 <- DimPlot(obj_subset, reduction = "umap", group.by = "RNA_snn_res.0.6",pt.size=1.5, label = TRUE,cols=color,label.size=6)

jpeg("test.jpg")
p1
dev.off()

```


## 4.3 保存数据
```r
DefaultLayer(obj[["RNA"]])

DefaultLayer(obj[["RNA"]]) <- "counts"

obj[["RNA"]]$data <- NULL
obj[["RNA"]]$scale.data <- NULL


obj_subset <- subset(obj, subset = RNA_snn_res.0.6 %in% c(2,6,8,9,10,12,13,14,15,16,17,18,19),invert=TRUE)

saveRDS(obj, file = "./rds/01_Mye_umap.rds")
saveRDS(obj_subset, file = "./rds/02_Mye_rm.rds")


```



&nbsp;
# 4. 重新降维聚类

## 1.1 加载R包
```R
#install.packages('Seurat')
library(data.table)
library(tidyr)
library(Seurat)
library(dplyr)
library(patchwork)
library(Matrix)
set.seed(101)

rm(list=ls())
gc()
setwd("/home/luchun/scRNA/CHY/V2/01_Mye/")



color <- c("#8BC7EB","#CC9FF7","#2276B4","#683F94","#88C774","#E8D674","#E88443","#F04140","#F5A037","#B04848","#92863B","#BA9E9A","#B87354","#FD9A97","#FBBD00","#9D6D5B","#5D48A1","#FD9F00","#AF3E65","#E04D0F","#C597DE","#88AF00","#FF957A","#95290E","#0069B7","#6DBFA3","#F287AB","#008B58","#96C5F2","#C1B07B")

```



## 1.2 读入数据
```r
obj_total <- readRDS("./rds/02_Mye_rm.rds")
obj_total
#22717 features across 7915 samples within 1 assay

metadata <- obj_total@meta.data
head(metadata)

metadata2 <- metadata[,c(1,4)]
head(metadata2)


obj <- CreateSeuratObject(counts = obj_total[['RNA']]$counts,min.cells=3)
obj
#21523 features across 7915 samples within 1 assay

obj <- AddMetaData(obj,metadata=metadata2)
head(obj@meta.data)


```




## 3.2 降维聚类
```R

DefaultLayer(obj[["RNA"]]) 
table(obj$orig.ident)

obj[["RNA"]] <- split(obj[["RNA"]], f = obj$orig.ident)
obj


obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4)
#DefaultLayer(obj[["RNA"]]) 

obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)

all.genes <- rownames(obj)
obj <- ScaleData(obj, features = all.genes)

obj <- RunPCA(obj, features = VariableFeatures(object = obj))


jpeg("02-1_elbow.jpg")
ElbowPlot(obj, ndims=50, reduction="pca") 
dev.off()



PCs <- 1:20
#obj <- RunTSNE(obj,dims = PCs)
obj <- RunUMAP(obj,dims = PCs)

	
p1 <- DimPlot(obj, reduction = "umap", group.by = "orig.ident",pt.size=0.8,label = FALSE,cols=color)

jpeg("02-2_sample.jpg",width=500,height=400)
p1
dev.off()


p1 <- DimPlot(obj, reduction = "umap", group.by = "orig.ident",split.by="orig.ident",ncol=2,pt.size=1.5,label = FALSE,cols=color)

jpeg("02-3_sample.jpg",width=900,height=800)
p1
dev.off()

```



- 聚类
```r

obj <- FindNeighbors(obj, reduction = "pca", dims = PCs)

set.resolutions <- c(0.1,0.2,0.4,0.6,0.8,1,1.2,1.4)
obj <- FindClusters(obj, graph.name = "RNA_snn",resolution = set.resolutions)
	

library(clustree)

p2_tree <- clustree(obj@meta.data, prefix = "RNA_snn_res.")

jpeg("02-4_clustree.jpg",width=1000)
p2_tree 
dev.off()

```


## 3.3 查看marker基因表达

```r

library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)

clus <- "RNA_snn_res.0.6"


vp <- VlnPlot(obj,group.by=clus,features="nFeature_RNA",col=color,pt.size=0)

p1 <- DimPlot(obj, reduction = "umap", group.by = clus,pt.size=0.8, label = TRUE,cols=color,label.size=8)

p2 <- DimPlot(obj, reduction = "umap", group.by = clus,split.by="orig.ident",ncol=2,pt.size=0.8,label = TRUE,cols=color)


jpeg("02-5_VlnPlot.jpg",width=1600)
plot_grid(vp,p1,p2,rel_widths = c(1.5,1,1),ncol=3)
dev.off()



obj <- JoinLayers(obj)
obj

DefaultLayer(obj[["RNA"]])
#[1] "data"

##Dp——————————————————————————

Proliferating <- c('Mki67','Top2a','Pcna')
Immune <- c('Ptprc')
Monocyte <- c("Cd14","Vcan",'Fn1', 'F13a1',"Csf1r",'Cx3cr1')
Macrophage <- c("Adgre1",'Cd68','Itgam','Mrc1','C1qa', 'C1qb','Vcam1')
DC <- c('Itgax','H2-Aa','H2-Ab1','H2-Eb1','Cd74')
cDC1 <- c('Clec9a','Xcr1')
cDC2 <- c('Sirpa','Clec4a4')
pDC <- c('Siglech','Bst2','Tcf4')
Neutrophil <- c('Ly6g','S100a8', 'S100a9','Csf3r')
Basophil <- c('Cd200r3', 'Mcpt8')
T <- c('Cd3g','Cd3d')
CD4T <- c("Cd4")
Treg <- c('Foxp3','Il2ra')
CD8T <- c("Cd8a")
NKT <- c('Cd160','Cd226','Cxcr3','Cxcr6','Zbtb16')
NK <- c('Klrd1','Klrk1','Klrb1c','Ncr1')
B <- c('Cd79a','Cd19','Ms4a1', 'Cr2','Ebf1')
Plasma <- c('Sdc1','Xbp1')

Epithelial <- c('Epcam','Krt5','Krt14','Trp63','Entpd2','Tas1r1')
Endothelial <- c('Pecam1','Vwf','Cdh5')
Fibroblasts <- c('Fap', 'Col1a1','Pdgfra','Pdgfrb','S100a4', 'Vim')
Muscle <- c('Acta2','Myh11','Myh2','Myh7','Des' )
Chondrocyte <- c('Acan','Sox9')

Schwann <- c('S100b','Sox10','Mag','Mog')
Sensory <- c('P2rx2','Trpv1','Calb1')
Motor <- c('Chat','Isl1','Isl2')

genes_to_check <- list(
	Proliferating=Proliferating,
	Epithelial=Epithelial,
	Endothelial=Endothelial,
	Fibroblasts=Fibroblasts,
	Muscle=Muscle,
	Chondrocyte=Chondrocyte,
	Schwann=Schwann,
	Sensory=Sensory,
	Motor=Motor,
	Immune=Immune
)


mycolor <- rev(brewer.pal(11, "RdYlBu"))[2:10]
mycolor <- brewer.pal(8,"YlOrRd")[1:8]

dp <- DotPlot(obj, features = genes_to_check,group.by=clus,scale.min=5)+
  #coord_flip()+
  theme_bw()+RotatedAxis()+
  theme(panel.grid = element_blank(),
	#aspect.ratio = 1/5,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12))+
  labs(x=NULL,y=NULL)+
  guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = mycolor)
  
jpeg("02-6_DotPlot.jpg",height=500,width=1500)
plot_grid(dp,p1,rel_widths = c(2,1),ncol=2)
dev.off()


genes_to_check <- list(
	Immune=Immune,
	Proliferating=Proliferating,
	Monocyte=Monocyte,
	Macrophage=Macrophage,
	DC=DC,
	cDC1=cDC1,
	cDC2=cDC2,
	pDC=pDC,
	Neutrophil=Neutrophil,
	Basophil=Basophil,
	T=T,
	CD4T=CD4T,
	Treg=Treg,
	CD8T=CD8T,
	NKT=NKT,
	NK=NK,
	B=B,
	Plasma=Plasma
)


dp <- DotPlot(obj, features = genes_to_check,group.by=clus,scale.min=5)+
  #coord_flip()+
  theme_bw()+RotatedAxis()+
  theme(panel.grid = element_blank(),
	#aspect.ratio = 1/5,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12))+
  labs(x=NULL,y=NULL)+
  guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = mycolor)
  
  
jpeg("02-7_DotPlot.jpg",height=500,width=1500)
plot_grid(dp,p1,rel_widths = c(2,1),ncol=2)
dev.off()

```


# 5. 去除批次
## 4.2 harmony
```r
DefaultLayer(obj[["RNA"]]) 


obj_harmony <- IntegrateLayers(
  object = obj, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  npcs=20,theta=2,lambda=1,verbose = TRUE
)

obj2 <- obj_harmony

PCs <- 1:20
obj2 <- RunUMAP(obj2, reduction = "harmony", dims = PCs, reduction.name = "umap.harmony")


p1 <- DimPlot(obj2, reduction = "umap.harmony", group.by = "orig.ident",pt.size=0.8,label = FALSE,cols=color)

jpeg("03-1_sample.jpg",width=500,height=400)
p1
dev.off()


p1 <- DimPlot(obj2, reduction = "umap.harmony", group.by = "orig.ident",split.by="orig.ident",ncol=2,pt.size=1.5,label = FALSE,cols=color)

jpeg("03-2_sample.jpg",width=900,height=800)
p1
dev.off()

```

## 4.3 聚类

```r
obj2 <- FindNeighbors(obj2, reduction = "harmony", dims = PCs)

set.resolutions <- c(0.1,0.2,0.4,0.6,0.8,1,1.2,1.4)
obj2 <- FindClusters(obj2, graph.name = "RNA_snn",resolution = set.resolutions)
	

library(clustree) 
p2_tree <- clustree(obj2@meta.data, prefix = "RNA_snn_res.")

jpeg("02-5_harmony_clustree.jpg",width=1000)
p2_tree 
dev.off()
```


# 5. 注释细胞类型
## 4.1 计算DEG
```r

library(EnsDb.Mmusculus.v79)
library(presto)
#BiocManager::install('EnsDb.Mmusculus.v79')
#devtools::install_github('immunogenomics/presto')

clus <- "RNA_snn_res.0.6"

Idents(obj) <- clus
levels(obj)

edb <- EnsDb.Mmusculus.v79
edb
#columns(edb)
#keytypes(edb)
keys <- keys(edb, keytype="GENEID")
## Get the data
gene2sym <- select(edb, keys=keys, 
  columns=c("SYMBOL","ENTREZID","GENEBIOTYPE",'GENENAME'),
  keytype="GENEID")
table(gene2sym$GENEBIOTYPE)

ncRNA = gene2sym$SYMBOL[which(gene2sym$GENEBIOTYPE %in% c('lincRNA','miRNA','snRNA','snoRNA','piRNA','siRNA'))]
nofilter = sort(setdiff(rownames(obj),as.character(unique(c(rownames(obj)[grep('^mt-|^Rp|^Atp|^Hb[^(p)]',rownames(obj))],ncRNA)))))

length(nofilter)
#[1] 20410


obj2 <- subset(obj,features=nofilter)
obj2
#20410 features across 7915 samples within 1 assay

levels(obj2)

obj.markers <- FindAllMarkers(
		obj2, min.pct = 0.1, logfc.threshold = 0.25,test.use = "wilcox",only.pos = TRUE
	)

head(obj.markers)
dim(obj.markers)
#[1] 22038     7

write.csv(obj.markers,'DEG_res_0.6.csv',quote=FALSE,row.names=FALSE)

```

## 4.2 DotPlot
```r
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)


deg <- read.csv("DEG_res_0.6.csv",header=TRUE)
head(deg)

library(dplyr)
top5 <- deg %>%
    group_by(cluster) %>%
    #dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 10) %>%
    ungroup()

unique(top5$cluster)

desired_order <- unique(deg$cluster)
top5$cluster <- factor(top5$cluster, levels = desired_order)

top5_ordered <- top5[order(top5$cluster), ]
genes <- unique(top5_ordered$gene)

unique(top5_ordered$cluster)


mycolor <- brewer.pal(8,"YlOrRd")[1:8]

dp <- DotPlot(obj, features = genes,group.by=clus,scale.min=5)+
  coord_flip()+
  theme_bw()+RotatedAxis()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 3/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12))+
  labs(x=NULL,y=NULL)+
  guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = mycolor)
  
  
jpeg("02-8_DotPlot_top10.jpg",height=1400,width=800)
dp
dev.off()


```


## 4.2 featureplot
```r

##fp——————————
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)


mycolor2 <- c('lightgrey','red','darkred')

genes <- c('Itgam','Cd14','Ly6c1','Ly6c2','Ccr2','Cx3cr1','Arg1','Chil3','Il1b','Il1rn','Adgre1','Mrc1','Cd163','Mki67') 
genes <- c("Arg1","Mrc1","Retnla","Chil3","Cd163","Il10","Ccl17","Ccl22","Tgfb1","Marco","Msr1","Apoe","Trem2","Lgals3","C1qa","C1qb","C1qc")
genes


plt_lis <- list()

for(i in genes){

	plt_lis[[i]] <- FeaturePlot(obj,features=i,reduction="umap",pt.size=0.5,max.cutoff='q95') + scale_color_gradientn(
    colors =mycolor2, 
    #limits = c(0, max(obj2[["RNA"]]$data[i, ])),  
    na.value = mycolor2[length(mycolor2)]) #+
	#theme(legend.position = c(0.8,0.2))	

}

jpeg("02-9_fp.jpg",width=2400,height=1200)
plot_grid(plotlist=plt_lis,ncol=6)
dev.off()



mycolor2 <- c('lightgrey','red','darkred')

genes <- c('Mrc1') 

plt_lis <- list()

for(i in genes){

	plt_lis[[i]] <- FeaturePlot(obj,features=i,reduction="umap",pt.size=0.5,max.cutoff='q95',split.by="orig.ident",ncol=4) & scale_color_gradientn(
    colors =mycolor2, 
    #limits = c(0, max(obj2[["RNA"]]$data[i, ])),  
    na.value = mycolor2[length(mycolor2)]) &
	theme(legend.position = c(0.8,0.2))	

}

jpeg("02-9_fp.jpg",width=1200,height=400)
plot_grid(plotlist=plt_lis,ncol=1)
dev.off()


```


## 4.2 定义细胞类型

```r
Anno=data.frame(ClusterID=0:11,Anno='Undefined')


Anno[Anno$ClusterID %in% c(11),2]='Non-classical Monocytes'
Anno[Anno$ClusterID %in% c(1,3,8),2]='Il1rn+ Monocytes'
Anno[Anno$ClusterID %in% c(0,10),2]="Monocyte-Derived Macrophage"
Anno[Anno$ClusterID %in% c(5),2]='Arg1+ Monocytes'


Anno[Anno$ClusterID %in% c(2),2]='Chil3+ M2 TAMs'
Anno[Anno$ClusterID %in% c(4,7,9),2]='Mrc1+ M2 TAMs'

Anno[Anno$ClusterID %in% c(6),2]='Prog M2 TAMs'

Anno

obj@meta.data$Anno = 'Undefined'
for(i in 1:nrow(Anno)){
  obj@meta.data[which(obj@meta.data$RNA_snn_res.0.6 == Anno$ClusterID[i]),'Anno'] <- Anno$Anno[i]
}

obj$Anno <- factor(obj$Anno,levels=c('Non-classical Monocytes','Il1rn+ Monocytes','Arg1+ Monocytes',"Monocyte-Derived Macrophage",'Chil3+ M2 TAMs','Mrc1+ M2 TAMs','Prog M2 TAMs'))


cols <- c("#6a51a3","#abddff","#e8743c","#4c9568","#2873B3","#76afda","#ffe788")


p1 <- DimPlot(obj, reduction = "umap", group.by = "Anno",pt.size=1,cols=cols,label=TRUE,label.size=5)

jpeg("03-1_anno_Mye.jpg",width=650)
p1
dev.off()

pdf("03-1_anno_Mye.pdf",width=9.48)
p1
dev.off()


p1 <- DimPlot(obj, reduction = "umap", group.by = "Anno",split.by="orig.ident",ncol=3,pt.size=1.5, label = FALSE,cols=cols)

jpeg("03-2_anno_Mye.jpg",width=1300)
p1
dev.off()

pdf("03-2_anno_Mye.pdf",width=18.96)
p1
dev.off()

```


## 4.3 保存数据
```r
obj_tmp <- obj

DefaultLayer(obj[["RNA"]])

DefaultLayer(obj[["RNA"]]) <- "counts"

obj[["RNA"]]$data <- NULL
obj[["RNA"]]$scale.data <- NULL


saveRDS(obj, file = "./rds/03_Mye_anno.rds")

```

```r
#obj <- obj_tmp

obj2 <- readRDS("./rds/03_Mye_anno.rds")

obj <- subset(obj2,subset = orig.ident != "Ac4Mannaz-pbs")


obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4)

DefaultLayer(obj[["RNA"]]) 

DefaultLayer(obj[["RNA"]]) <- "data"

all.genes <- rownames(obj)
obj <- ScaleData(obj, features = all.genes)

```


# 6. 可视化

```r

mycolor <- brewer.pal(8,"YlOrRd")[1:8]

genes <- c('Itgam','Cd14','Ly6c1','Ly6c2','Cx3cr1','Adgre1','Mrc1','Cd163','Chil3','Arg1')

dp <- DotPlot(obj, features = genes,group.by="Anno",assay = "RNA",scale.min=6)+
  #coord_flip()+
  theme_bw()+RotatedAxis()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 2/3,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12))+
  labs(x=NULL,y=NULL)+
  guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = mycolor)
  
  
jpeg("03-1_DotPlot_top10.jpg",height=600,width=700)
dp
dev.off()

```


## 5.1 计算DEG
```r
library(EnsDb.Mmusculus.v79)
library(presto)
#BiocManager::install('EnsDb.Mmusculus.v79')
#devtools::install_github('immunogenomics/presto')

clus <- "Anno"

Idents(obj) <- clus
levels(obj)

edb <- EnsDb.Mmusculus.v79
edb
#columns(edb)
#keytypes(edb)
keys <- keys(edb, keytype="GENEID")
## Get the data
gene2sym <- select(edb, keys=keys, 
  columns=c("SYMBOL","ENTREZID","GENEBIOTYPE",'GENENAME'),
  keytype="GENEID")
table(gene2sym$GENEBIOTYPE)

ncRNA = gene2sym$SYMBOL[which(gene2sym$GENEBIOTYPE %in% c('lincRNA','miRNA','snRNA','snoRNA','piRNA','siRNA'))]
nofilter = sort(setdiff(rownames(obj),as.character(unique(c(rownames(obj)[grep('^mt-|^Rp|^Atp|^Hb[^(p)]',rownames(obj))],ncRNA)))))

length(nofilter)
#[1] 20410

obj2 <- subset(obj,features=nofilter)
obj2
#20410 features across 5726 samples within 1 assay

levels(obj2)

obj.markers <- FindAllMarkers(
		obj2, min.pct = 0.1, logfc.threshold = 0.1,test.use = "wilcox",only.pos = TRUE
	)

head(obj.markers)
dim(obj.markers)
#[1] 15503     7

write.csv(obj.markers,'DEG_Mye.csv',quote=FALSE,row.names=FALSE)

```


## 5.2 clusterProfiler
```r
library(ggplot2)
library(clusterProfiler)
library(dplyr)


deg <- read.csv("DEG_Mye.csv",header=TRUE)
head(deg)
table(deg$cluster)

top500 <- deg %>%
    group_by(cluster) %>%
    #dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 500) %>%
    ungroup()

top500 <- deg

group <- data.frame(gene=top500$gene,
                    group=top500$cluster)

Gene_ID <- bitr(top500$gene, fromType="SYMBOL", 
            toType="ENTREZID", 
            OrgDb="org.Mm.eg.db")

#构建文件并分析
data  <- merge(Gene_ID,group,by.x='SYMBOL',by.y='gene')



data_GO <- compareCluster(
  ENTREZID~group, 
  data=data, 
  fun="enrichGO", 
  OrgDb="org.Mm.eg.db",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)
saveRDS(data_GO,"GO_enrich.rds")
write.csv(data_GO@compareClusterResult,'GO_enrich.csv',row.names=FALSE)





data_GO <- readRDS("GO_enrich.rds")

head(data_GO@compareClusterResult)


df_GO <- data.frame(data_GO@compareClusterResult)
head(df_GO)

library(dplyr)


new_df <- df_GO %>%
  group_by(Cluster) %>%
  slice_min(p.adjust, n = 5, with_ties = FALSE) %>%
  ungroup()

head(new_df)

dt2 <- df_GO[df_GO$Description %in% c("leukocyte chemotaxis",'carbohydrate catabolic process','generation of precursor metabolites and energy','response to extracellular stimulus') & df_GO$Cluster == "Chil3+ M2 TAMs",]
new_df2 <- rbind(new_df,dt2)

#new_df2 <- new_df

desired_order <- c( "Non-classical monocytes", "Il1rn+ M2 TAMs", "Monocyte-Derived Macrophage", "Arg1+ Immunosuppressive Monocytes","Prog M2 TAMs", "Chil3+ M2 TAMs", "Mrc1+ M2 TAMs")

df_sorted <- new_df2 %>%
  mutate(Cluster = factor(Cluster, levels = desired_order)) %>%
  arrange(Cluster, desc(p.adjust))

df_sorted$Description <- factor(df_sorted$Description,levels=unique(df_sorted$Description))

library(ggplot2)

p <- ggplot(df_sorted, aes(Cluster, Description)) +
  geom_point(aes(fill = p.adjust, size = Count), shape = 21) +
  theme_bw() +
  theme(
    aspect.ratio = 3/1,
    axis.text.x = element_text(size = 8),      # x轴刻度字体大小
    axis.text.y = element_text(size = 8),      # y轴刻度字体大小
    legend.title = element_text(size = 10),    # 图例标题字体大小 - 增大
    legend.text = element_text(size = 8)       # 图例文字字体大小 - 从2改为8
  ) +
  scale_fill_gradient(low = "#d73027", high = "lightgrey") +
  #coord_flip()+
  labs(x = NULL, y = NULL) +
  RotatedAxis()  # 确保已加载相应的包


jpeg('04-1_enrich.jpg',height=800)
p
dev.off() 


pdf('04-1_enrich.pdf',height=11.67)
p
dev.off() 

```



## 5.2 DotPlot
```r
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)


deg <- read.csv("DEG_Mye.csv",header=TRUE)
head(deg)

library(dplyr)
top5 <- deg %>%
    group_by(cluster) %>%
    #dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 10) %>%
    ungroup()

unique(top5$cluster)

desired_order <- unique(deg$cluster)
top5$cluster <- factor(top5$cluster, levels = desired_order)

top5_ordered <- top5[order(top5$cluster), ]
genes <- unique(top5_ordered$gene)

unique(top5_ordered$cluster)


mycolor <- brewer.pal(8,"YlOrRd")[1:8]

dp <- DotPlot(obj, features = genes,group.by="Anno",scale.min=5,dot.scale = 10)+
  coord_flip()+
  theme_bw()+RotatedAxis()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 5/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12))+
  labs(x=NULL,y=NULL)+
  guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = mycolor)
  
  
jpeg("03-1_DotPlot_top10.jpg",height=1500,width=600)
dp
dev.off()

pdf("03-1_DotPlot_top10.pdf",height=7.29,width=8.75)
dp
dev.off()



Proliferating <- c('Mki67','Top2a','Pcna')
Monocyte <- c('Itgam','Cd14','Fcgr3','Ly6c1','Ly6c2','Ccr2','Cx3cr1')
M1 <- c("Nos2","Tnf","Il1b","Il6","Il12b","Ccl2","Ccl5","Cxcl9","Cxcl10","Cd80","Cd86","H2-Ab1")
M2 <- c("Arg1","Chil3","Mrc1","Cd163","Retnla", "Il10","Ccl17","Ccl22","Tgfb1","Marco","Msr1","Apoe","Trem2","Lgals3","C1qa","C1qb","C1qc")


genes_to_check <- list(
	Proliferating=Proliferating,
	Monocyte=Monocyte,
  M1=M1,
  M2=M2
)

genes_to_check <- c('Itgam','Cd14','S100a8','S100a9','Fcgr3','Ly6c2','Ccr2','Cx3cr1','Il1b','Cxcl2','Ccl2','Il1rn',"Arg1","Chil3","Mrc1",'Retnla',"Msr1","Apoe","Trem2","C1qa","C1qb","C1qc",'Cd163','Mki67','Top2a','Pcna')

genes_to_check <- unique(c(
'Fabp4','Pparg','Cd36','Nr4a1','Cx3cr1','Cd14',"Vcan",'Fn1','Ly6c2','Ccr2','Il1b','Cxcl2','Ccl2','Il1rn',"Arg1",'H2-Aa','H2-Ab1','H2-Eb1','Cd74','Il1r2','Inpp5d','Syk','Id2',"Chil3","Mrc1","Msr1","Apoe","Trem2","C1qa","C1qb","C1qc",'Mki67','Top2a','Pcna'
))

mycolor <- rev(brewer.pal(11,"RdYlBu")[1:11])

dp <- DotPlot(obj, features = genes_to_check,group.by="Anno",scale.min=5,dot.scale = 10)+
  coord_flip()+
  theme_bw()+RotatedAxis()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 5/2,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12))+
  labs(x=NULL,y=NULL)+
  guides(size=guide_legend(order=3))+
  scale_color_gradientn(values = seq(0,1,0.2),colours = mycolor)
  
  
jpeg("03-1_DotPlot_top10.jpg",height=900,width=600)
dp
dev.off()

pdf("03-1_DotPlot_top10.pdf",height=13.125,width=8.75)
dp
dev.off()

```

## 5.3 score
```r
M1_genes <- c("Nos2","Tnf","Il1b","Il6","Il12b","Ccl2","Ccl5","Cxcl9","Cxcl10","Cd80","Cd86","H2-Ab1")
M2_genes <- c("Arg1","Chil3","Mrc1","Cd163","Retnla", "Il10","Ccl17","Ccl22","Tgfb1","Marco","Msr1","Apoe","Trem2","Lgals3","C1qa","C1qb","C1qc")

gene_sets <- list(
  "M1" = M1_genes,
  "M2" = M2_genes
)


obj <- AddModuleScore(
  object = obj,
  features = gene_sets,
  name = "Module_"  
)


head(obj@meta.data)

colnames(obj@meta.data)[colnames(obj@meta.data) == "Module_1"] <- "M1_Score"
colnames(obj@meta.data)[colnames(obj@meta.data) == "Module_2"] <- "M2_Score"



mycolor2 <- rev(brewer.pal(11,"RdYlBu"))[1:11]

genes <- c("M1_Score","M2_Score") 

plt_lis <- list()

for(i in genes){

	plt_lis[[i]] <- FeaturePlot(obj,features=i,reduction="umap",split.by='orig.ident',ncol=3,pt.size=0.8,max.cutoff='q99') & scale_color_gradientn(
    colors =mycolor2, 
    na.value = mycolor2[11]) &
	theme(legend.position = c(0.8,0.2))	

}

jpeg("06-1_fp.jpg",width=1200,height=800)
plot_grid(plotlist=plt_lis,ncol=1)
dev.off()

pdf("06-1_fp.pdf",width=17.5,height=11.67)
plot_grid(plotlist=plt_lis,ncol=1)
dev.off()

```




## 5.4 细胞占比堆积条形图
```r

dat <- table(obj$orig.ident,obj$Anno)
dat2 <- apply(dat,1,sum)
dat3 <- dat/dat2
dat4 <- data.frame(dat3)

dat4$Freq <- round(100*dat4$Freq,2)


#dat4$Var1 <- factor(dat4$Var1,levels=c("Ctrl-pbs","Ctrl-WT-BCG","Ac4Mannaz-pbs","Ac4Mannaz-DBCO-BCG"))
dat4$Var1 <- factor(dat4$Var1,levels=c("Ctrl-pbs","Ctrl-WT-BCG","Ac4Mannaz-DBCO-BCG"))

dat4$Var2 <- factor(dat4$Var2,levels=c('Non-classical Monocytes','Il1rn+ Monocytes','Arg1+ Monocytes',"Monocyte-Derived Macrophage",'Chil3+ M2 TAMs','Mrc1+ M2 TAMs','Prog M2 TAMs'))


cols <- c("#6a51a3","#abddff","#e8743c","#4c9568","#2873B3","#76afda","#ffe788")


p <- ggplot(dat4, aes(x = Var1, y= Freq))+
  geom_bar(stat = 'identity',aes(fill = Var2)) +
  theme_bw()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 3/2,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12) )+
  scale_fill_manual(values=cols)+ # 设置填充颜色
  labs(x='',y = 'Proportion(%)',fill="celltype")+
  RotatedAxis()
  
 
jpeg('03-3_Hist.jpg',width=600)
p
dev.off() 


pdf('03-3_Hist.pdf',width=8.75)
p
dev.off() 


```

## 5.3 细胞占比热图
```r

dat <- as.matrix(table(obj$Anno,obj$orig.ident))
dat


obj.all <- readRDS('/home/luchun/scRNA/CHY/V2/rds/03_total_anno.rds')
table(obj.all$orig.ident)


dat2 <- as.vector(table(obj.all$orig.ident))
dat2

result <- dat / dat2[col(dat)] 

result2 <- round(result,2)


library(pheatmap)

jpeg('03-4_htmp.jpg',width=600,height=800)
pheatmap(result,scale = "row",
          show_colnames = TRUE,
          cluster_rows =TRUE,
          cluster_cols = FALSE ,
          #display_numbers = TRUE,
		      #fontsize_number = 12, 
		      cellwidth =40, cellheight=40,
		      #number_format = "%.2f",
		      #number_color = "black",
					fontsize_col = 12,
		 angle_col=45,
		 border_color = "white")
dev.off()

pdf('03-4_htmp.pdf',width=8.75,height=11.67)
pheatmap(result,scale = "row",
          show_colnames = TRUE,
          cluster_rows =TRUE,
          cluster_cols = FALSE ,
          #display_numbers = TRUE,
		      #fontsize_number = 12, 
		      cellwidth =40, cellheight=40,
		      #number_format = "%.2f",
		      #number_color = "black",
					fontsize_col = 12,
		 angle_col=45,
		 border_color = "white")
dev.off()

```


## 5.3 细胞占比Box
```r

dat <- table(obj$orig.ident,obj$Anno)
dat


obj.all <- readRDS('/home/luchun/scRNA/tongue/01-3_Total/rds/Merge.rds')
table(obj.all$orig.ident)
table(obj.all$Anno)

obj.all2 <- subset(obj.all,subset= Anno %in% c('Neutrophil','Mono_Macro','T'))
obj.all2

dat2 <- table(obj.all2$orig.ident)[rownames(dat)]
dat2

result <- sweep(dat, 1, dat2, "/")
result2 <- data.frame(result)
result2$Freq <- round(100*result2$Freq,2)
result2

dat3 <- obj@meta.data[,c('orig.ident','group')]
meta <- unique(dat3)
colnames(meta)[1] <- "Var1"
rownames(meta) <- NULL

result3 <- merge(result2,meta,by="Var1")

result3$group <- factor(result3$group,levels=c('NC','WT','MP','MF','MP_MF'))
result3$Var2 <- factor(result3$Var2,levels=c('Neutrophil','Macro_Lyve1','Macro_Mrc1','Macro_Cxcl16','Mono_Ccr2','Mono_Chil3','Mono_Arg1'))

result3


mycolor2 <- rev(brewer.pal(11, "Spectral"))[c(1,2,8,9,10)]


plot_list = list()
for(i in levels(result3$Var2)){
	dat <- result3[result3$Var2 == i,]
    
	plot_list[[i]] <- ggplot(data = dat, aes(x = group, y = Freq)) +  # 移除全局 color = mice
  
  # 条形图（按 mice 分组着色）
  geom_bar(
    aes(fill = group),  # 使用 fill 而不是 color，因为条形图更适合 fill
    stat = "summary", 
    fun = mean, 
    alpha = 0.6, 
    width = 0.6
  ) +
  
  # 误差线（黑色，不分组）
  geom_errorbar(
    stat = "summary", 
    fun.data = mean_se, 
    width = 0.2,
    color = "black"  # 固定黑色
  ) +
  geom_jitter(
    aes(fill = group),
    color = "black",   
    shape = 21,     
    width = 0.2, 
    size = 5, 
    alpha = 1
  ) +
  # 主题设置
  theme_bw(base_size = 12) + 
  theme(
    aspect.ratio = 1/1,
    panel.grid = element_blank(),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14),
    axis.ticks.x = element_blank()
  ) +
  
  # 坐标轴标签
  ylab(paste("% Total CD45 (",i,")",sep="")) +
  xlab("Group") +
  
  # 设置条形图颜色（fill 映射）
  scale_fill_manual(values = mycolor2, guide = FALSE) +
  scale_color_manual(values = mycolor2, guide = FALSE) +
  # 旋转 x 轴标签（替代 RotatedAxis()）
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
}

jpeg("03-4_box.jpg",width=1600,height=800)
plot_grid(plotlist=plot_list,ncol=4)
dev.off()


```





## 5.3 metascape
```r

library(EnsDb.Mmusculus.v79)
edb <- EnsDb.Mmusculus.v79
keys <- keys(edb, keytype="GENEID")
## Get the data
gene2sym <- select(edb, keys=keys, 
  columns=c("SYMBOL","ENTREZID","GENEBIOTYPE",'GENENAME'),
  keytype="GENEID")
table(gene2sym$GENEBIOTYPE)

ncRNA = gene2sym$SYMBOL[which(gene2sym$GENEBIOTYPE %in% c('lincRNA','miRNA','snRNA','snoRNA','piRNA','siRNA'))]
nofilter = sort(setdiff(rownames(obj),as.character(unique(c(rownames(obj)[grep('^mt-|^Rp|^Atp|^Hb[^(p)]',rownames(obj))],ncRNA)))))

length(nofilter)
#[1] 20410


scobj2 <- subset(obj,features=nofilter)
scobj2
#20410 features across 5726 samples within 1 assay


levels(scobj2)

Idents(scobj2) <- 'orig.ident'

levels(scobj2)


markers <- data.frame()

for(i in c("Ctrl-pbs","Ctrl-WT-BCG")){
	tmp.marker <- FindMarkers(
		scobj2, logfc.threshold = 0.25, min.pct = 0.1, 
		only.pos = FALSE, test.use = "wilcox",
		ident.1="Ac4Mannaz-DBCO-BCG",
		ident.2=i
	)
	tmp.marker$Cluster <- i
	tmp.marker$Gene <- rownames(tmp.marker)
	markers <- rbind(markers,tmp.marker)
}


head(markers)

write.csv(markers,'markers_Mye.csv',quote=FALSE)

result <- markers %>%
  group_by(Cluster) %>%  #
  dplyr::filter(p_val_adj < 0.05 & avg_log2FC > 0) %>%  
  arrange(p_val_adj) %>%  
  slice_head(n = 200) %>% 
  ungroup()  


head(result)

deg <- list()

for(i in unique(result$Cluster)){

	gene <- result$Gene[result$Cluster == i]
  print(length(gene))

	tmp_dat <- paste(i,paste(gene,collapse=","),collapse="\t")
	deg[[i]] <- tmp_dat
}



file.create("multiple_Mye.txt")
for(i in names(deg)){
	write.table(deg[[i]],file="multiple_Mye.txt",quote=F,col.names=F,row.names=F,append=T)
}





rich <- read.csv("GO_AllLists.csv",header=TRUE)
head(rich)

select <- read.csv('select.csv',header=TRUE)
select
index <- which(rich$Description %in% select$Description)

colnames(rich)
rich2 <- rich[index,c("Description","LogP","GeneList")]
head(rich2)
unique(rich2$Description)

rich2$p <- -1*rich2$LogP
head(rich2)

library(dplyr)
library(tidyr)


result <- rich2 %>%
  select(Description, GeneList, p) %>%  # 只保留需要的列
  pivot_wider(
    names_from = GeneList, 
    values_from = p,
	values_fill = 0
  )
  
result <- data.frame(result)
head(result)

exp1 <- result[,c(3,2)]
rownames(exp1) <- result[,1]

library(RColorBrewer)

jpeg("06-2_heatmap.jpg",width=900)
pheatmap::pheatmap(exp1, 
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    main="Heatmap Summary",
    scale="none",
    angle_col = "45",
    cellwidth = 15,              
    cellheight = 10,
    border_color = "white",
	color = colorRampPalette(colors = c("lightgrey",brewer.pal(9, "YlOrRd")))(100),
    fontsize_row = 10,
    fontsize_col = 10
    )
dev.off()


pdf("06-2_heatmap.pdf",width=13.125)
pheatmap::pheatmap(exp1, 
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    main="Heatmap Summary",
    scale="none",
    angle_col = "45",
    border_color = "white",
    cellwidth = 15,              
    cellheight = 10,
	color = colorRampPalette(colors = c("lightgrey",brewer.pal(9, "YlOrRd")))(100),
    fontsize_row = 10,
    fontsize_col = 10
    )
dev.off()

```