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
setwd("/home/luchun/scRNA/CHY/align/")



color <- c("#8BC7EB","#CC9FF7","#2276B4","#683F94","#88C774","#E8D674","#E88443","#F04140","#F5A037","#B04848","#92863B","#BA9E9A","#B87354","#FD9A97","#FBBD00","#9D6D5B","#5D48A1","#FD9F00","#AF3E65","#E04D0F","#C597DE","#88AF00","#FF957A","#95290E","#0069B7","#6DBFA3","#F287AB","#008B58","#96C5F2","#C1B07B")

```

## 1.2 读入数据
```r
dir1 <- c("LS-A_outs_Ac4Mannaz-pbs","LS-B_outs_Ctrl-WT-BCG","LS-C_outs_Ctrl-pbs","LS-D_outs_Ac4Mannaz-DBCO-BCG")
dir2 <- paste(dir1,"filtered_cell_gene_matrix",sep="/")

anno <- data.table(total=dir1)
anno1 <- anno[, c('Sample', 'outs','Sample2'):= tstrsplit(total, "_", fixed=TRUE)][]
anno1


sce_list <- list()

for(i in 1:length(dir2)){
	count <- Read10X(data.dir = dir2[i])
	
	sce_list[[anno1$Sample2[i]]] <- CreateSeuratObject(counts = count,project=anno1$Sample2[i],min.cells = 3)
}

sce_list

cell_counts <- sapply(sce_list, function(obj) ncol(obj))

saveRDS(cell_counts,"cell_counts.rds")
```

## 1.3 过滤细胞
```r
setwd("/home/luchun/scRNA/CHY/V2/")


grep(pattern = "^mt-",rownames(sce_list[[1]]),value = TRUE)
grep(pattern = "^mt-",rownames(sce_list[[2]]),value = TRUE)


pdf("00-1_before_qc.pdf")
for(i in 1:length(sce_list)){

	MT_gene <- grep("^mt-",rownames(sce_list[[i]][["RNA"]]$counts),value = TRUE)
	print(paste(MT_gene,sep=" "))
	
	sce_list[[i]][["percent.mt"]] <- PercentageFeatureSet(sce_list[[i]], pattern = "^mt-")
	
	p <- VlnPlot(sce_list[[i]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size=0, group.by="orig.ident", cols=color[i], ncol = 3)
	print(p)
}
dev.off()


sce.list <- list()

for(i in 1:length(sce_list)){
	j <- names(sce_list)[i]
	sce.list[[j]] <- subset(sce_list[[i]], subset = nFeature_RNA > 200 & percent.mt < 15)
}

sce.list



pdf("00-2_after_qc.pdf")
for(i in 1:length(sce.list)){

	p <- VlnPlot(sce.list[[i]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size=0, group.by="orig.ident", cols=color[i], ncol = 3)
	print(p)
}
dev.off()

```


&nbsp;
# 2. 降维聚类
## 2.1 加载R包
```r
set.seed(101)

library(Seurat)

rm(list=ls())
gc()
setwd("/home/luchun/scRNA/CHY/V2/")


color <- c("#8BC7EB","#CC9FF7","#2276B4","#683F94","#88C774","#E8D674","#E88443","#F04140","#F5A037","#B04848","#92863B","#BA9E9A","#B87354","#FD9A97","#FBBD00","#9D6D5B","#5D48A1","#FD9F00","#AF3E65","#E04D0F","#C597DE","#88AF00","#FF957A","#95290E","#0069B7","#6DBFA3","#F287AB","#008B58","#96C5F2","#C1B07B")

```

## 2.2 降维聚类
```R
#sce.list <- readRDS("rds/01_sce.list2.rds")
#sce.list <- readRDS("rds/01_sce.list.rds")
#sce.list

obj <- merge(sce.list[[1]], y = sce.list[-1],add.cell.ids=names(sce.list))
obj
#23647 features across 29006 samples within 1 assay

DefaultLayer(obj[["RNA"]]) 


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



table(obj$orig.ident)

obj$orig.ident <- factor(obj$orig.ident,levels=c("Ctrl-pbs","Ctrl-WT-BCG","Ac4Mannaz-pbs","Ac4Mannaz-DBCO-BCG"))

	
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


## 2.3 查看marker基因表达
[中性粒细胞标志基因参考Single-cell transcriptome profiling reveals neutrophil heterogeneity in homeostasis and infection](https://pmc.ncbi.nlm.nih.gov/articles/PMC7442692/)

<table>
	<tbody>
		<tr>
        	<th colspan="3" bgcolor=lightgrey> Cell type </th>    
        	<th bgcolor=lightgrey>Marker genes</th> 
   		</tr>
   		<tr>
        	<td colspan="3" align="center" bgcolor=#9e9ac8> HSPC </td>    
        	<td bgcolor=#9e9ac8>'Kit','Cd34','Spink2', 'Adgrg1', 'Cdk6'</td> 
   		</tr>
		<tr>
        	<td colspan="3" align="center" bgcolor=#d73027> Erythroid </td>    
        	<td bgcolor=#d73027>Gata1,Tfrc</td> 
   		</tr>
		<tr>
        	<td colspan="3" align="center" bgcolor=#eb998b> Proliferating </td>    
        	<td bgcolor=#eb998b>'Mki67','Top2a','Pcna'</td> 
   		</tr>
   		<tr>
        	<td colspan="3" align="center" bgcolor=#fddbc8> Immune </td>    
        	<td bgcolor=#fddbc8>'Ptprc'</td> 
   		</tr>
   		<tr>
  		 	<td rowspan="22" align="center" bgcolor=#fddbc8>Immune</td> 
      	 	<td colspan="2" align="center" bgcolor=#4c9568>Monocyte</td> 
		 	<td bgcolor=#4c9568>"Cd14","Vcan",'Fn1', 'F13a1',"Csf1r")</td> 
    	</tr>
    	<tr>
        	<td colspan="2" align="center" bgcolor=#7fb961>Macrophage</td> 
        	<td bgcolor=#7fb961>'Mrc1','C1qa', 'C1qb',"Adgre1",'Vcam1'</td>  
		</tr>
		<tr>
        	<td colspan="2" align="center" bgcolor=#b0d45d>DC</td> 
        	<td bgcolor=#b0d45d>'Itgax','H2-Aa','H2-Ab1','H2-Eb1','Cd74'</td>  
		</tr>
		<tr>
        	<td rowspan="3" align="center" bgcolor=#b0d45d>DC</td> 
			<td align="center" bgcolor=#b0d45d>cDC1</td> 
			<td bgcolor=#b0d45d>'Clec9a','Xcr1'</td> 
		</tr>
		<tr>
        	<td align="center" bgcolor=#b0d45d>cDC2</td> 
			<td bgcolor=#b0d45d>'Sirpa','Clec4a4'</td> 
		</tr>
		<tr>
        	<td align="center" bgcolor=#b0d45d>pDC</td> 
			<td bgcolor=#b0d45d>'Siglech','Bst2','Tcf4'</td> 
		</tr>
		<tr>
        	<td colspan="2" align="center" bgcolor=#ffe788>Neutrophils</td> 
        	<td bgcolor=#ffe788>'Ly6g','S100a8', 'S100a9','Csf3r'</td>  
		</tr>
		<tr>
        	<td rowspan="5" align="center" bgcolor=#ffe788>Neutrophils</td> 
			<td align="center" bgcolor=#ffe788>G1</td> 
			<td bgcolor=#ffe788>Mpo, Elane, Prtn3</td> 
		</tr>
		<tr>
        	<td align="center" bgcolor=#ffe788>G2</td> 
			<td bgcolor=#ffe788>Tcnb, Tuba1b, Chil3, Camp, Ltf, Ngp, Cd177</td> 
		</tr>
		<tr>
        	<td align="center" bgcolor=#ffe788>G3</td> 
			<td bgcolor=#ffe788>Chil3, Camp, Ltf, Ngp, Cd177</td> 
		</tr>
		<tr>
        	<td align="center" bgcolor=#ffe788>G4</td> 
			<td bgcolor=#ffe788>Mmp8, Retnlg</td> 
		</tr>
		<tr>
        	<td align="center" bgcolor=#ffe788>G5</td> 
			<td bgcolor=#ffe788>Cxcr2, Cxcr4, Sell, Il1b, Csf3r</td> 
		</tr>
		<tr>
        	<td colspan="2" align="center" bgcolor=#f06152>Basophil</td> 
			<td bgcolor=#f06152>'Cd200r3', 'Mcpt8'</td> 
		</tr>
		<tr>
        	<td colspan="2" align="center" bgcolor=#cca69c>T cells</td> 
			<td bgcolor=#cca69c>'Cd3g','Cd3d'</td> 
		</tr>
		<tr>
        	<td rowspan="4" align="center" bgcolor=#cca69c>T</td> 
			<td align="center" bgcolor=#cca69c>CD4 T </td> 
			<td bgcolor=#cca69c>"Cd4"</td> 
		</tr>
		<tr>
        	<td align="center" bgcolor=#cca69c>Treg</td> 
			<td bgcolor=#cca69c>'Foxp3','Il2ra'</td> 
		</tr>
		<tr>
        	<td align="center" bgcolor=#cca69c>CD8T</td> 
			<td bgcolor=#cca69c>"Cd8a"</td> 
		</tr>
		<tr>
        	<td align="center" bgcolor=#cca69c>NKT</td> 
			<td bgcolor=#cca69c>'Cd160','Cd226','Cxcr3','Cxcr6','Zbtb16'</td> 
		</tr>
		<tr>
        	<td colspan="2" align="center" bgcolor=#5066a1>NK</td> 
			<td bgcolor=#5066a1>'Klrd1','Klrk1','Klrb1c','Ncr1'</td> 
		</tr>
		<tr>
        	<td colspan="2" align="center" bgcolor=#76afda>B</td> 
        	<td bgcolor=#76afda>'Cd79a','Cd19','Ms4a1', 'Cr2','Ebf1'</td>  
		</tr>
		<tr>
        	<td colspan="2" align="center" bgcolor=#abddff>Plasma</td> 
        	<td bgcolor=#abddff>'Sdc1','Xbp1'</td>  
		</tr>
	</tbody>
</table>


```r

library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)

clus <- "RNA_snn_res.0.4"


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
DC <- c('Itgax','H2-Aa','H2-Ab1','H2-Eb1','Cd74','Flt3')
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

## 2.4 计算DEG
```r

library(EnsDb.Mmusculus.v79)
library(presto)
#BiocManager::install('EnsDb.Mmusculus.v79')
#devtools::install_github('immunogenomics/presto')

clus <- "RNA_snn_res.0.4"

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
#[1] 22336

obj2 <- subset(obj,features=nofilter)
obj2
#22336 features across 29006 samples within 1 assay

levels(obj2)

obj.markers <- FindAllMarkers(
		obj2, min.pct = 0.1, logfc.threshold = 0.25,test.use = "wilcox",only.pos = TRUE
	)

head(obj.markers)
dim(obj.markers)
#[1] 50108     7

write.csv(obj.markers,'DEG_res_0.4.csv',quote=FALSE,row.names=FALSE)

```

# 3. 去除双胞与污染细胞
## 3.1 去除某些亚群
```r
obj_subset <- subset(obj, subset = RNA_snn_res.0.4 %in% c(5,8,16),invert=TRUE)
obj_subset
#23647 features across 26377 samples within 1 assay


p1 <- DimPlot(obj_subset, reduction = "umap", group.by = "RNA_snn_res.0.4",pt.size=1.5, label = TRUE,cols=color,label.size=6)

jpeg("test.jpg")
p1
dev.off()

```


## 3.2 保存数据
```r
DefaultLayer(obj[["RNA"]])

DefaultLayer(obj[["RNA"]]) <- "counts"

obj[["RNA"]]$data <- NULL
obj[["RNA"]]$scale.data <- NULL


obj_subset <- subset(obj, subset = RNA_snn_res.0.4 %in% c(5,8,16),invert=TRUE)

saveRDS(obj, file = "./rds/01_total_umap.rds")
saveRDS(obj_subset, file = "./rds/02_total_rm.rds")


```



&nbsp;
# 4. 重新降维聚类

## 4.1 加载R包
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
setwd("/home/luchun/scRNA/CHY/V2/")



color <- c("#8BC7EB","#CC9FF7","#2276B4","#683F94","#88C774","#E8D674","#E88443","#F04140","#F5A037","#B04848","#92863B","#BA9E9A","#B87354","#FD9A97","#FBBD00","#9D6D5B","#5D48A1","#FD9F00","#AF3E65","#E04D0F","#C597DE","#88AF00","#FF957A","#95290E","#0069B7","#6DBFA3","#F287AB","#008B58","#96C5F2","#C1B07B")

```



## 4.2 读入数据
```r
obj_total <- readRDS("./rds/02_total_rm.rds")
obj_total
#23647 features across 26377 samples within 1 assay

metadata <- obj_total@meta.data
head(metadata)

metadata2 <- metadata[,c(1,4)]
head(metadata2)


obj <- CreateSeuratObject(counts = obj_total[['RNA']]$counts,min.cells=3)
obj
#23186 features across 26377 samples within 1 assay

obj <- AddMetaData(obj,metadata=metadata2)
head(obj@meta.data)


```




## 4.3 降维聚类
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

set.resolutions <- c(0.1,0.2,0.4,0.6,0.8,1,1.2)
obj <- FindClusters(obj, graph.name = "RNA_snn",resolution = set.resolutions)
	

library(clustree)

p2_tree <- clustree(obj@meta.data, prefix = "RNA_snn_res.")

jpeg("02-4_clustree.jpg",width=1000)
p2_tree 
dev.off()

```


## 4.4 查看marker基因表达

```r

library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)

clus <- "RNA_snn_res.0.4"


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

mycolor <- brewer.pal(8,"YlOrRd")[1:8]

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


# 5. 注释细胞类型
## 5.1 计算DEG
```r

library(EnsDb.Mmusculus.v79)
library(presto)
#BiocManager::install('EnsDb.Mmusculus.v79')
#devtools::install_github('immunogenomics/presto')

clus <- "RNA_snn_res.0.4"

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
#[1] 21926

obj2 <- subset(obj,features=nofilter)
obj2
#21926 features across 26377 samples within 1 assay

levels(obj2)

obj.markers <- FindAllMarkers(
		obj2, min.pct = 0.1, logfc.threshold = 0.25,test.use = "wilcox",only.pos = TRUE
	)

head(obj.markers)
dim(obj.markers)
#[1] 39336     7

write.csv(obj.markers,'DEG_res_0.4.csv',quote=FALSE,row.names=FALSE)

```

## 5.2 DotPlot
```r
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)


deg <- read.csv("DEG_res_0.4.csv",header=TRUE)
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
  
  
jpeg("02-8_DotPlot_top10.jpg",height=1400,width=800)
dp
dev.off()
```



## 5.3 featureplot
```r

##fp——————————
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)


#mycolor2 <- rev(brewer.pal(11, "RdYlBu"))

mycolor2 <- c('lightgrey','red','darkred')

genes <- c("Cd4",'Cd8a','Cd8b1')

plt_lis <- list()

for(i in genes){

	plt_lis[[i]] <- FeaturePlot(obj,features=i,reduction="umap",pt.size=0.5,max.cutoff='q95') + scale_color_gradientn(
    colors =mycolor2, 
    #limits = c(0, max(obj2[["RNA"]]$data[i, ])),  
    na.value = mycolor2[length(mycolor2)]) +
	theme(legend.position = c(0.1,0.2))	

}

jpeg("02-9_fp.jpg",width=1200,height=400)
plot_grid(plotlist=plt_lis,ncol=3)
dev.off()


```


## 5.4 定义细胞类型
```r
Anno=data.frame(ClusterID=0:13,Anno='Undefined')

Anno[Anno$ClusterID %in% c(2,4,5,7),2]='T'
Anno[Anno$ClusterID %in% c(6),2]='NK'
Anno[Anno$ClusterID %in% c(12),2]='B'

Anno[Anno$ClusterID %in% c(8,10,11,13),2]='DC'

Anno[Anno$ClusterID %in% c(1,3),2]='Mono/Macro'
Anno[Anno$ClusterID %in% c(0,9),2]='Neutrophil'


Anno

obj@meta.data$Anno = 'Undefined'
for(i in 1:nrow(Anno)){
  obj@meta.data[which(obj@meta.data$RNA_snn_res.0.4 == Anno$ClusterID[i]),'Anno'] <- Anno$Anno[i]
}

obj$Anno <- factor(obj$Anno,levels=c('T',"NK",'B','DC','Mono/Macro','Neutrophil'))


p1 <- DimPlot(obj, reduction = "umap", group.by = "Anno",pt.size=0.5,cols=color,label=TRUE,label.size=5)

jpeg("03-1_anno.jpg",width=530)
p1
dev.off()

pdf("03-1_anno.pdf",width=7.73)
p1
dev.off()


p1 <- DimPlot(obj, reduction = "umap", group.by = "Anno",split.by="orig.ident",ncol=4,pt.size=0.8, label = FALSE,cols=color)

jpeg("03-2_anno.jpg",width=1700)
p1
dev.off()

pdf("03-2_anno.pdf",width=24.79)
p1
dev.off()

```


## 5.5 保存数据
```r
obj_tmp <- obj

DefaultLayer(obj[["RNA"]])

DefaultLayer(obj[["RNA"]]) <- "counts"

obj[["RNA"]]$data <- NULL
obj[["RNA"]]$scale.data <- NULL


saveRDS(obj, file = "./rds/03_total_anno.rds")

```

# 6. 可视化

```r
#obj <- obj_tmp

obj <- readRDS("./rds/03_total_anno.rds")
table(obj$orig.ident)


obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4)

DefaultLayer(obj[["RNA"]]) 

DefaultLayer(obj[["RNA"]]) <- "data"

all.genes <- rownames(obj)
obj <- ScaleData(obj, features = all.genes)
```

## 6.1 计算DEG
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
#[1] 14558

obj2 <- subset(obj,features=nofilter)
obj2
#14558 features across 1930 samples within 1 assay

levels(obj2)

obj.markers <- FindAllMarkers(
		obj2, min.pct = 0.1, logfc.threshold = 0.25,test.use = "wilcox",only.pos = TRUE
	)

head(obj.markers)
dim(obj.markers)
#[1] 11259     7

write.csv(obj.markers,'DEG_Anno.csv',quote=FALSE,row.names=FALSE)

```

## 6.2 DotPlot
```r
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(cowplot)


deg <- read.csv("DEG_Anno.csv",header=TRUE)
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

dp <- DotPlot(obj, features = genes,group.by="Anno",scale.min=5)+
  #coord_flip()+
  theme_bw()+RotatedAxis()+coord_flip()+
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
  
  
jpeg("03-1_DotPlot_top10.jpg",height=1400,width=500)
dp
dev.off()
```

## 6.3 细胞占比堆积条形图
```r

dat <- table(obj$orig.ident,obj$Anno)
dat2 <- apply(dat,1,sum)
dat3 <- dat/dat2
dat4 <- data.frame(dat3)

dat4$Freq <- round(100*dat4$Freq,2)


dat4$Var1 <- factor(dat4$Var1,levels=c("Ctrl-pbs","Ctrl-WT-BCG","Ac4Mannaz-pbs","Ac4Mannaz-DBCO-BCG"))

dat4$Var2 <- factor(dat4$Var2,levels=c('T',"NK",'B','DC','Mono/Macro','Neutrophil'))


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
  scale_fill_manual(values=color)+ # 设置填充颜色
  labs(x='',y = 'Proportion(%)',fill="celltype")+
  RotatedAxis()
  
 
jpeg('03-3_Hist.jpg',width=600)
p
dev.off() 


pdf('03-3_Hist.pdf',width=8.75)
p
dev.off() 


```

## 6.4 细胞占比热图
```r

dat <- as.matrix(table(obj$Anno,obj$orig.ident))
dat


obj.all <- readRDS('/home/luchun/scRNA/CHY/V2/rds/01_total_umap.rds')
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


## 6.5 细胞占比Box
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




