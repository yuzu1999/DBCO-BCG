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

# 1. 环境配置

```r
library(dplyr)
library(Seurat)
library(monocle)
library(RColorBrewer)
#BiocManager::install("monocle")


rm(list=ls())
gc()
setwd("/home/luchun/scRNA/CHY/V2/01_Mye/monocle2")



color <- c("#8BC7EB","#CC9FF7","#2276B4","#683F94","#88C774","#E8D674","#E88443","#F04140","#F5A037","#B04848","#92863B","#BA9E9A","#B87354","#FD9A97","#FBBD00","#9D6D5B","#5D48A1","#FD9F00","#AF3E65","#E04D0F","#C597DE","#88AF00","#FF957A","#95290E","#0069B7","#6DBFA3","#F287AB","#008B58","#96C5F2","#C1B07B")

```

# 2. 数据读入
```r
obj <- readRDS("../rds/03_Mye_anno.rds")

obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4)

DefaultLayer(obj[["RNA"]]) 

DefaultLayer(obj[["RNA"]]) <- "data"

all.genes <- rownames(obj)
obj <- ScaleData(obj, features = all.genes)



#————————————————构建Monocle3所需数据——————————————————
expr_matrix <- as(as.matrix(obj[["RNA"]]$counts),'sparseMatrix')
p_data <- obj@meta.data
f_data <- data.frame(gene_short_name=row.names(obj),row.names=row.names(obj))

pd <- new("AnnotatedDataFrame", data = p_data)
fd <- new("AnnotatedDataFrame", data = f_data)

# 创建monocle对象
cds <- newCellDataSet(expr_matrix, 
		phenoData = pd, 
		featureData = fd, 
		lowerDetectionLimit = 0.5, 
		expressionFamily = negbinomial.size())
#expressionFamily: 数据为TPM/FPKM时设置为tobit(Lower = 0.1)，数据为count时设置为negbinomial.size())


cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)


cds <- detectGenes(cds, min_expr = 0.1)
expressed_genes <- row.names(subset(fData(cds), num_cells_expressed >= 10))

# 查看筛选后的基因个数（用于后面基因的筛选）
length(expressed_genes)
#[1] 18096


saveRDS(cds, "cds.rds")

cds <- readRDS("cds.rds")

```



# 2. Build trajectory
```r
ordering_genes <- VariableFeatures(obj)
ordering_genes


id <- "3"
cds <- setOrderingFilter(cds, ordering_genes)

jpeg(paste("01-1_ordering_genes_",id,".jpg",sep=""))
plot_ordering_genes(cds)
dev.off()



cds <- reduceDimension(cds, 
                       max_components = 2, 
                       num_dim = 20, 
                       reduction_method = 'DDRTree', 
                       sigma = 0.1,
                       #residualModelFormulaStr = "~ orig.ident", #去除样本影响
                       verbose = FALSE)

cds <- orderCells(cds, reverse = FALSE)

color <-c("#6a51a3","#abddff","#e8743c","#4c9568","#2873B3","#76afda","#ffe788")


jpeg(paste("01-2_anno_",id,".jpg",sep=""),width=420)
plot_cell_trajectory(cds, show_cell_names = F, color_by = "Anno") + 
	scale_color_manual(values = color)
dev.off()

pdf(paste("01-2_anno_",id,".pdf",sep=""),width=6.125)
plot_cell_trajectory(cds, show_cell_names = F, color_by = "Anno") + 
	scale_color_manual(values = color)
dev.off()



jpeg(paste("01-3_anno_",id,".jpg",sep=""),width=700)
plot_cell_trajectory(cds, color_by = "Anno", cell_size = 0.5,cell_link_size = 0.5) +
  facet_wrap(~Anno, nrow = 2, scales = "free")+ 
	scale_color_manual(values = color)
dev.off()

pdf(paste("01-3_anno_",id,".pdf",sep=""),width=10.21)
plot_cell_trajectory(cds, color_by = "Anno", cell_size = 0.5,cell_link_size = 0.5) +
  facet_wrap(~Anno, nrow = 2, scales = "free")+ 
	scale_color_manual(values = color)
dev.off()



color2 <- brewer.pal(9, "Reds")[2:9]

jpeg(paste("01-4_Pseudotime_",id,".jpg",sep=""),width=420)
plot_cell_trajectory(cds, show_cell_names = F, color_by = "Pseudotime") + scale_color_gradientn(colors = rev(color2))
dev.off()

pdf(paste("01-4_Pseudotime_",id,".pdf",sep=""),width=6.125)
plot_cell_trajectory(cds, show_cell_names = F, color_by = "Pseudotime") + scale_color_gradientn(colors = rev(color2))
dev.off()


saveRDS(cds,"cds2.rds")
```


# 4. Plot
```r
#####二次排序  (可选)
cds <- orderCells(cds, reverse = T) 
#cds <- orderCells(cds, root = 2) 

color2 <- brewer.pal(11, "Spectral")


jpeg(paste("01-5_Pseudotime_",id,".jpg",sep=""),width=420)
plot_cell_trajectory(cds, show_cell_names = F, color_by = "Pseudotime") + scale_color_gradientn(colors = rev(color2))
dev.off()

pdf(paste("01-5_Pseudotime_",id,".pdf",sep=""),width=6.125)
plot_cell_trajectory(cds, show_cell_names = F, color_by = "Pseudotime") + scale_color_gradientn(colors = rev(color2))
dev.off()


saveRDS(cds,"cds2.rds")

```


```r

library(ggplot2)
library(ggridges)

cds <- readRDS("cds2.rds")

# 将伪时间信息添加到 Seurat 对象的元数据中
pseudotime <- pData(cds)$Pseudotime
max(pseudotime)
min(pseudotime)


obj <- AddMetaData(
  object = obj,
  metadata = pseudotime,
  col.name = "Pseudotime"
)


obj$Anno <- factor(obj$Anno,levels=rev(c('Non-classical Monocytes','Il1rn+ Monocytes','Arg1+ Monocytes',"Monocyte-Derived Macrophage",'Chil3+ M2 TAMs','Mrc1+ M2 TAMs','Prog M2 TAMs')))


meta_data <- obj@meta.data
sorted_meta_data <- meta_data[order(meta_data$Pseudotime), ]

color <- rev(c("#6a51a3","#abddff","#e8743c","#4c9568","#2873B3","#76afda","#ffe788"))

# 绘制平滑峰状图
p <- ggplot(sorted_meta_data, aes(x = Pseudotime, y = Anno, fill =Anno)) +
  geom_density_ridges() +
  scale_fill_manual(values = color)+ 
    labs(
		x = "Pseudotime",
		y = "",
		fill = "Anno") +
	theme_bw()+
	theme(
		panel.grid = element_blank(),
		aspect.ratio = 1/1,
		axis.title.x = element_text(size = 16),  
		axis.title.y = element_text(size = 16),  
	
		axis.text.x = element_text(size = 14),  
		axis.text.y = element_text(size = 14),
		plot.title = element_text(size = 20, face = "bold")
	)

jpeg(paste("01-6_ridge_",id,".jpg",sep=""),width=800)
p
dev.off()


pdf(paste("01-6_ridge_",id,".pdf",sep=""),width=11.67)
p
dev.off()


```
