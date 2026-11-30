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
library(ktplots)
library(Seurat)
library(tidyverse)
library(data.table)
library(dplyr)
library(readr)


setwd("/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb_1level/")
rm(list=ls())
gc()

```


# 2. 热图
```r

pvals <- read.delim("./Res/statistical_analysis_pvalues_11_29_2025_224306.txt", check.names = FALSE)


head(pvals)


jpeg("01_counts.jpg")
dat <- plot_cpdb_heatmap(pvals = pvals, cellheight = 20, cellwidth = 20, symmetrical = FALSE, main="Interaction counts",return_tables=TRUE)
dev.off()

dat2 <- dat$count_network

library(pheatmap)

pdf("02_counts.pdf")
pheatmap(dat2, 
    display_numbers = TRUE,
    number_format = "%d",
    number_color = "black",
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    fontsize=13,
    fontsize_number=10,
    cellwidth = 20, cellheight = 20,
    main="Interaction counts",
    angle_col = "45"   
    )
dev.off()

```


# 3. 网络图
```r
library(CellChat)

dat3 <- t(dat$count_network)
index <- c("T","NK","B",'cDC1','cDC2',"pDC",'Monocyte','Macrophage',"Neutrophil")


dat4 <- dat3[index,index]
dat4


cols <- c("#8BC7EB","#CC9FF7","#2276B4","#683F94","#88C774","#167153","#F5A037","#E8D674","#F04140"
)

names(cols) <- c("T","NK","B",'cDC1','cDC2',"pDC",'Monocyte','Macrophage',"Neutrophil")


sources <- 2:9
targets <- 1


jpeg("03_network.jpg")
netVisual_circle(dat4,color.use = cols,sources.use = sources, targets.use = targets, vertex.size.max = 18,edge.width.max = 25,weight.scale = T, label.edge= F,title.name = "Number of interactions",arrow.size = 2)
dev.off()


pdf("03_network.pdf")
netVisual_circle(dat4,color.use = cols,sources.use = sources, targets.use = targets, vertex.size.max = 18,edge.width.max = 25,weight.scale = T, label.edge= F,title.name = "Number of interactions",arrow.size = 2)
dev.off()

```


## 互作强度

```r
#网络图——————————————————————————————————
library(CellChat)

dat <- read.delim("./Res/statistical_analysis_significant_means_11_29_2025_224306.txt", check.names = FALSE)

unique(dat$classification)



a <- c(
"T","NK","B",'cDC1','cDC2',"pDC",'Monocyte','Macrophage',"Neutrophil")

b <- c("T","NK","B",'cDC1','cDC2',"pDC",'Monocyte','Macrophage',"Neutrophil")


total <- c()

for(i in a){

	temp <- paste(i,b,sep="|")
	total <- c(total,temp)
}



df <- dat[,c("classification",total)]


# 替换 NA 为 0
df[is.na(df)] <- 0
index <- which(df$classification == "")
df$classification[index] <- "Undefined"


# 对 classification 列进行分组，并对其余列求和
summarized_df <- df %>%
  group_by(classification) %>%
  summarise(across(everything(), sum, na.rm = TRUE))

# 输出结果
print(summarized_df)


summarized_df2 <- summarized_df[,2:ncol(summarized_df)]

dat2 <- apply(summarized_df2,2,sum)



dat3 <- matrix(dat2,ncol=length(a),nrow=length(a))
rownames(dat3) <- a
colnames(dat3) <- a  
dat <- t(dat3)



cols <- c("#8BC7EB","#CC9FF7","#2276B4","#683F94","#88C774","#167153","#F5A037","#E8D674","#F04140"
)[1:length(a)]

names(cols) <- rownames(dat)


sources <- 2:9
targets <- 1


jpeg("04_network.jpg")
netVisual_circle(dat,color.use = cols,sources.use = sources, targets.use = targets, vertex.size.max = 18,edge.width.max = 25,weight.scale = T, label.edge= F,title.name = "Number of interactions",arrow.size = 2)
dev.off()


pdf("04_network.pdf")
netVisual_circle(dat,color.use = cols,sources.use = sources, targets.use = targets, vertex.size.max = 18,edge.width.max = 25,weight.scale = T, label.edge= F,title.name = "Number of interactions",arrow.size = 2)
dev.off()
```


# 4. 排名
```r


setwd('/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb_1level/')

library(ggplot2)
library(dplyr)

Num <- c(19,18,44,53,31,59,60,27)
names(Num) <- c("NK","B",'cDC1','cDC2',"pDC",'Monocyte','Macrophage',"Neutrophil")

cols <- c("#CC9FF7","#2276B4","#683F94","#88C774","#167153","#F5A037","#E8D674","#F04140")
names(cols) <- c("NK","B",'cDC1','cDC2',"pDC",'Monocyte','Macrophage',"Neutrophil")


# 将数据转换为数据框并排序
df <- data.frame(
  CellType = names(Num),
  Count = Num
)

# 按数值从大到小排序
df <- df %>%
  arrange(Count) %>%
  mutate(CellType = factor(CellType, levels = CellType))
  
  

# 绘制棒棒糖图
p <- ggplot(df, aes(x = CellType, y = Count)) +
  geom_segment(aes(x = CellType, xend = CellType, y = 0, yend = Count),
               color = "gray70", linewidth = 2) +
  geom_point(aes(color = CellType), size = 15) +
  geom_text(aes(label = Count), color = "white", size = 7, fontface = "bold") +
  scale_color_manual(values = cols) +
  coord_flip() +
  theme_bw()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 1/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12),
	plot.title = element_text(size = 20, face = "bold")	)+
  scale_fill_manual(values=cols)+ # 设置填充颜色
  labs(title='Number of incoming interactions for T cells',x='',y = '',fill="celltype")


jpeg("05_Index.jpg",width=600,height=400)
p
dev.off()


pdf("05_Index.pdf",width=8.75,height=5.83)
p
dev.off()
```