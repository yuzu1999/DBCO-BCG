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
#——————————————————可视化——————————————————————————

library(tidyverse)
library(data.table)
library(dplyr)
library(readr)
library(RColorBrewer)
library(Seurat)
library(tidyr)

setwd("/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb/")
rm(list=ls())
gc()


```

# 2. 网络图

```r

#网络图——————————————————————————————————
library(CellChat)

dat <- read.delim("/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb2/Res/statistical_analysis_significant_means_11_18_2025_153812.txt", check.names = FALSE)

unique(dat$classification)



a <- c(
'gdT',
'Naive_CD4T','CD4T',
'Treg','Treg_Mki67',
'Naive_CD8T','Eff_CD8T','Ex_CD8T','CD8T_Mki67','Xcr1+ cDC1',"Ccr7+ Activated cDC2","Lilrb4a+ Immunoregulatory cDC2",'Siglech+ pDC')

b <- c('gdT',
'Naive_CD4T','CD4T',
'Treg','Treg_Mki67',
'Naive_CD8T','Eff_CD8T','Ex_CD8T','CD8T_Mki67','Xcr1+ cDC1',"Ccr7+ Activated cDC2","Lilrb4a+ Immunoregulatory cDC2",'Siglech+ pDC')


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



cols <- c("#d73027",
"#9ecae1","#2873B3",
"#6a51a3","#9e9ac8",
"#b0d45d","#167153","#e8743c","#F1CC2F",

"#8BC7EB","#CC9FF7","#2276B4","#683F94"
)[1:length(a)]

names(cols) <- rownames(dat)


sources <- 10:13
targets <- 1:9


jpeg("01_network.jpg",height=900,width=900)
netVisual_circle(dat,color.use = cols,sources.use = sources, targets.use = targets, vertex.size.max = 10,edge.width.max = 15,weight.scale = T, label.edge= F,title.name = "Strength of interactions",arrow.size = 4)
dev.off()


pdf("01_network.pdf",height=8.75,width=8.75)
netVisual_circle(dat,color.use = cols,sources.use = sources, targets.use = targets, vertex.size.max = 10,edge.width.max = 18,weight.scale = T, label.edge= F,title.name = "Strength of interactions",arrow.size = 3)
dev.off()
```


# 3. 信号强度条形图

```r


dat2 <- data.frame(dat[10:13,1:9])


library(tidyr)

# 如果你的数据没有行名作为列，先重置行名
df_long <- dat2 %>% 
  rownames_to_column(var = "Source") %>%  # 将行名转为列
  pivot_longer(
    cols = -Source,                       # 选择除 group 外的所有列
    names_to = "Target",                 # 新列名
    values_to = "Score"                  # 值列名
  )
  
  
df_long$Target <- factor(df_long$Target,levels=c('gdT',
'Naive_CD4T','CD4T',
'Treg','Treg_Mki67',
'Naive_CD8T','Eff_CD8T','Ex_CD8T','CD8T_Mki67'))
df_long$Source <- factor(df_long$Source,levels=c('Xcr1+ cDC1',"Ccr7+ Activated cDC2","Lilrb4a+ Immunoregulatory cDC2",'Siglech+ pDC'))

cols2 <- cols[levels(df_long$Source)]

p <- ggplot(data = df_long, aes(x = Target,y = Score, fill = Source)) +
geom_bar(stat = "identity", position = "dodge") +
 theme_bw()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 1/1.5,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12) )+
  scale_fill_manual(values=cols2)+ # 设置填充颜色
  #scale_fill_gradientn(colors = brewer.pal(9, "YlOrRd")[2:8],limits = c(10.699, 25.602)) +
  labs(x='',y = 'Strength of interactions',fill="Celltype")+
  RotatedAxis()
  


jpeg("02_bar.jpg",height=600,width=600)
p
dev.off()


pdf("02_bar.pdf",height=8.75,width=8.75)
p
dev.off()




#信号加和堆积条形图——————————————————————————————————
dat <- read.delim("/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb2/Res/statistical_analysis_significant_means_11_18_2025_153812.txt", check.names = FALSE)

unique(dat$classification)



a <- c('Xcr1+ cDC1',"Ccr7+ Activated cDC2","Lilrb4a+ Immunoregulatory cDC2",'Siglech+ pDC')

b <- c('gdT',
'Naive_CD4T','CD4T',
'Treg','Treg_Mki67',
'Naive_CD8T','Eff_CD8T','Ex_CD8T','CD8T_Mki67')


total <- c()

for(i in a){

	temp <- paste(i,b,sep="|")
	total <- c(total,temp)
}
total



df <- dat[,c("classification",total)]
df[1:4,1:4]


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


dat <- as.matrix(summarized_df[,2:ncol(summarized_df)])
rownames(dat) <- summarized_df$classification
dim(dat)
#[1] 149  66

dat_cleaned <- dat[rowSums(dat) != 0, ]
dim(dat_cleaned)
#[1] 21 18

dat_cleaned[1:4,1:4]

library(pheatmap)


jpeg("03-1_class.jpg",width=800)
pheatmap(dat_cleaned, 
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    main="classification means",
    scale="row",
    angle_col = "45",
    border_color = NA,
    fontsize_row = 8,
    fontsize_col = 8
    )
dev.off()


dat2 <- data.frame(dat_cleaned)
colnames(dat2) <- colnames(dat_cleaned)
dat2$grp <- rownames(dat2)


dat3 <- gather(dat2, key = "L_R", value = "means",-grp)


library(RColorBrewer)
color.vector <- c(
"#2873B3","#2EBEBE","#74B346","#167153","#F1CC2F","#d73027","#fc9272","#4a1486","#6a51a3","#9e9ac8","#b0d45d","#ffe788","#e8743c","#ffc556")

color <- color.vector[1:length(unique(dat3$grp))]
names(color) <- unique(dat3$grp)
color
saveRDS(color,'color.rds')

dat3$L_R <- factor(dat3$L_R,levels=total)


p <- ggplot(dat3, aes(x = L_R, y= means))+
  geom_bar(stat = 'identity',aes(fill = grp)) +
  scale_fill_manual(values=color)+ # 设置填充颜色
  labs(x='Interaction',y = 'Sum of means values',fill="Signaling classification")+
  theme_bw() +
  theme(
    panel.grid = element_blank(),
	aspect.ratio = 1/1.5,
    axis.title.x = element_text(size = 15),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 15),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 6),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 10),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 10),    # 设置图例标题字体大小
    legend.text = element_text(size = 8)  
  )+
  RotatedAxis()

jpeg('03-2_hist.jpg',width=600)
p
dev.off()

pdf('03-2_hist.pdf',width=8.75)
p
dev.off()

```


# 4. 气泡图
```r

#气泡图——————————————————————————————————
rm(list=ls())
gc()


library(tidyverse)



a <- c("Ccr2+ moDC","cDC2","Ccr7+ cDC2","Mki67+ cDC2",'Mki67+ cDC1','Xcr1+ cDC1','Siglech+ pDC')
a <- c("Monocyte-Derived Macrophage",'Arg1+ Immunosuppressive Monocytes','Non-classical monocytes','Prog M2 TAMs','Chil3+ M2 TAMs','Mrc1+ M2 TAMs','Il1rn+ M2 TAMs')


b <- c('gdT',
'Naive_CD4T','CD4T',
'Treg','Treg_Mki67',
'Naive_CD8T','Eff_CD8T','Ex_CD8T','CD8T_Mki67')

total <- c()

for(i in a){

	temp <- paste(i,b,sep="|")
	total <- c(total,temp)
}
total






#means——————————————————————————————————

means <- read.delim("/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb/Res/statistical_analysis_means_11_21_2025_011237.txt", check.names = FALSE)
pvals <- read.delim("/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb/Res/statistical_analysis_pvalues_11_21_2025_011237.txt", check.names = FALSE)


my_mean <- means[,c("interacting_pair","classification",total)]

dim(my_mean)
#[1] 1698   38


my_p <- pvals[,c("interacting_pair","classification",total)]

dim(my_p)
#[1] 1698   38


identical(my_mean$interacting_pair,my_p$interacting_pair)



#去除全部不显著的互作对————————————————————
my_p_cleaned <- my_p[rowSums(my_p[, 3:ncol(my_p)] < 0.05) > 0, ]
dim(my_p_cleaned)
#[1] 119  38

my_mean_cleaned <- my_mean[rowSums(my_p[, 3:ncol(my_p)] < 0.05) > 0, ]
dim(my_mean_cleaned)
#[1] 119  38



# 定义 0-1 标准化函数————————————————————
min_max_scale <- function(x) {
  (x - min(x)) / (max(x) - min(x))
}

my_mean_cleaned_scaled <- my_mean_cleaned
my_mean_cleaned_scaled[, 3:ncol(my_mean_cleaned_scaled)] <- t(apply(my_mean_cleaned[, 3:ncol(my_mean_cleaned)], 1, min_max_scale))

head(my_mean_cleaned_scaled)






my_p_cleaned2 <- gather(my_p_cleaned, key = "pairs", value = "p",-c(interacting_pair,classification))

my_mean_cleaned_scaled2 <- gather(my_mean_cleaned_scaled, key = "pairs", value = "means",-c(interacting_pair,classification))


head(my_p_cleaned2)
head(my_mean_cleaned_scaled2)

my_mean_cleaned_scaled2$p <- my_p_cleaned2$p



write.csv(my_mean_cleaned_scaled2,'my_mean_cleaned_scaled2_mye.csv',row.names=FALSE)

head(my_mean_cleaned_scaled2)


#intersect(my_mean_cleaned_scaled2$interacting_pair,select)

my_dat <- data.frame(my_mean_cleaned_scaled2)
#my_dat <- subset(my_mean_cleaned_scaled2,subset= interacting_pair %in% select)

unique(my_dat$interacting_pair)

head(my_dat)


#my_dat$interacting_pair <- factor(my_dat$interacting_pair,levels=select)

my_dat$pairs <- factor(my_dat$pairs,levels=total)


library(ggplot2)

mycolor2 <- brewer.pal(11, "Spectral")

unique(my_dat$classification)



p <- ggplot(my_dat, aes(x = pairs, y = interacting_pair)) +
  # 绘制气泡，大小和颜色基于means
  geom_point(aes(size = means, color = means), shape = 16) +
  geom_point(data = subset(my_dat, p < 0.05), 
             aes(size = means), 
             shape = 21, color = "black", stroke = 1, show.legend = FALSE) +
  #scale_color_gradient(low = "#9E0142", high = "#5E4FA2", name = "Means") +
  scale_color_gradientn(colors = rev(mycolor2),name = "Means")+
  scale_size_continuous(range = c(0, 8), name = "Means") +
  labs(x = "", y = "", title = "Interactions between Mono/macro and T cells") +
  theme_bw() +
  theme(
    aspect.ratio = 1/1,
    axis.text.x = element_text(angle = 45, hjust = 1, size = 13),
    axis.text.y = element_text(size = 13),
    plot.title = element_text(size = 20, face = "bold", color = "black", hjust = 0.5),  
    legend.position = "right",
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) 

# 首先对数据进行聚类排序
mat <- my_dat %>% 
  dplyr::select(interacting_pair, pairs, means) %>%
  pivot_wider(names_from = pairs, values_from = means) %>%
  column_to_rownames("interacting_pair") %>%
  as.matrix()

# 对行进行聚类并获取顺序
row_order <- hclust(dist(mat, method = "euclidean"), method = "complete")$order
ordered_pairs <- unique(my_dat$interacting_pair)[row_order]


my_dat2 <- my_dat

# 更新因子水平
my_dat2$interacting_pair <- factor(my_dat2$interacting_pair, levels = ordered_pairs)

# 绘制图形
p <- ggplot(my_dat2, aes(x = pairs, y = interacting_pair)) +
  geom_point(aes(size = means, color = means), shape = 16) +
  geom_point(data = subset(my_dat2, p < 0.05), 
             aes(size = means), 
             shape = 21, color = "black", stroke = 1, show.legend = FALSE) +
  scale_color_gradientn(colors = rev(mycolor2), name = "Means") +
  scale_size_continuous(range = c(0, 8), name = "Means") +
  labs(x = "", y = "", title = "Interactions between Mono/macro and T cells") +
  theme_bw() +
  theme(
    aspect.ratio = 2/1,
    axis.text.x = element_text(angle = 45, hjust = 1, size = 13),
    axis.text.y = element_text(size = 13),
    plot.title = element_text(size = 20, face = "bold", color = "black", hjust = 0.5),  
    legend.position = "right",
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )
  
  
pdf("04_dotplot_Mye.pdf",height=30,width=17)
p
dev.off() 



```
