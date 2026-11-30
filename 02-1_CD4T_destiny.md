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

# 1. 读入数据

```r
library(data.table)
library(tidyr)
library(Seurat)
library(patchwork)
library(Matrix)
library(dplyr)
library(destiny)


set.seed(123)


rm(list=ls())
gc()
setwd("/home/luchun/scRNA/CHY/V2/05_T/CD4T/")

obj_total <- readRDS("/home/luchun/scRNA/CHY/V2/04_Total/obj_Total_anno.rds")
table(obj_total$orig.ident)

```


## 细胞抽样

```r

# 获取细胞元数据并添加细胞名
meta_data <- obj_total@meta.data
meta_data$cell_id <- rownames(meta_data)

# 按样本分组并抽样
selected_cells_df <- meta_data %>%
  group_by(orig.ident) %>%
  slice_sample(n = 5000, replace = FALSE) %>%
  ungroup()

# 创建子集对象
obj_sampled <- subset(obj_total, cells = selected_cells_df$cell_id)

table(obj_sampled$orig.ident)


obj <- subset(obj_sampled, subset =Anno %in% c('Naive_CD4T','CD4T','Treg','Treg_Mki67'))

table(obj$Anno)

saveRDS(obj,'CD4T.rds')




obj <- readRDS('CD4T.rds')

obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4)
#DefaultLayer(obj[["RNA"]]) 

obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)

all.genes <- rownames(obj)
obj <- ScaleData(obj, features = all.genes)

obj <- RunPCA(obj, features = VariableFeatures(object = obj))


```


# 2. 构建扩散映射 (Diffusion Map)  

```r

deg <- read.csv("../CD4T/DEG_Anno.csv",header=TRUE)
head(deg)
dim(deg)
#[1] 6649    7

select_deg <- subset(deg,subset=p_val_adj < 0.05) 
dim(select_deg)
#[1] 906   7

genes <- unique(select_deg$gene)
genes

# 进行扩散映射
dm = destiny::DiffusionMap( data = t( as.matrix(obj[["RNA"]]$scale.data[genes,])) ,n_pcs = 20)
#VariableFeatures(obj)

saveRDS(dm,'CD4T_dm.rds')

```


## 保存
```r

tmp <- data.frame(DC_1 = dm$DC1,
                  DC_2 = dm$DC2)
coord_matrix <- as.matrix(tmp)

diff_map <- CreateDimReducObject(
  embeddings = coord_matrix,
  key = "DC_", # 键名，后续访问时坐标会显示为DC_1, DC_2
  assay = DefaultAssay(obj) # 通常为"RNA"
)

obj[["diffmap"]] <- diff_map



cols <- c("#9ecae1","#2873B3",
"#6a51a3","#9e9ac8")

p1 <- DimPlot(obj, reduction = "diffmap", group.by = "Anno",pt.size=1.5,cols=cols,label=FALSE)

jpeg("04-1_Diffusion.jpg",width=550)
p1
dev.off()



expression_matrix <- obj[["RNA"]]$counts
diffusion_coords <- Embeddings(obj, reduction = "diffmap")
cell_metadata <- obj@meta.data


saveRDS(expression_matrix, file = "expression_matrix.rds")
saveRDS(diffusion_coords, file = "diffusion_coordinates.rds")
saveRDS(cell_metadata, file = "cell_metadata.rds") 

```


# 3. 指定起始细胞
```r

library(Seurat)
packageVersion('Seurat')

rm(list=ls())
gc()
setwd('/home/luchun/scRNA/CHY/V2/05_T/CD4T/')


expression_matrix <- readRDS("expression_matrix.rds")
diffusion_coords <- readRDS("diffusion_coordinates.rds")
cell_metadata <- readRDS("cell_metadata.rds") 


new_seurat_obj <- CreateSeuratObject(counts = expression_matrix,
                                      meta.data = cell_metadata, # 可选
                                      project = "Reconstructed_Project",
                                      assay = "RNA")

diffusion_reduction <- CreateDimReducObject(
  embeddings = diffusion_coords,
  key = "DC_",  
  assay = DefaultAssay(new_seurat_obj) # 通常是"RNA"
)


new_seurat_obj[["diffmap"]] <- diffusion_reduction

new_seurat_obj


p = DimPlot(new_seurat_obj, reduction = 'diffmap',group.by="Anno")
p

CellSelector(plot = p)
[1] "T_Ctrl-pbs_CACACATCTCTCAGACTCAC" "T_Ctrl-pbs_GTGTATTCCTGCGATCGGCG"

```


## 计算伪时间，分支

```r

dm <- readRDS('CD4T_dm.rds')
#obj <- readRDS('CD8T.rds')


tips = c("T_Ctrl-pbs_CACACATCTCTCAGACTCAC")


tips_index <- which(rownames(dm@eigenvectors) %in% tips)



# 计算伪时间
dpt <- DPT(dm, tips = tips_index,w_width = 0.1)

jpeg("04-2_DPT.jpg",width=550)
plot(dpt)
dev.off()

```


# 4.画图

```r

unique(dpt$branch)

vec <- dpt$branch
vec[is.na(vec)] <- "Undefined"
table(vec)


tmp <- data.frame(DC1 = dm$DC1,
                  DC2 = dm$DC2,
                  Anno = obj$Anno,
				  Sample = obj$orig.ident,
                  Branch=vec,
                  DPT = dpt$dpt)
head(tmp)

tmp$Sample <- as.character(tmp$Sample)
tmp$Anno <- as.character(tmp$Anno)

tmp$Sample <- factor(tmp$Sample,levels=c("Ctrl-pbs","Ctrl-WT-BCG","Ac4Mannaz-pbs","Ac4Mannaz-DBCO-BCG"))
tmp$Anno <- factor(tmp$Anno,levels=c('Naive_CD4T','CD4T','Treg','Treg_Mki67'))


saveRDS(tmp,'tmp.rds')

```

## DPT
```r
library(viridis)
library(ggplot2)
library(cowplot)
library(tidyr)
library(tidyverse)

tmp <- readRDS('tmp.rds')
head(tmp)


tmp2 <- subset(tmp,subset= Branch != "Undefined" & Sample != "Ac4Mannaz-pbs")

mycolor <- viridis(n = 8, option = "D")

jpeg("04-3_DPT.jpg",width=550)
ggplot(tmp2, aes(x = DC1, y = DC2, colour = DPT)) +
  geom_point() + 
  scale_color_gradientn(colours=mycolor)+
  xlab("Diffusion component 1") + 
  ylab("Diffusion component 2") +
  theme_bw()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 1/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12) )
dev.off()



library(viridis)

pdf('arrows.pdf')
plot(1, type = "n", xlim = c(0, 10), ylim = c(0, 1), 
     xlab = "", ylab = "", axes = FALSE, asp = 1)

# 生成高分辨率渐变色
n <- 500  # 极高分辨率
mycolor <- viridis(n = n, option = "D")

# 将颜色转换为矩阵（rasterImage需要）
color_matrix <- matrix(mycolor, nrow = 1, ncol = n)

# 使用rasterImage绘制连续渐变条
x_start <- 1
x_end <- 9
y_pos <- 0.5
height <- 0.3  # 条的高度

rasterImage(color_matrix, 
            x_start, y_pos - height/2, 
            x_end, y_pos + height/2,
            interpolate = TRUE)  # 插值使过渡更平滑
arrows(x_end, y_pos, x_end + 0.8, y_pos, 
       col = mycolor[n], lwd = 15, angle = 30, length = 0.3)
dev.off()





pdf("04-3_DPT.pdf",width=8.02)
ggplot(tmp2, aes(x = DC1, y = DC2, colour = DPT)) +
  geom_point() + 
  scale_color_gradientn(colours=mycolor)+
  xlab("Diffusion component 1") + 
  ylab("Diffusion component 2") +
  theme_bw()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 1/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12) )
dev.off()



color <- c("#009E73", "#F0E442", "#0072B2",
"#D55E00", "#CC79A7")

jpeg("04-4_Brach.jpg",width=550)
ggplot(tmp2, aes(x = DC1, y = DC2, colour = Branch)) +
  geom_point() + 
  scale_color_manual(values=color)+
  xlab("Diffusion component 1") + 
  ylab("Diffusion component 2") +
  theme_bw()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 1/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12) )
dev.off()


pdf("04-4_Brach.pdf",width=8.02)
ggplot(tmp2, aes(x = DC1, y = DC2, colour = Branch)) +
  geom_point() + 
  scale_color_manual(values=color)+
  xlab("Diffusion component 1") + 
  ylab("Diffusion component 2") +
  theme_bw()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 1/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12) )
dev.off()



cols <- c("#9ecae1","#2873B3",
"#6a51a3","#9e9ac8")


jpeg("04-5_Anno.jpg",width=550)
ggplot(tmp2, aes(x = DC1, y = DC2, colour = Anno)) +
  geom_point() + 
  scale_color_manual(values=cols)+
  xlab("Diffusion component 1") + 
  ylab("Diffusion component 2") +
  theme_bw()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 1/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12) )
dev.off()



pdf("04-5_Anno.pdf",width=8.02)
ggplot(tmp2, aes(x = DC1, y = DC2, colour = Anno)) +
  geom_point() + 
  scale_color_manual(values=cols)+
  xlab("Diffusion component 1") + 
  ylab("Diffusion component 2") +
  theme_bw()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 1/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12) )
dev.off()



mycolor2 <- rev(brewer.pal(11, "Spectral"))[c(1,2,8,10)]
mycolor2 <-c('#EE7F62','#4690C9','#F7B35B')

jpeg("04-6_Sample.jpg",width=550)
ggplot(tmp2, aes(x = DC1, y = DC2, colour = Sample)) +
  geom_point() + 
  scale_color_manual(values=mycolor2)+
  xlab("Diffusion component 1") + 
  ylab("Diffusion component 2") +
  theme_bw()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 1/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12) )
dev.off()



pdf("04-6_Sample.pdf",width=8.02)
ggplot(tmp2, aes(x = DC1, y = DC2, colour = Sample)) +
  geom_point() + 
  scale_color_manual(values=mycolor2)+
  xlab("Diffusion component 1") + 
  ylab("Diffusion component 2") +
  theme_bw()+
  theme(panel.grid = element_blank(),
	aspect.ratio = 1/1,
    axis.title.x = element_text(size = 20),  # 设置x轴标签字体大小
    axis.title.y = element_text(size = 20),  # 设置y轴标签字体大小
    axis.text.x = element_text(size = 15),    # 设置x轴刻度字体大小
    axis.text.y = element_text(size = 15),     # 设置y轴刻度字体大小
	legend.title = element_text(size = 15),    # 设置图例标题字体大小
    legend.text = element_text(size = 12) )
dev.off()


```


## Anno density
```r

# 1. 加载必要的包
library(ggplot2)
library(dplyr)
library(patchwork) # 用于拼图


plot_data <- tmp2 %>%
  filter(Branch != "Undefined") %>%
  mutate(Branch = factor(Branch, levels = sort(unique(as.numeric(Branch)))))

branch_spans <- plot_data %>%
  group_by(Branch) %>%
  summarise(dpt_min = min(DPT), dpt_max = max(DPT), .groups = 'drop') %>%
  mutate(span = dpt_max - dpt_min) 


unit_dpt <- 0.1 
branch_spans$rel_width <- branch_spans$span / unit_dpt



global_dpt_range <- range(plot_data$DPT)

unified_breaks <- seq(from = floor(global_dpt_range[1]*10)/10,
                      to = ceiling(global_dpt_range[2]*10)/10,
                      by = 0.5)

library(RColorBrewer)

cols <- c("#9ecae1","#2873B3","#6a51a3","#9e9ac8")
names(cols) <- c('Naive_CD4T','CD4T',
'Treg','Treg_Mki67')



plot_list <- list()

for (br in levels(plot_data$Branch)) {

  branch_subset <- plot_data %>%    filter(Branch %in% br)
  span_info <- branch_spans %>% filter(Branch %in% br)
  
  plot_df <- branch_subset %>%
  mutate(DPT_bin = cut(DPT, breaks = 100, include.lowest = TRUE, labels = FALSE)) %>%
  group_by(DPT_bin) %>%
  summarise(
    DPT_min = min(DPT),
    DPT_max = max(DPT),
    DPT_mid = (min(DPT) + max(DPT)) / 2,
    .groups = 'drop'
  ) %>%
  # 然后再合并样本数据
  right_join(
    branch_subset %>%
      mutate(DPT_bin = cut(DPT, breaks = 100, include.lowest = TRUE, labels = FALSE)) %>%
      group_by(DPT_bin, Anno) %>%
      summarise(n = n(), .groups = 'drop') %>%
      group_by(DPT_bin) %>%
      mutate(proportion = n / sum(n)) %>%
      ungroup(),
    by = "DPT_bin"
  )
df <- data.frame(plot_df[,c(4,5,7)])

df_wide <- df %>%
  pivot_wider(
    names_from = Anno, 
    values_from = proportion,
    values_fill = 0 # 将缺失的比例填充为0
  )

x_seq <- seq(min(df_wide$DPT_mid), max(df_wide$DPT_mid), length.out = 500)

df_smooth <- data.frame(DPT_mid = x_seq)

sample_columns <- setdiff(names(df_wide), "DPT_mid") # 获取所有样本列名

for(sample_col in sample_columns) {
  interp_result <- approx(
    x = df_wide$DPT_mid, 
    y = df_wide[[sample_col]], 
    xout = x_seq,
    method = "linear"
  )
  df_smooth[[sample_col]] <- interp_result$y
}


df_smooth_long <- df_smooth %>%
  pivot_longer(
    cols = -DPT_mid,
    names_to = "Anno",
    values_to = "proportion_smooth"
  )

df_smooth_long$Anno <- factor(df_smooth_long$Anno,levels=c('Naive_CD4T','CD4T','Treg','Treg_Mki67'))


p <- ggplot(df_smooth_long, aes(x = DPT_mid, y = proportion_smooth, fill = Anno)) +
  geom_area(position = "stack", alpha = 0.6) + 
  geom_line(aes(color = Anno), position = "stack", size = 0.8, alpha = 1) +
  scale_fill_manual(values=cols)+ 
  scale_color_manual(values = cols) + 
  scale_x_continuous(
      limits = c(min(unified_breaks), max(unified_breaks)), 
      breaks = unified_breaks,                        
      expand = c(0, 0)
    ) +
  labs(title = paste("Branch", br),
         x = "Cell order along CD4+ DPT",
         y = "Normalize cell density") +
  theme_bw() +
    theme(panel.grid = element_blank(),
          aspect.ratio = 1/3,
          axis.title.x = element_text(size = 15),
          axis.title.y = element_text(size = 15),
          axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 10),
          legend.title = element_text(size = 15),
          legend.text = element_text(size = 12))


  
  plot_list[[br]] <- p
}


jpeg("04-7_order.jpg",height=400,width=1500)
plot_grid(plotlist=plot_list,ncol=3)
dev.off()

pdf("04-7_order.pdf",height=5.83,width=21.875)
plot_grid(plotlist=plot_list,ncol=3)
dev.off()

```


## sample density

```r

# 1. 加载必要的包
library(ggplot2)
library(dplyr)
library(patchwork) # 用于拼图


plot_data <- tmp2 %>%
  filter(Branch != "Undefined") %>%
  mutate(Branch = factor(Branch, levels = sort(unique(as.numeric(Branch)))))

branch_spans <- plot_data %>%
  group_by(Branch) %>%
  summarise(dpt_min = min(DPT), dpt_max = max(DPT), .groups = 'drop') %>%
  mutate(span = dpt_max - dpt_min) 


unit_dpt <- 0.1 
branch_spans$rel_width <- branch_spans$span / unit_dpt



global_dpt_range <- range(plot_data$DPT)

unified_breaks <- seq(from = floor(global_dpt_range[1]*10)/10,
                      to = ceiling(global_dpt_range[2]*10)/10,
                      by = 0.5)

library(RColorBrewer)

cols <- rev(brewer.pal(11, "Spectral"))[c(1,2,8,10)]
cols <- c('#EE7F62','#4690C9','#F7B35B')

#names(cols) <- c("Ctrl-pbs","Ctrl-WT-BCG","Ac4Mannaz-pbs","Ac4Mannaz-DBCO-BCG")
names(cols) <- c("Ctrl-pbs","Ctrl-WT-BCG","Ac4Mannaz-DBCO-BCG")



plot_list <- list()

for (br in levels(plot_data$Branch)) {

  branch_subset <- plot_data %>% filter(Branch %in% br)
  span_info <- branch_spans %>% filter(Branch %in% br)
  
  plot_df <- branch_subset %>%
  mutate(DPT_bin = cut(DPT, breaks = 100, include.lowest = TRUE, labels = FALSE)) %>%
  group_by(DPT_bin) %>%
  summarise(
    DPT_min = min(DPT),
    DPT_max = max(DPT),
    DPT_mid = (min(DPT) + max(DPT)) / 2,
    .groups = 'drop'
  ) %>%
  # 然后再合并样本数据
  right_join(
    branch_subset %>%
      mutate(DPT_bin = cut(DPT, breaks = 100, include.lowest = TRUE, labels = FALSE)) %>%
      group_by(DPT_bin, Sample) %>%
      summarise(n = n(), .groups = 'drop') %>%
      group_by(DPT_bin) %>%
      mutate(proportion = n / sum(n)) %>%
      ungroup(),
    by = "DPT_bin"
  )
df <- data.frame(plot_df[,c(4,5,7)])

df_wide <- df %>%
  pivot_wider(
    names_from = Sample, 
    values_from = proportion,
    values_fill = 0 # 将缺失的比例填充为0
  )

x_seq <- seq(min(df_wide$DPT_mid), max(df_wide$DPT_mid), length.out = 500)

df_smooth <- data.frame(DPT_mid = x_seq)

sample_columns <- setdiff(names(df_wide), "DPT_mid") # 获取所有样本列名

for(sample_col in sample_columns) {
  interp_result <- approx(
    x = df_wide$DPT_mid, 
    y = df_wide[[sample_col]], 
    xout = x_seq,
    method = "linear"
  )
  df_smooth[[sample_col]] <- interp_result$y
}


df_smooth_long <- df_smooth %>%
  pivot_longer(
    cols = -DPT_mid,
    names_to = "Sample",
    values_to = "proportion_smooth"
  )

df_smooth_long$Sample <- factor(df_smooth_long$Sample,levels=c("Ctrl-pbs","Ctrl-WT-BCG","Ac4Mannaz-DBCO-BCG"))


p <- ggplot(df_smooth_long, aes(x = DPT_mid, y = proportion_smooth, fill = Sample)) +
  geom_area(position = "stack", alpha = 0.6) + 
  geom_line(aes(color = Sample), position = "stack", size = 0.8, alpha = 1) +
  scale_fill_manual(values=cols)+ 
  scale_color_manual(values = cols) + 
  scale_x_continuous(
      limits = c(min(unified_breaks), max(unified_breaks)), 
      breaks = unified_breaks,                        
      expand = c(0, 0)
    ) +
  labs(title = paste("Branch", br),
         x = "Cell order along CD8+ DPT",
         y = "Normalize cell density") +
  theme_bw() +
    theme(panel.grid = element_blank(),
          aspect.ratio = 1/3,
          axis.title.x = element_text(size = 15),
          axis.title.y = element_text(size = 15),
          axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 10),
          legend.title = element_text(size = 15),
          legend.text = element_text(size = 12))


  
  plot_list[[br]] <- p
}


jpeg("04-8_order.jpg",height=400,width=1500)
plot_grid(plotlist=plot_list,ncol=3)
dev.off()

pdf("04-8_order.pdf",height=5.83,width=21.875)
plot_grid(plotlist=plot_list,ncol=3)
dev.off()

```