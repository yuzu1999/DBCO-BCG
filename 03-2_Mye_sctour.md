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

rm(list=ls())
gc()
setwd("/home/luchun/scRNA/CHY/V2/01_Mye/sctour/")



color <- c("#8BC7EB","#CC9FF7","#2276B4","#683F94","#88C774","#E8D674","#E88443","#F04140","#F5A037","#B04848","#92863B","#BA9E9A","#B87354","#FD9A97","#FBBD00","#9D6D5B","#5D48A1","#FD9F00","#AF3E65","#E04D0F","#C597DE","#88AF00","#FF957A","#95290E","#0069B7","#6DBFA3","#F287AB","#008B58","#96C5F2","#C1B07B")

```

## 1.2 数据格式转换
```r
#obj2 <- readRDS("../rds/03_Mye_anno.rds")

#obj <- subset(obj2,subset = orig.ident != "Ac4Mannaz-pbs")
obj <- readRDS("../rds/03_Mye_anno.rds")

obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4)

DefaultLayer(obj[["RNA"]]) 

DefaultLayer(obj[["RNA"]]) <- "data"

all.genes <- rownames(obj)
obj <- ScaleData(obj, features = all.genes)

```


```r
obj_total <- obj
unique(obj$orig.ident)

for(i in unique(obj_total$orig.ident)){
# 导出 RNA 计数矩阵

obj <- subset(obj_total,subset = orig.ident == i)

counts <- GetAssayData(obj, slot = "counts", assay = "RNA")
writeMM(counts, file = paste(i,"counts.mtx",sep="_"))

# 导出基因名
write.csv(rownames(counts), file = paste(i,"genes.csv",sep="_"), row.names = FALSE)

# 导出细胞名
write.csv(colnames(counts), file = paste(i,"barcodes.csv",sep="_"), row.names = FALSE)

metadata <- obj@meta.data
write.csv(metadata, paste(i,"metadata.csv",sep="_"), row.names = TRUE)


umap_coords <- Embeddings(obj, reduction = "umap")
pca_coords <- Embeddings(obj, reduction = "pca")


# 分别保存不同降维坐标
write.csv(umap_coords, paste(i,"umap_coords.csv",sep="_"), row.names = TRUE)
write.csv(pca_coords, paste(i,"pca_coords.csv",sep="_"), row.names = TRUE)

}


```



# 2. scTour
## 配置环境
```python
import sctour as sct
#print(f"omicverse version: {sct.__version__}")
import omicverse as ov
#print(f"omicverse version: {ov.__version__}")
#ov.utils.ov_plot_set()
import os
import numpy as np
import scanpy as sc
#print(f"scanpy version: {sc.__version__}")
import anndata as ad
import pandas as pd
from scipy.io import mmread



os.chdir('/home/luchun/scRNA/CHY/V2/01_Mye/sctour/')

sc.settings.set_figure_params(dpi=300, facecolor="white")

# 读取计数矩阵
counts = mmread("Ac4Mannaz-DBCO-BCG_counts.mtx").T.tocsr()

# 读取基因和细胞名称
genes = pd.read_csv("Ac4Mannaz-DBCO-BCG_genes.csv", header=None).squeeze("columns")
cells = pd.read_csv("Ac4Mannaz-DBCO-BCG_barcodes.csv", header=None).squeeze("columns")

if genes.iloc[0] == "x":
    genes = genes.iloc[1:]
    
    
    
genes = genes[:counts.shape[1]]


if len(cells) > counts.shape[0]:
    cells = cells.iloc[1:]
    
    
    
    
cells = cells[:counts.shape[0]]


# 创建 AnnData 对象
adata = sc.AnnData(X=counts)
adata.var_names = genes
adata.obs_names = cells

# 读取元数据，并确保索引匹配
metadata = pd.read_csv("Ac4Mannaz-DBCO-BCG_metadata.csv", index_col=0)
metadata = metadata.loc[adata.obs_names.intersection(metadata.index)]
adata.obs = metadata

# 读取并匹配降维坐标
umap_coords = pd.read_csv("Ac4Mannaz-DBCO-BCG_umap_coords.csv", index_col=0)
umap_coords = umap_coords.loc[adata.obs_names]
adata.obsm["X_umap"] = umap_coords.values


adata
#AnnData object with n_obs × n_vars = 7915 × 21523

adata.obs['Anno'].unique()
adata.obs['Anno'].value_counts()


adata.obs['Anno'] = pd.Categorical(adata.obs['Anno'],categories=['Non-classical Monocytes','Il1rn+ Monocytes','Arg1+ Monocytes',"Monocyte-Derived Macrophage",'Chil3+ M2 TAMs','Mrc1+ M2 TAMs','Prog M2 TAMs'])  


adata.uns['Anno_colors'] = ["#7fb961","#abddff","#b0d45d","#4c9568","#2873B3","#76afda","#ffe788"]




#————————————————————scTour————————————————————————
print(adata.X)

dense_array = adata.X.toarray()
float_array = dense_array.astype(np.float32)
print(float_array.dtype)

adata.X = float_array

print(adata.X)


sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)

sc.pp.highly_variable_genes(adata, flavor='seurat_v3', n_top_genes=2000, subset=True)


#——————————————————————Train the scTour model————————————————————————
tnode = sct.train.Trainer(adata, loss_mode='nb', alpha_recon_lec=0.5, alpha_recon_lode=0.5)
tnode.train()



#——————————————————————Infer cellular dynamics——————————————————————
adata.obs['ptime'] = tnode.get_time()

sc.pl.umap(adata, color='ptime', size=18, show=False,save="_01.png")


mix_zs, zs, pred_zs = tnode.get_latentsp(alpha_z=0.5, alpha_predz=0.5)
adata.obsm['X_TNODE'] = mix_zs


adata.obsm['X_VF'] = tnode.get_vector_field(adata.obs['ptime'].values, adata.obsm['X_TNODE'])


sct.vf.plot_vector_field(adata, zs_key='X_TNODE', vf_key='X_VF', use_rep_neigh='X_TNODE', color='Anno',frameon=False, show=False, legend_loc='none', size=25, alpha=1,save="./figures/stream_02.png")


adata.write_h5ad('Ac4Mannaz-DBCO-BCG_scTour.h5ad',compression='gzip')

```


## 运行
```bash

#运行——————————————————————————
chmod 755 Ac4Mannaz-DBCO-BCG_scTour.py

nohup /home/luchun/anaconda3/envs/scanpy/bin/python -u Ac4Mannaz-DBCO-BCG_scTour.py > Ac4Mannaz-DBCO-BCG_scTour.log 2>&1 &
                
```


## plot
```python


#画图——————————————————————————
import sctour as sct
#print(f"omicverse version: {sct.__version__}")
import omicverse as ov
#print(f"omicverse version: {ov.__version__}")
#ov.utils.ov_plot_set()
import os
import numpy as np
import scanpy as sc
#print(f"scanpy version: {sc.__version__}")
import anndata as ad
import pandas as pd
from scipy.io import mmread



os.chdir('/home/luchun/scRNA/CHY/V2/01_Mye/sctour/')

sc.settings.set_figure_params(dpi=300, facecolor="white")


adata=sc.read_h5ad('Ctrl-pbs_scTour.h5ad')
adata

adata.uns['Anno_colors']
adata.uns['Anno_colors'] = ["#6a51a3","#abddff","#e8743c","#4c9568","#2873B3","#76afda","#ffe788"]


sct.vf.plot_vector_field(adata, zs_key='X_TNODE', vf_key='X_VF', use_rep_neigh='X_TNODE', color='Anno',frameon=False, show=False, legend_loc='none', size=25, alpha=1,save="./figures/stream_Ctrl-pbs_02.png")



##reverse pseudotime
adata.obs['ptime'] = sct.train.reverse_time(adata.obs['ptime'].values)
sc.pl.umap(adata, color='ptime', size=18, show=False,save="_Ctrl-pbs_03.png")

sct.vf.plot_vector_field(adata, reverse=True, zs_key='X_TNODE', vf_key='X_VF', use_rep_neigh='X_TNODE', color='Anno', show=False, frameon=False, size=30, alpha=1,save="./figures/stream_Ctrl-pbs_04.png")

```
