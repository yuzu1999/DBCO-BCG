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
library(Seurat)
library(tidyverse)
library(data.table)
library(dplyr)
library(readr)


setwd("/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb_1level/")
rm(list=ls())
gc()

```

# 2. 人类同源基因
```r
sce <- readRDS("/home/luchun/scRNA/CHY/V2/04_Total/obj_Total_anno2.rds")
sce
#22197 features across 24903 samples within 1 assay

sce <- NormalizeData(sce, normalization.method = "LogNormalize", scale.factor = 1e4)

DefaultLayer(sce[["RNA"]]) 

DefaultLayer(sce[["RNA"]]) <- "data"

#all.genes <- rownames(sce)
#sce <- ScaleData(sce, features = all.genes)



#去掉不存在人类同源基因的小鼠基因
mat <- as.matrix(sce[["RNA"]]$data)

gene <- read.csv("/home/luchun/scRNA/YQ/02_mice/mart_export.csv",header=TRUE,sep=",")


na_gene <- which(is.na(match(rownames(mat),gene$`Mouse.gene.name`)))
mat2 <- mat[-c(na_gene),]


gene_index <- match(rownames(mat2),gene$`Mouse.gene.name`)
rownames(mat2) <- gene$`Gene.name`[gene_index]

Gene <- rownames(mat2)
sce_counts <- as.data.frame(mat2) %>% 
        rownames_to_column(var = "Gene")


sce_meta <- data.frame(Cell=rownames(sce@meta.data), Anno=sce@meta.data$Anno4)

file_name1 <- "Mus_counts.txt"
file_name2 <- "Mus_meta.txt"

fwrite(sce_counts,file = file_name1, row.names=FALSE, sep='\t')
fwrite(sce_meta, file = file_name2, row.names=FALSE, sep='\t')



```


# 3. python

```python
#conda activate cellphonedb

import pandas as pd
import sys
import os

pd.set_option('display.max_columns', 100)
os.chdir('/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb_1level/')


cpdb_file_path = '/home/luchun/Ref/cellphonedb.zip'
meta_file_path = '/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb_1level/Mus_meta.txt'
counts_file_path = '/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb_1level/Mus_counts.txt'
out_path = '/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb_1level/Res/'


metadata = pd.read_csv(meta_file_path, sep = '\t')
metadata.head(3)


from cellphonedb.src.core.methods import cpdb_statistical_analysis_method

cpdb_results = cpdb_statistical_analysis_method.call(
    cpdb_file_path = cpdb_file_path,                 # mandatory: CellphoneDB database zip file.
    meta_file_path = meta_file_path,                 # mandatory: tsv file defining barcodes to cell label.
    counts_file_path = counts_file_path,             # mandatory: normalized count matrix - a path to the counts file, or an in-memory AnnData object
    counts_data = 'hgnc_symbol',                     # defines the gene annotation in counts matrix.
    #active_tfs_file_path = active_tf_path,           # optional: defines cell types and their active TFs.
    #microenvs_file_path = microenvs_file_path,       # optional (default: None): defines cells per microenvironment.
    score_interactions = True,                       # optional: whether to score interactions or not. 
    iterations = 1000,                               # denotes the number of shufflings performed in the analysis.
    threshold = 0.1,                                 # defines the min % of cells expressing a gene for this to be employed in the analysis.
    threads = 5,                                     # number of threads to use in the analysis.
    debug_seed = 42,                                 # debug randome seed. To disable >=0.
    result_precision = 3,                            # Sets the rounding for the mean values in significan_means.
    pvalue = 0.05,                                   # P-value threshold to employ for significance.
    subsampling = False,                             # To enable subsampling the data (geometri sketching).
    subsampling_log = False,                         # (mandatory) enable subsampling log1p for non log-transformed data inputs.
    subsampling_num_pc = 100,                        # Number of componets to subsample via geometric skectching (dafault: 100).
    subsampling_num_cells = 1000,                    # Number of cells to subsample (integer) (default: 1/3 of the dataset).
    separator = '|',                                 # Sets the string to employ to separate cells in the results dataframes "cellA|CellB".
    debug = False,                                   # Saves all intermediate tables employed during the analysis in pkl format.
    output_path = out_path,                          # Path to save results.
    output_suffix = None                             # Replaces the timestamp in the output files by a user defined string in the  (default: None).
    )
    


import pickle

with open('/home/luchun/scRNA/CHY/V2/04_Total/cc/cpdb_1level/Res/gex_cpdb_test.pkl', 'wb') as file:
    # 使用dump()函数将列表对象序列化并写入文件
    pickle.dump(cpdb_results, file)
    

```  
	