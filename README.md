# Single-cell RNA-seq Analysis

This repository contains R-based single-cell RNA-seq analysis, including dimensionality reduction, clustering, cell type annotation, cell-cell communication analysis, and pseudotime trajectory analysis.

## Analysis

1. **Seurat**: Dimensionality reduction, clustering, and cell type annotation.
2. **CellPhoneDB**: Cell-cell communication analysis.
3. **Destiny**: Density-based pseudotime analysis of CD4+ and CD8+ T cells.
4. **scTour**: Pseudotime trajectory analysis of myeloid cells.
5. **Monocle2**: Pseudotime trajectory analysis of myeloid cells.

## File Structure

```text
.
├── 01-1_annotation.md       # Cell type annotation
├── 01-2_cpdb.md             # CellPhoneDB analysis
├── 01-3_cpdb_plot.md        # Cell communication visualization
├── 02-1_CD4T_destiny.md     # CD4+ T cell pseudotime analysis
├── 02-2_CD8T_destiny.md     # CD8+ T cell pseudotime analysis
├── 03-1_Myeloid.md          # Myeloid cell analysis
├── 03-2_Mye_sctour.md       # scTour trajectory analysis
├── 03-3_Mye_monocle2.md     # Monocle2 trajectory analysis
├── 04-1_cpdb.md             # CellPhoneDB analysis
├── 04-2_cpdb_plot.md        # Cell communication visualization
└── README.md
```

## Environment

- R
- Seurat
- CellPhoneDB
- Destiny
- scTour
- Monocle2
