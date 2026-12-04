---
layout: tutorial_hands_on
title: Clustering 3K PBMCs with Bioconductor
level: Introductory
subtopic: firstsc
priority: 3
zenodo_link: https://zenodo.org/record/3581213
questions:
- How can we identify cell types in single cell RNA-Seq data?
- What are the steps for clustering single cell data with Bioconductor packages?
objectives:
- Explain the steps involved in clustering single cell data
- Evaluate the quality of single cell data and filter out low quality cells
- Prepare single cell data for analysis with Bioconductor packages
- Perform clustering with Bioconductor packages
- Be ready to apply Bioconductor tools to new datasets
time_estimation: 4H
key_points:
- Bioconductor is a large repository of software packages, some of them for single cell data analysis
- Clustering makes single cell datasets easier to understand
- Different tools and parameters should be considered when analysing different datasets
requirements:
- type: internal
  topic_name: single-cell
  tutorials:
  - scrna-preprocessing
  - scrna-preprocessing-tenx
follow_up_training:
- type: internal
  topic_name: single-cell
  tutorials:
  - EBI-retrieval
tags:
- 10x
- R
notebook:
  language: r
contributions:
  authorship:
  - kevinrue
---

## Context

This notebook follows a programming-based analysis of 3,000 peripheral blood mononuclear cells (PBMCs) with Bioconductor packages.
It uses `SingleCellExperiment` as the shared data structure and the [`scrapper`](https://bioconductor.org/packages/scrapper/) package for several analysis steps, following the deprecation of equivalent functionality previously available from [`scuttle`](https://bioconductor.org/packages/scuttle/) and [`scran`](https://bioconductor.org/packages/scran/).

## Libraries

```r
library(cowplot)
library(DropletUtils)
library(scrapper)
library(scater)
library(scuttle)
library(SingleCellExperiment)
```

## Data

### Download the 10x Genomics data

```r
data_dir <- "data"
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

files <- c("genes.tsv", "barcodes.tsv", "matrix.mtx")
urls <- paste0("https://zenodo.org/record/3581213/files/", files)
for (i in seq_along(files)) {
  destination <- file.path(data_dir, files[[i]])
  if (!file.exists(destination)) {
    download.file(urls[[i]], destination, mode = "wb")
  }
}
```

### Import a `SingleCellExperiment`

The 10x files contain a sparse gene-by-cell count matrix, gene names and cell barcodes.
The function `read10xCounts()` imports and combines them into a `SingleCellExperiment`.

```r
sce <- DropletUtils::read10xCounts(
  samples = data_dir,
  row.names = "symbol"
)
sce
```

Using gene symbols as row names makes results easier to interpret; the original identifiers remain in the row metadata.

```r
rowData(sce)
```

Similarly

```r
colData(sce)
```

## Preprocessing

### Calculate quality-control metrics

Mitochondrial genes in this human dataset have symbols beginning with `MT-`.
We can rapidly identify them using the `startsWith()` function.

```r
gene_symbols <- SummarizedExperiment::rowData(sce)$Symbol
is_mito <- startsWith(gene_symbols, "MT-")
which(is_mito)
```

We can then pass their row indices to `quickRnaQc.se()` to calculate per-cell library size, detected genes and mitochondrial proportions.

```r
qc_subsets <- list(
  MT = is_mito
)

sce <- scrapper::quickRnaQc.se(
  sce,
  subsets = qc_subsets,
  more.suggest.args = list(
    num.mads = 3L
  )
)

colData(sce)
```

### Explore quality-control metrics

We can then use `plotColData()` to plot any of the quality-control metrics stored in `colData(sce)`.

Either as individual violin plots:

```r
plot_detected <- scater::plotColData(sce, y = "detected")

plot_sum <- scater::plotColData(sce, y = "sum")

plot_mt <- scater::plotColData(sce, y = "subset.proportion.MT")

cowplot::plot_grid(plotlist = list(plot_detected, plot_sum, plot_mt), nrow = 1)
```

Or as pairwise scatterplots:

```r
plot_detected_sum <- scater::plotColData(sce, y = "detected", x = "sum")

plot_mt_sum <- scater::plotColData(sce, y = "subset.proportion.MT", x = "sum")

cowplot::plot_grid(plotlist = list(plot_detected_sum, plot_mt_sum), nrow = 1)
```

### Filter low-quality cells

Here, we use arbitrary thresholds based on the plots above.
They are starting points for this dataset, not universal cutoffs; inspect the plots and adjust them for other datasets.

```r
keep_cells <- sce$detected >= 200 &
  sce$detected <= 2500 &
  sce$subset.proportion.MT <= 0.05

sce <- sce[, keep_cells]

dim(sce)
```

We can then repeat the same quality-control plots as above, to confirm that we removed extreme outliers and inspect the distribution of remaining cells.

Again, either as individual violin plots:

```r
plot_detected <- scater::plotColData(sce, y = "detected")

plot_sum <- scater::plotColData(sce, y = "sum")

plot_mt <- scater::plotColData(sce, y = "subset.proportion.MT")

cowplot::plot_grid(plotlist = list(plot_detected, plot_sum, plot_mt), nrow = 1)
```

Or as pairwise scatterplots:

```r
plot_detected_sum <- scater::plotColData(sce, y = "detected", x = "sum")

plot_mt_sum <- scater::plotColData(sce, y = "subset.proportion.MT", x = "sum")

cowplot::plot_grid(plotlist = list(plot_detected_sum, plot_mt_sum), nrow = 1)
```
