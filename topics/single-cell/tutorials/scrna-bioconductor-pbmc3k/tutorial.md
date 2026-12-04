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

This notebook follows an analysis of 3,000 peripheral blood mononuclear cells (PBMCs) using Bioconductor packages.

It uses [`SingleCellExperiment`](https://bioconductor.org/packages/SingleCellExperiment/) as the shared data structure and the [`scrapper`](https://bioconductor.org/packages/scrapper/) package for several analysis steps, following the deprecation of equivalent functionality previously available from [`scuttle`](https://bioconductor.org/packages/scuttle/) and [`scran`](https://bioconductor.org/packages/scran/).

## Libraries

This tutorial showcases the following Bioconductor packages:

- [SingleCellExperiment](https://CRAN.R-project.org/package=SingleCellExperiment) provides the shared data structure passed between functions and packages throughout this workflow.
- [DropletUtils](https://bioconductor.org/packages/DropletUtils/) provides utilities for handling single-cell droplet data.
- [scrapper](https://bioconductor.org/packages/scrapper/) performs an individual step in the single-cell analysis workflow, ranging from quality control to clustering and marker detection.
- [scater](https://bioconductor.org/packages/scater/) provides a toolkit for the analysis of single-cell gene expression data.

It also uses the following CRAN packages:

- [cowplot](https://CRAN.R-project.org/package=cowplot) provides various features that help with creating publication-quality figures with [ggplot2](https://cran.r-project.org/package=ggplot2).

```r
library(cowplot)
library(DropletUtils)
library(scrapper)
library(scater)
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
The function `read10xCounts()` imports and combines them into a `SingleCellExperiment` object.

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

Here, we use arbitrary thresholds suitable for this dataset based on the plots above.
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

### Normalize counts and identify variable genes

The `normalizeRnaCounts.se()` function computes log-normalized counts.

The normalised counts appear as a new assay (called "logcounts" by default) in the `SingleCellExperiment` object.

```r
sce <- scrapper::normalizeRnaCounts.se(sce)
assayNames(sce)
```

Using the normalised counts, the `scrapper::chooseRnaHvgs.se()` selects a number of informative genes for downstream analyses, such as dimensionality reduction and clustering.

It is a wrapper around two key functions:

- `modelGeneVariances()` estimates gene-wise biological and technical variation
- `chooseHighlyVariableGenes()` uses the above gene-wise statistics to select informative genes for downstream analyses

The arguments `more.var.args=` and `more.choose.args=` can be used to pass arguments to each of those two functions.
Alternatively, users may choose to call the two functions themselves. This may be useful to inspect intermediate results.

```r
sce <- scrapper::chooseRnaHvgs.se(
  sce,
  top = 2000,
  more.var.args = list(),
  more.choose.args = list()
)
```

There is no dedicated function to visualise the mean-variance modelling results.

Here we use custom code adapted from the [scrapbook](https://bioconductor.org/books/release/scrapbook/feature-selection.html#selecting-highly-variable-genes) to plot those data, highlighting the selected genes.

```r
sce_rowdata <- rowData(sce)
is_hvg <- sce_rowdata$hvg

plot(sce_rowdata$means, sce_rowdata$variances,
    col=ifelse(is_hvg, "black", "grey"), pch=16, cex=1,
    xlab="Mean of log-expression", ylab="Variance of log-expression")
legend("topright", col=c("black", "grey"), pch=16, legend=c("HVG", "not HVG"))

# Just using approxfun() to make a nice-looking curve for us.
trend.10x <- approxfun(sce_rowdata$means, sce_rowdata$fitted)
curve(trend.10x, add=TRUE, col="dodgerblue", lwd=2)
```
