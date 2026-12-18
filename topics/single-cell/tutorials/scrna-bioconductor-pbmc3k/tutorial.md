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

This tutorial is significantly based on the book [Single-cell RNA-seq analysis with scrapper](https://bioconductor.org/books/release/scrapbook/), the successor to ["Orchestrating Single-Cell Analysis with Bioconductor"](https://bioconductor.org/books/release/OSCA/) {% cite amezquita2019orchestrating %}, which provides a more in-depth discussion of the topics covered in this streamlined workflow.
The tutorial also draws from the [Clustering 3K PBMCs with Seurat]({% link topics/single-cell/tutorials/scrna-seurat-pbmc3k/tutorial.md %}) and [Clustering 3K PBMCs with Scanpy]({% link topics/single-cell/tutorials/scrna-scanpy-pbmc3k/tutorial.md %}) tutorials, using the same dataset to facilitate comparison between workflows.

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

To create a parallel tutorial to the tutorial [Clustering 3K PBMCs with Seurat]({% link topics/single-cell/tutorials/scrna-seurat-pbmc3k/tutorial.md %}), input data files are downloaded from these Zenodo links:

```
https://zenodo.org/record/3581213/files/genes.tsv
https://zenodo.org/record/3581213/files/barcodes.tsv
https://zenodo.org/record/3581213/files/matrix.mtx
```

To get started, we use some custom R code to create a directory where we download the input files for this workflow.


```r
data_dir <- "data"
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

download.file("https://zenodo.org/record/3581213/files/genes.tsv", file.path(data_dir, "genes.tsv"), mode = "wb")
download.file("https://zenodo.org/record/3581213/files/barcodes.tsv", file.path(data_dir, "barcodes.tsv"), mode = "wb")
download.file("https://zenodo.org/record/3581213/files/matrix.mtx", file.path(data_dir, "matrix.mtx"), mode = "wb")
```

### Import a `SingleCellExperiment`

The 10x files contain a sparse gene-by-cell count matrix, gene names and cell barcodes.

The function `read10xCounts()` imports and combines them into a `SingleCellExperiment` object.
This is the common data structure adopted by Bioconductor packages to store the matrix as well as gene, cell annotations and other analysis outputs such as dimensionality reduction results.

We set the `samples=` argument to the directory that contains the three 10x files.
Changing `row.names=` from the default `"id"` to `"symbol"` ensures that human-readable gene symbols are used instead of the database-friendlier Ensembl gene identifiers.
Either way, both Ensembl gene identifiers and gene symbols will be stored in the `rowData` component of the `SingleCellExperiment` object and available at all times.

```r
sce <- DropletUtils::read10xCounts(
  samples = data_dir,
  row.names = "symbol"
)
sce
```

Genes being stored as rows in the counts matrix, the `rowData()` function displays metadata about each gene.

```r
rowData(sce)
```

Similarly, cells being stored as columns in the count matrix, the `colData()` function displays metadata about each cell.

```r
colData(sce)
```

## Preprocessing

### Calculate quality-control metrics

In preparation for the calculation of quality control metrics, we need to identify mitochondrial genes in our dataset.
Conveniently, human genes that are encoded in the mitochondrial DNA (rather than in the cell nucleus) have names beginning with `MT-`.
We can rapidly identify them using the `startsWith()` function.

```r
gene_symbols <- SummarizedExperiment::rowData(sce)$Symbol
is_mito <- startsWith(gene_symbols, "MT-")
which(is_mito)
```

We can then pass their row indices to `quickRnaQc.se()` to calculate per-cell library size, detected genes and mitochondrial proportions.
The newly computed per-cell quality control metrics are stored in the `colData` component of the object.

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

We can then use `plotColData()` to plot any of the quality-control metrics stored in the `colData()` component.
Given that `plotColData()` can only plot one QC metric at a time on the y-axis, we use the `cowplot` package to combine them into a single figure.

We can plot quality-control metrics either as individual violin plots:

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

Having visualised the quality control metrics, we can now filter out low-quality cells based on thresholds for the number of detected genes and the percentage of mitochondrial reads.

Here, we use arbitrary thresholds suitable for this dataset based on the plots above.
They are starting points for this dataset, not universal cutoffs; inspect the plots and adjust them for other datasets.

```r
keep_cells <- sce$detected >= 200 &
  sce$detected <= 2500 &
  sce$subset.proportion.MT <= 0.05

sce <- sce[, keep_cells]

dim(sce)
```

We can then produce the same plots as earlier to visualise the new distribution of quality control metrics in the cells that remain after filtering.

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

Having filtered droplets that do not pass our chosen quality control filters, the next step in a standard single-cell RNA-sequencing analysis workflow is normalisation.

In the `scrapper` package, the simple log-normalisation method is implemented in the function 

The normalised counts appear as a new assay (called "logcounts" by default) in the `SingleCellExperiment` object.

```r
sce <- scrapper::normalizeRnaCounts.se(sce)
assayNames(sce)
```

Using the normalised counts, the `chooseRnaHvgs.se()` selects a chosen number of informative genes for downstream analyses, such as dimensionality reduction and clustering.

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

## Dimensionality reduction

At this point, our dataset contains tens of thousands of genes measured in the experiment, including many uninformative genes that either vary very little or are expressed at such low levels that technical variability is difficult to distinguish from true biological signal.

Dimensionality reduction is a family of techniques that aim to capture the main patterns of variation across thousands of genes in a much smaller number of dimensions, thereby reducing memory requirements and helping to remove noise.

### Principal component analysis

We use principal components analysis (PCA) to clean up and compact the log-normalized expression matrix. 

The function `runPca.se()` compacts and denoises the dataset by performing PCA on the (log-)normalized expression matrix.

```r
sce <- scrapper::runPca.se(
  x = sce,
  features = is_hvg,
  number = 50
)
sce
```

We can see that a "PCA" entry appeared in the `reducedDimNames` component of the `SingleCellExperiment` object.
We can call the function `reducedDimNames()` directly to confirm.

```r
reducedDimNames(sce)
```

We can also use the function `plotPCA()` to visualise the first two components of the PCA results.

```r
scater::plotPCA(sce)
```

Without a dedicated function, we only need two lines of custom R code to produce a plot that represents the variance explained by each principal component.
We use that "scree plot" to determine an appropriate number of principal components to use in downstream analyses such as UMAP and clustering.

```r
percent_variance <- 100 * metadata(sce)$PCA$variance.explained /
  metadata(sce)$PCA$total.variance

plot(
  percent_variance,
  log = "y",
  xlab = "Principal component",
  ylab = "Variance explained (%)"
)
```

### Run UMAP

UMAP (uniform manifold approximation and projection) is a more aggressive dimensionality reduction methods that can represent our population structure in a two-dimensional embedding.

Based on the screen plot above, we give it a reasonable number of components from the PCA among those that explain the most variance in the dataset.

```r
sce <- scrapper::runUmap.se(
  x = sce,
  reddim.type = "PCA",
  num.dim = 20
)
sce
```

Again, we can see that a "UMAP" entry appeared in the `reducedDimNames` component of the `SingleCellExperiment` object, confirmed by the function `reducedDimNames()`.

```r
reducedDimNames(sce)
```

Similarly to `plotPCA()`, the function `plotUMAP()` provides a convenient way to quickly visualise the UMAP layout.
Remember that, unlike PCA, the UMAP layout computed here has only two dimensions; there are no additional dimensions to explore.

```r
scater::plotUMAP(sce)
```

## Cluster cells

Clustering is an unsupervised learning technique that partitions a dataset into groups (clusters) based on the similarities between observations.
In the context of scRNA-seq, cells in the same cluster will have similar expression profiles while cells in different clusters will be less similar.
By assigning cells into clusters, we summarize our complex scRNA-seq data into discrete categories for easier human interpretation.

The function `clusterGraph.se()` offers a convenient interface to multiple clustering methods.
It works by constructing a shared-nearest neighbor (SNN) graph from our selected PCA top component, to which it applies community detection algorithms to obtain clusters of cells.

We store the resulting cluster assignments under the name "cluster" in the `colData` component of the `SingleCellExperiment` object.

```r
sce <- scrapper::clusterGraph.se(
  x = sce,
  num.neighbors = 10,
  method = "multilevel",
  resolution = 0.7,
  reddim.type = "PCA",
  output.name = "cluster"
)
table(colData(sce)$cluster)
```

We can then reuse the function `plotUMAP()` to colour cells by their assigned cluster.

```r
scater::plotUMAP(
  sce,
  colour_by = "cluster",
  text_by = "cluster"
)
```

## Find marker genes

Having clustered our cells, the next step is to identify the genes that distinguish clusters from one another, to facilitate their interpretation and annotation.

The function `scoreMarkers.se()` compares each cluster with the other cells.
Its output is a list of per-cluster tables.
Inspect a cluster-specific table to explore candidate markers.

```r
marker_results <- scrapper::scoreMarkers.se(
  x = sce,
  groups = colData(sce)$cluster
)
names(marker_results)
```

For instance, the table of results for cluster "2" can be accessed as follows:

```r
marker_results[["2"]]
```

The table includes several summary statistics that provide different criteria for selecting the "top markers" for a cluster.

We examine the top genes for some annotated biological function or cell type specificity that could be used to identify cluster 1

```r
chosen_markers <- rownames(marker_results[["2"]])[1:6]

scater::plotExpression(
    sce,
    x = "cluster",
    colour_by = "cluster",
    features = chosen_markers
)
```

We can see from the plot above that these are generally good markers for distinguishing cluster 2 from other clusters, although their expression is not exclusive to cluster 2.
