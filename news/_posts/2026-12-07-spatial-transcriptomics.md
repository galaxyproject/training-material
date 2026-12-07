
---
title: "New Visium and Xenium tutorials for the new Spatial Transcriptomics section in the Single Cell topic"
contributions:
  authorship: [khaled196, poterlowicz-lab, Nilchia, mbaardwijk, pavanvidem]
tags: [gtn, new tutorial, single-cell, spatial-transcriptomics, xenium, visium, new-section, spatial2galaxy]
layout: news
cover: "news/images/2026-12-07-spatial-transcriptomics.png"
coveralt: "New Visium and Xenium tutorials for the new Spatial Transcriptomics section in the Single Cell topic"
---

🚀 The Spatial2Galaxy contributions are now in the GTN! 🎉🎉

The [Spatial2Galaxy project](https://elixir-europe.org/how-we-work/scientific-programme/science/cmr/spatial2) aims to support researchers in the spatial transcriptomics field with Galaxy tools, workflows and training materials, providing insights and guidance on performing spatial transcriptomics analysis in Galaxy.

# New Single Cell section: Spatial Transcriptomics

The new Spatial Transcriptomics section in the Single Cell topic will be a starting point for new tutorials created by the Galaxy single-cell and spatial transcriptomics community to share their experience of using Galaxy for spatial analysis.

[Spatial Transcriptomics section](https://training.galaxyproject.org/training-material/topics/single-cell/#st-spatial)

## New tutorials

The new tutorials are inspired by the [SPICA Galaxy workflow](https://workflowhub.eu/workflows/2174) created by [Amirhossein Naghsh Nilchi](https://training.galaxyproject.org/training-material/hall-of-fame/Nilchia/) and [Pavankumar Videm](https://training.galaxyproject.org/training-material/hall-of-fame/pavanvidem/).

### [Spatial transcriptomics analysis of a primary dermal melanoma section from Xenium](https://training.galaxyproject.org/training-material/topics/single-cell/tutorials/spatial-melanoma-SPICA/tutorial.html)

The tutorial covers the steps to analyse imaging-based spatial transcriptomics data, from importing the data and selecting a region of interest to quality control, filtering, normalisation, feature selection, PCA, UMAP, clustering, marker gene identification, spatial statistics, cell-type annotation and ligand-receptor analysis.

The tutorial uses real melanoma data from 10x Genomics and provides guidance on biological annotation, supporting researchers in both the computational and biological aspects of spatial transcriptomics analysis.

![Flow diagram of the analysis stages, from the SpatialData input through quality control, filtering, normalisation, embedding, clustering, marker ranking, spatial statistics, reference transfer and ligand-receptor ranking, to the processed SpatialData output.]({{ site.baseurl }}/topics/single-cell/images/spatial-melanoma-SPICA/spatial_melanoma_pipeline.png "Analysis stages covered by this tutorial. Blue stages read and describe the data, green stages prepare it for clustering, orange stages interpret the groups, and purple stages package the result.")

### [Spatial transcriptomics analysis of the breast cancer tumour microenvironment with Visium](https://training.galaxyproject.org/training-material/topics/single-cell/tutorials/spatial-breast-cancer-tme-SPICA/tutorial.html)

The tutorial covers the steps to analyse sequencing-based spatial transcriptomics data, from importing the data to quality control, spot and gene filtering, normalisation, feature selection, PCA, UMAP, clustering, marker gene identification, spatial statistics, reference-based annotation and ligand-receptor analysis.

The tutorial uses real breast cancer data from 10x Genomics and provides guidance on the biological interpretation of multicellular capture spots, supporting researchers in both the computational and biological aspects of spatial transcriptomics analysis.

![Flow diagram of the breast-cancer Visium analysis, from SpatialData through quality control, filtering, normalisation, PCA, clustering, marker ranking, spatial statistics, reference transfer and ligand-receptor ranking, ending with the processed table returned to SpatialData.]({{ site.baseurl }}/topics/single-cell/images/spatial-breast-cancer-tme-SPICA/spatial_breast_pipeline.png "The main path uses non-regressed log-normalised expression for PCA, transcriptomic neighbours and downstream analysis. The total-count regression branch is an optional PCA/QC comparison only.")

### Future tutorials

We are working on creating tutorials for fluorescence-based spatial transcriptomics using MERFISH (MERSCOPE) data for colon cancer and a fully R-based workflow for Xenium inspired by our [Seurat Xenium Spatial Transcriptomics workflow](https://workflowhub.eu/workflows/2306), to allow comparison with the Python-based approach.

## Community contributions

We hope that these Spatial2Galaxy tutorials will be useful to the community and pave the way for new tutorials covering additional spatial transcriptomics technologies and biological applications, and showing how Galaxy can support the comparison of alternative analytical methods in spatial transcriptomics.

## Acknowledgements

- [Spatial2Galaxy project](https://elixir-europe.org/how-we-work/scientific-programme/science/cmr/spatial2)
- [ELIXIR](https://elixir-europe.org/)
