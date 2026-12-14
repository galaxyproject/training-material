---
layout: learning-pathway
tags: [beginner, intermediate, advanced, single-cell, spatial-transcriptomics, spatial2galaxy]
cover-image: shared/images/logos/spatial2galaxy.png
cover-image-alt: "Spatial2Galaxy logo"
type: use
topics:
  - single-cell

# Confirm editorial board membership before submission.
editorial_board:
- khaled196
- poterlowicz-lab
- pavanvidem
- Nilchia
- mbaardwijk

funding:
- spatial2galaxy

title: "Spatial transcriptomics from novice to expert"
description: | 
  This learning path aims to guide you through spatial transcriptomics analysis in Galaxy, starting with the basics of how to use Galaxy then into gene expression analysis and finally covers spatial transcriptomics different techniques. 

  You will learn how to analyse data from imaging-based and sequencing-based spatial transcriptomics technologies and interpret gene expression in the context of tissue organisation. 

  The learning pathway will be expanded as new tutorials become available, with the aim of covering a wider range of spatial transcriptomics technologies and analytical methods. 

  For support throughout these tutorials, join our Galaxy [single cell chat group on Matrix](https://matrix.to/#/#Galaxy-Training-Network_galaxy-single-cell:gitter.im) to ask questions!

pathway:
  - section:  "Module 1: Introduction to Galaxy"
    description: | 
      starting with getting familiar with how to import data, run tools, manage your analysis history and create workflows on the Galaxy platform. This path will also show how to use tags to organise your datasets and keep track of your analysis.
    tutorials:
      - name: galaxy-intro-101
        topic: introduction
      - name: name-tags
        topic: galaxy-interface

  - section: "Module 2: Fundamentals of gene expression analysis"
    description: | 
      This step will prepare you for spatial transcriptomics analysis. You will learn the principles of single-cell RNA-seq data analysis, from preprocessing and generating gene expression matrices to quality control, normalisation, dimensionality reduction and clustering with Scanpy. You will also learn how to identify marker genes and annotate cell populations.
    tutorials:
      - name: scrna-intro
        topic: single-cell
      - name: scrna-preprocessing
        topic: single-cell
      - name: scrna-preprocessing-tenx
        topic: single-cell
      - name: scrna-scanpy-pbmc3k
        topic: single-cell

  - section: "Module 3: Imaging-based spatial transcriptomics"
    description: | 
      You will now apply what you have learnt about single-cell gene expression analysis to data generated using imaging-based spatial transcriptomics technologies. 
      
      You will learn how to perform a complete spatial transcriptomics analysis, from constructing SpatialData objects to exploring the spatial organisation of cells within tissue sections. This module introduces the use of Scanpy, Squidpy and LIANA for gene expression analysis, spatial statistics and ligand-receptor analysis.
    tutorials:
      - name: spatial-melanoma-SPICA
        topic: single-cell
  - section: "Module 4: Sequencing-based spatial transcriptomics"
    description: | 
      You will now explore spatial transcriptomics data generated using sequencing-based technologies and learn how their analysis differs from that of imaging-based data. 
      
      We are going to intoduce a new method for summarising and interpreting some of the results generated during the spatial transcriptomics analysis so this path will start with an introduction to SQL. 
      
      You will then analyse spatial gene expression and interpret your results in the context of tissue histology.
    tutorials:
      - name: sql-basic
        topic: data-science
      - name: sql-advanced
        topic: data-science
      - name: spatial-breast-cancer-tme-SPICA
        topic: single-cell
---

New to Galaxy or spatial transcriptomics? Follow this learning pathway to develop your skills, from the fundamentals of Galaxy to advanced spatial transcriptomics analysis. The pathway will be expanded as new tutorials become available.
