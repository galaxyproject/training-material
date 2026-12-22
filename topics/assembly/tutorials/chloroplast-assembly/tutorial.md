---
layout: tutorial_hands_on
title: Chloroplast genome assembly
subtopic: hybrid-assembly
zenodo_link: 'https://zenodo.org/record/3567224'

tags:
- plants
- nanopore
- jbrowse2
- biodiversity
questions:
- How can we assemble a chloroplast genome?
objectives:
- Assemble a chloroplast genome from long reads
- Polish the assembly with short reads
- Annotate the assembly and view
- Map reads to the assembly and view
time_estimation: 2h
key_points:
- A chloroplast genome can be assembled with long reads and polished with short reads
- The assembly graph is useful to look at and think about genomic structure
- We can map raw reads back to the assembly and investigate areas of high or low read
  coverage
- We can view an assembly, its mapped reads, and its annotations in JBrowse2
contributions:
  authorship:
    - annasyme
  editing:
    - tflowers15
  funding:
    - unimelb
    - melbournebioinformatics
    - AustralianBioCommons
recordings:
- captioners:
  - annasyme
  date: '2021-02-15'
  galaxy_version: '21.01'
  length: 35M
  youtube_id: eyfCyINTD_E
  speakers:
  - annasyme
- youtube_id: gIcbY9kXdTo
  length: 16M
  galaxy_version: 24.1.2.dev0
  date: '2024-09-12'
  speakers:
  - hannahkimincompbio
  captioners:
  - hannahkimincompbio
  bot-timestamp: 1726113532


---


## What is genome assembly?

Genome assembly is the process of joining together DNA sequencing fragments into longer pieces, ideally up to chromosome lengths.The DNA fragments are produced by DNA sequencing machines, and are called "reads". These are in lengths of about 150 nucleotides (base pairs), to up to a million+ nucleotides, depending on the sequencing technology used. Currently, most reads are from Illumina (short), PacBio (long) or Oxford Nanopore (long and extra-long).

It is difficult to assemble plant genomes as they are often large (for example, 3,000,000,000 base pairs), have many repeat regions (such as transposons), and may be polyploid. This tutorial shows genome assembly for a smaller data set - the plant chloroplast genome - a single circular chromosome which is typically about 160,000 base pairs. It is thought that the the chloroplast evolved from a cyanobacteria that was living in plant cells.

In this tutorial, we will use a subset of a real data set from sweet potato, from the paper {% cite Zhou2018 %}. To find out more about each of the tools used here, see the tool panel page for a summary and links to more information.

><agenda-title></agenda-title>
> In this tutorial we will deal with:
>
> 1. TOC
> {:toc}
>
{: .agenda}

# Upload data

Let's start with uploading the data.

> <hands-on-title>Import the data</hands-on-title>
> 1. Create a new history for this tutorial and give it a proper name
>
>    {% snippet faqs/galaxy/histories_create_new.md %}
>
>    {% snippet faqs/galaxy/histories_rename.md %}
>
> 2. Import from [Zenodo](https://zenodo.org/record/3567224) or a data library (ask your instructor):
>   - FASTQ file with illumina reads: `sweet-potato-chloroplast-illumina-reduced.fastq`
>   - FASTQ file with nanopore reads: `sweet-potato-chloroplast-nanopore-reduced.fastq`
>   - Note: make sure to import the files with "reduced" in the names, not the ones with "tiny" in the names.
>    ```
>    https://zenodo.org/record/3567224/files/sweet-potato-chloroplast-illumina-reduced.fastq
>    https://zenodo.org/record/3567224/files/sweet-potato-chloroplast-nanopore-reduced.fastq
>    ```
>
>    {% snippet faqs/galaxy/datasets_import_via_link.md %}
>
>    {% snippet faqs/galaxy/datasets_import_from_data_library.md %}
{: .hands_on}

# Check read quality

We will look at the quality of the nanopore reads.

> <hands-on-title>Check read quality</hands-on-title>
>
> 1. {% tool [Nanoplot](toolshed.g2.bx.psu.edu/repos/iuc/nanoplot/nanoplot/1.46.2+galaxy0) %}:
>    - *"Select multifile mode"*: `batch`
>    - *"Type of file to work on"*: `fastq`
>    - *"files"*: select the `nanopore FASTQ file`
> 2. **View output**:
>    * There are three output files: an `HTML report`, `NanoStats` and `NanoStats post filtering`.
>    *  Look at the `HTML report` to learn about the read quality.
{: .hands_on}

> <question-title></question-title>
> What summary statistics would be useful to look at?
>
> > <solution-title></solution-title>
> > This will depend on the aim of your analysis, but usually:
> > * **Sequencing depth** (the number of reads covering each base position; also called "coverage"). Higher depth is usually better, but at very high depths it may be better to subsample the reads, as errors can swamp the assembly graph.
> > * **Sequencing quality** (the quality score indicates probability of base call being correct). You may trim or filter reads on quality. Phred quality scores are logarithmic: phred quality 10 = 90% chance of base call being correct; phred quality 20 = 99% chance of base call being correct. More detail [on Wikipedia](https://en.wikipedia.org/wiki/Phred_quality_score).
> > * **Read lengths** (read lengths histogram, and reads lengths vs. quality plots). Your analysis or assembly may need reads of a certain length.
> {: .solution}
{: .question}

*Optional further steps:*
* Find out the quality of your reads using other tools such as fastp or FastQC.
* To visualize base quality using emoji you can also use FASTQE.
* Run FASTQE for the illumina reads. In the output, look at the mean values (the middle row)
* Repeat FASTQE for the nanopore reads. In the tool settings, increase the maximum read length to 30000.
* To learn more, see the [Quality Control tutorial]({{site.baseurl}}/topics/sequence-analysis/tutorials/quality-control/tutorial.html)

# Assemble reads

We will assemble the long nanopore reads.

> <hands-on-title>Assemble reads</hands-on-title>
> 1. {% tool [Flye](toolshed.g2.bx.psu.edu/repos/bgruening/flye/flye/2.9.6+galaxy0) %}:
>    - *"Input reads"*: `sweet-potato-chloroplast-nanopore-reduced.fastq`
>    - *"Estimated genome size"*: `160000`
>    - *Leave other settings as default*
>
> 2. Re-name the `consensus` output file to `flye-assembly.fasta`
>
>    {% snippet faqs/galaxy/datasets_rename.md name="flye-assembly.fasta" %}
>
> 3. **View output**:
>    * There are five output files.
>    * *Note: this tool is heuristic; your results may differ slightly from the results here, and if repeated.*
>    * View the `log` file and scroll to the end to see how many contigs (fragments) were assembled and the length of the assembly.
>    * View the `assembly_info` file to see contig names and lengths.
{: .hands_on}


> <hands-on-title>View the assembly</hands-on-title>
> 1. {% tool [Bandage Info](toolshed.g2.bx.psu.edu/repos/iuc/bandage/bandage_info/2022.09+galaxy2) %}
>    - *"Graphical Fragment Assembly"*: the Flye output file `Graphical Fragment Assembly` (not the "assembly_graph" file)
>    - *Leave other settings as default*
> 2. {% tool [Bandage Image](toolshed.g2.bx.psu.edu/repos/iuc/bandage/bandage_image/2022.09+galaxy4) %}
>    - *"Graphical Fragment Assembly"*: the Flye output file `Graphical Fragment Assembly` (not the "assembly_graph" file)
>    - *"Node length labels"*: `Yes`
>    - *Leave other settings as default*
{: .hands_on}

Your assembly graph may look like this:

![assembly graph](../../images/sweet-potato-assembly-graph.png "Assembly graph of the nanopore reads, for the sweet potato chloroplast genome. In your image, some of the labels may be truncated; this is a known bug under investigation.")

*Note: a newer version of the Flye assembly tool now resolves this assembly into a single circle.*

> <question-title></question-title>
> What is your interpretation of this assembly graph?
> > <solution-title></solution-title>
> > One interpretation is that this represents the typical circular chloroplast structure: There is a long single-copy region (the node of around 78,000 bp), connected to the inverted repeat (a node of around 28,000 bp), connected to the short single-copy region (of around 11,000 bp). In the graph, each end loop is a single-copy region (either long or short) and the centre bar is the collapsed inverted repeat which should have about twice the sequencing depth.
> {: .solution}
{: .question}

> <comment-title>Further Learning</comment-title>
> * Repeat the Flye assembly with different parameters, and/or a filtered read set.
> * You can also try repeating the Flye assembly with an earlier version of the tool, to see the difference it makes. In the tool panel for Flye, click on the 'Versions' button at the top to change.
> * Try an alternative assembly tool, such as Canu or Unicycler.
{: .comment}

# Polish assembly

Short illumina reads are more accurate the nanopore reads. We will use them to correct errors in the nanopore assembly.

First, we will map the short reads to the assembly and create an alignment file.

> <hands-on-title>Map reads</hands-on-title>
> 1. {% tool [Map with BWA-MEM](toolshed.g2.bx.psu.edu/repos/devteam/bwa/bwa_mem/0.7.19) %}:
>    - *"Will you select a reference genome from your history"*: `Use a genome from history`
>    - *"Use the following dataset as the reference sequence"*: `flye-assembly.fasta`
>    - *"Algorithm for constructing the BWT index"*: `Auto. Let BWA decide`
>    - *"Single or Paired-end reads"*: `Single`
>    - *"Select fastq dataset"*: `sweet-potato-illumina-reduced.fastq`
>    - *"Set read groups information?"*: `Do not set`
>    - *"Select analysis mode"*: `Simple Illumina mode`
>2. **Re-name output file**:
>   - Re-name this file `illumina.bam`
{: .hands_on}

Next, we will compare the short reads to the assembly, and create a polished (corrected) assembly file.

> <hands-on-title>Polish</hands-on-title>
> 1. {% tool [pilon](toolshed.g2.bx.psu.edu/repos/iuc/pilon/pilon/1.20.1) %}:
>    - *"Source for reference genome used for BAM alignments"*: `Use a genome from history`
>    - *"Select a reference genome"*: `flye-assembly.fasta`
>    - *"Type automatically determined by pilon"*: `Yes`
>    - *"Input BAM file"*: `illumina.bam`
>    - *"Variant calling mode"*: `No`
>    - *"Create changes file"*: `Yes`
>
> 2. **View output**:
>   * What is in the `changes` file?
>   * Rename the fasta output to `polished-assembly.fasta`
>
>    {% snippet faqs/galaxy/datasets_rename.md name="polished-assembly.fasta" %}
>
> 3. {% tool [Fasta Statistics](toolshed.g2.bx.psu.edu/repos/iuc/fasta_stats/fasta-stats/2.0) %}
>    - Find and run the tool called "Fasta statistics" on both the original flye assembly and the polished version.
{: .hands_on}

> <question-title></question-title>
> How does the polished assembly compare to the unpolished assembly?
> > <solution-title></solution-title>
> > This will depend on the settings, but as an example: your polished assembly might be about 10-15 Kbp longer. Nanopore reads can have homopolymer deletions - a run of AAAA may be interpreted as AAA - so the more accurate illumina reads may correct these parts of the long-read assembly. In the changes file, there may be a lot of cases showing a supposed deletion (represented by a dot) being corrected to a base.
> {: .solution}
{: .question}

*Optional further steps:*
* Run a second round (or more) of Pilon polishing. Keep track of file naming; you will need to generate a new bam file first before each round of Pilon.
* Run an alternative polishing tool, such as Racon. This uses the long reads themselves to correct the long-read (Flye) assembly. It would be better to run this tool on the Flye assembly before running Pilon, rather than after Pilon.

# Annotate the assembly

We can now annotate our assembled genome with information about genomic features.

* A chloroplast genome annotation tool is not yet available in Galaxy; for an approximation, here we can use the tool for bacterial genome annotation, Prokka.

> <hands-on-title>Annotate with Prokka</hands-on-title>
>
> 1. {% tool [Prokka](toolshed.g2.bx.psu.edu/repos/crs4/prokka/prokka/1.14.6+galaxy1) %} with the following parameters (leave everything else unchanged)
>    - {% icon param-file %} *"contigs to annotate"*: `polished-assembly.fasta`
> 2. **View output**:
>    * The GFF and GBK files contain all of the information about the features annotated (in different formats.)
>    * The .txt file contains a summary of the number of features annotated.
>    * The .faa file contains the protein sequences of the genes annotated.
>    * The .ffn file contains the nucleotide sequences of the genes annotated.
{: .hands_on}


Alternatively, you might want to use a web-based tool designed for chloroplast genomes.

* One option is the GeSeq tool, described here. Skip this step if you have already used Prokka above.

> <hands-on-title>Annotate with GeSeq</hands-on-title>
> * Download `polished-assembly.fasta` to your computer (click on the file in your history; then click on the disk icon).
> * In a new browser tab, go to [Chlorobox](https://chlorobox.mpimp-golm.mpg.de/geseq.html) where we will use the GeSeq tool ({% cite Tillich_2017 %}) to annotate our sequence.
> * Upload the `fasta` file there. Information about how to use the tool is available on the page.
> * Once the annotation is completed, download the required files.
> * In Galaxy, import the annotation `GFF3` file.
{: .hands_on}

Now make a JBrowse2 file to view the annotations (the GFF3 file - produced from either Prokka or GeSeq) under the assembly (the polished-assembly.fasta file).

> <hands-on-title>View annotations</hands-on-title>
> 1. {% tool [JBrowse2 genome browser](toolshed.g2.bx.psu.edu/repos/fubar/jbrowse2/jbrowse2/2.13.0+galaxy0) %}:
>    - *"1: Genome for a set of tracks"*:
>        - *"Reference genome source"*: `Use a genome fasta file from the current history`
>            - *"Select a reference genome"*: `polished-assembly.fasta`
>    - *"+ Insert Track Group"*
>        - *"+ Insert Annotation Track"*
>            - *"Track Type"*: `GFF/GFF3 track`
>            - *"Define track data as a history file or an internet URI"*: `Track data from a history file`
>                - *"GFF/GFF3 Track Data"*: the `GFF3` file
>            - *Leave the other track features as default*
> 2. **Re-name output file**:
>    - JBrowse2 may take a few minutes to run. There is one output file: re-name it `view-annotations`
> 3. **View output**:
>    * Click on the eye icon to view. (For more room, collapse the Galaxy Tools panel by clicking on `Tools` on the ribbon on the left side of the window).
>    * The annotation track should be visible by default. Track visibility can be toggled on/off using the `Open track selector` menu icon to the left of the arrow buttons used for navigating along the genome.
>    * Show annotation track labels by toggling the annotation track off and then back on again.
>    * Toggle on the reference genome assembly track. Tracks can be reordered in the JBrowse2 viewer by toggling all tracks off and then toggling tracks on in the order that you want to add them to the viewer (e.g. first toggle on the reference genome track followed by annotation track to display the reference genome at the top of the viewer with the annotations displayed below the reference genome).
>    * Choose a contig in the drop down menu. Zoom in and out with magnifying glass `+` and `-` buttons.
{: .hands_on}

The JBrowse2 output is interactive so you can explore the genome (e.g. zoom in on specific regions and navigate along the genome). Here is an image of the JBrowse2 output showing the annotations:

![jbrowse2_assembly_annotations](../../images/jbrowse2_assembly_annotations.png "Screenshot of JBrowse2 output showing the genome assembly and genome feature annotations.")


# View reads

We will look at the original sequencing reads mapped to the genome assembly. In this tutorial, we will import very cut-down read sets so that they are easier to view.

> <hands-on-title>Import cut-down read sets</hands-on-title>
> 1. {% tool [Import](upload1) %} from [Zenodo](https://zenodo.org/record/3567224) or a data library (ask your instructor):
>   - FASTQ file with illumina reads: `sweet-potato-chloroplast-illumina-tiny.fastq`
>   - FASTQ file with nanopore reads: `sweet-potato-chloroplast-nanopore-tiny.fastq`
>   - Note: these are the "tiny" files, not the "reduced" files we imported earlier.
>    ```
>    https://zenodo.org/record/3567224/files/sweet-potato-chloroplast-illumina-tiny.fastq
>    https://zenodo.org/record/3567224/files/sweet-potato-chloroplast-nanopore-tiny.fastq
>    ```
{: .hands_on}

> <hands-on-title>Map the reads to the assembly</hands-on-title>
> * Map the Illumina reads (the new "tiny" dataset) to the `polished-assembly.fasta`, the same way we did before, using bwa mem.
> * This creates one output file: re-name it `illumina-tiny.bam`
> * Map the Nanopore reads (the new "tiny" dataset) to the `polished-assembly.fasta`. The settings will be the same, except `Select analysis mode` should be `Nanopore`
> * This creates one output file: re-name it `nanopore-tiny.bam`
{: .hands_on}

> <hands-on-title>Visualise mapped reads</hands-on-title>
> 1. {% tool [JBrowse2 genome browser](toolshed.g2.bx.psu.edu/repos/fubar/jbrowse2/jbrowse2/2.13.0+galaxy0) %}:
>    - *"1: Genome for a set of tracks"*:
>        - *"Reference genome source"*: `Use a genome fasta file from the current history`
>            - *"Select a reference genome"*: `polished-assembly.fasta`
>    - *"+ Insert Track Group"*
>        - *"+ Insert Annotation Track"*
>            - *"Track Type"*: `BAM track. Recommend converting to BED/bigWig unless mapping annotations needed`
>            - *"Define track data as a history file or an internet URI"*: `Track data from a history file`
>                - *"BAM Track Data"*: `illumina-tiny.bam`
>            - *Leave the other track features as default*
>    - *"+ Insert Track Group"*
>        - *"+ Insert Annotation Track"*
>            - *"Track Type"*: `BAM track. Recommend converting to BED/bigWig unless mapping annotations needed`
>            - *"Define track data as a history file or an internet URI"*: `Track data from a history file`
>                - *"BAM Track Data"*: `nanopore-tiny.bam`
>            - *Leave the other track features as default*
> 2. **Re-name output file**:
>    - JBrowse2 may take a few minutes to run. There is one output file: re-name it `assembly-and-reads`
> 3. **View output**:
>    * Click on the eye icon to view. (For more room, collapse the Galaxy Tools panel by clicking on `Tools` on the ribbon on the left side of the window).
>    * The BAM tracks should be visible by default. Track visibility can be toggled on/off using the `Open track selector` menu icon to the left of the arrow buttons used for navigating along the genome.
>    * Choose a contig in the drop down menu. Zoom in and out with magnifying glass `+` and `-` buttons.
{: .hands_on}

Here is an image of the JBrowse2 output showing the mapped reads:

![jbrowse2_assembly_reads](../../images/jbrowse2_assembly_reads.png "Screenshot of JBrowse2 output showing the genome assembly and mapped reads.")


> <question-title></question-title>
>
> 1. What are the differences between the nanopore and the illumina reads?
> 2. What are some reasons that the read coverage may vary across the reference genome?
>
> > <solution-title></solution-title>
> > 1. Nanopore reads are longer and have a higher error rate.
> > 2. There may be lots of reasons for varying read coverage. Some possibilities: In areas of high read coverage: this region may be a collapsed repeat. In areas of low or no coverage: this region may be difficult to sequence; or, this region may be a misassembly.
> {: .solution}
{: .question}


# Repeat with new data

*Optional extension exercise*

We can assemble another chloroplast genome using sequence data from a different plant species: the snow gum, *Eucalyptus pauciflora*. This data is from {% cite Wang_etal_2018 %}. It is a subset of the original FASTQ read files (Illumina - SRR7153063, Nanopore - SRR7153095).

> <hands-on-title>Assembly and annotation</hands-on-title>
> * Get data: at this [Zenodo link](https://doi.org/10.5281/zenodo.3600662), then upload to Galaxy.
> * Check reads: Run Nanoplot on the nanopore reads.
> * Assemble: Use Flye to assemble the nanopore reads, then get Fasta statistics *Note: this may take several hours.*
> * Polish assembly: Use Pilon to polish the assembly with short Illumina reads. *Note: Don't forget to map these Illumina reads to the assembly first using bwa-mem, then use the resulting `bam` file as input to Pilon.*
> * Annotate: Use the GeSeq tool at [Chlorobox](https://chlorobox.mpimp-golm.mpg.de/geseq.html) or the Prokka tool within Galaxy.
> * View annotations: Use JBrowse2 to view the assembled, annotated genome.
{: .hands_on}

# Conclusion

