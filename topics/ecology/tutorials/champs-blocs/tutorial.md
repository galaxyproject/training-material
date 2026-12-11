---
layout: tutorial_hands_on

title: Champs blocs indicators
questions:
- Which biological questions are addressed by the tutorial?
- Which bioinformatics techniques are important to know for this type of data?
objectives:
- Calculate IVR (Visual Rollover Indicator)
- Compute dissimilarity indice
- Vizualize some diversity indices
time_estimation: 1H
key_points:
- Diversity indicators
- Champs Blocs
- Boulder Fields
tags:
  - ecosystem EBV class
  - EBV dataset
  - EBV workflow
  - marine ecosystems
  - biodiversity
contributions:
  authorship:
  - Marie59
  - yvanlebras
  editing:
  - KontainPluton
  funding:
  - pndb
translations:
   - fr
 
subtopic: ecologyanalysis
---


This tutorial will allow you to better apprehend the workflow for indicators on boulder fields. This will help you understand the effects of global and local changes on marine habitats, and the effectiveness of the management measures adopted, requires standardized monitoring and robust and sensitive indicators reflecting the state of the habitats.

The "mediolittoral boulder fields" habitat harbors a high diversity of micro-habitats and species due to its high structural heterogeneity and its intermediate position on the foreshore, which makes it one of the most diversified mediolittoral habitats and of high ecological interest along the French Channel-Atlantic coast. It is also a very attractive habitat for recreational fishing, which, through the reworking of the blocks, can impact the communities.
Thus, the "mediolittoral boulder fields" habitat has been the subject of several national and local initiatives (including LIFE+ "Experimentation for a sustainable and concerted management of recreational foot fishing in France" 2013-2017) to better assess its status and relate it to the pressure of foot fishing with a view to adapting local management, particularly through the network of Marine Protected Areas (Natura 2000, PNM, PNR etc.).

In particular, these projects have made it possible to develop a network of involved field players and managers and tools for evaluating the ecological status and pressure of fishing on foot:

- the Visual Boulder Turning Indicator (VTI), which is similar to a "landscape" indicator to assess fishing pressure based on architectural criteria;
- the Boulder Field Ecological Quality Index (BFEQ) - the subject of this report - based on biotic and abiotic variables that respond to the disturbance "boulder turning".

Here we will go over the different steps in order to get those 2 indicators and more.


> <agenda-title></agenda-title>
>
> In this tutorial, we will cover:
>
> 1. TOC
> {:toc}
>
{: .agenda}

> <details-title>Short introduction on how Galaxy works</details-title>
>
> You can leave the tutorial and go bask on the main screen by clicking outside of the tutorial screen.
> You can come back to where you left off the tutorial anytime by clicking {% icon level %}.
>
> > <hands-on-title>Log in to Galaxy</hands-on-title>
> > 1. Open your favorite browser (Chrome, Safari or Firefox as your browser, not Internet Explorer!)
> > 2. Browse to your Galaxy instance
> > 3. Log in or register
> >
> > ![Screenshot of Galaxy interface with the register or login button highlighted](../../images/champbloc/galaxy_homepage.png "Galaxy homepage")
> >
> > This is an image of Galaxy Ecology, located at [usegalaxy.eu](https://ecology.usegalaxy.eu/)
> >
> {: .hands_on}
>
> The Galaxy homepage is divided into three panels:
> * Tools on the left
> * Viewing panel in the middle
> * History of analysis and files on the right
>
> ![Screenshot of the Galaxy interface, the tools panel is on the left, the main panel is in the center, and the history is on the right.](../../images/champbloc/galaxy_interface.png "Galaxy interface explanation")
>
> The first time you use Galaxy, there will be no files in your history panel.
{: .details}

Now let's focus on our workflow on boulder field ecological state

![Workflow for boulder field ecological state analysis](../../images/champbloc/workflow.png "Workflow")

# Get data

{% include _includes/cyoa-choices.html option1="Yes" option2="No" default="Yes" text="Are your ESTAMP data ready ?" %}

<div class="No" markdown="1">

1. Download your data from the ESTAMP database at [estamp.ofb.fr](https://estamp.ofb.fr/). In the "Accédez aux données" area on the right of the home page, or directly at [estamp.ofb.fr/donnees](https://estamp.ofb.fr/donnees), open the data export module.
2. To extract your data, the following filters are mandatory:
   - **Type de suivi** = `champs de blocs`
   - **Protocole** = `Suivi IVR+QECB national`

   The other filters are optional: use them to work on specific territories or periods.
3. Run the search, then the extraction: you get a zip archive with your files, to save on your computer.
4. Unzip it. The folder holds 7 .csv files:
   - export.csv
   - fichepecheur.csv
   - bloc_Q1.csv
   - bloc_Q2.csv
   - bloc_Q3.csv
   - bloc_Q4.csv
   - bloc_Q5.csv

   The tools use **export.csv** and **bloc_Q1.csv** to **bloc_Q5.csv**. fichepecheur.csv is not used.

</div>

<div class="Yes" markdown="1">
</div>

> <comment-title>Former ESTAMP export</comment-title>
> The tools still accept the files of the former ESTAMP export (ficheterrain.csv, champbloc_ivr.csv and champbloc_qecb.csv): choose *ESTAMP V1 files* as *"Input data format"* in the tool forms below.
{: .comment}

> <hands-on-title>Data upload</hands-on-title>
> 1. Import the data into Galaxy
>
>  * Open the Galaxy Upload Manager {% icon galaxy-upload %}
>  * Select **Choose local files**
>    ![Choose local files](../../images/champbloc/upload.png "upload your data")
>  * Browse in your computer and get your ESTAMP files (select the six of them: export.csv and bloc_Q1.csv to bloc_Q5.csv)
>
>  * Press **Start**
>    ![Start charging your data](../../images/champbloc/start.png "Start")
>  * Press **Close**
>    ![Close upload your data](../../images/champbloc/close.png "Close")
>  You need to wait for the data to become green on the right panel
>    ![Data ready](../../images/champbloc/after_before.png "Data ready")
>
> > <tip-title>Create a new history</tip-title>
> > Create a new history for this tutorial and give it a name (example: “Champs blocs indicators”) for you to find it again later if needed.
> >
> > {% snippet faqs/galaxy/histories_create_new.md box_type="none" %}
> >
> {: .tip}
{: .hands_on}

> <details-title>What happens to the ESTAMP export</details-title>
>
> The IVR and Dissimilarity tools first convert the export to the format of the former ESTAMP export, then add it after the ESTAMP history embedded in the tools (field surveys up to March 2023). The indicators therefore cover the whole series since 2014.
>
> In ESTAMP, a *sortie* is a field survey of one site on one date, and a *fiche* is the field record filled in for it.
>
> - Field surveys of the export already in the embedded history (same site and date) are not added twice.
> - Draft records are left out, unless *"Include draft fiches"* (draft records) is checked.
> - Field surveys without habitat, extra records for the same habitat and date (the most complete one is kept) and blocks whose number cannot be converted are left out.
> - The list of what was left out or repaired is in the job standard error: click on an output, then on {% icon details %} *Dataset details*, then on *Tool Standard Error*.
> - The record identifier (*ID Fiche* column) given to the new field surveys (from 9000001) changes at each run. The ESTAMP label of the record is kept in the *libellé sortie* column.
{: .details}

> <hands-on-title>Run the whole analysis at once</hands-on-title>
>
> The steps below are also available as a workflow, which takes the six files and runs the three tools.
>
> 1. **Import the workflow** into Galaxy:
>
>    {% snippet faqs/galaxy/workflows_run_trs.md path="topics/ecology/tutorials/champs-blocs/workflows/main_workflow.ga" title="Champs blocs indicators" %}
>
> 2. Run it on your six ESTAMP files.
>
{: .hands_on}


# Computing the Visual Boulder turning Indicator for each site

Based on the proportion of "turned" and "not turned" blocs this indicator vary from 0 to 5 and can be quickly used.

> <tip-title>How to get your tool ?</tip-title>
>
> > <hands-on-title>Use a tool</hands-on-title>
> > 1.  click on for example the {% tool [IVR](toolshed.g2.bx.psu.edu/repos/ecology/cb_ivr/cb_ivr/0.1.0+galaxy0) %} tool or type **ivr** in the tools panel search box (top left)
> > The tool form will be displayed in the central Galaxy panel.
> {: .hands_on}
{: .tip}


## IVR

Go on the tool **IVR**

> <hands-on-title>Calculating IVR</hands-on-title>
>
> 1. {% tool [IVR](toolshed.g2.bx.psu.edu/repos/ecology/cb_ivr/cb_ivr/0.1.0+galaxy0) %} with the following parameters:
>    - {% icon param-select %} *"Input data format"*: `ESTAMP V2 export (export.csv + bloc_Q1 to bloc_Q5)`
>        - {% icon param-file %} *"ESTAMP V2 export.csv"*: `export.csv`
>        - {% icon param-file %} *"ESTAMP V2 bloc_Q1.csv"* to *"ESTAMP V2 bloc_Q5.csv"*: `bloc_Q1.csv` to `bloc_Q5.csv`
>        - {% icon param-check %} *"Include draft fiches"* (draft records): `No`
>        - {% icon param-select %} *"Field separator of the CSV files"*: `Detect from the header line`
>
> 2. Press **Run Tool** (it can take some minutes to process it's normal if you have to wait a bit especially if your internet connection is weak)
>
> 3. Three outputs will appear in your history panel on the right.
>
> 4. View graphs
>  * Once it's green, click on **IVR plot**
>  * Then, click on the {% icon galaxy-eye %} (eye) icon of your output in the history panel.
>
>  The information is displayed in the central panel
>
>   ![IVR](../../images/champbloc/ivr.png "IVR for Bilfot"){:width="620px"}
>
> > <tip-title>Search for your site results</tip-title>
> >
> > 1. In the top of the History panel (on the right) go on the search box
> > 2. Click on the double arrows to display more filter options
> > 3. Type the name of your site (for instance "Bilfot") on the "Filter by name:" criteria then click on "No" for the "Visible:" criteria, as plots are created in a data collection and not directly visible on the history
> >
> >  ![Bilfot filter](../../images/champbloc/filter_data.jpg "Filter IVR for Bilfot"){:width="620px"}
> >
> {: .tip}
> **For your reports you need to download the ones you want. You won't be able to vizualise them directly on Galaxy center panel !**
>
> 5. Download results
>
>  * Click on the output you are interested in for instance **Reports**
>  * Click on {% icon galaxy-save %} (download)
{: .hands_on}

# Computing dissimilarity coefficient for each site

## Dissimilarity
Cleaning out your data in order and then compute de dissimilarity coefficient.
Get the {% tool [Dissimilarity](toolshed.g2.bx.psu.edu/repos/ecology/cb_dissim/cb_dissim/0.1.0+galaxy0) %} tool

> <hands-on-title>Calculate dissimilarity index</hands-on-title>
>
> 1. {% tool [Dissimilarity](toolshed.g2.bx.psu.edu/repos/ecology/cb_dissim/cb_dissim/0.1.0+galaxy0) %} with the following parameters:
>    - {% icon param-select %} *"Input data format"*: `ESTAMP V2 export (export.csv + bloc_Q1 to bloc_Q5)`, with the same files and options as for IVR
>    - {% icon param-select %} *"Quality scale of the plots per site"*: `Reference scale`
>    - {% icon param-text %} *"Last year of the data"*: the year of your last field survey, for instance `2026`
>
>    > <comment-title>Quality scale</comment-title>
>    > The *Reference scale* uses the fixed thresholds of the reference series, so the colours of the plots keep the same meaning from one run to the next. *Computed from the data* recomputes the thresholds from the quartiles of the data given: they change when data are added.
>    {: .comment}
>
> 2. Press **Run Tool** (it can take some minutes to process it's normal if you have to wait a bit especially if your internet connection is weak)
>
> 3. View graphs
>  * Once it's green, click on type of plot you want to see
>  * Then, click on the {% icon galaxy-eye %} (eye) icon of your output in the history panel.
>
>  The information is displayed in the central panel
>
> ![Dissim fs fi](../../images/champbloc/fs_fi.png "face sup and inf dissimilarity"){:width="620px"}
>
> ![Dissim bf bm](../../images/champbloc/bf_bm.png "bloc fixed and mobile dissimilarity"){:width="620px"}
>
> 4. Download your results
>
>  * Click on the output you are interested in
>  * Click on {% icon galaxy-save %} (download)
>
{: .hands_on}

> <comment-title>Serpules and spirorbes</comment-title>
> The recorded abundance of serpules and spirorbes is used; when it is empty, it is computed from the five sub-counts. In the national protocol (ESTAMP V2) these species are recorded as a cover percentage, not a count, so they weigh less in the dissimilarity of the field surveys made since 2023.
{: .comment}

## Diversity indicators
Taking as input cleaned data from the Dissimilarity step tocompute diversity indicators.
Get the {% tool [Diversity indicators](toolshed.g2.bx.psu.edu/repos/ecology/cb_div/cb_div/0.1.0+galaxy0) %} tool

> <hands-on-title>Calculate diversity indicators</hands-on-title>
>
> 1. {% tool [Diversity indicators](toolshed.g2.bx.psu.edu/repos/ecology/cb_div/cb_div/0.1.0+galaxy0) %} with the following parameters:
>    - {% icon param-file %} *"Input clean data"*: `input` (Clean Rdata)
>
> 2. Press **Run Tool**
>
> 3. View graphs
>  * Once it's green, click on type of plot you want to see
>  * Then, click on the {% icon galaxy-eye %} (eye) icon of your output in the history panel.
>
>  The information is displayed in the central panel
>
> ![Div ](../../images/champbloc/simpson.jpg "Simpson indicator"){:width="620px"}
>
>
> 4. Download your results
>
>  * Click on the output you are interested in
>  * Click on {% icon galaxy-save %} (download)
>
{: .hands_on}

# Conclusion
Here you have finished your study on your boulder fields biodiversity state.
