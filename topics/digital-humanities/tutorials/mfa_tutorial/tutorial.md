---
layout: tutorial_hands_on
title: Phonetic research using MFA, Praat, and new-fave
level: Introductory
zenodo_link: 'https://zenodo.org/record/2491726'
questions:
  - What is forced alignment, and how can the Montreal Forced Aligner (MFA) be used to align audio recordings with their transcriptions?
  - How can out-of-vocabulary words be identified and added to a pronunciation dictionary?
  - How can phone-level alignments be generated and validated using Praat?
  - How can vowel formant measurements be extracted from aligned speech using new-fave?
  - What are the different new-fave output formats, and how can they be used for phonetic and sociolinguistic analysis?
objectives:
- Use the Montreal Forced Aligner to break down speech into its smallest sounds and align them with their corresponding transcription.
- Verify the alignments in Praat.
- Use new-fave to automatically extract the vowel measurements from the aligned TextGrids.
requirements:
  - type: "internal"
    topic_name: digital-humanities
    tutorials:
      - introduction_to_dh
time_estimation: 2H
contributions:
  authorship:
    - wallajess
  reviewing:
    - Sch-Da
  testing:
    - Sch-Da
  funding:
    - nfditextplus
answer_histories:
  - label: "UseGalaxy.eu"
    history: https://usegalaxy.eu/histories/view?id=11ac94870d0bb33ab1afe4c27a4e8e37
    date: 2026-12-07
---

This tutorial explains how to use the Montreal Forced Aligner (MFA) ({% cite mcauliffe17_interspeech %}),
verify its output in Praat ({% cite Praat %}), and automatically extract vowel formant measurements with new-fave ({% cite fruehwald-maier-2026 %}) on the Galaxy platform.

The aligner breaks down speech into its smallest possible sounds (phones) and aligns the individual
sounds to their corresponding orthographic transcription. For example, the word 'fox' is broken down
into four sounds: F AA K S or /f ɑː k s/ (depending on whether you use ARPAbet or IPA for the transcription). The phonetic transcription of
each sound is given a precise time boundary to match it to the corresponding sound in the audio file.
Each sound can then be analyzed individually without the need for lengthy manual segmentation. For example, researchers can then
measure and compare each pronunciation of a certain sound in very little time.

To achieve this, MFA has acoustic models and pronunciation dictionaries for numerous languages,
which can be selected in Galaxy.

To achieve this, MFA has built-in acoustic models and pronunciation dictionaries for numerous languages,
which can be selected in Galaxy. MFA outputs an aligned TextGrid, which is then used for the input of new-fave along
with the original audio file. New-fave extracts the vowel formant measurements from the audio based on the aligned
transcriptions. It outputs multiple file options that include point measurements, full formant tracks,
and Discrete Cosine coefficients.

MFA requires an audio or video file and an orthographic transcription as a TextGrid file.
Audio can be transcribed using e.g. Elan ({% cite wittenburg-etal-2006-elan %}) or Praat ({% cite Praat %}),
which is available in Galaxy as an Interactive Tool. Speech should be segmented into breath groups (the speech in
between two breaths) and the transcript exported as a TextGrid. The audio file and TextGrid can be uploaded individually
or be compressed into one .zip file to be uploaded into Galaxy.

> <agenda-title></agenda-title>
>
> In this tutorial, we will cover:
>
> 1. TOC
> {:toc}
>
{: .agenda}

# Preprocessing

Audio or video files must first be segmented and transcribed using e.g. Elan ({% cite wittenburg-etal-2006-elan %}) or Praat
({% cite Praat %}) and the transcript exported as a TextGrid (alternatively as a .lab/.txt file but these must be pasted in as a single line). The TextGrid should contain a single
tier with short intervals (a breath group). Each interval should correspond to an utterance in the audio file. The tier name can be a speaker ID (though this is not necessary).

It is also possible to use automated speech recognition to pre-transcribe the files to speed up the transcription process. Please see steps 1 and 2 of
[Transcribing Audio and Video files with Automated Speech Recognition](https://gxy.io/GTN:T00577) for how to do this in Galaxy. Since automated speech recognition is not perfect, it is important to inspect the output and correct the segmentation and transcription. Once you are satisfied with the transcription, export it as a TextGrid file for further processing.

## Required data formats
The filenames of the audio/video file and the transcript must be identical except
for the extension (e.g. .wav or .TextGrid). It is helpful to have the speaker ID
prefix to the filename (e.g. JW_interview.wav, JW_interview.TextGrid), then you
can instruct the aligner to use the corresponding number of characters (2 in the previous example) as the speaker information. This speaker ID will be retained in the output, allowing you to later identify and analyze speech patterns by speaker.

These should then be compressed into one .zip file to be uploaded into Galaxy.

## Data Validation Checklist

Before uploading, verify your files meet these requirements:

- {% icon param-check %} Audio file and TextGrid have identical base filenames (e.g., `JW_interview.wav` and `JW_interview.TextGrid`)
- {% icon param-check %} Audio format is WAV or MP3 (WAV is best for quality)
- {% icon param-check %} TextGrid contains a single tier with short intervals, each representing one breath group
- {% icon param-check %} Transcription text matches the actual spoken content (typos will cause alignment errors)
- {% icon param-check %} Speaker ID prefix is consistent, if present (e.g. all files start with 2-3 character speaker code)

The following example file matches the above criteria and will be used in the next steps.

## Uploading the data
> <hands-on-title> Data Upload </hands-on-title>
>
> 1. Create a new history for this tutorial
> 2. Import your files or if you want to follow the tutorial use the files from [Zenodo]({{ page.zenodo_link }}) or from
>    the shared data library (`GTN - Material` -> `{{ page.topic_name }}`
>     -> `{{ page.title }}`):
>
>    ```
>    https://zenodo.org/records/21371207/files/the_fox_and_the_grapes.zip
>    ```
>
>
>    {% snippet faqs/galaxy/datasets_import_via_link.md %}
>
>    {% snippet faqs/galaxy/datasets_import_from_data_library.md %}
>
> 3. Rename the datasets to a more meaningful name (optional):
>    - Click on the dataset produced by MFA Find OOVs
>    - Click the {% icon galaxy-pencil %} (edit) icon
>    - Choose a meaningful name, for example, `the_fox_and_the_grapes.wav` and `the_fox_and_the_grapes.TextGrid`
>
>
>    {% snippet faqs/galaxy/datasets_change_datatype.md datatype="datatypes" %}
>
{: .hands_on}

# Align the files

Before we align the files, we need to first check whether all of the words are
in our dictionary. MFA offers the Find OOVs (out of vocabulary words) tool to do this.


## Find OOVs

> <hands-on-title> Find out-of-vocabulary words </hands-on-title>
>
> 1. {% tool [MFA Find OOVs](toolshed.g2.bx.psu.edu/repos/bgruening/mfa_find_oovs/mfa_find_oovs/3.4.2+0) %} with the following parameters:
>    - *"Corpus Source"*: `Single Audio + Transcript Files`
>        - {% icon param-file %} *"Audio File"*: `the_fox_and_the_grapes.wav` (Input dataset)
>        - {% icon param-file %} *"Transcript File"*: `the_fox_and_the_grapes.TextGrid` (Input dataset)
>    - *"Dictionary Source"*: `Use a built-in MFA Dictionary`
>        - *"Select Dictionary"*: `English Us (ARPA)`
>    - *"Speaker Characters"*: `0`
>
>
> 2. **Rename** {% icon galaxy-pencil %} the output file to `oovs_found` for clarity.
>
>    {% snippet faqs/galaxy/datasets_rename.md name="oovs_found" %}
>
>    - Click the {% icon galaxy-pencil %} (edit) icon
>    - Change the name to `oovs_found` or similar
>    - This will help you identify this as the out-of-vocabulary words file
>
>    > <comment-title> Check the OOVs </comment-title>
>    >
>    > Double-check the OOVs found file and make sure that none of the OOVs are typos. To do so, click on the {% icon galaxy-eye %} icon next to the dataset name to look at the file. If you do find a typo, you must correct this in the transcription and rerun the previous steps.
>    {: .comment}
>
> **Expected output:** Three .txt files: OOV Words, OOV Counts, and Uterrance OOVs. OOV Words lists all words from your transcription that are not in the English US ARPA dictionary. If no OOVs are found, the file will be empty (if that is the case, you can skip the next three steps and go straight to [MFA Align]({% link topics/digital-humanities/tutorials/mfa_tutorial/tutorial.html %}#align-pronunciations-with-audio)).
>
{: .hands_on}

In order to generate the pronunciations of the OOVs, we need the OOV Words file. The missing pronunciations can be generated automatically in the next step (MFA G2P) or manually using the editor.

> <question-title></question-title>
>
> 1. How many words does the OOV Words-file contain?
> 2. What are they?
>
> > <solution-title></solution-title>
> >
> > 1. The file now contains two lines. You can see that by either clicking on the dataset name or on the eye icon next to the dataset name.
> > 2. The OOV words in the example file are *librivox* and *mccamon*.
> >
> {: .solution}
>
{: .question}

## Generate missing pronunciations

Now we can generate pronunciations for each of the out of vocabulary words using MFA's built in grapheme-to-phoneme (G2P) tool. Select the same model you used for finding OOVs.

> <hands-on-title> Generate pronunciations with G2P </hands-on-title>
>
> 1. {% tool [MFA G2P](toolshed.g2.bx.psu.edu/repos/bgruening/mfa_g2p/mfa_g2p/3.4.2+0) %} with the following parameters:
>    - *"Input Mode"*: `Word List (Text File)`
>        - {% icon param-file %} *"Word List"*: `oovs_found` (output of **MFA Find OOVs** {% icon tool %})
>    - *"G2P Model Source"*: `Use a built-in MFA Model`
>        - *"Select G2P Model"*: `English Us (ARPA)`
>
> 2. Rename the output file for clarity:
>    - Click on the `output_dictionary` dataset produced by MFA G2P
>    - Click the {% icon galaxy-pencil %} (edit) icon
>    - Change the name to `generated_pronunciations_oovs` or `generated_dictionary`
>    - This clearly identifies this as the file containing generated pronunciations for OOV words
>
> **Expected output:** A dictionary file in MFA format (one entry per line: word followed by phonetic transcription). File size depends on the number of OOVs.
>
>
> <question-title></question-title>
>
> 1. Why should G2P-generated pronunciations be checked manually?
>
> > <solution-title></solution-title>
> >
> > 1. Automatically generated pronunciations may be inaccurate or inappropriate for a specific linguistic context. Since the pronunciation dictionaries are essential for accurate alignment and extraction, you must ensure each added word is correctly transcribed.
> >
> {: .solution}
>
> {: .question}
>
>    > <comment-title> Check the pronunciations manually </comment-title>
>    >
>    > There are several options for manually checking the generated pronunciations. In Galaxy, you can use the Editor (under Visualizations). Select the generated_pronunciations_oovs and enter your manual corrections.
>    > ![Screenshot of the editor]({% link topics/digital-humanities/tutorials/mfa_tutorial/images/editor.png %} "How to find the editor")
>    > Then click export and the edited file will appear in your history as generated_pronunciations_oovs (modified). Rename this file to corrected_oov_pronunciations (or something similar) and be sure to use it (and not the automatically generated output) in the next step.
>    >
>    {: .comment}
>
>    > <tip-title> Phonetic notation </tip-title>
>    >
>    > This tutorial uses ARPAbet phonetic notation for US English (e.g., AE, IH, K). Other models use IPA, which is the international standard for most other languages and varieties.
>    {: .tip}
>
{: .hands_on}


## Update dictionary

Now we will add the new words to the built-in dictionary so that they are recognized when we run the aligner.

> <hands-on-title> Add new words to your dictionary </hands-on-title>
>
> 1. {% tool [MFA Merge](toolshed.g2.bx.psu.edu/repos/bgruening/mfa_merge/mfa_merge/3.4.2+0) %} with the following parameters:
>    - *"Dictionary Source"*: `Use a built-in MFA Dictionary`
>        - *"Select Dictionary"*: `English Us (ARPA)`
>    - In *"Dictionary to add"*:
>        - {% icon param-repeat %} *"Insert Dictionary to add"*
>            - {% icon param-file %} *"MFA dictionary"*: `corrected_pronunciations_oovs` (Corrected output of **MFA G2P** {% icon tool %})
>
>
> 2. Rename the output file for clarity:
>    - Click on the `output` dataset produced by MFA Merge
>    - Click the {% icon galaxy-pencil %} (edit) icon
>    - Change the name to `updated_dictionary_english_us` or `merged_dictionary`
>    - This clearly identifies this as the merged dictionary containing both built-in entries and newly generated pronunciations
>
> **Expected output:** A merged dictionary file (single file, not a .zip) containing all entries from the built-in English US ARPA dictionary plus your newly generated pronunciations for OOV words. This is the complete dictionary your audio will be aligned against.
>
{: .hands_on}

> <question-title></question-title>
>
> 1. Why do we merge the generated pronunciations with the existing dictionary?
>
> > <solution-title></solution-title>
> >
> > 1. The merged dictionary retains the existing entries while adding pronunciations for OOV words, giving MFA a more complete dictionary for alignment. Otherwise MFA would not be able to recognize the OOV words and the alignment would fail.
> >
> {: .solution}
>
{: .question}

## Align pronunciations with audio

Now we're ready to align the pronunciations with the audio. Since we only have one speaker and no speaker ID, we leave the number of speaker characters at 0. If you have a speaker ID at the start of your file name, then select the number of characters corresponding to the speaker ID.

> <hands-on-title> Align Audio and Pronunciation </hands-on-title>
>
> 1. {% tool [MFA Align](toolshed.g2.bx.psu.edu/repos/bgruening/mfa_align/mfa_align/3.4.2+0) %} with the following parameters:
>    - *"Corpus Source"*: `Single Audio + Transcript Files`
>        - {% icon param-file %} *"Audio File"*: `the_fox_and_the_grapes.wav` (Input dataset)
>        - {% icon param-file %} *"Transcript File"*: `the_fox_and_the_Grapes.TextGrid` (Input dataset)
>    - *"Dictionary Source"*: `Upload from History`
>        - {% icon param-file %} *"Dictionary File"*: `updated_dictionary_english_us` (output of **MFA Merge** {% icon tool %})
>    - *"Acoustic Model Source"*: `Use a built-in MFA Model`
>        - *"Select Acoustic Model"*: `English Us (ARPA)`
>
> 2. Rename the output file for clarity:
>    - Click on the output archive produced by MFA Align
>    - Click the {% icon galaxy-pencil %} (edit) icon
>    - Change the name to `aligned_textgrids` or `mfa_output_aligned`
>    - This clearly identifies this as the final aligned output containing the TextGrid files with time boundaries for each phone.
>
> **Expected output:** A .zip archive containing TextGrid files (one per input file) with three tiers: words, phones (individual sounds), and word confidence scores. Total runtime depends on audio length.
>
{: .hands_on}

## Unzip the aligned_textgrids
To see the output files, we need to unzip the output .zip file.
> <hands-on-title> Unzipping your file </hands-on-title>
>
> 1. {% tool [Unzip](toolshed.g2.bx.psu.edu/repos/imgteam/unzip/unzip/6.0+galaxy5) %} with the following parameters:
>    - {% icon param-file %} *"Input file"*: `aligned_textgrids` (output of **MFA Align** {% icon tool %})
>    - *"What to extract"*: `All files`
>
>
> 2. Rename the output file for clarity:
>    - Click on the dataset produced by MFA Align.
>    - Click the {% icon galaxy-pencil %} (edit) icon
>    - Change the name to `aligned_textgrid` or similar
>    - This will help you identify this as the aligned TextGrid file.
>
{: .hands_on}


## Verify alignments with Praat

> <hands-on-title> Verify the phone boundaries </hands-on-title>
> Automatic alignment can make errors, making minor corrections necessary. Also, problems in your transcription or audio files can also lead to misalignments. It is therefore important to verify the alignments and check to see what may have caused any major inaccuracies. For more information on how to use Praat, see [Praat's documentation](https://praat.org/manual/Intro.html), or click on **Intro** in the Help menu in Praat.
> For this tutorial, checking in Praat is a bonus, but if you are using these tools for automatic alignment, this quality control is needed!
>
> 1. {% tool [Praat](interactive_tool_praat) %} with the following parameters:
>    - {% icon param-file %} *"Audio File"*: `the_fox_and_the_grapes.wav` (Input dataset)
>    - {% icon param-file %} *"Transcript File"*: `aligned_textgrid` (output of **Unzip** {% icon tool %})
>
>    > <comment-title> Check the output in Praat </comment-title>
>    >
>    > Always validate the forced alignments!
>    >
>    > 1. Open the original audio file + aligned TextGrid together in Praat.
>    > 2. Check: Do the boundaries align with the actual speech transitions? You can click on the boundary lines and move them with the mouse to correct minor misalignments.
>    > 3. Listen for obvious misalignments: does silence have appropriate labels? Are vowels properly segmented?
>    > 4. Minor misalignment is normal, but if you have more serious or widespread errors, check your transcription or OOVs. Typos, for example, can lead to incorrect alignments.
>    > 5. Ensure you save the results in the outputs directory, then close Praat via Praat -> Quit Praat in Praat before clicking on the red square under Praat in the Interactive Tools panel.
>    > ![Screenshot of how to save files and quit Praat](images/praat_save_and_quit.png)
>    > ![Screenshot of shutting down Praat](images/praat_stop.png)
>    > The container finishes and Galaxy collects the saved files into a collection. Closing the browser tab leaves the desktop running.
>    >
>    > **Praat playback tip:** Right-click on a TextGrid interval and select "Play" to hear just that segment.
>    {: .comment}
{: .hands_on}
## Extract the vowel formant measurements with new-fave

Now that the audio has been aligned with the transcription, we can use new-fave to identify the vowel intervals in the alignment and extract their formant measurements from the audio.

New-fave uses the phone boundaries in the aligned TextGrid to determine when each vowel is uttered in the recording. It then measures the formant frequencies at or across those vowel intervals. The resulting measurements can be used to examine vowel production and variation.

> <hands-on-title> Use new-fave to extract the formant measurements </hands-on-title>
>
> 1. {% tool [Vowel formant extraction](toolshed.g2.bx.psu.edu/repos/bgruening/new_fave_extract/new_fave_extract/1.3.0+galaxy0) %} with the following parameters:
>    - {% icon param-file %} *"Audio input"*: `the_fox_and_the_grapes.wav` (Input dataset)
>    - {% icon param-file %} *"Aligned TextGrid, output from Praat after verification"*: `aligned_textgrid_reviewed` (output of **Praat** {% icon tool %})
>
>
>    > <comment-title> Output options </comment-title>
>    >
>    > New-fave can save the extracted measurements in several formats. Each format represents the formant information in a different way:
>    > 1. tracks: formant measurements sampled across the duration of each vowel, producing a vowel track, typcially used when examining the trajectory of a vowel.
>    > 2. points: formant measurements taken at specific points within each vowel duration, typcially used when a single measurement is needed to represent a vowel.
>    > 3. param: smoothed formant trajectories represented using Discrete Cosine Transform (DCT) parameters
>    > 4. log param: DCT parameters calculated from the log-transformed formant values.
>    > 5. textgrid: the TextGrid containing the vowel intervals used for the extraction.
>    > The choice of output depends on what you want to do with the measurements. For example, points are useful when you want a compact set of measurements for statistical analysis, whereas tracks preserve more information about how the formants change over the course of a vowel.
>    {: .comment}
>
{: .hands_on}

# Next Steps and Use Cases

Once you have extracted the vowel formant measurements, the following could be the next steps for extending your analysis.

- **Quality control and data cleaning:**
Automated alignment and formant extraction can greatly reduce the amount of manual work, but the resulting measurements should always be inspected before they are used for analysis. In particular, it is important to check tokens with unusually high or low formant values and verify the alignment of vowel boundaries.
- **Normalizing:**
For comparisons across speakers, raw formant values are often not sufficient because speakers differ in vocal-tract size and other anatomical characteristics. It may therefore be useful to normalize your data (e.g. using Nearey or Lobanov normalization methods). The resulting dataset can then be combined with metadata (e.g. speaker age, gender, or location, lexical item, phonological context) for statistical analysis and visualization.
- **Visualization:**
One application is to visualize vowel spaces. Plotting F1 against F2 allows researchers to examine the relative position of vowels and compare vowel systems across speakers or groups. These plots can provide a first visualization of patterns such as vowel raising, fronting, lowering, backing, or mergers.
- **Sociophonetic and variationist analysis:**
Formant measurements are often used for sociophonetic research. For example, whether vowel production varies across different age groups, regions, social groups, style of speech, etc. These patterns can be used to study language variation and change.



# Conclusion

In this tutorial, we uploaded a sample audio file and transcription.
We checked for any out-of-vocabulary words (OOVs) missing from our dictionary and generated the pronunciations using G2P.
After checking and correcting these pronunciations, we merged the generated pronunciations with the built-in dictionary and ran the aligner on our files, producing aligned TextGrid files with precise phone-level time boundaries. Using the interactive tool Praat, we checked the alignments to ensure accuracy. We then extracted vowel formant measurements using new-fave.
