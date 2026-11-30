
# Linking epigenetic age acceleration to reproductive investment in Antarctic fur seals

This is the full workflow for the manuscript “Sexually dimorphic
reproductive investment shapes epigenetic ageing in a polygynous mammal”
(in prep).

In this study, we build sex-specific epigenetic clocks for Antarctic fur
seals and relate the age acceleration to reproductive investment. Below
you will find an overview of the files that can be found in this
repository.

## Data

We used the Horvath Mammalian chip to epigenotype 144 individuals. You
will find the data in the following sub-folders:

- `data/chip` this folder contains information on the probes, provided
  by the epigenetic clock foundation. It also includes the output from
  the probe alignment to the fur seal genome (files starting with
  probe\_).
- `data/fitness` this folder contains all fitness-relevant data;
  especially male fitness data.
- `data/IDATs` this is the raw methylation data as provided by the
  epigenetic clock foundation
- `data/preprocessed` this folder contains the filtered beta values and
  p-values
- `data/refgenome` this folder is not synched to this repository as it
  contains large files. It includes the reference genome (“arcGaz4_h1”)
  and its indexing, as downloaded from
  <https://doi.org/10.1093/g3journal/jkae179>
- `data/ResultsClock` this folder contains all results from the
  epigenetic clock foundation
- `data/AFS_Epiclock_ET0593.xlsx` this file contains the metadata from
  the epigenetic clock foundation
- `data/Wrangled_metadata` these files (2025 and 2026 version) contain
  all metadata on the furseals
- `data/metadata_corrected.RData` this file is the edited metadata file
  with small manual corrections applied (see the scripts folder)
- `data/newsam.1957.2007.seas.txt` this file contains SAM data from 1957
  until 2007
- `data/robeck_etal_epiclock_pinnipeds.xlsx` this file is the epigenetic
  clock based on a multi-pinniped epigenetic clock constructed by Robeck
  et al. <https://doi.org/10.1038/s42003-023-04734-0>
- `data/sMLH_msats_all_genotyped_individuals.xlsx` &
  `data/smlh_Froh.txt` these files contains sMLH values based on
  microsattelies

## Scripts

All scripts used for analyses can be found in this subfolder.

They are numbered in the order in which they should be executed

- `scripts/0_correct_metadata.R` contains the script used to manually
  correct the metadata
- `scripts/1_align_refgenome_blash.sh` & `scripts/2_align_probes.R`
  these scripts align the probes from the chip to the Antarctic fur seal
  reference genome
- `scripts/3_clean_data.R` here we clean the DNA methylation data to
  prep them for analysis
- `scripts/4_explore_model.R` in this script the data are explored: PCA
  are conducted and a hierarchical clustering analysis is done to
  identify outliers
- `scripts/5_models_per_cpg.R` we start the analysis with a generic
  overview of which probes are sex- and age- sensitive and are affected
  by an age:sex interaction. A model is made per CpG site
- `scripts/6_build_clock.R` this is the core script: here we build the
  epigenetic clocks (generic and sex-specific), and this script uses the
  clock helper functions in `scripts/functions`
- `scripts/7_annotate_cpgs.R` here we annotate the probes according to
  where they’re located in the genome
- `scripts/8_compare_generic_pinniped_clock.R` a generic pinniped epi
  clock exists: here we use those clock coefficients to estimate age
- `scripts/9_relate_fitness.R` this script contains the code used to
  compile the fitness data, and to model how epi age acceleration
  relates to reproductive investment
- `scripts/split_gtf.R` a script used to prepare the genome annotation
  files
- `scripts/theme_ggplot.R` a script containing the ggplot theme for
  plots
- `scripts/plots/` this subfolder contains the scripts for all main and
  supplementary figures
- `scripts/functions/` this subfolder contains functions used in one of
  the scripts in the `scripts` subfolder, such as the clock_helpers.R

## Session info

`{r session-info, echo=FALSE} sessionInfo()`
