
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

## Session info

```
R version 4.6.2 (2026-10-29)
Platform: x86_64-pc-linux-gnu
Running under: Ubuntu 24.04.4 LTS

Matrix products: default
BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0  LAPACK version 3.12.0

locale:
 [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C               LC_TIME=en_US.UTF-8       
 [4] LC_COLLATE=en_US.UTF-8     LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
 [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                  LC_ADDRESS=C              
[10] LC_TELEPHONE=C             LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       

time zone: Europe/Berlin
tzcode source: system (glibc)

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
 [1] plotrix_3.8-14    ggsci_5.2.0       prismatic_1.1.2   viridis_0.6.5     viridisLite_0.4.3
 [6] brms_2.23.0       Rcpp_1.1.1-1.1    lme4_2.0-6        Matrix_1.7-5      data.table_1.18.4
[11] readxl_1.5.0.1    lubridate_1.9.5   forcats_1.0.1     stringr_1.6.0     dplyr_1.2.1      
[16] purrr_1.2.2       readr_2.2.0       tidyr_1.3.2       tibble_3.3.1      ggplot2_4.0.3    
[21] tidyverse_2.0.0  

loaded via a namespace (and not attached):
 [1] tidyselect_1.2.1     farver_2.1.2         loo_2.10.1           S7_0.2.2            
 [5] fastmap_1.2.0        TH.data_1.1-5        tensorA_0.36.2.1     pacman_0.5.1        
 [9] digest_0.6.39        timechange_0.4.0     estimability_2.0.0   lifecycle_1.0.5     
[13] survival_3.8-6       magrittr_2.0.5       posterior_1.7.0      compiler_4.6.2      
[17] rlang_1.2.0          tools_4.6.2          knitr_1.51           labeling_0.4.3      
[21] bridgesampling_1.2-1 RColorBrewer_1.1-3   BiocParallel_1.46.0  abind_1.4-8         
[25] multcomp_1.4-30      numDeriv_2016.8-1.1  withr_3.0.2          grid_4.6.2          
[29] xtable_1.8-8         colorspace_2.1-3     emmeans_2.0.4        scales_1.4.0        
[33] MASS_7.3-65          dichromat_2.0-1      cli_3.6.6            mvtnorm_1.3-7       
[37] rmarkdown_2.31       reformulas_0.4.4     generics_0.1.4       otel_0.3.0          
[41] RcppParallel_6.2.1   rstudioapi_0.19.0    tzdb_0.5.0           minqa_1.2.8         
[45] splines_4.6.2        bayesplot_1.16.0     parallel_4.6.2       cellranger_1.1.0    
[49] matrixStats_1.5.0    vctrs_0.7.3          boot_1.3-32          sandwich_3.1-1      
[53] gridGraphics_0.5-1   hms_1.1.4            colorBlindness_0.1.9 glue_1.8.1          
[57] nloptr_2.2.1         codetools_0.2-20     cowplot_1.2.0        distributional_0.9.0
[61] stringi_1.8.7        gtable_0.3.6         lmerTest_3.2-1       pillar_1.11.1       
[65] htmltools_0.5.9      Brobdingnag_1.3-1    R6_2.6.1             Rdpack_2.6.6        
[69] evaluate_1.0.5       lattice_0.22-9       rbibutils_2.4.1      backports_1.5.1     
[73] rstantools_2.7.1     coda_0.19-4.1        gridExtra_2.3.1      nlme_3.1-169        
[77] checkmate_2.3.4      xfun_0.57            mgcv_1.9-4           zoo_1.8-15          
[81] pkgconfig_2.0.3     
```
