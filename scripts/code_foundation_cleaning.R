
# load manifest
# manifest_sesame <- NULL
if (config$platform == "mammalian40k") {
  manifest_sesame <- read_csv(snakemake@input$HorvathMammal40_CanonicalManifest_3_2019_sesame, col_types = "ciif")
}


# if (is.null(manifest_sesame)) {
#   stop("Platform specified in config is not known. Value specified was: ", config$platform)
# }

if (!is.null(snakemake@input$betaValues)) {
  message("The beta values will be read from a file")
  normalized_betas_sesame <- fread(snakemake@input$betaValues) 
  col1_name <- names(normalized_betas_sesame)[1]
  normalized_betas_sesame <- normalized_betas_sesame[!duplicated(get(col1_name)), ]
  normalized_betas_sesame <- data.frame(normalized_betas_sesame, row.names = 1) %>% 
    as.matrix()
  head(normalized_betas_sesame)
  dim(normalized_betas_sesame)
} else {
  # Read and normalize
  samplenames <- samples %>%
    dplyr::select(Basename) %>%
    as_vector %>%
    unname
  
  samplepaths <- gsub("_Red.idat", "", snakemake@input$raw) %>%
    gsub("_Grn.idat", "", .) %>%
    unique
  
  samplepaths <- samplepaths[sapply(samplenames, grep, samplepaths)]
  
  if (config$platform == "IlluminaMouseArray") {
    ssets <- samplepaths %>%
      map( ~ sesame::readIDATpair(., platform="MM285"))
  } else {
    ssets <- samplepaths %>%
      map( ~ sesame::readIDATpair(., 'custom', manifest_sesame)) 
  }
  
  dyeCorrected <- foreach(ss = ssets) %dopar% {
    ss %>%
      sesame::pOOBAH() %>%
      sesame::noob() %>%
      sesame::dyeBiasCorrTypeINorm()
  }
  
  normalized_betas_sesame <-
    foreach(obj = dyeCorrected, .combine = cbind) %dopar% {
      sesame::getBetas(obj,
                       nondetection.mask = FALSE,
                       quality.mask = FALSE)
    }
  colnames(normalized_betas_sesame) <- samples$SID}