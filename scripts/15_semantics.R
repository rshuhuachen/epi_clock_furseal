# here we do a semantic similarity analysis. 
# there are 3 analyses and 2 terms outputted by GOrilla, we loop over them

pacman::p_load(readxl,tidyverse,rrvgo, org.Hs.eg.db)

# --------------------------------------------------
# Settings
# --------------------------------------------------

traits <- c("age", "sex", "inter")
ontologies <- c("BP") #could also add MF

input_dir <- "output/go_out"


# --------------------------------------------------
# Function to run one rrvgo analysis
# --------------------------------------------------

run_rrvgo <- function(trait, ontology) {
  
  # Construct filename
  ontology_name <- ifelse(ontology == "MF", "GOFUNCTION", "GOPROCESS")
  file <- file.path(
    input_dir,
    paste0(trait, "_", ontology_name, ".xlsx")
  )
  
  # Read GOrilla results
  go <- read_excel(file)
  
  # Extract GO IDs
  go <- go %>%
    mutate(
      GO_ID = sub("~.*", "", `GO Term`)
    )
  
  # Scores based on FDR
  scores <- setNames(
    -log10(go$`FDR q-value`),
    go$GO_ID
  )
  
  # Semantic similarity matrix
  simMatrix <- calculateSimMatrix(
    go$GO_ID,
    orgdb = "org.Hs.eg.db",
    ont = ontology,
    method = "Rel"
  )
  
  # Reduce redundant GO terms
  reducedTerms <- reduceSimMatrix(
    simMatrix,
    scores = scores,
    threshold = 0.7,
    orgdb = "org.Hs.eg.db"
  )
  
  # Make plots
  heatmap <- heatmapPlot(
    simMatrix,
    reducedTerms,
    annotateParent = TRUE,
    annotationLabel = "parentTerm",
    fontsize = 22
  )
  
  scatter <- scatterPlot(
    simMatrix,
    reducedTerms,
    algorithm = "pca"
  )
  
  wordcloud <- wordcloudPlot(
    reducedTerms,
    min.freq = 1,
    colors = "black"
  )
  
  # Return everything
  list(
    original = go,
    scores = scores,
    simMatrix = simMatrix,
    reduced = reducedTerms,
    heatmap = heatmap,
    scatter = scatter,
    wordcloud = wordcloud
  )
}


# --------------------------------------------------
# Run all 6 analyses
# --------------------------------------------------

results <- list()

for (trait in traits) {
  
  results[[trait]] <- list()
  
  for (ontology in ontologies) {
    
    message("Running: ", trait, " - ", ontology)
    
    results[[trait]][[ontology]] <- run_rrvgo(
      trait = trait,
      ontology = ontology
    )
  }
}

# save output
save(results, file = "output/semanics_output.RData")

# check out the scatterplots
source("scripts/theme_ggplot.R")

results$age$BP$scatter + 
  theme(plot.margin = margin(0.75,0.75,0.75,0.75, "cm"),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        panel.border = element_rect(colour = "black"),
        axis.title = element_blank(),
        legend.position="none")+
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = 0.15))+ 
  scale_color_manual(values=plasma(5)[-c(5)]) + labs(title ="a) Age-associated CpG sites") -> plot_age
plot_age

results$sex$BP$scatter + 
  theme(plot.margin = margin(0.75,0.75,0.75,0.75, "cm"),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        panel.border = element_rect(colour = "black"),
        axis.title = element_blank(),
        legend.position="none")+
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = 0.15))+ 
  scale_color_manual(values=plasma(12)[-c(11,12)])+ labs(title ="b) Sex-associated CpG sites")-> plot_sex

plot_sex

results$inter$BP$scatter + 
  theme(plot.margin = margin(0.75,0.75,0.75,0.75, "cm"),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.title = element_blank(),
        panel.border = element_rect(colour = "black"),
        legend.position="none")+
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = 0.15))+ 
  scale_color_manual(values=plasma(10)[-c(9,10)]) + labs(title ="c) CpG sites showing an interaction between sex and age") -> plot_inter
plot_inter

cowplot::plot_grid(plot_age, plot_sex, plot_inter,
                   ncol = 1, align = "hv", axis = "lb") -> sup_go
sup_go
ggsave(sup_go, file = "plots/sup/sup_fig_go.png", width = 6, height = 10)

