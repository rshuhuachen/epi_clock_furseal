## there are a few repeated samples which we can use to plot variation in epi markers over time

repeat_id <- data.frame(SID = c("AGM09002", "AGM13012", "AGP98003",
                                "AGM16006", "AGM20015", "AGP07053",
                                "AGM16055", "AGM20020", "AGP07471",
                                "AGM06119", "AGM12062", "AGP96041",
                                "AGM03104", "AGM08050"),
                        ID = c("ID1", "ID1", "ID1",
                               "ID2", "ID2", "ID2",
                               "ID3", "ID3", "ID3",
                               "ID4", "ID4", "ID4",
                               "ID5", "ID5"))

# load beta data raw
load(file = "data/preprocessed/betas_raw.RData")

# load cpgs from epi clock
load("output/clock/clock_coef_all.RData")

# metadata 
load(file = "data/metadata_corrected.RData") 

# subset only the clock cpgs and repeated individuals
subset <- as.data.frame(t(betas[which(rownames(betas) %in% coef_df$CpG[-1]), which(colnames(betas) %in% repeat_id$SID)]))
subset <- tibble::rownames_to_column(subset, var = "SID")

# wide to long
repeats <- subset %>% tidyr::pivot_longer(cols = cg00059486:cg27593746,
                                   names_to = "CpG", values_to = "beta")

# add metadata
repeats <- right_join(meta, repeats, by = "SID")
repeats <- left_join(repeats, coef_df, by = "CpG")

# top 10 strongest effects (strongest is the intercept so selecting 11)
top_40_cpgs <- coef_df[order(-abs(coef_df$coefficient)), ][1:41, ]

# plot
subset(repeats, CpG %in% top_40_cpgs$CpG) %>%
  ggplot(aes(x = Age, y = beta)) + geom_point(aes(col = coefficient), size=2) + geom_line(aes(group = CpG, col = coefficient))+
  scale_colour_viridis_c(option="D")+
  facet_grid(~ID) -> descriptive_plot
descriptive_plot

ggsave(descriptive_plot, filename = "plots/plot_repeatedIDs_top40cpgs.png",
       width=16,height=8)
