library(ggplot2)
theme_set(theme_classic() + theme(title = element_text(size=18),
                                  plot.subtitle = element_text(size=14),
                                  axis.title = element_text(size = 20, family = "Arial"),
                                  axis.text = element_text(size = 18, family = "Arial"),
                                  text=element_text(size=18, family = "Arial"),
                                  legend.text =  element_text(size = 18, family = "Arial"),
                                  legend.title = element_text(size = 18, family = "Arial"),
                                  strip.text = element_text(size = 18, family = "Arial"),
                                  axis.title.y = element_text(margin = margin(t = 0, r =15, b = 0, l = 0),
                                                              color = "black"),
                                  plot.margin = margin(0.75,0.75,0.75,0.75, "cm"),
                                  plot.title=element_text(margin=margin(0,0,15,0)),
                                  axis.title.x = element_text(margin = margin(t = 15, r = 0, b = 0, l = 0),
                                                              color = "black"),
                                  panel.background = element_rect(fill = "white", colour = NA),
                                  plot.background = element_rect(fill = "white", colour = NA),))

pacman::p_load(viridis, prismatic, ggsci)
clrs <- viridis::inferno(n = 16) %>% color()
clrs2 <- viridis::turbo(n = 16) %>% color()
palette <- as.vector(colorBlindness::paletteMartin)

clrs_sex <- c(clrs[5], clrs[13])
clrs_batch <- as.vector(c(palette["Black"], palette["RedBerry"]))
clrs_age <- as.vector(c(palette[7], palette[8]))
clrs_female_male <- as.vector(c(palette[3], palette[6]))
