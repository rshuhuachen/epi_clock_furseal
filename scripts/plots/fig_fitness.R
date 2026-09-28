pacman::p_load(bayesplot, brms, ggridges, performance, tidyverse)

# load fitness data
load("output/pups_per_mom_data.RData")
load("output/tenure_data.RData")
load("output/pups_weight.RData")

# female model
brm_f <- brm(residual_predictions ~ pups_before + age_first_repro + Age + mean_SAM_before_sampling + Froh, 
               data = pups_per_mom,
               family = "Gaussian",
               prior = prior(normal(0,1), class = b),
               cores =8, control = list(adapt_delta = 0.99, max_treedepth = 15),
               iter = 1000000, thin = 1000, warmup = 500000, seed = 1908)

brm_m <- brm(residual_predictions ~ estrous_before + age_first_repro + Age + mean_SAM_before_sampling + sMLH_39msat, 
             data = tenure,
             family = "Gaussian",
             prior = prior(normal(0,1), class = b),
             cores =8, control = list(adapt_delta = 0.99, max_treedepth = 15),
             iter = 1000000, thin = 1000, warmup = 500000, seed = 1908)

summary(brm_f)
summary(brm_m)
diagnose_brm_f <- diagnose(brm_f, modelname = "female")

# extract intervals
betas_f <- grep("b_", brm_f$parameter)
brms_interval_f <- mcmc_intervals_data(brm_f, pars = c(betas), prob = 0.8, prob_outer = 0.95)

brms_interval_f_clean <- data.frame(
  parameter = brms_interval_f$parameter,
  median    = round(brms_interval_f$m, 2),
  ci_95     = paste0(round(brms_interval_f$ll, 2), ", ", round(brms_interval_f$hh, 2)),
  ci_80     = paste0(round(brms_interval_f$l, 2), ", ", round(brms_interval_f$h, 2)))

write.csv(brms_interval_f_clean, "output/fitness/brms_intervals.csv", row.names = F, quote=F)

brms_areas <- mcmc_areas_data(brm_f)


### plot

# split by interval
brms_plot <- split(brms_areas, brms_areas$interval)

e  <- brms_plot$outer %>%
  summarise(
    ll = min(.data$x),
    hh = max(.data$x),
    .groups = "drop_last"
  ) %>%
  ungroup()

## plot
source("scripts/theme_ggplot.R")

ggplot(data = subset(brms_plot$outer, parameter != "b_Age" & sex == "f")) +  
  aes(x = .data$x, y = .data$trait) + 
  geom_ridgeline(aes(scale = 0.4, height = scaled_density, fill = trait, col = trait))+
  geom_segment(data=subset(brms_interval, parameter != "b_Age" & sex == "f"), aes(x = l, xend = h, yend = trait), col = "black", linewidth=3)+
  geom_segment(data=subset(brms_interval, parameter != "b_Age" & sex == "f"), aes(x = ll, xend = hh, yend = trait), col = "black")+
  geom_point(data=subset(brms_interval, parameter != "b_Age" & sex == "f"), aes(x = m, y = trait), fill="white",  col = "black", shape=21, size = 6) + 
  geom_vline(xintercept = 0, col = "#ca562c", linetype="longdash")+
  labs(x = expression(beta), y = "Fitness trait")+
  scale_fill_manual(values =alpha(c(clrs_sex[1], clrs_sex[2]), 0.7)) +
  scale_y_discrete(labels = c("Age at first reproduction", "Number of pups"))+
  scale_color_manual(values =c(clrs_sex[1], clrs_sex[2])) +
  theme(panel.border = element_blank(),
        panel.grid = element_blank(),
        strip.background = element_blank(),
        legend.position = "none",
        panel.background = element_rect(fill='transparent'), #transparent panel bg
        plot.background = element_rect(fill='transparent', color=NA), #transparent plot bg
        panel.grid.major = element_blank(), #remove major gridlines
        panel.grid.minor = element_blank(), #remove minor gridlines
        legend.background = element_rect(fill='transparent'), #transparent legend bg
        legend.box.background = element_rect(fill='transparent'), #transparent legend panel
        axis.title.y = element_text(margin = margin(t = 0, r = 10, b = 0, l = 0))) -> main_f
main_f


# males
load("output/fitness/bayes_male_age_first_repro.RData")
brm_m_afr <- brm_out
load("output/fitness/bayes_male_days_before.RData")
brm_m_days <- brm_out
load("output/fitness/bayes_male_years_before.RData")
brm_m_years <- brm_out
load("output/fitness/bayes_male_estrous_before.RData")
brm_m_estrous <- brm_out
load("output/fitness/bayes_male_neighbours_before.RData")
brm_m_neighb <- brm_out

# diagnose models
source("scripts/function_diagnose_brms.R")
diagnose_f_afr <- diagnose(brm_f_afr, modelname = "female_afr")
diagnose_f_pups <- diagnose(brm_f_pups, modelname = "female_pups")

diagnose_m_afr <- diagnose(brm_m_afr, modelname = "male_afr")
diagnose_m_days <- diagnose(brm_m_days, modelname = "male_days")
diagnose_m_years <- diagnose(brm_m_years, modelname = "male_years")
diagnose_m_estrous <- diagnose(brm_m_estrous, modelname = "male_estrous")
diagnose_m_neigb <- diagnose(brm_m_neighb, modelname = "male_neighb")

# extract intervals
brms_interval <- rbind(mcmc_intervals_data(brm_f_afr, pars = c("b_age_first_repro", "b_Age"), prob = 0.8, prob_outer = 0.95),
                       mcmc_intervals_data(brm_f_pups, pars = c("b_pups_before", "b_Age"), prob = 0.8, prob_outer = 0.95),
                       mcmc_intervals_data(brm_m_afr, pars = c("b_age_first_repro", "b_Age"), prob = 0.8, prob_outer = 0.95),
                       mcmc_intervals_data(brm_m_days, pars = c("b_days_before", "b_Age"), prob = 0.8, prob_outer = 0.95),
                       mcmc_intervals_data(brm_m_years, pars = c("b_years_before", "b_Age"), prob = 0.8, prob_outer = 0.95),
                       mcmc_intervals_data(brm_m_estrous, pars = c("b_estrous_before", "b_Age"), prob = 0.8, prob_outer = 0.95),
                       mcmc_intervals_data(brm_m_neighb, pars = c("b_neighbours_before", "b_Age"), prob = 0.8, prob_outer = 0.95))

brms_interval$sex <- rep(c("f", "f", "m", "m", "m", "m", "m"), each=2)
brms_interval$trait <- rep(c("afr", "pups", "afr", "days", "years", "estrous", "neighb"), each = 2)

brms_interval_clean <- data.frame(
  parameter = brms_interval$parameter,
  median    = round(brms_interval$m, 2),
  ci_95     = paste0(round(brms_interval$ll, 2), ", ", round(brms_interval$hh, 2)),
  ci_80     = paste0(round(brms_interval$l, 2), ", ", round(brms_interval$h, 2)))

write.csv(brms_interval_clean, "output/fitness/brms_intervals.csv", row.names = F, quote=F)

brms_areas <- rbind(mcmc_areas_data(brm_f_afr, pars = "b_age_first_repro") %>% mutate(sex = "f", trait = "afr"),
                    mcmc_areas_data(brm_f_afr, pars = "b_Age")%>% mutate(sex = "f", trait = "afr"),
                    mcmc_areas_data(brm_f_pups, pars = "b_pups_before")%>% mutate(sex = "f", trait = "pups"),
                    mcmc_areas_data(brm_f_pups, pars = "b_Age")%>% mutate(sex = "f", trait = "pups"),
                    mcmc_areas_data(brm_m_afr, pars = "b_age_first_repro")%>% mutate(sex = "m", trait = "afr"),
                    mcmc_areas_data(brm_m_afr, pars = "b_Age")%>% mutate(sex = "m", trait = "afr"),
                    mcmc_areas_data(brm_m_days, pars = "b_days_before")%>% mutate(sex = "m", trait = "days"),
                    mcmc_areas_data(brm_m_days, pars = "b_Age")%>% mutate(sex = "m", trait = "days"),
                    mcmc_areas_data(brm_m_years, pars = "b_years_before")%>% mutate(sex = "m", trait = "years"),
                    mcmc_areas_data(brm_m_years, pars = "b_Age")%>% mutate(sex = "m", trait = "years"),
                    mcmc_areas_data(brm_m_estrous, pars = "b_estrous_before")%>% mutate(sex = "m", trait = "estrous"),
                    mcmc_areas_data(brm_m_estrous, pars = "b_Age")%>% mutate(sex = "m", trait = "estrous"),
                    mcmc_areas_data(brm_m_neighb, pars = "b_neighbours_before")%>% mutate(sex = "m", trait = "neighb"),
                    mcmc_areas_data(brm_m_neighb, pars = "b_Age")%>% mutate(sex = "m", trait = "neighb"))


### plot

# split by interval
brms_plot <- split(brms_areas, brms_areas$interval)

e  <- brms_plot$outer %>%
  summarise(
    ll = min(.data$x),
    hh = max(.data$x),
    .groups = "drop_last"
  ) %>%
  ungroup()

## plot
source("scripts/theme_ggplot.R")

ggplot(data = subset(brms_plot$outer, parameter != "b_Age" & sex == "f")) +  
  aes(x = .data$x, y = .data$trait) + 
  geom_ridgeline(aes(scale = 0.4, height = scaled_density, fill = trait, col = trait))+
  geom_segment(data=subset(brms_interval, parameter != "b_Age" & sex == "f"), aes(x = l, xend = h, yend = trait), col = "black", linewidth=3)+
  geom_segment(data=subset(brms_interval, parameter != "b_Age" & sex == "f"), aes(x = ll, xend = hh, yend = trait), col = "black")+
  geom_point(data=subset(brms_interval, parameter != "b_Age" & sex == "f"), aes(x = m, y = trait), fill="white",  col = "black", shape=21, size = 6) + 
  geom_vline(xintercept = 0, col = "#ca562c", linetype="longdash")+
  labs(x = expression(beta), y = "Fitness trait")+
  scale_fill_manual(values =alpha(c(clrs_sex[1], clrs_sex[2]), 0.7)) +
  scale_y_discrete(labels = c("Age at first reproduction", "Number of pups"))+
  scale_color_manual(values =c(clrs_sex[1], clrs_sex[2])) +
  theme(panel.border = element_blank(),
        panel.grid = element_blank(),
        strip.background = element_blank(),
        legend.position = "none",
        panel.background = element_rect(fill='transparent'), #transparent panel bg
        plot.background = element_rect(fill='transparent', color=NA), #transparent plot bg
        panel.grid.major = element_blank(), #remove major gridlines
        panel.grid.minor = element_blank(), #remove minor gridlines
        legend.background = element_rect(fill='transparent'), #transparent legend bg
        legend.box.background = element_rect(fill='transparent'), #transparent legend panel
        axis.title.y = element_text(margin = margin(t = 0, r = 10, b = 0, l = 0))) -> main_f
main_f

ggplot(data = subset(brms_plot$outer, parameter == "b_estrous_before" | parameter == "b_years_before" | 
                       parameter == "b_age_first_repro" & sex == "m")) +  
  aes(x = .data$x, y = .data$trait) + 
  geom_ridgeline(aes(scale = 0.4, height = scaled_density, fill = trait, col = trait))+
  geom_segment(data=subset(brms_interval, parameter == "b_estrous_before" | parameter == "b_years_before" | 
                             parameter == "b_age_first_repro" & sex == "m"), aes(x = l, xend = h, yend = trait), col = "black", linewidth=3)+
  geom_segment(data=subset(brms_interval, parameter == "b_estrous_before" | parameter == "b_years_before" | 
                             parameter == "b_age_first_repro" & sex == "m"), aes(x = ll, xend = hh, yend = trait), col = "black")+
  geom_point(data=subset(brms_interval, parameter == "b_estrous_before" | parameter == "b_years_before" | 
                           parameter == "b_age_first_repro" & sex == "m"), aes(x = m, y = trait), fill="white",  col = "black", shape=21, size = 6) + 
  geom_vline(xintercept = 0, col = "#ca562c", linetype="longdash")+
  labs(x = expression(beta), y = "Fitness trait")+
  scale_fill_manual(values =alpha(c(palette[3],
                                    palette[7],
                                    palette[8]), 0.7)) +
  scale_y_discrete(labels = c("Age at first reproduction", "Number of estrous days", "Number of years"))+
  scale_color_manual(values =c(palette[3], palette[7],palette[8])) +
  theme(panel.border = element_blank(),
        panel.grid = element_blank(),
        strip.background = element_blank(),
        legend.position = "none",
        panel.background = element_rect(fill='transparent'), #transparent panel bg
        plot.background = element_rect(fill='transparent', color=NA), #transparent plot bg
        panel.grid.major = element_blank(), #remove major gridlines
        panel.grid.minor = element_blank(), #remove minor gridlines
        legend.background = element_rect(fill='transparent'), #transparent legend bg
        legend.box.background = element_rect(fill='transparent'), #transparent legend panel
        axis.title.y = element_text(margin = margin(t = 0, r = 10, b = 0, l = 0))) -> main_m

main_m

ggplot(data = subset(brms_plot$outer, parameter == "b_days_before" | parameter == "b_neighbours_before" & sex == "m")) +  
  aes(x = .data$x, y = .data$trait) + 
  geom_ridgeline(aes(scale = 0.4, height = scaled_density, fill = trait, col = trait))+
  geom_segment(data=subset(brms_interval, parameter == "b_days_before" | parameter == "b_neighbours_before" & sex == "m"), aes(x = l, xend = h, yend = trait), col = "black", linewidth=3)+
  geom_segment(data=subset(brms_interval, parameter == "b_days_before" | parameter == "b_neighbours_before" & sex == "m"), aes(x = ll, xend = hh, yend = trait), col = "black")+
  geom_point(data=subset(brms_interval, parameter == "b_days_before" | parameter == "b_neighbours_before" & sex == "m"), aes(x = m, y = trait), fill="white",  col = "black", shape=21, size = 6) + 
  geom_vline(xintercept = 0, col = "#ca562c", linetype="longdash")+
  labs(x = expression(beta), y = "Fitness trait")+
  scale_fill_manual(values =alpha(c(palette[3],
                                    palette[6]), 0.7)) +
  scale_y_discrete(labels = c("Number of days", "Number of neighbours"))+
  scale_color_manual(values =c(palette[3], palette[6])) +
  theme(panel.border = element_blank(),
        panel.grid = element_blank(),
        strip.background = element_blank(),
        legend.position = "none",
        panel.background = element_rect(fill='transparent'), #transparent panel bg
        plot.background = element_rect(fill='transparent', color=NA), #transparent plot bg
        panel.grid.major = element_blank(), #remove major gridlines
        panel.grid.minor = element_blank(), #remove minor gridlines
        legend.background = element_rect(fill='transparent'), #transparent legend bg
        legend.box.background = element_rect(fill='transparent'), #transparent legend panel
        axis.title.y = element_text(margin = margin(t = 0, r = 10, b = 0, l = 0))) -> sup_m

sup_m

#### save plots  ####

cowplot::plot_grid(main_m, main_f,
                   ncol = 1,
                   labels=c("a) Males    ", "b) Females"),
                   label_fontface = "plain", label_size = 22,
                   align = "hv", axis = "lb") -> main_fitness

ggsave(main_fitness, file = "plots/main/main_fitness.png", width = 12, height = 10)
ggsave(sup_m, file = "plots/sup_male_fitness.png", width = 12, height = 8)



#### combined models #####
load("output/fitness/bayes_female_combined.RData")
brm_f_combined <- brm_out

summary(brm_f_combined)
mcmc_areas_ridges(brm_f_combined, pars = c("b_pups_before", "b_age_first_repro", "b_Age", "b_mean_SAM_before_sampling",
                                           "b_Froh"), prob = 0.95, prob_outer = 1)

load("output/fitness/bayes_male_combined.RData")
brm_m_combined <- brm_out

summary(brm_m_combined)
mcmc_areas(brm_m_combined, pars = c("b_estrous_before", "b_age_first_repro", "b_Age", "b_mean_SAM_before_sampling",
                                    "b_sMLH_39msat"), prob = 0.95, prob_outer = 1)

