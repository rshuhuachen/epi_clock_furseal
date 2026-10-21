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

brm_m <- brm(residual_predictions ~ scale(days_before) + scale(age_first_repro) + scale(Age) + scale(mean_SAM_before_sampling) + scale(sMLH_39msat), 
             data = tenure,
             family = "Gaussian",
             prior = prior(normal(0,1), class = b),
             cores =8, control = list(adapt_delta = 0.99, max_treedepth = 15),
             iter = 1000000, thin = 1000, warmup = 500000, seed = 1908)

summary(brm_f)
summary(brm_m)
diagnose_brm_f <- diagnose(brm_f, modelname = "female")
save(brm_f, file = "output/fitness/brm_females_combined.RData")
save(brm_m, file = "output/fitness/brm_males_combined.RData")

load(file = "output/fitness/brm_females_combined.RData")
load(file = "output/fitness/brm_males_combined.RData")

# extract intervals
beta_vars_f <- variables(brm_f)[grep("^b_", variables(brm_f))]
beta_vars_f <- beta_vars_f[-c(1)] # remove the intercept
brms_interval_f <- mcmc_intervals_data(brm_f, pars = beta_vars_f, prob = 0.8, prob_outer = 0.95)

brms_interval_f_clean <- data.frame(
  parameter = brms_interval_f$parameter,
  median    = round(brms_interval_f$m, 2),
  ci_95     = paste0(round(brms_interval_f$ll, 2), ", ", round(brms_interval_f$hh, 2)),
  ci_80     = paste0(round(brms_interval_f$l, 2), ", ", round(brms_interval_f$h, 2)))

write.csv(brms_interval_f_clean, "output/fitness/brms_intervals_female.csv", row.names = F, quote=F)

brms_areas_f <- mcmc_areas_data(brm_f, pars = beta_vars_f)

### plot

# split by interval
brms_plot_f <- split(brms_areas_f, brms_areas_f$interval)

## plot
source("scripts/theme_ggplot.R")

#relevel pars
brms_plot_f$outer$parameter <- factor(brms_plot_f$outer$parameter, 
                                      levels = c("b_Age", "b_Froh", "b_mean_SAM_before_sampling",
                                                 "b_age_first_repro", "b_pups_before"))

brms_interval_f$parameter <- factor(brms_interval_f$parameter, 
                                      levels = c("b_Age", "b_Froh", "b_mean_SAM_before_sampling",
                                                 "b_age_first_repro", "b_pups_before"))
ggplot(data = brms_plot_f$outer) +  
  aes(x = .data$x, y = .data$parameter) + 
  geom_ridgeline(aes(scale = 0.4, height = scaled_density, fill = parameter, col = parameter))+
  geom_segment(data=brms_interval_f, aes(x = l, xend = h, yend = parameter), col = "black", linewidth=3)+
  geom_segment(data=brms_interval_f, aes(x = ll, xend = hh, yend = parameter), col = "black")+
  geom_point(data=brms_interval_f, aes(x = m, y = parameter), fill="white",  col = "black", shape=21, size = 6) + 
  geom_vline(xintercept = 0, col = "#ca562c", linetype="longdash")+
  labs(x = expression(beta~estimate), y = "Parameter")+
  scale_color_viridis_d(option="C") +
  scale_fill_viridis_d(option="C", alpha = 0.7) +
  scale_y_discrete(labels = c("Age", expression(F[ROH]), "Mean SAM", "Age at first reproduction", "Pups before"))+
  theme(panel.border = element_blank(),
        panel.grid = element_blank(),
        strip.background = element_blank(),
        legend.position = "none",
        # panel.background = element_rect(fill='transparent'), #transparent panel bg
        # plot.background = element_rect(fill='transparent', color=NA), #transparent plot bg
        # panel.grid.major = element_blank(), #remove major gridlines
        # panel.grid.minor = element_blank(), #remove minor gridlines
        # legend.background = element_rect(fill='transparent'), #transparent legend bg
        # legend.box.background = element_rect(fill='transparent'), #transparent legend panel
        axis.title.y = element_text(margin = margin(t = 0, r = 10, b = 0, l = 0))) -> main_f
main_f

# males
# extract intervals
beta_vars_m <- variables(brm_m)[grep("^b_", variables(brm_m))]
beta_vars_m <- beta_vars_m[-c(1)] # remove the intercept
brms_interval_m <- mcmc_intervals_data(brm_m, pars = beta_vars_m, prob = 0.8, prob_outer = 0.95)

brms_interval_m_clean <- data.frame(
  parameter = brms_interval_m$parameter,
  median    = round(brms_interval_m$m, 2),
  ci_95     = paste0(round(brms_interval_m$ll, 2), ", ", round(brms_interval_m$hh, 2)),
  ci_80     = paste0(round(brms_interval_m$l, 2), ", ", round(brms_interval_m$h, 2)))

write.csv(brms_interval_m_clean, "output/fitness/brms_intervals_memale.csv", row.names = F, quote=F)

brms_areas_m <- mcmc_areas_data(brm_m, pars = beta_vars_m)

### plot

# split by interval
brms_plot_m <- split(brms_areas_m, brms_areas_m$interval)

#relevel pars
brms_plot_m$outer$parameter <- factor(brms_plot_m$outer$parameter, 
                                      levels = c("b_scaleAge", "b_scalesMLH_39msat", "b_scalemean_SAM_before_sampling",
                                                 "b_scaleage_first_repro", "b_scaledays_before"))

brms_interval_m$parameter <- factor(brms_interval_m$parameter, 
                                    levels = c("b_scaleAge", "b_scalesMLH_39msat", "b_scalemean_SAM_before_sampling",
                                               "b_scaleage_first_repro", "b_scaledays_before"))
ggplot(data = brms_plot_m$outer) +  
  aes(x = .data$x, y = .data$parameter) + 
  geom_ridgeline(aes(scale = 0.4, height = scaled_density, fill = parameter, col = parameter))+
  geom_segment(data=brms_interval_m, aes(x = l, xend = h, yend = parameter), col = "black", linewidth=3)+
  geom_segment(data=brms_interval_m, aes(x = ll, xend = hh, yend = parameter), col = "black")+
  geom_point(data=brms_interval_m, aes(x = m, y = parameter), fill="white",  col = "black", shape=21, size = 6) + 
  geom_vline(xintercept = 0, col = "#ca562c", linetype="longdash")+
  labs(x = expression(beta~estimate), y = "Parameter")+
  scale_color_viridis_d(option="C") +
  scale_fill_viridis_d(option="C", alpha = 0.7) +
  scale_y_discrete(labels = c("Age", "sMLH", "Mean SAM", "Age at first reproduction", "Days before"))+
  theme(panel.border = element_blank(),
        panel.grid = element_blank(),
        strip.background = element_blank(),
        legend.position = "none",
        # panel.background = element_rect(fill='transparent'), #transparent panel bg
        # plot.background = element_rect(fill='transparent', color=NA), #transparent plot bg
        # panel.grid.major = element_blank(), #remove major gridlines
        # panel.grid.minor = element_blank(), #remove minor gridlines
        # legend.background = element_rect(fill='transparent'), #transparent legend bg
        # legend.box.background = element_rect(fill='transparent'), #transparent legend panel
        axis.title.y = element_text(margin = margin(t = 0, r = 10, b = 0, l = 0))) -> main_m
main_m


#### save plots  ####

cowplot::plot_grid(main_m, main_f,
                   ncol = 1,
                   labels=c("a) Males    ", "b) Females"),
                   label_fontface = "plain", label_size = 22,
                   align = "hv", axis = "lb") -> main_fitness

ggsave(main_fitness, file = "plots/main/fig3.png", width = 12, height = 10)
#ggsave(sup_m, file = "plots/sup_male_fitness.png", width = 12, height = 8)
ggsave(main_m, file = "plots/main/fig3_males.png", width = 10, height = 6)
ggsave(main_f, file = "plots/main/fig3_females.png", width = 10, height = 6)


