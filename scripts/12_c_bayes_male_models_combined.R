##### Bayesian models for LMS: total load #####

pacman::p_load(brms, dplyr, data.table)

args <- commandArgs(trailingOnly = TRUE)
out <- args[[1]]
iter <- args[[2]]
warm <- args[[3]]
thin <- args[[4]]

# load tenure DF
load(file = "output/tenure_data.RData")

#### model ####
brm_out <- brm(residual_predictions ~ estrous_before + age_first_repro + Age + mean_SAM_before_sampling + sMLH_39msat, 
               data = tenure,
               family = "Gaussian",
               prior = prior(normal(0,1), class = b),
               cores =8, control = list(adapt_delta = 0.99, max_treedepth = 15),
               iter = iter, thin = thin, warmup = warm, seed = 1908)

save(brm_out, file = out)

