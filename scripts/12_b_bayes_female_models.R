##### Bayesian models for LMS: total load #####

pacman::p_load(brms, dplyr, data.table)

args <- commandArgs(trailingOnly = TRUE)
par <- args[[1]]
out <- args[[2]]
iter <- args[[3]]
warm <- args[[4]]
thin <- args[[5]]

par <- as.character(par)

# load tenure DF
load("output/pups_per_mom_data.RData")
#### model ####
formula <- formula(paste0("residual_predictions ~ ", par, " + Age"))
brm_out <- brm(residual_predictions ~ pups_before + age_first_repro + Age + mean_SAM_before_sampling + Froh, 
               data = pups_per_mom,
               family = "Gaussian",
               prior = prior(normal(0,1), class = b),
               cores =8, control = list(adapt_delta = 0.99, max_treedepth = 15),
               iter = iter, thin = thin, warmup = warm, seed = 1908)

save(brm_out, file = out)

