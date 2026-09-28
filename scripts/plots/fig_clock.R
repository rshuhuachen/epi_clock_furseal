pacman::p_load(tidyverse, data.table)

source("scripts/theme_ggplot.R")
load("data/metadata_corrected.RData")

#### fig 2 clock output ####

# fig 2: 
# overall clock
# residuals (coloured by sex)
# clock male
# clock female

# general
load(file = "output/clock/clock_coef_all.RData")
samples <- results_all$samples

#### general clock coloured by sex ####

ggplot(samples, aes(x = Age, y = pred_loocv, col = Sex, fill = Sex)) + 
  geom_point(size = 3, shape = 21) + 
  geom_abline(intercept=0, slope=1, col = "red", linewidth = 0.8, linetype="dotted") + 
  geom_smooth(method='lm', se=FALSE, linewidth=0.8)+
  scale_fill_manual(values=c(clrs_female_male))+
  scale_color_manual(values=c(clrs_female_male)) + 
  labs(x = "Chronological age", y = "Epigenetic age") +
  theme(legend.position = "bottom")-> plot_clock_loocv

plot_clock_loocv

print(summary(lm(residual_loocv ~ Sex + Age, data = samples)))
print(summary(lm(abs(residual_loocv) ~ Sex + Age, data = samples)))

ggplot(samples, aes(residual_loocv, fill = Sex)) + geom_histogram(position=position_dodge()) +
  scale_fill_manual(values=c(clrs_female_male)) + 
  labs(x = "Residual", y= "Count") +
  theme(legend.position = "bottom")-> hist_residuals


out_all <- readRDS("output/output_loocv_glmnet_allsamples.rds")

##### male clock #####
load(file = "output/output_loocv_glmnet_males.RData")

samples_male <- data.frame(age = out_male$observed, pred_age = out_male$predictions)

ggplot(samples_male, aes(x = age, y = pred_age)) + 
  geom_point(shape = 21, size = 3, fill = clrs_female_male[2],col = "black") + 
  geom_smooth(method='lm', colour = clrs_female_male[2]) + 
  labs(x = "Chronological age", y = "Epigenetic age")  -> plot_clock_male

plot_clock_male

##### female clock #####
load(file = "output/output_loocv_glmnet_females.RData")

samples_female <- data.frame(age = out_female$observed, pred_age = out_female$predictions)

ggplot(samples_female, aes(x = age, y = pred_age)) + 
  geom_point(shape = 21, size = 3, fill = clrs_female_male[1],col = "black") + 
  geom_smooth(method='lm', colour = clrs_female_male[1]) + 
  labs(x = "Chronological age", y = "Epigenetic age")  -> plot_clock_female

plot_clock_female

# calculate residuals
model_males <- lm(pred_age ~ age, data = samples_male, na.action = na.exclude)
summary(model_males)
samples_male$residuals_loocv <- residuals(model_males)

model_females <- lm(pred_age ~ age, data = samples_female, na.action = na.exclude)
summary(model_females)
samples_female$residuals_loocv <- residuals(model_females)

samples_male$sex <- "male"
samples_female$sex <- "female"
samples_both <- rbind(samples_male, samples_female)

summary(lm(residuals_loocv ~ sex + age, data = samples_both))

##### combine ####
fig2 <- cowplot::plot_grid(plot_clock_loocv, hist_residuals,
                           plot_clock_male, plot_clock_female,
                           ncol = 2,
                           labels="auto",
                           label_fontface = "plain", label_size = 22,
                           align = "hv", axis = "lb")
fig2

ggsave(fig2, file = "plots/main/fig2.png", width = 12, height=10)
