## Here, we test how well the generic pinniped clock would predict age in our samples
#### Compare pinniped clock ######
pinni <- readxl::read_excel("data/robeck_etal_epiclock_pinnipeds.xlsx", sheet=1, col_names = F)
load("data/preprocessed/betas_filtered.RData")

# Extract intercept 
intercept <- pinni[1, 2]

# Extract CpG coefficients 
coef_cpg <- pinni[-1,]

probe_names <- coef_cpg[,1]
betas <- coef_cpg[,2]

# Match probes between clock and data 
common_probes <- intersect(probe_names$...1, betas_filtered$Probe_ID)
length(common_probes) #all 30 included

# subset and align
coef_matched <- coef_cpg[match(common_probes, probe_names$...1), ]
meth_matched <- subset(betas_filtered, Probe_ID %in% common_probes)
rownames(meth_matched) <- meth_matched$Probe_ID
meth_matched$Probe_ID <- NULL

# impute
means <- rowMeans(meth_matched, na.rm = TRUE)

for (j in seq_len(ncol(meth_matched))) {
  meth_matched[is.na(meth_matched[, j]), j] <- means[j]
}

# compute predictions
beta_vec <- coef_matched[,2]

preds <- as.vector(intercept$...2) + t(meth_matched) %*% beta_vec$...2

samples <- cbind(samples, pred_age_pinni = preds)

ggplot(samples, aes(x = Age, y = pred_age_pinni.V1)) + geom_point(shape = 21, size = 3, col = "black",aes(fill = Sex)) + 
  geom_smooth(method='lm', colour = clrs[10]) + 
  labs(x = "Chronological age", y = "Epigenetic age") +
  scale_fill_manual(values = c(clrs[6], clrs[7])) 

mae <- mean(abs(samples$pred_age_pinni.V1 - samples$Age),na.rm=T)
rmse <- sqrt(mean((samples$pred_age_pinni.V1 - samples$Age)^2,na.rm=T))
cor_val <- cor(samples$pred_age_pinni.V1, samples$Age, use="complete")
r2 <- cor_val^2
