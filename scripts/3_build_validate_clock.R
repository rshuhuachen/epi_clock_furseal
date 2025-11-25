
### modelling with GLMNET ####

# need to pick a lambda: use glmnet and cv.glmnet
# elastic net: finds a small set of cpgs whose methylation best predicts age 
# while avoiding overfitting
# two penalties: 
# lasso, selects a small # of cpgs
# ridge: keeps correlated predictors but reduces their effect size
# alpha = 1 then lesso, alpha = 0 then ridge. 
# Strength of shrinkage with lambda

# e.g.
library(glmnet) 
# x: matrix, rows = samples, cols = CpGs (use M-values or Betas) 
# y: chronological age (consider transformation, see below) 
# standardize predictors (glmnet does this by default) 
cvfit <- cv.glmnet(x_train, y_train, alpha=0.5, nfolds=10, standardize=TRUE) 
best_lambda <- cvfit$lambda.min 
fit <- glmnet(x_train, y_train, alpha=0.5, lambda=best_lambda, standardize=TRUE) 
pred_test <- predict(fit, newx = x_test, s = "lambda.min") 

### cross validation ####
# three methods: 
## nested CV: outer loop for performance estimation and 
# inner loop to tune alpha and lambda
## leave-one-out CV: run model on n-1 individuals
# LOOCV works well with small N but is computationally intensive 
# (sensitive to single outliers)
## repeated k-fold cv: randomly split data and average results
# optimisitc if you tune hyperparameters on the same repeats without nesting


# age transformation: log or log-linear transform of age

# choose train:test data, recommended 80:20 so 115 training and 29 test
# minimal calibration is N = 70

### performance metrics ####
# pearson r between dnam-age and chronological age
# median absolute error
# slop/intercept
# bootstrap the test set predictions

### sex-specific analyses ####
# add sex as a predictor in glmnet
# add sex as an interaction too 
# compute age acceleration residuals (based on combined model)
# and test if residuals differ by sex

### robustness and interpretability ####
# bootstrapping and lasso to find CpGs that are consistently selected
# report clock CpGs, coefficients, seeds used, R session info

### downstream (if applicable))
# relate age acceleration to phenotypes




############################### ELASTIC NET REGRESSION ##############################################

# Samples = rows
beta_t <- t(beta_final[,-1])
colnames(beta_t) <- beta_final$Probe_ID
sample_meta_sub <- sample_meta[match(rownames(beta_t), sample_meta$SID), ]

# X = CpG numeric matrix
X <- as.matrix(beta_t)

# y = cronological age
y <- as.numeric(sample_meta_sub$Age)



#========================== Divide in training and test set (70-30%, like in polar bear paper) ==============================
set.seed(123)  

n <- nrow(X)
train_index <- sample(1:n, size = 0.7*n)

X_train <- X[train_index, ]
X_test  <- X[-train_index, ]

y_train <- y[train_index]
y_test  <- y[-train_index]

#calculate the average for the Cpg sites of the training dataset and substitute NA values with them in both training set and test set
col_means <- apply(X_train, 2, function(x) mean(x, na.rm = TRUE))


for(i in 1:ncol(X_train)) {
  X_train[is.na(X_train[,i]), i] <- col_means[i]
}


for(i in 1:ncol(X_test)) {
  X_test[is.na(X_test[,i]), i] <- col_means[i]
}

#try different values of alpha from 0 to 1 and choose the best one
models <- list()

# Loop on alpha = 0, 0.05, 0.10, ..., 1.00
for (i in 0:20) {
  alpha_val <- i/20
  name <- paste0("alpha_", alpha_val)
  
  models[[name]] <- cv.glmnet(
    x = X_train,
    y = y_train,
    alpha = alpha_val,
    nfolds = 10,
    standardize = TRUE
  )
}

results <- data.frame()

for (i in 0:20) {
  alpha_val <- i/20
  name <- paste0("alpha_", alpha_val)
  
  # Predict using lambda.1se
  pred <- predict(
    models[[name]],
    s = models[[name]]$lambda.1se,
    newx = X_test
  )
  
  mse <- mean((y_test - pred)^2)
  
  results <- rbind(results,
                   data.frame(alpha = alpha_val, mse = mse))
}

print(results)
results[order(results$mse), ]


plot(results$alpha, results$mse, type="b",
     xlab="Alpha (Lasso ← → Ridge)",
     ylab="Test MSE",
     main="Performance vs Alpha")  #Best alpha is 0.8 (mse 6.057)!!

#### fit with alpha=0.8
fit <- cv.glmnet(
  x = X_train,
  y = y_train,
  alpha = 0.8,
  nfolds = 10,
  standardize = TRUE
)

## Predictions on the test set
pred <- as.numeric(predict(fit, newx = X_test, s = "lambda.min"))

## Metrics
r     <- cor(y_test, pred)
mae   <- median(abs(pred - y_test))
rmse  <- sqrt(mean((pred - y_test)^2))

cat("r =", round(r,3), "| MAE =", round(mae,2), "years | RMSE =", round(rmse,2), "years\n") #r = 0.863 | MAE = 1.52 years | RMSE = 2.45 years

## Scatter plot
plot(y_test, pred, pch=19,
     xlab="Cronological age", ylab="Predicted age",
     main=paste("Elastic Net alpha=0.8 (test) — r=", round(r,3)))
abline(0,1,col="red",lwd=2)

## Selected CpGs and coefficients 
cf <- as.matrix(coef(fit, s = "lambda.min"))
sel <- cf[-1, 1] != 0
coef_tbl <- data.frame(Probe_ID = rownames(cf)[-1][sel],
                       Coef = cf[-1, 1][sel],
                       row.names = NULL)
cat("Selected CpGs:", nrow(coef_tbl), "\n") #Selected CpGs: 31
View(coef_tbl) 



#################################### LOOCV ################################################# 


n <- nrow(X)
pred_loocv <- numeric(n)

set.seed(123)

for (i in 1:n) {
  train_idx <- setdiff(1:n, i)
  test_idx <- i
  
  X_train <- X[train_idx, , drop=FALSE]
  y_train <- y[train_idx]
  
  X_test  <- X[test_idx, , drop=FALSE]
  
  ## calculate the average for the CpG sites of the training dataset and substitute NA values with them in both training set and test set
  col_means <- apply(X_train, 2, function(x) mean(x, na.rm=TRUE))
  
  for(j in 1:ncol(X_train)) {
    X_train[is.na(X_train[,j]), j] <- col_means[j]
    X_test[is.na(X_test[,j]), j]   <- col_means[j]
  }
  
  ## fit elastic net 
  fit_i <- cv.glmnet(
    x = X_train, 
    y = y_train,
    alpha = 0.8,
    nfolds = 10,
    standardize = TRUE
  )
  
  ## Prediction on the left out sample 
  pred_loocv[i] <- predict(fit_i, newx = X_test, s = "lambda.min")
  
  cat("LOOCV:", i, "/", n, "done\n")
}

# results LOOCV
cor_loocv <- cor(pred_loocv, y)
mae_loocv <- median(abs(pred_loocv - y))
rmse_loocv <- sqrt(mean((pred_loocv - y)^2))

cat("RMSE:", round(rmse_loocv,2), "years\n") #RMSE: 2.36 years
cat("Correlation:", round(cor_loocv,3), "\n") #Correlation: 0.836
cat("MAE:", round(mae_loocv,2), "years\n") #MAE: 1.36 years


plot(y, pred_loocv, pch=19,
     xlab="Chronological age", ylab="Predicted age (LOOCV)",
     main=paste("LOOCV r=", round(cor_loocv,3)))
abline(0,1,col="red",lwd=2)

############################################# FINAL MODEL ##################################################
#now we use all the samples to build the final clock

#need to check the data, glmnet doesn't work with NA/inf values
c_na   <- sum(is.na(X))
c_inf  <- sum(!is.finite(X))
c_allna <- sum(colSums(!is.na(X)) == 0)
c_zvar <- sum(apply(X, 2, function(v) var(v, na.rm=TRUE) == 0))

cat("NA:", c_na, " | Inf:", c_inf, " |  NA columns:", c_allna, " | Var=0:", c_zvar, "\n") #NA: 4296  | Inf: 4296  |  NA columns: 0  | Var=0: 0 


if (!is.matrix(X)) X <- as.matrix(X) # X needs to be a numeric matrix
storage.mode(X) <- "double" 
if (c_inf > 0) X[!is.finite(X)] <- NA  #tranform all inf in NA
if (c_allna > 0) X <- X[, colSums(!is.na(X)) > 0, drop = FALSE] #delete all NA columns
if (c_na > 0) {
  cm <- apply(X, 2, function(v) mean(v, na.rm=TRUE))
  for (j in seq_len(ncol(X))) {
    nas <- is.na(X[, j])
    if (any(nas)) X[nas, j] <- cm[j] #replace each NA with the column mean
  }
}
zv <- apply(X, 2, function(v) var(v)) == 0
if (any(zv)) X <- X[, !zv, drop = FALSE] #delete columns with variance = 0


#================================= FINAL FIT====================================

fit_final <- cv.glmnet(X, y, alpha = 0.8, nfolds = 10, standardize = TRUE)


# Final coefficients
coef_final <- as.matrix(coef(fit_final, s = "lambda.min"))

# selected CpGs and coefficients
sel_final <- coef_final[-1, 1] != 0
clock_table <- data.frame(
  Probe_ID = rownames(coef_final)[-1][sel_final],
  Coefficient = coef_final[-1, 1][sel_final]
)

# Intercept
intercept_final <- coef_final[1,1]

cat("Intercept:", intercept_final, "\n") #54.83011 
cat("Selected CpGs:", nrow(clock_table), "\n") #36


##save
write.csv(clock_table, "final_clock_coefficients.csv", row.names = FALSE)
saveRDS(fit_final, "final_clock_model.rds")




#################################### FUNCTION ################################################################

predict_epigenetic_age <- function(beta_row) 
{beta_used <- beta_row[clock_table$Probe_ID]
age_pred <- intercept_final + sum(beta_used * clock_table$Coefficient) # Epigenetic age = intercept + sum(methylation levels*coefficients)
return(age_pred)
}


########################################### PREDICTIONS ##############################################
pred_full <- apply(X, 1, predict_epigenetic_age)

results_final <- data.frame(
  SID = rownames(X),
  Age_real = y,
  Age_predicted = pred_full,
  AgeAccel = pred_full - y    #age acceleration = predicted age - real age ( >0 accelerated aging, <0 slowed aging)
)

write.csv(results_final, "final_clock_predictions.csv", row.names = FALSE)

######################################## PLOTS #####################################################################


df_plot <- data.frame(
  ChronAge = y,
  EpiAge = pred_full
)

# Correlation and p_value
test_cor <- cor.test(df_plot$EpiAge, df_plot$ChronAge)
r_value <- round(test_cor$estimate, 3)
p_value <- formatC(test_cor$p.value, format = "e", digits = 2)


ggplot(df_plot, aes(x = ChronAge, y = EpiAge)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE, color = "blue") +    
  labs(
    x = "Chronological age (years)",
    y = "Epigenetic age (years)",
    title = "Epigenetic age vs chronological age"
  ) +
  annotate("text", 
           x = Inf, y = -Inf, 
           hjust = 1.1, vjust = -1.2,
           label = paste0("r = ", r_value, "\nP = ", p_value),
           size = 5) +
  theme_minimal(base_size = 14)



