
run_glmnet <- function(alpha, x, y, x_train){
  model <- cv.glmnet(
    x = x, # matrix of beta values
    y = y, # age values
    alpha = alpha, # elastic net regression value
    nfolds = 10, # each sample will be used for training 9x and testing 1x
    standardize = TRUE,
    type.measure = "deviance" # measure used for cross validation, squared-error for gaussian models
  )
  
  lambda_min <- model$lambda.min # the value of lambda that gives the lowest squared error
  lambda_index <- model$index["min",] # the index of lambda min in the sequence of lambdas tested
  n_cpgs <- as.vector(model$nzero[lambda_index]) # nzero is the number of cpg sites informative of age
  
  best_model <- glmnet(x = x, y = y, alpha = alpha, lambda = lambda_min, family = "gaussian") # fit model with alpha and best lambda
  
  pred_cv <- model$  # matrix: rows = samples, cols = lambdas
    pred <- pred_cv[, lambda_index]  # select column for lambda.min
  
  prediction <- predict(model,
                        s = lambda_min,
                        newx = x_train)
  
  mse <- mean((y - prediction)^2) # mean squared error
  mae <- median(abs(y - prediction)) # median absolute error
  cor_test <- cor.test(y, prediction)
  cor <- as.vector(cor_test$estimate)
  lm <- lm(prediction ~y)
  r2 <- summary(lm)$r.squared 
  
  out_df <- data.frame(alpha = alpha,
                       lambda_min = lambda_min,
                       n_cpgs = n_cpgs,
                       mse = mse,
                       mae = mae,
                       cor = cor,
                       r2=r2)
  
  out_all <- data.frame(alpha = alpha,
                        lambda = model$lambda,
                        cvm = model$cvm,
                        cvsd = model$cvsd,
                        cvup = model$cvup,
                        cvlo = model$cvlo,
                        n_cpg = model$nzero)
  
  plot <- ggplot(out_all, aes(x = -log10(lambda), y = cvm)) + geom_point(col = clrs[7]) + geom_errorbar(aes(ymin = cvlo, ymax = cvup)) + 
    labs(x = expression(-Log(lambda)), y = "Mean Squared Error", title = paste0("Alpha = ", alpha))
  
  out <- list(summary = out_df,
              all = out_all,
              plot = plot)
  
  return(out)
}
