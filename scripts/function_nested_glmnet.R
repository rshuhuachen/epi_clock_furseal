run_glmnet_nested <- function(x, y, alphas = seq(0.05, 1, 0.05),outer_folds = 10, inner_folds = 10) {
  
  set.seed(1908)
  
  n <- nrow(x)
  outer_fold_id <- sample(rep(1:outer_folds, length.out = n)) # randomly assigns samples to one of 10 folds/groups
  
  # store results
  outer_predictions <- rep(NA, n)
  best_alpha_fold <- rep(NA, n)
  best_lambda_fold <- rep(NA, n)
  best_n_cpgs_fold <- rep(NA, n)
  inner_list <- list()
  for (fold in 1:outer_folds) {
    
    message("Outer fold ", fold, "/", outer_folds)
    
    # Outer split
    test_idx <- which(outer_fold_id == fold) # select test ids (10%)
    train_idx <- setdiff(1:n, test_idx) # select training ids (90%)
    
    x_train <- x[train_idx, , drop = FALSE] # select data based on IDs
    y_train <- y[train_idx]
    
    x_test <- x[test_idx, , drop = FALSE]
    y_test <- y[test_idx]
    
    # inner loop: tune alpha AND lambda 
    inner_results <- list()
    
    for (alpha in alphas) {
      
      cv_fit <- cv.glmnet(
        x = x_train,
        y = y_train,
        alpha = alpha,
        nfolds = inner_folds,
        standardize = TRUE,
        family = "gaussian",
        type.measure = "mse"
      )
      
      inner_results[[as.character(alpha)]] <- list(
        alpha = alpha,
        mse = cv_fit$cvm[cv_fit$index["min",]], #choose min not 1se
        lambda_min = cv_fit$lambda.min,
        n_cpgs = cv_fit$nzero[cv_fit$index["min",]]
      )
    }
    
    # turn into data frame
    inner_df <- bind_rows(inner_results)
    
    # choose alpha with best inner-CV performance
    best_row <- inner_df[which.min(inner_df$mse), ] #minimal mse = best alpha
    
    best_alpha <- best_row$alpha
    best_lambda <- best_row$lambda_min
    best_n_cpgs <- best_row$n_cpgs
    
    # fit best model on TRAIN fold
    best_model <- glmnet(
      x = x_train,
      y = y_train,
      alpha = best_alpha,
      lambda = best_lambda,
      standardize = TRUE,
      family = "gaussian"
    )
    
    # predict on TEST fold
    preds <- predict(best_model, newx = x_test)
    
    # store
    outer_predictions[test_idx] <- preds
    best_alpha_fold[test_idx] <- best_alpha
    best_lambda_fold[test_idx] <- best_lambda
    best_n_cpgs_fold[test_idx] <- best_n_cpgs
    
    inner_list[[fold]] <- inner_df
    
  }
  
  # compute metrix and performance
  mse <- mean((y - outer_predictions)^2) #mean squared error
  mae <- median(abs(y - outer_predictions)) # median absolute error
  cor_val <- cor(y, outer_predictions) # correlation
  r2 <- cor_val^2 #r2
  
  summary_df <- data.frame(
    mse = mse,
    mae = mae,
    cor = cor_val,
    r2 = r2,
    mean_alpha = mean(best_alpha_fold),
    mean_lambda = mean(best_lambda_fold),
    mean_n_cpgs = mean(best_n_cpgs_fold)
  )
  
  out <- list(
    summary = summary_df,
    predictions = data.frame(
      true_age = y,
      predicted_age = as.numeric(outer_predictions),
      alpha = best_alpha_fold,
      lambda = best_lambda_fold,
      n_cpgs = best_n_cpgs_fold
    ),
    inner_list = inner_list
  )
  
  return(out)
}
