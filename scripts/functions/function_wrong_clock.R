### imputation using the full dataset. which again introduces noise
loocv_glmnet_clock_wrong_full_imputation <- function(
    x, y,
    alpha_set = seq(0.1, 1, by = 0.1),
    nfolds_inner = 10,
    standardize = TRUE,
    type.measure = "mse",
    verbose = TRUE
) {
  
  stopifnot(is.matrix(x), length(y) == nrow(x))
  library(glmnet)
  
  n <- nrow(x)
  preds <- numeric(n)
  
  # --- WRONG: global imputation ---
  global_means <- colMeans(x, na.rm = TRUE)
  for (j in seq_len(ncol(x))) {
    x[is.na(x[, j]), j] <- global_means[j]
  }
  
  for (i in seq_len(n)) {
    
    test_idx  <- i
    train_idx <- setdiff(seq_len(n), i)
    
    x_train <- x[train_idx, , drop = FALSE]
    y_train <- y[train_idx]
    x_test  <- x[test_idx, , drop = FALSE]
    
    # correct fold fixing
    set.seed(123)
    foldid_inner <- sample(seq_len(nfolds_inner),
                           size = length(y_train),
                           replace = TRUE)
    
    alpha_errors  <- numeric(length(alpha_set))
    alpha_lambdas <- numeric(length(alpha_set))
    
    for (j in seq_along(alpha_set)) {
      cvfit <- cv.glmnet(
        x_train, y_train,
        alpha = alpha_set[j],
        foldid = foldid_inner,
        standardize = standardize,
        type.measure = type.measure
      )
      alpha_errors[j]  <- min(cvfit$cvm)
      alpha_lambdas[j] <- cvfit$lambda.min
    }
    
    best_idx <- which.min(alpha_errors)
    
    final_model <- glmnet(
      x_train, y_train,
      alpha = alpha_set[best_idx],
      lambda = alpha_lambdas[best_idx],
      standardize = standardize
    )
    
    preds[i] <- as.numeric(predict(final_model, newx = x_test))
  }
  
  list(predictions = preds, observed = y,
       mae = mean(abs(preds - y)),
       rmse = sqrt(mean((preds - y)^2)),
       cor = cor(preds, y),
       r2 = cor(preds, y)^2)
}

### doing all three wrong
loocv_glmnet_clock_all_wrong <- function(
    x, y,
    alpha_set = seq(0.1, 1, by = 0.1),
    nfolds_inner = 10,
    standardize = TRUE,
    type.measure = "mse"
) {
  
  stopifnot(is.matrix(x), length(y) == nrow(x))
  library(glmnet)
  
  n <- nrow(x)
  
  # --- WRONG: global imputation ---
  global_means <- colMeans(x, na.rm = TRUE)
  for (j in seq_len(ncol(x))) {
    x[is.na(x[, j]), j] <- global_means[j]
  }
  
  # --- WRONG: global hyperparameter tuning ---
  set.seed(123)
  foldid_full <- sample(seq_len(nfolds_inner), size = n, replace = TRUE)
  
  alpha_errors  <- numeric(length(alpha_set))
  alpha_lambdas <- numeric(length(alpha_set))
  
  for (j in seq_along(alpha_set)) {
    
    # WRONG: folds vary per alpha
    foldid_full <- sample(seq_len(nfolds_inner), size = n, replace = TRUE)
    
    cvfit <- cv.glmnet(
      x, y,
      alpha = alpha_set[j],
      foldid = foldid_full,
      standardize = standardize,
      type.measure = type.measure
    )
    
    alpha_errors[j]  <- min(cvfit$cvm)
    alpha_lambdas[j] <- cvfit$lambda.min
  }
  
  best_idx <- which.min(alpha_errors)
  global_alpha  <- alpha_set[best_idx]
  global_lambda <- alpha_lambdas[best_idx]
  
  preds <- numeric(n)
  
  for (i in seq_len(n)) {
    
    train_idx <- setdiff(seq_len(n), i)
    
    model <- glmnet(
      x[train_idx, , drop = FALSE],
      y[train_idx],
      alpha = global_alpha,
      lambda = global_lambda,
      standardize = standardize
    )
    
    preds[i] <- as.numeric(predict(model, newx = x[i, , drop = FALSE]))
  }
  
  list(predictions = preds, observed = y,
       mae = mean(abs(preds - y)),
       rmse = sqrt(mean((preds - y)^2)),
       cor = cor(preds, y),
       r2 = cor(preds, y)^2)
}
# hyperparameter tuning on the full dataset instead of the training dataset, 
# which leaks test information into model selection

loocv_glmnet_clock_wrong_full_tuning <- function(
    x,
    y,
    alpha_set = seq(0.1, 1, by = 0.1),
    nfolds_inner = 10,
    standardize = TRUE,
    type.measure = "mse",
    verbose = TRUE
) {
  
  stopifnot(
    is.matrix(x),
    length(y) == nrow(x)
  )
  
  library(glmnet)
  
  n <- nrow(x)
  
  # --- FIX: (still WRONG scientifically) global imputation ---
  global_means <- colMeans(x, na.rm = TRUE)
  for (j in seq_len(ncol(x))) {
    x[is.na(x[, j]), j] <- global_means[j]
  }
  
  preds <- numeric(n)
  best_alpha_list <- numeric(n)
  best_lambda_list <- numeric(n)
  
  # --- WRONG: tune on FULL dataset ---
  set.seed(123)
  foldid_full <- sample(
    seq_len(nfolds_inner),
    size = n,
    replace = TRUE
  )
  
  alpha_errors  <- numeric(length(alpha_set))
  alpha_lambdas <- numeric(length(alpha_set))
  
  for (j in seq_along(alpha_set)) {
    
    cvfit <- cv.glmnet(
      x,
      y,
      alpha = alpha_set[j],
      foldid = foldid_full,
      standardize = standardize,
      type.measure = type.measure
    )
    
    alpha_errors[j]  <- min(cvfit$cvm)
    alpha_lambdas[j] <- cvfit$lambda.min
  }
  
  best_idx <- which.min(alpha_errors)
  global_alpha  <- alpha_set[best_idx]
  global_lambda <- alpha_lambdas[best_idx]
  
  # --- LOOCV ---
  for (i in seq_len(n)) {
    
    if (verbose && i %% 10 == 0) {
      message("LOOCV iteration ", i, " / ", n)
    }
    
    test_idx  <- i
    train_idx <- setdiff(seq_len(n), i)
    
    x_train <- x[train_idx, , drop = FALSE]
    y_train <- y[train_idx]
    x_test  <- x[test_idx, , drop = FALSE]
    
    # NOTE: no imputation here (already globally done)
    
    final_model <- glmnet(
      x_train,
      y_train,
      alpha = global_alpha,
      lambda = global_lambda,
      standardize = standardize
    )
    
    preds[i] <- as.numeric(predict(final_model, newx = x_test))
    
    best_alpha_list[i]  <- global_alpha
    best_lambda_list[i] <- global_lambda
  }
  
  # --- PERFORMANCE ---
  mae <- mean(abs(preds - y))
  rmse <- sqrt(mean((preds - y)^2))
  cor_val <- cor(preds, y)
  r2 <- cor_val^2
  
  list(
    predictions = preds,
    observed = y,
    mae = mae,
    rmse = rmse,
    cor = cor_val,
    r2 = r2,
    best_alpha_per_sample = best_alpha_list,
    best_lambda_per_sample = best_lambda_list
  )
}

### not fixing inner folds across alpha values. 
# to pick the right alpha, you should fix inner folds otherwise you are comparing different datasets as well as alphas

loocv_glmnet_clock_wrong_unfixed_folds <- function(
    x, y,
    alpha_set = seq(0.1, 1, by = 0.1),
    nfolds_inner = 10,
    standardize = TRUE,
    type.measure = "mse",
    verbose = TRUE
) {
  
  stopifnot(is.matrix(x), length(y) == nrow(x))
  library(glmnet)
  
  n <- nrow(x)
  preds <- numeric(n)
  
  for (i in seq_len(n)) {
    
    test_idx  <- i
    train_idx <- setdiff(seq_len(n), i)
    
    x_train <- x[train_idx, , drop = FALSE]
    y_train <- y[train_idx]
    x_test  <- x[test_idx, , drop = FALSE]
    
    # correct imputation
    train_means <- colMeans(x_train, na.rm = TRUE)
    for (j in seq_len(ncol(x_train))) {
      x_train[is.na(x_train[, j]), j] <- train_means[j]
      if (is.na(x_test[, j])) x_test[, j] <- train_means[j]
    }
    
    alpha_errors  <- numeric(length(alpha_set))
    alpha_lambdas <- numeric(length(alpha_set))
    
    # --- WRONG: folds differ per alpha ---
    for (j in seq_along(alpha_set)) {
      
      foldid_inner <- sample(
        seq_len(nfolds_inner),
        size = length(y_train),
        replace = TRUE
      )
      
      cvfit <- cv.glmnet(
        x_train, y_train,
        alpha = alpha_set[j],
        foldid = foldid_inner,
        standardize = standardize,
        type.measure = type.measure
      )
      
      alpha_errors[j]  <- min(cvfit$cvm)
      alpha_lambdas[j] <- cvfit$lambda.min
    }
    
    best_idx <- which.min(alpha_errors)
    
    final_model <- glmnet(
      x_train, y_train,
      alpha = alpha_set[best_idx],
      lambda = alpha_lambdas[best_idx],
      standardize = standardize
    )
    
    preds[i] <- as.numeric(predict(final_model, newx = x_test))
  }
  
  list(predictions = preds, observed = y,
       mae = mean(abs(preds - y)),
       rmse = sqrt(mean((preds - y)^2)),
       cor = cor(preds, y),
       r2 = cor(preds, y)^2)
}

