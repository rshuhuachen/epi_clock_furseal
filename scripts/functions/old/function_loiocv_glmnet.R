
loiocv_glmnet_clock <- function(
    x,
    y,
    metadata,
    alpha_set = seq(0, 1, by = 0.1),
    nfolds_inner = 10,
    standardize = TRUE,
    type.measure = "mse",
    verbose = TRUE)
{
  stopifnot(
    is.matrix(x),
    length(y) == nrow(x)
  )
  
  library(glmnet)
  library(dplyr)
  
  # --- MATCH IDS ---
  meta <- metadata
  
  ids <- meta$uniqueID[match(rownames(x), meta$SID)]
  
  if (any(is.na(ids))) {
    stop("Some rownames(x) not found in metadata$SID")
  }
  
  unique_ids <- unique(ids)
  n_ids <- length(unique_ids)
  n <- nrow(x)
  
  preds <- numeric(n)
  best_alpha_list <- numeric(n)
  best_lambda_list <- numeric(n)
  
  for (i in seq_len(n_ids)) {
    
    if (verbose && i %% 10 == 0) {
      message("LOIOCV iteration ", i, " / ", n_ids)
    }
    
    current_id <- unique_ids[i]
    
    # 1. SPLIT DATA (LOIOCV by individual)
    test_idx  <- which(ids == current_id)
    train_idx <- which(ids != current_id)
    
    x_train <- x[train_idx, , drop = FALSE]
    y_train <- y[train_idx]
    x_test  <- x[test_idx,  , drop = FALSE]
    
    # 2. IMPUTE USING TRAINING MEANS ONLY
    train_means <- colMeans(x_train, na.rm = TRUE)
    
    for (j in seq_len(ncol(x_train))) {
      x_train[is.na(x_train[, j]), j] <- train_means[j]
      x_test[is.na(x_test[, j]), j]   <- train_means[j]
    }
    
    # 3. FIX INNER FOLDS - GROUPED BY INDIVIDUAL, BALANCED SIZE
    train_ids <- ids[train_idx]
    unique_train_ids <- unique(train_ids)
    
    set.seed(123)
    id_fold_assignment <- sample(rep(seq_len(nfolds_inner),
                                     length.out = length(unique_train_ids)))
    names(id_fold_assignment) <- unique_train_ids
    
    foldid_inner <- id_fold_assignment[as.character(train_ids)]
    names(foldid_inner) <- NULL
    
    # 4. TUNE ALPHA + LAMBDA
    alpha_errors  <- numeric(length(alpha_set))
    alpha_lambdas <- numeric(length(alpha_set))
    
    for (j in seq_along(alpha_set)) {
      
      cvfit <- cv.glmnet(
        x_train,
        y_train,
        alpha = alpha_set[j],
        foldid = foldid_inner,
        standardize = standardize,
        type.measure = type.measure
      )
      
      alpha_errors[j]  <- min(cvfit$cvm)
      alpha_lambdas[j] <- cvfit$lambda.min
    }
    
    best_idx <- which.min(alpha_errors)
    best_alpha  <- alpha_set[best_idx]
    best_lambda <- alpha_lambdas[best_idx]
    
    # 5. REFIT FINAL MODEL
    final_model <- glmnet(
      x_train,
      y_train,
      alpha = best_alpha,
      lambda = best_lambda,
      standardize = standardize
    )
    
    #  6. PREDICT ALL HELD-OUT SAMPLES
    preds[test_idx] <- as.numeric(predict(final_model, newx = x_test))
    
    best_alpha_list[test_idx]  <- best_alpha
    best_lambda_list[test_idx] <- best_lambda
  }
  
  #  7. PERFORMANCE METRICS
  mae <- mean(abs(preds - y))
  rmse <- sqrt(mean((preds - y)^2))
  cor_val <- cor(preds, y)
  r2 <- cor_val^2
  
  list(
    predictions = preds,
    sample_id = rownames(x),
    observed = y,
    mae = mae,
    rmse = rmse,
    cor = cor_val,
    r2 = r2,
    best_alpha_per_sample = best_alpha_list,
    best_lambda_per_sample = best_lambda_list,
    alpha_set = alpha_set,
    nfolds_inner = nfolds_inner
  )
}

loocv_glmnet_clock <- function(
    x,
    y,
    metadata,
    alpha_set = seq(0, 1, by = 0.1),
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
  library(dplyr)
  
  # --- MATCH IDS + KEEP ONLY OLDEST SAMPLE PER INDIVIDUAL ---
  meta <- metadata
  
  ids_full <- meta$uniqueID[match(rownames(x), meta$SID)]
  if (any(is.na(ids_full))) {
    stop("Some rownames(x) not found in metadata$SID")
  }
  
  meta_oldest <- meta %>%
    group_by(uniqueID) %>%
    slice_max(order_by = Age, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  select <- rownames(x) %in% meta_oldest$SID
  
  x <- x[select, , drop = FALSE]
  y <- y[select]
  ids <- ids_full[select]
  
  n <- nrow(x)
  
  preds <- numeric(n)
  best_alpha_list <- numeric(n)
  best_lambda_list <- numeric(n)
  
  for (i in seq_len(n)) {
    
    if (verbose && i %% 10 == 0) {
      message("LOOCV iteration ", i, " / ", n)
    }
    
    # 1. SPLIT DATA (LOOCV)
    test_idx  <- i
    train_idx <- setdiff(seq_len(n), i)
    
    x_train <- x[train_idx, , drop = FALSE]
    y_train <- y[train_idx]
    x_test  <- x[test_idx,  , drop = FALSE]
    
    #  2. IMPUTE USING TRAINING MEANS ONLY
    train_means <- colMeans(x_train, na.rm = TRUE)
    
    for (j in seq_len(ncol(x_train))) {
      x_train[is.na(x_train[, j]), j] <- train_means[j]
      if (is.na(x_test[, j])) {
        x_test[, j] <- train_means[j]
      }
    }
    
    # 3. FIX INNER FOLDS - BALANCED SIZE

    set.seed(123)
    foldid_inner <- sample(rep(seq_len(nfolds_inner), length.out = length(y_train)))
    
    #4. TUNE ALPHA + LAMBDA USING IDENTICAL FOLDS
    alpha_errors  <- numeric(length(alpha_set))
    alpha_lambdas <- numeric(length(alpha_set))
    
    for (j in seq_along(alpha_set)) {
      
      cvfit <- cv.glmnet(
        x_train,
        y_train,
        alpha = alpha_set[j],
        foldid = foldid_inner,   # SAME folds for all alpha
        standardize = standardize,
        type.measure = type.measure
      )
      
      alpha_errors[j]  <- min(cvfit$cvm)
      alpha_lambdas[j] <- cvfit$lambda.min
    }
    
    best_idx <- which.min(alpha_errors)
    best_alpha  <- alpha_set[best_idx]
    best_lambda <- alpha_lambdas[best_idx]
    
    best_alpha_list[i]  <- best_alpha
    best_lambda_list[i] <- best_lambda
    
    #  5. REFIT FINAL MODEL
    final_model <- glmnet(
      x_train,
      y_train,
      alpha = best_alpha,
      lambda = best_lambda,
      standardize = standardize
    )
    
    #  6. PREDICT HELD-OUT SAMPLE
    preds[i] <- as.numeric(predict(final_model, newx = x_test))
  }
  
  #  7. PERFORMANCE METRICS
  mae <- mean(abs(preds - y))
  rmse <- sqrt(mean((preds - y)^2))
  cor_val <- cor(preds, y)
  r2 <- cor_val^2
  
  list(
    predictions = preds,
    sample_id = rownames(x),
    observed = y,
    mae = mae,
    rmse = rmse,
    cor = cor_val,
    r2 = r2,
    best_alpha_per_sample = best_alpha_list,
    best_lambda_per_sample = best_lambda_list,
    alpha_set = alpha_set,
    nfolds_inner = nfolds_inner
  )
}