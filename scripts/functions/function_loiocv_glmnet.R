loiocv_glmnet_clock_parallel <- function(
    x,
    y,
    unique_ID,
    alpha_set = seq(0.1, 1, by = 0.1),
    nfolds_inner = 10,
    standardize = TRUE,
    type.measure = "mse",
    n_cores = parallel::detectCores() - 1,
    verbose = TRUE
) {
  
  stopifnot(
    is.matrix(x),
    length(y) == nrow(x),
    length(unique_ID) == nrow(x)
  )
  
  library(glmnet)
  library(foreach)
  library(doParallel)
  
  ids <- unique(unique_ID)
  n_ids <- length(ids)
  
  # --- SET UP PARALLEL BACKEND ---
  cl <- parallel::makeCluster(n_cores)
  doParallel::registerDoParallel(cl)
  
  if (verbose) {
    message("Running LOIOCV with ", n_cores, " cores...")
  }
  
  results <- foreach(i = seq_along(ids), 
                     .packages = "glmnet",
                     .combine = rbind) %dopar% {
                       
                       current_id <- ids[i]
                       
                       # --- SPLIT ---
                       test_idx  <- which(unique_ID == current_id)
                       train_idx <- which(unique_ID != current_id)
                       
                       x_train <- x[train_idx, , drop = FALSE]
                       y_train <- y[train_idx]
                       x_test  <- x[test_idx,  , drop = FALSE]
                       
                       # --- IMPUTATION ---
                       train_means <- colMeans(x_train, na.rm = TRUE)
                       
                       for (j in seq_len(ncol(x_train))) {
                         x_train[is.na(x_train[, j]), j] <- train_means[j]
                         x_test[is.na(x_test[, j]), j]   <- train_means[j]
                       }
                       
                       # --- INNER CV (GROUPED BY INDIVIDUAL) ---
                       set.seed(123)
                       
                       train_ids <- unique_ID[train_idx]
                       unique_train_ids <- unique(train_ids)
                       
                       fold_assign_ids <- sample(
                         seq_len(nfolds_inner),
                         size = length(unique_train_ids),
                         replace = TRUE
                       )
                       
                       foldid_inner <- fold_assign_ids[match(train_ids, unique_train_ids)]
                       
                       # --- TUNE ---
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
                       
                       # --- FINAL MODEL ---
                       final_model <- glmnet(
                         x_train,
                         y_train,
                         alpha = best_alpha,
                         lambda = best_lambda,
                         standardize = standardize
                       )
                       
                       preds <- as.numeric(predict(final_model, newx = x_test))
                       
                       # return per-individual results
                       cbind(
                         test_idx = test_idx,
                         pred = preds,
                         best_alpha = best_alpha,
                         best_lambda = best_lambda
                       )
                     }
  
  # --- STOP CLUSTER ---
  parallel::stopCluster(cl)
  
  # --- RECONSTRUCT FULL PRED VECTOR ---
  predictions <- numeric(nrow(x))
  predictions[results[, "test_idx"]] <- results[, "pred"]
  
  # --- METRICS ---
  mae <- mean(abs(predictions - y))
  rmse <- sqrt(mean((predictions - y)^2))
  cor_val <- cor(predictions, y)
  r2 <- cor_val^2
  
  list(
    predictions = predictions,
    observed = y,
    mae = mae,
    rmse = rmse,
    cor = cor_val,
    r2 = r2,
    details = results
  )
}