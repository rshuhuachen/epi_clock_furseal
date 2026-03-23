library(glmnet)
library(dplyr)

run_nested_with_prefilter_and_imputation <- function(
    x, y,
    preselect_method = c("pval","topN"),
    preselect_p = 0.01,
    preselect_N = 5000,
    alphas = seq(0.05, 1, 0.05),
    outer_folds = 10,
    inner_folds = 10
) {
  
  preselect_method <- match.arg(preselect_method)
  set.seed(123)
  
  n <- nrow(x)
  outer_fold_id <- sample(rep(1:outer_folds, length.out = n))
  
  preds_all <- rep(NA, n)
  chosen_alpha <- rep(NA, n)
  chosen_lambda <- rep(NA, n)
  chosen_n <- rep(NA, n)
  
  for (fold in 1:outer_folds) {
    message("Outer fold ", fold, "/", outer_folds)
    
    test_idx <- which(outer_fold_id == fold)
    train_idx <- setdiff(1:n, test_idx)
    
    x_train_raw <- x[train_idx, , drop = FALSE]
    y_train <- y[train_idx]
    x_test_raw <- x[test_idx, , drop = FALSE]
    
    #
    # ---------------------------------------------------------
    # (1) TRAINING-ONLY MEAN IMPUTATION (NO LEAKAGE)
    # ---------------------------------------------------------
    #
    
    # Compute column means using training samples only
    train_means <- apply(x_train_raw, 2, function(col) mean(col, na.rm = TRUE))
    
    # Impute TRAINING data
    x_train_imp <- x_train_raw
    for (j in seq_len(ncol(x_train_imp))) {
      x_train_imp[is.na(x_train_imp[, j]), j] <- train_means[j]
    }
    
    # Impute TEST data using *training* means
    x_test_imp <- x_test_raw
    for (j in seq_len(ncol(x_test_imp))) {
      x_test_imp[is.na(x_test_imp[, j]), j] <- train_means[j]
    }
    
    #
    # ---------------------------------------------------------
    # (2) PRESELECT CpGs USING TRAINING-ONLY DATA
    # ---------------------------------------------------------
    #
    
    pvals <- apply(x_train_imp, 2, function(col) {
      s <- summary(lm(log2(col / (1 - col)) ~ y_train)) # this is the m-value
      coef(s)[2, "Pr(>|t|)"]
    })
    
    if (preselect_method == "pval") {
      keep <- which(pvals <= preselect_p)
    } else {
      keep <- order(pvals, na.last = NA)[1:min(preselect_N, sum(!is.na(pvals)))]
    }
    
    # fallback: ensure some features remain
    if (length(keep) < 10) {
      keep <- order(pvals, na.last = NA)[1:min(1000, length(pvals))]
      warning("Few probes passed prefilter in fold ", fold, "; using top 1000 CpGs by p-value.")
    }
    
    x_train_sub <- x_train_imp[, keep, drop = FALSE]
    x_test_sub  <- x_test_imp[, keep, drop = FALSE]
    
    #
    # ---------------------------------------------------------
    # (3) INNER CV: TUNE alpha AND lambda INSIDE TRAINING
    # ---------------------------------------------------------
    #
    
    inner_results <- list()
    for (alpha in alphas) {
      cv_fit <- cv.glmnet(
        x = x_train_sub,
        y = y_train,
        alpha = alpha,
        nfolds = inner_folds,
        standardize = TRUE,
        type.measure = "mse",
        family = "gaussian"
      )
      
      inner_results[[as.character(alpha)]] <- list(
        alpha = alpha,
        mse = cv_fit$cvm[cv_fit$index["min",]],
        lambda_min = cv_fit$lambda.min,
        n_cpgs = cv_fit$nzero[cv_fit$index["min",]]
      )
    }
    
    inner_df <- bind_rows(inner_results)
    best_row <- inner_df[which.min(inner_df$mse), ]
    
    best_alpha <- best_row$alpha
    best_lambda <- best_row$lambda_min
    
    #
    # ---------------------------------------------------------
    # (4) FINAL MODEL FOR THIS FOLD → TEST PREDICTIONS
    # ---------------------------------------------------------
    #
    
    mod <- glmnet(
      x = x_train_sub,
      y = y_train,
      alpha = best_alpha,
      lambda = best_lambda,
      standardize = TRUE,
      family = "gaussian"
    )
    
    preds <- predict(mod, newx = x_test_sub)
    
    # store results
    preds_all[test_idx] <- preds
    chosen_alpha[test_idx] <- best_alpha
    chosen_lambda[test_idx] <- best_lambda
    chosen_n[test_idx] <- length(keep)
  }
  
  #
  # ---------------------------------------------------------
  # (5) FINAL UNBIASED PERFORMANCE METRICS
  # ---------------------------------------------------------
  #
  
  mse <- mean((y - preds_all)^2)
  mae <- median(abs(y - preds_all))
  r <- cor(y, preds_all)
  r2 <- r^2
  
  return(list(
    metrics = data.frame(mse = mse, mae = mae, r = r, r2 = r2),
    predictions = data.frame(true_age = y, predicted_age = preds_all),
    fold_parameters = data.frame(alpha = chosen_alpha,
                                 lambda = chosen_lambda,
                                 n_features = chosen_n)
  ))
}
