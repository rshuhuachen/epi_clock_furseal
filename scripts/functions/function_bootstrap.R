library(glmnet)

bootstrap_cpg_stability <- function(
    x,
    y,
    alpha,
    lambda,
    n_boot = 500,
    seed = 123
) {
  
  set.seed(seed)
  n <- nrow(x)
  p <- ncol(x)
  
  # Storage matrix: bootstraps × CpGs (0/1)
  selected_mat <- matrix(0, nrow = n_boot, ncol = p)
  colnames(selected_mat) <- colnames(x)
  
  for (b in seq_len(n_boot)) {
    
    # --- 1. Bootstrap resampling ---
    idx <- sample(seq_len(n), replace = TRUE)
    x_boot <- x[idx, , drop = FALSE]
    y_boot <- y[idx]
    
    # --- 2. Mean imputation (within bootstrap sample) ---
    col_means <- colMeans(x_boot, na.rm = TRUE)
    for (j in seq_len(p)) {
      x_boot[is.na(x_boot[, j]), j] <- col_means[j]
    }
    
    # --- 3. Fit elastic net ---
    fit <- glmnet(
      x_boot,
      y_boot,
      alpha = alpha,
      lambda = lambda,
      standardize = TRUE
    )
    
    # --- 4. Record selected CpGs ---
    coef_vec <- as.vector(coef(fit))[-1]  # remove intercept
    selected_mat[b, coef_vec != 0] <- 1
  }
  
  # --- 5. Stability score ---
  stability <- colMeans(selected_mat)
  
  stability_df <- data.frame(
    CpG = names(stability),
    stability = stability
  ) |>
    dplyr::arrange(desc(stability))
  
  return(stability_df)
}
