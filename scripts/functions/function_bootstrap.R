library(glmnet)

bootstrap_cpg_stability <- function(x, y, alpha, lambda, n_boot = 500, seed = 123) {
  
  set.seed(seed)
  
  n <- nrow(x)
  p <- ncol(x)
  cpg_names <- colnames(x)
  
  selected <- matrix(0, nrow = n_boot, ncol = p, dimnames = list(NULL, cpg_names))
  
  for (b in seq_len(n_boot)) {
    
    boot_idx <- sample(seq_len(n), size = n, replace = TRUE)
    x_boot <- x[boot_idx, , drop = FALSE]
    y_boot <- y[boot_idx]
    
    # impute NAs using this bootstrap sample's own training means, same
    # approach used elsewhere in the pipeline (see impute_mean() in
    # clock_helpers.R) - avoids leaking information from the full dataset
    means <- colMeans(x_boot, na.rm = TRUE)
    for (j in seq_len(ncol(x_boot))) {
      x_boot[is.na(x_boot[, j]), j] <- means[j]
    }
    
    fit <- glmnet(x_boot, y_boot, alpha = alpha, lambda = lambda, standardize = TRUE)
    
    coefs <- as.matrix(coef(fit))[-1, 1]  # drop intercept row
    selected[b, ] <- as.numeric(coefs != 0)
  }
  
  data.frame(
    CpG = cpg_names,
    stability = colMeans(selected),
    row.names = NULL
  )
}