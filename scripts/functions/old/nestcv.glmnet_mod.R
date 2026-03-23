#### In this function, we run a nested cross-validation epigenetic clock
#### with a few added features:
#### feature selection based on a pre-set of selected probes that are age-sensitive
#### imputation of data WITHIN the outer loop to avoid leakage
#### output of results per fold
#### running the analysis separately per sex
#### the rest of the code is based on the nestedcv R package (specifically, the function nestcv.glmnet)
########################################################################

# Usage:
#   source("nestcv_glmnet_mod.R")
#   fit <- nestcv.glmnet_mod(y = y, x = x, family = "gaussian",
#                            age_filter = TRUE, age_filter_p = 0.05,
#                            impute = TRUE,
#                            sex_specific = FALSE, sex_vector = NULL,
#                            n_outer_folds = 10, n_inner_folds = 10, ...)
#
########################################################################
pacman::p_load(tidyverse, data.table, nestedcv, caret)

# Access internal helpers from nestedcv
nest_filt_bal <- nestedcv:::nest_filt_bal

nestcv.glmnet_mod <- function(y, x,
                              family = c("gaussian", "binomial", "poisson",
                                         "multinomial", "cox", "mgaussian"),
                              filterFUN = NULL,
                              filter_options = NULL,
                              balance = NULL,
                              balance_options = NULL,
                              modifyX = NULL,
                              modifyX_useY = FALSE,
                              modifyX_options = NULL,
                              outer_method = c("cv", "LOOCV"),
                              n_outer_folds = 10,
                              n_inner_folds = 10,
                              outer_folds = NULL,
                              pass_outer_folds = FALSE,
                              alphaSet = seq(0.1, 1, 0.1),
                              min_1se = 0,
                              keep = TRUE,
                              outer_train_predict = FALSE,
                              weights = NULL,
                              penalty.factor = NULL,
                              parallel_mode = NULL,
                              cv.cores = 1,
                              finalCV = TRUE,
                              na.option = "omit",
                              verbose = FALSE,
                              # --- NEW arguments ---
                              age_filter = FALSE,        # perform per-CpG age filter inside each outer fold
                              age_filter_p = 0.05,       # FDR threshold (per-fold)
                              impute = FALSE,            # training-only mean imputation per fold
                              sex_specific = FALSE,      # run separately for sexes if TRUE
                              sex_vector = NULL,         # vector of sexes (same order as rows of x)
                              # ---------------------
                              ...) {
  
  # Capture start time and args
  start <- Sys.time()
  call <- match.call(expand.dots = TRUE)
  family <- match.arg(family)
  outer_method <- match.arg(outer_method)
  verbose <- as.numeric(verbose)
  
  # Input checks and coercions (same as original)
  if (is.character(y)) y <- factor(y)
  if (is.factor(y) && !family %in% c("binomial", "multinomial"))
    stop("`y` is not numeric: incorrect `family`")
  x <- as.matrix(x)
  if (!is.numeric(x)) stop("`x` cannot be coerced to a numeric matrix")
  if (is.null(colnames(x))) colnames(x) <- paste0("V", seq_len(ncol(x)))
  ok <- checkxy(y, x, na.option, weights)   # original package helper
  y <- if (is.matrix(y)) y[ok$r, ] else y[ok$r]
  x <- x[ok$r, ok$c, drop = FALSE]
  weights <- weights[ok$r]
  if (is.null(penalty.factor)) penalty.factor <- rep(1, ncol(x))
  
  if (!is.null(balance) && !is.null(weights)) {
    stop("`balance` and `weights` cannot be used at the same time")}
  if (!is.null(balance) && is.numeric(y)) {
    stop("`balance` can only be used for classification")}
  
  # ---- SEX-SPECIFIC: split and call recursively ----
  if (isTRUE(sex_specific)) {
    if (is.null(sex_vector)) stop("sex_vector must be supplied when sex_specific = TRUE")
    if (length(sex_vector) != nrow(x)) stop("sex_vector length must equal nrow(x)")
    sex_vector <- as.character(sex_vector)
    sexes <- sort(unique(sex_vector))
    res_sex <- list()
    for (s in sexes) {
      sel <- which(sex_vector == s)
      if (length(sel) < 2) {
        warning("Less than 2 samples for sex = ", s, " ; skipping")
        next
      }
      message("Running sex-specific nested CV for sex = ", s)
      # recursive call on the subset for this sex (sex_specific = FALSE to avoid recursion)
      res_sex[[s]] <- nestcv.glmnet_mod(
        y = if (is.matrix(y)) y[sel, , drop = FALSE] else y[sel],
        x = x[sel, , drop = FALSE],
        family = family,
        filterFUN = filterFUN,
        filter_options = filter_options,
        balance = balance,
        balance_options = balance_options,
        modifyX = modifyX,
        modifyX_useY = modifyX_useY,
        modifyX_options = modifyX_options,
        outer_method = outer_method,
        n_outer_folds = n_outer_folds,
        n_inner_folds = n_inner_folds,
        outer_folds = outer_folds,
        pass_outer_folds = pass_outer_folds,
        alphaSet = alphaSet,
        min_1se = min_1se,
        keep = keep,
        outer_train_predict = outer_train_predict,
        weights = weights[sel],
        penalty.factor = penalty.factor, # same penalty for subset
        parallel_mode = parallel_mode,
        cv.cores = cv.cores,
        finalCV = finalCV,
        na.option = na.option,
        verbose = verbose,
        age_filter = age_filter,
        age_filter_p = age_filter_p,
        impute = impute,
        sex_specific = FALSE,  # stop recursion
        sex_vector = NULL,
        ...)
    }
    return(res_sex)
  }
  
  # ---- Outer fold indices creation (same logic as original) ----
  if (is.null(outer_folds)) {
    y1 <- if (is.matrix(y)) y[,1] else y
    outer_folds <- switch(outer_method,
                          cv = createFolds(y1, k = n_outer_folds),
                          LOOCV = 1:NROW(y))
  } else {
    if ("n_outer_folds" %in% names(call)) {
      if (n_outer_folds != length(outer_folds))
        stop("Mismatch between n_outer_folds and length(outer_folds)")
    }
    n_outer_folds <- length(outer_folds)
  }
  
  # determine parallel mode and run core function per fold (parity with original)
  if (is.null(parallel_mode)) {
    parallel_mode <- if (Sys.info()["sysname"] == "Windows" & cv.cores >= 2) {
      "parLapply"
    } else "mclapply"
  } else {
    parallel_mode <- match.arg(parallel_mode, c("mclapply", "parLapply", "future"))
  }
  
  # Build arguments list for core function
  dots <- list(...)
  core_args_common <- list(y = y, x = x, outer_folds = outer_folds,
                           filterFUN = filterFUN, filter_options = filter_options,
                           balance = balance, balance_options = balance_options,
                           modifyX = modifyX, modifyX_useY = modifyX_useY,
                           modifyX_options = modifyX_options,
                           alphaSet = alphaSet, min_1se = min_1se,
                           n_inner_folds = n_inner_folds, keep = keep, family = family,
                           weights = weights, penalty.factor = penalty.factor,
                           outer_train_predict = outer_train_predict,
                           verbose = verbose,
                           # our extras
                           age_filter = age_filter,
                           age_filter_p = age_filter_p,
                           impute = impute)
  
  # Parallel dispatch (keeps same options as original function)
  if (parallel_mode == "parLapply") {
    cl <- makeCluster(cv.cores)
    varlist = c("outer_folds", "y", "x", "filterFUN", "filter_options",
                "alphaSet", "min_1se",  "n_inner_folds", "keep", "family",
                "weights", "balance", "balance_options", "penalty.factor",
                "modifyX", "modifyX_useY", "modifyX_options",
                "outer_train_predict", "nestcv.glmnetCore_mod", "dots",
                "age_filter", "age_filter_p", "impute")
    clusterExport(cl, varlist = varlist, envir = environment())
    on.exit(stopCluster(cl))
    outer_res <- parLapply(cl = cl, seq_along(outer_folds), function(i) {
      args <- c(list(i = i), core_args_common, dots)
      do.call(nestcv.glmnetCore_mod, args)
    })
  } else if (parallel_mode == "future") {
    outer_res <- future_lapply(seq_along(outer_folds), function(i) {
      args <- c(list(i = i), core_args_common, dots)
      do.call(nestcv.glmnetCore_mod, args)
    }, future.seed = TRUE)
  } else {
    outer_res <- mclapply(seq_along(outer_folds), function(i) {
      args <- c(list(i = i), core_args_common, dots)
      do.call(nestcv.glmnetCore_mod, args)
    }, mc.cores = cv.cores)
  }
  
  # Collect predictions and assemble outputs - same as original
  predslist <- lapply(outer_res, '[[', 'preds')
  output <- data.table::rbindlist(predslist)
  output <- as.data.frame(output)
  if (!is.null(rownames(x))) {
    rownames(output) <- unlist(lapply(predslist, rownames))
  }
  
  summary <- predSummary(output, family = family)
  glmnet.roc <- NULL
  if (family == "binomial") {
    glmnet.roc <- pROC::roc(output$testy, output$predyp, direction = "<", quiet = TRUE)
  }
  
  # Final model building (keeps original behaviour)
  if (is.na(finalCV)) {
    fit <- final_coef <- final_param <- yfinal <- final_vars <- xsub <- filtx <- NA
  } else {
    dat <- nest_filt_bal(NULL, y, x, filterFUN, filter_options,
                         balance, balance_options,
                         modifyX, modifyX_useY, modifyX_options,
                         penalty.factor = penalty.factor)
    yfinal <- dat$ytrain
    filtx <- as.matrix(dat$filt_xtrain)
    filtpen.factor <- dat$filt_pen.factor
    
    if (finalCV) {
      if (verbose == 1)
        message("Fitting final model using ", n_inner_folds, "-fold CV on whole data")
      foldid <- NULL
      if (pass_outer_folds) {
        if (n_outer_folds == n_inner_folds && is.null(balance)) {
          foldid <- rep(0, NROW(y))
          for (i in 1:length(outer_folds)) foldid[outer_folds[[i]]] <- i
        } else message("Cannot pass `outer_folds` to final CV")
      }
      cvafit <- cva.glmnet(filtx, yfinal, alphaSet = alphaSet, family = family,
                           weights = weights, penalty.factor = filtpen.factor,
                           nfolds = n_inner_folds, foldid = foldid, ...)
      alphafit <- cvafit$fits[[cvafit$which_alpha]]
      s <- exp((log(alphafit$lambda.min) * (1-min_1se) +
                  log(alphafit$lambda.1se) * min_1se))
      fit <- cvafit$fits[[cvafit$which_alpha]]
      final_param <- setNames(c(s, cvafit$best_alpha), c("lambda", "alpha"))
    } else {
      if (verbose == 1) message("Fitting final model based on outer CV parameters")
      lam <- exp(median(log(unlist(lapply(outer_res, '[[', 'lambda')))))
      alph <- median(unlist(lapply(outer_res, '[[', 'alpha')))
      final_param <- setNames(c(lam, alph), c("lambda", "alpha"))
      fit <- glmnet(filtx, yfinal, alpha = alph, family = family,
                    weights = weights, penalty.factor = filtpen.factor, ...)
    }
    
    fin_coef <- glmnet_coefs(fit, s = final_param["lambda"])
    if (is.list(fin_coef) | length(fin_coef) == 1) {
      final_coef <- fin_coef  # multinomial
    } else {
      cfmean <- try(colMeans(x[, names(fin_coef)[-1], drop = FALSE], na.rm = TRUE),
                    silent = TRUE)
      if (inherits(cfmean, "try-error")) cfmean <- rep(NA, length(fin_coef) -1)
      final_coef <- data.frame(coef = fin_coef, meanExp = c(NA, cfmean))
    }
    final_vars <- colnames(filtx)
    
    # collect all vars from outer_res
    all_vars <- unlist(lapply(outer_res, function(i) {
      cf <- i$coef
      if (!is.list(cf)) return(names(cf)[-1])
      unlist(lapply(cf, function(j) names(j)[-1]))
    }))
    all_vars <- unique(c(all_vars, final_vars))
    all_vars <- all_vars[all_vars %in% colnames(x)]
    xsub <- x[, all_vars, drop = FALSE]
  }
  
  end <- Sys.time()
  if (verbose == 1) message("Duration: ", format(end - start))
  
  out <- list(call = call,
              output = output,
              outer_result = outer_res,
              outer_method = outer_method,
              n_inner_folds = n_inner_folds,
              outer_folds = outer_folds,
              dimx = dim(x),
              xsub = xsub,
              y = y,
              yfinal = yfinal,
              final_param = final_param,
              final_fit = fit,
              final_coef = final_coef,
              final_vars = final_vars,
              roc = glmnet.roc,
              summary = summary)
  if (!is.na(finalCV) & !is.null(modifyX)) {
    out$xfinal <- filtx
    if (modifyX_useY) out$modify_fit <- dat$modify_fit
  }
  class(out) <- "nestcv.glmnet"
  out
}


# -------------------------------------------------------------------------
# Core function used by nestcv.glmnet_mod
# This is largely the original core but with:
#  - training-only mean imputation (if impute = TRUE)
#  - training-only per-CpG age filter (if age_filter = TRUE)
#  - returns selected_age_cpgs and n_nonzero per fold
# -------------------------------------------------------------------------
nestcv.glmnetCore_mod <- function(i, y, x, outer_folds, filterFUN, filter_options,
                                  balance, balance_options,
                                  modifyX, modifyX_useY, modifyX_options,
                                  alphaSet, min_1se, n_inner_folds, keep, family,
                                  weights, penalty.factor,
                                  outer_train_predict, verbose = FALSE,
                                  age_filter = FALSE,
                                  age_filter_p = 0.05,
                                  impute = FALSE,
                                  ...) {
  start <- Sys.time()
  test <- outer_folds[[i]]
  
  # dat: runs original nested filtering/balancing/modifyX pipeline on this fold
  # dat$filt_xtrain and dat$filt_xtest are produced by nest_filt_bal (original helper)
  dat <- nest_filt_bal(test, y, x, filterFUN, filter_options,
                       balance, balance_options,
                       modifyX, modifyX_useY, modifyX_options,
                       penalty.factor)
  ytrain <- dat$ytrain
  ytest <- dat$ytest
  filt_xtrain <- as.matrix(dat$filt_xtrain)
  filt_xtest <- as.matrix(dat$filt_xtest)
  filt_pen.factor <- dat$filt_pen.factor
  
  # ------------------------------
  # 1) Training-only mean imputation (if requested)
  # ------------------------------
  if (isTRUE(impute)) {
    # compute column means on training only
    train_means <- apply(filt_xtrain, 2, function(col) mean(col, na.rm = TRUE))
    # set any completely-NA column mean to 0 (safe fallback)
    train_means[is.na(train_means)] <- 0
    # impute train
    na_idx_train <- which(is.na(filt_xtrain), arr.ind = TRUE)
    if (nrow(na_idx_train) > 0) {
      for (r in seq_len(nrow(na_idx_train))) {
        filt_xtrain[na_idx_train[r,1], na_idx_train[r,2]] <- train_means[na_idx_train[r,2]]
      }
    }
    # impute test using training means (critical: no leakage)
    na_idx_test <- which(is.na(filt_xtest), arr.ind = TRUE)
    if (nrow(na_idx_test) > 0) {
      for (r in seq_len(nrow(na_idx_test))) {
        j <- na_idx_test[r,2]
        filt_xtest[na_idx_test[r,1], j] <- train_means[j]
      }
    }
  }
  
  # ------------------------------
  # 2) Training-only age-based univariate filtering (if requested)
  #    This computes p-values from linear model cpg ~ age using ytrain
  #    and keeps features passing FDR threshold. This is done on the
  #    filt_xtrain (i.e., after nest_filt_bal filters), and applied
  #    to both train and test using the same indices.
  # ------------------------------
  selected_age_cpgs <- NULL
  if (isTRUE(age_filter)) {
    # compute per-column p-value for slope term
    # Note: we use tryCatch to avoid fold aborts if lm fails on a column
    pvals <- numeric(ncol(filt_xtrain))
    for (j in seq_len(ncol(filt_xtrain))) {
      colv <- filt_xtrain[, j]
      # If constant, give p = 1
      if (all(is.na(colv)) || var(colv, na.rm = TRUE) == 0) {
        pvals[j] <- 1
        next
      }
      # Fit lm(column ~ ytrain)
      s <- tryCatch(summary(lm(log2(colv / (1 - colv)) ~ ytrain)), error = function(e) NULL)
      if (is.null(s)) {
        pvals[j] <- 1
      } else {
        # coefficient for ytrain is the second row
        pvals[j] <- if (!is.matrix(s$coefficients) || nrow(s$coefficients) < 2) 1 else s$coefficients[2, 4]
      }
    }
    # Adjust p-values (FDR) and select
    p_adj <- p.adjust(pvals, method = "fdr")
    sel_idx <- which(p_adj < age_filter_p)
    if (length(sel_idx) == 0) {
      # fallback: keep top 100 by smallest raw p (avoids empty model)
      sel_idx <- order(pvals, na.last = NA)[1:min(5000, length(pvals))]
      warning("Age-filter selected zero features in fold ", i, "; falling back to top 5000 by p-value.")
    }
    selected_age_cpgs <- colnames(filt_xtrain)[sel_idx]
    # Subset filt_xtrain and filt_xtest to selected features (training-only selection)
    filt_xtrain <- filt_xtrain[, sel_idx, drop = FALSE]
    filt_xtest  <- filt_xtest[,  sel_idx, drop = FALSE]
    # update penalty factor for the reduced matrix
    if (!is.null(filt_pen.factor)) filt_pen.factor <- filt_pen.factor[sel_idx]
  }
  
  # ------------------------------
  # 3) Inner CV / hyperparameter tuning via cva.glmnet (original behaviour)
  # ------------------------------
  cvafit <- cva.glmnet(x = filt_xtrain, y = ytrain,
                       alphaSet = alphaSet, nfolds = n_inner_folds,
                       keep = keep, family = family,
                       weights = weights[-test],
                       penalty.factor = filt_pen.factor, ...)
  alphafit <- cvafit$fits[[cvafit$which_alpha]]
  s <- exp((log(alphafit$lambda.min) * (1-min_1se) +
              log(alphafit$lambda.1se) * min_1se))
  cf <- glmnet_coefs(alphafit, s = s)
  
  # number of non-zero coefficients (excluding intercept)
  n_nonzero <- NA
  if (!is.null(cf)) {
    if (is.list(cf)) {
      # multinomial
      n_nonzero <- unique(unlist(lapply(cf, function(z) sum(z[-1] != 0))))
    } else {
      if (length(cf) >= 2) n_nonzero <- sum(cf[-1] != 0) else n_nonzero <- 0
    }
  }
  
  # ------------------------------
  # 4) Test on outer CV using the model tuned on training only
  # ------------------------------
  if (family == "mgaussian") {
    predy <- predict(alphafit, newx = filt_xtest, s = s)[,, 1]
    preds <- as.data.frame(cbind(ytest, predy))
    colnames(preds)[1:ncol(y)] <- paste0("ytest.", colnames(ytest))
  } else if (family == "cox") {
    predy <- as.vector(predict(alphafit, newx = filt_xtest, s = s))
    preds <- as.data.frame(cbind(ytest, predy))
  } else {
    predy <- as.vector(predict(alphafit, newx = filt_xtest, s = s, type = "class"))
    preds <- data.frame(testy = ytest, predy = predy)
  }
  if (family == "binomial") {
    predyp <- as.vector(predict(alphafit, newx = filt_xtest, s = s))
    preds <- cbind(preds, predyp)
  } else if (family == "multinomial") {
    predyp <- predict(alphafit, newx = filt_xtest, s = s)[,, 1]
    preds <- cbind(preds, predyp)
  }
  
  if (outer_train_predict) {
    if (is.matrix(y)) {
      train_predy <- predict(alphafit, newx = filt_xtrain, s = s)
      train_preds <- as.data.frame(cbind(ytrain, train_predy))
      if (family == "mgaussian") {
        colnames(train_preds)[1:ncol(y)] <- paste0("ytrain.", colnames(ytrain))
      }
    } else {
      train_predy <- as.vector(predict(alphafit, newx = filt_xtrain, s = s, type = "class"))
      train_preds <- data.frame(ytrain = ytrain, predy = train_predy)
    }
    if (family == "binomial") {
      predyp2 <- as.vector(predict(alphafit, newx = filt_xtrain, s = s))
      train_preds <- cbind(train_preds, predyp = predyp2)
    } else if (family == "multinomial") {
      predyp2 <- predict(alphafit, newx = filt_xtrain, s = s)[,, 1]
      train_preds <- cbind(train_preds, predyp = predyp2)
    }
  } else train_preds <- NULL
  
  rownames(preds) <- rownames(filt_xtest)
  
  # Return fold-level info including our additions
  ret <- list(preds = preds,
              train_preds = train_preds,
              lambda = s,
              alpha = cvafit$best_alpha,
              coef = cf,
              cvafit = cvafit,
              nfilter = ncol(filt_xtrain),   # number of predictors entering inner CV after selection
              ytrain = ytrain,
              n_nonzero = n_nonzero,
              selected_age_cpgs = selected_age_cpgs)
  
  if (keep) {
    ind <- alphafit$index["min", ]
    innerCV_preds <- if (length(dim(alphafit$fit.preval)) == 3) {
      alphafit$fit.preval[, , ind]
    } else alphafit$fit.preval[, ind]
    ret <- append(ret, list(innerCV_preds = innerCV_preds))
  }
  if (verbose == 1) {
    end <- Sys.time()
    message(sprintf("Fitted fold %d (%.2f secs)", i, as.numeric(difftime(end, start, units = "secs"))))
  } else if (verbose == 2) cat("=")
  
  ret
}


checkxy <- function(y, x, na.option = "pass", weights = NULL) {
  if (NROW(y) != nrow(x))
    stop("Mismatch in length of 'y' and number of rows in 'x'", call. = FALSE)
  if (!is.null(weights)) {
    if (NROW(y) != length(weights)) stop("Mismatch in 'y' and 'weights'")
    if (any(weights < 0)) stop("Weights must be positive")
  }
  nay <- !complete.cases(y)
  if (any(nay)) message("'y' contains ", sum(nay), " NA")
  naxr <- !complete.cases(x)
  naxc <- !complete.cases(t(x))
  okr <- rep.int(TRUE, NROW(y))
  okc <- rep.int(TRUE, ncol(x))
  if (na.option == "omit") {
    if (sum(naxr) == 1) {message("1 row in 'x' contains NA")
    } else if (sum(naxr) > 1) message(sum(naxr), " rows in 'x' contain NA")
    okr <- !nay & !naxr
  } else {
    if (sum(naxc) == 1) {message("1 column in 'x' contains NA")
    } else if (sum(naxc) > 1) message(sum(naxc), " columns in 'x' contain NA")
  }
  if (na.option == "omitcol") {
    okr <- !nay
    okc <- !naxc
  }
  x <- data.matrix(x)
  sc <- scale(x)
  sds <- attr(sc, "scaled:scale")  # Rfast & matrixStats have bugs if var=0
  var0 <- sds == 0
  if (any(var0)) {
    message(sum(var0), " predictor(s) have var=0")
    okc <- okc & !var0
  }
  list(r = okr, c = okc)
}


# nested filtering and oversampling for balancing

nest_filt_bal <- function(test, y, x,
                          filterFUN, filter_options,
                          balance = NULL, balance_options,
                          modifyX = NULL, modifyX_useY, modifyX_options,
                          penalty.factor = NULL) {
  if (is.null(test)) {
    ytrain <- y
    xtrain <- x
    ytest <- NULL
    xtest <- NULL
  } else {
    xtrain <- x[-test, , drop = FALSE]
    xtest <- x[test, , drop = FALSE]
    if (is.matrix(y)) {
      ytrain <- y[-test, , drop = FALSE]
      ytest <- y[test, , drop = FALSE]
    } else {
      ytrain <- y[-test]
      ytest <- y[test]
    }
  }
  
  if (is.none(filterFUN)) {
    filt_xtrain <- xtrain
    filt_xtest <- xtest
    filt_pen.factor <- penalty.factor
  } else {
    args <- list(y = ytrain, x = xtrain)
    args <- append(args, filter_options)
    fset <- do.call(filterFUN, args)
    filt_xtrain <- xtrain[, fset, drop = FALSE]
    filt_xtest <- xtest[, fset, drop = FALSE]
    filt_pen.factor <- penalty.factor[fset]
  }
  
  if (!is.none(modifyX)) {
    if (!modifyX_useY) {
      # only modify X
      args <- list(x = filt_xtrain)
      args <- append(args, modifyX_options)
      filt_xtrain <- do.call(modifyX, args)
      if (!is.null(test)) {
        args <- list(x = filt_xtest)
        args <- append(args, modifyX_options)
        filt_xtest <- do.call(modifyX, args)
      }
    } else {
      # modify X using information from ytrain
      args <- list(y = ytrain, x = filt_xtrain)
      args <- append(args, modifyX_options)
      modfit <- do.call(modifyX, args)
      filt_xtrain <- predict(modfit, newdata = filt_xtrain)
      if (!is.null(test)) {
        filt_xtest <- predict(modfit, newdata = filt_xtest)
      }
    }
    if (!is.null(test) && !identical(colnames(filt_xtrain), colnames(filt_xtest)))
      message("Error in modifyX: different colnames in xtrain and xtest")
    if (!is.null(penalty.factor) && !identical(colnames(x), colnames(filt_xtrain))) {
      pf <- rep(1, ncol(filt_xtrain))
      ind <- match(colnames(x), colnames(filt_xtrain))
      ok <- !is.na(ind)
      pf[ind[ok]] <- penalty.factor[ok]
      filt_pen.factor <- pf
    }
  }
  
  if (!is.none(balance)) {
    args <- list(y = ytrain, x = filt_xtrain)
    args <- append(args, balance_options)
    bal_dat <- do.call(balance, args)
    ytrain <- bal_dat$y
    filt_xtrain <- bal_dat$x
  }
  
  out <- list(ytrain = ytrain, ytest = ytest,
              filt_xtrain = filt_xtrain, filt_xtest = filt_xtest,
              filt_pen.factor = filt_pen.factor)
  if (!is.null(modifyX) & modifyX_useY) out$modify_fit <- modfit
  out
}


is.none <- function(x) {
  is.null(x) || (is.character(x) && x == "none")
}


#' Calculate weights for class imbalance
#' 
#' @param y Factor or character response vector. If a character vector is
#'   supplied it is coerced into a factor. Unused levels are dropped.
#' @return Vector of weights
#' @export
#' 
weight <- function(y) {
  if (is.numeric(y)) {
    message("y is numeric: this function is designed for classification")
  }
  y <- factor(y)
  tab <- c(table(y))
  props <- 1/tab
  weights <- props[as.numeric(y)]
  weights <- weights / mean(weights, na.rm = TRUE)
  weights
}

