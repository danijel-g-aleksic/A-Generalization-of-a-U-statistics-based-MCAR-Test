# -----------------------------------------------------------------------------
# Covariance-based test of MCAR (Aleksic)
#
#   mcar_covariance_test(data)
#
# Tests the null hypothesis that the missing values in `data` are missing
# completely at random (MCAR). The test combines the sample covariances between
# the data variables and the response indicators (1 = observed, 0 = missing)
# of the incomplete variables into one quadratic-form statistic, which is
# asymptotically chi-squared under MCAR.
#
# This is the A_n'' test from
#   Aleksic, "Testing MCAR via covariances: Extending the U-statistic
#   framework to partially observed variables" (arXiv:2501.05596).
# It uses covariances of BOTH fully and partially observed variables with
# the response indicators of the incomplete variables. Partially observed
# variables are centered by their available-case means, and the asymptotic
# covariance matrix accounts for this (Theorem 2). It works even if no
# column is fully observed.
#
# Assumptions: numeric data, finite fourth moments.
# If the asymptotic covariance matrix is singular (e.g. two incomplete
# variables share exactly the same missingness pattern), a Moore-Penrose
# pseudo-inverse is used and the degrees of freedom equal its rank.
#
# Input:  numeric matrix or data frame, missing values coded as NA.
# Output: list with
#   statistic, df, p.value  - the A_n'' test
#   num_pairs              - number of (variable, indicator) covariances used
#   pairs                   - data frame listing those pairs
# -----------------------------------------------------------------------------

mcar_covariance_test <- function(data) {
  
  # ---- 0. Input checks -------------------------------------------------------
  if (is.data.frame(data)) {
    is_num <- vapply(data, is.numeric, logical(1))
    if (!all(is_num)) {
      stop("All columns must be numeric. Non-numeric columns: ",
           paste(names(data)[!is_num], collapse = ", "))
    }
  }
  data <- as.matrix(data)
  if (!is.numeric(data)) stop("'data' must be a numeric matrix or data frame.")
  
  n <- nrow(data)
  k <- ncol(data)
  col_names <- colnames(data)
  if (is.null(col_names)) col_names <- paste0("V", seq_len(k))
  
  # ---- 1. Complete (X) and incomplete (Y) columns ---------------------------
  missing_counts <- colSums(is.na(data))
  incomplete_idx <- which(missing_counts > 0)
  
  if (length(incomplete_idx) == 0) {
    stop("The dataset contains no missing values. An MCAR test is not applicable.")
  }
  if (any(missing_counts == n)) {
    stop("One or more columns are entirely missing. Remove them before testing.")
  }
  
  # ---- 2. Response indicators R (1 = observed, 0 = missing) ------------------
  R <- (!is.na(data)) * 1
  
  # ---- 3. Available-case centering -------------------------------------------
  # For complete columns this has no effect on the statistic (Remark 3 in the
  # paper); it only allows all columns to be treated in the same way.
  Z_centered <- matrix(0, nrow = n, ncol = k)
  for (j in seq_len(k)) {
    obs <- R[, j] == 1
    if (sum(obs) < 2) stop("Column ", col_names[j], " has fewer than 2 observations.")
    Z_centered[obs, j] <- data[obs, j] - mean(data[obs, j])
  }
  
  # ---- 4. Pairs (u, v): variable u, response indicator of incomplete v ------
  # u runs over all columns, v over incomplete columns, u != v.
  # Count: p*q pairs with complete u, plus q*(q-1) pairs with incomplete u.
  grid  <- expand.grid(v = incomplete_idx, u = seq_len(k))
  pairs <- cbind(u = grid$u, v = grid$v)
  pairs <- pairs[pairs[, "u"] != pairs[, "v"], , drop = FALSE]
  num_pairs <- nrow(pairs)
  if (num_pairs == 0) stop("At least two columns are needed.")
  
  us <- pairs[, "u"]
  vs <- pairs[, "v"]
  Ru <- R[, us, drop = FALSE]
  Rv <- R[, vs, drop = FALSE]
  
  # ---- 5. Statistic vector ---------------------------------------------------
  # After centering, the U-statistic estimator of Cov(Z_u * R_u, R_v)
  # reduces exactly to sum(Z_u * R_u * R_v) / (n - 1).
  T_vec <- colSums(Z_centered[, us, drop = FALSE] * Ru * Rv) / (n - 1)
  
  # ---- 6. Data covariance (pairwise complete observations) -------------------
  Sigma_Z <- suppressWarnings(cov(data, use = "pairwise.complete.obs"))
  if (any(is.na(Sigma_Z))) {
    # Pairs never observed together get weight 0 in Omega anyway, because
    # R_u * R_r = 0 for every case, so setting them to 0 changes nothing.
    Sigma_Z[is.na(Sigma_Z)] <- 0
  }
  
  # ---- 7. Indicator part of the asymptotic covariance ------------------------
  # F[i, m] = R_u,i * (R_v,i - E(R_u R_v) / E(R_u)), estimated by sample means.
  ratio <- colSums(Ru * Rv) / colSums(Ru)
  F_mat <- Ru * sweep(Rv, 2, ratio)
  
  # ---- 8. Asymptotic covariance matrix Omega (Theorem 2) --------------------
  # Omega[(u,v),(r,s)] = Cov(Z_u, Z_r) * E[F_(u,v) * F_(r,s)]
  Omega <- Sigma_Z[us, us, drop = FALSE] * crossprod(F_mat) / n
  
  # ---- 9. Quadratic form with Moore-Penrose pseudo-inverse -------------------
  # Handles singular Omega (e.g. identical missingness patterns);
  # degrees of freedom = rank of Omega.
  eig  <- eigen(Omega, symmetric = TRUE)
  tol  <- max(abs(eig$values)) * max(n, num_pairs) * .Machine$double.eps
  keep <- eig$values > tol
  rank_Omega <- sum(keep)
  if (rank_Omega == 0) {
    stop("The asymptotic covariance matrix has rank 0. Test cannot proceed.")
  }
  proj      <- crossprod(eig$vectors[, keep, drop = FALSE], T_vec)
  statistic <- n * sum(proj^2 / eig$values[keep])
  p_value   <- pchisq(statistic, df = rank_Omega, lower.tail = FALSE)
  
  # ---- 10. Output ------------------------------------------------------------
  list(
    statistic = statistic,
    df        = rank_Omega,
    p.value   = p_value,
    num_pairs = num_pairs,
    pairs     = data.frame(variable  = col_names[us],
                           indicator = col_names[vs],
                           stringsAsFactors = FALSE)
  )
}
