
############################################################
# REAL DATA APPLICATION -- REVISED VERSION
#
# Polynomial Approximation Approach to Testing
# Covariate--Error Independence in GPLR
#
# Data: millerkeith2018data1.csv
#
# Revised in accordance with:
# 1. Reviewer comment #4
# 2. Revised manuscript, Sections 4--7 and 9.5
# 3. Revised real-data methodology, Sections 12.2--12.4
#
# Main corrections:
# - Covariate-based ordering before differencing
# - Correct joint empirical distribution function
# - Theoretical bound T <= N/16
# - Null residual bootstrap reproducing the full procedure
# - Re-estimation of the polynomial approximation
#   in every bootstrap replication
############################################################

rm(list = ls())

############################################################
# 1. PACKAGES
############################################################

packages <- c("readr")

for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p)
  }
}

library(readr)

#####################################################################
## 2. LOAD WIND PLANT DATA
#####################################################################

data_url <- paste0(
  "https://data.openei.org/files/499/",
  "millerkeith2018data1.csv"
)

dat <- readr::read_csv(
  data_url,
  show_col_types = FALSE
)

## Required variables
required_vars <- c(
  "NetGENe_2016_MWe",
  "InstCapMWi",
  "Longitude",
  "Latitude",
  "AreaKM2"
)

missing_vars <- setdiff(required_vars, names(dat))

if (length(missing_vars) > 0) {
  stop(
    "Missing required variables: ",
    paste(missing_vars, collapse = ", ")
  )
}

dat <- dat[, required_vars]

## Retain complete finite observations
dat <- dat[
  complete.cases(dat) &
    apply(dat, 1, function(x) all(is.finite(as.numeric(x)))),
  ,
  drop = FALSE
]

cat("Number of usable observations:", nrow(dat), "\n")

############################################################
# 3. CHECK REQUIRED VARIABLES
############################################################

required_vars <- c(
  "Longitude",
  "Latitude",
  "InstCapMWi",
  "AreaKM2",
  "NetGENe_2016_MWe"
)

missing_vars <- setdiff(
  required_vars,
  names(dat)
)

if (length(missing_vars) > 0) {
  stop(
    paste(
      "Missing variables:",
      paste(missing_vars, collapse = ", ")
    )
  )
}

############################################################
# 4. SELECT VARIABLES
############################################################

dat <- dat[, required_vars, drop = FALSE]

############################################################
# 5. REMOVE MISSING / NON-FINITE OBSERVATIONS
############################################################

dat <- dat[
  complete.cases(dat) &
    apply(
      dat,
      1,
      function(x) all(is.finite(as.numeric(x)))
    ),
  ,
  drop = FALSE
]

rownames(dat) <- NULL

cat("\nFinal original sample size =", nrow(dat), "\n")

############################################################
# 6. DEFINE RESPONSE AND COVARIATES
############################################################

Y <- as.numeric(dat$NetGENe_2016_MWe)

# GPLR covariates:
#
# X_i = InstCapMWi
#
# V_i = (Longitude, Latitude, AreaKM2)
#
# Z_i = (X_i, V_i)

Z <- dat[, c(
  "InstCapMWi",
  "Longitude",
  "Latitude",
  "AreaKM2"
), drop = FALSE]

############################################################
# 7. STANDARDIZE COVARIATES
############################################################

# Standardization is used for numerical stability
# in polynomial construction and covariate ordering.

Z.std <- as.data.frame(
  scale(Z)
)

if (any(!is.finite(as.matrix(Z.std)))) {
  stop("At least one covariate has zero or invalid variance.")
}

############################################################
# 8. COMPLETE MULTIVARIATE POLYNOMIAL BASIS
############################################################

# Complete polynomial of total degree <= r.
#
# Number of basis terms:
#
# N_r = choose(p+r, r)
#
# For p = 4:
# r = 1:  5 terms
# r = 2: 15 terms
# r = 3: 35 terms

complete_polynomial_basis <- function(Z, r) {

  Z <- as.data.frame(Z)

  p <- ncol(Z)
  n <- nrow(Z)

  if (length(r) != 1 ||
      !is.numeric(r) ||
      !is.finite(r) ||
      r < 0 ||
      r != floor(r)) {
    stop("r must be a non-negative integer.")
  }

  ##########################################################
  # Generate all exponent combinations
  ##########################################################

  exponent_grid <- expand.grid(
    rep(list(0:r), p)
  )

  exponent_grid <- exponent_grid[
    rowSums(exponent_grid) <= r,
    ,
    drop = FALSE
  ]

  ##########################################################
  # Construct polynomial basis
  ##########################################################

  basis <- matrix(
    1,
    nrow = n,
    ncol = 1
  )

  basis_names <- "intercept"

  for (j in seq_len(nrow(exponent_grid))) {

    exponent <- as.numeric(
      exponent_grid[j, ]
    )

    if (sum(exponent) == 0) {
      next
    }

    term <- rep(1, n)

    term_names <- character(0)

    for (k in seq_len(p)) {

      if (exponent[k] > 0) {

        term <- term *
          Z[[k]]^exponent[k]

        if (exponent[k] == 1) {

          term_names <- c(
            term_names,
            names(Z)[k]
          )

        } else {

          term_names <- c(
            term_names,
            paste0(
              names(Z)[k],
              "^",
              exponent[k]
            )
          )
        }
      }
    }

    basis <- cbind(
      basis,
      term
    )

    basis_names <- c(
      basis_names,
      paste(
        term_names,
        collapse = "*"
      )
    )
  }

  colnames(basis) <- make.unique(
    basis_names
  )

  return(
    as.data.frame(basis)
  )
}

############################################################
# 9. CHECK POLYNOMIAL BASIS DIMENSIONS
############################################################

cat("\n============================================\n")
cat("POLYNOMIAL BASIS DIMENSIONS\n")
cat("============================================\n")

for (r in c(1, 2, 3)) {

  Btmp <- complete_polynomial_basis(
    Z.std,
    r
  )

  theoretical_dimension <- choose(
    ncol(Z.std) + r,
    r
  )

  cat(
    "r =", r,
    "| Computed dimension =", ncol(Btmp),
    "| Theoretical dimension =", theoretical_dimension,
    "\n"
  )

  if (ncol(Btmp) != theoretical_dimension) {
    stop("Polynomial basis dimension does not match theory.")
  }
}

############################################################
# 10. FIT POLYNOMIAL APPROXIMATION
############################################################

fit_polynomial_model <- function(
    Y,
    Z,
    r
) {

  basis <- complete_polynomial_basis(
    Z,
    r
  )

  Xmat <- as.matrix(basis)

  fit <- lm.fit(
    x = Xmat,
    y = Y
  )

  if (fit$rank < ncol(Xmat)) {
    stop(
      paste(
        "Polynomial design matrix is rank deficient for r =",
        r
      )
    )
  }

  U <- as.numeric(
    fit$fitted.values
  )

  residuals <- as.numeric(
    fit$residuals
  )

  RSS <- sum(residuals^2)

  TSS <- sum(
    (Y - mean(Y))^2
  )

  R_squared <- 1 - RSS / TSS

  n <- length(Y)
  k <- ncol(Xmat)

  Adjusted_R_squared <- 1 -
    (1 - R_squared) *
    (n - 1) / (n - k)

  return(
    list(
      basis = basis,
      Xmat = Xmat,
      coefficients = fit$coefficients,
      U = U,
      residuals = residuals,
      R_squared = R_squared,
      Adjusted_R_squared = Adjusted_R_squared,
      RSS = RSS,
      rank = fit$rank
    )
  )
}

############################################################
# 11. COVARIATE-BASED ORDERING
############################################################

# The revised manuscript requires a permutation determined
# solely by the covariates.
#
# Here, a deterministic nearest-neighbour path is used
# on the standardized four-dimensional covariate space.
#
# Starting point:
# lexicographically smallest covariate observation.
#
# At each subsequent step:
# select the nearest unvisited observation.
#
# This ordering does not use Y or the regression errors.

covariate_ordering <- function(Z) {

  Zmat <- as.matrix(Z)

  n <- nrow(Zmat)

  if (n < 2) {
    stop("At least two observations are required.")
  }

  ##########################################################
  # Pairwise Euclidean distances
  ##########################################################

  distance_matrix <- as.matrix(
    dist(Zmat)
  )

  ##########################################################
  # Deterministic starting observation
  ##########################################################

  start <- do.call(
    order,
    as.list(
      as.data.frame(Zmat)
    )
  )[1]

  ordering <- integer(n)

  visited <- rep(FALSE, n)

  ordering[1] <- start

  visited[start] <- TRUE

  ##########################################################
  # Greedy nearest-neighbour ordering
  ##########################################################

  current <- start

  for (i in 2:n) {

    remaining <- which(!visited)

    distances <- distance_matrix[
      current,
      remaining
    ]

    next_observation <- remaining[
      which.min(distances)
    ]

    ordering[i] <- next_observation

    visited[next_observation] <- TRUE

    current <- next_observation
  }

  ##########################################################
  # Ordering diagnostic
  ##########################################################

  ordered_Z <- Zmat[
    ordering,
    ,
    drop = FALSE
  ]

  successive_distances <- sqrt(
    rowSums(
      (
        ordered_Z[-1, , drop = FALSE] -
          ordered_Z[-n, , drop = FALSE]
      )^2
    )
  )

  max_gap <- max(successive_distances)

  mean_gap <- mean(successive_distances)

  return(
    list(
      order = ordering,
      max_gap = max_gap,
      mean_gap = mean_gap,
      successive_distances = successive_distances
    )
  )
}

############################################################
# 12. FORWARD DIFFERENCE
############################################################

# Delta^d Y_(i) =
#
# sum_{k=0}^d (-1)^(d-k) choose(d,k) Y_(i+k)
#
# The input Y must already be ordered according
# to the covariate-based permutation.

forward_difference <- function(Y, d) {

  n <- length(Y)

  if (length(d) != 1 ||
      d < 1 ||
      d != floor(d)) {
    stop("d must be a positive integer.")
  }

  if (n <= d) {
    stop("d is too large for the sample size.")
  }

  N <- n - d

  W <- numeric(N)

  for (i in seq_len(N)) {

    value <- 0

    for (k in 0:d) {

      value <- value +
        (-1)^(d - k) *
        choose(d, k) *
        Y[i + k]
    }

    W[i] <- value
  }

  return(W)
}

############################################################
# 13. ALIGN U AND W
############################################################

# W_(i) uses Y_(i),...,Y_(i+d).
#
# Therefore, the corresponding polynomial
# approximation is U_(i), i = 1,...,n-d.

align_U_W <- function(U, W, d) {

  N <- length(W)

  if (length(U) != N + d) {
    stop("Incompatible lengths of U and W.")
  }

  return(
    list(
      U = U[seq_len(N)],
      W = W
    )
  )
}

############################################################
# 14. CORRECT CVM INDEPENDENCE STATISTIC
############################################################

# Computes:
#
# T_(N,r,d) =
# N * integral [
# F_N(u,w) - F_N,U(u) F_N,W(w)
# ]^2 dF_N(u,w)
#
# Equivalent:
#
# T = sum_i [
# F_N(U_i,W_i) - F_N,U(U_i)F_N,W(W_i)
# ]^2
#
# The joint empirical CDF counts BOTH conditions:
#
# U_j <= U_i AND W_j <= W_i
#
# A tie-aware Fenwick-tree calculation is used
# to avoid the incorrect marginal-only calculation.

cvm_independence_statistic <- function(U, W) {

  if (length(U) != length(W)) {
    stop("U and W must have the same length.")
  }

  if (any(!is.finite(U)) || any(!is.finite(W))) {
    stop("U and W must contain finite values.")
  }

  N <- length(U)

  if (N < 2) {
    stop("At least two observations are required.")
  }

  ##########################################################
  # Marginal empirical CDFs
  ##########################################################

  F_U <- rank(
    U,
    ties.method = "max"
  ) / N

  F_W <- rank(
    W,
    ties.method = "max"
  ) / N

  ##########################################################
  # Coordinate compression for W
  ##########################################################

  W_values <- sort(
    unique(W)
  )

  W_rank <- match(
    W,
    W_values
  )

  M <- length(W_values)

  ##########################################################
  # Fenwick tree
  ##########################################################

  tree <- numeric(M)

  fenwick_update <- function(index) {

    while (index <= M) {

      tree[index] <<- tree[index] + 1

      index <- index +
        bitwAnd(index, -index)
    }
  }

  fenwick_query <- function(index) {

    total <- 0

    while (index > 0) {

      total <- total + tree[index]

      index <- index -
        bitwAnd(index, -index)
    }

    return(total)
  }

  ##########################################################
  # Joint empirical CDF
  ##########################################################

  F_joint <- numeric(N)

  U_values <- sort(
    unique(U)
  )

  for (u_value in U_values) {

    current_indices <- which(
      U == u_value
    )

    ########################################################
    # Insert all observations with U <= current U
    #
    # All tied U observations are inserted before querying,
    # ensuring that the condition U_j <= U_i is respected.
    ########################################################

    for (i in current_indices) {

      fenwick_update(
        W_rank[i]
      )
    }

    ########################################################
    # Query the number of observations satisfying
    # U_j <= U_i and W_j <= W_i
    ########################################################

    for (i in current_indices) {

      F_joint[i] <- fenwick_query(
        W_rank[i]
      ) / N
    }
  }

  ##########################################################
  # CvM statistic
  ##########################################################

  Tstat <- sum(
    (
      F_joint -
        F_U * F_W
    )^2
  )

  ##########################################################
  # Theoretical upper bound
  ##########################################################

  upper_bound <- N / 16

  if (Tstat > upper_bound + 1e-10) {

    stop(
      paste(
        "The CvM statistic exceeds its theoretical upper bound.",
        "Observed =", Tstat,
        "Upper bound =", upper_bound
      )
    )
  }

  return(
    list(
      statistic = Tstat,
      upper_bound = upper_bound,
      F_U = F_U,
      F_W = F_W,
      F_joint = F_joint
    )
  )
}

############################################################
# 15. VERIFY THE CVM IMPLEMENTATION
############################################################

set.seed(123)

test_U <- rnorm(100)

test_W <- rnorm(100)

test_stat <- cvm_independence_statistic(
  test_U,
  test_W
)

cat("\n============================================\n")
cat("CV M STATISTIC IMPLEMENTATION CHECK\n")
cat("============================================\n")

cat(
  "Test statistic =",
  test_stat$statistic,
  "\n"
)

cat(
  "Theoretical upper bound =",
  test_stat$upper_bound,
  "\n"
)

############################################################
# 16. NULL RESIDUAL BOOTSTRAP
############################################################

# Revised manuscript, Section 9.5:
#
# 1. Fit the regression model under H0.
# 2. Obtain and centre residuals.
# 3. Generate independent bootstrap errors.
# 4. Construct Y* = m_hat_0(Z) + epsilon*.
# 5. Repeat the polynomial fitting procedure.
# 6. Apply the same covariate ordering.
# 7. Recalculate finite differences.
# 8. Recalculate the CvM statistic.
#
# The same observed covariates are retained.
# The ordering is determined only by these covariates.
#
# Independent marginal resampling of U and W is NOT used.

bootstrap_cvm_test <- function(
    Y,
    Z,
    r,
    d,
    ordering,
    B = 2000,
    alpha = 0.05,
    seed = 20260906
) {

  set.seed(seed)

  n <- length(Y)

  N <- n - d

  ##########################################################
  # Original polynomial approximation
  ##########################################################

  original_fit <- fit_polynomial_model(
    Y = Y,
    Z = Z,
    r = r
  )

  Xmat <- original_fit$Xmat

  mu_hat <- original_fit$U

  residuals <- original_fit$residuals

  ##########################################################
  # Centre residuals
  ##########################################################

  residuals_centered <- residuals -
    mean(residuals)

  ##########################################################
  # Ordered observed response and polynomial approximation
  ##########################################################

  Y_ordered <- Y[ordering]

  U_ordered <- mu_hat[ordering]

  W_observed <- forward_difference(
    Y_ordered,
    d
  )

  aligned <- align_U_W(
    U = U_ordered,
    W = W_observed,
    d = d
  )

  U_observed <- aligned$U

  W_observed <- aligned$W

  ##########################################################
  # Observed statistic
  ##########################################################

  observed_result <- cvm_independence_statistic(
    U_observed,
    W_observed
  )

  observed_statistic <- observed_result$statistic

  ##########################################################
  # Bootstrap statistics
  ##########################################################

  bootstrap_statistics <- numeric(B)

  for (b in seq_len(B)) {

    ########################################################
    # Step 1: Generate independent bootstrap errors
    ########################################################

    epsilon_star <- sample(
      residuals_centered,
      size = n,
      replace = TRUE
    )

    ########################################################
    # Step 2: Generate bootstrap response under H0
    ########################################################

    Y_star <- mu_hat + epsilon_star

    ########################################################
    # Step 3: Re-estimate polynomial approximation
    ########################################################

    fit_star <- lm.fit(
      x = Xmat,
      y = Y_star
    )

    if (fit_star$rank < ncol(Xmat)) {
      stop("Rank deficiency in a bootstrap replication.")
    }

    U_star <- as.numeric(
      fit_star$fitted.values
    )

    ########################################################
    # Step 4: Apply the same covariate-based ordering
    ########################################################

    Y_star_ordered <- Y_star[ordering]

    U_star_ordered <- U_star[ordering]

    ########################################################
    # Step 5: Recalculate finite differences
    ########################################################

    W_star <- forward_difference(
      Y_star_ordered,
      d
    )

    ########################################################
    # Step 6: Align U* and W*
    ########################################################

    aligned_star <- align_U_W(
      U = U_star_ordered,
      W = W_star,
      d = d
    )

    ########################################################
    # Step 7: Bootstrap CvM statistic
    ########################################################

    bootstrap_result <- cvm_independence_statistic(
      aligned_star$U,
      aligned_star$W
    )

    bootstrap_statistics[b] <-
      bootstrap_result$statistic

    if (b %% 250 == 0) {

      cat(
        "Bootstrap iteration:",
        b,
        "/",
        B,
        "\n"
      )
    }
  }

  ##########################################################
  # Bootstrap critical value
  ##########################################################

  critical_value <- quantile(
    bootstrap_statistics,
    probs = 1 - alpha,
    names = FALSE
  )

  ##########################################################
  # Bootstrap p-value
  ##########################################################

  p_value <- (
    1 +
      sum(
        bootstrap_statistics >= observed_statistic
      )
  ) / (B + 1)

  ##########################################################
  # Monte Carlo standard error
  ##########################################################

  MCSE <- sqrt(
    p_value *
      (1 - p_value) /
      (B + 1)
  )

  ##########################################################
  # Decision
  ##########################################################

  decision <- ifelse(
    p_value < alpha,
    "Reject H0",
    "Do not reject H0"
  )

  ##########################################################
  # Return
  ##########################################################

  return(
    list(
      statistic = observed_statistic,
      upper_bound = N / 16,
      critical_value = critical_value,
      p_value = p_value,
      MCSE = MCSE,
      decision = decision,
      bootstrap_statistics = bootstrap_statistics,
      polynomial_fit = original_fit
    )
  )
}

############################################################
# 17. MAIN REAL-DATA SETTINGS
############################################################

r_values <- c(
  1,
  2,
  3
)

d_values <- c(
  1,
  2,
  3
)

B <- 2000

alpha <- 0.05

############################################################
# 18. COVARIATE-BASED ORDERING
############################################################

ordering_result <- covariate_ordering(
  Z.std
)

ordering <- ordering_result$order

cat("\n============================================\n")
cat("COVARIATE-BASED ORDERING DIAGNOSTICS\n")
cat("============================================\n")

cat(
  "Maximum successive covariate distance =",
  ordering_result$max_gap,
  "\n"
)

cat(
  "Mean successive covariate distance =",
  ordering_result$mean_gap,
  "\n"
)

############################################################
# 19. STORAGE
############################################################

results <- list()

counter <- 1

############################################################
# 20. MAIN ANALYSIS OVER r AND d
############################################################

for (r in r_values) {

  cat("\n\n############################################\n")
  cat("POLYNOMIAL DEGREE r =", r, "\n")
  cat("############################################\n")

  ##########################################################
  # Original polynomial fit
  ##########################################################

  polynomial_fit <- fit_polynomial_model(
    Y = Y,
    Z = Z.std,
    r = r
  )

  cat(
    "Basis dimension =",
    ncol(polynomial_fit$basis),
    "\n"
  )

  cat(
    "R-squared =",
    polynomial_fit$R_squared,
    "\n"
  )

  cat(
    "Adjusted R-squared =",
    polynomial_fit$Adjusted_R_squared,
    "\n"
  )

  ##########################################################
  # Loop over finite-difference orders
  ##########################################################

  for (d in d_values) {

    cat("\n--------------------------------------------\n")

    cat(
      "Running r =",
      r,
      ", d =",
      d,
      "\n"
    )

    cat("--------------------------------------------\n")

    ########################################################
    # Effective sample size
    ########################################################

    N <- length(Y) - d

    ########################################################
    # Bootstrap test
    ########################################################

    test <- bootstrap_cvm_test(
      Y = Y,
      Z = Z.std,
      r = r,
      d = d,
      ordering = ordering,
      B = B,
      alpha = alpha,
      seed = 20260906 + 100 * r + d
    )

    ########################################################
    # Save results
    ########################################################

    results[[counter]] <- data.frame(

      Original_Sample_Size = length(Y),

      Effective_Sample_Size = N,

      r = r,

      d = d,

      Basis_Dimension =
        ncol(polynomial_fit$basis),

      R_squared =
        polynomial_fit$R_squared,

      Adjusted_R_squared =
        polynomial_fit$Adjusted_R_squared,

      Maximum_Covariate_Gap =
        ordering_result$max_gap,

      Test_Statistic =
        test$statistic,

      Theoretical_Upper_Bound =
        test$upper_bound,

      Bootstrap_Critical_Value =
        test$critical_value,

      Bootstrap_P_Value =
        test$p_value,

      MCSE =
        test$MCSE,

      Decision =
        test$decision
    )

    counter <- counter + 1

    ########################################################
    # Print result
    ########################################################

    cat(
      "\nObserved statistic =",
      test$statistic,
      "\n"
    )

    cat(
      "Theoretical upper bound =",
      test$upper_bound,
      "\n"
    )

    cat(
      "Bootstrap critical value =",
      test$critical_value,
      "\n"
    )

    cat(
      "Bootstrap p-value =",
      test$p_value,
      "\n"
    )

    cat(
      "MCSE =",
      test$MCSE,
      "\n"
    )

    cat(
      "Decision =",
      test$decision,
      "\n"
    )
  }
}

############################################################
# 21. COMBINE RESULTS
############################################################

results <- do.call(
  rbind,
  results
)

rownames(results) <- NULL

cat("\n============================================\n")
cat("FINAL REAL-DATA RESULTS\n")
cat("============================================\n")

print(results)

############################################################
# 22. SAVE COMPLETE RESULTS
############################################################

write.csv(
  results,
  "RealData_CVM_Test_Results_Revised.csv",
  row.names = FALSE
)

############################################################
# 23. PRIMARY ANALYSIS: r = 2, d = 2
############################################################

primary_result <- results[
  results$r == 2 &
    results$d == 2,
  ,
  drop = FALSE
]

cat("\n============================================\n")
cat("PRIMARY ANALYSIS: r = 2, d = 2\n")
cat("============================================\n")

print(primary_result)

write.csv(
  primary_result,
  "RealData_Primary_r2_d2_Revised.csv",
  row.names = FALSE
)

############################################################
# 24. SENSITIVITY TO DIFFERENCE ORDER
############################################################

sensitivity_d <- results[
  results$r == 2,
  c(
    "Original_Sample_Size",
    "Effective_Sample_Size",
    "r",
    "d",
    "Test_Statistic",
    "Theoretical_Upper_Bound",
    "Bootstrap_Critical_Value",
    "Bootstrap_P_Value",
    "MCSE",
    "Decision"
  ),
  drop = FALSE
]

cat("\n============================================\n")
cat("SENSITIVITY TO d FOR r = 2\n")
cat("============================================\n")

print(sensitivity_d)

write.csv(
  sensitivity_d,
  "RealData_Sensitivity_d_Revised.csv",
  row.names = FALSE
)

############################################################
# 25. SENSITIVITY TO POLYNOMIAL DEGREE
############################################################

sensitivity_r <- results[
  results$d == 2,
  c(
    "Original_Sample_Size",
    "Effective_Sample_Size",
    "r",
    "Basis_Dimension",
    "R_squared",
    "Adjusted_R_squared",
    "Test_Statistic",
    "Theoretical_Upper_Bound",
    "Bootstrap_Critical_Value",
    "Bootstrap_P_Value",
    "MCSE",
    "Decision"
  ),
  drop = FALSE
]

cat("\n============================================\n")
cat("SENSITIVITY TO r FOR d = 2\n")
cat("============================================\n")

print(sensitivity_r)

write.csv(
  sensitivity_r,
  "RealData_Sensitivity_r_Revised.csv",
  row.names = FALSE
)

############################################################
# 26. LATEX-FRIENDLY RESULTS
############################################################

latex_results <- results

numeric_columns <- c(
  "R_squared",
  "Adjusted_R_squared",
  "Maximum_Covariate_Gap",
  "Test_Statistic",
  "Theoretical_Upper_Bound",
  "Bootstrap_Critical_Value",
  "MCSE"
)

for (v in numeric_columns) {

  latex_results[[v]] <- sprintf(
    "%.4f",
    results[[v]]
  )
}

latex_results$Bootstrap_P_Value <- ifelse(
  results$Bootstrap_P_Value < 0.001,
  "<0.001",
  sprintf(
    "%.4f",
    results$Bootstrap_P_Value
  )
)

cat("\n============================================\n")
cat("LATEX-FRIENDLY RESULTS\n")
cat("============================================\n")

print(latex_results)

write.csv(
  latex_results,
  "RealData_LaTeX_Table_Results_Revised.csv",
  row.names = FALSE
)

############################################################
# 27. MODEL FIT TABLE
############################################################

model_fit_table <- unique(
  results[
    ,
    c(
      "r",
      "Basis_Dimension",
      "R_squared",
      "Adjusted_R_squared"
    ),
    drop = FALSE
  ]
)

model_fit_table <- model_fit_table[
  order(model_fit_table$r),
  ,
  drop = FALSE
]

cat("\n============================================\n")
cat("MODEL FIT TABLE\n")
cat("============================================\n")

print(model_fit_table)

write.csv(
  model_fit_table,
  "RealData_Model_Fit_Table_Revised.csv",
  row.names = FALSE
)

############################################################
# 28. ORDERING DIAGNOSTICS
############################################################

ordering_diagnostics <- data.frame(
  Original_Sample_Size = length(Y),
  Maximum_Successive_Distance =
    ordering_result$max_gap,
  Mean_Successive_Distance =
    ordering_result$mean_gap
)

cat("\n============================================\n")
cat("ORDERING DIAGNOSTICS\n")
cat("============================================\n")

print(ordering_diagnostics)

write.csv(
  ordering_diagnostics,
  "RealData_Ordering_Diagnostics.csv",
  row.names = FALSE
)

############################################################
# 29. FINAL THEORETICAL BOUND CHECK
############################################################

bound_check <- results[
  ,
  c(
    "Effective_Sample_Size",
    "r",
    "d",
    "Test_Statistic",
    "Theoretical_Upper_Bound"
  ),
  drop = FALSE
]

bound_check$Bound_Satisfied <-
  bound_check$Test_Statistic <=
  bound_check$Theoretical_Upper_Bound + 1e-10

cat("\n============================================\n")
cat("THEORETICAL UPPER-BOUND VERIFICATION\n")
cat("============================================\n")

print(bound_check)

if (!all(bound_check$Bound_Satisfied)) {
  stop("At least one statistic violates the theoretical bound.")
}

############################################################
# 30. FINAL MESSAGE
############################################################

cat("\n============================================\n")
cat("REVISED REAL-DATA ANALYSIS COMPLETED\n")
cat("============================================\n")

cat("\nFiles saved:\n")

cat("1. RealData_CVM_Test_Results_Revised.csv\n")
cat("2. RealData_Primary_r2_d2_Revised.csv\n")
cat("3. RealData_Sensitivity_d_Revised.csv\n")
cat("4. RealData_Sensitivity_r_Revised.csv\n")
cat("5. RealData_LaTeX_Table_Results_Revised.csv\n")
cat("6. RealData_Model_Fit_Table_Revised.csv\n")
cat("7. RealData_Ordering_Diagnostics.csv\n")

cat("\nAll calculated statistics satisfy T <= N/16.\n")

######################## END ###############################
