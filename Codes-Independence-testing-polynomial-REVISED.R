
#####################################################################
## Polynomial Approximation-Based CvM Test of Covariate-Error
## Independence: Revised Monte Carlo Simulation
##
## Scalar covariate version
## Independent training and testing samples
## Covariate-based ordering before finite differencing
## Null parametric bootstrap preserving overlapping differences
#####################################################################

rm(list = ls())

set.seed(12345)

#####################################################################
## 1. SIMULATION SETTINGS
#####################################################################

n_values <- c(100, 200, 300, 500)

r_values <- 1:10

d_values <- 1:4

theta_values <- c(0.5, 1, 1.5, 2)

alpha <- 0.05

R <- 1000       # Monte Carlo replications
B <- 500        # Bootstrap replications

#####################################################################
## 2. DATA-GENERATING MECHANISM
#####################################################################

## Regression function:
##
## m(z) = sin(2*pi*z)
##
## Under H0:
## epsilon is independent of Z.
##
## Under H1:
## epsilon = exp(theta/sqrt(n) * Z) * eta,
## where eta ~ N(0,1).
##
## Thus, the alternative introduces a local covariate-dependent
## error variance.
##
## Training and testing samples are generated independently.

regression_function <- function(z) {
  sin(2 * pi * z)
}


generate_data <- function(n, theta = 0) {
  
  Z <- runif(n, min = -1, max = 1)
  
  eta <- rnorm(n)
  
  ## Local heteroscedastic alternative
  epsilon <- exp(theta / sqrt(n) * Z) * eta
  
  Y <- regression_function(Z) + epsilon
  
  data.frame(
    Z = Z,
    Y = Y,
    epsilon = epsilon
  )
}


#####################################################################
## 3. POLYNOMIAL REGRESSION APPROXIMATION
#####################################################################

## An orthogonal polynomial basis is used to improve numerical
## stability relative to raw monomials.
##
## The polynomial coefficients are estimated using an independent
## training sample.
##
## The fitted regression function is evaluated on the testing
## covariates. Testing responses are not used in this fit.

fit_polynomial <- function(train_data, test_Z, r) {
  
  z_train <- train_data$Z
  y_train <- train_data$Y
  
  if (r >= length(z_train)) {
    stop("Polynomial degree must be smaller than training sample size.")
  }
  
  ## Orthogonal polynomial basis constructed from training data
  poly_object <- poly(
    z_train,
    degree = r
  )
  
  ## Training design matrix
  P_train <- cbind(
    Intercept = 1,
    as.matrix(poly_object)
  )
  
  ## Least-squares estimation
  fit <- lm.fit(
    x = P_train,
    y = y_train
  )
  
  beta_hat <- fit$coefficients
  
  if (anyNA(beta_hat) || any(!is.finite(beta_hat))) {
    stop("Polynomial regression produced non-finite coefficients.")
  }
  
  ## Evaluate the same polynomial basis on testing covariates
  P_test <- cbind(
    Intercept = 1,
    as.matrix(
      predict(
        poly_object,
        newdata = test_Z
      )
    )
  )
  
  U_hat <- as.vector(
    P_test %*% beta_hat
  )
  
  list(
    fitted = U_hat,
    coefficients = beta_hat,
    polynomial_object = poly_object
  )
}


#####################################################################
## 4. COVARIATE-BASED ORDERING
#####################################################################

## For the scalar-covariate design, observations are ordered
## increasingly according to Z.
##
## This ordering is independent of the responses and fitted values.

order_by_covariate <- function(data) {
  
  ord <- order(data$Z)
  
  data[ord, , drop = FALSE]
}


#####################################################################
## 5. FINITE-DIFFERENCE CONSTRUCTION
#####################################################################

## The d-th forward difference is calculated after ordering
## observations by their covariates.
##
## Delta^d Y_i uses Y_i,...,Y_(i+d).
##
## Therefore, the associated fitted value is U_i, not U_(i+d).

forward_difference <- function(Y, d) {
  
  if (d < 1 || d >= length(Y)) {
    stop("Difference order must be between 1 and n-1.")
  }
  
  W <- Y
  
  for (j in seq_len(d)) {
    W <- diff(W)
  }
  
  as.vector(W)
}


construct_UW <- function(U, Y, d) {
  
  W <- forward_difference(
    Y = Y,
    d = d
  )
  
  n_difference <- length(W)
  
  ## Associate each forward difference with its initial covariate
  U_aligned <- U[seq_len(n_difference)]
  
  list(
    U = U_aligned,
    W = W
  )
}


#####################################################################
## 6. EMPIRICAL CRAMER-VON MISES INDEPENDENCE STATISTIC
#####################################################################

## T = (1/N) sum_i G_i^2
##
## G_i = sqrt(N) { F_N(U_i,W_i) - F_N,U(U_i) F_N,W(W_i) }
##
## The statistic is computed using the empirical joint and
## marginal distribution functions.

cvm_statistic <- function(U, W) {
  
  N <- length(U)
  
  if (length(W) != N) {
    stop("U and W must have the same length.")
  }
  
  if (N < 2) {
    stop("Insufficient observations for the CvM statistic.")
  }
  
  ## Number of observations not exceeding each observed value
  rank_U <- rank(
    U,
    ties.method = "max"
  )
  
  rank_W <- rank(
    W,
    ties.method = "max"
  )
  
  F_U <- rank_U / N
  F_W <- rank_W / N
  
  ## Joint empirical distribution evaluated at observed pairs
  ## Row i counts observations j satisfying:
  ## U_j <= U_i and W_j <= W_i.
  
  joint_U <- outer(
    U,
    U,
    FUN = function(x, y) y <= x
  )
  
  joint_W <- outer(
    W,
    W,
    FUN = function(x, y) y <= x
  )
  
  F_joint <- rowSums(
    joint_U & joint_W
  ) / N
  
  G <- sqrt(N) * (
    F_joint - F_U * F_W
  )
  
  mean(G^2)
}


#####################################################################
## 7. NULL BOOTSTRAP CRITICAL VALUE
#####################################################################

## The null bootstrap is generated conditionally on:
## (i) the independent training-sample polynomial fit;
## (ii) the testing covariates and their ordering.
##
## Under H0, errors are iid N(0,1), as specified in the DGM.
##
## Crucially, the bootstrap:
## 1. Generates a new error sequence;
## 2. Constructs a bootstrap response;
## 3. Repeats the finite differencing;
## 4. Recomputes the CvM statistic.
##
## Hence, the dependence induced by overlapping differences
## is retained.

bootstrap_critical_value <- function(
    U_ordered,
    mhat_ordered,
    d,
    alpha = 0.05,
    B = 500
) {
  
  n_test <- length(mhat_ordered)
  
  T_boot <- numeric(B)
  
  for (b in seq_len(B)) {
    
    ## Independent errors under H0
    epsilon_star <- rnorm(
      n_test,
      mean = 0,
      sd = 1
    )
    
    ## Bootstrap response under the null
    Y_star <- mhat_ordered + epsilon_star
    
    ## Repeat the finite-difference construction
    UW_star <- construct_UW(
      U = U_ordered,
      Y = Y_star,
      d = d
    )
    
    ## Bootstrap statistic
    T_boot[b] <- cvm_statistic(
      UW_star$U,
      UW_star$W
    )
  }
  
  as.numeric(
    quantile(
      T_boot,
      probs = 1 - alpha,
      names = FALSE,
      type = 8
    )
  )
}


#####################################################################
## 8. ONE MONTE CARLO REPLICATION
#####################################################################

one_replication <- function(
    n,
    r,
    d,
    theta = 0,
    alpha = 0.05,
    B = 500
) {
  
  ###################################################################
  ## 8.1 Independent training sample
  ###################################################################
  
  train_data <- generate_data(
    n = n,
    theta = theta
  )
  
  ###################################################################
  ## 8.2 Independent testing sample
  ###################################################################
  
  test_data <- generate_data(
    n = n,
    theta = theta
  )
  
  ###################################################################
  ## 8.3 Estimate polynomial regression function
  ###################################################################
  
  poly_fit <- fit_polynomial(
    train_data = train_data,
    test_Z = test_data$Z,
    r = r
  )
  
  U <- poly_fit$fitted
  
  ###################################################################
  ## 8.4 Order testing observations using Z only
  ###################################################################
  
  ord <- order(test_data$Z)
  
  Z_ordered <- test_data$Z[ord]
  
  Y_ordered <- test_data$Y[ord]
  
  U_ordered <- U[ord]
  
  ###################################################################
  ## 8.5 Observed statistic
  ###################################################################
  
  UW <- construct_UW(
    U = U_ordered,
    Y = Y_ordered,
    d = d
  )
  
  T_observed <- cvm_statistic(
    U = UW$U,
    W = UW$W
  )
  
  ###################################################################
  ## 8.6 Null bootstrap critical value
  ###################################################################
  
  critical_value <- bootstrap_critical_value(
    U_ordered = U_ordered,
    mhat_ordered = U_ordered,
    d = d,
    alpha = alpha,
    B = B
  )
  
  ###################################################################
  ## 8.7 Rejection indicator
  ###################################################################
  
  reject <- as.integer(
    T_observed > critical_value
  )
  
  c(
    statistic = T_observed,
    critical_value = critical_value,
    reject = reject
  )
}


#####################################################################
## 9. EMPIRICAL SIZE AND POWER ESTIMATION
#####################################################################

estimate_rejection_probability <- function(
    n,
    r,
    d,
    theta,
    R = 1000,
    B = 500,
    alpha = 0.05
) {
  
  rejection <- numeric(R)
  
  statistic <- numeric(R)
  
  critical_value <- numeric(R)
  
  for (rep in seq_len(R)) {
    
    result <- one_replication(
      n = n,
      r = r,
      d = d,
      theta = theta,
      alpha = alpha,
      B = B
    )
    
    statistic[rep] <- result["statistic"]
    
    critical_value[rep] <- result["critical_value"]
    
    rejection[rep] <- result["reject"]
  }
  
  rejection_probability <- mean(rejection)
  
  MCSE <- sqrt(
    rejection_probability *
      (1 - rejection_probability) / R
  )
  
  lower <- rejection_probability -
    qnorm(0.975) * MCSE
  
  upper <- rejection_probability +
    qnorm(0.975) * MCSE
  
  data.frame(
    n = n,
    r = r,
    d = d,
    theta = theta,
    alpha = alpha,
    R = R,
    B = B,
    rejection_probability = rejection_probability,
    MCSE = MCSE,
    lower_95 = max(0, lower),
    upper_95 = min(1, upper),
    mean_statistic = mean(statistic),
    mean_critical_value = mean(critical_value)
  )
}


#####################################################################
## 10. EMPIRICAL SIZE STUDY
#####################################################################

## Under H0, theta = 0.

cat("\n")
cat("############################################################\n")
cat("EMPIRICAL SIZE STUDY\n")
cat("############################################################\n")

size_results <- list()

counter <- 1

for (n in n_values) {
  
  for (r in r_values) {
    
    for (d in d_values) {
      
      cat(
        "Size:",
        "n =", n,
        "r =", r,
        "d =", d,
        "\n"
      )
      
      size_results[[counter]] <-
        estimate_rejection_probability(
          n = n,
          r = r,
          d = d,
          theta = 0,
          R = R,
          B = B,
          alpha = alpha
        )
      
      counter <- counter + 1
    }
  }
}

size_results <- do.call(
  rbind,
  size_results
)

rownames(size_results) <- NULL

print(size_results)

write.csv(
  size_results,
  file = "Revised_Empirical_Size.csv",
  row.names = FALSE
)


#####################################################################
## 11. EMPIRICAL SIZE DISTORTION
#####################################################################

size_results$size_distortion <-
  size_results$rejection_probability - alpha

size_results$absolute_size_distortion <-
  abs(size_results$size_distortion)

write.csv(
  size_results,
  file = "Revised_Empirical_Size_Distortion.csv",
  row.names = FALSE
)


#####################################################################
## 12. EMPIRICAL POWER STUDY
#####################################################################

cat("\n")
cat("############################################################\n")
cat("EMPIRICAL POWER STUDY\n")
cat("############################################################\n")

power_results <- list()

counter <- 1

for (theta in theta_values) {
  
  for (n in n_values) {
    
    for (r in r_values) {
      
      for (d in d_values) {
        
        cat(
          "Power:",
          "theta =", theta,
          "n =", n,
          "r =", r,
          "d =", d,
          "\n"
        )
        
        power_results[[counter]] <-
          estimate_rejection_probability(
            n = n,
            r = r,
            d = d,
            theta = theta,
            R = R,
            B = B,
            alpha = alpha
          )
        
        counter <- counter + 1
      }
    }
  }
}

power_results <- do.call(
  rbind,
  power_results
)

rownames(power_results) <- NULL

print(power_results)

write.csv(
  power_results,
  file = "Revised_Empirical_Power.csv",
  row.names = FALSE
)


#####################################################################
## 13. POWER TABLES FOR DIFFERENT ALTERNATIVES
#####################################################################

for (theta in theta_values) {
  
  cat("\n")
  cat("============================================================\n")
  cat("LOCAL ALTERNATIVE PARAMETER =", theta, "\n")
  cat("============================================================\n")
  
  temp <- power_results[
    power_results$theta == theta,
  ]
  
  print(temp)
}


#####################################################################
## 14. POWER TABLE FOR DIFFERENT POLYNOMIAL DEGREES
#####################################################################

## Select a difference order for presentation.

d_selected <- 1

for (theta in theta_values) {
  
  for (n in n_values) {
    
    temp <- power_results[
      power_results$theta == theta &
        power_results$n == n &
        power_results$d == d_selected,
    ]
    
    temp <- temp[
      order(temp$r),
    ]
    
    cat("\n")
    cat("============================================================\n")
    cat(
      "POWER TABLE:",
      "theta =", theta,
      "n =", n,
      "d =", d_selected,
      "\n"
    )
    cat("============================================================\n")
    
    print(
      temp[
        ,
        c(
          "r",
          "rejection_probability",
          "MCSE",
          "lower_95",
          "upper_95"
        )
      ]
    )
  }
}


#####################################################################
## 15. POWER MATRIX: POLYNOMIAL DEGREE BY SAMPLE SIZE
#####################################################################

theta_selected <- theta_values[2]

d_selected <- 1

power_matrix <- subset(
  power_results,
  theta == theta_selected &
    d == d_selected
)

power_table <- reshape(
  power_matrix[
    ,
    c("n", "r", "rejection_probability")
  ],
  idvar = "n",
  timevar = "r",
  direction = "wide"
)

names(power_table) <- sub(
  "rejection_probability.",
  "r=",
  names(power_table),
  fixed = TRUE
)

power_table <- power_table[
  order(power_table$n),
]

cat("\n")
cat("============================================================\n")
cat("POWER MATRIX\n")
cat("============================================================\n")

print(power_table)

write.csv(
  power_table,
  file = "Revised_Power_Table.csv",
  row.names = FALSE
)


#####################################################################
## 16. PLOT: EMPIRICAL POWER VERSUS POLYNOMIAL DEGREE
#####################################################################

## Plot for a selected sample size, difference order and
## local-alternative parameter.

n_selected <- 200

r_selected <- r_values

theta_selected <- theta_values[2]

d_selected <- 1

plot_data <- subset(
  power_results,
  n == n_selected &
    theta == theta_selected &
    d == d_selected
)

plot_data <- plot_data[
  order(plot_data$r),
]

plot(
  plot_data$r,
  plot_data$rejection_probability,
  type = "b",
  pch = 19,
  lwd = 2,
  ylim = c(0, 1),
  xlab = "Polynomial Degree (r)",
  ylab = "Empirical Power",
  main = paste(
    "Power versus Polynomial Degree",
    "\nn =", n_selected,
    ", theta =", theta_selected,
    ", d =", d_selected
  )
)

grid()

abline(
  h = alpha,
  lty = 2
)


#####################################################################
## 17. PLOT: EMPIRICAL POWER VERSUS SAMPLE SIZE
#####################################################################

r_selected <- 3

theta_selected <- theta_values[2]

d_selected <- 1

plot_data <- subset(
  power_results,
  r == r_selected &
    theta == theta_selected &
    d == d_selected
)

plot_data <- plot_data[
  order(plot_data$n),
]

plot(
  plot_data$n,
  plot_data$rejection_probability,
  type = "b",
  pch = 19,
  lwd = 2,
  ylim = c(0, 1),
  xlab = "Sample Size",
  ylab = "Empirical Power",
  main = paste(
    "Power versus Sample Size",
    "\nr =", r_selected,
    ", theta =", theta_selected,
    ", d =", d_selected
  )
)

grid()

abline(
  h = alpha,
  lty = 2
)


#####################################################################
## 18. MONTE CARLO SUMMARY
#####################################################################

cat("\n")
cat("############################################################\n")
cat("SIMULATION COMPLETED\n")
cat("############################################################\n")

cat(
  "Number of Monte Carlo replications:",
  R,
  "\n"
)

cat(
  "Number of bootstrap replications:",
  B,
  "\n"
)

cat(
  "Nominal significance level:",
  alpha,
  "\n"
)

cat(
  "Sample sizes:",
  n_values,
  "\n"
)

cat(
  "Polynomial degrees:",
  r_values,
  "\n"
)

cat(
  "Difference orders:",
  d_values,
  "\n"
)

cat(
  "Local alternative parameters:",
  theta_values,
  "\n"
)

cat("\nOutput files:\n")

cat("1. Revised_Empirical_Size.csv\n")
cat("2. Revised_Empirical_Size_Distortion.csv\n")
cat("3. Revised_Empirical_Power.csv\n")
cat("4. Revised_Power_Table.csv\n")


#####################################################################
## 19. PITMAN ARE
#####################################################################

## No numerical ARE is reported in this program.
##
## A valid Pitman ARE requires:
## (i) a clearly specified reference test;
## (ii) a common sequence of local alternatives;
## (iii) the corresponding asymptotic local-power functions
##      or noncentrality parameters;
## (iv) a mathematically justified efficiency comparison.
##
## The ratio of the variances of two finite-sample test
## statistics is not, by itself, Pitman asymptotic relative
## efficiency.
##
## Therefore, the manually specified Delta ratios and the
## previous variance-ratio calculation have been omitted.
#####################################################################
