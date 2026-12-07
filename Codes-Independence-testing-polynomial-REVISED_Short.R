
#####################################################################
## SAMPLE-SIZE-WISE SIMULATION FUNCTION
#####################################################################
#n_values <- c(100, 200, 300, 500)
r_values <- 1:10
alpha <- 0.05
d_values <- 1:4

theta_values <- c(0.5, 1, 1.5, 2)
R <- 1000       # Monte Carlo replications
B <- 500        # Bootstrap replications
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
regression_function <- function(z) {
  sin(2 * pi * z)
}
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
run_simulation_for_n <- function(n_current) {
  
  cat("\n")
  cat("############################################################\n")
  cat("SIMULATION FOR SAMPLE SIZE n =", n_current, "\n")
  cat("############################################################\n")
  
  ###################################################################
  ## A1. EMPIRICAL SIZE STUDY
  ###################################################################
  
  size_results <- list()
  counter <- 1
  
  for (r in r_values) {
    
    for (d in d_values) {
      
      cat(
        "SIZE:",
        "n =", n_current,
        "r =", r,
        "d =", d,
        "\n"
      )
      
      size_results[[counter]] <-
        estimate_rejection_probability(
          n = n_current,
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
  
  size_results <- do.call(rbind, size_results)
  rownames(size_results) <- NULL
  
  size_results$size_distortion <-
    size_results$rejection_probability - alpha
  
  size_results$absolute_size_distortion <-
    abs(size_results$size_distortion)
  
  cat("\nEMPIRICAL SIZE RESULTS: n =", n_current, "\n")
  print(size_results)
  
  write.csv(
    size_results,
    paste0("Empirical_Size_n_", n_current, ".csv"),
    row.names = FALSE
  )
  
  ###################################################################
  ## A2. EMPIRICAL POWER STUDY
  ###################################################################
  
  power_results <- list()
  counter <- 1
  
  for (theta in theta_values) {
    
    for (r in r_values) {
      
      for (d in d_values) {
        
        cat(
          "POWER:",
          "n =", n_current,
          "theta =", theta,
          "r =", r,
          "d =", d,
          "\n"
        )
        
        power_results[[counter]] <-
          estimate_rejection_probability(
            n = n_current,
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
  
  power_results <- do.call(rbind, power_results)
  rownames(power_results) <- NULL
  
  cat("\nEMPIRICAL POWER RESULTS: n =", n_current, "\n")
  print(power_results)
  
  write.csv(
    power_results,
    paste0("Empirical_Power_n_", n_current, ".csv"),
    row.names = FALSE
  )
  
  ###################################################################
  ## A3. POWER TABLES FOR DIFFERENT ALTERNATIVES
  ###################################################################
  
  for (theta in theta_values) {
    
    cat("\n")
    cat("============================================================\n")
    cat("n =", n_current, "| LOCAL ALTERNATIVE =", theta, "\n")
    cat("============================================================\n")
    
    temp <- power_results[
      power_results$theta == theta,
    ]
    
    print(temp)
  }
  
  ###################################################################
  ## A4. POWER TABLE FOR DIFFERENT POLYNOMIAL DEGREES
  ###################################################################
  
  d_selected <- 1
  
  for (theta in theta_values) {
    
    temp <- power_results[
      power_results$theta == theta &
        power_results$d == d_selected,
    ]
    
    temp <- temp[order(temp$r), ]
    
    cat("\n")
    cat("============================================================\n")
    cat(
      "POWER BY POLYNOMIAL DEGREE:",
      "n =", n_current,
      "theta =", theta,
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
  
  ###################################################################
  ## A5. POWER MATRIX: POLYNOMIAL DEGREE BY ALTERNATIVE
  ###################################################################
  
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
      c("theta", "r", "rejection_probability")
    ],
    idvar = "theta",
    timevar = "r",
    direction = "wide"
  )
  
  names(power_table) <- sub(
    "rejection_probability.",
    "r=",
    names(power_table),
    fixed = TRUE
  )
  
  cat("\n")
  cat("============================================================\n")
  cat("POWER MATRIX: n =", n_current, "\n")
  cat("============================================================\n")
  
  print(power_table)
  
  write.csv(
    power_table,
    paste0("Power_Matrix_n_", n_current, ".csv"),
    row.names = FALSE
  )
  
  ###################################################################
  ## A6. PLOT: POWER VERSUS POLYNOMIAL DEGREE
  ###################################################################
  
  n_selected <- n_current
  theta_selected <- theta_values[2]
  d_selected <- 1
  
  plot_data <- subset(
    power_results,
    theta == theta_selected &
      d == d_selected
  )
  
  plot_data <- plot_data[order(plot_data$r), ]
  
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
      "\nn =", n_current,
      ", theta =", theta_selected,
      ", d =", d_selected
    )
  )
  
  grid()
  abline(h = alpha, lty = 2)
  
  ###################################################################
  ## A7. SAVE POWER VERSUS DEGREE PLOT
  ###################################################################
  
  png(
    paste0("Power_vs_Degree_n_", n_current, ".png"),
    width = 1000,
    height = 700
  )
  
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
      "\nn =", n_current,
      ", theta =", theta_selected,
      ", d =", d_selected
    )
  )
  
  grid()
  abline(h = alpha, lty = 2)
  dev.off()
  
  ###################################################################
  ## A8. MONTE CARLO SUMMARY
  ###################################################################
  
  cat("\n")
  cat("############################################################\n")
  cat("SIMULATION COMPLETED FOR n =", n_current, "\n")
  cat("############################################################\n")
  
  cat("Monte Carlo replications:", R, "\n")
  cat("Bootstrap replications:", B, "\n")
  cat("Significance level:", alpha, "\n")
  cat("Polynomial degrees:", r_values, "\n")
  cat("Difference orders:", d_values, "\n")
  cat("Alternative parameters:", theta_values, "\n")
  
  cat("\nOutput files generated for n =", n_current, "\n")
  
  cat(
    paste0("1. Empirical_Size_n_", n_current, ".csv\n"),
    paste0("2. Empirical_Power_n_", n_current, ".csv\n"),
    paste0("3. Power_Matrix_n_", n_current, ".csv\n"),
    paste0("4. Power_vs_Degree_n_", n_current, ".png\n")
  )
  
  invisible(
    list(
      size_results = size_results,
      power_results = power_results,
      power_table = power_table
    )
  )
}
#####################################################################
## SAMPLE-SIZE-WISE SIMULATION FUNCTION
#####################################################################

run_simulation_for_n <- function(n_current) {
  
  cat("\n")
  cat("############################################################\n")
  cat("SIMULATION FOR SAMPLE SIZE n =", n_current, "\n")
  cat("############################################################\n")
  
  ###################################################################
  ## A1. EMPIRICAL SIZE STUDY
  ###################################################################
  
  size_results <- list()
  counter <- 1
  
  for (r in r_values) {
    
    for (d in d_values) {
      
      cat(
        "SIZE:",
        "n =", n_current,
        "r =", r,
        "d =", d,
        "\n"
      )
      
      size_results[[counter]] <-
        estimate_rejection_probability(
          n = n_current,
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
  
  size_results <- do.call(rbind, size_results)
  rownames(size_results) <- NULL
  
  size_results$size_distortion <-
    size_results$rejection_probability - alpha
  
  size_results$absolute_size_distortion <-
    abs(size_results$size_distortion)
  
  cat("\nEMPIRICAL SIZE RESULTS: n =", n_current, "\n")
  print(size_results)
  
  write.csv(
    size_results,
    paste0("Empirical_Size_n_", n_current, ".csv"),
    row.names = FALSE
  )
  
  ###################################################################
  ## A2. EMPIRICAL POWER STUDY
  ###################################################################
  
  power_results <- list()
  counter <- 1
  
  for (theta in theta_values) {
    
    for (r in r_values) {
      
      for (d in d_values) {
        
        cat(
          "POWER:",
          "n =", n_current,
          "theta =", theta,
          "r =", r,
          "d =", d,
          "\n"
        )
        
        power_results[[counter]] <-
          estimate_rejection_probability(
            n = n_current,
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
  
  power_results <- do.call(rbind, power_results)
  rownames(power_results) <- NULL
  
  cat("\nEMPIRICAL POWER RESULTS: n =", n_current, "\n")
  print(power_results)
  
  write.csv(
    power_results,
    paste0("Empirical_Power_n_", n_current, ".csv"),
    row.names = FALSE
  )
  
  ###################################################################
  ## A3. POWER TABLES FOR DIFFERENT ALTERNATIVES
  ###################################################################
  
  for (theta in theta_values) {
    
    cat("\n")
    cat("============================================================\n")
    cat("n =", n_current, "| LOCAL ALTERNATIVE =", theta, "\n")
    cat("============================================================\n")
    
    temp <- power_results[
      power_results$theta == theta,
    ]
    
    print(temp)
  }
  
  ###################################################################
  ## A4. POWER TABLE FOR DIFFERENT POLYNOMIAL DEGREES
  ###################################################################
  
  d_selected <- 1
  
  for (theta in theta_values) {
    
    temp <- power_results[
      power_results$theta == theta &
        power_results$d == d_selected,
    ]
    
    temp <- temp[order(temp$r), ]
    
    cat("\n")
    cat("============================================================\n")
    cat(
      "POWER BY POLYNOMIAL DEGREE:",
      "n =", n_current,
      "theta =", theta,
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
  
  ###################################################################
  ## A5. POWER MATRIX: POLYNOMIAL DEGREE BY ALTERNATIVE
  ###################################################################
  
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
      c("theta", "r", "rejection_probability")
    ],
    idvar = "theta",
    timevar = "r",
    direction = "wide"
  )
  
  names(power_table) <- sub(
    "rejection_probability.",
    "r=",
    names(power_table),
    fixed = TRUE
  )
  
  cat("\n")
  cat("============================================================\n")
  cat("POWER MATRIX: n =", n_current, "\n")
  cat("============================================================\n")
  
  print(power_table)
  
  write.csv(
    power_table,
    paste0("Power_Matrix_n_", n_current, ".csv"),
    row.names = FALSE
  )
  
  ###################################################################
  ## A6. PLOT: POWER VERSUS POLYNOMIAL DEGREE
  ###################################################################
  
  n_selected <- n_current
  theta_selected <- theta_values[2]
  d_selected <- 1
  
  plot_data <- subset(
    power_results,
    theta == theta_selected &
      d == d_selected
  )
  
  plot_data <- plot_data[order(plot_data$r), ]
  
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
      "\nn =", n_current,
      ", theta =", theta_selected,
      ", d =", d_selected
    )
  )
  
  grid()
  abline(h = alpha, lty = 2)
  
  ###################################################################
  ## A7. SAVE POWER VERSUS DEGREE PLOT
  ###################################################################
  
  png(
    paste0("Power_vs_Degree_n_", n_current, ".png"),
    width = 1000,
    height = 700
  )
  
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
      "\nn =", n_current,
      ", theta =", theta_selected,
      ", d =", d_selected
    )
  )
  
  grid()
  abline(h = alpha, lty = 2)
  dev.off()
  
  ###################################################################
  ## A8. MONTE CARLO SUMMARY
  ###################################################################
  
  cat("\n")
  cat("############################################################\n")
  cat("SIMULATION COMPLETED FOR n =", n_current, "\n")
  cat("############################################################\n")
  
  cat("Monte Carlo replications:", R, "\n")
  cat("Bootstrap replications:", B, "\n")
  cat("Significance level:", alpha, "\n")
  cat("Polynomial degrees:", r_values, "\n")
  cat("Difference orders:", d_values, "\n")
  cat("Alternative parameters:", theta_values, "\n")
  
  cat("\nOutput files generated for n =", n_current, "\n")
  
  cat(
    paste0("1. Empirical_Size_n_", n_current, ".csv\n"),
    paste0("2. Empirical_Power_n_", n_current, ".csv\n"),
    paste0("3. Power_Matrix_n_", n_current, ".csv\n"),
    paste0("4. Power_vs_Degree_n_", n_current, ".png\n")
  )
  
  invisible(
    list(
      size_results = size_results,
      power_results = power_results,
      power_table = power_table
    )
  )
}

#####################################################################
## SAMPLE-SIZE-WISE SIMULATION FUNCTION
#####################################################################

run_simulation_for_n <- function(n_current) {
  
  cat("\n")
  cat("############################################################\n")
  cat("SIMULATION FOR SAMPLE SIZE n =", n_current, "\n")
  cat("############################################################\n")
  
  ###################################################################
  ## A1. EMPIRICAL SIZE STUDY
  ###################################################################
  
  size_results <- list()
  counter <- 1
  
  for (r in r_values) {
    
    for (d in d_values) {
      
      cat(
        "SIZE:",
        "n =", n_current,
        "r =", r,
        "d =", d,
        "\n"
      )
      
      size_results[[counter]] <-
        estimate_rejection_probability(
          n = n_current,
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
  
  size_results <- do.call(rbind, size_results)
  rownames(size_results) <- NULL
  
  size_results$size_distortion <-
    size_results$rejection_probability - alpha
  
  size_results$absolute_size_distortion <-
    abs(size_results$size_distortion)
  
  cat("\nEMPIRICAL SIZE RESULTS: n =", n_current, "\n")
  print(size_results)
  
  write.csv(
    size_results,
    paste0("Empirical_Size_n_", n_current, ".csv"),
    row.names = FALSE
  )
  
  ###################################################################
  ## A2. EMPIRICAL POWER STUDY
  ###################################################################
  
  power_results <- list()
  counter <- 1
  
  for (theta in theta_values) {
    
    for (r in r_values) {
      
      for (d in d_values) {
        
        cat(
          "POWER:",
          "n =", n_current,
          "theta =", theta,
          "r =", r,
          "d =", d,
          "\n"
        )
        
        power_results[[counter]] <-
          estimate_rejection_probability(
            n = n_current,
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
  
  power_results <- do.call(rbind, power_results)
  rownames(power_results) <- NULL
  
  cat("\nEMPIRICAL POWER RESULTS: n =", n_current, "\n")
  print(power_results)
  
  write.csv(
    power_results,
    paste0("Empirical_Power_n_", n_current, ".csv"),
    row.names = FALSE
  )
  
  ###################################################################
  ## A3. POWER TABLES FOR DIFFERENT ALTERNATIVES
  ###################################################################
  
  for (theta in theta_values) {
    
    cat("\n")
    cat("============================================================\n")
    cat("n =", n_current, "| LOCAL ALTERNATIVE =", theta, "\n")
    cat("============================================================\n")
    
    temp <- power_results[
      power_results$theta == theta,
    ]
    
    print(temp)
  }
  
  ###################################################################
  ## A4. POWER TABLE FOR DIFFERENT POLYNOMIAL DEGREES
  ###################################################################
  
  d_selected <- 1
  
  for (theta in theta_values) {
    
    temp <- power_results[
      power_results$theta == theta &
        power_results$d == d_selected,
    ]
    
    temp <- temp[order(temp$r), ]
    
    cat("\n")
    cat("============================================================\n")
    cat(
      "POWER BY POLYNOMIAL DEGREE:",
      "n =", n_current,
      "theta =", theta,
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
  
  ###################################################################
  ## A5. POWER MATRIX: POLYNOMIAL DEGREE BY ALTERNATIVE
  ###################################################################
  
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
      c("theta", "r", "rejection_probability")
    ],
    idvar = "theta",
    timevar = "r",
    direction = "wide"
  )
  
  names(power_table) <- sub(
    "rejection_probability.",
    "r=",
    names(power_table),
    fixed = TRUE
  )
  
  cat("\n")
  cat("============================================================\n")
  cat("POWER MATRIX: n =", n_current, "\n")
  cat("============================================================\n")
  
  print(power_table)
  
  write.csv(
    power_table,
    paste0("Power_Matrix_n_", n_current, ".csv"),
    row.names = FALSE
  )
  
  ###################################################################
  ## A6. PLOT: POWER VERSUS POLYNOMIAL DEGREE
  ###################################################################
  
  n_selected <- n_current
  theta_selected <- theta_values[2]
  d_selected <- 1
  
  plot_data <- subset(
    power_results,
    theta == theta_selected &
      d == d_selected
  )
  
  plot_data <- plot_data[order(plot_data$r), ]
  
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
      "\nn =", n_current,
      ", theta =", theta_selected,
      ", d =", d_selected
    )
  )
  
  grid()
  abline(h = alpha, lty = 2)
  
  ###################################################################
  ## A7. SAVE POWER VERSUS DEGREE PLOT
  ###################################################################
  
  png(
    paste0("Power_vs_Degree_n_", n_current, ".png"),
    width = 1000,
    height = 700
  )
  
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
      "\nn =", n_current,
      ", theta =", theta_selected,
      ", d =", d_selected
    )
  )
  
  grid()
  abline(h = alpha, lty = 2)
  dev.off()
  
  ###################################################################
  ## A8. MONTE CARLO SUMMARY
  ###################################################################
  
  cat("\n")
  cat("############################################################\n")
  cat("SIMULATION COMPLETED FOR n =", n_current, "\n")
  cat("############################################################\n")
  
  cat("Monte Carlo replications:", R, "\n")
  cat("Bootstrap replications:", B, "\n")
  cat("Significance level:", alpha, "\n")
  cat("Polynomial degrees:", r_values, "\n")
  cat("Difference orders:", d_values, "\n")
  cat("Alternative parameters:", theta_values, "\n")
  
  cat("\nOutput files generated for n =", n_current, "\n")
  
  cat(
    paste0("1. Empirical_Size_n_", n_current, ".csv\n"),
    paste0("2. Empirical_Power_n_", n_current, ".csv\n"),
    paste0("3. Power_Matrix_n_", n_current, ".csv\n"),
    paste0("4. Power_vs_Degree_n_", n_current, ".png\n")
  )
  
  invisible(
    list(
      size_results = size_results,
      power_results = power_results,
      power_table = power_table
    )
  )
}

run_simulation_for_n(100)
run_simulation_for_n(200)
run_simulation_for_n(300)
run_simulation_for_n(500)
