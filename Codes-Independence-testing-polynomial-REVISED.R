
###############################################################
## Monte Carlo approximation of local asymptotic power
## Proposed Cramer-von Mises test
###############################################################

set.seed(123)

## Basic settings
alpha <- 0.05
B <- 20000
m <- 25

theta_values <- seq(0, 20, by = 1)

## Dependence parameter of the FGM alternative
rho <- 0.80

###############################################################
## 1. Numerical integration grid
###############################################################

u <- (1:m - 0.5) / m
w <- (1:m - 0.5) / m

## Under H0, U and W are independent Uniform(0,1)
## Hence, dG0(u,w) = du dw

## FGM copula departure from independence
## Psi(u,w) = F(u,w) - F_U(u) F_W(w)

Psi <- rho * outer(
  u * (1 - u),
  w * (1 - w)
)

###############################################################
## 2. Covariance structure of the limiting Gaussian process
###############################################################

## Brownian bridge covariance kernel
K <- outer(
  u, u,
  function(x, y) {
    pmin(x, y) - x * y
  }
)

## Eigenvalue decomposition
eig <- eigen(K, symmetric = TRUE)

## Numerical protection against small negative eigenvalues
lambda <- pmax(eig$values, 0)

## Square root of the covariance matrix
L <- eig$vectors %*% diag(sqrt(lambda))

###############################################################
## 3. Monte Carlo simulation of the limiting Gaussian process
###############################################################

T_values <- matrix(
  0,
  nrow = B,
  ncol = length(theta_values)
)

for (b in seq_len(B)) {
  
  ## Generate a matrix of independent standard normal variables
  E <- matrix(rnorm(m * m), nrow = m, ncol = m)
  
  ## Generate the limiting Gaussian process
  ## Cov{G(u,w),G(u',w')} = K(u,u') K(w,w')
  
  G <- L %*% E %*% t(L)
  
  ## Evaluate the limiting CvM statistic
  ## T_theta = integral (G + theta Psi)^2 dG0
  
  for (j in seq_along(theta_values)) {
    
    theta <- theta_values[j]
    
    T_values[b, j] <- mean(
      (G + theta * Psi)^2
    )
    
  }
}

###############################################################
## 4. Critical value under the null hypothesis
###############################################################

## theta = 0 corresponds to the null hypothesis
T_null <- T_values[, 1]

critical_value <- as.numeric(
  quantile(T_null, probs = 1 - alpha, type = 1)
)

###############################################################
## 5. Computation of local asymptotic powers
###############################################################

power_values <- numeric(length(theta_values))

for (j in seq_along(theta_values)) {
  
  power_values[j] <- mean(
    T_values[, j] > critical_value
  )
  
}

###############################################################
## 6. Monte Carlo standard errors
###############################################################

MCSE <- sqrt(
  power_values * (1 - power_values) / B
)

###############################################################
## 7. Numerical results
###############################################################

power_results <- data.frame(
  theta = theta_values,
  Power = power_values,
  MCSE = MCSE
)

print(power_results, digits = 4)

cat("\nNominal significance level:", alpha, "\n")
cat("Estimated critical value:", critical_value, "\n")
cat("Number of Monte Carlo replications:", B, "\n")
cat("Grid size:", m, "x", m, "\n")

###############################################################
## 8. Plot of the local asymptotic power function
###############################################################

plot(
  theta_values,
  power_values,
  type = "b",
  pch = 19,
  lwd = 2,
  ylim = c(0, 1),
  xlim = range(theta_values),
  xlab = expression(theta),
  ylab = "Estimated asymptotic power",
  main = "Local Asymptotic Power of the Proposed CvM Test"
)

abline(
  h = alpha,
  lty = 2,
  lwd = 1.5
)

grid()

###############################################################
## 9. Save numerical results
###############################################################

write.csv(
  power_results,
  file = "Local_Asymptotic_Power_Results.csv",
  row.names = FALSE
)

###############################################################
## 10. Pitman efficacy for different values of theta
###############################################################

## Theoretical efficacy:
## Delta_CVM(theta) = theta^2 * rho^2 / 900

Delta_CVM_theoretical <- theta_values^2 * rho^2 / 900

## Numerical efficacy using the same 25 x 25 midpoint grid
Delta_CVM_numerical <- theta_values^2 * mean(Psi^2)

## Absolute numerical approximation error
Absolute_Error <- abs(
  Delta_CVM_numerical - Delta_CVM_theoretical
)

###############################################################
## 11. Numerical results
###############################################################

pitman_results <- data.frame(
  theta = theta_values,
  Theoretical_Efficacy = Delta_CVM_theoretical,
  Numerical_Efficacy = Delta_CVM_numerical,
  Absolute_Error = Absolute_Error
)

cat("\nPitman efficacy for different values of theta:\n")
print(pitman_results, digits = 8, row.names = FALSE)

###############################################################
## 12. Plot of Pitman efficacy
###############################################################

plot(
  theta_values,
  Delta_CVM_numerical,
  type = "b",
  pch = 19,
  lwd = 2,
  ylim = range(
    c(Delta_CVM_theoretical, Delta_CVM_numerical)
  ),
  xlab = expression(theta),
  ylab = expression(Delta[CVM](theta)),
  main = "Pitman Efficacy of the Proposed CvM Test"
)

lines(
  theta_values,
  Delta_CVM_theoretical,
  type = "l",
  lty = 2,
  lwd = 2
)

legend(
  "topleft",
  legend = c(
    "Numerical efficacy",
    "Theoretical efficacy"
  ),
  lty = c(1, 2),
  pch = c(19, NA),
  lwd = 2,
  bty = "n"
)

grid()

###############################################################
## 13. Save numerical results
###############################################################

write.csv(
  pitman_results,
  file = "Pitman_Efficacy_Results.csv",
  row.names = FALSE
)
