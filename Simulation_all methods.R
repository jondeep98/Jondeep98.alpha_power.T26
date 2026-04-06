 # Load libraries
library(GenSA)
library(pracma)

# PDF of APT distribution
dAPT <- function(x, alpha, theta) {
  if (x <= 0) return(0)
  if (alpha != 1) {
    term1 <- (log(alpha) / (alpha - 1)) * (theta / (1 + theta))
    term2 <- exp(-2 * theta * x) * ((1 + theta) * exp(theta * x) + 2 * theta * x - 1)
    term3 <- alpha ^ (1 - (1 + (theta * x / (1 + theta)) * exp(-theta * x)) * exp(-theta * x))
    return(term1 * term2 * term3)
  } else {
    return((theta / (1 + theta)) * exp(-2 * theta * x) *
             ((1 + theta) * exp(theta * x) + 2 * theta * x - 1))
  }
}

# CDF of APT distribution
pAPT <- function(x, alpha, theta) {
  if (x <= 0) return(0)
  if (alpha != 1) {
    term <- 1 - (1 + (theta * x / (1 + theta))) * exp(-theta * x)
    return(1 - alpha^(1 - term * exp(-theta * x)))
  } else {
    return(1 - (1 + theta * x / (1 + theta)) * exp(-2 * theta * x))
  }
}

# Proposal distribution: Exponential(1)
proposal <- function(x) {
  dexp(x, rate = 1)
}

# Metropolis-Hastings Sampler for APT
metrop_APT <- function(N, y0, alpha, theta) {
  sample <- numeric(N)
  sample[1] <- y0
  
  for (i in 2:N) {
    x.star <- rexp(1, rate = 1)   # candidate from proposal
    r <- (dAPT(x.star, alpha, theta) / dAPT(sample[i-1], alpha, theta)) *
         (proposal(sample[i-1]) / proposal(x.star))
    u <- runif(1)
    if (u < min(1, r)) {
      sample[i] <- x.star
    } else {
      sample[i] <- sample[i-1]
    }
  }
  return(sample)
}

### Estimation Methods ###

# 1. Maximum Likelihood Estimation (MLE)
MLE_objective <- function(par, data) {
  a <- par[1]; t <- par[2]
  if (a <= 0 || t <= 0) return(1e6)
  -sum(log(sapply(data, dAPT, alpha=a, theta=t) + 1e-12))
}

# 2. Maximum Product Spacing (MPS)
MPS_objective <- function(par, data) {
  a <- par[1]; t <- par[2]
  if (a <= 0 || t <= 0) return(1e6)
  
  sorted_data <- sort(data)
  n <- length(sorted_data)
  
  D <- numeric(n + 1)
  D[1] <- pAPT(sorted_data[1], a, t)
  for (i in 2:n) {
    D[i] <- pAPT(sorted_data[i], a, t) - pAPT(sorted_data[i-1], a, t)
  }
  D[n + 1] <- 1 - pAPT(sorted_data[n], a, t)
  
  D <- pmax(D, 1e-12)
  negative_log_MPS <- -sum(log(D)) / (n + 1)
  
  return(negative_log_MPS)
}

# 3. Ordinary Least Squares (OLS)
OLS_objective <- function(par, data) {
  a <- par[1]; t <- par[2]
  if (a <= 0 || t <= 0) return(1e6)
  
  n <- length(data)
  sorted_data <- sort(data)
  empirical_cdf <- (1:n) / n
  theoretical_cdf <- sapply(sorted_data, pAPT, alpha=a, theta=t)
  
  sum((empirical_cdf - theoretical_cdf)^2)
}

# 4. Weighted Least Squares (WLS)
WLS_objective <- function(par, data) {
  a <- par[1]; t <- par[2]
  if (a <= 0 || t <= 0) return(1e6)
  
  n <- length(data)
  sorted_data <- sort(data)
  empirical_cdf <- (1:n) / n
  theoretical_cdf <- sapply(sorted_data, pAPT, alpha=a, theta=t)
  
  # Weights: inverse of variance (using binomial variance)
  weights <- 1 / (empirical_cdf * (1 - empirical_cdf) + 0.01)  # small constant to avoid division by zero
  
  sum(weights * (empirical_cdf - theoretical_cdf)^2)
}

### Simulation study ###
g <- 100     # number of replications
n <- 100    # sample size

# Arrays to store estimates for each method
mle_estimates <- array(0, dim=c(g,2))
mps_estimates <- array(0, dim=c(g,2))
ols_estimates <- array(0, dim=c(g,2))
wls_estimates <- array(0, dim=c(g,2))

true.alpha <- 1.5
true.theta <- 2

# Optimization settings
lower <- c(0.1, 1)
upper <- c(2, 3)

for (j in 1:g) {
  cat("\n=== Replication", j, "===\n")
  
  # Step 1: Generate data
  sim_data <- metrop_APT(5*n, 0.5, true.alpha, true.theta)
  filtered_data <- sim_data[(n+1):(5*n)]
  
  # Step 2: Plot histogram
  hist(filtered_data, probability=TRUE, col="lightblue", breaks=30,
       main=paste("Replication", j, " (n=", n, ")", sep=""),
       xlab="Simulated values", ylab="Density")
  
  # Step 3: Estimate using all four methods
  
  # MLE
  mle_out <- GenSA(lower=lower, upper=upper, fn=MLE_objective, data=filtered_data,
                   control=list(threshold.stop=-Inf, verbose=FALSE))
  mle_estimates[j,] <- mle_out$par
  
  # MPS
  mps_out <- GenSA(lower=lower, upper=upper, fn=MPS_objective, data=filtered_data,
                   control=list(threshold.stop=-Inf, verbose=FALSE))
  mps_estimates[j,] <- mps_out$par
  
  # OLS
  ols_out <- GenSA(lower=lower, upper=upper, fn=OLS_objective, data=filtered_data,
                   control=list(threshold.stop=-Inf, verbose=FALSE))
  ols_estimates[j,] <- ols_out$par
  
  # WLS
  wls_out <- GenSA(lower=lower, upper=upper, fn=WLS_objective, data=filtered_data,
                   control=list(threshold.stop=-Inf, verbose=FALSE))
  wls_estimates[j,] <- wls_out$par
  
  # Print estimates for current replication
  cat("MLE:     alpha =", round(mle_out$par[1],4), "theta =", round(mle_out$par[2],4), "\n")
  cat("MPS:     alpha =", round(mps_out$par[1],4), "theta =", round(mps_out$par[2],4), "\n")
  cat("OLS:     alpha =", round(ols_out$par[1],4), "theta =", round(ols_out$par[2],4), "\n")
  cat("WLS:     alpha =", round(wls_out$par[1],4), "theta =", round(wls_out$par[2],4), "\n")
}

### Calculate Results for Each Method ###

calculate_metrics <- function(estimates, true_alpha, true_theta, method_name) {
  est.alpha <- estimates[,1]
  est.theta <- estimates[,2]
  
  bias.alpha <- mean(est.alpha) - true_alpha
  bias.theta <- mean(est.theta) - true_theta
  
  var.alpha <- var(est.alpha)
  var.theta <- var(est.theta)
  
  MSE.alpha <- var.alpha + bias.alpha^2
  MSE.theta <- var.theta + bias.theta^2
  
  cov_matrix <- cov(estimates)
  cor_matrix <- cor(estimates)
  
  return(list(
    method = method_name,
    bias_alpha = bias.alpha,
    bias_theta = bias.theta,
    mse_alpha = MSE.alpha,
    mse_theta = MSE.theta,
    var_alpha = var.alpha,
    var_theta = var.theta,
    covariance = cov_matrix,
    correlation = cor_matrix,
    mean_alpha = mean(est.alpha),
    mean_theta = mean(est.theta)
  ))
}

# Calculate metrics for all methods
mle_results <- calculate_metrics(mle_estimates, true.alpha, true.theta, "MLE")
mps_results <- calculate_metrics(mps_estimates, true.alpha, true.theta, "MPS")
ols_results <- calculate_metrics(ols_estimates, true.alpha, true.theta, "OLS")
wls_results <- calculate_metrics(wls_estimates, true.alpha, true.theta, "WLS")

### Display Results ###

cat("\n" + rep("=", 80) + "\n")
cat("SIMULATION RESULTS: COMPARISON OF FOUR ESTIMATION METHODS\n")
cat(rep("=", 80) + "\n\n")

cat("True parameters: alpha =", true.alpha, "theta =", true.theta, "\n")
cat("Number of replications: g =", g, "\n")
cat("Sample size: n =", n, "\n\n")

# Create results table
results_table <- data.frame(
  Method = c("MLE", "MPS", "OLS", "WLS"),
  Mean_Alpha = c(mle_results$mean_alpha, mps_results$mean_alpha, 
                 ols_results$mean_alpha, wls_results$mean_alpha),
  Mean_Theta = c(mle_results$mean_theta, mps_results$mean_theta, 
                 ols_results$mean_theta, wls_results$mean_theta),
  Bias_Alpha = c(mle_results$bias_alpha, mps_results$bias_alpha, 
                 ols_results$bias_alpha, wls_results$bias_alpha),
  Bias_Theta = c(mle_results$bias_theta, mps_results$bias_theta, 
                 ols_results$bias_theta, wls_results$bias_theta),
  MSE_Alpha = c(mle_results$mse_alpha, mps_results$mse_alpha, 
                ols_results$mse_alpha, wls_results$mse_alpha),
  MSE_Theta = c(mle_results$mse_theta, mps_results$mse_theta, 
                ols_results$mse_theta, wls_results$mse_theta)
)

# Print formatted results table
cat("COMPARISON TABLE:\n")
print(round(results_table, 4), row.names = FALSE)

cat("\nDETAILED RESULTS BY METHOD:\n")
cat(rep("-", 80), "\n")

all_results <- list(mle_results, mps_results, ols_results, wls_results)
for (result in all_results) {
  cat("\n", result$method, "METHOD:\n")
  cat("  Mean estimates: alpha =", round(result$mean_alpha, 4), 
      "theta =", round(result$mean_theta, 4), "\n")
  cat("  Bias: alpha =", round(result$bias_alpha, 4), 
      "theta =", round(result$bias_theta, 4), "\n")
  cat("  MSE:  alpha =", round(result$mse_alpha, 4), 
      "theta =", round(result$mse_theta, 4), "\n")
  cat("  Variance: alpha =", round(result$var_alpha, 4), 
      "theta =", round(result$var_theta, 4), "\n")
}

# Summary comparison
cat("\n" + rep("=", 80) + "\n")
cat("SUMMARY RANKING (Best to Worst by MSE):\n")
cat(rep("=", 80) + "\n")

# Rank methods by combined MSE
combined_mse <- sapply(list(mle_results, mps_results, ols_results, wls_results), 
                      function(x) mean(c(x$mse_alpha, x$mse_theta)))
methods_order <- order(combined_mse)
method_names <- c("MLE", "MPS", "OLS", "WLS")

cat("\nOverall Performance Ranking:\n")
for (i in 1:4) {
  rank <- methods_order[i]
  cat(i, ". ", method_names[rank], " (Combined MSE = ", round(combined_mse[rank], 4), ")\n", sep = "")
}