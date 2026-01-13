library(dplyr)
library(tidyr)
library(lme4)
library(geepack)
library(caret)
library(gee)
library(purrr)
library(rlang)
library(tidyr)
library(clubSandwich)



sim_data <- function(I=10, J=4, cpl=20, cpu=100, b0_s = 0.25, b0_e = 0.27,
                    alpha_v=0.1, delta_v=0.1,
                    pi_x1 = 0.3, var_x2 = 0.01,
                    theta0 = 2.0,            # baseline treatment effect
                    theta1 = 0.5,         # coefficient for sin(X1)
                    theta2 = 1.5,    # coefficient for logistic term
                    theta2_in1 = 1.5,  
                    theta2_in2 = 1.5,  
                    parm_N = 1,
                    seed = 42) {
  set.seed(seed)
  
  # 1. Create cluster-period grid and draw cluster sizes
  gp <- expand.grid(cluster = 1:I, period = 1:J)
  gp$N <- mapply(function(p) {
    # adjust bounds by period
    lower <- cpl + 5*p
    upper <- cpu + 10*p
    # if you want to enforce a floor at, say, 1:
    lower <- pmax(lower, 1L)
    # draw one integer in [lower, upper]
    sample(seq(lower, upper), 1)
  }, gp$period)
  EN <- (cpl+ cpu)/2
  
  # 2. Draw random effects
  alpha_i <- rnorm(I, 0, sqrt(alpha_v))
  gp$alpha <- alpha_i[gp$cluster]
  
  delta_ij <- rnorm(I*J,0,sqrt(delta_v))
  gp$delta <- delta_ij

  
  # 3. Time-trend coefficients
  beta0_j <- seq(b0_s, b0_e, length.out = J)
  gp$beta0 <- beta0_j[gp$period]
  gp$beta1 <- gp$period
  gp$beta2 <- gp$period / J
  
  # 4. Expand to individual-level data
  df <- gp[rep(seq_len(nrow(gp)), gp$N), ]
  df$ind <- ave(df$cluster, df$cluster, df$period, FUN = seq_along)
  
  # 5. Generate covariates
  df$x1 <- rbinom(nrow(df), 1, pi_x1)
  df$x2 <- rnorm(nrow(df),0,sqrt(var_x2))
  
  # 6. Treatment effect θ_{ijk}
  df$theta <- theta0 +
    theta1 * df$period/J* sin(pi*df$x1) +
    theta2*df$period^2/J *log(1+theta2_in1*df$x1 + theta2_in2*df$x2^2) + 
    parm_N * log(df$N) * df$N^2/EN^2
  
  # 8. Potential outcomes under control and treatment
  df$mu0 <- df$beta0 +
    df$beta1 * df$x1 +
    df$beta2 * (df$x2^2) +
    df$alpha + df$delta

    
  df$mu1 <- df$mu0 + df$theta
  
  
  df$y0 <- rbinom(nrow(df),1,1/(1+exp(-df$mu0)))
  df$y1 <- rbinom(nrow(df),1,1/(1+exp(-df$mu1)))
  
  # Randomize the order in which clusters receive treatment
  random_order <- sample(1:I)  # Shuffle cluster order
  
  # Create a treatment assignment vector
  switch_periods <- rep(2:J, length.out = I)  # Define when each cluster switches
  trt_start <- setNames(switch_periods[random_order], random_order)  # Assign switch points
  
  # Vectorized assignment of Zij (1 if j >= treatment_start[i])
  df <- df %>%
    mutate(trt = as.integer(period >= trt_start[cluster]))
  
  
  df$y <- df$y1*df$trt + df$y0 * (1-df$trt)
  
  df <- df[order(df$cluster, df$period, df$ind), ]
  df <- df %>%
    rename(
      i   = cluster,
      j   = period,
      k   = ind,
      Zij = trt,
      Nij = N
    ) %>%
    select(i, j, k, Zij, Nij, x1, x2, theta, y0, y1,y)
  
  
  return(df)
}