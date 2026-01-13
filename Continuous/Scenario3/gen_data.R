library(dplyr)
library(tidyr)
sim_data <- function(
    I = 30,                  # number of clusters
    J = 6,                   # number of periods
    minN = 20,               # minimum cluster-period size
    maxN = 100,              # maximum cluster-period size
    beta0_start = 0.25,      # intercept at period 1
    beta0_end = 0.27,        # intercept at period J
    var_x2 = 0.1,
    var_alpha = 0.01,        # Var(α_i)
    var_delta = 0.05,        # Var(δ_ij)
    var_eps = 0.9,           # Var(ε_ijk)
    # Parameters for the treatment effect θ_{ijk}
    theta0 = 2.0,            # baseline treatment effect
    theta_sin = 0.5,         # coefficient for sin(X1)
    theta_log_coef = 1.5,    # coefficient for logistic term
    theta_log_lambda = 1.5,  # exponent in logistic term
    parm_N1 = 0.5,
    parm_N2 = 0.5,
    seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  
  # 1. Create cluster-period grid and draw cluster sizes
  gp <- expand.grid(cluster = 1:I, period = 1:J)
  # 2. For each period, define period‐specific bounds and draw one N
  gp$N <- mapply(function(p) {
    # adjust bounds by period
    lower <- minN + 10*p
    upper <- maxN + 10*p
    # if you want to enforce a floor at, say, 1:
    lower <- pmax(lower, 1L)
    # draw one integer in [lower, upper]
    sample(seq(lower, upper), 1)
  }, gp$period)
  
  
  EN <- (minN+maxN)/2
  
  # 2. Draw random effects
  alpha_i <- rnorm(I, 0, sqrt(var_alpha))
  gp$alpha <- alpha_i[gp$cluster]
  gp$delta <- rnorm(nrow(gp), 0, sqrt(var_delta))

  
  # 3. Time-trend coefficients
  beta0_j <- seq(beta0_start, beta0_end, length.out = J)
  gp$beta0 <- beta0_j[gp$period]
  gp$beta1 <- 3 * gp$period / 2
  gp$beta2 <- 1 * gp$period / J
  
  # 4. Expand to individual-level data
  df <- gp[rep(seq_len(nrow(gp)), gp$N), ]
  df$ind <- ave(df$cluster, df$cluster, df$period, FUN = seq_along)
  
  # 5. Generate covariates
  # df$x2 <- rnorm(nrow(df),log(df$N),sqrt(var_x2))
  # df$prob_x1<- plogis(log(df$N) + df$N/120*df$x2 )
  # df$x1 <- rbinom(nrow(df), 1, df$prob_x1)
  
  df$x1 <- rbinom(nrow(df),1,0.5)
  df$x2 <- rnorm(nrow(df),0,sqrt(var_x2))
  
  
  # 6. Treatment effect θ_{ijk}
  df$theta <- theta0 +
    theta_sin *df$period*sin(df$x1) +
    df$period^2* theta_log_coef * (exp(-theta_log_lambda * df$x2)) + 
    parm_N1 * df$N/mean(gp$N) + parm_N2 * sqrt(log(df$N))*df$N^2/EN^2
  
  # 7. Individual error
  df$eps <- rnorm(nrow(df), 0, sqrt(var_eps))
  
  # 8. Potential outcomes under control and treatment
  df$y0 <- df$beta0 +
    df$beta1 * df$x1 +
    df$beta2 * (df$x2^2) +
    df$alpha +
    df$delta +
    df$eps
  df$y1 <- df$y0 + df$theta
  
  # Randomize the order in which clusters receive treatment
  random_order <- sample(1:I)  # Shuffle cluster order
  
  # Create a treatment assignment vector
  switch_periods <- rep(2:J, length.out = I)  # Define when each cluster switches
  trt_start <- setNames(switch_periods[random_order], random_order)  # Assign switch points
  
  # Vectorized assignment of Zij (1 if j >= treatment_start[i])
  df <- df %>%
    mutate(trt = as.integer(period >= trt_start[cluster]))
  
  
  df$y <- df$trt * df$y1 + (1-df$trt) * df$y0
  # 9. Order and return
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
