library(dplyr)
bin_ATE <- function(I=10, J=6, cpl=20, cpu=100, b0_s = 0.25, b0_e = 0.27, 
                    b1 = 3, 
                    alpha_v=0.3, eta_v = 0.1, gamma_v = 0.4,
                    pi_x1 = 0.5,
                    seed = 42) {
  set.seed(seed)
  
  # Generate all combinations of clusters and periods
  data <- expand.grid(i = 1:I, j= 1:J)
  
  # Assign a random cluster size for each (Cluster, Period)
  data$Nij <- sample(cpl:cpu, nrow(data), replace = TRUE) + 2*data$j^2
  
  N_mean <- sum(data$Nij)/(I*J)
  
  switch_points <- rep(2:J, length.out = I)  # Evenly distribute clusters across periods
  switch_points <- sort(switch_points)  # Ensure ordered treatment allocation
  
  # Assign treatment based on stepped-wedge design
  data$Zij <- as.integer(data$j >= switch_points[data$i])
  
  # Expand to individual-level data
  data <- data[rep(1:nrow(data), data$Nij), ]
  data$k <- ave(rep(1, nrow(data)), data$i, data$j, FUN = seq_along)
  
  # Generate period effect (β0j) with equal increments from b0_s to b0_e
  beta_j <- seq(b0_s, b0_e, length.out = J)
  data$b0j <- beta_j[data$j]
  
  # Cluster-level random effect (αi)
  alpha <- rnorm(I, mean = 0, sd = sqrt(alpha_v))  # Cluster-level effect
  eta <- rnorm(I, mean = 0, sd = sqrt(eta_v))  # Second cluster-level random effect
  
  data$ai <- alpha[data$i]
  data$eta_i <- eta[data$i]  # Assign η_i to clusters
  
  g <- rnorm(nrow(data), mean = 0, sd = sqrt(gamma_v))  # Individual-level random effect
  data$x1 <- rbinom(nrow(data), size = 1, prob = pi_x1)  # Binary variable with customizable probability
  data$x2 <- data$eta_i + g  # Mixed model covariate
  
  
  # Cpmpute cluster-level means
  data$X1_bar <- ave(data$x1, data$i, FUN = mean)  # Mean of x1 within each cluster (ignores j)
  data$X2_bar <- ave(data$x2^3, data$i, FUN = mean)  # Mean of x2^3 within each cluster (ignores j)
  
  # Compute Y(0) under control
  data$mu0 <- data$b0j + data$j * data$x1 + (b1 * data$j / J) * (data$x2^2) - data$x1 * (data$x2)^2  + data$ai
  
  
  # Compute treatment effect β_Zij 
  data$beta_Zij <- data$Nij/15 + 2/ (1 + exp(-2* (data$x1 + data$x2) )  )
  
  
  data$mu1 <- data$mu0 + data$beta_Zij
  
  
  data$y0 <- rbinom(nrow(data),1,1/(1+exp(-data$mu0)))
  data$y1 <- rbinom(nrow(data),1,1/(1+exp(-data$mu1)))
  
  
  data <- subset(data, select = c("i", "j", "k", "Nij" , "Zij", "x1", "x2", "y0","y1"))
  
  
  
  return(data)
}



compute_ATEs <- function(data) {
  # Ensure data has necessary columns
  if (!all(c("i", "j", "k", "Nij", "Zij", "x1", "x2", "y0", "y1") %in% names(data))) {
    stop("Data must contain columns: i, j, k, Nij, Zij, x1, x2, y0, y1")
  }
  
  I <- length(unique(data$i))  # Number of clusters
  J <- length(unique(data$j))  # Number of periods
  
  cp_data <- data %>%
    group_by(i, j) %>%
    summarise(y0 = sum(y0), y1 = sum(y1), Nij = mean(Nij), .groups = "drop")
  
  
  ### ---- Compute i-ATE ----
  
  iate_data <- cp_data %>% 
    group_by(j) %>%
    summarise(
      mean_y0 = mean(y0),
      mean_y1 = mean(y1),
      mean_Nij = mean(Nij)
    ) %>%
    filter(j >= 2 & j <= max(j) - 1) %>%
    summarise(
      sum_mean_y0 = sum(mean_y0),
      sum_mean_y1 = sum(mean_y1),
      sum_mean_Nij = sum(mean_Nij)
    )
  
  i_ATE1 <- (iate_data$sum_mean_y1)/iate_data$sum_mean_Nij
  i_ATE0 <- (iate_data$sum_mean_y0)/iate_data$sum_mean_Nij
  
  i_ATE <- log((i_ATE1/(1-i_ATE1))/(i_ATE0/(1-i_ATE0) ))
  ### ---- Compute cp-ATE ----
  
  cpate_data <- cp_data %>%
    mutate(y1_norm = y1 / Nij, y0_norm = y0 / Nij) %>%  # Compute sum(Y_{ijk} / Nij)
    group_by(j) %>%
    summarise(
      mean_y1_norm = mean(y1_norm, na.rm = TRUE),
      mean_y0_norm = mean(y0_norm, na.rm = TRUE)
    ) %>%
    filter(j >= 2 & j <= max(j) - 1) %>%
    summarise(
      sum_mean_y1_norm = sum(mean_y1_norm),
      sum_mean_y0_norm = sum(mean_y0_norm)
    ) 
  
  cp_ATE1 <- (cpate_data$sum_mean_y1_norm)/(J - 2)
  cp_ATE0 <- (cpate_data$sum_mean_y0_norm)/(J - 2)
  cp_ATE <- log((cp_ATE1/(1-cp_ATE1))/(cp_ATE0/(1-cp_ATE0) ))
  
  
  ### ---- Compute c-ATE ----
  
  cate_data <- cp_data %>%
    filter(j >= 2 & j <= max(j) - 1) %>%
    group_by(i) %>%
    summarise(
      sum_y1 = sum(y1),
      sum_y0 = sum(y0),
      sum_Nij = sum(Nij)
    ) %>%
    mutate(
      mean_y1_c = sum_y1 / sum_Nij,  # Compute for each cluster
      mean_y0_c = sum_y0 / sum_Nij
    ) 
  
  
  c_ATE1 <- mean(cate_data$mean_y1_c)
  c_ATE0 <- mean(cate_data$mean_y0_c)
  c_ATE <- log((c_ATE1/(1-c_ATE1))/(c_ATE0/(1-c_ATE0) ))
  
  
  
  ### ---- Compute p-ATE ----
  
  pate_data <- cp_data %>%
    group_by(j) %>%
    summarise(
      mean_y1_p = mean(y1),
      mean_y0_p = mean(y0),
      mean_Nij_p = mean(Nij)  # Take mean first
    ) %>%
    mutate(
      ratio_y1_p = mean_y1_p / mean_Nij_p,
      ratio_y0_p = mean_y0_p / mean_Nij_p
    ) %>%
    filter(j >= 2 & j <= max(j) - 1) %>%
    summarise(
      sum_ratio_y1_p = sum(ratio_y1_p),
      sum_ratio_y0_p = sum(ratio_y0_p)
    ) 
  
  p_ATE1 <- (pate_data$sum_ratio_y1_p)/(J-2)
  p_ATE0 <- (pate_data$sum_ratio_y0_p)/(J-2)
  p_ATE <- log((p_ATE1/(1-p_ATE1))/(p_ATE0/(1-p_ATE0) ))
  
  
  
  ATE_data <- data.frame(type=c("i-ATE","cp-ATE","c-ATE","p-ATE"),
                         value = c(i_ATE,cp_ATE,c_ATE,p_ATE))
  
  
  # Return results
  return(ATE_data)
  
}

true_ATE <- data.frame()

M <- 1000


for(m in 1:M){
  data <- bin_ATE(I=300, J=4, cpl=5, cpu=50, b0_s = 0.05, b0_e = 0.25, 
                  b1 = 3,
                  alpha_v=0.3, eta_v = 0.025, gamma_v = 0.1,
                  pi_x1 = 0.1,
                  seed = 42*m)
  
  ATE <- compute_ATEs(data)
  
  true_ATE <- rbind(true_ATE,ATE$value)
  colnames(true_ATE) <- c("i-ATE","cp-ATE","c-ATE","p-ATE")
  print(m)
  
}

save(true_ATE,file="true_ATE_b_s3.RData")