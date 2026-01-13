source("gen_data.R")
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
  
  i_ATE <- (iate_data$sum_mean_y1 - iate_data$sum_mean_y0)/iate_data$sum_mean_Nij
  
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
  
  cp_ATE <- (cpate_data$sum_mean_y1_norm - cpate_data$sum_mean_y0_norm)/(J - 2)
  
  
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
  
  
  c_ATE <- mean(cate_data$mean_y1_c - cate_data$mean_y0_c,na.rm = T)
  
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
  
  p_ATE <- (pate_data$sum_ratio_y1_p - pate_data$sum_ratio_y0_p)/(J-2)
  
  ATE_data <- data.frame(type=c("i-ATE","cp-ATE","c-ATE","p-ATE"),
                         value = c(i_ATE,cp_ATE,c_ATE,p_ATE))
  
  
  # Return results
  return(ATE_data)
  
}

true_ATE <- data.frame()

M <- 1000


for(m in 1:M){
  data <- sim_data(I = 2000,J = 6, minN = 20, maxN = 100, beta0_start = 0.25,
                   beta0_end = 0.27,var_x2 = 0.1,
                   var_alpha = 0.05, var_delta = 0.05, var_eps = 0.9, 
                   theta0 = 1/2, theta_sin = -1, theta_log_coef = -1.5,theta_log_lambda = 1,
                   parm_N1 = 0.8, parm_N2=1.5,
                   seed = 123*m)
  
  ATE <- compute_ATEs(data)
  
  true_ATE <- rbind(true_ATE,ATE$value)
  colnames(true_ATE) <- c("h-iATE","v-cATE","h-cATE","v-iATE")
  print(m)
  
  save(true_ATE,file="EST_s2.RData")
  
}




