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
  data <- sim_data(I=1000, J=4, cpl=5, cpu=50, b0_s = 0.05, b0_e = 0.25, 
                   alpha_v=0.3, delta_v=0.3,
                   pi_x1 = 0.1,var_x2 = 0.01, theta0 = 1/10,
                   theta1 = 0.5,         # coefficient for sin(X1)
                   theta2 = 1,    # coefficient for logistic term
                   theta2_in1 = 1/2,  
                   theta2_in2 = 1/5,
                   parm_N=1/2,
                   seed = 123*m)
  
  ATE <- compute_ATEs(data)
  
  true_ATE <- rbind(true_ATE,ATE$value)
  colnames(true_ATE) <-  c("h-iATE","v-cATE","h-cATE","v-iATE")
  print(m)
  
}

save(true_ATE,file="EST_s3.RData")