source("Aug_ancova.R")


var_est <- function(data){
  
  I <- length(unique(data$i))
  
  JK_aug <- array(dim = c(7,4,I))
  
  for(g in 1:I){
    temp_data <- data[which(data$i != g),]
    ATE <- aug_ATEs(temp_data)[[2]]
    JK_aug[,,g] <- as.matrix(ATE[,1:4])
    
  }
  
  JK_mean <- apply(JK_aug, c(1,2), mean)  # Result is a 5x4 matrix
  JK_dev <- sweep(JK_aug, c(1,2), JK_mean, FUN = "-")  # (5x4xI) - (5x4)
  JK_var <- apply(JK_dev^2, c(1,2), sum) * ((I - 1) / I)  # (5x4 matrix)
  
  JK_SE <- sqrt(JK_var)
  
  JK_SE <- as.data.frame(JK_SE)
  JK_SE$model <- c("m1","m2","m3","m4","m5","m6","unadj")
  colnames(JK_SE)[1:4] <- c("h-iATE","v-cATE","h-cATE","v-iATE") 
  
  
  return(JK_SE)
  
}
