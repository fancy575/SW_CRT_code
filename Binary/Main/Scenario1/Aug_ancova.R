library(dplyr)
library(lme4)
library(geepack)
library(caret)
library(gee)
library(purrr)
library(rlang)
library(tidyr)
library(sandwich)
library(merDeriv)
library(clubSandwich)
library(geesmv)
library(matrixcalc)


GEE.var.kc <-
  function(formula,id,family=gaussian,data,corstr="independence"){
    #########################################################################
    # Arguments:
    # formula  specify the model of interest
    # family   "gaussian", "binomial" or "poisson"
    # data     data frame
    # corstr   Working correlation structure: "independence", "AR-M", "exchangeable", "unstructured".
    # value:   GEE returns a list containing the following elements
    #          cov.beta     estimate of robust variance for \hat{\beta}
    #          cov.var      estimate of the variance-covariance matrix for robust variance.
    #########################################################################
    # Delete the records with missing data in predictors or outcomes;
    if (is.null(data$id)){
      index <- which(names(data)==id)
      data$id <- data[,index]}
    
    ### na.action: only na.omit is used for gee;
    init <- model.frame(formula, data)
    init$num <- 1:length(init[,1])
    if(any(is.na(init))){
      index <- na.omit(init)$num
      data <- data[index,]
      ### Get the design matrix;
      m <- model.frame(formula, data)
      mt <- attr(m, "terms") 
      data$response <- model.response(m, "numeric")
      mat <- as.data.frame(model.matrix(formula, m))
    }else{
      ### Get the design matrix;
      m <- model.frame(formula, data)
      mt <- attr(m, "terms") 
      data$response <- model.response(m, "numeric")
      mat <- as.data.frame(model.matrix(formula, m))
    }
    
    ### Fit the GEE model to get the estimate of parameters \hat{\beta};
    gee.fit <- gee(formula,data=data,id=id,family=family,corstr=corstr)
    beta_est <- gee.fit$coefficient
    alpha <- gee.fit$working.correlation[1,2]
    len <- length(beta_est)
    len_vec <- len^2
    
    ### Estimate the robust variance for \hat{\beta}
    data$id <- gee.fit$id
    cluster<-cluster.size(data$id)
    ncluster<-max(cluster$n)
    size<-cluster$m
    mat$subj <- rep(unique(data$id), cluster$n)
    if(is.character(corstr)){
      var <- switch(corstr,
                    "independence"=cormax.ind(ncluster),
                    "exchangeable"=cormax.exch(ncluster, alpha),
                    "AR-M"=cormax.ar1(ncluster, alpha),
                    "unstructured"=summary(gee.fit)$working.correlation,)
    }else{
      print(corstr)
      stop("'working correlation structure' not recognized")
    }   
    if(is.character(family)){
      family <- switch(family,
                       "gaussian"="gaussian",
                       "binomial"="binomial",
                       "poisson"="poisson")
    }else{ 
      if(is.function(family)){
        family <- family()[[1]]
      }else{
        print(family)
        stop("'family' not recognized")
      }    
    }
    
    cov.beta<-unstr<-matrix(0,nrow=len,ncol=len)
    step11<-matrix(0, nrow=len, ncol=len)
    for (i in 1:size){
      y<-as.matrix(data$response[data$id==unique(data$id)[i]])
      covariate<-as.matrix(subset(mat[,-length(mat[1,])], mat$subj==unique(data$id)[i]))
      var_i=var[1:cluster$n[i],1:cluster$n[i]]
      if (family=="gaussian"){ 
        xx<-t(covariate)%*%solve(var_i)%*%covariate
        step11<-step11+xx  
      }else if (family=="poisson") {
        D<-mat.prod(covariate, exp(covariate%*%beta_est))
        Vi <- diag(sqrt(c(exp(covariate%*%beta_est))),cluster$n[i])%*%var_i%*%diag(sqrt(c(exp(covariate%*%beta_est))),cluster$n[i])
        xx<-t(D)%*%solve(Vi)%*%D
        step11<-step11+xx
      }else if (family=="binomial"){
        D<-mat.prod(covariate, exp(covariate%*%beta_est)/((1+exp(covariate%*%beta_est))^2))
        Vi <- diag(sqrt(c(exp(covariate%*%beta_est)/(1+exp(covariate%*%beta_est))^2)),cluster$n[i])%*%var_i%*%diag(sqrt(c(exp(covariate%*%beta_est)/(1+exp(covariate%*%beta_est))^2)),cluster$n[i])
        xx<-t(D)%*%solve(Vi)%*%D
        step11<-step11+xx 
      }
    }
    step12<-matrix(0,nrow=len,ncol=len)
    step13<-matrix(0,nrow=len_vec,ncol=1)
    step14<-matrix(0,nrow=len_vec,ncol=len_vec)
    p<-matrix(0,nrow=len_vec,ncol=size)
    for (i in 1:size){
      y<-as.matrix(data$response[data$id==unique(data$id)[i]])
      covariate<-as.matrix(subset(mat[,-length(mat[1,])], mat$subj==unique(data$id)[i]))
      var_i=var[1:cluster$n[i],1:cluster$n[i]]
      if (family=="gaussian"){ 
        xy<-t(covariate)%*%solve(var_i)%*%mat.sqrt.inv(cormax.ind(cluster$n[i])-covariate%*%solve(step11)%*%t(covariate)%*%solve(var_i))%*%(y-covariate%*%beta_est)
        step12<-step12+xy%*%t(xy)
        step13<-step13+vec(xy%*%t(xy))
        p[,i]<-vec(xy%*%t(xy))
      }else if (family=="poisson") {
        D<-mat.prod(covariate, exp(covariate%*%beta_est))
        Vi <- diag(sqrt(c(exp(covariate%*%beta_est))),cluster$n[i])%*%var_i%*%diag(sqrt(c(exp(covariate%*%beta_est))),cluster$n[i])
        xy<-t(D)%*%solve(Vi)%*%mat.sqrt.inv(cormax.ind(cluster$n[i])-D%*%solve(step11)%*%t(D)%*%solve(Vi))%*%(y-exp(covariate%*%beta_est))
        step12<-step12+xy%*%t(xy)
        step13<-step13+vec(xy%*%t(xy))
        p[,i]<-vec(xy%*%t(xy))
      }else if (family=="binomial"){
        D<-mat.prod(covariate, exp(covariate%*%beta_est)/((1+exp(covariate%*%beta_est))^2))
        Vi <- diag(sqrt(c(exp(covariate%*%beta_est)/(1+exp(covariate%*%beta_est))^2)),cluster$n[i])%*%var_i%*%diag(sqrt(c(exp(covariate%*%beta_est)/(1+exp(covariate%*%beta_est))^2)),cluster$n[i])
        xy<-t(D)%*%solve(Vi)%*%mat.sqrt.inv(cormax.ind(cluster$n[i])-D%*%solve(step11)%*%t(D)%*%solve(Vi))%*%(y-exp(covariate%*%beta_est)/(1+exp(covariate%*%beta_est)))
        step12<-step12+xy%*%t(xy)
        step13<-step13+vec(xy%*%t(xy))
        p[,i]<-vec(xy%*%t(xy)) 
      }    
    }
    for (i in 1:size){
      dif<-(p[,i]-step13/size)%*%t(p[,i]-step13/size)
      step14<-step14+dif
    }
    cov.beta<-solve(step11)%*%(step12)%*%solve(step11)
    cov.var<-size/(size-1)*kronecker(solve(step11), solve(step11))%*%step14%*%kronecker(solve(step11), solve(step11))
    return(list(cov.beta=cov.beta, cov.var=cov.var))
  }

aug_ATEs <- function(data){
  
  J <- length(unique(data$j))
  
  # i-ATE
  data$w_iATE <- 1
  
  # cp-ATE
  data$w_cpATE <- 1 / data$Nij
  
  # c-ATE
  cluster_sizes <- data %>%
    group_by(i, j) %>%
    summarise(Nij_unique = first(Nij), .groups = "drop") %>%
    group_by(i) %>%
    summarise(N_i = sum(Nij_unique), .groups = "drop")
  
  data <- data %>%
    left_join(cluster_sizes, by = "i") %>%
    mutate(w_cATE = 1 / N_i)
  
  # p-ATE
  period_sizes <- data %>%
    group_by(i, j) %>%
    summarise(Nij_unique = first(Nij), .groups = "drop") %>%
    group_by(j) %>%
    summarise(N_j = sum(Nij_unique), .groups = "drop")
  
  data <- data %>%
    left_join(period_sizes, by = "j") %>%
    mutate(w_pATE = 1 / N_j)
  
  
  X <- model.matrix(~ 0+factor(j)*Zij, data = data)
  
  X <- X[, -c(J+1, 2*J), drop = FALSE]
  colnames(X) <- c(paste("p",1:J,sep=""),paste("pz",2:(J-1),sep="") )
  
  data <- data.frame(cbind(data, as.data.frame(X)))
  
  
  cp_data <- data %>% group_by(i,j) %>%
    summarise(Yij = mean(y),
              wij_iATE = sum(w_iATE),
              wij_cpATE = sum(w_cpATE),
              wij_cATE = sum(w_cATE),
              wij_pATE = sum(w_pATE),
              Zij = first(Zij),
              x1_bar = mean(x1),
              x2_bar = mean(x2),
              Nij = first(Nij),
              pz2 = first(pz2),
              pz3 = first(pz3),
              p1 = first(p1),
              p2 = first(p2),
              p3 = first(p3),
              p4 = first(p4),
              .groups = "drop")
  
  p_data <- cp_data %>% group_by(j) %>% 
    summarise(wj_iATE = sum(wij_iATE),
              wj_cpATE = sum(wij_cpATE),
              wj_cATE = sum(wij_cATE),
              wj_pATE = sum(wij_pATE),
              .groups = "drop")
  
  cp_data_z <- cp_data %>%
    group_by(j, Zij) %>%
    summarise(
      # Numerator and denominator for each weighting scheme
      num_iATE  = sum(wij_iATE  * Yij),
      den_iATE  = sum(wij_iATE),
      
      num_cpATE = sum(wij_cpATE * Yij),
      den_cpATE = sum(wij_cpATE),
      
      num_cATE  = sum(wij_cATE  * Yij),
      den_cATE  = sum(wij_cATE),
      
      num_pATE  = sum(wij_pATE  * Yij),
      den_pATE  = sum(wij_pATE),
      .groups   = "drop"
    ) %>%
    # Join period-level total weights
    left_join(p_data, by = "j") %>%
    mutate(
      # Period-level means
      Ybar_j_iATE  = num_iATE  / den_iATE,
      Ybar_j_cpATE = num_cpATE / den_cpATE,
      Ybar_j_cATE  = num_cATE  / den_cATE,
      Ybar_j_pATE  = num_pATE  / den_pATE
    )
  
  mu_unadj <- cp_data_z %>%
    filter(j > 1 & j < J) %>%               
    group_by(Zij) %>%
    summarise(
      mu_iATE_unadj  = sum(wj_iATE  * Ybar_j_iATE ) / sum(wj_iATE ),
      mu_cpATE_unadj = sum(wj_cpATE * Ybar_j_cpATE) / sum(wj_cpATE),
      mu_cATE_unadj  = sum(wj_cATE  * Ybar_j_cATE ) / sum(wj_cATE ),
      mu_pATE_unadj  = sum(wj_pATE  * Ybar_j_pATE ) / sum(wj_pATE ),
      .groups = "drop"
    )
  
  ATEs_unadj <- mu_unadj %>%
    arrange(Zij) %>%
    summarise(
      h_iATE  = log(mu_iATE_unadj[2] / (1 - mu_iATE_unadj[2])) - log(mu_iATE_unadj[1] / (1 - mu_iATE_unadj[1])),
      v_cATE = log(mu_cpATE_unadj[2] / (1 - mu_cpATE_unadj[2])) - log(mu_cpATE_unadj[1] / (1 - mu_cpATE_unadj[1])),
      h_cATE  = log(mu_cATE_unadj[2] / (1 - mu_cATE_unadj[2])) - log(mu_cATE_unadj[1] / (1 - mu_cATE_unadj[1])),
      v_iATE  = log(mu_pATE_unadj[2] / (1 - mu_pATE_unadj[2])) - log(mu_pATE_unadj[1] / (1 - mu_pATE_unadj[1]))
    )
  
  
  ## Augmented estimators
  
  model_aug_mu <- NULL
  model_aug_ATEs <- NULL

  for(m in 1:6){
    if (m == 1) {
      fit <- gee(
        y ~ 0 + factor(j) + Zij + x1 + x2 + Nij,
        id       = i,
        data     = data,
        family   = binomial(link = "logit"),
        corstr   = "independence"
      )
      coef   <- coef(fit)
      
      base_mat <- data %>% select(p1,p2,p3,p4,Zij, x1, x2, Nij)
      data <- data %>% mutate(
        mu0_s = plogis(as.matrix(mutate(base_mat, Zij = 0)) %*% coef),
        mu1_s = plogis(as.matrix(mutate(base_mat, Zij = 1)) %*% coef)
      )
      
      # ——————————————————————————————————————————————————
      # m == 2: GEE (independence), period‐specific treatment effect
    } else if (m == 2) {
      fit <- gee(
        y ~ 0 + factor(j) + x1 + x2 + Nij + pz2 + pz3,
        id       = i,
        data     = data,
        family   = binomial(link = "logit"),
        corstr   = "independence"
      )
      coef   <- coef(fit)
      
      base_mat <- data %>% select(p1,p2,p3,p4, x1, x2, Nij,pz2,pz3)
      data <- data %>% mutate(
        mu0_s = plogis(as.matrix(mutate(base_mat, pz2 = 0,    pz3 = 0   )) %*% coef),
        mu1_s = plogis(as.matrix(mutate(base_mat, pz2 = p2*1, pz3 = p3*1)) %*% coef)
      )
      
      # ——————————————————————————————————————————————————
      # m == 3: GLMM, constant treatment effect, random intercept by cluster
    } else if (m == 3) {
      fit <- glmer(
        y ~ 0 + factor(j) + Nij + x1 + x2 + Zij + (1 | i),
        data   = data,
        family = binomial(link = "logit")
      )
      coef <- fixef(fit)
      vc   <- VarCorr(fit)
      sigma   <- sum(sapply(vc, function(x) attr(x, "stddev")^2))
      scale <- sqrt((sigma + pi^2/3) / (pi^2/3))
      
      base_mat <- data %>% select(p1,p2,p3,p4, Nij, x1, x2,Zij)
      data <- data %>% mutate(
        mu0_s = plogis(as.matrix(mutate(base_mat, Zij = 0)) %*% coef / scale),
        mu1_s = plogis(as.matrix(mutate(base_mat, Zij = 1)) %*% coef / scale)
      )
      
      # ——————————————————————————————————————————————————
      # m == 4: GLMM, period‐specific treatment effect, random intercept by cluster
    } else if (m == 4) {
      fit <- glmer(
        y ~ 0 + factor(j) + pz2 + pz3 + x1 + x2 + Nij + (1 | i),
        data   = data,
        family = binomial(link = "logit")
      )
      coef <- fixef(fit)
      vc   <- VarCorr(fit)
      sigma   <- sum(sapply(vc, function(x) attr(x, "stddev")^2))
      scale <- sqrt((sigma + pi^2/3) / (pi^2/3))
      
      base_mat <- data %>% select(p1,p2,p3,p4,pz2,pz3,x1, x2, Nij)
      data <- data %>% mutate(
        mu0_s = plogis(as.matrix(mutate(base_mat, pz2 = 0,    pz3 = 0   )) %*% coef / scale),
        mu1_s = plogis(as.matrix(mutate(base_mat, pz2 = p2*1, pz3 = p3*1)) %*% coef / scale)
      )
      
      # ——————————————————————————————————————————————————
      # m == 5: GLMM, constant treatment effect, random intercept by cluster & cluster-period
    } else if (m == 5) {
      fit <- glmer(
        y ~ 0 + factor(j) + Nij + x1 + x2 + Zij + (1 | i/j),
        data   = data,
        family = binomial(link = "logit")
      )
      coef <- fixef(fit)
      vc   <- VarCorr(fit)
      sigma   <- sum(sapply(vc, function(x) attr(x, "stddev")^2))
      scale <- sqrt((sigma + pi^2/3) / (pi^2/3))
      
      base_mat <- data %>% select(p1,p2,p3,p4, Nij, x1, x2,Zij)
      data <- data %>% mutate(
        mu0_s = plogis(as.matrix(mutate(base_mat, Zij = 0)) %*% coef / scale),
        mu1_s = plogis(as.matrix(mutate(base_mat, Zij = 1)) %*% coef / scale)
      )
      
      # ——————————————————————————————————————————————————
      # m == 6: GLMM, period‐specific treatment effect, random intercept by cluster & cluster-period
    } else if (m == 6) {
      fit <- glmer(
        y ~ 0 + factor(j) + pz2 + pz3 + x1 + x2 + Nij + (1 | i/j),
        data   = data,
        family = binomial(link = "logit")
      )
      coef <- fixef(fit)
      vc   <- VarCorr(fit)
      sigma   <- sum(sapply(vc, function(x) attr(x, "stddev")^2))
      scale <- sqrt((sigma + pi^2/3) / (pi^2/3))
      
      base_mat <- data %>% select(p1,p2,p3,p4,pz2,pz3,x1, x2, Nij)
      data <- data %>% mutate(
        mu0_s = plogis(as.matrix(mutate(base_mat, pz2 = 0,    pz3 = 0   )) %*% coef / scale),
        mu1_s = plogis(as.matrix(mutate(base_mat, pz2 = p2*1, pz3 = p3*1)) %*% coef / scale)
      )
    }
    
    data_sum <- data %>%
      group_by(i, j) %>%
      summarise(
        mu0 = mean(mu0_s),
        mu1 = mean(mu1_s),
        .groups = "drop"
      )
    
    
    ## calculate augmentation part
    cp_data_aug <- data_sum %>%
      left_join(cp_data, by=c("i","j")) %>%
      left_join(p_data, by = "j")

    
    cp_data_cross <- cp_data_aug %>%
      crossing(pot_z = c(0, 1)) %>%
      # For each potential outcome, assign the corresponding predicted value:
      mutate(mz = if_else(pot_z == 0, mu0, mu1))
    
    cp_long <- cp_data_cross %>%
      pivot_longer(
        cols = starts_with("wij_"),
        names_to = "weight_scheme",
        names_prefix = "wij_",
        values_to = "w_ij"
      ) %>%
      mutate(
        w_j = case_when(
          weight_scheme == "iATE"  ~ wj_iATE,
          weight_scheme == "cpATE" ~ wj_cpATE,
          weight_scheme == "cATE"  ~ wj_cATE,
          weight_scheme == "pATE"  ~ wj_pATE
        )
      )
    
    aug_data <- cp_long %>%
      group_by(j, weight_scheme, pot_z) %>%
      summarise(
        # Numerator and denominator for the first term
        num_term1 = sum(w_ij * if_else(Zij == pot_z, 1, 0) * (Yij - mz)),
        den_term1 = sum(w_ij * if_else(Zij == pot_z, 1, 0)),
        # Weighted sum of mz for the second term
        sum_mz = sum(w_ij * mz),
        w_j = first(w_j),   # period-level sum of w_ij
        .groups = "drop"
      ) %>%
      # Calculate the two terms and final augmented estimate
      mutate(
        term1 = num_term1 / den_term1,
        term2 = sum_mz / w_j,
        mu_aug = term1 + term2
      )
    
    
    final_agg <- aug_data %>%
      # Exclude periods j=1 and j=J
      filter(j > 1, j < J) %>%
      # Group by weighting scheme and potential treatment
      group_by(weight_scheme, pot_z) %>%
      summarise(
        numerator   = sum(w_j * mu_aug),
        denominator = sum(w_j),
        mu_aug_overall = numerator / denominator,
        .groups = "drop"
      )
    
    final_table <- final_agg %>%
      select(pot_z, weight_scheme, mu_aug_overall) %>%
      pivot_wider(
        names_from = weight_scheme,
        values_from = mu_aug_overall,
        names_prefix = "mu_"
      ) %>%
      rename(Zij = pot_z) %>%
      arrange(Zij) %>%
      select(Zij, mu_iATE, mu_cpATE, mu_cATE, mu_pATE) %>%
      rename(
        mu_iATE_unadj  = mu_iATE,
        mu_cpATE_unadj = mu_cpATE,
        mu_cATE_unadj  = mu_cATE,
        mu_pATE_unadj  = mu_pATE
      )  %>% mutate(model = paste0("m", m))
    

    ATEs_aug <- final_table %>%
      arrange(Zij) %>%
      summarise(
        h_iATE  = log(mu_iATE_unadj[2] / (1 - mu_iATE_unadj[2])) - log(mu_iATE_unadj[1] / (1 - mu_iATE_unadj[1])),
        v_cATE = log(mu_cpATE_unadj[2] / (1 - mu_cpATE_unadj[2])) - log(mu_cpATE_unadj[1] / (1 - mu_cpATE_unadj[1])),
        h_cATE  = log(mu_cATE_unadj[2] / (1 - mu_cATE_unadj[2])) - log(mu_cATE_unadj[1] / (1 - mu_cATE_unadj[1])),
        v_iATE  = log(mu_pATE_unadj[2] / (1 - mu_pATE_unadj[2])) - log(mu_pATE_unadj[1] / (1 - mu_pATE_unadj[1]))
      ) %>%
      mutate(model = paste0("m", m))
    
    
    
    
    model_aug_mu <- bind_rows(model_aug_mu, final_table)
    model_aug_ATEs <- bind_rows(model_aug_ATEs, ATEs_aug)
    

  
  }
  
  
  model_aug_mu <- rbind(model_aug_mu,data.frame(mu_unadj,model="unadj"))
  model_aug_ATEs <- rbind(model_aug_ATEs,data.frame(ATEs_unadj,model="unadj"))
  
  
  return(list(model_aug_mu,model_aug_ATEs))

  
}


ANCOVA_ATE <- function(data){
  J <- length(unique(data$j))
  
  # i-ATE
  data$w_iATE <- 1
  
  # cp-ATE
  data$w_cpATE <- 1 / data$Nij
  
  # c-ATE
  cluster_sizes <- data %>%
    group_by(i, j) %>%
    summarise(Nij_unique = first(Nij), .groups = "drop") %>%
    group_by(i) %>%
    summarise(N_i = sum(Nij_unique), .groups = "drop")
  
  data <- data %>%
    left_join(cluster_sizes, by = "i") %>%
    mutate(w_cATE = 1 / N_i)
  
  # p-ATE
  period_sizes <- data %>%
    group_by(i, j) %>%
    summarise(Nij_unique = first(Nij), .groups = "drop") %>%
    group_by(j) %>%
    summarise(N_j = sum(Nij_unique), .groups = "drop")
  
  data <- data %>%
    left_join(period_sizes, by = "j") %>%
    mutate(w_pATE = 1 / N_j)
  
  
  X <- model.matrix(~ 0+factor(j)*Zij, data = data)
  
  X <- X[, -c(J+1, 2*J), drop = FALSE]
  colnames(X) <- c(paste("p",1:J,sep=""),paste("pz",2:(J-1),sep="") )
  
  data <- data.frame(cbind(data, as.data.frame(X)))
  
  ## prepare for model 9 covariates
  data <- data %>%
    group_by(j) %>% 
    mutate(
      # For x1 with iATE weights:
      x1_bar_iATE  = sum(w_iATE * x1) / sum(w_iATE),
      tilde_x1_iATE = x1 - x1_bar_iATE,
      # For x1 with cpATE weights:
      x1_bar_cpATE = sum(w_cpATE * x1) / sum(w_cpATE),
      tilde_x1_cpATE = x1 - x1_bar_cpATE,
      # For x1 with cATE weights:
      x1_bar_cATE  = sum(w_cATE * x1) / sum(w_cATE),
      tilde_x1_cATE = x1 - x1_bar_cATE,
      # For x1 with pATE weights:
      x1_bar_pATE  = sum(w_pATE * x1) / sum(w_pATE),
      tilde_x1_pATE = x1 - x1_bar_pATE,
      
      # For x2 with iATE weights:
      x2_bar_iATE  = sum(w_iATE * x2) / sum(w_iATE),
      tilde_x2_iATE = x2 - x2_bar_iATE,
      # For x2 with cpATE weights:
      x2_bar_cpATE = sum(w_cpATE * x2) / sum(w_cpATE),
      tilde_x2_cpATE = x2 - x2_bar_cpATE,
      # For x2 with cATE weights:
      x2_bar_cATE  = sum(w_cATE * x2) / sum(w_cATE),
      tilde_x2_cATE = x2 - x2_bar_cATE,
      # For x2 with pATE weights:
      x2_bar_pATE  = sum(w_pATE * x2) / sum(w_pATE),
      tilde_x2_pATE = x2 - x2_bar_pATE
    ) %>%
    ungroup()
  
  
  cp_data <- data %>% group_by(i,j) %>%
    summarise(Yij = mean(y),
              wij_iATE = sum(w_iATE),
              wij_cpATE = sum(w_cpATE),
              wij_cATE = sum(w_cATE),
              wij_pATE = sum(w_pATE),
              Zij = first(Zij),
              x1_bar = mean(x1),
              x2_bar = mean(x2),
              Nij = first(Nij),
              pz2 = first(pz2),
              pz3 = first(pz3),
              p1 = first(p1),
              p2 = first(p2),
              p3 = first(p3),
              p4 = first(p4),
              .groups = "drop")
  
  p_data <- cp_data %>% group_by(j) %>% 
    summarise(wj_iATE = sum(wij_iATE),
              wj_cpATE = sum(wij_cpATE),
              wj_cATE = sum(wij_cATE),
              wj_pATE = sum(wij_pATE),
              .groups = "drop")
  
  #################################### Linear mixed model & GEE with individual-level observations ####################################
  
  p_sub <- p_data %>% filter(j >= 2, j < max(j))
  
  weight_cols <- c("wj_iATE", "wj_cpATE", "wj_cATE", "wj_pATE")
  scheme_names <- c("iATE", "cpATE", "cATE", "pATE")
  
  W <- length(weight_cols)
  
  
  ## --------------- Model 1 --------------- ##
  fit1 <- gee(
    y ~ 0 + factor(j) + Nij + x1 + x2 + Zij,
    id     = i,
    data   = data,
    family = binomial(link="logit"),
    corstr = "independence"
  )
  est1 <- rep(coef(fit1)["Zij"], W)
  var1 <- fit1[["robust.variance"]]
  se1  <- rep(sqrt(var1[8,8]), W)
  
  ## --------------- Model 2 --------------- ##
  fit2 <- gee(
    y ~ 0 + factor(j) + pz2 + pz3 + Nij + x1 + x2,
    id     = i,
    data   = data,
    family = binomial(link="logit"),
    corstr = "independence"
  )
  parm2 <- coef(fit2)[c("pz2","pz3")]
  var2  <- fit2[["robust.variance"]]

  cov2  <- var2[5:6, 5:6]
  est2 <- sapply(weight_cols, function(wcol) {
    w <- p_sub[[wcol]]
    sum(w * parm2) / sum(w)
  })
  se2 <- sapply(weight_cols, function(wcol) {
    w     <- p_sub[[wcol]]
    c_vec <- w / sum(w)
    sqrt(as.numeric(t(c_vec) %*% cov2 %*% c_vec))
  })
  
  ## --------------- Model 3 --------------- ##
  fit3 <- glmer(
    y ~ 0 + factor(j) + Nij + x1 + x2 + Zij + (1 | i),
    data   = data,
    family = binomial(link="logit")
  )
  est3 <- rep(fixef(fit3)["Zij"], W)
  se3  <- rep(sqrt(vcov(fit3)[8,8]), W)
  
  ## --------------- Model 4 --------------- ##
  fit4 <- glmer(
    y ~ 0 + factor(j) + pz2 + pz3 + Nij + x1 + x2 + (1 | i),
    data   = data,
    family = binomial(link="logit")
  )
  parm4 <- fixef(fit4)[c("pz2","pz3")]
  cov4  <- vcov(fit4)[5:6, 5:6]
  est4 <- sapply(weight_cols, function(wcol) {
    w <- p_sub[[wcol]]
    sum(w * parm4) / sum(w)
  })
  se4 <- sapply(weight_cols, function(wcol) {
    w     <- p_sub[[wcol]]
    c_vec <- w / sum(w)
    sqrt(as.numeric(t(c_vec) %*% cov4 %*% c_vec))
  })
  
  ## --------------- Model 5 --------------- ##
  fit5 <- glmer(
    y ~ 0 + factor(j) + Nij + x1 + x2 + Zij + (1 | i) + (1 | i/j),
    data   = data,
    family = binomial(link="logit")
  )
  est5 <- rep(fixef(fit5)["Zij"], W)
  se5  <- rep(sqrt(vcov(fit5)[8,8]), W)
  
  ## --------------- Model 6 --------------- ##
  fit6 <- glmer(
    y ~ 0 + factor(j) + pz2 + pz3 + Nij + x1 + x2 + (1 | i) + (1 | i/j),
    data   = data,
    family = binomial(link="logit")
  )
  parm6 <- fixef(fit6)[c("pz2","pz3")]
  cov6  <- vcov(fit6)[5:6, 5:6]
  est6 <- sapply(weight_cols, function(wcol) {
    w <- p_sub[[wcol]]
    sum(w * parm6) / sum(w)
  })
  se6 <- sapply(weight_cols, function(wcol) {
    w     <- p_sub[[wcol]]
    c_vec <- w / sum(w)
    sqrt(as.numeric(t(c_vec) %*% cov6 %*% c_vec))
  })
  
  ## --------------- Model 7 --------------- ##
  fit7 <- gee(
    y ~ 0 + factor(j) + Zij,
    id     = i,
    data   = data,
    family = binomial(link="logit"),
    corstr = "independence"
  )
  est7 <- rep(coef(fit7)["Zij"], W)
  var7  <- fit7[["robust.variance"]]
  
  se7  <- rep(sqrt(var7[5,5]), W)
  
  ## --------------- Model 8 --------------- ##
  fit8 <- gee(
    y ~ 0 + factor(j) + pz2 + pz3,
    id     = i,
    data   = data,
    family = binomial(link="logit"),
    corstr = "independence"
  )
  parm8 <- coef(fit8)[c("pz2","pz3")]
  var8  <- fit8[["robust.variance"]]
  
  cov8  <- var8[5:6, 5:6]
  est8 <- sapply(weight_cols, function(wcol) {
    w <- p_sub[[wcol]]
    sum(w * parm8) / sum(w)
  })
  se8 <- sapply(weight_cols, function(wcol) {
    w     <- p_sub[[wcol]]
    c_vec <- w / sum(w)
    sqrt(as.numeric(t(c_vec) %*% cov8 %*% c_vec))
  })
  
  ## --------------- Model 9 --------------- ##
  fit9 <- glmer(
    y ~ 0 + factor(j) + Zij + (1 | i),
    data   = data,
    family = binomial(link="logit"),
    nAGQ   = 1
  )
  est9 <- rep(fixef(fit9)[J + 1], W)
  se9  <- rep(sqrt(vcov(fit9)[5, 5]), W)
  
  ## --------------- Model 10 --------------- ##
  fit10 <- glmer(
    y ~ 0 + factor(j) + pz2 + pz3 + (1 | i),
    data   = data,
    family = binomial(link="logit")
  )
  parm10 <- fixef(fit10)[c("pz2","pz3")]
  cov10  <- vcov(fit10)[5:6, 5:6]
  est10 <- sapply(weight_cols, function(wcol) {
    w <- p_sub[[wcol]]
    sum(w * parm10) / sum(w)
  })
  se10 <- sapply(weight_cols, function(wcol) {
    w     <- p_sub[[wcol]]
    c_vec <- w / sum(w)
    sqrt(as.numeric(t(c_vec) %*% cov10 %*% c_vec))
  })
  
  ## --------------- Model 11 --------------- ##
  fit11 <- glmer(
    y ~ 0 + factor(j) + Zij + (1 | i) + (1 | i/j),
    data   = data,
    family = binomial(link="logit"),
    nAGQ   = 1
  )
  est11 <- rep(fixef(fit11)[J + 1], W)
  se11  <- rep(sqrt(vcov(fit11)[5, 5]), W)
  
  ## --------------- Model 12 --------------- ##
  fit12 <- glmer(
    y ~ 0 + factor(j) + pz2 + pz3 + (1 | i) + (1 | i/j),
    data   = data,
    family = binomial(link="logit")
  )
  parm12 <- fixef(fit12)[c("pz2","pz3")]
  cov12  <- vcov(fit12)[5:6, 5:6]
  est12 <- sapply(weight_cols, function(wcol) {
    w <- p_sub[[wcol]]
    sum(w * parm12) / sum(w)
  })
  se12 <- sapply(weight_cols, function(wcol) {
    w     <- p_sub[[wcol]]
    c_vec <- w / sum(w)
    sqrt(as.numeric(t(c_vec) %*% cov12 %*% c_vec))
  })
  
  ## — Combine ATEs and SEs into data.frames — ##
  model_ATE    <- as.data.frame(rbind(
    est1,  est2,  est3,  est4,  est5,  est6,
    est7,  est8,  est9,  est10, est11, est12
  ))
  model_ATE_se <- as.data.frame(rbind(
    se1,   se2,   se3,   se4,   se5,   se6,
    se7,   se8,   se9,   se10,  se11,  se12
  ))
  
  
  rownames(model_ATE) <- rownames(model_ATE_se) <- NULL
  model_ATE$model <- model_ATE_se$model <- 1:12
  colnames(model_ATE) <- colnames(model_ATE_se) <- c("h_iATE","v_cATE","h_cATE","v_iATE","method")
  
  
  return(list(model_ATE,model_ATE_se))
  
}


