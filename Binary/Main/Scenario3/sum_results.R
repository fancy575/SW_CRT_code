library(dplyr)
library(tidyr)

summarize_sim <- function(sim_list, true_list, df, alpha = 0.05) {
  # sim_list: list of S sims; each element = list(est_df, se_df)
  # true_list: data.frame or matrix of true ATEs (one row or more; we take colMeans)
  # df: degrees of freedom
  # alpha: Type I error rate (default 0.05)
  
  # canonical ATE order
  ate_order <- c("h-iATE", "v-cATE", "h-cATE", "v-iATE")
  metrics   <- c("true_val","mean_est","abs_bias","rel_bias",
                 "mean_se","sd_est","coverage")
  
  # 1) build long-format data
  df_long <- bind_rows(lapply(seq_along(sim_list), function(i) {
    est_df <- as.data.frame(sim_list[[i]][[1]])
    se_df  <- as.data.frame(sim_list[[i]][[2]])
    
    # rename the first four columns to the canonical ATE names
    names(est_df)[1:4] <- ate_order
    names(se_df )[1:4] <- ate_order
    
    # detect and rename the last column (model/method) to "method"
    grp <- names(est_df)[5]
    est_df <- est_df %>% rename(method = all_of(grp)) %>% mutate(sim = i)
    se_df  <- se_df  %>% rename(method = all_of(grp)) %>% mutate(sim = i)
    
    # pivot each to long
    est_long <- est_df %>%
      pivot_longer(cols      = all_of(ate_order),
                   names_to  = "ATE",
                   values_to = "estimate")
    
    se_long <- se_df %>%
      pivot_longer(cols      = all_of(ate_order),
                   names_to  = "ATE",
                   values_to = "se")
    
    inner_join(est_long, se_long, by = c("method", "sim", "ATE"))
  }))
  
  # 2) compute true values, CIs, coverage
  true_vals <- colMeans(true_list)
  crit      <- qt(1 - alpha/2, df)
  
  df_long <- df_long %>%
    mutate(
      true    = true_vals[ATE],
      lower   = estimate - crit * se,
      upper   = estimate + crit * se,
      covered = (lower <= true & true <= upper)
    )
  
  # 3) summarise in long form
  summary_df <- df_long %>%
    group_by(method, ATE) %>%
    summarise(
      true_val = unique(true),
      mean_est = mean(estimate,na.rm=T),
      abs_bias = abs(mean_est - true_val),
      rel_bias = abs_bias / true_val*100,
      mean_se  = mean(se,na.rm=T),
      sd_est   = sd(estimate,na.rm=T),
      coverage = mean(covered,na.rm=T),
      .groups  = "drop"
    )
  
  # 4) pivot to wide, grouping metrics under each ATE in order
  wide_tmp <- summary_df %>%
    mutate(ATE = factor(ATE, levels = ate_order)) %>%
    pivot_wider(
      id_cols     = method,
      names_from  = ATE,
      values_from = all_of(metrics),
      names_glue  = "{ATE}_{.value}"
    )
  
  # 5) set row names and reorder columns
  wide_df <- as.data.frame(wide_tmp)
  rownames(wide_df) <- wide_df$method
  wide_df$method    <- NULL
  
  col_order <- unlist(lapply(ate_order, function(a) paste0(a, "_", metrics)))
  wide_df <- wide_df[, col_order]
  
  list(
    long_summary = summary_df,
    wide_summary = wide_df
  )
}

aug_out <- aug_out[ ! sapply(aug_out, is.null) ]
ancova_out <- ancova_out[ ! sapply(ancova_out, is.null) ]


aug_sum <- summarize_sim(aug_out,true_ATE,29,0.05)[[2]]
ancova_sum <- summarize_sim(ancova_out,true_ATE,29,0.05)[[2]]

collapse <- rbind(aug_sum,ancova_sum)
write.csv(collapse,file="s3_sum.csv",row.names = T)

sm_tb1 <- collapse[c("unadj","1","m1","2","m2","3","m3","4",
                     "m4","5",
                     "m5","6","m6"),
                   c(4:7,18:21,25:28,11:14 )]

sm_tb2 <- collapse[c("7","8","9","10","11","12"),
                   c(4:7,18:21,25:28,11:14 )]


write.csv(sm_tb1,file="main_s3_tb.csv")
write.csv(sm_tb2,file="supp_s3_tb.csv")

