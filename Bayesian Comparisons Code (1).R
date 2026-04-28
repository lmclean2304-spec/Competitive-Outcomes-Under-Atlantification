library(posterior)
#--------------------------------------------------------------------------------
  #Create dataset with all posteriors for CCAP20 and calculate Topt and mumax 
  #for every draw
  post_full_20 <- as_draws_df(fit_20) %>%          # every draw, every parameter
  mutate(                                     # back-transform immediately
    a_unscaled  = b_a_Intercept  / 100,
    b_unscaled  = b_b_Intercept  / 10,
    tmax_unscaled = b_tmax_Intercept * 10,
    tmin_unscaled = b_tmin_Intercept * 10
  )

  norberg_mod_unscaled <- function(T, a, b, tmax, tmin_unscaled)
    a * exp(b * T) * (tmax - T) * (T - tmin_unscaled)
  
  temps <- c(10, 40)                            # search interval
  
  post_full_20 <- post_full_20 %>%
    rowwise() %>%
    mutate(
      opt = list(
        optimise(function(x) norberg_mod_unscaled(
          x, a_unscaled, b_unscaled,
          tmax_unscaled, tmin_unscaled),
          interval = temps, maximum = TRUE)
      ),
      Topt  = opt$maximum,
      mumax = opt$objective
    ) %>%
    ungroup()  
  
#--------------------------------------------------------------------------------
    #Create dataset with all posteriors for K1912 and calculate Topt and mumax 
    #for every draw
    post_full_K <- as_draws_df(fit_K) %>%          # every draw, every parameter
    mutate(                                     # back-transform immediately
      a_unscaled  = b_a_Intercept  / 100,
      b_unscaled  = b_b_Intercept  / 10,
      tmax_unscaled = b_tmax_Intercept * 10,
      tmin_unscaled = b_tmin_Intercept * 10
    )
  
  norberg_mod_unscaled <- function(T, a, b, tmax, tmin_unscaled)
    a * exp(b * T) * (tmax - T) * (T - tmin_unscaled)
  
  temps <- c(10, 40)                            # search interval
  
  post_full_K <- post_full_K %>%
    rowwise() %>%
    mutate(
      opt = list(
        optimise(function(x) norberg_mod_unscaled(
          x, a_unscaled, b_unscaled,
          tmax_unscaled, tmin_unscaled),
          interval = temps, maximum = TRUE)
      ),
      Topt  = opt$maximum,
      mumax = opt$objective
    ) %>%
    ungroup()  
#--------------------------------------------------------------------------------
    #Create dataset with all posteriors for CCAP24 and calculate Topt and mumax 
    #for every draw
    post_full_24 <- as_draws_df(fit_24) %>%          # every draw, every parameter
    mutate(                                     # back-transform immediately
      a_unscaled  = b_a_Intercept  / 100,
      b_unscaled  = b_b_Intercept  / 10,
      tmax_unscaled = b_tmax_Intercept * 10,
      tmin_unscaled = b_tmin_Intercept * 10
    )
  
  norberg_mod_unscaled <- function(T, a, b, tmax, tmin_unscaled)
    a * exp(b * T) * (tmax - T) * (T - tmin_unscaled)
  
  temps <- c(10, 40)                            # search interval
  
  post_full_24 <- post_full_24 %>%
    rowwise() %>%
    mutate(
      opt = list(
        optimise(function(x) norberg_mod_unscaled(
          x, a_unscaled, b_unscaled,
          tmax_unscaled, tmin_unscaled),
          interval = temps, maximum = TRUE)
      ),
      Topt  = opt$maximum,
      mumax = opt$objective
    ) %>%
    ungroup()  
#--------------------------------------------------------------------------------
    #Create dataset with all posteriors for UIO 483 and calculate Topt and mumax 
    #for every draw
    post_full_483 <- as_draws_df(fit_483) %>%          # every draw, every parameter
    mutate(                                     # back-transform immediately
      a_unscaled  = b_a_Intercept  / 100,
      b_unscaled  = b_b_Intercept  / 10,
      tmax_unscaled = b_tmax_Intercept * 10,
      tmin_unscaled = b_tmin_Intercept * 10
    )
  
  norberg_mod_unscaled <- function(T, a, b, tmax, tmin_unscaled)
    a * exp(b * T) * (tmax - T) * (T - tmin_unscaled)
  
  temps <- c(10, 40)                            # search interval
  
  post_full_483 <- post_full_483 %>%
    rowwise() %>%
    mutate(
      opt = list(
        optimise(function(x) norberg_mod_unscaled(
          x, a_unscaled, b_unscaled,
          tmax_unscaled, tmin_unscaled),
          interval = temps, maximum = TRUE)
      ),
      Topt  = opt$maximum,
      mumax = opt$objective
    ) %>%
    ungroup() 
#--------------------------------------------------------------------------------
#Make everything into one big dataset
opt_results <- mget(ls(pattern = "^post_full_"))
  names(opt_results) <- sub("^post_full_", "", names(opt_results))
  all_post <- bind_rows(opt_results, .id = "strain") 
  big_post <- all_post %>%
    mutate(strain = as.character(strain))
  unique(big_post$strain)
#--------------------------------------------------------------------------------
#calculate mean differences and confidence intervals for Topt  
    library(dplyr)
  library(tidyr)
  library(purrr)    
    
  contrast_two <- function(data, s1, s2) {
    d1 <- data %>% filter(strain == s1) %>% pull(Topt)
    d2 <- data %>% filter(strain == s2) %>% pull(Topt)
    
    n  <- min(length(d1), length(d2))
    diff <- d1[seq_len(n)] - d2[seq_len(n)]
    
    tibble(
      strain_1  = s1,
      strain_2  = s2,
      mean_diff = mean(diff),
      lci_95    = quantile(diff, .025),
      uci_95    = quantile(diff, .975),
      p_gt_0    = mean(diff > 0)
    )
  }
  
  strains <- sort(unique(big_post$strain))   # "20" "24" "483" "K"
  
  pair_mat <- combn(strains, 2)              # six unique pairs
  
  Topt_contrasts <- map_dfr(
    seq_len(ncol(pair_mat)),
    \(j) contrast_two(big_post, pair_mat[1, j], pair_mat[2, j])
  )
  
  print(Topt_contrasts, digits = 3)
#--------------------------------------------------------------------------------
#calculate the mean differences of tmin_unscaled
    contrast_two <- function(data, s1, s2) {
      d1 <- data %>% filter(strain == s1) %>% pull(tmin_unscaled)
      d2 <- data %>% filter(strain == s2) %>% pull(tmin_unscaled)
      
      n  <- min(length(d1), length(d2))
      diff <- d1[seq_len(n)] - d2[seq_len(n)]
      
      tibble(
        strain_1  = s1,
        strain_2  = s2,
        mean_diff = mean(diff),
        lci_95    = quantile(diff, .025),
        uci_95    = quantile(diff, .975),
        p_gt_0    = mean(diff > 0)
      )
    }
  
  strains <- sort(unique(big_post$strain))   # "20" "24" "483" "K"
  
  pair_mat <- combn(strains, 2)              # six unique pairs
  
  tmin_unscaled_contrasts <- map_dfr(
    seq_len(ncol(pair_mat)),
    \(j) contrast_two(big_post, pair_mat[1, j], pair_mat[2, j])
  )
  
  print(tmin_unscaled_contrasts, digits = 3)   
#--------------------------------------------------------------------------------
#calculate mean differences and confidence intervals for Tmax
    contrast_two <- function(data, s1, s2) {
      d1 <- data %>% filter(strain == s1) %>% pull(tmax_unscaled)
      d2 <- data %>% filter(strain == s2) %>% pull(tmax_unscaled)
      
      n  <- min(length(d1), length(d2))
      diff <- d1[seq_len(n)] - d2[seq_len(n)]
      
      tibble(
        strain_1  = s1,
        strain_2  = s2,
        mean_diff = mean(diff),
        lci_95    = quantile(diff, .025),
        uci_95    = quantile(diff, .975),
        p_gt_0    = mean(diff > 0)
      )
    }
  
  strains <- sort(unique(big_post$strain))   # "20" "24" "483" "K"
  
  pair_mat <- combn(strains, 2)              # six unique pairs
  
  tmax_unscaled_contrasts <- map_dfr(
    seq_len(ncol(pair_mat)),
    \(j) contrast_two(big_post, pair_mat[1, j], pair_mat[2, j])
  )
  
  print(tmax_unscaled_contrasts, digits = 3)   
#--------------------------------------------------------------------------------
#calculate mean difference and confidence intervals for mumax
    contrast_two <- function(data, s1, s2) {
      d1 <- data %>% filter(strain == s1) %>% pull(mumax)
      d2 <- data %>% filter(strain == s2) %>% pull(mumax)
      
      n  <- min(length(d1), length(d2))
      diff <- d1[seq_len(n)] - d2[seq_len(n)]
      
      tibble(
        strain_1  = s1,
        strain_2  = s2,
        mean_diff = mean(diff),
        lci_95    = quantile(diff, .025),
        uci_95    = quantile(diff, .975),
        p_gt_0    = mean(diff > 0)
      )
    }
  
  strains <- sort(unique(big_post$strain))   # "20" "24" "483" "K"
  
  pair_mat <- combn(strains, 2)              # six unique pairs
  
  mumax_unscaled_contrasts <- map_dfr(
    seq_len(ncol(pair_mat)),
    \(j) contrast_two(big_post, pair_mat[1, j], pair_mat[2, j])
  )
  
  print(mumax_unscaled_contrasts, digits = 3)
  
#-------------------------------------------------------------------------------
  #add thermal breadth to these parameters
  
  temp_grid <- seq(0, 45, by = 0.1)       
  
  fits <- list(`20`  = fit_20,
               `24`  = fit_24,
               `483` = fit_483,
               `K`   = fit_K)
  
    big_post <- imap_dfr(
    fits,
    ~ as_draws_df(.x) %>%                     # one row = one posterior draw
      mutate(strain = .y,
             # back-transform the four parameters --------------------
             a     = b_a_Intercept  / 100,
             b     = b_b_Intercept  / 10,
             tmax  = b_tmax_Intercept * 10,
             tmin  = b_tmin_Intercept * 10) %>% 
      # --------------------------------------------------------------
    rowwise() %>% 
      mutate(
       
        opt = list(
          optimise(function(x) norberg_mod_unscaled(x, a, b, tmax, tmin),
                   interval = c(10, 40), maximum = TRUE)
        ),
        Topt     = opt$maximum,
        mumax    = opt$objective,
        thr80    = 0.8 * mumax,
     
        breadth80 = {
          mu_vals <- norberg_mod_unscaled(temp_grid, a, b, tmax, tmin)
          valid_T <- temp_grid[ mu_vals >= thr80 ]
          if(length(valid_T) == 0) NA_real_ else max(valid_T) - min(valid_T)
        }
      ) %>% 
      ungroup() %>% 
      select(strain, breadth80, Topt, mumax,
             starts_with("t"), starts_with("a"), starts_with("b"))
  )
  
    breadth_summary <- big_post %>%
    group_by(strain) %>%
    summarise(
      mean_breadth = mean(breadth80, na.rm = TRUE),
      lci_95       = quantile(breadth80, .025, na.rm = TRUE),
      uci_95       = quantile(breadth80, .975, na.rm = TRUE),
      .groups = "drop"
    )
  
  print(breadth_summary, digits = 3)
  #-------------------------------------------------------------------------------
  #pairwise contrasts for breadth 
 
  contrast_two_breadth <- function(data, s1, s2) {
    d1 <- data %>% filter(strain == s1) %>% pull(breadth80)
    d2 <- data %>% filter(strain == s2) %>% pull(breadth80)
    
    n    <- min(length(d1), length(d2))    
    diff <- d1[seq_len(n)] - d2[seq_len(n)]
    
    tibble(
      strain_1  = s1,
      strain_2  = s2,
      mean_diff = mean(diff),
      lci_95    = quantile(diff, .025),
      uci_95    = quantile(diff, .975),
      p_gt_0    = mean(diff > 0)
    )
  }
  
  strains  <- sort(unique(big_post$strain))
  pair_mat <- combn(strains, 2)
  
  breadth_contrasts <- map_dfr(
    seq_len(ncol(pair_mat)),
    \(j) contrast_two_breadth(big_post, pair_mat[1, j], pair_mat[2, j])
  )
  
  print(breadth_contrasts, digits = 3)

#-------------------------------------------------------------------------------
#calculate Q10 for all strains

  norberg_mod_unscaled <- function(T, a, b, tmax, tmin){
    a * exp(b * T) * (tmax - T) * (T - tmin)
  }
    q10_temps <- list(`K`   = c(6,  10),
                    `24`  = c(5,  10),
                    `483` = c(5,  9),
                    `20`  = c( 9, 19))

    big_post <- imap_dfr(
      fits,                                 # list with elements 20, 24, 483, K
      \(fit, strain){
        as_draws_df(fit) %>%
          mutate(strain = strain,
                
                 a     = b_a_Intercept  / 100,
                 b     = b_b_Intercept  / 10,
                 tmax  = b_tmax_Intercept * 10,
                 tmin  = b_tmin_Intercept * 10) %>%
          rowwise() %>%
          mutate(
           
            Q10_spec = {
              T_pair <- q10_temps[[strain]]       # e.g. c(-1, 9) or c(9, 19)
              r1 <- norberg_mod_unscaled(T_pair[1], a, b, tmax, tmin)
              r2 <- norberg_mod_unscaled(T_pair[2], a, b, tmax, tmin)
              ifelse(r1 <= 0,
                     NA_real_,
                     (r2 / r1)^(10 / diff(T_pair)))
            }
          ) %>%
          ungroup() %>%
          select(strain, Q10_spec, starts_with("t"), starts_with("a"), starts_with("b"))
      }
    )
    
      q10_summary <- big_post %>%
      group_by(strain) %>%
      summarise(
        mean_q10 = mean(Q10_spec, na.rm = TRUE),
        lci_95       = quantile(Q10_spec, .025, na.rm = TRUE),
        uci_95       = quantile(Q10_spec, .975, na.rm = TRUE),
        .groups = "drop"
      )
    
    print(q10_summary, digits = 3)
#-------------------------------------------------------------------------------
    #q10 contrasts

    contrast_two_Q10 <- function(data, s1, s2) {
      d1 <- data %>% filter(strain == s1) %>% pull(Q10_spec)
      d2 <- data %>% filter(strain == s2) %>% pull(Q10_spec)
      
      n    <- min(length(d1), length(d2))    
      diff <- d1[seq_len(n)] - d2[seq_len(n)]
      
      tibble(
        strain_1  = s1,
        strain_2  = s2,
        mean_diff = mean(diff),
        lci_95    = quantile(diff, .025),
        uci_95    = quantile(diff, .975),
        p_gt_0    = mean(diff > 0)
      )
    }
    
    strains  <- sort(unique(big_post$strain))
    pair_mat <- combn(strains, 2)
    
    Q10_contrasts <- map_dfr(
      seq_len(ncol(pair_mat)),
      \(j) contrast_two_Q10(big_post, pair_mat[1, j], pair_mat[2, j])
    )
    
    print(Q10_contrasts, digits = 3)
    