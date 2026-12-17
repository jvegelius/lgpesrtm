############################################################
# Power analysis: LGPE-SRTM vs lp-ntPET
############################################################

library(ggplot2)
library(dplyr)
library(purrr)
library(Matrix)
library(lgpesrtm)

# source("R/lgpe_srtm.R")
# source("R/simulation.R")
# source("R/lpntpet_comparison.R")


############################################################
# LGPE-SRTM Wald test for group-effect functional
############################################################

lgpe_group_pvalue <- function(fit_lgpe) {

  Beta_hat   <- as.vector(fit_lgpe$beta)
  Lambda_inv <- fit_lgpe$lambda_inv
  Sum_xtvx   <- fit_lgpe$sum_xtvx

  M_mat <- Lambda_inv %*% Sum_xtvx

  m <- nrow(fit_lgpe$beta_k2a_mat)
  p <- length(Beta_hat)

  # beta layout:
  # 1 = R1 intercept
  # 2 = k2 intercept
  # 3:(2 + m) = beta_k2a_0(t)
  # (3 + m):(2 + 2m) = beta_k2a_1(t), group effect
  offset <- 2
  idx_group <- offset + m + seq_len(m)

  R <- matrix(0, nrow = m, ncol = p)
  R[cbind(seq_len(m), idx_group)] <- 1

  beta_sub <- R %*% Beta_hat
  V_sub <- R %*% Lambda_inv %*% t(R)

  chi2 <- as.numeric(
    t(beta_sub) %*% solve(V_sub) %*% beta_sub
  )

  df_eff <- sum(diag(R %*% M_mat %*% t(R)))

  pval <- 1 - pchisq(chi2, df_eff)

  pval
  
  #pval <- fit_lgpe$woods$p_vals_woods[2]
  return(pval)
}



perm_group_pvalue <- function(K2a_mat,
                                 group_vec,
                                 n_perm = 1000) {
  
  DF_beta <- as.data.frame(t(K2a_mat))
  names(DF_beta) <- paste0("gamma_hat.", seq_len(ncol(DF_beta)))
  DF_beta$group <- factor(group_vec)
  
  gamma_cols <- grep("^gamma_hat\\.", names(DF_beta), value = TRUE)
  Y <- as.matrix(DF_beta[gamma_cols])
  
  fit_obs <- lm(Y ~ group, data = DF_beta)
  coef_obs <- t(coef(fit_obs))
  
  group_effect_obs <- coef_obs[, 2]
  T_obs <- mean(group_effect_obs^2)
  
  T_perm <- numeric(n_perm)
  
  for (b in seq_len(n_perm)) {
    
    DF_perm <- DF_beta
    DF_perm$group <- sample(DF_beta$group)
    
    fit_perm <- lm(
      as.matrix(DF_perm[gamma_cols]) ~ group,
      data = DF_perm
    )
    
    coef_perm <- t(coef(fit_perm))
    group_effect_perm <- coef_perm[, 2]
    
    T_perm[b] <- mean(group_effect_perm^2)
  }
  
  mean(T_perm >= T_obs)
}

############################################################
# One simulation replication
############################################################
# rep <- 1
# n <- N_vec[1]
# activation_amplitude <- amplitude_vec[1]
# activation_shape <- "gamma"
# n_perm = 1000
run_one_power_replication <- function(rep,
                                      n,
                                      activation_amplitude,
                                      activation_shape = "gamma",
                                      n_perm = 1000) {
  
  message(
    "Starting rep ", rep,
    ", n = ", n,
    ", amplitude = ", activation_amplitude,
    ", shape = ", activation_shape
  )
  
  sim <- simulate_lgpe_pet(
    n = n,
    activation_amplitude = activation_amplitude,
    activation_shape = activation_shape,
    seed = 20280001 +
      100000 * match(activation_shape, c("gamma", "logistic")) +
      1000 * rep +
      10 * n +
      round(1e5 * activation_amplitude)
  )
  
  Data <- sim$df
  IDs <- unique(Data$id)
  time_unique <- sort(unique(Data$time))
  group_vec <- numeric(length(IDs))
  
  ##########################################################
  # Fit LGPE-SRTM
  ##########################################################
  
  message("  Fitting LGPE-SRTM")
  
  fit_lgpe <- fit_lgpe_srtm(
    df       = sim$df,
    predvars = sim$predvars,
    par_in   = sim$par_in,
    estpat   = sim$estpat,
    control  = sim$control
  )
  
  
  p_lgpe_wood <- fit_lgpe$woods$pval[2]
  plot(fit_lgpe$beta_k2a_mat[,2])
  fit_lgpe$beta_k2a_mat[,2]/fit_lgpe$se_beta_k2a_mat[,2]
  fit_lgpe$woods

  ##########################################################
  # Fit lp-ntPET subject by subject
  ##########################################################
  
  message("  Fitting lp-ntPET subjects")
  
  m_lgpe <- nrow(fit_lgpe$beta_k2a_mat)
  ts_lgpe <- fit_lgpe$ts_all
  t_onset <- Data$onset_time[1]
  time_lgpe <- t_onset + ts_lgpe
  
  K2a_lpntPET_mat <- K2a_lgpe_mat <- matrix(
    NA_real_,
    nrow = m_lgpe,
    ncol = length(IDs)
  )
  
  
  for (j in seq_along(IDs)) {
    
    df_j <- Data[Data$id == IDs[j], ]
    group_vec[j] <- df_j$group[1]
    
    m_j <- dim(df_j)[1]
    
    fit_lp <- fit_lpntpet_catalog(
      time    = df_j$time,
      ct      = df_j$ct,
      cr      = df_j$cr,
      t_onset = df_j$onset_time[1],
      weights = 1 / df_j$wt
    )
    
    k2a_lp_full <-
      fit_lp$estimates$k2a +
      fit_lp$estimates$gamma *
      gamma_variate_h(
        time_unique,
        fit_lp$estimates$tD,
        fit_lp$estimates$tP,
        fit_lp$estimates$alpha
      )
    
    K2a_lpntPET_mat[, j] <- approx(
      x = time_unique,
      y = k2a_lp_full,
      xout = time_lgpe,
      rule = 2
    )$y
    
    m <- dim(K2a_lpntPET_mat)[1]
    
    K2a_lgpe_mat[,j] <- as.vector(fit_lgpe$k2a[[j]])[(m_j-m+1):m_j]
  }
  
  p_lpntpet_perm <- perm_group_pvalue(
    K2a_mat = K2a_lpntPET_mat,
    group_vec = group_vec,
    n_perm = n_perm
  )
  
  # p_lgpe_perm <- perm_group_pvalue(
  #   K2a_mat = K2a_lgpe_mat,
  #   group_vec = group_vec,
  #   n_perm = n_perm
  # )
  
  data.frame(
    rep = rep,
    n = n,
    activation_amplitude = activation_amplitude,
    activation_shape = activation_shape,
    method = c("LGPE-SRTM","lp-ntPET"),
    method = c("LGPE-SRTM","lp-ntPET"),
    pvalue = c(p_lgpe_wood, p_lpntpet_perm)
  )
}

############################################################
# Run power simulation in parallel
############################################################

library(future)
library(future.apply)
library(progressr)

#N_vec <- c(20, 30, 50, 75)
N_vec <- c(20,30,50,70)
#N_vec <- c(20,30)
#amplitude_vec <- c(0.004, 0.008, 0.012, 0.016)
amplitude_vec <- c(0.00)

#N_vec <- c(20,30,50)
#amplitude_vec <- c(0.004,0.008)


n_rep <- 500
#n_rep <- 500
n_perm <- 1000

activation_shape <- "gamma"

Ncores <- max(1, parallel::detectCores() - 1)

plan(multisession, workers = Ncores)

handlers(global = TRUE)
handlers("txtprogressbar")

sim_grid <- expand.grid(
  n = N_vec,
  activation_amplitude = amplitude_vec,
  rep = seq_len(n_rep),
  KEEP.OUT.ATTRS = FALSE
)

DF_pvalues <- with_progress({
  
  p <- progressor(along = seq_len(nrow(sim_grid)))
  
  res_list <- future_lapply(
    seq_len(nrow(sim_grid)),
    function(i) {
      
      row_i <- sim_grid[i, ]
      
      res_i <- tryCatch(
        run_one_power_replication(
          rep = row_i$rep,
          n = row_i$n,
          activation_amplitude = row_i$activation_amplitude,
          activation_shape = activation_shape,
          n_perm = n_perm
        ),
        error = function(e) {
          message(
            "FAILED rep ", row_i$rep,
            ", n = ", row_i$n,
            ", amplitude = ", row_i$activation_amplitude,
            ": ", conditionMessage(e)
          )
          
          data.frame(
            rep = row_i$rep,
            n = row_i$n,
            activation_amplitude = row_i$activation_amplitude,
            activation_shape = activation_shape,
            method = c(
              "LGPE-SRTM",
              "lp-ntPET"
            ),
            pvalue = NA_real_
          )
        }
      )
      
      p(sprintf(
        "finished rep %d, n = %d, amplitude = %.3f",
        row_i$rep,
        row_i$n,
        row_i$activation_amplitude
      ))
      
      res_i
    },
    future.seed = TRUE
  )
  
  bind_rows(res_list)
})

plan(sequential)


############################################################
# Compute empirical power
############################################################

DF_Type1 <- DF_pvalues %>%
  group_by(
    n,
    activation_amplitude,
    activation_shape,
    method
  ) %>%
  summarise(
    Power = mean(pvalue < 0.05, na.rm = TRUE),
    Replications = n(),
    SE = sqrt(Power * (1 - Power) / Replications),
    lb = pmax(0, Power - 1.96 * SE),
    ub = pmin(1, Power + 1.96 * SE),
    .groups = "drop"
  ) %>%
  mutate(
    method = factor(
      method,
      levels = c("LGPE-SRTM","lp-ntPET")
    ),
    activation_amplitude_lab = paste0(
      "Activation amplitude = ",
      sprintf("%.3f", activation_amplitude)
    )
  )

#Save
#save(DF_Type1, DF_pvalues, file = "Type1_results.RData")
save.image("Type1_results.RData")

#Load (If I dodn't want to run the entire thing again.)
load("Type1_results.RData")

#######
##TEST Clopper–Pearson CI
power_ci <- function(pvalues) {
  pvalues <- pvalues[!is.na(pvalues)]
  n_rep <- length(pvalues)
  x <- sum(pvalues < 0.05)
  
  if (n_rep == 0) {
    return(tibble(
      Power = NA_real_,
      Replications = 0,
      lower = NA_real_,
      upper = NA_real_
    ))
  }
  
  ci <- binom.test(x, n_rep)$conf.int
  
  tibble(
    Power = x / n_rep,
    Replications = n_rep,
    lower = ci[1],
    upper = ci[2]
  )
}
DF_power <- DF_pvalues %>%
  group_by(
    n,
    activation_amplitude,
    activation_shape,
    method
  ) %>%
  summarise(
    power_ci(pvalue),
    .groups = "drop"
  ) %>%
  mutate(
    method = factor(
      method,
      levels = c(
        "LGPE-SRTM",
        "lp-ntPET"
      )
    ),
    activation_amplitude_lab = paste0(
      "Activation amplitude = ",
      sprintf("%.3f", activation_amplitude)
    )
  )
#END TEST
###########



############################################################
# Plot power
############################################################

p_power <- ggplot(
  DF_power,
  aes(x = n, y = Power, colour = method, group = method)
) +
  geom_hline(
    yintercept = 0.80,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 2,
    linewidth = 0.7
  ) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.4) +
  facet_wrap(~ activation_amplitude_lab, ncol = 2) +
  scale_colour_manual(
    values = c(
      "LGPE-SRTM" = "#F8766D",
      "lp-ntPET" = "#00BFC4"
    )
  ) +
  scale_y_continuous(
    limits = c(0, 1.05),
    breaks = seq(0, 1, by = 0.25)
  ) +
  scale_x_continuous(
    breaks = N_vec
  ) +
  labs(
    #title = "Power as a function of sample size",
    x = "Sample size",
    y = "Power",
    colour = "Method"
  ) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right",
    strip.background = element_rect(
      fill = "grey90",
      colour = "grey30"
    )
  )

p_power


DF_power_plot <- DF_power %>%
  #filter(method != "LGPE-SRTM (Wood)") %>%
  mutate(
    method = recode(
      method,
      "LGPE-SRTM (perm)" = "LGPE-SRTM",
      "lp-ntPET (perm)"  = "lp-ntPET"
    )
  )

p_power_nrm2026 <- ggplot(
  DF_power_plot,
  aes(x = n, y = Power, colour = method, group = method)
) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 2,
    linewidth = 0.7
  ) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.4) +
  facet_wrap(~ activation_amplitude_lab, ncol = 2) +
  scale_colour_manual(
    values = c(
      "LGPE-SRTM" = "#F8766D",
      "lp-ntPET"  = "#00BFC4"
    )
  ) +
  scale_y_continuous(
    limits = c(0, 1.05),
    breaks = seq(0, 1, by = 0.25)
  ) +
  scale_x_continuous(
    breaks = N_vec
  ) +
  labs(
    #title = "Power as a function of sample size",
    x = "Sample size",
    y = "Power",
    colour = "Method"
  ) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    strip.background = element_rect(
      fill = "grey90",
      colour = "grey30"
    )
  )

p_power_nrm2026
############################################################
# Save
############################################################

# ggsave(
#   "power.pdf",
#   p_power_nrm2026,
#   width = 8.5,
#   height = 6.5,
#   device = cairo_pdf
# )



library(dplyr)
library(ggplot2)

type1 <- DF_power %>%
  filter(activation_amplitude == 0) %>%
  mutate(
    activation_shape = factor(
      activation_shape,
      levels = c("gamma", "logistic"),
      labels = c("Gamma", "Logistic")
    )
  )

ggplot(
  type1,
  aes(
    x = n,
    y = Power,
    colour = method,
    group = method
  )
) +
  # Nominal Type I error rate
  geom_hline(
    yintercept = 0.05,
    linetype = "dashed",
    colour = "black"
  ) +
  
  # 95% binomial confidence intervals
  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper,
      fill = method
    ),
    alpha = 0.15,
    colour = NA
  ) +
  
  # Estimated Type I error
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  
  # Separate Gamma and Logistic panels
  facet_wrap(
    ~ activation_shape,
    nrow = 1,
    labeller = label_both
  ) +
  
  scale_x_continuous(
    breaks = c(20, 30, 50, 70)
  ) +
  scale_y_continuous(
    limits = c(0, 0.18),
    breaks = seq(0, 0.15, by = 0.05)
  ) +
  
  labs(
    x = "Sample size",
    y = "Empirical Type I error rate",
    colour = "Method",
    fill = "Method"
  ) +
  
  theme_bw() +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold")
  )



GGP_type1 <- ggplot(
  DF_power,
  aes(x = factor(n), y = Power, colour = method)
) +
  geom_hline(
    yintercept = 0.05,
    linetype = "dashed",
    colour = "black"
  ) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    position = position_dodge(width = 0.6),
    width = 0.15
  ) +
  geom_point(
    position = position_dodge(width = 0.6),
    size = 2.5
  ) +
  # facet_wrap(
  #   ~ activation_shape,
  #   nrow = 1,
  #   labeller = label_both
  # ) +
  coord_cartesian(ylim = c(0, 0.18)) +
  labs(
    x = "Sample size",
    y = "Empirical Type I error rate",
    colour = "Method"
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom"
  )

GGP_type1

ggsave(
  "type1error.pdf",
  GGP_type1,
  width = 6.5,
  height = 4.5,
  device = cairo_pdf
)



