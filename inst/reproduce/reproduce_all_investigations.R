############################################################
# Parallel functional coverage and performance simulation
############################################################

library(ggplot2)
library(dplyr)
library(Matrix)
library(future)
library(future.apply)
library(progressr)
library(tidyr)
library(gridExtra)
library(lgpesrtm)

#source("R/lgpe_srtm.R")
#source("R/simulation.R")
#source("R/simulation_test.R")
#source("R/lpntpet_comparison.R")

N <- 50
n_rep <- 20
Activation_Amplitude <- 0.05

############################################################
# Fit LGPE-SRTM and lp-ntPET, extract subject trajectories
############################################################
# sim <- sim_gamma
# activation_shape_label <- "Gamma"
fit_and_extract_k2a <- function(sim, activation_shape_label) {
  
  fit_lgpe <- fit_lgpe_srtm(
    df       = sim$df,
    predvars = sim$predvars,
    par_in   = sim$par_in,
    estpat   = sim$estpat,
    control  = sim$control
  )
  
  Data <- sim$df
  IDs <- unique(Data$id)
  Nsubj <- length(IDs)
  time_unique <- sort(unique(Data$time))
  T_onset <- Data$onset_time[1]
  
  lpntpet_fits <- vector("list", Nsubj)
  
  for (j in seq_along(IDs)) {
    df_j <- Data[Data$id == IDs[j], ]
    
    lpntpet_fits[[j]] <- fit_lpntpet_catalog(
      time    = df_j$time,
      ct      = df_j$ct,
      cr      = df_j$cr,
      t_onset = df_j$onset_time[1],
      weights = 1 / df_j$wt
    )
  }
  
  DF_k2a <- bind_rows(lapply(seq_along(IDs), function(j) {
    
    df_j <- Data[Data$id == IDs[j], ]
    fit_j <- lpntpet_fits[[j]]
    
    k2a_lpntpet <- fit_j$estimates$k2a +
      fit_j$estimates$gamma *
      gamma_variate_h(
        time_unique,
        fit_j$estimates$tD,
        fit_j$estimates$tP,
        fit_j$estimates$alpha
      )
    
    bind_rows(
      data.frame(
        id = IDs[j],
        time = df_j$time,
        value = sim$truth$k2a[[j]],
        method = "True",
        group = df_j$group[1],
        activation_shape = activation_shape_label
      ),
      data.frame(
        id = IDs[j],
        time = df_j$time,
        value = fit_lgpe$k2a[[j]],
        method = "LGPE-SRTM",
        group = df_j$group[1],
        activation_shape = activation_shape_label
      ),
      data.frame(
        id = IDs[j],
        time = df_j$time,
        value = k2a_lpntpet,
        method = "lp-ntPET",
        group = df_j$group[1],
        activation_shape = activation_shape_label
      )
    )
  }))
  
  DF_true_mean <- expand.grid(
    time = time_unique,
    group = c(0, 1),
    method = c("True", "LGPE-SRTM", "lp-ntPET"),
    activation_shape = activation_shape_label
  ) %>%
    mutate(
      true_value = ifelse(
        group == 0,
        sim$truth$beta_k2a_0,
        sim$truth$beta_k2a_0 + sim$truth$beta_k2a_1
      )
    )
  
  list(
    subj = DF_k2a,
    true_mean = DF_true_mean,
    onset = T_onset,
    fit_lgpe = fit_lgpe,
    lpntpet_fits = lpntpet_fits
  )
}

############################################################
# Helper: construct beta summaries for one shape
############################################################

make_shape_results <- function(sim, res, shape_label) {
  
  DF <- sim$df
  IDs <- unique(DF$id)
  time_unique <- sort(unique(DF$time))
  T_onset <- DF$onset_time[1]
  
  post_idx <- which(time_unique > T_onset - 1)
  Times_post <- time_unique[post_idx]
  M <- length(Times_post)
  
  ##########################################################
  # Truth
  ##########################################################
  
  DF_true_beta0 <- data.frame(
    activation_shape = shape_label,
    method = "True",
    group = "Control",
    beta = sim$truth$beta_k2a_0[post_idx],
    se = 0,
    time = Times_post
  )
  
  DF_true_beta1 <- data.frame(
    activation_shape = shape_label,
    method = "True",
    group = "Activation",
    beta = sim$truth$beta_k2a_1[post_idx],
    se = 0,
    time = Times_post
  )
  
  DF_true <- bind_rows(DF_true_beta0, DF_true_beta1)
  
  ##########################################################
  # LGPE-SRTM
  ##########################################################
  
  DF_lgpe_beta0 <- data.frame(
    activation_shape = shape_label,
    method = "LGPE-SRTM",
    group = "Control",
    beta = res$fit_lgpe$beta_k2a_mat[, 1],
    se = res$fit_lgpe$se_beta_k2a_mat[, 1],
    time = Times_post
  )
  
  DF_lgpe_beta1 <- data.frame(
    activation_shape = shape_label,
    method = "LGPE-SRTM",
    group = "Activation",
    beta = res$fit_lgpe$beta_k2a_mat[, 2],
    se = res$fit_lgpe$se_beta_k2a_mat[, 2],
    time = Times_post
  )
  
  DF_lgpe <- bind_rows(DF_lgpe_beta0, DF_lgpe_beta1)
  
  ##########################################################
  # lp-ntPET
  ##########################################################
  
  DF_lp <- res$subj %>%
    filter(method == "lp-ntPET")
  
  k2a_g0_mat <- DF_lp %>%
    filter(group == 0) %>%
    arrange(id, time) %>%
    group_by(id) %>%
    summarise(k2a = list(value), .groups = "drop") %>%
    pull(k2a) %>%
    do.call(rbind, .)
  
  k2a_g1_mat <- DF_lp %>%
    filter(group == 1) %>%
    arrange(id, time) %>%
    group_by(id) %>%
    summarise(k2a = list(value), .groups = "drop") %>%
    pull(k2a) %>%
    do.call(rbind, .)
  
  n0 <- nrow(k2a_g0_mat)
  n1 <- nrow(k2a_g1_mat)
  
  beta0 <- colMeans(k2a_g0_mat, na.rm = TRUE)[post_idx]
  beta1 <- colMeans(k2a_g1_mat, na.rm = TRUE)[post_idx] -
    colMeans(k2a_g0_mat, na.rm = TRUE)[post_idx]
  
  se_beta0 <- sqrt(diag(cov(k2a_g0_mat[, post_idx])) / n0)
  se_beta1 <- sqrt(
    diag(cov(k2a_g0_mat[, post_idx])) / n0 +
      diag(cov(k2a_g1_mat[, post_idx])) / n1
  )
  
  DF_lp_beta0 <- data.frame(
    activation_shape = shape_label,
    method = "lp-ntPET",
    group = "Control",
    beta = beta0,
    se = se_beta0,
    time = Times_post
  )
  
  DF_lp_beta1 <- data.frame(
    activation_shape = shape_label,
    method = "lp-ntPET",
    group = "Activation",
    beta = beta1,
    se = se_beta1,
    time = Times_post
  )
  
  DF_lpntpet <- bind_rows(DF_lp_beta0, DF_lp_beta1)
  
  ##########################################################
  # Individual trajectory errors (post-onset grid)
  ##########################################################
  
  DF_subject_performance <- res$subj %>%
    filter(time %in% Times_post) %>%
    select(id, time, method, value) %>%
    pivot_wider(names_from = method, values_from = value) %>%
    pivot_longer(
      cols = c("LGPE-SRTM", "lp-ntPET"),
      names_to = "method",
      values_to = "estimate"
    ) %>%
    transmute(
      activation_shape = shape_label,
      id,
      time,
      method,
      estimate,
      truth = True,
      error = estimate - truth,
      sqerr = error^2
    )
  
  ##########################################################
  # Subject- and population-level scalar errors
  ##########################################################
  
  r1_lp <- vapply(
    res$lpntpet_fits,
    function(x) as.numeric(x$estimates$R1),
    numeric(1)
  )
  k2_lp <- vapply(
    res$lpntpet_fits,
    function(x) as.numeric(x$estimates$k2),
    numeric(1)
  )
  k2a0_lp <- vapply(
    res$lpntpet_fits,
    function(x) as.numeric(x$estimates$k2a),
    numeric(1)
  )
  
  r1_lgpe <- as.numeric(res$fit_lgpe$r1)
  k2_lgpe <- as.numeric(res$fit_lgpe$k2)
  k2a0_lgpe <- vapply(
    res$fit_lgpe$k2a,
    function(x) as.numeric(x[1]),
    numeric(1)
  )
  
  r1_true <- as.numeric(sim$r1_true)
  k2_true <- as.numeric(sim$k2_true)
  k2a0_true <- vapply(
    sim$truth$k2a,
    function(x) as.numeric(x[1]),
    numeric(1)
  )
  
  make_subject_scalar_rows <- function(
    method, r1_estimate, k2_estimate, k2a0_estimate
  ) {
    bind_rows(
      data.frame(
        activation_shape = shape_label,
        level = "Individual",
        id = IDs,
        method = method,
        parameter = "R1",
        estimate = r1_estimate,
        truth = r1_true
      ),
      data.frame(
        activation_shape = shape_label,
        level = "Individual",
        id = IDs,
        method = method,
        parameter = "k2",
        estimate = k2_estimate,
        truth = k2_true
      ),
      data.frame(
        activation_shape = shape_label,
        level = "Individual",
        id = IDs,
        method = method,
        parameter = "k2a0",
        estimate = k2a0_estimate,
        truth = k2a0_true
      )
    )
  }
  
  DF_scalar_individual <- bind_rows(
    make_subject_scalar_rows(
      "LGPE-SRTM", r1_lgpe, k2_lgpe, k2a0_lgpe
    ),
    make_subject_scalar_rows(
      "lp-ntPET", r1_lp, k2_lp, k2a0_lp
    )
  ) %>%
    mutate(
      se = NA_real_,
      lower = NA_real_,
      upper = NA_real_,
      covered = NA,
      error = estimate - truth,
      sqerr = error^2
    )
  
  safe_se <- function(x) {
    if (sum(is.finite(x)) < 2L) return(NA_real_)
    sd(x, na.rm = TRUE) / sqrt(sum(is.finite(x)))
  }
  
  DF_scalar_population <- bind_rows(
    data.frame(
      method = "LGPE-SRTM",
      parameter = c("R1", "k2", "k2a0"),
      estimate = c(
        res$fit_lgpe$beta_r1,
        res$fit_lgpe$beta_k2,
        res$fit_lgpe$beta_k2a[1]
      ),
      se = c(
        res$fit_lgpe$se_beta_r1,
        res$fit_lgpe$se_beta_k2,
        res$fit_lgpe$se_beta_k2a[1]
      )
    ),
    data.frame(
      method = "lp-ntPET",
      parameter = c("R1", "k2", "k2a0"),
      estimate = c(
        mean(r1_lp, na.rm = TRUE),
        mean(k2_lp, na.rm = TRUE),
        mean(k2a0_lp, na.rm = TRUE)
      ),
      se = c(safe_se(r1_lp), safe_se(k2_lp), safe_se(k2a0_lp))
    )
  ) %>%
    mutate(
      activation_shape = shape_label,
      level = "Population",
      id = NA,
      truth = case_when(
        parameter == "R1" ~ as.numeric(sim$beta_r1_true),
        parameter == "k2" ~ as.numeric(sim$beta_k2_true),
        parameter == "k2a0" ~ as.numeric(sim$beta_k2a_0_true[1])
      ),
      lower = estimate - 1.96 * se,
      upper = estimate + 1.96 * se,
      covered = lower <= truth & upper >= truth,
      error = estimate - truth,
      sqerr = error^2
    ) %>%
    select(
      activation_shape, level, id, method, parameter,
      estimate, truth, se, lower, upper, covered, error, sqerr
    )
  
  list(
    true = DF_true,
    lgpe = DF_lgpe,
    lpntpet = DF_lpntpet,
    subject_performance = DF_subject_performance,
    scalar = bind_rows(DF_scalar_individual, DF_scalar_population)
  )
}

############################################################
# One independent replication
############################################################

run_one_rep <- function(rep) {
  
  message("Starting replication ", rep)
  
  sim_gamma <- simulate_lgpe_pet(
    n = N,
    activation_amplitude = Activation_Amplitude,
    activation_shape = "gamma",
    seed = 20260561 + 100 * rep
  )
  
  sim_logistic <- simulate_lgpe_pet(
    n = N,
    activation_amplitude = Activation_Amplitude,
    activation_shape = "logistic",
    seed = 20260560 + 100 * rep
  )
  
  res_gamma <- fit_and_extract_k2a(sim_gamma, "Gamma")
  res_logistic <- fit_and_extract_k2a(sim_logistic, "Logistic")
  
  out_gamma <- make_shape_results(sim_gamma, res_gamma, "Gamma")
  out_logistic <- make_shape_results(sim_logistic, res_logistic, "Logistic")
  
  DF_true <- bind_rows(out_gamma$true, out_logistic$true)
  DF_lgpe <- bind_rows(out_gamma$lgpe, out_logistic$lgpe)
  DF_lpntpet <- bind_rows(out_gamma$lpntpet, out_logistic$lpntpet)
  
  DF_plot <- bind_rows(
    DF_lgpe,
    DF_lpntpet,
    DF_true
  ) %>%
    mutate(
      lower = beta - 1.96 * se,
      upper = beta + 1.96 * se,
      activation_shape = factor(
        activation_shape,
        levels = c("Gamma", "Logistic")
      ),
      group = factor(
        group,
        levels = c("Control", "Activation")
      ),
      method = factor(
        method,
        levels = c("True", "LGPE-SRTM", "lp-ntPET")
      )
    ) %>%
    arrange(activation_shape, group, time, method)
  
  DF_true_cov <- DF_plot %>% filter(method == "True")
  DF_lgpe_cov <- DF_plot %>% filter(method == "LGPE-SRTM")
  DF_lp_cov <- DF_plot %>% filter(method == "lp-ntPET")
  
  Cover_lgpe <- with(
    DF_lgpe_cov,
    DF_true_cov$beta > lower & DF_true_cov$beta < upper
  )
  
  Cover_lpntpet <- with(
    DF_lp_cov,
    DF_true_cov$beta > lower & DF_true_cov$beta < upper
  )
  
  # Pointwise errors for the estimated group activation effect beta_1(t).
  DF_group_performance <- bind_rows(
    out_gamma$lgpe,
    out_gamma$lpntpet,
    out_logistic$lgpe,
    out_logistic$lpntpet
  ) %>%
    filter(group == "Activation") %>%
    left_join(
      DF_true %>%
        filter(group == "Activation") %>%
        transmute(activation_shape, time, truth = beta),
      by = c("activation_shape", "time")
    ) %>%
    transmute(
      activation_shape,
      time,
      method,
      estimate = beta,
      truth,
      error = estimate - truth,
      sqerr = error^2
    )
  
  DF_subject_performance <- bind_rows(
    out_gamma$subject_performance,
    out_logistic$subject_performance
  )
  
  DF_scalar <- bind_rows(out_gamma$scalar, out_logistic$scalar)
  
  list(
    rep = rep,
    Cover_lgpe = Cover_lgpe,
    Cover_lpntpet = Cover_lpntpet,
    DF_plot = DF_plot,
    group_performance = DF_group_performance,
    subject_performance = DF_subject_performance,
    scalar = DF_scalar
  )
}

############################################################
# Run replications in parallel
############################################################

Ncores <- max(1, parallel::detectCores() - 1)

plan(multisession, workers = Ncores)

handlers(global = TRUE)
handlers("txtprogressbar")

res_list <- with_progress({
  
  p <- progressor(along = seq_len(n_rep))
  
  future_lapply(
    seq_len(n_rep),
    function(rep) {
      
      out <- tryCatch(
        {
          message("Starting replication ", rep)
          run_one_rep(rep)
        },
        error = function(e) {
          message("Replication ", rep, " failed: ", conditionMessage(e))
          
          list(
            rep = rep,
            error = TRUE,
            message = conditionMessage(e)
          )
        }
      )
      
      p(sprintf("finished replication %d", rep))
      out
    },
    future.seed = TRUE
  )
})

plan(sequential)

# Retain only successful replications. The replication number is attached to
# every performance row so that summaries can preserve the replication level.
res_list <- Filter(
  function(x) is.null(x$error) && !is.null(x$DF_plot),
  res_list
)

if (!length(res_list)) {
  stop("All simulation replications failed.")
}

add_rep <- function(x, component) {
  x[[component]] %>% mutate(rep = x$rep, .before = 1)
}

DF_group_raw <- bind_rows(lapply(
  res_list, add_rep, component = "group_performance"
))

DF_subject_raw <- bind_rows(lapply(
  res_list, add_rep, component = "subject_performance"
))

DF_scalar_raw <- bind_rows(lapply(
  res_list, add_rep, component = "scalar"
))

############################################################
# Combine coverage results
############################################################

Cover_lgpe_mat <- do.call(
  rbind,
  lapply(res_list, `[[`, "Cover_lgpe")
)

Cover_lpntpet_mat <- do.call(
  rbind,
  lapply(res_list, `[[`, "Cover_lpntpet")
)

colMeans(Cover_lpntpet_mat)
colMeans(Cover_lgpe_mat)

mean(Cover_lpntpet_mat)
mean(Cover_lgpe_mat)




############################################################
# Coverage proportions over time with 95% binomial CIs
############################################################

library(dplyr)
library(ggplot2)

# Use one DF_plot object to recover the ordering of columns
DF_ref <- res_list[[1]]$DF_plot %>%
  filter(method == "True") %>%
  arrange(activation_shape, group, time)

coverage_ci <- function(Cover_mat, method_name, DF_ref) {
  
  n_rep <- nrow(Cover_mat)
  x <- colSums(Cover_mat, na.rm = TRUE)
  p_hat <- x / n_rep
  
  ci <- binom.test(0, 1)$conf.int # placeholder
  
  #Clopper–Pearson interval
  ci_mat <- t(vapply(
    x,
    function(xx) {
      binom.test(xx, n_rep)$conf.int
    },
    numeric(2)
  ))
  
  DF_ref %>%
    transmute(
      activation_shape,
      group,
      time,
      method = method_name,
      coverage = p_hat,
      lower = ci_mat[, 1],
      upper = ci_mat[, 2]
    )
}

DF_coverage <- bind_rows(
  coverage_ci(Cover_lgpe_mat, "LGPE-SRTM", DF_ref),
  coverage_ci(Cover_lpntpet_mat, "lp-ntPET", DF_ref)
) %>%
  mutate(
    method = factor(method, levels = c("LGPE-SRTM", "lp-ntPET")),
    activation_shape = factor(activation_shape, levels = c("Gamma", "Logistic")),
    group = factor(group, levels = c("Control", "Activation"))
  )

############################################################
# Functional RMSE and bias summaries
############################################################

# Group-level beta_1(t): one error per replication, method, shape and time.
DF_group_performance <- DF_group_raw %>%
  group_by(activation_shape, method, time) %>%
  summarise(
    RMSE = sqrt(mean(sqerr, na.rm = TRUE)),
    Bias = mean(error, na.rm = TRUE),
    SD = sd(error, na.rm = TRUE),
    n_rep = sum(is.finite(error)),
    .groups = "drop"
  )

# Individual trajectories: first summarise across subjects within each
# replication, then average those replication-level summaries.
DF_subject_rep <- DF_subject_raw %>%
  group_by(rep, activation_shape, method, time) %>%
  summarise(
    RMSE_rep = sqrt(mean(sqerr, na.rm = TRUE)),
    Bias_rep = mean(error, na.rm = TRUE),
    SD_rep = sd(error, na.rm = TRUE),
    n_subjects = sum(is.finite(error)),
    .groups = "drop"
  )

DF_subject_performance <- DF_subject_rep %>%
  group_by(activation_shape, method, time) %>%
  summarise(
    RMSE = mean(RMSE_rep, na.rm = TRUE),
    Bias = mean(Bias_rep, na.rm = TRUE),
    SD = mean(SD_rep, na.rm = TRUE),
    RMSE_between_rep_SD = sd(RMSE_rep, na.rm = TRUE),
    Bias_between_rep_SD = sd(Bias_rep, na.rm = TRUE),
    n_rep = sum(is.finite(RMSE_rep)),
    .groups = "drop"
  )

############################################################
# Scalar performance table
############################################################

safe_cor <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  if (sum(keep) < 3L ||
      sd(x[keep]) == 0 ||
      sd(y[keep]) == 0) {
    return(NA_real_)
  }
  cor(x[keep], y[keep])
}

DF_scalar_population <- DF_scalar_raw %>%
  filter(level == "Population") %>%
  group_by(activation_shape, method, parameter) %>%
  summarise(
    RMSE = sqrt(mean(sqerr, na.rm = TRUE)),
    Bias = mean(error, na.rm = TRUE),
    SD = sd(error, na.rm = TRUE),
    Coverage = mean(covered, na.rm = TRUE),
    Correlation = NA_real_,
    n_rep = sum(is.finite(error)),
    .groups = "drop"
  ) %>%
  mutate(level = "Population", .before = 1)

DF_scalar_individual_rep <- DF_scalar_raw %>%
  filter(level == "Individual") %>%
  group_by(rep, activation_shape, method, parameter) %>%
  summarise(
    RMSE_rep = sqrt(mean(sqerr, na.rm = TRUE)),
    Bias_rep = mean(error, na.rm = TRUE),
    SD_rep = sd(error, na.rm = TRUE),
    Correlation_rep = safe_cor(estimate, truth),
    .groups = "drop"
  )

DF_scalar_individual <- DF_scalar_individual_rep %>%
  group_by(activation_shape, method, parameter) %>%
  summarise(
    RMSE = mean(RMSE_rep, na.rm = TRUE),
    Bias = mean(Bias_rep, na.rm = TRUE),
    SD = mean(SD_rep, na.rm = TRUE),
    Coverage = NA_real_,
    Correlation = mean(Correlation_rep, na.rm = TRUE),
    n_rep = sum(is.finite(RMSE_rep)),
    .groups = "drop"
  ) %>%
  mutate(level = "Individual", .before = 1)

DF_scalar_performance <- bind_rows(
  DF_scalar_population,
  DF_scalar_individual
) %>%
  mutate(
    activation_shape = factor(
      activation_shape,
      levels = c("Gamma", "Logistic")
    ),
    method = factor(
      method,
      levels = c("LGPE-SRTM", "lp-ntPET")
    ),
    parameter = factor(
      parameter,
      levels = c("R1", "k2", "k2a0")
    ),
    level = factor(
      level,
      levels = c("Population", "Individual")
    )
  ) %>%
  arrange(level, activation_shape, parameter, method)

performance_results <- list(
  coverage = DF_coverage,
  group_functional = DF_group_performance,
  subject_functional = DF_subject_performance,
  scalar = DF_scalar_performance,
  raw = list(
    group = DF_group_raw,
    subject = DF_subject_raw,
    scalar = DF_scalar_raw
  )
)

method_cols <- c(
  "LGPE-SRTM" = "#F8766D",
  "lp-ntPET"  = "#00BFC4"
)

#Save
# save(DF_coverage, file = "coverage_results.RData")
# saveRDS(performance_results, file = "functional_performance_results.rds")
# write.csv(
#   DF_scalar_performance,
#   file = "scalar_performance_table.csv",
#   row.names = FALSE
# )

save.image("investigations_results.RData")

#Load (If I dodn't want to run the entire thing again.)
load("investigations_results.RData")

p_coverage <- ggplot(
  DF_coverage,
  aes(x = time, y = coverage, colour = method, fill = method)
) +
  geom_hline(
    yintercept = 0.95,
    linetype = "dashed",
    colour = "grey30"
  ) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.20,
    colour = NA
  ) +
  geom_line(linewidth = 0.9) +
  facet_grid(group ~ activation_shape) +
  scale_colour_manual(values = method_cols) +
  scale_fill_manual(values = method_cols) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Time (min)",
    y = "Coverage probability",
    colour = "Method",
    fill = "Method"
  ) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    strip.background = element_rect(
      fill = "grey90",
      colour = "grey30"
    )
  )

p_coverage



#Only activation

DF_coverage_act <- DF_coverage[DF_coverage$group=="Activation",]

p_coverage_act <- ggplot(
  DF_coverage_act,
  aes(x = time, y = coverage, colour = method, fill = method)
) +
  geom_hline(
    yintercept = 0.95,
    linetype = "dashed",
    colour = "grey30"
  ) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.20,
    colour = NA
  ) +
  geom_line(linewidth = 0.9) +
  facet_wrap(
    ~ activation_shape,
    labeller = labeller(
      activation_shape = c(
        Gamma = "True activation shape: Gamma",
        Logistic = "True activation shape: Logistic"
      )
    )
  ) +
  scale_colour_manual(values = method_cols) +
  scale_fill_manual(values = method_cols) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = expression(
      "Pointwise coverage of 95% confidence intervals for the activation effect " * beta[1](t)
    ),
    x = "Time (min)",
    y = "Coverage probability",
    colour = "Method",
    fill = "Method"
  ) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    strip.background = element_rect(
      fill = "grey90",
      colour = "grey30"
    )
  )

p_coverage_act


ggsave(
  "coverage.pdf",
  p_coverage_act,
  width = 8.5,
  height = 6.5,
  device = cairo_pdf
)

############################################################
# Functional performance figures
############################################################

shape_labeller <- labeller(
  activation_shape = c(
    Gamma = "True activation shape: Gamma",
    Logistic = "True activation shape: Logistic"
  )
)

performance_theme <- theme_bw(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    strip.background = element_rect(
      fill = "grey90",
      colour = "grey30"
    )
  )

DF_group_plot <- DF_group_performance %>%
  select(activation_shape, method, time, RMSE, Bias) %>%
  pivot_longer(
    cols = c(RMSE, Bias),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(metric = factor(metric, levels = c("RMSE", "Bias")))

p_group_performance <- ggplot(
  DF_group_plot,
  aes(x = time, y = value, colour = method)
) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_line(linewidth = 0.9) +
  facet_grid(
    metric ~ activation_shape,
    scales = "free_y",
    labeller = shape_labeller
  ) +
  scale_colour_manual(values = method_cols) +
  labs(
    title = expression(
      "Group-level recovery of the activation effect " * beta[1](t)
    ),
    x = "Time (min)",
    y = NULL,
    colour = "Method"
  ) +
  performance_theme

DF_subject_plot <- bind_rows(
  DF_subject_performance %>%
    transmute(
      activation_shape, method, time,
      metric = "RMSE", value = RMSE,
      between_rep_SD = RMSE_between_rep_SD
    ),
  DF_subject_performance %>%
    transmute(
      activation_shape, method, time,
      metric = "Bias", value = Bias,
      between_rep_SD = Bias_between_rep_SD
    )
) %>%
  mutate(
    metric = factor(metric, levels = c("RMSE", "Bias")),
    lower = value - between_rep_SD,
    upper = value + between_rep_SD
  )

p_subject_performance <- ggplot(
  DF_subject_plot,
  aes(x = time, y = value, colour = method, fill = method)
) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.20,
    colour = NA
  ) +
  geom_line(linewidth = 0.9) +
  facet_grid(
    metric ~ activation_shape,
    scales = "free_y",
    labeller = shape_labeller
  ) +
  scale_colour_manual(values = method_cols) +
  scale_fill_manual(values = method_cols) +
  labs(
    title = expression(
      "Subject-level recovery of individual " * k[2*a](t) * " trajectories"
    ),
    x = "Time (min)",
    y = NULL,
    colour = "Method",
    fill = "Method"
  ) +
  performance_theme

write.csv(
  DF_group_performance,
  file = "group_functional_performance.csv",
  row.names = FALSE
)
write.csv(
  DF_subject_performance,
  file = "subject_functional_performance.csv",
  row.names = FALSE
)

ggsave(
  "group_perform_metrics.pdf",
  p_group_performance,
  width = 8.5,
  height = 6.5,
  device = cairo_pdf
)
ggsave(
  "subject_perform_metrics.pdf",
  p_subject_performance,
  width = 8.5,
  height = 6.5,
  device = cairo_pdf
)

p_coverage_act
p_group_performance
p_subject_performance
DF_scalar_performance
DF_scalar_individual

DF_scalar_population
library(xtable)
xtable(DF_scalar_population)

DF_scalar_population_present <- DF_scalar_population %>% select(activation_shape,method,parameter,Bias,RMSE,Coverage)

xtable(DF_scalar_population_present,digits=3)

library(gridExtra)

p_combined <- grid.arrange(
  p_group_performance,
  p_subject_performance,
  ncol = 1
)

# p_combined_2 <- grid.arrange(
#   p_group_performance,
#   p_subject_performance,
#   p_coverage_act,
#   ncol = 1
# )

ggsave(
  filename = "functional_performance_combined.pdf",
  plot = p_combined,
  width = 8.5,
  height = 12,
  device = cairo_pdf
)

# ggsave(
#   filename = "functional_performance_combined_2.pdf",
#   plot = p_combined_2,
#   width = 8.5,
#   height = 15,
#   device = cairo_pdf
# )


