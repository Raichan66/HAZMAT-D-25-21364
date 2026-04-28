############################################################
## Uncertainty & Identifiability Analysis
############################################################

## 0) Packages
.req_pkgs <- c(
  "mrgsolve","magrittr","dplyr","tidyr","ggplot2","FME",
  "minpack.lm","readr","purrr","gridExtra","ggExtra","stringr",
  "patchwork","future.apply","reshape2","tibble"
)
for(p in .req_pkgs){
  if(!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

plan(multisession, workers = parallel::detectCores())

## 1) Load saved inputs
.input_file <- "Uncertainty & Identifiability_Inputs_CD1MalePBPK.RData"
stopifnot(file.exists(.input_file))
load(.input_file)

message("=== Loaded inputs from: ", .input_file, " ===")

############################################################
## 10) Uncertainty & Identifiability
############################################################

## 10.0 Settings
set.seed(20251224)

DO_BOOTSTRAP <- TRUE
DO_PROFILE   <- TRUE
DO_CORR      <- TRUE

N_BOOT          <- 200
BOOT_MAXITER   <- 400
BOOT_NPRINT    <- 0
BOOT_JITTER_SD <- 0.05

QUIET_CONSOLE <- TRUE

.cmsg <- function(...){ if(!QUIET_CONSOLE) cat(...) }
.cprint <- function(x){ if(!QUIET_CONSOLE) print(x) }

key_params <- c(
  "Vmax_baso_invitro","Km_baso",
  "Vmax_apical_invitro","Km_apical",
  "RAFbaso","RAFapi","Free","KeffluxC"
)
key_params <- intersect(key_params, names(theta0))

## 10.1 Parameter correlation
if(DO_CORR){

  cov_mat <- NULL
  if(!is.null(fit_sum$summary) && !is.null(fit_sum$summary$cov.scaled)){
    cov_mat <- fit_sum$summary$cov.scaled
  } else if(!is.null(fit$covar)){
    cov_mat <- fit$covar
  }

  if(!is.null(cov_mat)){
    cor_mat <- stats::cov2cor(cov_mat)

    readr::write_csv(
      as.data.frame(cor_mat) %>% tibble::rownames_to_column("Parameter"),
      "Identifiability_CorrelationMatrix_LogSpace.csv"
    )

    cor_key <- cor_mat[key_params, key_params, drop = FALSE]
    cor_m   <- reshape2::melt(cor_key, varnames = c("Par1","Par2"),
                              value.name = "Correlation")

    p_cor <- ggplot(cor_m, aes(Par1, Par2, fill = Correlation)) +
      geom_tile() +
      scale_fill_gradient2(limits = c(-1,1)) +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            panel.grid = element_blank()) +
      labs(title = "Parameter correlation (log-scale)",
           x = NULL, y = NULL)

    ggsave("Identifiability_CorrelationHeatmap_KeyParams.tiff",
           p_cor, width = 7, height = 6, dpi = 300)
  }
}

## 10.2 Bootstrap uncertainty (2.5–97.5%)
.check_matrix_sufficiency <- function(dat){
  dat %>%
    filter(Time > 0) %>%
    group_by(Matrix) %>%
    summarise(
      n_pts = n(),
      n_unique_time = n_distinct(Time),
      .groups = "drop"
    )
}

.bootstrap_one_dataset_stratified <- function(dat){
  dat %>%
    group_by(Matrix) %>%
    slice_sample(replace = TRUE) %>%
    ungroup() %>%
    arrange(Matrix, Time)
}

.bootstrap_one_dataset_residual <- function(dat, theta_log_best){

  dat_use <- dat %>% arrange(Matrix, Time)
  pred_df <- pred_cd1(theta_log_best, samp_times = sort(unique(dat_use$Time)))

  pred_long <- pred_df %>%
    pivot_longer(-Time, names_to = "Matrix", values_to = "Pred")

  dat_join <- dat_use %>%
    left_join(pred_long, by = c("Time","Matrix")) %>%
    mutate(Resid = Conc - Pred)

  if(any(!is.finite(dat_join$Pred))){
    return(dat_use)
  }

  dat_join %>%
    group_by(Matrix) %>%
    mutate(Resid_star = sample(Resid, size = n(), replace = TRUE)) %>%
    ungroup() %>%
    mutate(Conc = Pred + Resid_star) %>%
    select(Time, Matrix, Conc, everything())
}

.make_cost_from_dat <- function(dat_boot){

  obs_list_boot <- dat_boot %>% filter(Time > 0) %>% split(.$Matrix)

  function(theta_log){

    pred_df <- pred_cd1(theta_log, samp_times = sort(unique(dat_boot$Time)))
    mats <- intersect(names(obs_list_boot), colnames(pred_df))
    if(length(mats) == 0) stop("No common matrices.")

    cost <- NULL
    for(m in mats){

      mdl <- pred_df %>%
        select(Time, !!sym(m)) %>%
        rename(obsvar = !!sym(m)) %>%
        arrange(Time) %>%
        distinct(Time, .keep_all = TRUE) %>%
        filter(is.finite(obsvar)) %>%
        mutate(Time = as.numeric(Time), obsvar = as.numeric(obsvar)) %>%
        as.data.frame()

      obs <- obs_list_boot[[m]] %>%
        select(Time, Conc) %>%
        rename(obsvar = Conc) %>%
        arrange(Time) %>%
        distinct(Time, .keep_all = TRUE) %>%
        filter(is.finite(obsvar)) %>%
        mutate(Time = as.numeric(Time), obsvar = as.numeric(obsvar)) %>%
        as.data.frame()

      if(nrow(mdl) < 2 || nrow(obs) < 2) next

      cost <- tryCatch(
        FME::modCost(model = mdl, obs = obs, x = "Time",
                     weight = "mean", cost = cost),
        error = function(e) cost
      )
    }

    if(is.null(cost)){
      dummy_mdl <- data.frame(Time = c(0,1), obsvar = c(0,0))
      dummy_obs <- data.frame(Time = c(0,1), obsvar = c(1e6,1e6))
      return(FME::modCost(dummy_mdl, dummy_obs, x = "Time"))
    }
    cost
  }
}

if(DO_BOOTSTRAP){

  suff_tbl <- .check_matrix_sufficiency(calib_dat)
  ok_nonparam <- all(suff_tbl$n_pts >= 2) &&
                 all(suff_tbl$n_unique_time >= 2)

  boot_mode <- if(ok_nonparam) "nonparam_stratified" else "residual"

  boot_fits <- future_lapply(
    1:N_BOOT,
    function(i){

      dat_boot <- if(boot_mode == "nonparam_stratified"){
        .bootstrap_one_dataset_stratified(calib_dat)
      } else {
        .bootstrap_one_dataset_residual(calib_dat, fit$par)
      }

      cost_boot <- .make_cost_from_dat(dat_boot)
      p_start <- fit$par + rnorm(length(fit$par), 0, BOOT_JITTER_SD)
      names(p_start) <- names(fit$par)

      fb <- tryCatch(
        modFit(
          f = cost_boot,
          p = p_start,
          method = "Marq",
          lower = lower,
          upper = upper,
          control = nls.lm.control(
            nprint = BOOT_NPRINT,
            maxiter = BOOT_MAXITER,
            ftol = 1e-8,
            ptol = 1e-8,
            factor = 0.1
          )
        ),
        error = function(e) NULL
      )

      if(is.null(fb)) return(NULL)

      list(par_log = fb$par,
           par_lin = exp(fb$par),
           ssr = fb$ssr)
    },
    future.seed = TRUE
  )

  boot_fits <- Filter(Negate(is.null), boot_fits)

  if(length(boot_fits) > 0){

    boot_par_mat <- as.data.frame(do.call(rbind,
      lapply(boot_fits, function(x) x$par_lin)))

    ci_tbl <- data.frame(
      Parameter = colnames(boot_par_mat),
      Median = apply(boot_par_mat, 2, median, na.rm = TRUE),
      P2.5   = apply(boot_par_mat, 2, quantile, 0.025, na.rm = TRUE),
      P97.5  = apply(boot_par_mat, 2, quantile, 0.975, na.rm = TRUE)
    ) %>% arrange(match(Parameter, names(theta0)))

    ci_tbl$PointEst <- pars_est[ci_tbl$Parameter]
    ci_tbl <- ci_tbl %>% select(Parameter, PointEst, Median, P2.5, P97.5)

    readr::write_csv(ci_tbl,
      "Parameter_Uncertainty_BootstrapCI_2.5_97.5.csv")
    readr::write_csv(
      ci_tbl %>% filter(Parameter %in% key_params),
      "Parameter_Uncertainty_BootstrapCI_KeyParams.csv"
    )
    readr::write_csv(boot_par_mat,
      "Bootstrap_ParameterSamples_All.csv")
  }

  cov_mat <- if(!is.null(fit_sum$summary$cov.scaled)){
    fit_sum$summary$cov.scaled
  } else fit$covar

  if(!is.null(cov_mat)){
    se_log <- sqrt(diag(cov_mat))
    est_log <- fit$par

    wald_tbl <- data.frame(
      Parameter = names(est_log),
      PointEst  = exp(est_log),
      SE_log    = se_log,
      P2.5      = exp(est_log - 1.96*se_log),
      P97.5     = exp(est_log + 1.96*se_log)
    ) %>% arrange(match(Parameter, names(theta0)))

    readr::write_csv(
      wald_tbl,
      "Parameter_Uncertainty_WaldCI_FromCovariance.csv"
    )
  }
}

## 10.3 Profile likelihood
.profile_one <- function(par_name, grid_log,
                         p_start, lower_bound, upper_bound,
                         maxiter = 250){

  res <- data.frame(
    Parameter = par_name,
    ParValue = exp(grid_log),
    ParValue_log = grid_log,
    SSR = NA_real_,
    Converged = FALSE
  )

  idx_par <- which(names(p_start) == par_name)

  for(i in seq_along(grid_log)){
    p0 <- p_start
    p0[idx_par] <- grid_log[i]

    free_idx <- setdiff(seq_along(p0), idx_par)

    f_profile <- function(p_free){
      p_full <- p0
      p_full[free_idx] <- p_free
      cost_cd1(p_full)
    }

    ff <- tryCatch(
      modFit(
        f = f_profile,
        p = p0[free_idx],
        method = "Marq",
        lower = lower_bound[free_idx],
        upper = upper_bound[free_idx],
        control = nls.lm.control(
          nprint = 0, maxiter = maxiter,
          ftol = 1e-8, ptol = 1e-8, factor = 0.1
        )
      ),
      error = function(e) NULL
    )

    if(!is.null(ff)){
      res$SSR[i] <- ff$ssr
      res$Converged[i] <- TRUE
    }
  }
  res
}

if(DO_PROFILE){

  prof_targets <- intersect(key_params, names(fit$par))
  prof_width <- 1.0
  prof_n <- 15

  prof_all <- list()

  for(pn in prof_targets){

    g <- seq(fit$par[pn] - prof_width,
             fit$par[pn] + prof_width,
             length.out = prof_n)

    prof_df <- .profile_one(
      pn, g, fit$par, lower, upper, maxiter = 200
    )

    prof_all[[pn]] <- prof_df
    readr::write_csv(prof_df,
      paste0("ProfileLikelihood_", pn, ".csv"))

    p_prof <- ggplot(prof_df, aes(ParValue, SSR)) +
      geom_point() + geom_line() +
      scale_x_log10() +
      theme_bw(base_size = 12) +
      geom_vline(xintercept = exp(fit$par[pn]),
                 linetype = "dashed") +
      labs(title = paste0("Profile likelihood: ", pn),
           x = pn, y = "SSR")

    ggsave(paste0("ProfileLikelihood_", pn, ".tiff"),
           p_prof, width = 5.5, height = 4.5, dpi = 300)
  }

  readr::write_csv(
    bind_rows(prof_all),
    "ProfileLikelihood_AllKeyParams.csv"
  )
}

message("=== Uncertainty & identifiability analysis completed ===")
