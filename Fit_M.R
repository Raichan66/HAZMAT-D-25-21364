############################################################
##  CD1 male mouse C7-HFPO-TA PBPK main fitting script    ##
############################################################

#### 0. Required packages & utilities -----------------------
.req_pkgs <- c(
  "mrgsolve","magrittr","dplyr","tidyr","ggplot2","FME",
  "minpack.lm","readr","purrr","gridExtra","ggExtra","stringr",
  "patchwork","future.apply","reshape2","progressr"
)
for(p in .req_pkgs){
  if(!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

plan(multisession, workers = parallel::detectCores())

## detailed progress bars
progressr::handlers(global = TRUE)
progressr::handlers("txtprogressbar")

options(max.print = 200)
VERBOSE <- FALSE

print_lite <- function(x, n = 30){
  if(VERBOSE) print(x) else {
    print(utils::head(x, n))
    if(nrow(as.data.frame(x)) > n) cat("... (truncated, set VERBOSE=TRUE to see all)\n")
  }
}

safe_summary <- function(fit){
  sf <- try(summary(fit), silent = TRUE)
  if(inherits(sf, "try-error")) {
    message("Covariance could not be estimated (singular system). Printing parameters only…")
    list(summary = NULL, par = exp(fit$par))
  } else {
    list(summary = sf, par = exp(fit$par))
  }
}

#### 1. Model compile ----------------------------------------
source("Model_M.R")
Mod_CD1 <- mcode("CD1MalePBPK", CD1MalePBPK.code)

#### 2. Data import & harmonization --------------------------
.data_file <- "Calibration_CD1Male.csv"
stopifnot(file.exists(.data_file))
raw_dat <- readr::read_csv(.data_file, show_col_types = FALSE)

calib_dat <- raw_dat %>%
  rename(
    Time   = dplyr::any_of(c("Time","time","TIME")),
    Matrix = dplyr::any_of(c("Matrix","matrix","MATRIX")),
    Conc   = dplyr::any_of(c("Conc","conc","CONC")),
    SD     = dplyr::any_of(c("SD","sd","Sd"))
  )
if(!"SD" %in% names(calib_dat)) calib_dat$SD <- NA_real_

name_map <- c(
  blood="Plasma", plasma="Plasma",
  liver="Liver",
  kidney="Kidney",
  fat="Fat",
  gi="GI", stomachintestine="GI", stomach="GI", intestine="GI",
  urine="Urine",
  feces="Feces", faeces="Feces",
  rest="Rest", other="Rest"
)

calib_dat <- calib_dat %>%
  mutate(
    Matrix = tolower(Matrix),
    Matrix = dplyr::recode(Matrix, !!!name_map, .default = Matrix),
    Matrix = dplyr::case_when(
      Matrix == "gi" ~ "GI",
      Matrix == "GI" ~ "GI",
      TRUE ~ stringr::str_to_title(Matrix)
    )
  ) %>%
  arrange(Matrix, Time)

stopifnot(all(c("Time","Matrix","Conc") %in% names(calib_dat)))

#### 2.1 Calibration / evaluation split -----------------------
set.seed(527)
.eval_ratio <- 0.3

all_dat <- calib_dat %>%
  group_by(Matrix) %>%
  mutate(flag = if (n() < 2) {
    "calib"
  } else ifelse(
    row_number() %in% sample(row_number(), size = ceiling(n() * .eval_ratio)),
    "eval", "calib"
  )) %>%
  ungroup()

calib_dat <- all_dat %>% filter(flag == "calib")
eval_dat  <- all_dat %>% filter(flag == "eval")

obs_list <- calib_dat %>% filter(Time > 0) %>% split(.$Matrix)

if(!VERBOSE){
  cat("Calibration n =", nrow(calib_dat), ", Evaluation n =", nrow(eval_dat), "\n")
  print(utils::head(eval_dat, 10))
}

#### 2.2 Matrix-wise availability check -----------------------
check_len <- function(theta_log){
  pred_df <- pred_cd1(theta_log, samp_times = sort(unique(calib_dat$Time)))
  mats <- intersect(names(obs_list), colnames(pred_df))
  for(m in mats){
    mdl <- pred_df %>%
      dplyr::select(Time, !!rlang::sym(m)) %>%
      dplyr::rename(obsvar = !!rlang::sym(m)) %>%
      dplyr::arrange(Time) %>%
      dplyr::distinct(Time, .keep_all = TRUE) %>%
      dplyr::filter(is.finite(obsvar))

    obs <- obs_list[[m]] %>%
      dplyr::select(Time, Conc) %>%
      dplyr::rename(obsvar = Conc) %>%
      dplyr::arrange(Time) %>%
      dplyr::distinct(Time, .keep_all = TRUE) %>%
      dplyr::filter(is.finite(obsvar))

    cat(sprintf("%-10s  n(model) = %d, n(obs) = %d\n", m, nrow(mdl), nrow(obs)))
  }
}

#### 3. Prediction interface ----------------------------------
pred_cd1 <- function(theta_log,
                     dose_mgkg = 1,
                     BW = 0.033,
                     samp_times = NULL,
                     delta_out = 0.1){

  pars <- exp(theta_log)
  ev1  <- ev(ID = 1, time = 0, amt = dose_mgkg * BW, cmt = "AST")

  if(is.null(samp_times)){
    samp_times <- c(0, 0.25, 0.5, 1, 2, 4, 8, 12, 24,
                    4*24, 7*24, 14*24, 28*24, 42*24, 56*24)
  }
  samp_times <- sort(unique(samp_times))
  tg <- tgrid(start = min(samp_times), end = max(samp_times), delta = delta_out)

  out <- tryCatch({
    Mod_CD1 %>%
      param(pars) %>%
      update(rtol = 1e-4, atol = 1e-8, maxsteps = 5e5) %>%
      mrgsim_d(data = ev1, tgrid = tg)
  }, error = function(e){
    message("mrgsim_d failed: ", e$message)
    return(NULL)
  })

  if(is.null(out)){
    df_sub <- data.frame(Time = samp_times)
    wanted <- unique(c(names(obs_list), "Time"))
    for(w in setdiff(wanted, "Time")) df_sub[[w]] <- NA_real_
    return(df_sub)
  }

  df <- as.data.frame(out) %>% dplyr::rename(Time = time)

  old_cols <- c("Plasma","Liver","Kidney","Fat","Rest","GI","Urine","Feces")
  df <- df %>% dplyr::select(-dplyr::any_of(old_cols))

  df <- df %>% dplyr::rename(
    Plasma = Plasma_ppb,
    Liver  = Liver_ppb,
    Kidney = Kidney_ppb,
    Fat    = Fat_ppb,
    Rest   = Rest_ppb,
    GI     = GI_ppb,
    Urine  = UrineConc_ppb,
    Feces  = FecesConc_ppb
  )

  df_sub <- df %>%
    dplyr::filter(Time %in% samp_times) %>%
    dplyr::mutate(dplyr::across(-Time, as.numeric))

  return(df_sub)
}

#### 3.2 Half-life summary ------------------------------------
calc_t_half_all <- function(theta_log,
                            t_end = 1344,
                            delta_out = 0.1) {

  tg  <- seq(0, t_end, by = delta_out)
  sim <- pred_cd1(theta_log, samp_times = tg, delta_out = delta_out)

  mats_all <- c("Plasma","Liver","Kidney","Fat","GI","Urine","Feces","Rest")
  mats_use <- intersect(mats_all, names(sim))

  compute_one <- function(df, col){
    if(!(col %in% names(df))) {
      return(data.frame(
        Matrix = col, Cmax = NA_real_, Tmax_h = NA_real_,
        HalfC = NA_real_, T_half_h = NA_real_,
        Status = "no_matrix", stringsAsFactors = FALSE
      ))
    }

    d <- df %>%
      dplyr::select(Time, Conc = !!rlang::sym(col)) %>%
      dplyr::mutate(Time = as.numeric(Time), Conc = as.numeric(Conc)) %>%
      dplyr::filter(is.finite(Time), is.finite(Conc)) %>%
      dplyr::arrange(Time)

    if(nrow(d) < 2){
      return(data.frame(
        Matrix = col, Cmax = NA_real_, Tmax_h = NA_real_,
        HalfC = NA_real_, T_half_h = NA_real_,
        Status = "insufficient_points", stringsAsFactors = FALSE
      ))
    }

    i_max <- which.max(d$Conc)
    Cmax  <- d$Conc[i_max]
    Tmax  <- d$Time[i_max]

    if(!is.finite(Cmax) || Cmax <= 0){
      return(data.frame(
        Matrix = col, Cmax = Cmax, Tmax_h = Tmax,
        HalfC = NA_real_, T_half_h = NA_real_,
        Status = "non_positive_cmax", stringsAsFactors = FALSE
      ))
    }

    HalfC <- Cmax / 2
    post  <- d[d$Time >= Tmax, , drop = FALSE]
    idx   <- which(post$Conc <= HalfC)

    if(length(idx) == 0){
      return(data.frame(
        Matrix = col, Cmax = Cmax, Tmax_h = Tmax,
        HalfC = HalfC, T_half_h = NA_real_,
        Status = "not_reached_by_t_end", stringsAsFactors = FALSE
      ))
    }

    k <- idx[1]
    if(k == 1){
      t_half <- post$Time[1]
    } else {
      t1 <- post$Time[k-1]; c1 <- post$Conc[k-1]
      t2 <- post$Time[k];   c2 <- post$Conc[k]
      if(!is.finite(c1) || !is.finite(c2) || c1 == c2){
        t_half <- t2
      } else {
        t_half <- t1 + (HalfC - c1) * (t2 - t1) / (c2 - c1)
      }
    }

    data.frame(
      Matrix = col, Cmax = Cmax, Tmax_h = Tmax,
      HalfC = HalfC, T_half_h = as.numeric(t_half),
      Status = "ok", stringsAsFactors = FALSE
    )
  }

  res <- dplyr::bind_rows(lapply(mats_use, function(m) compute_one(sim, m)))

  missing_mats <- setdiff(mats_all, mats_use)
  if(length(missing_mats) > 0){
    res <- dplyr::bind_rows(
      res,
      data.frame(
        Matrix = missing_mats, Cmax = NA_real_, Tmax_h = NA_real_,
        HalfC = NA_real_, T_half_h = NA_real_,
        Status = "no_matrix", stringsAsFactors = FALSE
      )
    )
  }

  res %>% dplyr::arrange(factor(Matrix, levels = mats_all))
}

#### 3.3 Parametric bootstrap for half-life CI ---------------
.bootstrap_parametric_calib <- function(dat, eps = 1e-9){
  dat %>%
    dplyr::mutate(
      SD_use = dplyr::case_when(
        is.finite(SD) & SD > 0 ~ SD,
        TRUE ~ pmax(0.1 * Conc, eps)
      ),
      cv = pmax(SD_use / pmax(Conc, eps), 0.05),
      sdlog = sqrt(log(1 + cv^2)),
      meanlog = log(pmax(Conc, eps)) - 0.5 * sdlog^2,
      Conc = rlnorm(n(), meanlog = meanlog, sdlog = sdlog)
    ) %>%
    dplyr::select(-SD_use, -cv, -sdlog, -meanlog) %>%
    dplyr::arrange(Matrix, Time)
}

.make_cost_cd1_boot <- function(obs_list_boot){
  function(theta_log){
    pred_df <- pred_cd1(
      theta_log,
      samp_times = sort(unique(unlist(lapply(obs_list_boot, `[[`, "Time"))))
    )
    mats <- intersect(names(obs_list_boot), colnames(pred_df))
    if(length(mats) == 0) stop("No common matrices between prediction and bootstrap observation!")

    cost <- NULL
    dropped <- character(0)

    for(m in mats){
      mdl <- pred_df %>%
        dplyr::select(Time, !!rlang::sym(m)) %>%
        dplyr::rename(obsvar = !!rlang::sym(m)) %>%
        dplyr::arrange(Time) %>%
        dplyr::distinct(Time, .keep_all = TRUE) %>%
        dplyr::filter(is.finite(obsvar)) %>%
        dplyr::mutate(Time = as.numeric(Time), obsvar = as.numeric(obsvar)) %>%
        as.data.frame(stringsAsFactors = FALSE)

      obs <- obs_list_boot[[m]] %>%
        dplyr::select(Time, Conc) %>%
        dplyr::rename(obsvar = Conc) %>%
        dplyr::arrange(Time) %>%
        dplyr::filter(is.finite(obsvar)) %>%
        dplyr::mutate(Time = as.numeric(Time), obsvar = as.numeric(obsvar)) %>%
        as.data.frame(stringsAsFactors = FALSE)

      if(nrow(mdl) < 2 || nrow(obs) < 2){
        dropped <- c(dropped, sprintf("%s(mdl=%d,obs=%d)", m, nrow(mdl), nrow(obs)))
        next
      }

      cost <- tryCatch(
        FME::modCost(model = mdl, obs = obs, x = "Time", weight = "mean", cost = cost),
        error = function(e) cost
      )
    }

    if(is.null(cost)){
      dummy_mdl <- data.frame(Time = c(0,1), obsvar = c(0,0))
      dummy_obs <- data.frame(Time = c(0,1), obsvar = c(1e6,1e6))
      return(FME::modCost(model = dummy_mdl, obs = dummy_obs, x = "Time"))
    }
    return(cost)
  }
}

calc_t_half_ci <- function(fit,
                           calib_dat,
                           lower,
                           upper,
                           t_end = 1344,
                           delta_out = 0.1,
                           n_boot = 200,
                           seed = 2026) {

  hl_point <- calc_t_half_all(fit$par, t_end = t_end, delta_out = delta_out)

  set.seed(seed)
  boot_ids <- seq_len(n_boot)

  cat("\nStarting parametric bootstrap for half-life CI (n_boot =", n_boot, ") ...\n")

  hl_boot_list <- progressr::with_progress({
    p <- progressr::progressor(along = boot_ids)

    future.apply::future_lapply(
      boot_ids,
      function(b){

        p(sprintf("bootstrap %d/%d", b, n_boot))

        dat_boot <- .bootstrap_parametric_calib(calib_dat)
        obs_list_boot <- dat_boot %>% dplyr::filter(Time > 0) %>% split(.$Matrix)
        cost_boot <- .make_cost_cd1_boot(obs_list_boot)

        fit_boot <- tryCatch(
          modFit(
            f      = cost_boot,
            p      = fit$par + rnorm(length(fit$par), mean = 0, sd = 0.05),
            method = "Marq",
            lower  = lower,
            upper  = upper,
            control = nls.lm.control(
              nprint  = 0,
              maxiter = 200,
              ftol    = 1e-6,
              ptol    = 1e-6,
              factor  = 0.1
            )
          ),
          error = function(e) NULL
        )

        if(is.null(fit_boot)) return(NULL)

        res_b <- tryCatch(
          calc_t_half_all(fit_boot$par, t_end = t_end, delta_out = delta_out),
          error = function(e) NULL
        )
        if(is.null(res_b)) return(NULL)

        res_b %>%
          dplyr::select(Matrix, T_half_h) %>%
          dplyr::rename(T_half_draw_h = T_half_h)
      },
      future.seed = TRUE
    )
  })

  hl_boot_list <- Filter(Negate(is.null), hl_boot_list)

  if(length(hl_boot_list) == 0){
    hl_point$T_half_low95_h  <- NA_real_
    hl_point$T_half_high95_h <- NA_real_
    hl_point$n_half_valid    <- 0L
    hl_point$CI_method       <- "not_available"
    return(hl_point)
  }

  hl_boot_df <- dplyr::bind_rows(hl_boot_list, .id = "BootID")

  hl_ci <- hl_boot_df %>%
    dplyr::group_by(Matrix) %>%
    dplyr::summarise(
      n_half_valid    = sum(is.finite(T_half_draw_h)),
      T_half_low95_h  = stats::quantile(T_half_draw_h, 0.025, na.rm = TRUE, names = FALSE),
      T_half_high95_h = stats::quantile(T_half_draw_h, 0.975, na.rm = TRUE, names = FALSE),
      .groups = "drop"
    )

  out <- hl_point %>%
    dplyr::left_join(hl_ci, by = "Matrix") %>%
    dplyr::mutate(CI_method = "parametric_bootstrap_refit_95CI")

  cat("\nHalf-life CI summary:\n")
  print(out %>% dplyr::select(Matrix, T_half_h, n_half_valid, T_half_low95_h, T_half_high95_h, CI_method))

  out
}

#### 4. Objective function ------------------------------------
cost_cd1 <- function(theta_log){
  pred_df <- pred_cd1(theta_log, samp_times = sort(unique(calib_dat$Time)))
  mats <- intersect(names(obs_list), colnames(pred_df))
  if(length(mats) == 0) stop("No common matrices between prediction and observation!")

  cost <- NULL
  dropped <- character(0)

  for(m in mats){
    mdl <- pred_df %>%
      dplyr::select(Time, !!rlang::sym(m)) %>%
      dplyr::rename(obsvar = !!rlang::sym(m)) %>%
      dplyr::arrange(Time) %>%
      dplyr::distinct(Time, .keep_all = TRUE) %>%
      dplyr::filter(is.finite(obsvar)) %>%
      dplyr::mutate(Time = as.numeric(Time), obsvar = as.numeric(obsvar)) %>%
      as.data.frame(stringsAsFactors = FALSE)

    obs <- obs_list[[m]] %>%
      dplyr::select(Time, Conc) %>%
      dplyr::rename(obsvar = Conc) %>%
      dplyr::arrange(Time) %>%
      dplyr::distinct(Time, .keep_all = TRUE) %>%
      dplyr::filter(is.finite(obsvar)) %>%
      dplyr::mutate(Time = as.numeric(Time), obsvar = as.numeric(obsvar)) %>%
      as.data.frame(stringsAsFactors = FALSE)

    if(nrow(mdl) < 2 || nrow(obs) < 2){
      dropped <- c(dropped, sprintf("%s(mdl=%d,obs=%d)", m, nrow(mdl), nrow(obs)))
      next
    }

    if(any(vapply(mdl, is.list, logical(1))) || any(vapply(obs, is.list, logical(1)))){
      warning(sprintf("%s contains list column(s); skipping.", m))
      dropped <- c(dropped, sprintf("%s(listcol)", m))
      next
    }

    cost <- tryCatch(
      FME::modCost(model = mdl, obs = obs, x = "Time", weight = "mean", cost = cost),
      error = function(e){
        warning(sprintf("modCost failed for %s: %s", m, e$message))
        return(cost)
      }
    )
  }

  if(length(dropped)){
    warning("Matrices dropped in this evaluation: ", paste(dropped, collapse = ", "))
  }
  if(is.null(cost)){
    dummy_mdl <- data.frame(Time = c(0,1), obsvar = c(0,0))
    dummy_obs <- data.frame(Time = c(0,1), obsvar = c(1e6,1e6))
    penalty <- FME::modCost(model = dummy_mdl, obs = dummy_obs, x = "Time")
    warning("All matrices dropped; returning a large penalty cost.")
    return(penalty)
  }
  return(cost)
}

#### 5. Parameters: initial values & bounds -------------------
theta0 <- log(c(
  Vmax_baso_invitro   = 393.45,
  Km_baso             = 27.2,
  Vmax_apical_invitro = 4185,
  Km_apical           = 52.3,
  RAFbaso             = 3.99,
  RAFapi              = 2.81,
  Kdif                = 4.6e-5,
  KeffluxC            = 1.6,
  KbileC              = 0.0322,
  KurineC             = 5.11,
  Free                = 0.02,
  PL                  = 2.2,
  PK                  = 1.05,
  PF                  = 0.04,
  PRest               = 1.5,
  K0C                 = 0.09,
  KabsC               = 21.95,
  KunabsC             = 1.36e-11
))

lb <- c(
  Vmax_baso_invitro   = 1,
  Km_baso             = 1e-3,
  Vmax_apical_invitro = 1e-2,
  Km_apical           = 1e-3,
  RAFbaso             = 0.1,
  RAFapi              = 0.1,
  Kdif                = 1e-6,
  KeffluxC            = 0.01,
  KbileC              = 1e-4,
  KurineC             = 0.01,
  Free                = 0.003,
  PL                  = 0.3,
  PK                  = 0.3,
  PF                  = 1e-3,
  PRest               = 0.3,
  K0C                 = 0.005,
  KabsC               = 0.5,
  KunabsC             = 1e-18
)

ub <- c(
  Vmax_baso_invitro   = 1e4,
  Km_baso             = 1e4,
  Vmax_apical_invitro = 1e7,
  Km_apical           = 1e4,
  RAFbaso             = 1e2,
  RAFapi              = 20,
  Kdif                = 0.01,
  KeffluxC            = 10,
  KbileC              = 0.3,
  KurineC             = 50,
  Free                = 0.2,
  PL                  = 5,
  PK                  = 3,
  PF                  = 0.1,
  PRest               = 5,
  K0C                 = 0.2,
  KabsC               = 100,
  KunabsC             = 1e-9
)

lower <- log(lb[names(theta0)])
upper <- log(ub[names(theta0)])

#### 6. Multi-start fitting -----------------------------------
NP_START   <- 40
SD_JITTER  <- 0.6
set.seed(2025)

starts <- replicate(
  NP_START,
  theta0 + rnorm(length(theta0), 0, SD_JITTER),
  simplify = FALSE
)

message(sprintf("Running %d initial fits ...", NP_START))

fits_rough <- progressr::with_progress({
  p <- progressr::progressor(along = starts)

  future.apply::future_lapply(
    starts,
    function(par0) {
      p("rough fit")
      tryCatch(
        modFit(
          f      = cost_cd1,
          p      = par0,
          method = "Marq",
          lower  = lower,
          upper  = upper,
          control = nls.lm.control(
            nprint  = 0,
            maxiter = 120,
            ftol    = 1e-6,
            ptol    = 1e-6,
            factor  = 0.2
          )
        ),
        error = function(e) NULL
      )
    },
    future.seed = TRUE
  )
})

valid_fits <- Filter(Negate(is.null), fits_rough)
stopifnot(length(valid_fits) > 0)

Nbest <- min(5, length(valid_fits))
best_idx <- order(vapply(valid_fits, `[[`, numeric(1), "ssr"))[1:Nbest]

message(sprintf("Fine-tuning top %d candidates ...", Nbest))

fits_fine <- progressr::with_progress({
  p <- progressr::progressor(along = valid_fits[best_idx])

  lapply(
    valid_fits[best_idx],
    function(f0) {
      p("fine fit")
      modFit(
        f      = cost_cd1,
        p      = f0$par,
        method = "Marq",
        lower  = lower,
        upper  = upper,
        control = nls.lm.control(
          nprint  = 1,
          maxiter = 400,
          ftol    = 1e-8,
          ptol    = 1e-8,
          factor  = 0.1
        )
      )
    }
  )
})

ssr_vec <- vapply(fits_fine, `[[`, numeric(1), "ssr")
fit      <- fits_fine[[which.min(ssr_vec)]]
fit_sum  <- safe_summary(fit)
pars_est <- fit_sum$par

#### 7. Post-fit diagnostics ----------------------------------
EPS <- 1e-9
log_safe <- function(x) log10(pmax(as.numeric(x), EPS))
finite_rows <- function(df, cols){
  df[stats::complete.cases(df[cols]) & apply(is.finite(as.matrix(df[cols])), 1, all), , drop = FALSE]
}

sim_df <- pred_cd1(fit$par, samp_times = calib_dat$Time)

plot_df <- calib_dat %>%
  filter(Time > 0) %>%
  left_join(
    sim_df %>% tidyr::pivot_longer(-Time, names_to = "Matrix", values_to = "Pred"),
    by = c("Time","Matrix")
  )

readr::write_csv(plot_df, "Calibration_Matrix_Time_Curve_Data.csv")

plt_list <- plot_df %>%
  split(.$Matrix) %>%
  purrr::imap(~{
    ggplot(.x, aes(Time, Conc)) +
      geom_point(color = "#e3716e", size = 2.2) +
      {if(any(!is.na(.x$SD)))
        geom_errorbar(aes(ymin = Conc - SD, ymax = Conc + SD),
                      width = 0.1, color = "#e3716e", alpha = 0.6)} +
      geom_line(aes(y = Pred), color = "grey20", linewidth = 0.9) +
      scale_x_log10(
        breaks = c(1, 10, 100, 1000),
        labels = scales::label_number()
      ) +
      labs(x = "Time (h, log scale)", y = "Concentration", title = .y) +
      theme_classic()
  })

gridExtra::grid.arrange(grobs = plt_list, ncol = 3)
g <- gridExtra::arrangeGrob(grobs = plt_list, ncol = 3)
ggsave("Matrix_Time_Curves.tiff", g, width = 12, height = 10, dpi = 300)

res_tbl <- cost_cd1(fit$par)$residuals %>%
  dplyr::select(name, obs, mod) %>%
  mutate(
    Log.OBS = log_safe(obs),
    Log.PRE = log_safe(mod),
    OPR     = mod/obs,
    logOPR  = log_safe(OPR)
  ) %>%
  finite_rows(c("Log.OBS","Log.PRE","logOPR"))

if(nrow(res_tbl) > 2){
  lm_fit <- lm(Log.OBS ~ Log.PRE, data = res_tbl)
  R2 <- summary(lm_fit)$adj.r.squared
} else {
  lm_fit <- NULL
  R2 <- NA
}

p_obs_pred <- ggplot(res_tbl, aes(Log.OBS, Log.PRE)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  geom_point(size = 2) +
  annotate("text", x = -Inf, y = Inf, label = paste0("Adj.R² = ", round(R2,2)),
           hjust = -0.1, vjust = 1.2) +
  labs(x = "Observed (log10)", y = "Predicted (log10)") +
  theme_classic()

p_opr <- ggplot(res_tbl, aes(Log.PRE, logOPR)) +
  geom_hline(yintercept = log10(2), linetype = 3) +
  geom_hline(yintercept = log10(0.5), linetype = 3) +
  geom_point(size = 2) +
  labs(x = "Predicted (log10)", y = "Pred/Obs (log10)") +
  theme_classic()

(p_obs_pred + p_opr) + patchwork::plot_layout(widths = c(1,1))

## Half-life summary
t_end_hl <- max(1344, suppressWarnings(max(calib_dat$Time, na.rm = TRUE)))

hl_tbl <- calc_t_half_ci(
  fit       = fit,
  calib_dat = calib_dat,
  lower     = lower,
  upper     = upper,
  t_end     = t_end_hl,
  delta_out = 0.1,
  n_boot    = 200,
  seed      = 2026
)

print_lite(hl_tbl, n = nrow(hl_tbl))
readr::write_csv(hl_tbl, "HalfLife_Summary.csv")

#### 8. AUC(0–1344 h) normalized sensitivity ------------------
.trapz <- function(x, y){
  x <- as.numeric(x); y <- as.numeric(y)
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if(length(x) < 2) return(NA_real_)
  idx <- order(x); x <- x[idx]; y <- y[idx]
  sum((head(y,-1) + tail(y,-1)) * diff(x) / 2)
}

.calc_auc1344 <- function(theta_log){
  tg <- seq(0, 1344, by = 0.5)
  sim <- pred_cd1(theta_log, samp_times = tg, delta_out = 0.5)

  mats_all <- c("Plasma","Liver","Kidney","Fat","GI","Urine","Feces","Rest")
  mats_use <- intersect(mats_all, unique(calib_dat$Matrix))

  aucs <- numeric(0)
  for(m in mats_use){
    yy <- pmax(as.numeric(sim[[m]]), 0)
    aucs[paste0(m, "_AUC0_1344h")] <- .trapz(sim$Time, yy)
  }
  aucs
}

pars_lin0 <- exp(fit$par)
delta <- 1e-3
auc_base <- .calc_auc1344(fit$par)

res_list <- list()

for(pn in names(pars_lin0)){
  p0 <- pars_lin0[pn]

  pars_up <- pars_lin0; pars_up[pn] <- p0 * (1 + delta)
  pars_dn <- pars_lin0; pars_dn[pn] <- p0 * (1 - delta)

  auc_up <- .calc_auc1344(log(pars_up))
  auc_dn <- .calc_auc1344(log(pars_dn))

  common_metrics <- intersect(names(auc_base), intersect(names(auc_up), names(auc_dn)))
  if(length(common_metrics) == 0) next

  nsc_vec <- (auc_up[common_metrics] - auc_dn[common_metrics]) / (2 * delta * auc_base[common_metrics])

  res_list[[pn]] <- data.frame(
    Parameter  = pn,
    Metric     = common_metrics,
    AUC0_1344h = as.numeric(auc_base[common_metrics]),
    NSC        = as.numeric(nsc_vec),
    absNSC     = abs(as.numeric(nsc_vec)),
    stringsAsFactors = FALSE
  )
}

NSC_tbl <- dplyr::bind_rows(res_list)

NSC_tbl <- NSC_tbl %>%
  tidyr::separate(Metric, into = c("Matrix","_tag"), sep = "_AUC0_1344h", remove = TRUE, fill = "right") %>%
  dplyr::select(-`_tag`) %>%
  dplyr::group_by(Matrix) %>%
  dplyr::arrange(dplyr::desc(absNSC), .by_group = TRUE) %>%
  dplyr::mutate(Rank = dplyr::row_number()) %>%
  dplyr::ungroup()

readr::write_csv(NSC_tbl, "Sensitivity_AUC0_1344h_NSC.csv")
cat("Saved NSC results to: Sensitivity_AUC0_1344h_NSC.csv\n")

thr <- 0.3
cat("\nTop parameters by |NSC| (≥", thr, ") for each matrix:\n")
NSC_tbl %>%
  dplyr::filter(absNSC >= thr) %>%
  dplyr::group_by(Matrix) %>%
  dplyr::slice_head(n = 10) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(Matrix, dplyr::desc(absNSC)) %>%
  print(n = 100)

#### 9. Outputs -----------------------------------------------
saveRDS(fit, file = "Fit_CD1Male.rds")
readr::write_csv(
  data.frame(Parameter = names(pars_est), Value = pars_est),
  "FittedParameters_CD1Male.csv"
)
readr::write_csv(res_tbl, "Residuals_CD1Male.csv")

message("=== Done: parameters fitted and saved ===")

save(
  Mod_CD1, calib_dat, obs_list,
  theta0, lower, upper,
  fit, fit_sum, pars_est,
  pred_cd1, cost_cd1,
  file = "Uncertainty & Identifiability_Inputs_CD1MalePBPK.RData"
)
message("=== Saved Uncertainty & Identifiability inputs to: Uncertainty & Identifiability_Inputs_CD1MalePBPK.RData ===")
