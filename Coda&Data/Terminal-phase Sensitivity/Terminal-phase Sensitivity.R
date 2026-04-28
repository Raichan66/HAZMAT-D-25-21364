############################################################
## Terminal-phase sensitivity (NSC)
## AUC over 672–1344 h (CD-1 male mouse PBPK)
############################################################

#### 0. Packages
.req_pkgs <- c("mrgsolve","magrittr","dplyr","tidyr","readr","stringr")
for(p in .req_pkgs){
  if(!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

#### 1. Load & compile model
stopifnot(file.exists("Model_M.R"))
source("Model_M.R")

Mod_CD1 <- mcode("CD1MalePBPK", CD1MalePBPK.code)

#### 2. Read calibration data (matrix availability)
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
  mutate(Matrix = tolower(Matrix),
         Matrix = dplyr::recode(Matrix, !!!name_map, .default = Matrix),
         Matrix = dplyr::case_when(
           Matrix == "gi" ~ "GI",
           Matrix == "GI" ~ "GI",
           TRUE            ~ stringr::str_to_title(Matrix)
         )) %>%
  arrange(Matrix, Time)

stopifnot(all(c("Time","Matrix","Conc") %in% names(calib_dat)))

#### 3. Load fitted parameters
theta_log_fit <- NULL

if(file.exists("Fit_CD1Male.rds")){
  fit <- readRDS("Fit_CD1Male.rds")
  if(!is.null(fit$par)) theta_log_fit <- fit$par
}

if(is.null(theta_log_fit)){
  if(file.exists("FittedParameters_CD1Male.csv")){
    pars_df <- readr::read_csv("FittedParameters_CD1Male.csv", show_col_types = FALSE)
    stopifnot(all(c("Parameter","Value") %in% names(pars_df)))
    pars_lin <- setNames(pars_df$Value, pars_df$Parameter)
    theta_log_fit <- log(pars_lin)
  } else {
    stop("Fitted parameters not found.")
  }
}

#### 4. Prediction function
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
    wanted <- c("Plasma","Liver","Kidney","Fat","Rest","GI","Urine","Feces","Time")
    for(w in setdiff(wanted, "Time")) df_sub[[w]] <- NA_real_
    return(df_sub)
  }

  df <- as.data.frame(out) %>% dplyr::rename(Time = time)

  old_cols <- c("Plasma","Liver","Kidney","Fat","Rest","GI","Urine","Feces")
  df <- df %>% dplyr::select(-dplyr::any_of(old_cols))

  df <- df %>% dplyr::rename(
    Plasma = Plasma_ppb, Liver = Liver_ppb, Kidney = Kidney_ppb,
    Fat = Fat_ppb, Rest = Rest_ppb, GI = GI_ppb,
    Urine = UrineConc_ppb, Feces = FecesConc_ppb
  )

  df_sub <- df %>%
    dplyr::filter(Time %in% samp_times) %>%
    dplyr::mutate(dplyr::across(-Time, as.numeric))

  df_sub
}

#### 5. AUC and normalized sensitivity (672–1344 h)
.trapz <- function(x, y){
  x <- as.numeric(x); y <- as.numeric(y)
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if(length(x) < 2) return(NA_real_)
  idx <- order(x); x <- x[idx]; y <- y[idx]
  sum((head(y,-1) + tail(y,-1)) * diff(x) / 2)
}

.calc_auc_672_1344 <- function(theta_log){
  tg <- seq(672, 1344, by = 0.5)
  sim <- pred_cd1(theta_log, samp_times = tg, delta_out = 0.5)

  mats_all <- c("Plasma","Liver","Kidney","Fat","GI","Urine","Feces","Rest")
  mats_use <- intersect(mats_all, unique(calib_dat$Matrix))

  aucs <- numeric(0)
  for(m in mats_use){
    yy <- pmax(as.numeric(sim[[m]]), 0)
    aucs[paste0(m, "_AUC672_1344h")] <- .trapz(sim$Time, yy)
  }
  aucs
}

pars_lin0 <- exp(theta_log_fit)
delta <- 1e-3

auc_base <- .calc_auc_672_1344(theta_log_fit)
if(length(auc_base) == 0) stop("No AUC metrics computed.")

res_list <- list()

for(pn in names(pars_lin0)){
  p0 <- pars_lin0[pn]

  pars_up <- pars_lin0; pars_up[pn] <- p0 * (1 + delta)
  pars_dn <- pars_lin0; pars_dn[pn] <- p0 * (1 - delta)

  auc_up <- .calc_auc_672_1344(log(pars_up))
  auc_dn <- .calc_auc_672_1344(log(pars_dn))

  common_metrics <- intersect(names(auc_base),
                              intersect(names(auc_up), names(auc_dn)))
  if(length(common_metrics) == 0) next

  nsc_vec <- (auc_up[common_metrics] - auc_dn[common_metrics]) /
             (2 * delta * auc_base[common_metrics])

  res_list[[pn]] <- data.frame(
    Parameter    = pn,
    Metric       = common_metrics,
    AUC672_1344h = as.numeric(auc_base[common_metrics]),
    NSC          = as.numeric(nsc_vec),
    absNSC       = abs(as.numeric(nsc_vec)),
    stringsAsFactors = FALSE
  )
}

NSC_tbl <- dplyr::bind_rows(res_list)

NSC_tbl <- NSC_tbl %>%
  tidyr::separate(Metric,
                  into = c("Matrix","_tag"),
                  sep = "_AUC672_1344h",
                  remove = TRUE,
                  fill = "right") %>%
  dplyr::select(-`_tag`) %>%
  dplyr::group_by(Matrix) %>%
  dplyr::arrange(dplyr::desc(absNSC), .by_group = TRUE) %>%
  dplyr::mutate(Rank = dplyr::row_number()) %>%
  dplyr::ungroup()

#### 6. Output
out_file <- "Sensitivity_AUC672_1344h_NSC.csv"
readr::write_csv(NSC_tbl, out_file)

cat("Saved terminal-phase NSC results to:", out_file, "\n")

thr <- 0.3
cat("\nTop parameters by |NSC| (≥", thr, ") for each matrix:\n")
NSC_tbl %>%
  dplyr::filter(absNSC >= thr) %>%
  dplyr::group_by(Matrix) %>%
  dplyr::slice_head(n = 10) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(Matrix, dplyr::desc(absNSC)) %>%
  print(n = 200)

cat("\n=== Done: Terminal AUC(672–1344 h) sensitivity analysis ===\n")
