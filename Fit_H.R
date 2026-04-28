############################################################
## Monte Carlo simulation (mrgsolve) — Human PBPK for C7-HFPO-TA
############################################################

## 0) Packages
req <- c("mrgsolve","dplyr","readr","magrittr")
for(p in req){ if(!requireNamespace(p, quietly = TRUE)) install.packages(p) }
invisible(lapply(req, library, character.only = TRUE))

## 1) Load & compile model
if (file.exists("Model_H.R")) source("Model_H.R")
get_model_code <- function(){
  if (exists("Model_H.code", inherits = TRUE)) get("Model_H.code", inherits = TRUE)
  else stop("Couldn't find `Model_H.code`. Please provide it (e.g., via Model_H.R).")
}
MODEL_NAME <- paste0("Model_H_", format(Sys.time(), "%Y%m%d%H%M%S"))
Mod <- mrgsolve::mcode(MODEL_NAME, get_model_code())

## 2) Settings
set.seed(2025)
N_ind <- 1000
tg_ss <- mrgsolve::tgrid(start = 0, end = 48, delta = 1)

## 3) Sampling helpers (LHS; truncated normal & lognormal)
qLHS <- function(n){ u <- ((0:(n-1)) + runif(n))/n; sample(u, size = n, replace = FALSE) }
rtnorm_lhs <- function(n, mean, sd, low, high){
  u <- qLHS(n); x <- qnorm(u, mean = mean, sd = sd); k <- 0
  while(any(x < low | x > high) && k < 50){
    idx <- which(x < low | x > high); u2 <- runif(length(idx))
    x[idx] <- qnorm(u2, mean = mean, sd = sd); k <- k + 1
  }
  pmin(pmax(x, low), high)
}
rlnorm_lhs <- function(n, gmean, gcv, low, high){
  sigma <- sqrt(log(1 + gcv^2)); mu <- log(gmean) - 0.5*sigma^2
  u <- qLHS(n); x <- qlnorm(u, meanlog = mu, sdlog = sigma); k <- 0
  while(any(x < low | x > high) && k < 50){
    idx <- which(x < low | x > high); u2 <- runif(length(idx))
    x[idx] <- qlnorm(u2, meanlog = mu, sdlog = sigma); k <- k + 1
  }
  pmin(pmax(x, low), high)
}
sd_from_cv <- function(mean, cv) pmax(1e-12, mean*cv)

## 4) Physiological sampling
BW_kg <- rlnorm_lhs(n = N_ind, gmean = 65, gcv = 0.18, low = 45,  high = 100)
Htc   <- rtnorm_lhs(n = N_ind, mean  = 0.44, sd = 0.03, low = 0.36, high = 0.52)
VFC   <- rtnorm_lhs(n = N_ind, mean  = 0.21, sd = 0.03, low = 0.12, high = 0.35)
QFC   <- rtnorm_lhs(n = N_ind, mean  = 0.015, sd = 0.005, low = 0.007, high = 0.03)
GFRC  <- rlnorm_lhs(n = N_ind, gmean = 24.19, gcv = 0.20, low = 12,   high = 40)

## 5) Chemical/transport parameters
CVbase <- 0.20
PL0    <- 0.425147
PK0    <- 0.30137
PF0    <- 0.049166
PRest0 <- 0.392008

mu <- list(
  Free=0.009062, KeffluxC=0.7619, Kdif=1.9401e-5,
  Vmax_baso_invitro=439.2, RAFbaso=1.0, Km_baso=20.1,
  PL=PL0, PK=PK0, PF=PF0, PRest=PRest0
)
bounds <- list(
  Free=c(0.001,0.03), KeffluxC=c(0.1,3.0), Kdif=c(1.0e-6,1.0e-4),
  Vmax_baso_invitro=c(50,1500), RAFbaso=c(0.2,2.0), Km_baso=c(0.5,50),
  PL=c(0.01,5.0), PK=c(0.01,5.0), PF=c(0.01,5.0), PRest=c(0.01,5.0)
)
draw_param_unweighted <- function(name){
  mean <- mu[[name]]; b <- bounds[[name]]
  rtnorm_lhs(N_ind, mean=mean, sd=sd_from_cv(mean, CVbase), low=b[1], high=b[2])
}
Free              <- draw_param_unweighted("Free")
KeffluxC          <- draw_param_unweighted("KeffluxC")
Kdif              <- draw_param_unweighted("Kdif")
Vmax_baso_invitro <- draw_param_unweighted("Vmax_baso_invitro")
RAFbaso           <- draw_param_unweighted("RAFbaso")
Km_baso           <- draw_param_unweighted("Km_baso")
PL                <- draw_param_unweighted("PL")
PK                <- draw_param_unweighted("PK")
PF                <- draw_param_unweighted("PF")
PRest             <- draw_param_unweighted("PRest")

## 6) EDI sampling (ng/kg/day)
EDI_gmean <- 0.19
EDI_gcv   <- 0.30
EDI_low   <- 0.01
EDI_high  <- 0.32
EDI_ngkg_day <- rlnorm_lhs(n = N_ind, gmean = EDI_gmean, gcv = EDI_gcv,
                           low = EDI_low, high = EDI_high)

## 7) Assemble idata
idata <- data.frame(
  ID=1:N_ind, BW=BW_kg, Htc=Htc, VFC=VFC, QFC=QFC, GFRC=GFRC,
  Free=Free, KeffluxC=KeffluxC, Kdif=Kdif,
  Vmax_baso_invitro=Vmax_baso_invitro, RAFbaso=RAFbaso, Km_baso=Km_baso,
  PL=PL, PK=PK, PF=PF, PRest=PRest,
  EDI_ngkg_day = EDI_ngkg_day
)

## 8) Steady-state dosing events
amt_mg <- idata$EDI_ngkg_day * 1e-6 * idata$BW

build_ss_event_df <- function(id, amt, cmt_name="AST") {
  ei <- as.data.frame(mrgsolve::ev(time=0, amt=amt, ii=24, ss=1))
  ei$ID  <- as.integer(id)
  ei$cmt <- cmt_name
  ei
}
events_list <- Map(build_ss_event_df, idata$ID, amt_mg)
events_ss <- do.call(rbind, events_list)
events_ss <- events_ss[order(events_ss$ID, events_ss$time), ]

## 9) Ensure AST starts at 0
ini_obj  <- mrgsolve::init(Mod); ini_list <- as.list(ini_obj)
if ("AST" %in% names(ini_list)) ini_list$AST <- 0
ini_vec  <- unlist(ini_list)

## 10) Simulate steady-state 0–48 h
out_ss <- Mod %>%
  mrgsolve::update(rtol = 1e-5, atol = 1e-8, maxsteps = 2e5) %>%
  mrgsolve::mrgsim_d(
    data   = events_ss,
    idata  = idata,
    tgrid  = tg_ss,
    req    = c("Plasma_ppb")
  ) %>% as.data.frame()

## 11) Per-ID steady-state metrics
per_id <- out_ss %>%
  dplyr::group_by(ID) %>%
  dplyr::summarise(
    steady_mean_ppb   = mean(Plasma_ppb, na.rm = TRUE),
    steady_median_ppb = median(Plasma_ppb, na.rm = TRUE),
    steady_sd_ppb     = sd(Plasma_ppb, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::left_join(idata, by = "ID") %>%
  dplyr::mutate(Dose_ngkg_day = EDI_ngkg_day)

## 12) Overall summary
x <- per_id$steady_mean_ppb
overall <- dplyr::tibble(
  N                 = length(x),
  Metric_window     = "steady-state; 48 h profile (1 h step)",
  Plasma_ppb_mean   = mean(x, na.rm = TRUE),
  Plasma_ppb_median = median(x, na.rm = TRUE),
  Plasma_ppb_sd     = sd(x, na.rm = TRUE),
  Plasma_ppb_min    = min(x, na.rm = TRUE),
  Plasma_ppb_p2.5   = as.numeric(stats::quantile(x, probs = 0.025, na.rm = TRUE)),
  Plasma_ppb_p25    = as.numeric(stats::quantile(x, probs = 0.25,  na.rm = TRUE)),
  Plasma_ppb_p75    = as.numeric(stats::quantile(x, probs = 0.75,  na.rm = TRUE)),
  Plasma_ppb_p97.5  = as.numeric(stats::quantile(x, probs = 0.975, na.rm = TRUE)),
  Plasma_ppb_max    = max(x, na.rm = TRUE),
  EDI_center        = EDI_gmean,
  EDI_gcv           = EDI_gcv,
  EDI_range_used    = paste0("[", EDI_low, ", ", EDI_high, "]")
)

## 13) Save outputs
readr::write_csv(per_id,  "MC_per_id_results.csv")
readr::write_csv(overall, "MC_overall_summary.csv")

print(overall)
cat("\nSaved:\n - MC_per_id_results.csv (per-ID metrics & sampled params)\n",
    " - MC_overall_summary.csv (overall summary)\n", sep = "")

############################################################
## Local sensitivity on MODEL $PARAM
############################################################

baseline_param <- list(
  BW                   = 65,
  Htc                  = 0.44,
  QFC                  = 0.015,
  VFC                  = 0.21,
  GFRC                 = 24.19,

  Vmax_baso_invitro    = 479,
  Km_baso              = 2.068,
  Vmax_apical_invitro  = 37400,
  Km_apical            = 77.5,
  RAFapi               = 0.0007,
  RAFbaso              = 1.0,
  Kdif                 = 0.001178,
  KeffluxC             = 0.09362,
  Free                 = 0.003792,
  PL                   = PL0,
  PK                   = PK0,
  PF                   = PF0,
  PRest                = PRest0
)

build_ss_event_one <- function(Mod, BW_val, EDI_val) {
  cmt_idx <- which(names(mrgsolve::init(Mod)) == "AST")
  if (length(cmt_idx) != 1) stop("Cannot locate compartment index for 'AST' in $INIT.")
  amt_mg <- EDI_val * 1e-6 * BW_val
  e <- as.data.frame(mrgsolve::ev(time = 0, amt = amt_mg, ii = 24, ss = 1))
  e$ID  <- 1L
  e$cmt <- as.integer(cmt_idx)
  e
}

run_y_from_param <- function(parset, EDI_val =0.19) {
  par_use <- modifyList(baseline_param, parset)
  ev1 <- build_ss_event_one(Mod, BW_val = par_use$BW, EDI_val = EDI_val)
  out <- Mod %>%
    mrgsolve::param(par_use) %>%
    mrgsolve::update(rtol = 1e-6, atol = 1e-9, maxsteps = 5e5) %>%
    mrgsolve::mrgsim_d(data = ev1, tgrid = tg_ss, req = "Plasma_ppb") %>%
    as.data.frame()
  median(out$Plasma_ppb, na.rm = TRUE)
}

sa_params <- c(
  "Htc","QFC","VFC","GFRC",
  "Vmax_baso_invitro","Km_baso",
  "Vmax_apical_invitro","Km_apical",
  "RAFapi","RAFbaso","Kdif","KeffluxC",
  "Free",
  "PL","PK","PF","PRest"
)

local_param_nsc <- function(params, names_to_test, delta = 0.10) {
  Y0 <- run_y_from_param(list(), EDI_val = EDI_gmean)
  if(!is.finite(Y0) || Y0 <= 0) stop("Baseline Y0 invalid.")
  eps <- 1e-16
  rows <- lapply(names_to_test, function(pn){
    p0 <- params[[pn]]
    if (!is.finite(p0) || p0 == 0) {
      return(data.frame(parameter=pn, p0=p0, Y0=Y0,
                        NSC_abs=NA_real_, NSC_signed=NA_real_,
                        Y_plus=NA_real_, Y_minus=NA_real_))
    }
    p_plus  <- p0 * (1 + delta)
    p_minus <- p0 * (1 - delta)
    Y_plus  <- run_y_from_param(setNames(list(p_plus),  pn), EDI_val = EDI_gmean)
    Y_minus <- run_y_from_param(setNames(list(p_minus), pn), EDI_val = EDI_gmean)

    Y_plus  <- max(Y_plus,  eps)
    Y_minus <- max(Y_minus, eps)
    slope <- (log(Y_plus) - log(Y_minus)) / (log(p_plus) - log(p_minus))

    data.frame(
      parameter  = pn,
      p0         = p0,
      Y0         = Y0,
      NSC_abs    = abs(slope),
      NSC_signed = slope,
      Y_plus     = Y_plus,
      Y_minus    = Y_minus
    )
  })
  out <- do.call(rbind, rows)
  out[order(-out$NSC_abs), , drop = FALSE]
}

nsc_param_tbl  <- local_param_nsc(baseline_param, sa_params, delta = 0.10)
nsc_param_full <- nsc_param_tbl[, c("parameter","p0","Y0","NSC_abs","NSC_signed","Y_plus","Y_minus")]
nsc_param_rank <- transform(nsc_param_full[order(-nsc_param_full$NSC_abs), ],
                            rank = seq_len(nrow(nsc_param_full)))[, c("rank","parameter","NSC_abs","NSC_signed","p0","Y0")]

readr::write_csv(nsc_param_full, "Local_PARAM_NSC_full.csv")
readr::write_csv(nsc_param_rank, "Local_PARAM_NSC_rank.csv")

cat("\nSaved:\n - Local_PARAM_NSC_full.csv (central-diff NSC on $PARAM; Y=median Css proxy)\n",
    " - Local_PARAM_NSC_rank.csv (ranking by |NSC|; BW not perturbed)\n", sep = "")
