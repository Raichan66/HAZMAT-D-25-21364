############################################################
## P-HGV predictor — Human PBPK (C7 HFPO-TA)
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

## 3) Sampling helpers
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
mu <- list(
  Free=0.003792, KeffluxC=0.09362, Kdif=0.001178,
  Vmax_baso_invitro=479, RAFbaso=1.0, Km_baso=2.068
)
bounds <- list(
  Free=c(0.001,0.03), KeffluxC=c(0.1,3.0), Kdif=c(1.0e-6,1.0e-4),
  Vmax_baso_invitro=c(50,1500), RAFbaso=c(0.2,2.0), Km_baso=c(0.5,50)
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

## 6) EDI (ng/kg/day)
EDI_gmean <- 3
EDI_gcv   <- 0
EDI_low   <- 3
EDI_high  <- 3
EDI_ngkg_day <- rlnorm_lhs(n = N_ind, gmean = EDI_gmean, gcv = EDI_gcv,
                           low = EDI_low, high = EDI_high)

## 7) Assemble idata
idata <- data.frame(
  ID=1:N_ind, BW=BW_kg, Htc=Htc, VFC=VFC, QFC=QFC, GFRC=GFRC,
  Free=Free, KeffluxC=KeffluxC, Kdif=Kdif,
  Vmax_baso_invitro=Vmax_baso_invitro, RAFbaso=RAFbaso, Km_baso=Km_baso,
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

## 10) Simulate steady-state (0–48 h)
out_ss <- Mod %>%
  mrgsolve::update(rtol = 1e-5, atol = 1e-8, maxsteps = 2e5) %>%
  mrgsolve::mrgsim_d(
    data   = events_ss,
    idata  = idata,
    tgrid  = tg_ss,
    req    = c("Plasma_ppb")
  ) %>% as.data.frame()

## 11) Per-ID metrics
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

## 12) P-HGV summary
x <- per_id$steady_mean_ppb

P_HGV <- dplyr::tibble(
  P_HGV_plasma_ppb_min     = min(x, na.rm = TRUE),
  P_HGV_plasma_ppb_p2.5    = as.numeric(stats::quantile(x, probs = 0.025, na.rm = TRUE)),
  P_HGV_plasma_ppb_p25     = as.numeric(stats::quantile(x, probs = 0.25,  na.rm = TRUE)),
  P_HGV_plasma_ppb_median  = median(x, na.rm = TRUE),
  P_HGV_plasma_ppb_p75     = as.numeric(stats::quantile(x, probs = 0.75,  na.rm = TRUE)),
  P_HGV_plasma_ppb_p97.5   = as.numeric(stats::quantile(x, probs = 0.975, na.rm = TRUE)),
  P_HGV_plasma_ppb_max     = max(x, na.rm = TRUE)
)

readr::write_csv(P_HGV, "P-HGV.csv")
print(P_HGV)
cat("\nSaved:\n - P-HGV.csv (summary values)\n", sep = "")
