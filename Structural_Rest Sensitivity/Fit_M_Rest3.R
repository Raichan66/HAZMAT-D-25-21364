############################################################
## CD1 male mouse PBPK — structural sensitivity (Rest split)
############################################################

## 0. Packages
.req_pkgs <- c(
  "mrgsolve","magrittr","dplyr","tidyr","ggplot2","FME",
  "minpack.lm","readr","purrr","stringr","patchwork","future.apply"
)
for(p in .req_pkgs){
  if(!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}
plan(multisession, workers = max(1, parallel::detectCores() - 1))
options(max.print = 200)

## 1. User settings
DATA_FILE  <- "Calibration_CD1Male.csv"
MODEL_FILE <- "Model_M_rest3.R"

FITTED_PARAM_CSV <- "FittedParameters_CD1Male.csv"
FITTED_RDS       <- "Fit_CD1Male.rds"

DREST_GRID <- c(0.0, 0.25, 0.50, 0.75)

REST_SPLITS <- list(
  Equal            = list(V = c(1/3, 1/3, 1/3), Q = c(1/3, 1/3, 1/3)),
  FastHeavyFlow    = list(V = c(0.40, 0.40, 0.20), Q = c(0.50, 0.30, 0.20)),
  SlowHeavyStorage = list(V = c(0.20, 0.40, 0.40), Q = c(0.20, 0.30, 0.50))
)

REFIT <- FALSE

EVAL_RATIO <- 0.30
SEED_SPLIT <- 527

OUT_DIR <- "Rest3_StructuralSensitivity_Output"
dir.create(OUT_DIR, showWarnings = FALSE)

log_safe10 <- function(x, eps = 1e-12) log10(pmax(as.numeric(x), eps))
round_time <- function(x) round(as.numeric(x), 10)

## 2. Load model
stopifnot(file.exists(MODEL_FILE))
source(MODEL_FILE)
Mod_Rest3 <- mcode("CD1MalePBPK_Rest3", CD1MalePBPK_Rest3.code)

## 3. Read and format data
stopifnot(file.exists(DATA_FILE))
raw_dat <- readr::read_csv(DATA_FILE, show_col_types = FALSE)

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
    Time   = as.numeric(Time),
    Matrix = tolower(Matrix),
    Matrix = dplyr::recode(Matrix, !!!name_map, .default = Matrix),
    Matrix = dplyr::case_when(
      Matrix == "gi" ~ "GI",
      Matrix == "GI" ~ "GI",
      TRUE           ~ stringr::str_to_title(Matrix)
    )
  ) %>%
  arrange(Matrix, Time)

stopifnot(all(c("Time","Matrix","Conc") %in% names(calib_dat)))

## 3.1 Calibration / evaluation split
set.seed(SEED_SPLIT)
all_dat <- calib_dat %>%
  group_by(Matrix) %>%
  mutate(flag = if (n() < 2) {
    "calib"
  } else ifelse(row_number() %in% sample(row_number(),
                                         size = ceiling(n() * EVAL_RATIO)),
                "eval", "calib")) %>%
  ungroup()

calib_fit_dat <- all_dat %>% filter(flag == "calib")
eval_dat      <- all_dat %>% filter(flag == "eval")

## 4. Load baseline parameters
load_pars_from_csv <- function(path){
  if(!file.exists(path)) return(NULL)
  df <- readr::read_csv(path, show_col_types = FALSE)
  if(!all(c("Parameter","Value") %in% names(df))) return(NULL)
  vals <- as.numeric(df$Value); names(vals) <- df$Parameter
  vals
}
load_pars_from_rds <- function(path){
  if(!file.exists(path)) return(NULL)
  fit <- readRDS(path)
  if(!is.null(fit$par)) return(exp(fit$par))
  NULL
}
get_model_defaults <- function(mod){
  vals <- as.list(param(mod)) |> unlist(use.names = TRUE) |> as.numeric()
  names(vals) <- names(param(mod))
  vals
}

pars_est <- load_pars_from_csv(FITTED_PARAM_CSV)
if(is.null(pars_est)) pars_est <- load_pars_from_rds(FITTED_RDS)

defaults  <- get_model_defaults(Mod_Rest3)
pars_base <- defaults
if(!is.null(pars_est)){
  common <- intersect(names(pars_base), names(pars_est))
  pars_base[common] <- pars_est[common]
}

## 5. Scenario override
make_override <- function(dRest, split){
  list(
    dRest   = dRest,
    VRest1f = split$V[1],
    VRest2f = split$V[2],
    VRest3f = split$V[3],
    QRest1f = split$Q[1],
    QRest2f = split$Q[2],
    QRest3f = split$Q[3]
  )
}

## 6. Prediction function
pred_rest3 <- function(pars_lin,
                       override = list(),
                       dose_mgkg = 1,
                       BW = 0.033,
                       samp_times = NULL,
                       delta_out = 0.1){

  pars2 <- pars_lin
  if(length(override)){
    for(nm in names(override)) pars2[nm] <- override[[nm]]
  }

  ev1 <- ev(ID = 1, time = 0, amt = dose_mgkg * BW, cmt = "AST")

  if(is.null(samp_times)){
    samp_times <- c(0, 0.25, 0.5, 1, 2, 4, 8, 12, 24, 96, 168, 336, 672, 1008, 1344)
  }
  samp_times   <- sort(unique(as.numeric(samp_times)))
  samp_times_r <- round_time(samp_times)

  tg <- tgrid(
    start = min(samp_times),
    end   = max(samp_times),
    delta = delta_out,
    add   = samp_times
  )

  out <- tryCatch({
    Mod_Rest3 %>%
      param(pars2) %>%
      update(rtol = 1e-4, atol = 1e-8, maxsteps = 5e5) %>%
      mrgsim_d(data = ev1, tgrid = tg)
  }, error = function(e){
    message("mrgsim_d failed: ", e$message)
    return(NULL)
  })

  if(is.null(out)){
    df_sub <- data.frame(Time = samp_times_r)
    wanted <- c("Plasma","Liver","Kidney","Fat","Rest","GI","Urine","Feces")
    for(w in wanted) df_sub[[w]] <- NA_real_
    return(df_sub)
  }

  df <- as.data.frame(out) %>%
    dplyr::rename(Time = time) %>%
    dplyr::mutate(Time = round_time(Time))

  keep_cols <- c(
    "Time",
    "Plasma_ppb","Liver_ppb","Kidney_ppb","Fat_ppb","Rest_ppb","GI_ppb",
    "UrineConc_ppb","FecesConc_ppb"
  )
  keep_cols <- intersect(keep_cols, names(df))

  df2 <- df %>%
    dplyr::select(all_of(keep_cols)) %>%
    dplyr::rename(
      Plasma = Plasma_ppb,
      Liver  = Liver_ppb,
      Kidney = Kidney_ppb,
      Fat    = Fat_ppb,
      Rest   = Rest_ppb,
      GI     = GI_ppb,
      Urine  = UrineConc_ppb,
      Feces  = FecesConc_ppb
    ) %>%
    dplyr::mutate(dplyr::across(-Time, as.numeric))

  df2 %>%
    dplyr::filter(Time %in% samp_times_r) %>%
    dplyr::arrange(Time)
}

## 7. Join predictions
predict_join_long <- function(dat_obs, pars_lin, override){
  dat_obs2 <- dat_obs %>%
    mutate(Time = round_time(Time)) %>%
    filter(Time > 0)

  pred <- pred_rest3(pars_lin, override = override, samp_times = dat_obs2$Time)

  dat_obs2 %>%
    left_join(
      pred %>% tidyr::pivot_longer(-Time, names_to = "Matrix", values_to = "Pred"),
      by = c("Time","Matrix")
    )
}

## 8. Coverage check
coverage_check <- function(dat_obs, pars_lin, override){
  dat_obs2 <- dat_obs %>%
    mutate(Time = round_time(Time)) %>%
    filter(Time > 0)

  pred <- pred_rest3(pars_lin, override = override, samp_times = dat_obs2$Time)

  mats <- sort(unique(dat_obs2$Matrix))
  bind_rows(lapply(mats, function(m){
    n_obs  <- sum(dat_obs2$Matrix == m)
    n_pred <- if(m %in% names(pred)) sum(is.finite(pred[[m]])) else 0
    data.frame(Matrix = m, n_obs = n_obs, n_pred = n_pred)
  }))
}

## 9. Metrics
calc_metrics <- function(dat_long){
  df <- dat_long %>%
    filter(is.finite(Conc), is.finite(Pred), Conc > 0, Pred >= 0)

  if(nrow(df) < 3){
    return(list(R2 = NA_real_, RMSE = NA_real_, MAPE = NA_real_, n = nrow(df)))
  }

  df <- df %>% mutate(LogOBS = log_safe10(Conc), LogPRE = log_safe10(Pred))

  R2   <- tryCatch(summary(lm(LogOBS ~ LogPRE, data = df))$adj.r.squared,
                   error = function(e) NA_real_)
  RMSE <- sqrt(mean((df$Pred - df$Conc)^2, na.rm = TRUE))
  MAPE <- mean(abs((df$Pred - df$Conc)/df$Conc), na.rm = TRUE) * 100

  list(R2 = R2, RMSE = RMSE, MAPE = MAPE, n = nrow(df))
}

## 10. Structural sensitivity scenarios
scenario_tbl <- list()
coverage_tbl <- list()

for(split_name in names(REST_SPLITS)){
  split <- REST_SPLITS[[split_name]]
  for(dv in DREST_GRID){

    scn_id  <- paste0("Split=", split_name, " | dRest=", dv)
    override <- make_override(dv, split)

    cov_cal <- coverage_check(calib_fit_dat, pars_base, override) %>%
      mutate(Set = "Calibration", Scenario = scn_id, Split = split_name, dRest = dv)
    coverage_tbl[[paste0(scn_id,"_cal")]] <- cov_cal

    if(nrow(eval_dat) > 0){
      cov_ev <- coverage_check(eval_dat, pars_base, override) %>%
        mutate(Set = "Evaluation", Scenario = scn_id, Split = split_name, dRest = dv)
      coverage_tbl[[paste0(scn_id,"_ev")]] <- cov_ev
    }

    calib_long <- predict_join_long(calib_fit_dat, pars_base, override)
    eval_long  <- if(nrow(eval_dat) > 0) predict_join_long(eval_dat, pars_base, override) else NULL

    m_cal  <- calc_metrics(calib_long)
    m_eval <- if(!is.null(eval_long)) calc_metrics(eval_long) else list(R2=NA, RMSE=NA, MAPE=NA, n=0)

    scenario_tbl[[scn_id]] <- data.frame(
      Scenario = scn_id,
      Split = split_name,
      dRest = dv,
      Calib_n = m_cal$n,
      Calib_R2 = m_cal$R2,
      Calib_RMSE = m_cal$RMSE,
      Calib_MAPE = m_cal$MAPE,
      Eval_n = m_eval$n,
      Eval_R2 = m_eval$R2,
      Eval_RMSE = m_eval$RMSE,
      Eval_MAPE = m_eval$MAPE,
      stringsAsFactors = FALSE
    )

    safe_id <- gsub("[^A-Za-z0-9]+","_", scn_id)
    readr::write_csv(calib_long, file.path(OUT_DIR, paste0("CalibJoin_", safe_id, ".csv")))
    if(!is.null(eval_long)){
      readr::write_csv(eval_long, file.path(OUT_DIR, paste0("EvalJoin_", safe_id, ".csv")))
    }
  }
}

scenario_df <- bind_rows(scenario_tbl) %>%
  arrange(Split, dRest)
readr::write_csv(scenario_df, file.path(OUT_DIR, "Scenario_Metrics_Rest3.csv"))

coverage_df <- bind_rows(coverage_tbl) %>%
  arrange(Set, Split, dRest, Matrix)
readr::write_csv(coverage_df, file.path(OUT_DIR, "Coverage_Check.csv"))

## 11. Curve comparison plots
PLOT_SPLIT <- "Equal"
PLOT_DREST <- c(0.0, 0.5, 0.75)
plot_mats  <- c("Plasma","Liver","Kidney","Rest")

plot_obs <- calib_dat %>%
  mutate(Time = round_time(Time)) %>%
  filter(Time > 0, Matrix %in% plot_mats)

pred_stack <- purrr::map_dfr(PLOT_DREST, function(dv){
  override <- make_override(dv, REST_SPLITS[[PLOT_SPLIT]])
  pred <- pred_rest3(pars_base, override = override,
                     samp_times = sort(unique(plot_obs$Time)),
                     delta_out = 0.05)
  pred %>%
    tidyr::pivot_longer(-Time, names_to = "Matrix", values_to = "Pred") %>%
    filter(Matrix %in% plot_mats) %>%
    mutate(dRest = dv, Scenario = paste0("dRest=", dv))
})

plot_df <- plot_obs %>%
  left_join(pred_stack, by = c("Time","Matrix"))

p_curve <- ggplot(plot_df, aes(Time, Conc)) +
  geom_point(size = 2, alpha = 0.75) +
  geom_line(aes(y = Pred, linetype = Scenario, group = Scenario),
            linewidth = 0.9, na.rm = TRUE) +
  scale_x_log10(
    breaks = c(0.25,0.5,1,2,4,8,12,24,96,168,336,672,1344),
    labels = scales::label_number()
  ) +
  facet_wrap(~Matrix, scales = "free_y") +
  labs(
    x = "Time (h, log scale)",
    y = "Concentration (ppb)",
    title = paste0("Structural sensitivity: Rest split (", PLOT_SPLIT, ")")
  ) +
  theme_classic()

ggsave(file.path(OUT_DIR, "CurveCompare_Plasma_Liver_Kidney_Rest.tiff"),
       p_curve, width = 11, height = 7, dpi = 300)

## 12. Reviewer note
note_txt <- c(
  "Structural sensitivity (tissue lumping):",
  "- Rest-of-body was split into three sub-compartments while preserving",
  "  the volume-weighted mean partition coefficient (PRest).",
  "- No refitting was performed because sub-compartment parameters are",
  "  not identifiable from a single composite Rest dataset.",
  "- Model predictions across split scenarios were compared using",
  "  standard goodness-of-fit metrics and time-course overlays."
)
writeLines(note_txt, con = file.path(OUT_DIR, "ReviewerResponse_Logic_Note.txt"))

message("=== Structural sensitivity analysis completed ===")
