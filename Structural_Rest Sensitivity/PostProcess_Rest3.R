############################################################
## Post-processing: structural sensitivity (Rest3 PBPK)
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(ggplot2)
})

OUT_DIR <- "Rest3_StructuralSensitivity_Output"
stopifnot(dir.exists(OUT_DIR))

## ---------- Utilities ----------
log_safe10 <- function(x, eps = 1e-12) log10(pmax(as.numeric(x), eps))

calc_metrics <- function(df_long){
  df <- df_long %>%
    filter(is.finite(Conc), is.finite(Pred), Conc > 0, Pred >= 0)
  if(nrow(df) < 3){
    return(tibble(n = nrow(df), R2 = NA_real_, RMSE = NA_real_, MAPE = NA_real_))
  }
  df <- df %>% mutate(LogOBS = log_safe10(Conc), LogPRE = log_safe10(Pred))
  R2 <- tryCatch(summary(lm(LogOBS ~ LogPRE, data = df))$adj.r.squared,
                 error = function(e) NA_real_)
  RMSE <- sqrt(mean((df$Pred - df$Conc)^2, na.rm = TRUE))
  MAPE <- mean(abs((df$Pred - df$Conc) / df$Conc), na.rm = TRUE) * 100
  tibble(n = nrow(df), R2 = R2, RMSE = RMSE, MAPE = MAPE)
}

auc_trap <- function(time, conc){
  ok <- is.finite(time) & is.finite(conc)
  time <- as.numeric(time[ok]); conc <- as.numeric(conc[ok])
  if(length(time) < 2) return(NA_real_)
  o <- order(time)
  time <- time[o]; conc <- conc[o]
  sum((time[-1] - time[-length(time)]) *
        (conc[-1] + conc[-length(conc)]) / 2)
}

## ---------- 1) Scenario-level metrics ----------
metrics_file <- file.path(OUT_DIR, "Scenario_Metrics_Rest3.csv")
stopifnot(file.exists(metrics_file))

scn_metrics <- readr::read_csv(metrics_file, show_col_types = FALSE)

BASE_SCENARIO <- "Split=Equal | dRest=0"
stopifnot(BASE_SCENARIO %in% scn_metrics$Scenario)

base_row <- scn_metrics %>% filter(Scenario == BASE_SCENARIO) %>% slice(1)

delta_metrics <- scn_metrics %>%
  mutate(
    dCalib_R2   = Calib_R2   - base_row$Calib_R2,
    dCalib_RMSE = Calib_RMSE - base_row$Calib_RMSE,
    dCalib_MAPE = Calib_MAPE - base_row$Calib_MAPE,
    dEval_R2    = Eval_R2    - base_row$Eval_R2,
    dEval_RMSE  = Eval_RMSE  - base_row$Eval_RMSE,
    dEval_MAPE  = Eval_MAPE  - base_row$Eval_MAPE
  )

write_csv(delta_metrics,
          file.path(OUT_DIR, "Sensitivity_Summary_DeltaMetrics.csv"))

## ---------- 2) Read joined prediction tables ----------
calib_files <- list.files(OUT_DIR, pattern = "^CalibJoin_.*\\.csv$", full.names = TRUE)
eval_files  <- list.files(OUT_DIR, pattern = "^EvalJoin_.*\\.csv$",  full.names = TRUE)

if(length(calib_files) == 0) stop("No CalibJoin_*.csv found.")
if(length(eval_files)  == 0) warning("No EvalJoin_*.csv found.")

scn_map <- scn_metrics %>%
  mutate(safe_id = gsub("[^A-Za-z0-9]+","_", Scenario)) %>%
  select(Scenario, Split, dRest, safe_id)

read_join_file <- function(path, set_name){
  nm <- basename(path)
  safe_id <- str_remove(nm, paste0("^", set_name, "Join_"))
  safe_id <- str_remove(safe_id, "\\.csv$")
  readr::read_csv(path, show_col_types = FALSE) %>%
    mutate(.file = nm, .set = set_name, safe_id = safe_id)
}

calib_join <- purrr::map_dfr(calib_files, read_join_file, set_name = "Calib")
eval_join  <- if(length(eval_files) > 0)
  purrr::map_dfr(eval_files, read_join_file, set_name = "Eval") else tibble()

join_all <- bind_rows(calib_join, eval_join) %>%
  left_join(scn_map, by = "safe_id") %>%
  filter(!is.na(Scenario))

## ---------- 3) Per-matrix vs pooled metrics ----------
per_matrix_metrics <- join_all %>%
  group_by(.set, Scenario, Split, dRest, Matrix) %>%
  group_modify(~calc_metrics(.x)) %>%
  ungroup()

write_csv(per_matrix_metrics,
          file.path(OUT_DIR, "PerMatrix_Metrics.csv"))

pooled_metrics <- join_all %>%
  group_by(.set, Scenario, Split, dRest) %>%
  group_modify(~calc_metrics(.x)) %>%
  ungroup() %>%
  rename(Pooled_n = n, Pooled_R2 = R2,
         Pooled_RMSE = RMSE, Pooled_MAPE = MAPE)

write_csv(pooled_metrics,
          file.path(OUT_DIR, "Pooled_Metrics_Recomputed.csv"))

## ---------- 4) AUC(0–1344 h) sensitivity ----------
AUC_MAX <- 1344

auc_tbl <- join_all %>%
  filter(Time <= AUC_MAX, is.finite(Pred), Pred >= 0) %>%
  group_by(.set, Scenario, Split, dRest, Matrix) %>%
  summarise(AUC_Pred = auc_trap(Time, Pred), .groups = "drop")

auc_base <- auc_tbl %>%
  filter(Scenario == BASE_SCENARIO) %>%
  select(.set, Matrix, AUC_base = AUC_Pred)

auc_sens <- auc_tbl %>%
  left_join(auc_base, by = c(".set","Matrix")) %>%
  mutate(pct_AUC_change = 100 * (AUC_Pred - AUC_base) / AUC_base)

write_csv(auc_sens,
          file.path(OUT_DIR, "AUC_Sensitivity.csv"))

## ---------- 5) Fold-change time courses ----------
base_pred <- join_all %>%
  filter(Scenario == BASE_SCENARIO) %>%
  select(.set, Time, Matrix, Pred_base = Pred)

fold_tbl <- join_all %>%
  select(.set, Scenario, Split, dRest, Time, Matrix, Pred) %>%
  left_join(base_pred, by = c(".set","Time","Matrix")) %>%
  filter(is.finite(Pred), is.finite(Pred_base),
         Pred > 0, Pred_base > 0) %>%
  mutate(
    ratio = Pred / Pred_base,
    log2FC = log2(ratio)
  ) %>%
  filter(is.finite(log2FC))

fold_summary <- fold_tbl %>%
  group_by(.set, Scenario, Split, dRest, Matrix) %>%
  summarise(
    max_ratio = max(ratio, na.rm = TRUE),
    min_ratio = min(ratio, na.rm = TRUE),
    max_abs_log2FC = max(abs(log2FC), na.rm = TRUE),
    .groups = "drop"
  )

write_csv(fold_summary,
          file.path(OUT_DIR, "FoldChange_Summary.csv"))

key_mats <- c("Plasma","Kidney","Liver","Rest")
plot_set <- if(any(fold_tbl$.set == "Eval")) "Eval" else "Calib"

plot_df <- fold_tbl %>%
  filter(Matrix %in% key_mats, .set == plot_set) %>%
  mutate(Scenario = factor(Scenario, levels = unique(scn_metrics$Scenario)))

if(nrow(plot_df) > 0){
  p_fc <- ggplot(plot_df, aes(Time, ratio, group = Scenario, linetype = Scenario)) +
    geom_hline(yintercept = 1, linewidth = 0.5) +
    geom_line(linewidth = 0.7, alpha = 0.9, na.rm = TRUE) +
    scale_x_log10(
      breaks = c(0.25,0.5,1,2,4,8,12,24,96,168,336,672,1344),
      labels = scales::label_number()
    ) +
    facet_wrap(~Matrix, scales = "free_y") +
    labs(
      x = "Time (h, log scale)",
      y = "Fold-change vs baseline",
      title = paste0("Structural sensitivity vs baseline (", plot_set, ")")
    ) +
    theme_classic()

  ggsave(file.path(OUT_DIR,
                   paste0("FoldChange_Timecourse_", plot_set, ".tiff")),
         p_fc, width = 11, height = 7, dpi = 300)
}

cat("=== Post-processing completed. Outputs saved to:", OUT_DIR, "===\n")
