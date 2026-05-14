# Code and Data Guide for HAZMAT-D-25-21364

This repository contains the R code and input data used for the PBPK modeling analyses in the manuscript:

**PBPK Modeling of C7 HFPO-TA: Linking Mouse Pharmacokinetics to Human Exposure and Risk through Biomonitoring Data**

The code is organized around four main tasks:

1. calibration and evaluation of the mouse PBPK model;
2. uncertainty, identifiability, and sensitivity analyses for the mouse model;
3. human PBPK extrapolation and Monte Carlo simulation;
4. derivation of the PBPK-based provisional human guidance value (P-HGV).

The repository is intended to make the modeling workflow transparent and reproducible. Some scripts can be run directly, while others are post-processing or sensitivity-analysis scripts that assume the fitted mouse model outputs are already available.

---

## Repository contents

```text
HAZMAT-D-25-21364/
├── Calibration_CD1Male.csv
├── Fit_CD1Male.rds
├── Fit_M.R
├── Model_M.R
├── Fit_H.R
├── Model_H.R
├── P-HGV.R
├── Uncertainty & Identifiability_Inputs_CD1MalePBPK.RData
├── Uncertainty and Identifiability - v3.R
├── Terminal-phase Sensitivity/
│   ├── Calibration_CD1Male.csv
│   ├── Fit_CD1Male.rds
│   ├── Model_M.R
│   └── Terminal-phase Sensitivity.R
└── Structural_Rest Sensitivity/
    ├── Calibration_CD1Male.csv
    ├── Fit_CD1Male.rds
    ├── FittedParameters_CD1Male.csv
    ├── FittedParameters_Rest3_CD1Male.csv
    ├── Fit_M_Rest3.R
    ├── Fit_Rest3_CD1Male.rds
    ├── Model_M.R
    ├── Model_M_Rest3.R
    └── PostProcess_Rest3.R
```

---

## Software requirements

The code was written in R and uses `mrgsolve` for PBPK model simulation. The scripts install missing R packages automatically, but installing the main packages in advance is recommended for a cleaner run.

Core R packages used across the workflow include:

```r
install.packages(c(
  "mrgsolve", "FME", "minpack.lm",
  "dplyr", "tidyr", "readr", "purrr", "stringr",
  "ggplot2", "patchwork", "gridExtra", "ggExtra",
  "future.apply", "progressr", "reshape2", "tibble",
  "magrittr"
))
```

The scripts were developed for a standard R workflow. Running them in RStudio is usually the easiest option because the generated figures and console messages can be inspected immediately. For command-line use, run the scripts from the repository root unless otherwise noted.

---

## Input data

### `Calibration_CD1Male.csv`

This file contains the mouse toxicokinetic calibration dataset for male CD-1 mice. It is used by the mouse PBPK fitting script and related sensitivity analyses.

Required columns:

| Column | Meaning |
|---|---|
| `Time` | Sampling time in hours |
| `Matrix` | Biological matrix or tissue compartment |
| `Conc` | Observed concentration |
| `SD` | Standard deviation, when available |

The script harmonizes matrix names internally. Expected matrix labels include plasma, liver, kidney, adipose tissue/fat, gastrointestinal tract, urine, feces, and rest-of-body.

---

## Main workflow

### Step 1. Fit the mouse PBPK model

Run from the repository root:

```r
source("Fit_M.R")
```

This script:

- loads and compiles the mouse PBPK model from `Model_M.R`;
- reads `Calibration_CD1Male.csv`;
- splits the dataset into calibration and evaluation subsets;
- estimates parameters in log-space using a multi-start fitting strategy;
- evaluates observed-versus-predicted model performance;
- calculates matrix-specific half-lives;
- performs local sensitivity analysis for AUC from 0 to 1344 h;
- saves fitted parameters and intermediate objects for later analyses.

Main outputs include:

```text
Fit_CD1Male.rds
FittedParameters_CD1Male.csv
Residuals_CD1Male.csv
Calibration_Matrix_Time_Curve_Data.csv
Matrix_Time_Curves.tiff
HalfLife_Summary.csv
Sensitivity_AUC0_1344h_NSC.csv
Uncertainty & Identifiability_Inputs_CD1MalePBPK.RData
```

Notes:

- `Fit_M.R` uses `Model_M.R` as the model definition file.
- The fitting procedure uses 40 random starting points in log-space and then refines the best candidate solutions.
- The fitted `.rds` file is also included in the repository, so later analyses can be run without refitting the model if desired.

---

### Step 2. Run uncertainty and identifiability analysis

After Step 1, run:

```r
source("Uncertainty and Identifiability - v3.R")
```

This script uses:

```text
Uncertainty & Identifiability_Inputs_CD1MalePBPK.RData
```

It performs:

- bootstrap-based parameter uncertainty analysis;
- covariance-based Wald confidence interval calculation where available;
- parameter correlation analysis;
- profile likelihood analysis for selected key parameters.

Main outputs include:

```text
Parameter_Uncertainty_BootstrapCI_2.5_97.5.csv
Parameter_Uncertainty_BootstrapCI_KeyParams.csv
Bootstrap_ParameterSamples_All.csv
Parameter_Uncertainty_WaldCI_FromCovariance.csv
Identifiability_CorrelationMatrix_LogSpace.csv
Identifiability_CorrelationHeatmap_KeyParams.tiff
ProfileLikelihood_AllKeyParams.csv
ProfileLikelihood_<parameter>.csv
ProfileLikelihood_<parameter>.tiff
```

This step can take longer than the basic model fitting because it repeatedly refits the model during the bootstrap and profile-likelihood calculations.

---

### Step 3. Run the human PBPK Monte Carlo simulation

Run from the repository root:

```r
source("Fit_H.R")
```

This script:

- loads and compiles the human PBPK model from `Model_H.R`;
- generates 1000 virtual adults using Latin hypercube sampling;
- samples physiological variables, exposure levels, and selected chemical-specific parameters;
- simulates once-daily oral exposure at steady state;
- summarizes the predicted steady-state serum concentration distribution;
- runs a local sensitivity analysis for the human PBPK model.

Main outputs include:

```text
MC_per_id_results.csv
MC_overall_summary.csv
Local_PARAM_NSC_full.csv
Local_PARAM_NSC_rank.csv
```

Key variables sampled in the Monte Carlo analysis include:

- body weight;
- hematocrit;
- adipose tissue volume fraction;
- adipose tissue blood-flow fraction;
- glomerular filtration rate;
- estimated daily intake;
- serum unbound fraction;
- passive diffusion and efflux transport parameters;
- renal basolateral transport parameters;
- tissue partition coefficients.

The output `MC_per_id_results.csv` contains individual-level simulation results and sampled parameter values. The output `MC_overall_summary.csv` provides summary statistics for the simulated population distribution.

---

### Step 4. Derive the P-HGV

Run from the repository root:

```r
source("P-HGV.R")
```

This script uses the human PBPK model to translate an intake-based reference dose scenario into a steady-state serum concentration benchmark.

Main output:

```text
P-HGV.csv
```

The output reports the distribution of PBPK-derived serum concentrations, including minimum, 2.5th percentile, 25th percentile, median, 75th percentile, 97.5th percentile, and maximum values.

This analysis was designed as a screening-level internal-dose benchmark calculation. The resulting P-HGV should therefore be interpreted as a provisional benchmark rather than a definitive regulatory threshold.

---

## Additional analyses

### Terminal-phase sensitivity analysis

Folder:

```text
Terminal-phase Sensitivity/
```

Run from inside the folder:

```r
setwd("Terminal-phase Sensitivity")
source("Terminal-phase Sensitivity.R")
```

This script calculates local normalized sensitivity coefficients for the terminal phase of the mouse toxicokinetic profile, using AUC from 672 to 1344 h.

Main output:

```text
Sensitivity_AUC672_1344h_NSC.csv
```

This analysis was used to check whether the terminal-phase, low-concentration portion of the curve was controlled by the same key parameters as the full-interval AUC analysis.

---

### Structural sensitivity of the rest-of-body compartment

Folder:

```text
Structural_Rest Sensitivity/
```

Run from inside the folder:

```r
setwd("Structural_Rest Sensitivity")
source("Fit_M_Rest3.R")
source("PostProcess_Rest3.R")
```

This analysis evaluates whether the lumped rest-of-body compartment influences model behavior. The rest-of-body compartment is split into three sub-compartments under different volume-flow allocation assumptions, while preserving the overall rest-of-body representation.

Main output folder:

```text
Rest3_StructuralSensitivity_Output/
```

Typical outputs include:

```text
Scenario_Metrics_Rest3.csv
Coverage_Check.csv
CurveCompare_Plasma_Liver_Kidney_Rest.tiff
ReviewerResponse_Logic_Note.txt
Sensitivity_Summary_DeltaMetrics.csv
PerMatrix_Metrics.csv
Pooled_Metrics_Recomputed.csv
AUC_Sensitivity.csv
FoldChange_Summary.csv
FoldChange_Timecourse_<set>.tiff
```

This part of the repository is mainly a structural sensitivity check. It is not required for the basic mouse fitting or human extrapolation workflow.

---

## Suggested run order

For a full rerun from the source data:

```r
# From repository root
source("Fit_M.R")
source("Uncertainty and Identifiability - v3.R")
source("Fit_H.R")
source("P-HGV.R")

# Terminal-phase sensitivity
setwd("Terminal-phase Sensitivity")
source("Terminal-phase Sensitivity.R")
setwd("..")

# Structural sensitivity
setwd("Structural_Rest Sensitivity")
source("Fit_M_Rest3.R")
source("PostProcess_Rest3.R")
setwd("..")
```

For a quicker run, use the fitted model files already provided in the repository and run only the downstream analyses of interest.

---

## Practical notes

- Run scripts from the expected working directory. Most scripts use relative file paths.
- File names containing spaces, such as `Uncertainty and Identifiability - v3.R`, should be quoted when sourced.
- The fitting scripts use parallel processing through `future.apply`. On shared computers or servers, it may be useful to reduce the number of workers before running.
- Some outputs are overwritten when a script is rerun. Save copies of previous outputs if they need to be preserved.
- The model scripts use `mrgsolve::mcode()`, which compiles C++ code. A working R toolchain may be required depending on the operating system.
- Random seeds are set in the scripts to improve reproducibility, but small numerical differences can still occur across R versions, operating systems, and compiler settings.

---

## Troubleshooting

### `mrgsolve` compilation fails

Check that `mrgsolve` is installed correctly and that your R installation has access to a C++ compiler. On Windows, this usually requires Rtools. On macOS, command line developer tools may be needed.

### A script cannot find an input file

Confirm that the working directory is correct. For example, `Fit_M.R`, `Fit_H.R`, and `P-HGV.R` should be run from the repository root, while the terminal-phase and rest-of-body structural sensitivity scripts should be run from their own subfolders.

### Fitting takes a long time

The mouse fitting and uncertainty scripts perform repeated model simulations and refitting. Runtime depends on the number of CPU cores and the local R setup. Reducing the number of parallel workers may help on machines with limited memory.

### Later scripts fail because fitted objects are missing

Run `Fit_M.R` first, or make sure the provided files `Fit_CD1Male.rds` and `Uncertainty & Identifiability_Inputs_CD1MalePBPK.RData` are present in the expected locations.

---

## Citation

If this repository is used, please cite the associated manuscript:

**PBPK Modeling of C7 HFPO-TA: Linking Mouse Pharmacokinetics to Human Exposure and Risk through Biomonitoring Data.**

A formal citation will be added here after publication.
