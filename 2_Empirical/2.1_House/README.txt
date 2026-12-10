House empirical replication: selected specification C
====================================================

Contents
  2.1.1_Code/run_house.R: single self-contained script containing estimation,
    analytical bias correction, standard errors, pooling test, restricted refit,
    console tables, interactive plots, and file exports.
  2.1.2_Data/house_model_panel.csv: processed observations keyed by country and
    actual quarter, including the lag quarter and all response/regressor values.
  2.1.2_Data/README.txt: transformations, timing and column definitions.

Run in RStudio
  Open the saved 2.1.1_Code/run_house.R file and click Source.
  Alternatively, select the entire script and click Run.
  The Console prints full/refined coefficient estimates, standard errors,
  t-statistics, significance flags, country exposures, and the pooling test.
  Plots displays the exposure histogram followed by five IRF pages.
  Each IRF page shows HP and RP responses to one shock. Use Back/Forward or Zoom.
  Output/ contains the full paper-layout figures and all numerical exports.
  house_results$tables contains the displayed data frames for View().

Run with Rscript
  Rscript --vanilla 2.1.1_Code/run_house.R
  Or pass the script's full path from any working directory.
  Optional: --output-dir PATH_TO_OUTPUT or --output-dir=PATH_TO_OUTPUT.
  The HOUSE_OUTPUT_DIR environment variable provides the same option.
  Default output: Output/ beside this README.

Run from an R session
  source("path/to/2.1.1_Code/run_house.R")
  To choose a different output location, set HOUSE_OUTPUT_DIR before source():
    Sys.setenv(HOUSE_OUTPUT_DIR = "path/to/output")
    source("path/to/2.1.1_Code/run_house.R")
  Paths are resolved from the saved script or its standard package layout.
  RStudio editor detection uses rstudioapi when installed, or the IDE's own
  editor context. Running from Code, House, or the project directory also works.
  The returned house_results object contains inputs, estimates and IRF values.

Requirements
  R and the recommended package MASS; tested with R 4.3.3.
  No downloads or automatic package installation are performed.

Sample and preprocessing
  Full sample: 20 countries. Restricted refit: 16 countries.
  Source-level window: 2007-Q1 through 2024-Q4, 72 quarters.
  Growth/demeaning window: 2007-Q2 through 2024-Q4, 71 quarters.
  Estimation responses: 2007-Q3 through 2024-Q4, T=70.
  Lagged responses: 2007-Q2 through 2024-Q3.
  X contains POP, ER, CPI and GDP, contemporaneous with each response.
  The original bandwidth formula K=floor(3*T^(1/5)) gives K=7.

  The supplied CSV is already transformed and demeaned over the full 20-country
  sample at each quarter. The run script only assembles Y and W; it never applies
  growth rates or demeaning again. The restricted sample is not re-centered.
  The original normalization A11=1 and abs(t)>1.64 unit/coefficient screens remain.

Outputs
  coefficients_full.csv / coefficients_refined.csv: unadjusted and bias-corrected
    D=(A,G), standard errors, t-values and fixed/restricted indicators.
  exposures_full.csv / exposures_refined.csv: b estimates, standard errors and
    retained-country indicators.
  fixed_effects_full.csv / fixed_effects_refined.csv: intercepts and standard errors.
  pooling_test.csv: full-sample Q and one-sided upper-tail p-value.
  exposure_histogram.pdf: the selected full-sample b histogram.
  irf_refined.pdf: current active-shock IRF figure, h=0,...,20.
  irf_values.csv / irf_refined.rds: every plotted response and plotting metadata.
  dynamic_roots.csv: refined-country spectral radii.
  estimates.rds / model_inputs.rds: full numerical estimates and model inputs.
  session_info.txt: R and package versions.

IRF convention
  HP precedes RP in the lower Cholesky factor of each refined residual covariance.
  Each Cholesky column is divided by its own diagonal; X impacts equal b_i*G.
  Responses evolve with b_i*A. The active figure includes HP, RP, ER, CPI and GDP;
  POP is omitted because both refined POP coefficients equal zero. Its estimates
  remain in the tables and its data remain in the input CSV. Negative responses
  are retained without clipping or a change of identification.

Verification
  Both Rscript and ordinary source() were executed from unrelated directories.
  The single-file script was also checked with source(chdir=TRUE), full-script
  evaluation from Code/project directories, and a simulated RStudio editor
  context. All 9 CSV exports and 3 RDS objects matched the pre-merge results
  exactly in every mode. The interactive plotting branch produced six pages.
  The RStudio user interface itself was not used for these checks.
  One hundred fifteen exact comparisons passed against the stored selected C: Y/W,
  country order, full/refined parameters and standard errors, selection masks,
  Q/p, all table CSVs and every IRF value. Q=3.1798057976481 and upper-tail
  p=0.00073686891127727. Figure page content and rendered images were also checked.
  Validation logs, prior-package backup and generated outputs are kept outside
  this distributable directory.

  This fixed specification was selected after exploratory analysis; reported
  significance levels are nominal and are not adjusted for that selection.
