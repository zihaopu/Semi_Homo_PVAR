Retail empirical replication
============================

Contents
  2.2.1_Code/run_retail.R
  2.2.2_Data/retail_model_data.rds

Requirements
  R with the MASS package. Tested with R 4.3.3 and MASS 7.3-60.0.1.
  No network access or raw scanner-data files are needed to run this application.

Run
  In RStudio, open the saved 2.2.1_Code/run_retail.R file and click Source,
  or select the whole file and click Run.
  Rscript --vanilla 2.2.1_Code/run_retail.R
  Rscript --vanilla 2.2.1_Code/run_retail.R --output-dir /path/to/results

The script locates the supplied data relative to its own file, so its working
folder does not need to be the application folder. The default output folder is
Output next to this README. A relative --output-dir is relative to the process
working folder. The script can also be run with source("path/to/run_retail.R")
in a regular R session. It requires no objects left in the R workspace.
Set RETAIL_OUTPUT_DIR to redirect output from Source or Run. An explicit
Rscript --output-dir argument takes precedence over this environment variable.

Data
  The RDS is a subset of the previously preprocessed Dominick's Finer Foods
  category-week data. Only the data actually used by the full empirical model
  are included: 21 categories and raw weeks 167 through 218 (52 weeks).
  It contains two plain numeric arrays, with category and week dimension names:

  array: 3 x 21 x 52
    move_total: total units sold.
    avg_price: unit-sales-weighted price, adjusted for package quantity.
    profit: total gross profit.

  Xit: 2 x 21 x 52
    promo_S_share: share of product records with price reduction (S).
    promo_B_share: share of product records with bonus buy (B).

  The preprocessing source aggregates revenue as sum(MOVE * PRICE / QTY),
  gross profit as sum(PROFIT * MOVE * PRICE / 100 / QTY), and unit sales as
  sum(MOVE). The modeling script computes gross margin as gross profit divided
  by revenue (move_total * avg_price).

  Included categories, in modeling order:
    ana bat ber bjc che cig cra cso did fec frd frj fsf gro lnd oat sha sna soa tbr tpa

  In the original selection, fre failed the complete/valid-data screen; cer,
  coo, ptw, sdr, tna, and tti were explicitly excluded. They are not needed for
  the model and are not included in the shared data.

Modeling sample and calculations
  Sales volume is transformed to weekly growth. Gross margin and both promotion
  shares are transformed to weekly differences. After these transformations and
  the one-period endogenous lag, the estimation sample is weeks 169 through 218,
  N=21 and T=50. First-stage estimates use the full 21-category sample. The
  1.64-standard-error screening retains 19 categories (dropping cso and sna).
  All seven free coefficients survive the coefficient screen. The refined model
  reuses the selected first-stage estimates, as in the original implementation.

  The original estimation, bias correction, covariance formulas, pooling-test
  formula, screening threshold, IRF normalization, colors, and plot layout have
  been preserved. The IRF block is evaluated after its refined estimates have
  been computed, allowing the script to run in a clean R session. The unrelated
  CD test, enhanced pooling statistic, information-criterion calculations,
  forecasts, and alternative-model benchmarks are omitted.

Outputs
  full_coefficients.csv       Full bias-corrected D followed by its standard errors.
  full_exposures.csv          Full-sample exposure estimates and standard errors.
  refined_coefficients.csv    Refined bias-corrected D followed by standard errors.
  refined_exposures.csv       Retained exposures and original/refined standard errors.
  pooling_test.csv            N, T, Q, and the upper-tail p-value.
  IRF_Retail.pdf/.png         Eight-panel refined-model impulse responses.
  Retail_b_histogram.pdf      Histogram of all 21 original exposure estimates.
  retail_results.rds         Numerical model, inference, and plot arrays.

Verification
  Compared against the original calculations with only output redirection and
  the necessary execution-order repair. All 23 comparison objects were exactly
  identical, including Y/W, coefficient estimates, standard errors, selection,
  pooling results, IRF arrays, and histogram data. Q=1.664052886423956 and
  p=0.04805093052288854. The IRF PNG is byte-identical to the original output;
  PDF page-content streams for both figures match the manuscript figure files.
  PDF metadata such as creation dates can differ without changing the figures.

The input RDS contains no file paths, machine-specific report objects, or unused
weeks/categories. Generated outputs are not part of the source/data package.
