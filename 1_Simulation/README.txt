Simulation replication
======================

1.1_Esitmation contains the three estimation experiments.
  Independe_DPHM_restricted_C1_2.R                     M1
  GARCH_DPHM_restricted_C1_2.R                         M2
  Independe_DPHM_restricted_CD_Sigma_OLS_debias_C1_2.R  M3

1.2_Test contains six pooling-test scripts.
  Pooling_size_PVAR_asym_bbarDbc.R       M1, B1
  Pooling_size_PVAR_GARCH_bbarDbc.R      M2, B1
  Pooling_size_PVAR_asym_CD_bbarDbc.R    M3, B1
  Pooling_power_PVAR_asym_bbarDbc.R      M1, B2 or B3
  Pooling_power_PVAR_GARCH_bbarDbc.R     M2, B2 or B3
  Pooling_power_PVAR_asym_CD_bbarDbc.R   M3, B2 or B3

Requirements and running
------------------------
Use R with MASS, foreach, and doRNG installed. Each saved script can be run
with Rscript, source(), or RStudio Source. It generates its own simulated data.
CSV and PDF results are written to the Output folder beside the script.
To redirect them, set options(simulation.output_dir = "your/output/folder").

The default experiment has 5000 replications at each of the nine cells
N = 25, 50, 100 and T = N, 2N, 3N. Scripts use a sequential foreach backend
unless a parallel backend has already been registered in the R session.
For parallel execution, register a suitable foreach backend before source().
For example, after installing doParallel, use the following in a fresh session.

  cluster <- parallel::makeCluster(4L)
  doParallel::registerDoParallel(cluster)
  tryCatch(
    source("1.1_Esitmation/Independe_DPHM_restricted_C1_2.R"),
    finally = {
      parallel::stopCluster(cluster)
      foreach::registerDoSEQ()
    }
  )

The commands below assume the working directory is 1_Simulation.

  source("1.1_Esitmation/Independe_DPHM_restricted_C1_2.R")
  source("1.2_Test/Pooling_size_PVAR_asym_bbarDbc.R")

Power scripts default to B2. Run B3 by setting the design before source().

  options(simulation.design = "B3")
  source("1.2_Test/Pooling_power_PVAR_asym_bbarDbc.R")

Apply the same option to the GARCH and CD power scripts. B3 output names end
in _1.csv. B2 keeps the original output name, so both results can coexist.
Set options(simulation.design = "B2") to return to B2.

A short execution check uses four cells, N = 25, 50 and T = N, 2N.

  options(simulation.mini = TRUE, simulation.reps = 5L)
  source("1.1_Esitmation/Independe_DPHM_restricted_C1_2.R")

The independence density figure uses these four cells in mini mode. To run
the full experiment again, reset the options or start a fresh R session.

  options(simulation.mini = FALSE, simulation.reps = 5000L)

Numerical settings preserved from the supplied scripts
------------------------------------------------------
The estimation scripts use K = floor(3*T^(1/5)) for bias correction.
The pooling scripts use K = floor(1.5*T^(1/3)) when constructing D_bc.
The score-variance estimator in Q uses squared scores without HAC weights.
All scripts use Bartlett weights where HAC enters the bias correction.

Fixed effects have component standard deviation 0.5, hence covariance 0.25 I_2.
In M3, the cross-unit covariance multiplier is
c = 0.99 * min_i lambda_min(Sigma_i), with decay parameter 0.3.
The estimation DGP draws b_i from U(0.3,0.7).
In B1 all b_i equal 0.5. B2 has floor(N/2) heterogeneous units and B3 has
floor(N/4) heterogeneous units at the end of the cross section. Their b_i
are drawn from N(0.5,0.04), with standard deviation 0.2.
The simulation retains the original initialization and approximately
200-observation burn-in, random seeds, and random-number-stream controls.
Parameter draws outside the replication loop remain outside that loop.

Outputs
-------
The estimation scripts export a BC1 table with explicit N, T, and Statistic
columns for b_1, C_11, and C_12. The D-coefficient tables have four rows per
cell, ordered as mean bias, empirical SD, average asymptotic SD, and RMSE.
Within each row, the first eight columns are the original two-step estimates
and the next eight are bias-corrected estimates. In each block the order is
d11, d21, d12, d22, d13, d23, d14, d24. The fixed d11 restriction is retained.
The independence script also exports the studentized d12 density figure.

Pooling output rows follow (25,25), (25,50), (25,75), (50,50), (50,100),
(50,150), (100,100), (100,200), (100,300) in full mode. The first data column
is the manuscript's Q rejection rate in percent. The second data column
retains the original additional enhanced statistic. The CSV row index is
separate from those two data columns. The nominal rejection level is 5%.

Validation
----------
Mini runs cover the three estimation settings and all nine test settings,
including B3. Checks compare exported summaries to the underlying draws
and compare the portable scripts to the original scripts under the same
mini settings and random seeds. Full 5000-replication runs are needed to
reproduce the full experiment and assess Monte Carlo rejection frequencies.
