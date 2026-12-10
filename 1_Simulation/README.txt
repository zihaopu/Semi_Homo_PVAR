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

