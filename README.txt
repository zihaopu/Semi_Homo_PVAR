Replication package
===================

1_Simulation/
  1.1_Esitmation/ Estimation simulations under M1, M2, and M3
  1.2_Test/      Pooling-test size and power under B1, B2, and B3

See 1_Simulation/README.txt for simulation dependencies, full and mini runs,
the B2/B3 switch, and the numerical settings used in the supplied scripts.

2_Empirical/
  2.1_House/
    2.1.1_Code/   Housing estimation and figures
    2.1.2_Data/   Data used by the housing model
  2.2_Retail/
    2.2.1_Code/   Retail estimation and figures
    2.2.2_Data/   Data used by the retail model

See each application's README.txt for its entry point, data definitions,
required R packages, and output files. Run the scripts in a fresh R session.
The code resolves data relative to its own location; no personal file paths
or original project folders are required.

From this folder:
  Rscript --vanilla 2_Empirical/2.1_House/2.1.1_Code/run_house.R
  Rscript --vanilla 2_Empirical/2.2_Retail/2.2.1_Code/run_retail.R

Both applications require MASS. Their output files are written to each
application's Output folder.

The full-sample estimates and pooling tests are retained, as are the
restricted refits and the manuscript's histogram and impulse-response plots.
Cross-sectional dependence tests, forecasting experiments, and unrelated
exploratory code are omitted. Numerical methods and sample selection are
preserved from the supplied analysis scripts.

Housing input for specification C uses a processed panel keyed by country and
calendar quarter. The 20 countries contribute 70 regression quarters each,
from 2007Q3 through 2024Q4. See 2_Empirical/2.1_House/2.1.2_Data/README.txt
for the variable definitions and their transformations.

