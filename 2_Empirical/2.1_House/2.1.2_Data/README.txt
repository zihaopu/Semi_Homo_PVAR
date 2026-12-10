Processed House model data
==========================

house_model_panel.csv is the ready-to-estimate panel for selected specification C.
It has 1,400 records: 20 countries x 70 response quarters, 2007-Q3 to 2024-Q4.
Numbers are stored with 17 significant digits to preserve the original binary
double values when read into R. No unneeded series or unselected countries appear.

Keys and columns
  country: country code, preserving the selected model's country order.
  quarter: response quarter and contemporaneous-X quarter.
  lag_quarter: preceding quarter for lag_HP and lag_RP.
  HP, RP: processed house-price and rent-price responses.
  lag_HP, lag_RP: those processed responses one quarter earlier.
  POP, ER, CPI, GDP: processed contemporaneous regressors.

Countries
  NLD NOR SVK ITA ESP GRC COL PRT POL IRL FIN GBR USA SWE HUN FRA BEL AUT LUX SVN

Processing already applied before this file was saved
  1. Source observations were joined by country and actual calendar quarter and
     sorted chronologically. Source levels cover 2007-Q1 through 2024-Q4.
     Rent uses existing observations first and fills missing country-quarter
     keys from the additional rent extract; existing values are not replaced.
  2. HP, RP, POP, ER and CPI use 100*(value_t-value_(t-1))/value_(t-1).
     The GDP source already reports quarter-on-quarter real GDP percentage
     growth, not an annualized rate; it receives no second growth transformation.
  3. Each transformed variable is demeaned across all 20 selected countries
     separately at each quarter, before the restricted-refit selection.
  4. Each model row pairs current HP/RP and X with the previous quarter's HP/RP.
     There are 71 processed Y quarters (2007-Q2 to 2024-Q4), hence 70 model rows.

Do not transform or demean these columns again. In particular, GDP in this file
is already demeaned, and lag columns already contain the correctly aligned data.
run_house.R validates the date keys, lag identities and centering, then only
assembles arrays. The refined sample is not separately re-centered.

The data preserve the local OECD-extract vintage used for the selected model.
This package does not replace historical observations with a newer release and
does not assert exact equality with the latest revised OECD data.
