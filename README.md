# CPS5004 Assessment 2 - Household electricity consumption (R)

## Contents
- `household_electricity_analysis.R` - complete pipeline (pre-processing, EDA, regression/ANOVA, ARIMA, ML, importance)
- `data/household_electricity_consumption.csv` - input data (4,321 hourly rows)
- `outputs/tables/` - 17 CSV result tables; `outputs/figures/` - 14 PNG figures
- `outputs/run_log.txt` - console output of the last run; `outputs/session_info.txt` - R/package versions

## How to run
1. Open RStudio, open `household_electricity_analysis.R`.
2. Session > Set Working Directory > To Source File Location.
3. Install packages once: `install.packages(c("tidyverse","lubridate","forecast","caret","randomForest","xgboost","car","imputeTS"))`
4. Click Source. Runtime is roughly 3-4 minutes. Seed is fixed (42).

## Notes
- Only the nine permitted packages are used (plus base R graphics/stats).
- caret's `xgbTree` wrapper breaks with xgboost >= 2.1, so XGBoost is trained directly and tuned with caret's time-slice resampling.
- ROC/AUC are computed by hand (caret's helper needs pROC, which is not permitted).
- The brief asks for classification metrics on a regression task; these are produced by labelling hours as High/Low consumption (above the training median).
