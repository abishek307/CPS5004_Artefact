# =============================================================================
# CPS5004 - Data Analysis | Assessment 2
# Multivariate time series analysis of household electricity consumption
# Author : <YOUR NAME / STUDENT ID>
# Date   : December 2026
#
# HOW TO RUN
#   1. Open this file in RStudio, set Session > Set Working Directory > To Source
#      File Location.
#   2. Put household_electricity_consumption.csv in the "data/" folder.
#   3. Install the permitted packages once (if missing):
#        install.packages(c("tidyverse","lubridate","forecast","caret",
#                           "randomForest","xgboost","car","imputeTS"))
#   4. Source the whole script. All tables go to outputs/tables, all figures to
#      outputs/figures.
#
# Only the packages permitted in the brief are used (base R graphics/stats are
# part of R itself and are not additional packages).
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(forecast)
  library(caret)
  library(randomForest)
  library(xgboost)
  library(car)
  library(imputeTS)
  library(ggplot2)
})

set.seed(42)                       # reproducibility
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables",  recursive = TRUE, showWarnings = FALSE)

save_tbl <- function(x, name) {
  write_csv(as_tibble(x), file.path("outputs/tables", paste0(name, ".csv")))
}
save_fig <- function(p, name, w = 7, h = 4.8) {
  ggsave(file.path("outputs/figures", paste0(name, ".png")), p,
         width = w, height = h, dpi = 150)
}
theme_set(theme_minimal(base_size = 11))

# =============================================================================
# 1. DATA PRE-PROCESSING
# =============================================================================
DATA_FILE <- if (file.exists("data/household_electricity_consumption.csv")) {
  "data/household_electricity_consumption.csv"
} else "household_electricity_consumption.csv"

raw <- read_csv(DATA_FILE, show_col_types = FALSE) %>%
  rename(timestamp = Timestamp, gap = Global_active_power,
         grp = Global_reactive_power, voltage = Voltage,
         intensity = Global_intensity, sm1 = Sub_metering_1,
         sm2 = Sub_metering_2, sm3 = Sub_metering_3)

cat("\n--- 1. PRE-PROCESSING ---\n")
cat("Raw rows:", nrow(raw), " columns:", ncol(raw), "\n")

# 1a. timestamps (dd/mm/yyyy hh:mm) -> POSIXct, remove duplicates, enforce a
#     regular hourly grid so that gaps become explicit NAs
df <- raw %>%
  mutate(timestamp = dmy_hm(timestamp, tz = "UTC")) %>%
  filter(!is.na(timestamp)) %>%
  distinct(timestamp, .keep_all = TRUE) %>%
  arrange(timestamp)

grid <- tibble(timestamp = seq(min(df$timestamp), max(df$timestamp), by = "hour"))
df   <- grid %>% left_join(df, by = "timestamp")
cat("Period:", format(min(df$timestamp)), "to", format(max(df$timestamp)),
    "| hourly rows after regularising:", nrow(df), "\n")

# 1b. missing values: linear interpolation (imputeTS)
num_vars <- c("gap", "grp", "voltage", "intensity", "sm1", "sm2", "sm3")
na_before <- colSums(is.na(df[num_vars]))
print(na_before)
df <- df %>% mutate(across(all_of(num_vars),
                           ~ if (anyNA(.x)) na_interpolation(.x, option = "linear") else .x))
df <- df %>% mutate(across(c(sm1, sm2, sm3), round))
save_tbl(tibble(variable = names(na_before), missing_before = as.integer(na_before),
                missing_after = colSums(is.na(df[num_vars]))), "01_missing_values")

# 1c. outliers: Tukey fences (1.5 x IQR). Continuous variables are winsorised
#     (capped); the three sub-meters are small bounded counts (0-10) and are kept.
cont_vars <- c("gap", "grp", "voltage", "intensity")
fences <- map_dfr(cont_vars, function(v) {
  q <- quantile(df[[v]], c(.25, .75)); i <- q[2] - q[1]
  tibble(variable = v, lower = q[1] - 1.5 * i, upper = q[2] + 1.5 * i,
         n_outliers = sum(df[[v]] < q[1] - 1.5 * i | df[[v]] > q[2] + 1.5 * i))
})
print(fences); save_tbl(fences, "02_outlier_fences")
for (k in seq_len(nrow(fences))) {
  v <- fences$variable[k]
  df[[v]] <- pmin(pmax(df[[v]], fences$lower[k]), fences$upper[k])
}

# 1d. calendar features and seasons
df <- df %>% mutate(
  date       = as_date(timestamp),
  hour       = hour(timestamp),
  wday_num   = wday(timestamp, week_start = 1),
  weekday    = wday(timestamp, label = TRUE, week_start = 1),
  daytype    = factor(ifelse(wday_num >= 6, "Weekend", "Weekday")),
  is_weekend = as.numeric(wday_num >= 6),
  month_num  = month(timestamp),
  month_f    = factor(month(timestamp, label = TRUE)),
  season     = factor(case_when(month_num %in% c(12, 1, 2) ~ "Winter",
                                month_num %in% 3:5          ~ "Spring",
                                TRUE                        ~ "Summer"),
                      levels = c("Winter", "Spring", "Summer")))

# 1e. aggregation to daily intervals (used for ARIMA); hourly data is kept for
#     regression, ANOVA and machine learning
daily <- df %>% group_by(date) %>%
  summarise(gap = mean(gap), grp = mean(grp), voltage = mean(voltage),
            intensity = mean(intensity), sm1 = sum(sm1), sm2 = sum(sm2),
            sm3 = sum(sm3), kwh = sum(gap), .groups = "drop")
cat("Daily rows:", nrow(daily), "\n")

# =============================================================================
# 2. EXPLORATORY DATA ANALYSIS
# =============================================================================
cat("\n--- 2. EDA ---\n")
skew <- function(x) mean((x - mean(x))^3) / sd(x)^3

desc <- df %>% dplyr::select(all_of(num_vars)) %>%
  pivot_longer(everything(), names_to = "variable") %>%
  group_by(variable) %>%
  summarise(n = n(), mean = mean(value), sd = sd(value), min = min(value),
            q1 = quantile(value, .25), median = median(value),
            q3 = quantile(value, .75), max = max(value),
            skewness = skew(value), .groups = "drop") %>%
  arrange(match(variable, num_vars))
print(desc, width = Inf); save_tbl(desc, "03_descriptive_statistics")

cor_mat <- cor(df[num_vars]); print(round(cor_mat, 3))
save_tbl(as_tibble(cor_mat, rownames = "variable"), "04_correlation_matrix")

# Pairwise scatter plots (base graphics::pairs, lower panel shows correlation)
png("outputs/figures/01_pairwise_scatter.png", width = 1400, height = 1400, res = 150)
pairs(df[num_vars], gap = 0.3, cex.labels = 1.1,
      upper.panel = function(x, y, ...) points(x, y, pch = ".", col = rgb(0, 0, 0, .35)),
      lower.panel = function(x, y, ...) {
        usr <- par("usr"); on.exit(par(usr = usr)); par(usr = c(0, 1, 0, 1))
        text(.5, .5, sprintf("r = %.2f", cor(x, y)), cex = 1.3)
      })
dev.off()

# Histogram of Global Active Power
p_hist <- ggplot(df, aes(gap)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40, fill = "#2b6cb0", colour = "white") +
  geom_density(colour = "#c53030", linewidth = 1) +
  labs(title = "Distribution of hourly Global Active Power",
       x = "Global Active Power (kW)", y = "Density")
save_fig(p_hist, "02_hist_global_active_power")

# Scatter + regression lines
scatter_lm <- function(xvar, xlab, name) {
  ct <- cor.test(df[[xvar]], df$gap)
  p <- ggplot(df, aes(.data[[xvar]], gap)) +
    geom_point(alpha = .25, size = .8, colour = "grey30") +
    geom_smooth(method = "lm", colour = "#c53030", fill = "#feb2b2") +
    labs(title = paste("Global Active Power vs", xlab),
         subtitle = sprintf("r = %.3f, p = %.3f", ct$estimate, ct$p.value),
         x = xlab, y = "Global Active Power (kW)")
  save_fig(p, name)
}
scatter_lm("voltage",   "Voltage (V)",           "03_scatter_gap_voltage")
scatter_lm("intensity", "Global Intensity (A)",  "04_scatter_gap_intensity")

# Boxplot weekday vs weekend
p_box <- ggplot(df, aes(daytype, gap, fill = daytype)) +
  geom_boxplot(outlier.alpha = .3, show.legend = FALSE) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 3, fill = "white") +
  scale_fill_manual(values = c(Weekday = "#63b3ed", Weekend = "#f6ad55")) +
  labs(title = "Global Active Power: weekday vs weekend", x = NULL,
       y = "Global Active Power (kW)")
save_fig(p_box, "05_boxplot_weekday_weekend")

# Extra EDA: daily trend, average hourly profile, correlation heat-map
p_daily <- ggplot(daily, aes(date, gap)) + geom_line(colour = "#2b6cb0") +
  geom_smooth(se = FALSE, colour = "#c53030", method = "loess", formula = y ~ x) +
  labs(title = "Daily mean Global Active Power", x = NULL, y = "kW")
save_fig(p_daily, "06_daily_mean_gap")

p_hour <- df %>% group_by(hour) %>% summarise(m = mean(gap), se = sd(gap) / sqrt(n())) %>%
  ggplot(aes(hour, m)) + geom_ribbon(aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se), alpha = .25) +
  geom_line(colour = "#2b6cb0") + geom_point() +
  labs(title = "Average Global Active Power by hour of day (95% CI)", x = "Hour", y = "kW")
save_fig(p_hour, "07_hourly_profile")

p_heat <- as_tibble(cor_mat, rownames = "a") %>% pivot_longer(-a, names_to = "b", values_to = "r") %>%
  ggplot(aes(a, b, fill = r)) + geom_tile() + geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
  scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c53030", limits = c(-1, 1)) +
  labs(title = "Correlation matrix", x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_heat, "08_correlation_heatmap", 6, 5)

# =============================================================================
# 3. REGRESSION AND ANOVA
# =============================================================================
cat("\n--- 3. REGRESSION & ANOVA ---\n")

# 3a. simple regressions requested in the EDA
m_volt <- lm(gap ~ voltage,   data = df)
m_int  <- lm(gap ~ intensity, data = df)
simple <- bind_rows(tibble(model = "gap ~ voltage",
                      slope = coef(m_volt)[2], p = summary(m_volt)$coefficients[2, 4],
                      r2 = summary(m_volt)$r.squared),
                    tibble(model = "gap ~ intensity",
                      slope = coef(m_int)[2], p = summary(m_int)$coefficients[2, 4],
                      r2 = summary(m_int)$r.squared))
print(simple); save_tbl(simple, "05_simple_regressions")

# 3b. multiple regression with the measured electrical variables
m_full <- lm(gap ~ grp + voltage + intensity + sm1 + sm2 + sm3, data = df)
print(summary(m_full))
cat("VIF:\n"); print(vif(m_full))
cat("Durbin-Watson:\n"); print(durbinWatsonTest(m_full))
cat("Breusch-Pagan style check (ncvTest):\n"); print(ncvTest(m_full))
save_tbl(as_tibble(summary(m_full)$coefficients, rownames = "term"), "06_lm_measured_coefficients")
save_tbl(tibble(variable = names(vif(m_full)), vif = as.numeric(vif(m_full))), "07_vif")

# 3c. extended regression adding calendar variables
m_ext <- lm(gap ~ grp + voltage + intensity + sm1 + sm2 + sm3 +
              factor(hour) + is_weekend + month_f, data = df)
an_ext <- as_tibble(Anova(m_ext, type = 2), rownames = "term")
print(an_ext); save_tbl(an_ext, "08_lm_extended_typeII_anova")
cat(sprintf("Extended model: R2 = %.4f, adj R2 = %.4f\n",
            summary(m_ext)$r.squared, summary(m_ext)$adj.r.squared))
cat("Full measured model: R2 = ", round(summary(m_full)$r.squared, 4),
    " adj R2 = ", round(summary(m_full)$adj.r.squared, 4), "\n")

png("outputs/figures/09_lm_diagnostics.png", width = 1400, height = 1400, res = 150)
par(mfrow = c(2, 2)); plot(m_full); dev.off()

# 3d. ANOVA across time periods
eta_sq <- function(a) { s <- summary(a)[[1]]; s[1, "Sum Sq"] / sum(s[, "Sum Sq"]) }
anova_rows <- list()
add_anova <- function(label, formula, data = df) {
  a <- aov(formula, data = data); s <- summary(a)[[1]]
  anova_rows[[length(anova_rows) + 1]] <<- tibble(
    test = label, df1 = s[1, "Df"], df2 = s[2, "Df"], F = s[1, "F value"],
    p = s[1, "Pr(>F)"], eta_sq = eta_sq(a))
  a
}
a_season <- add_anova("gap ~ season",  gap ~ season)
a_day    <- add_anova("gap ~ weekday/weekend", gap ~ daytype)
a_wday   <- add_anova("gap ~ day of week", gap ~ weekday)
a_month  <- add_anova("gap ~ month",   gap ~ month_f)
a_hour   <- add_anova("gap ~ hour of day", gap ~ factor(hour))
anova_tbl <- bind_rows(anova_rows); print(anova_tbl); save_tbl(anova_tbl, "09_oneway_anova")

cat("\nLevene tests (homogeneity of variance):\n")
print(leveneTest(gap ~ season, data = df)); print(leveneTest(gap ~ daytype, data = df))
cat("\nTukey HSD, season:\n"); print(TukeyHSD(a_season))
save_tbl(as_tibble(TukeyHSD(a_season)$season, rownames = "pair"), "10_tukey_season")
cat("\nTwo-way ANOVA season x daytype (Type II):\n")
print(Anova(lm(gap ~ season * daytype, data = df), type = 2))
cat("\nRobustness (Kruskal-Wallis):\n")
print(kruskal.test(gap ~ season, data = df)); print(kruskal.test(gap ~ daytype, data = df))
cat("\nWelch t-test weekday vs weekend:\n"); print(t.test(gap ~ daytype, data = df))
save_tbl(df %>% group_by(season) %>% summarise(n = n(), mean = mean(gap), sd = sd(gap)), "11_means_by_season")
save_tbl(df %>% group_by(daytype) %>% summarise(n = n(), mean = mean(gap), sd = sd(gap)), "12_means_by_daytype")

# =============================================================================
# 4. FORECASTING WITH ARIMA (daily mean Global Active Power, weekly seasonality)
# =============================================================================
cat("\n--- 4. ARIMA ---\n")
metrics <- function(actual, pred) {
  e <- actual - pred
  tibble(RMSE = sqrt(mean(e^2)), MAE = mean(abs(e)),
         R2 = 1 - sum(e^2) / sum((actual - mean(actual))^2))
}
n_total <- nrow(daily); n_test <- 31; n_train <- n_total - n_test
y_train <- ts(daily$gap[1:n_train], frequency = 7)
y_test  <- daily$gap[(n_train + 1):n_total]
test_dates <- daily$date[(n_train + 1):n_total]

cat("ndiffs:", ndiffs(y_train), " nsdiffs:", nsdiffs(y_train), "\n")
fit_arima <- auto.arima(y_train, stepwise = FALSE, approximation = FALSE)
print(summary(fit_arima))
fc <- forecast(fit_arima, h = n_test, level = c(80, 95))

lb <- Box.test(residuals(fit_arima), lag = 14, type = "Ljung-Box",
               fitdf = sum(arimaorder(fit_arima)[c("p", "q")]))
print(lb)
png("outputs/figures/10_arima_residual_diagnostics.png", width = 1400, height = 1000, res = 150)
checkresiduals(fit_arima); dev.off()

# benchmarks and ARIMAX with daily means of the other electrical variables
bench <- list(mean = meanf(y_train, h = n_test), naive = naive(y_train, h = n_test),
              snaive = snaive(y_train, h = n_test))
xreg_all <- as.matrix(daily[c("grp", "voltage", "intensity")])
fit_arimax <- auto.arima(y_train, xreg = xreg_all[1:n_train, ], stepwise = FALSE,
                         approximation = FALSE)
fc_x <- forecast(fit_arimax, xreg = xreg_all[(n_train + 1):n_total, ], h = n_test)

arima_res <- bind_rows(
  metrics(y_test, as.numeric(fc$mean))        %>% mutate(model = paste0("ARIMA(", paste(arimaorder(fit_arima)[1:3], collapse = ","), ")")),
  metrics(y_test, as.numeric(fc_x$mean))      %>% mutate(model = "ARIMAX (daily GRP, voltage, intensity)"),
  metrics(y_test, as.numeric(bench$mean$mean))   %>% mutate(model = "Mean benchmark"),
  metrics(y_test, as.numeric(bench$naive$mean))  %>% mutate(model = "Naive benchmark"),
  metrics(y_test, as.numeric(bench$snaive$mean)) %>% mutate(model = "Seasonal naive benchmark")) %>%
  dplyr::select(model, RMSE, MAE, R2)
print(arima_res); save_tbl(arima_res, "13_arima_test_performance")
save_tbl(metrics(as.numeric(y_train), as.numeric(fitted(fit_arima))), "14_arima_train_performance")
cat("ARIMA model:", as.character(fit_arima), "\n")
cat("Ljung-Box p:", lb$p.value, "\n")
print(accuracy(fit_arima))

fc_df <- tibble(date = test_dates, forecast = as.numeric(fc$mean),
                lo95 = as.numeric(fc$lower[, 2]), hi95 = as.numeric(fc$upper[, 2]),
                lo80 = as.numeric(fc$lower[, 1]), hi80 = as.numeric(fc$upper[, 1]),
                actual = y_test)
p_fc <- ggplot() +
  geom_line(data = daily[1:n_train, ], aes(date, gap), colour = "grey40") +
  geom_ribbon(data = fc_df, aes(date, ymin = lo95, ymax = hi95), fill = "#bee3f8") +
  geom_ribbon(data = fc_df, aes(date, ymin = lo80, ymax = hi80), fill = "#90cdf4") +
  geom_line(data = fc_df, aes(date, forecast), colour = "#2b6cb0", linewidth = 1) +
  geom_line(data = fc_df, aes(date, actual), colour = "#c53030") +
  labs(title = "ARIMA forecast (blue) vs actual (red), daily mean kW", x = NULL, y = "kW")
save_fig(p_fc, "11_arima_forecast")

# =============================================================================
# 5. MULTIVARIATE ML: LINEAR REGRESSION, RANDOM FOREST, GRADIENT BOOSTING
# =============================================================================
cat("\n--- 5. MACHINE LEARNING ---\n")
ml <- df %>% transmute(gap, grp, voltage, intensity, sm1, sm2, sm3,
                       hour, is_weekend, month = month_num)
n_tr <- floor(0.8 * nrow(ml))                 # chronological split (no leakage)
train <- ml[1:n_tr, ]; test <- ml[(n_tr + 1):nrow(ml), ]
cat("Train:", nrow(train), " Test:", nrow(test), "\n")

ctrl <- trainControl(method = "timeslice", initialWindow = 2000, horizon = 400,
                     skip = 299, fixedWindow = FALSE)

fit_lm  <- train(gap ~ ., data = train, method = "lm", trControl = ctrl)
fit_rf  <- train(gap ~ ., data = train, method = "rf", trControl = ctrl,
                 tuneGrid = data.frame(mtry = c(2, 4, 6)), ntree = 300, importance = TRUE)

# Gradient boosting: xgboost is trained directly (caret's "xgbTree" wrapper is
# broken with xgboost >= 2.1), but the same time-slice resampling from caret is
# used to tune the hyper-parameters, so all three models are tuned consistently.
feat_names <- setdiff(names(train), "gap")
xgb_fit <- function(d, p, nrounds) {
  xgb.train(params = c(list(objective = "reg:squarederror", subsample = 0.8,
                            colsample_bytree = 0.8, min_child_weight = 5), p),
            data = xgb.DMatrix(as.matrix(d[feat_names]), label = d$gap),
            nrounds = nrounds, verbose = 0)
}
xgb_pred <- function(m, d) predict(m, xgb.DMatrix(as.matrix(d[feat_names])))
xgb_grid <- expand.grid(nrounds = c(50, 150), max_depth = c(2, 4), eta = c(0.03, 0.1))
slices <- createTimeSlices(seq_len(nrow(train)), initialWindow = 2000, horizon = 400,
                           fixedWindow = FALSE, skip = 299)
xgb_cv <- pmap_dfr(xgb_grid, function(nrounds, max_depth, eta) {
  res <- map2_dfr(slices$train, slices$test, function(i_tr, i_te) {
    m <- xgb_fit(train[i_tr, ], list(max_depth = max_depth, eta = eta), nrounds)
    metrics(train$gap[i_te], xgb_pred(m, train[i_te, ]))
  })
  tibble(nrounds, max_depth, eta, RMSE = mean(res$RMSE), MAE = mean(res$MAE),
         Rsquared = mean(res$R2))
})
xgb_best <- xgb_cv %>% arrange(RMSE) %>% dplyr::slice(1)
fit_xgb  <- xgb_fit(train, list(max_depth = xgb_best$max_depth, eta = xgb_best$eta),
                    xgb_best$nrounds)
cat("Best RF mtry:", fit_rf$bestTune$mtry, "\n")
print(xgb_best)

models <- c("Linear Regression", "Random Forest", "Gradient Boosting (XGBoost)")
preds <- list("Linear Regression" = as.numeric(predict(fit_lm, newdata = test)),
              "Random Forest" = as.numeric(predict(fit_rf, newdata = test)),
              "Gradient Boosting (XGBoost)" = xgb_pred(fit_xgb, test))
preds[["Baseline (training mean)"]] <- rep(mean(train$gap), nrow(test))

# regression metrics on the hold-out test set
reg_res <- imap_dfr(preds, ~ metrics(test$gap, .x) %>% mutate(model = .y)) %>%
  dplyr::select(model, RMSE, MAE, R2)

# classification view: "High consumption" = above the TRAINING median
thr <- median(train$gap); y_cls <- test$gap > thr
cat("High-consumption threshold (training median):", round(thr, 3), "kW\n")
auc_fun <- function(score, y) {
  r <- rank(score); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
roc_fun <- function(score, y) {
  th <- sort(unique(c(-Inf, score, Inf)), decreasing = TRUE)
  tibble(thr = th, tpr = map_dbl(th, ~ mean(score[y] >= .x)),
         fpr = map_dbl(th, ~ mean(score[!y] >= .x)))
}
cls_res <- imap_dfr(preds, function(p, nm) {
  yhat <- p > thr
  tp <- sum(yhat & y_cls); fp <- sum(yhat & !y_cls)
  fn <- sum(!yhat & y_cls); tn <- sum(!yhat & !y_cls)
  prec <- ifelse(tp + fp == 0, NA, tp / (tp + fp)); rec <- tp / (tp + fn)
  tibble(model = nm, accuracy = (tp + tn) / length(y_cls), precision = prec,
         recall = rec, F1 = 2 * prec * rec / (prec + rec),
         AUC = if (nm == "Baseline (training mean)") 0.5 else auc_fun(p, y_cls),
         TP = tp, FP = fp, FN = fn, TN = tn)
})
ml_res <- left_join(reg_res, cls_res, by = "model")
print(ml_res, width = Inf); save_tbl(ml_res, "15_ml_model_comparison")
cat("Majority-class accuracy:", round(max(mean(y_cls), 1 - mean(y_cls)), 4), "\n")

cv_res <- bind_rows(
  fit_lm$results  %>% mutate(model = "Linear Regression"),
  fit_rf$results  %>% filter(mtry == fit_rf$bestTune$mtry) %>% mutate(model = "Random Forest"),
  xgb_best %>% mutate(model = "Gradient Boosting (XGBoost)")) %>%
  dplyr::select(model, RMSE, Rsquared, MAE)
print(cv_res); save_tbl(cv_res, "16_cv_performance_timeslice")

roc_df <- imap_dfr(preds[1:3], ~ roc_fun(.x, y_cls) %>%
  mutate(model = sprintf("%s (AUC = %.3f)", .y, auc_fun(.x, y_cls))))
p_roc <- ggplot(roc_df, aes(fpr, tpr, colour = model)) + geom_line(linewidth = 1) +
  geom_abline(linetype = 2, colour = "grey50") + coord_equal() +
  labs(title = "ROC curves: high vs low consumption (test set)",
       x = "False positive rate", y = "True positive rate", colour = NULL) +
  theme(legend.position = "bottom", legend.direction = "vertical")
save_fig(p_roc, "12_roc_curves", 6.5, 6)

best_name <- ml_res %>% filter(model %in% models) %>% arrange(RMSE) %>%
  dplyr::slice(1) %>% pull(model)
cat("Best model by test RMSE:", best_name, "\n")
p_pa <- tibble(actual = test$gap, predicted = preds[[best_name]]) %>%
  ggplot(aes(predicted, actual)) + geom_point(alpha = .3) +
  geom_abline(colour = "#c53030", linetype = 2) +
  labs(title = paste("Predicted vs actual:", best_name), x = "Predicted (kW)", y = "Actual (kW)")
save_fig(p_pa, "13_predicted_vs_actual")

# =============================================================================
# 6. VARIABLE IMPORTANCE AND IMPACT (regression vs ANOVA vs ML)
# =============================================================================
cat("\n--- 6. VARIABLE IMPORTANCE ---\n")
vars9 <- c("grp", "voltage", "intensity", "sm1", "sm2", "sm3", "hour", "is_weekend", "month")

rf_imp <- importance(fit_rf$finalModel, type = 1)[, 1]
xgb_imp_raw <- xgb.importance(model = fit_xgb)
xgb_imp <- setNames(xgb_imp_raw$Gain, xgb_imp_raw$Feature)[vars9]; xgb_imp[is.na(xgb_imp)] <- 0
rf_imp  <- rf_imp[vars9]

lm_p <- setNames(an_ext$`Pr(>F)`[match(c("grp", "voltage", "intensity", "sm1", "sm2", "sm3",
                                       "factor(hour)", "is_weekend", "month_f"), an_ext$term)], vars9)
lm_F <- setNames(an_ext$`F value`[match(c("grp", "voltage", "intensity", "sm1", "sm2", "sm3",
                                       "factor(hour)", "is_weekend", "month_f"), an_ext$term)], vars9)
imp <- tibble(variable = vars9, lm_F = lm_F, lm_p = lm_p,
              rf_importance = as.numeric(rf_imp), xgb_gain = as.numeric(xgb_imp)) %>%
  mutate(rank_lm  = rank(lm_p), rank_rf = rank(-rf_importance), rank_xgb = rank(-xgb_gain),
         mean_rank = (rank_lm + rank_rf + rank_xgb) / 3,
         n_sig_5pct = as.integer(lm_p < .05)) %>% arrange(mean_rank)
print(imp, width = Inf); save_tbl(imp, "17_variable_importance_comparison")

# one-way ANOVA significance for the calendar variables
cat("One-way ANOVA p-values (calendar):\n"); print(anova_tbl %>% dplyr::select(test, F, p, eta_sq))

p_imp <- imp %>% mutate(rf = 100 * pmax(rf_importance, 0) / max(pmax(rf_importance, 0)),
                        xgb = 100 * xgb_gain / max(xgb_gain)) %>%
  dplyr::select(variable, `Random Forest` = rf, XGBoost = xgb) %>%
  pivot_longer(-variable, names_to = "model", values_to = "importance") %>%
  ggplot(aes(reorder(variable, importance), importance, fill = model)) +
  geom_col(position = "dodge") + coord_flip() +
  labs(title = "Scaled variable importance (max = 100)", x = NULL, y = "Importance")
save_fig(p_imp, "14_variable_importance")

writeLines(capture.output(sessionInfo()), "outputs/session_info.txt")
cat("\nDONE. Tables in outputs/tables, figures in outputs/figures.\n")
