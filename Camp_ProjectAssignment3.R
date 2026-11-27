# Camp_ProjectAssignment3

packages <- c("readr", "dplyr", "lubridate", "randomForest", "ggplot2")

missing_packages <- packages[
  !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

library(readr)
library(dplyr)
library(lubridate)
library(randomForest)
library(ggplot2)

set.seed(42)

input_file <- file.path(
  "C:/Users/campn/Downloads/AIR_QUALITY_CLEANED_20261115_SUBMISSION.csv"
)
output_dir <- "outputs"

if (!file.exists(input_file)) {
  stop(
    "Could not find the cleaned EPA CSV at: ", input_file,
    "\nPlace the CSV in a folder named 'data' inside the project folder."
  )
}
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# --------------------------- 3. Read and clean ---------------------
if (!requireNamespace("zoo", quietly = TRUE)) {
  install.packages("zoo")
}

epa <- read_csv(input_file, show_col_types = FALSE) %>%
  mutate(
    `Date Local` = as.Date(`Date Local`),
    `Arithmetic Mean` = as.numeric(`Arithmetic Mean`)
  )

pm25_records <- epa %>%
  filter(
    `Sample Duration` == "24-HR BLK AVG",
    !is.na(`Date Local`),
    !is.na(`Arithmetic Mean`),
    `Arithmetic Mean` >= 0
  )

site_day <- pm25_records %>%
  group_by(`County Code`, `Site Num`, `Date Local`) %>%
  summarise(
    site_pm25 = mean(`Arithmetic Mean`, na.rm = TRUE),
    .groups = "drop"
  )

daily <- site_day %>%
  group_by(`Date Local`) %>%
  summarise(
    pm25 = mean(site_pm25, na.rm = TRUE),
    n_sites = n(),
    .groups = "drop"
  ) %>%
  arrange(`Date Local`) %>%
  mutate(
    year = year(`Date Local`),
    doy = yday(`Date Local`),
    month_num = month(`Date Local`),
    month_sin = sin(2 * pi * month_num / 12),
    month_cos = cos(2 * pi * month_num / 12),
    doy_sin = sin(2 * pi * doy / 365.25),
    doy_cos = cos(2 * pi * doy / 365.25),
    lag1 = lag(pm25, 1),
    lag7 = lag(pm25, 7),
    rolling7_prev = lag(pm25, 1) %>%
      zoo::rollapply(width = 7, FUN = mean, align = "right",
                     fill = NA, partial = FALSE)
  ) %>%
  filter(
    !is.na(lag1),
    !is.na(lag7),
    !is.na(rolling7_prev)
  )

split_index <- floor(0.80 * nrow(daily))

train_data <- daily[seq_len(split_index), ]
test_data <- daily[(split_index + 1):nrow(daily), ]

predictor_names <- c(
  "year", "month_sin", "month_cos",
  "doy_sin", "doy_cos", "lag1", "lag7", "rolling7_prev"
)

train_x <- train_data[, predictor_names]
train_y <- train_data$pm25
test_x <- test_data[, predictor_names]
test_y <- test_data$pm25

rf_model <- randomForest(
  x = train_x,
  y = train_y,
  ntree = 100,
  importance = TRUE
)

predicted <- predict(rf_model, newdata = test_x)

r2 <- 1 - sum((test_y - predicted)^2) /
  sum((test_y - mean(test_y))^2)
rmse <- sqrt(mean((test_y - predicted)^2))
mae <- mean(abs(test_y - predicted))

baseline_pred <- rep(mean(train_y), length(test_y))
baseline_r2 <- 1 - sum((test_y - baseline_pred)^2) /
  sum((test_y - mean(test_y))^2)
baseline_rmse <- sqrt(mean((test_y - baseline_pred)^2))
baseline_mae <- mean(abs(test_y - baseline_pred))

metrics <- tibble(
  metric = c(
    "R-squared", "RMSE_ug_m3", "MAE_ug_m3",
    "Baseline_R-squared", "Baseline_RMSE_ug_m3", "Baseline_MAE_ug_m3",
    "Training_observations", "Testing_observations"
  ),
  value = c(
    r2, rmse, mae, baseline_r2, baseline_rmse, baseline_mae,
    nrow(train_data), nrow(test_data)
  )
)

write_csv(metrics, file.path(output_dir, "model_metrics_R.csv"))

prediction_results <- test_data %>%
  select(`Date Local`, pm25, n_sites) %>%
  mutate(
    predicted_pm25 = as.numeric(predicted),
    residual = pm25 - predicted_pm25
  )

write_csv(
  prediction_results,
  file.path(output_dir, "test_set_predictions_R.csv")
)

importance_matrix <- randomForest::importance(rf_model)
importance_table <- data.frame(
  feature = rownames(importance_matrix),
  importance_matrix,
  row.names = NULL,
  check.names = FALSE
)
write_csv(
  importance_table,
  file.path(output_dir, "feature_importance_R.csv")
)

plot_data <- data.frame(
  observed = test_y,
  predicted = as.numeric(predicted)
)

validation_plot <- ggplot(
  plot_data,
  aes(x = observed, y = predicted)
) +
  geom_point(alpha = 0.45) +
  geom_abline(
    slope = 1, intercept = 0,
    linetype = "dashed"
  ) +
  labs(
    title = "Random Forest Regression: Observed vs. Predicted PM2.5",
    x = expression("Observed PM"[2.5] * " (" * mu * "g/m"^3 * ")"),
    y = expression("Predicted PM"[2.5] * " (" * mu * "g/m"^3 * ")")
  ) +
  theme_minimal(base_size = 12)

ggsave(
  filename = file.path(output_dir, "observed_vs_predicted_R.png"),
  plot = validation_plot,
  width = 8,
  height = 6,
  dpi = 300
)

cat("\nRANDOM FOREST MODEL RESULTS\n")
cat("---------------------------\n")
cat("Training observations:", nrow(train_data), "\n")
cat("Testing observations:", nrow(test_data), "\n")
cat(
  "Test period:",
  as.character(min(test_data$`Date Local`)), "to",
  as.character(max(test_data$`Date Local`)), "\n"
)
cat(sprintf("R-squared: %.3f\n", r2))
cat(sprintf("RMSE: %.3f µg/m³\n", rmse))
cat(sprintf("MAE: %.3f µg/m³\n", mae))
cat(sprintf("Baseline RMSE: %.3f µg/m³\n", baseline_rmse))

cat("\nInterpretation:\n")
cat(
  "The R model's validation statistics are calculated when this script runs. ",
  "They may differ from the Python preliminary results because the R and Python ",
  "Random Forest implementations use different default settings.\n",
  sep = ""
)

cat(
  "\nLimitations: this model uses calendar and historical PM2.5 predictors only. ",
  "It does not estimate the independent effects of wildfire activity, temperature, ",
  "or precipitation. Integrate NASA MODIS burned-area and NOAA weather data ",
  "before drawing conclusions about those drivers.\n",
  sep = ""
)
