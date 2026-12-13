library(tidyverse)
library(tidymodels)

model <- readRDS("model_test/final_xgb_model.rds")

model_features <- readRDS(
  "model_test/model_feature_names.rds"
)

raw_columns <- readRDS(
  "model_test/raw_input_columns.rds"
)

new_data <- read_csv(
  "model_test/toy_covid_sample.csv",
  show_col_types = FALSE
)

# Check input columns
stopifnot(all(raw_columns %in% names(new_data)))

# Check model features
stopifnot(all(model_features %in% names(new_data)))

# Generate predictions
predictions <- predict(
  model,
  new_data = new_data,
  type = "prob"
)

print(predictions)

# 1. Predict classes
class_predictions <- predict(
  model,
  new_data = new_data,
  type = "class"
)

# 2. Predict probabilities
prob_predictions <- predict(
  model,
  new_data = new_data,
  type = "prob"
)

# 3. Combine original data and predictions
prediction_results <- bind_cols(
  new_data,
  class_predictions,
  prob_predictions
)

# 4. Display results
print(
  prediction_results %>%
    select(
      peptide_seq,
      .pred_class,
      .pred_1,
      .pred_0
    )
)

# ==========================================
# Test model on the full COVID dataset
# ==========================================

# Load original COVID dataset
covid_data <- read_csv(
  "data/input_covid.csv",
  show_col_types = FALSE
)

# Feature engineering (same as the ML teammate's scripts)
covid_data <- covid_data %>%
  mutate(
    peptide_length = end_position - start_position + 1,
    protein_length = nchar(protein_seq),
    rel_start = if_else(
      protein_length > 0,
      pmin(pmax(start_position / protein_length, 0), 1),
      NA_real_
    )
  )

# Check required columns
stopifnot(all(raw_columns %in% names(covid_data)))

# Generate predictions
covid_class <- predict(
  model,
  new_data = covid_data,
  type = "class"
)

covid_prob <- predict(
  model,
  new_data = covid_data,
  type = "prob"
)

# Combine results
covid_results <- bind_cols(
  covid_data,
  covid_class,
  covid_prob
)

# View results
print(
  covid_results %>%
    select(peptide_seq, .pred_class, .pred_1, .pred_0) %>%
    head(10)
)

# Check prediction distribution
print(table(covid_results$.pred_class))

# Check probability summary
summary(covid_results$.pred_1)