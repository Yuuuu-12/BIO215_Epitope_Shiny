# Epitope Prediction Shiny Application

## 1. Project Overview

This project develops an interactive Shiny-based bioinformatics application for exploring epitope-related datasets and predicting potential B-cell epitopes.

The application integrates dataset exploration, interactive data visualization, CSV uploading and validation, and an XGBoost-based prediction model.

## 2. Datasets

The application includes three epitope-related datasets:

| Dataset | Number of Records | Number of Columns |
|---|---:|---:|
| B-cell | 14,387 | 14 |
| COVID | 20,312 | 13 |
| SARS | 520 | 14 |

The datasets contain information such as:

- Parent protein identifiers
- Protein sequences
- Peptide sequences
- Sequence positions
- Biochemical features
- Target labels (where available)

## 3. Application Features

### Database Module

- Browse three epitope-related datasets.
- View dataset statistics.
- Explore peptide length distributions.
- Visualize target distributions where target labels are available.
- Explore biochemical feature distributions.
- Search, filter, sort, and paginate records.
- Show or hide table columns.
- Copy and export table data.
- Download complete datasets and filtered data.

### Prediction Module

- Upload CSV files.
- Download example datasets.
- Preview uploaded data.
- View uploaded file information and dataset statistics.
- Check missing values and duplicate records.
- Inspect column data types and unique values.
- Download validation reports.
- Reset uploaded files and clear displayed results.
- Generate predictions using an integrated XGBoost model.
- Display predicted classes and class probabilities.
- Visualize the predicted class distribution.
- Download prediction results.

The prediction workflow performs feature engineering before passing the input data to the trained model.

## 4. Project Structure

```text
BIO215_Epitope_Shiny/
│
├── app.R
├── README.md
├── BIO215_Epitope_Shiny.Rproj
│
├── data/
│   ├── input_bcell.csv
│   ├── input_covid.csv
│   ├── input_sars.csv
│   └── toy_covid_sample.csv
│
├── models/
│   ├── final_xgb_model.rds
│   ├── model_feature_names.rds
│   └── raw_input_columns.rds
│
├── model_test/
│   ├── final_xgb_model.rds
│   ├── model_feature_names.rds
│   ├── raw_input_columns.rds
│   └── toy_covid_sample.csv
│
└── test_model.R
```

## 5. Requirements

The application is developed using R and Shiny.

Required R packages:

- shiny
- bslib
- DT
- dplyr
- readr
- ggplot2
- shinyjs
- tidymodels
- xgboost

## 6. Installation and Usage

### Step 1: Install Required Packages

Run the following command in R:

```r
install.packages(c(
  "shiny",
  "bslib",
  "DT",
  "dplyr",
  "readr",
  "ggplot2",
  "shinyjs",
  "tidymodels",
  "xgboost"
))
```

### Step 2: Open the Project

Open the `BIO215_Epitope_Shiny.Rproj` file in RStudio.

Make sure the `data/` and `models/` directories contain all the required CSV and RDS files.

### Step 3: Run the Application

Open `app.R` and run:

```r
shiny::runApp()
```

Alternatively, click the **Run App** button in RStudio.

### Step 4: Use the Application

**Database:** Select a dataset to explore its records, statistics, visualizations, and downloadable data.

**Prediction:** Upload a CSV file with the required input columns, inspect the uploaded data, and click **Run Prediction** to generate predicted classes and probabilities.

Example CSV files are available in the Prediction module to demonstrate the expected input structure.

## 7. Team Project

This application is developed as part of the BIO215 Capstone Project.

The project combines bioinformatics data exploration, interactive web development, and machine-learning-based epitope prediction.

## 8. Development Status

The Shiny application has been implemented and deployed on shinyapps.io.

The current application includes:

- **Database Exploration:** Interactive browsing, filtering, statistical summaries, and visualisation of the B-cell, SARS, and COVID datasets.
- **Data Validation:** CSV upload, data preview, missing-value inspection, duplicate checking, and column information.
- **Epitope Prediction:** Integration of the trained XGBoost model for batch prediction of epitope classes and class probabilities.
- **Data Export:** Downloading original datasets, filtered datasets, validation reports, and prediction results.

The prediction model was trained using the labelled B-cell dataset. The SARS dataset is available for exploration, while the COVID dataset can be used for prediction but does not contain target labels for direct performance evaluation.
