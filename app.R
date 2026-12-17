
library(shiny)
library(bslib)
library(DT)
library(dplyr)
library(readr)
library(ggplot2)
library(shinyjs)
library(tidymodels)
library(xgboost)

# ==========================================
# 0.1 Load prediction model
# ==========================================

epitope_model <- readRDS("models/final_xgb_model.rds")

raw_columns <- readRDS("models/raw_input_columns.rds")

model_features <- readRDS("models/model_feature_names.rds")

if (!all(model_features %in% raw_columns)) {
  stop("The model feature names do not match the raw input column metadata.")
}

# ==========================================
# 0.2 Feature engineering function
# ==========================================

prepare_prediction_data <- function(data) {
  
  required_columns <- c(
    "parent_protein_id",
    "protein_seq",
    "start_position",
    "end_position",
    "peptide_seq",
    "chou_fasman",
    "emini",
    "kolaskar_tongaonkar",
    "parker",
    "isoelectric_point",
    "aromaticity",
    "hydrophobicity",
    "stability"
  )
  
  missing_columns <- setdiff(
    required_columns,
    names(data)
  )
  
  if (length(missing_columns) > 0) {
    stop(
      paste(
        "Missing required columns:",
        paste(missing_columns, collapse = ", ")
      )
    )
  }
  
  data <- data %>%
    mutate(
      start_position = as.numeric(start_position),
      end_position = as.numeric(end_position),
      
      peptide_length = end_position - start_position + 1,
      
      protein_length = nchar(protein_seq),
      
      rel_start = if_else(
        protein_length > 0,
        pmin(
          pmax(start_position / protein_length, 0),
          1
        ),
        NA_real_
      )
    )
  
  return(data)
}
# ==========================================
# 0.3 Prediction function
# ==========================================

run_epitope_prediction <- function(data) {
  
  # Prepare input data
  prediction_data <- prepare_prediction_data(data)
  
  # Check model input columns
  missing_model_columns <- setdiff(
    raw_columns,
    names(prediction_data)
  )
  
  if (length(missing_model_columns) > 0) {
    stop(
      paste(
        "Missing model input columns:",
        paste(missing_model_columns, collapse = ", ")
      )
    )
  }
  
  # Keep only required model input columns
  prediction_data <- prediction_data %>%
    select(all_of(raw_columns))
  
  # Generate predictions
  predicted_class <- predict(
    epitope_model,
    new_data = prediction_data,
    type = "class"
  )
  
  predicted_probability <- predict(
    epitope_model,
    new_data = prediction_data,
    type = "prob"
  )
  
  # Combine results
  results <- bind_cols(
    prediction_data,
    predicted_class,
    predicted_probability
  )
  
  return(results)
}

# ==========================================
# 1. Load datasets
# ==========================================

datasets <- list(
  "B-cell" = read_csv("data/input_bcell.csv", show_col_types = FALSE),
  "COVID"  = read_csv("data/input_covid.csv", show_col_types = FALSE),
  "SARS"   = read_csv("data/input_sars.csv", show_col_types = FALSE)
)

# ==========================================
# 2. UI
# ==========================================

ui <- page_navbar(
  title = "Epitope Prediction Database",
  theme = bs_theme(
    version = 5,
    bootswatch = "flatly"
  ),
  
  nav_panel(
    "Database",
    
    sidebarLayout(
      sidebarPanel(
        selectInput(
          "dataset",
          "Select dataset:",
          choices = names(datasets),
          selected = "B-cell"
        ),
        
        br(),
        
        downloadButton(
          "download_data",
          "Download dataset"
        ),
        
        downloadButton(
          "download_filtered",
          "Download Filtered Data"
        )
      ),
      
      mainPanel(
        
        h3("Dataset Overview"),
        
        p(textOutput("dataset_description")),
        
        fluidRow(
          column(
            4,
            wellPanel(
              h4("Total records"),
              h3(textOutput("total_records"))
            )
          ),
          
          column(
            4,
            wellPanel(
              h4("Number of columns"),
              h3(textOutput("total_columns"))
            )
          ),
          
          column(
            4,
            wellPanel(
              h4("Unique peptides"),
              h3(textOutput("unique_peptides"))
            )
          )
        ),
        
        hr(),
        
        h3("Peptide Length Distribution"),
        
        plotOutput(
          "length_plot",
          height = "350px"
        ),
        
        hr(),
        
        
        conditionalPanel(
          condition = "input.dataset != 'COVID'",
          
          h3("Target Distribution"),
          
          plotOutput(
            "target_plot",
            height = "300px"
          ),
          
          h4("Target Summary"),
          
          DTOutput("target_summary")
        ),
        
        hr(),
        
        h3("Biochemical Feature Distribution"),
        
        selectInput(
          "feature",
          "Select biochemical feature:",
          choices = c(
            "Chou-Fasman" = "chou_fasman",
            "Emini" = "emini",
            "Kolaskar-Tongaonkar" = "kolaskar_tongaonkar",
            "Parker" = "parker",
            "Isoelectric Point" = "isoelectric_point",
            "Aromaticity" = "aromaticity",
            "Hydrophobicity" = "hydrophobicity",
            "Stability" = "stability"
          ),
          selected = "chou_fasman"
        ),
        
        plotOutput(
          "feature_plot",
          height = "350px"
        ),
        
        
        hr(),
        
        h3("Dataset Table"),
        
        DTOutput("data_table")
        
      )
    )
  ),
  nav_panel(
    "Prediction",
    
    tags$div(
      class = "prediction-page",
      useShinyjs(),
      
      h3("Epitope Prediction"),
      
      p(
        "Upload a CSV file containing peptide information to prepare your data for prediction."
      ),
      
      fileInput(
        "prediction_file",
        "Upload CSV File",
        accept = c(".csv")
      ),
      actionButton(
        "reset_upload",
        "Reset Upload",
        icon = icon("refresh")
      ),

      uiOutput("prediction_file_info"),

      uiOutput("prediction_stats"),

      h4("Example Datasets"),

      p(
         "Download an example dataset to understand the expected CSV structure. These files are provided for format reference."
      ),

      selectInput(
        "example_dataset",
        "Select an example dataset:",
      choices = c(
        "B-cell (first 10 rows)" = "B-cell",
        "COVID (first 10 rows)" = "COVID",
        "SARS (first 10 rows)" = "SARS",
        "Model-ready COVID sample" = "toy_covid_sample"
      ),
      selected = "B-cell"
    ),

    downloadButton(
      "download_example",
      "Download Example CSV"
    ),
    
    
    hr(),
    
    h4("Uploaded Data Preview"),
    
    DTOutput("prediction_preview"),
    
    hr(),
    
    h4("Run Epitope Prediction"),
    
    p(
      "After uploading a CSV file, click the button below to generate predicted classes and probabilities."
    ),
    
    actionButton(
      "run_prediction",
      "Run Prediction",
      icon = icon("play"),
      class = "btn-primary"
    ),
    
    uiOutput("prediction_status"),
    
    uiOutput("prediction_summary"),
    
    plotOutput("prediction_class_plot", height = "350px"),
    
    h4("Prediction Results"),
    
    DTOutput("prediction_results_table"),
    
    downloadButton(
      "download_predictions",
      "Download Prediction Results"
    ),
    
    hr(),
    
    h4("Data Validation"),
    
    uiOutput("prediction_validation"),
    
    hr(),
    
    h4("Missing Values by Column"),
    
    DTOutput("prediction_missing_summary"),
    
    hr(),
    
    h4("Column Information"),
    
    DTOutput("prediction_column_summary"),
    
    downloadButton(
      "download_validation",
      "Download Validation Report"
    )
    )
  ),
  
  nav_panel(
    "About",
    
    h3("About This Project"),
    
    p(
      "This project develops a Shiny-based bioinformatics application ",
      "for browsing epitope-related datasets, exploring biological ",
      "features, and preparing data for epitope prediction."
    ),
    
    hr(),
    
    h4("Project Overview"),
    
    p(
      "The application provides an interactive platform for exploring ",
      "epitope datasets and their associated biochemical properties. ",
      "Users can browse datasets, visualize feature distributions, ",
      "and upload their own CSV files for preliminary data inspection."
    ),
    
    h4("Dataset Description"),
    p(
      "The XGBoost prediction model was trained using the ",
      "labelled B-cell dataset. The SARS dataset is provided ",
      "for dataset exploration, while the COVID dataset ",
      "contains no target labels and can be used for prediction ",
      "without direct evaluation against known labels."
    ),
    
    tags$ul(
      tags$li(
        strong("B-cell Dataset: "),
        "14,387 records and 14 columns."
      ),
      tags$li(
        strong("COVID Dataset: "),
        "20,312 records and 13 columns."
      ),
      tags$li(
        strong("SARS Dataset: "),
        "520 records and 14 columns."
      )
    ),
    
    p(
      "The datasets contain peptide sequences, parent protein ",
      "information, sequence positions, and biochemical features. ",
      "The B-cell and SARS datasets also include target labels."
    ),
    
    hr(),
    
    h4("Website Features"),
    
    tags$ul(
      tags$li(
        strong("Dataset Exploration: "),
        "Browse, search, filter, and download datasets."
      ),
      tags$li(
        strong("Data Visualization: "),
        "Explore peptide length, target distributions, ",
        "and biochemical feature distributions."
      ),
      tags$li(
        strong("CSV Upload and Validation: "),
        "Upload external CSV files, preview their contents, ",
        "and inspect missing values, duplicate records, and column information."
      ),
      tags$li(
        strong("Epitope Prediction: "),
        "Use the integrated XGBoost model to predict peptide classes ",
        "and obtain positive and negative class probabilities."
      ),
      tags$li(
        strong("Example Datasets: "),
        "Download example CSV files for reference."
      )
    ),
    
    hr(),
    
    h4("How to Use"),
    
    tags$ol(
      tags$li(
        strong("Database: "),
        "Select a dataset to explore its records and visualizations."
      ),
      tags$li(
        strong("Prediction: "),
        "Upload a CSV file, review its structure, and click Run Prediction ",
        "to view predicted classes and probabilities."
      ),
      tags$li(
        strong("Download: "),
        "Download datasets, filtered records, validation reports, ",
        "or prediction results."
      )
    ),
    
    hr(),
    
    h4("Development Status"),
      
      p(
        "The database exploration, CSV upload and validation, ",
        "and XGBoost-based epitope prediction functionalities ",
        "have been implemented and integrated into the Shiny application. ",
        "The application is deployed on shinyapps.io and provides ",
        "an interactive platform for dataset exploration and ",
        "batch epitope prediction."
      )
  )
  
)

# ==========================================
# 3. Server
# ==========================================

server <- function(input, output, session) {
  
  options(shiny.maxRequestSize = 100 * 1024^2)
  preview_data <- reactiveVal(NULL)
  
  selected_data <- reactive({
    datasets[[input$dataset]]
  })
  
  # Dataset descriptions
  
  output$dataset_description <- renderText({
    
    descriptions <- list(
      
      "B-cell" = paste(
        "B-cell dataset:",
        "14,387 records and 14 columns.",
        "Includes peptide sequences, biochemical features and target labels."
      ),
      
      "COVID" = paste(
        "COVID dataset:",
        "20,312 records and 13 columns.",
        "Includes peptide sequences and biochemical features.",
        "No target column is provided."
      ),
      
      "SARS" = paste(
        "SARS dataset:",
        "520 records and 14 columns.",
        "Includes peptide sequences, biochemical features and target labels."
      )
      
    )
    
    descriptions[[input$dataset]]
  })
  
  output$total_records <- renderText({
    nrow(selected_data())
  })
  
  output$total_columns <- renderText({
    ncol(selected_data())
  })
  
  output$unique_peptides <- renderText({
    n_distinct(selected_data()$peptide_seq)
  })
  
  
  output$length_plot <- renderPlot({
    
    plot_data <- selected_data() %>%
      mutate(
        peptide_length = nchar(peptide_seq)
      )
    
    long_sequences <- sum(
      plot_data$peptide_length > 20
    )
    
    ggplot(
      plot_data %>%
        filter(peptide_length <= 20),
      aes(x = peptide_length)
    ) +
      geom_histogram(
        binwidth = 1,
        boundary = 0.5,
        fill = "#3498DB",
        color = "white"
      ) +
      labs(
        x = "Peptide length (amino acids)",
        y = "Frequency",
        title = paste(
          input$dataset,
          "Peptide Length Distribution"
        ),
        subtitle = paste(
          "Showing sequences of length ≤ 20;",
          long_sequences,
          "longer sequences excluded from this plot"
        )
      ) +
      scale_x_continuous(
        breaks = seq(5, 20, by = 1)
      ) +
      theme_minimal(base_size = 14)
    
  })
  
  
  # Target distribution
  
  
  output$target_plot <- renderPlot({
    
    req("target" %in% names(selected_data()))
    
    target_data <- selected_data() %>%
      count(target) %>%
      mutate(
        target_label = paste0("Target ", target),
        percentage = n / sum(n) * 100,
        plot_label = paste0(
          n, "\n(",
          round(percentage, 1), "%)"
        )
      )
    
    ggplot(
      target_data,
      aes(
        x = target_label,
        y = n,
        fill = target_label
      )
    ) +
      geom_col(width = 0.6) +
      geom_text(
        aes(label = plot_label),
        vjust = -0.5,
        size = 4.5
      ) +
      labs(
        title = "Target Distribution",
        x = "Target class",
        y = "Number of records"
      ) +
      theme_minimal(base_size = 14) +
      theme(
        legend.position = "none"
      ) +
      expand_limits(
        y = max(target_data$n) * 1.15
      ) +
      scale_y_continuous(
        expand = expansion(mult = c(0, 0.15))
      )
    
  })
  
  # Target summary table
  
  output$target_summary <- renderDT({
    
    req("target" %in% names(selected_data()))
    
    summary_data <- selected_data() %>%
      count(target, name = "Number of records") %>%
      mutate(
        Percentage = round(
          `Number of records` / sum(`Number of records`) * 100,
          2
        )
      )
    
    datatable(
      summary_data,
      rownames = FALSE,
      options = list(
        dom = "t",
        paging = FALSE
      )
    )
    
  })
  
  
  # Biochemical feature distribution
  
  output$feature_plot <- renderPlot({
    
    req(input$feature)
    
    req(input$feature %in% names(selected_data()))
    
    feature_data <- selected_data() %>%
      select(all_of(input$feature)) %>%
      filter(is.finite(.data[[input$feature]]))
    
    validate(
      need(
        nrow(feature_data) > 0,
        "No valid values available for this feature."
      )
    )
    
    ggplot(
      feature_data,
      aes(x = .data[[input$feature]])
    ) +
      geom_histogram(
        bins = 30,
        fill = "#3498DB",
        color = "white"
      ) +
      labs(
        title = paste(
          input$feature,
          "Distribution"
        ),
        x = input$feature,
        y = "Frequency"
      ) +
      theme_minimal(base_size = 14)
    
  })
  
  output$data_table <- renderDT({
    datatable(
      selected_data(),
      filter = "top",
      extensions = "Buttons",
      options = list(
        pageLength = 10,
        scrollX = TRUE,
        dom = "Bfrtip",
        buttons = list(
          "copy",
          "csv",
          "excel",
          list(
            extend = "colvis",
            text = "Show / Hide Columns"
          )
        )
      ),
      rownames = FALSE
    )
  })
  
  output$download_data <- downloadHandler(
    
    filename = function() {
      paste0(
        tolower(input$dataset),
        "_dataset.csv"
      )
    },
    
    content = function(file) {
      write_csv(selected_data(), file)
    }
    
  )
  
  output$download_filtered <- downloadHandler(
    filename = function() {
      paste0(
        input$dataset,
        "_filtered_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      filtered_data <- selected_data()
      
      rows <- input$data_table_rows_all
      
      if (!is.null(rows)) {
        filtered_data <- filtered_data[rows, , drop = FALSE]
      }
      
      readr::write_csv(filtered_data, file)
    }
  )
  
  # ==========================================
  # Prediction: CSV File Upload
  # ==========================================
  
  prediction_file <- reactive({
    req(input$prediction_file)

    readr::read_csv(
      input$prediction_file$datapath,
      show_col_types = FALSE
    )
  })

  # ==========================================
  # Prediction: Run model and store results
  # ==========================================

  prediction_result <- reactiveVal(NULL)
  prediction_error <- reactiveVal(NULL)

  observeEvent(input$prediction_file, {
    prediction_result(NULL)
    prediction_error(NULL)
    preview_data(
      if (is.null(input$prediction_file)) {
        NULL
      } else {
        tryCatch(prediction_file(), error = function(e) NULL)
      }
    )
  }, ignoreInit = TRUE,ignoreNULL = FALSE)

  observeEvent(input$run_prediction, {
    prediction_result(NULL)
    prediction_error(NULL)

    if (is.null(input$prediction_file)) {
      prediction_error("Please upload a CSV file before running prediction.")
    } else {
      uploaded_data <- tryCatch(
        prediction_file(),
        error = function(e) e
      )

      if (inherits(uploaded_data, "error")) {
        prediction_error(conditionMessage(uploaded_data))
      } else {
      result <- tryCatch(
        run_epitope_prediction(uploaded_data),
        error = function(e) e
      )

        if (inherits(result, "error")) {
          prediction_error(conditionMessage(result))
        } else {
          prediction_result(result)
        }
      }
    }
  })

  output$prediction_status <- renderUI({
    if (!is.null(prediction_error())) {
      tags$div(
        paste("Prediction failed:", prediction_error()),
        style = "color: red; font-weight: bold; margin-top: 12px;"
      )
    } else if (!is.null(prediction_result())) {
      tags$div(
        paste(
          "Prediction completed successfully:",
          nrow(prediction_result()),
          "sequences processed."
        ),
        style = "color: green; font-weight: bold; margin-top: 12px;"
      )
    }
  })

  output$prediction_summary <- renderUI({
    req(prediction_result())

    results <- prediction_result()
    positive_n <- sum(as.character(results$.pred_class) == "1")
    negative_n <- sum(as.character(results$.pred_class) == "0")
    mean_positive_probability <- round(
      mean(results$.pred_1, na.rm = TRUE) * 100,
      2
    )

    fluidRow(
      column(
        4,
        value_box(
          title = "Predicted Positive (1)",
          value = format(positive_n, big.mark = ","),
          showcase = icon("check-circle")
        )
      ),
      column(
        4,
        value_box(
          title = "Predicted Negative (0)",
          value = format(negative_n, big.mark = ","),
          showcase = icon("minus-circle")
        )
      ),
      column(
        4,
        value_box(
          title = "Mean Positive Probability",
          value = paste0(mean_positive_probability, "%"),
          showcase = icon("chart-line")
        )
      )
    )
  })

  
  output$prediction_class_plot <- renderPlot({
    req(prediction_result())
    
    plot_data <- prediction_result() %>%
      mutate(predicted_class = as.character(.pred_class)) %>%
      count(predicted_class)
    
    ggplot(
      plot_data,
      aes(x = predicted_class, y = n, fill = predicted_class)
    ) +
      geom_col(width = 0.6) +
      geom_text(
        aes(label = n),
        vjust = -0.5,
        size = 5
      ) +
      labs(
        title = "Predicted Class Distribution",
        x = "Predicted class",
        y = "Number of sequences"
      ) +
      scale_y_continuous(
        expand = expansion(mult = c(0, 0.15))
      ) +
      theme_minimal(base_size = 14) +
      theme(
        legend.position = "none",
        plot.margin = margin(
          t = 15, r = 20, b = 15, l = 20,
          unit = "pt"
        )
      )
  }, height = 350, res = 96)
  

  output$prediction_results_table <- renderDT({
    req(prediction_result())

    results_to_display <- prediction_result() %>%
      select(
        peptide_seq,
        .pred_class,
        .pred_1,
        .pred_0
      )

    datatable(
      results_to_display,
      extensions = "Buttons",
      options = list(
        pageLength = 10,
        scrollX = TRUE,
        dom = "Bfrtip",
        buttons = c("copy", "csv", "excel")
      ),
      rownames = FALSE
    ) %>%
      formatPercentage(
        columns = c(".pred_1", ".pred_0"),
        digits = 2
      )
  })

  output$download_predictions <- downloadHandler(
    filename = function() {
      paste0("epitope_predictions_", Sys.Date(), ".csv")
    },
    content = function(file) {
      req(prediction_result())
      readr::write_csv(prediction_result(), file)
    }
  )

  # ==========================================
  # Prediction: Basic Data Validation
  # ==========================================
  
  output$prediction_validation <- renderUI({
    
    req(input$prediction_file)
    
    data <- tryCatch(
      prediction_file(),
      error = function(e) NULL
    )
    
    if (is.null(data)) {
      return(
        tags$p(
          "Unable to read the uploaded CSV file.",
          style = "color: red;"
        )
      )
    }
    
    if (nrow(data) == 0 || ncol(data) == 0) {
      return(
        tags$p(
          "The uploaded CSV file is empty.",
          style = "color: red;"
        )
      )
    }
    
    missing_values <- sum(is.na(data))
    duplicate_rows <- sum(duplicated(data))
    
    column_names <- names(data)
    
    duplicated_columns <- unique(
      column_names[duplicated(column_names)]
    )
    
    blank_columns <- which(
      is.na(column_names) |
        trimws(column_names) == ""
    )
    
    tags$div(
      
      tags$p(
        "File status: Basic CSV validation passed",
        style = "color: green; font-weight: bold;"
      ),
      
      tags$p(paste("Rows:", nrow(data))),
      tags$p(paste("Columns:", ncol(data))),
      tags$p(paste("Missing values:", missing_values)),
      tags$p(paste("Duplicate rows:", duplicate_rows)),
      
      tags$hr(),
      
      tags$h5("Column Name Checks"),
      
      if (length(duplicated_columns) == 0) {
        tags$p(
          "No duplicated column names found.",
          style = "color: green;"
        )
      } else {
        tags$p(
          paste(
            "Duplicated column names:",
            paste(duplicated_columns, collapse = ", ")
          ),
          style = "color: red;"
        )
      },
      
      if (length(blank_columns) == 0) {
        tags$p(
          "No blank column names found.",
          style = "color: green;"
        )
      } else {
        tags$p(
          paste(
            "Blank column positions:",
            paste(blank_columns, collapse = ", ")
          ),
          style = "color: red;"
        )
      }
      
    )
    
  })
  
  # ==========================================
  # Prediction: Download Validation Report
  # ==========================================
  
  output$download_validation <- downloadHandler(
    
    filename = function() {
      paste0(
        "validation_report_",
        Sys.Date(),
        ".csv"
      )
    },
    
    content = function(file) {
      
      data <- prediction_file()
      
      missing_values <- sum(is.na(data))
      duplicate_rows <- sum(duplicated(data))
      
      validation_report <- data.frame(
        Metric = c(
          "File Name",
          "File Status",
          "Number of Rows",
          "Number of Columns",
          "Missing Values",
          "Duplicate Rows"
        ),
        
        Result = c(
          input$prediction_file$name,
          "Basic CSV validation passed",
          nrow(data),
          ncol(data),
          missing_values,
          duplicate_rows
        )
      )
      
      readr::write_csv(
        validation_report,
        file
      )
      
    }
    
  )
  
  # ==========================================
  # Prediction: Download Example Dataset
  # ==========================================
  
  output$download_example <- downloadHandler(
    
    filename = function() {
      paste0(
        input$example_dataset,
        "_example.csv"
      )
    },
    
    content = function(file) {
      
      if (input$example_dataset == "toy_covid_sample") {
        example_data <- readr::read_csv(
          "data/toy_covid_sample.csv",
          show_col_types = FALSE
        )
      } else {
        example_data <- datasets[[input$example_dataset]] %>%
          slice_head(n = 10)
      }
      
      readr::write_csv(
        example_data,
        file
      )
    }
    
  )
  
  # ==========================================
  # Prediction: Data Preview
  # ==========================================
  
  output$prediction_preview <- renderDT({
    
    if (is.null(preview_data())) {
      return(datatable(data.frame()))
    }
    
    datatable(
      preview_data(),
      options = list(
        pageLength = 10,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
    
  }, server = FALSE)
  # ==========================================
  # Prediction: Uploaded File Information
  # ==========================================
  
  output$prediction_file_info <- renderUI({
    
    req(input$prediction_file)
    
    file_name <- input$prediction_file$name
    
    file_size <- input$prediction_file$size
    
    file_size_kb <- round(file_size / 1024, 2)
    
    tags$div(
      
      tags$p(
        "File uploaded successfully!",
        style = "color: green; font-weight: bold;"
      ),
      
      tags$p(
        paste("File name:", file_name)
      ),
      
      tags$p(
        paste("File size:", file_size_kb, "KB")
      )
      
    )
    
  })
  
  # ==========================================
  # Prediction: Missing Values by Column
  # ==========================================
  
  output$prediction_missing_summary <- renderDT({
    
    req(prediction_file())
    
    data <- prediction_file()
    
    missing_summary <- data.frame(
      
      Column = names(data),
      
      Missing_Values = vapply(
        data,
        function(x) sum(is.na(x)),
        integer(1)
      ),
      
      Missing_Percentage = round(
        vapply(
          data,
          function(x) mean(is.na(x)) * 100,
          numeric(1)
        ),
        2
      )
      
    )
    
    datatable(
      missing_summary,
      rownames = FALSE,
      options = list(
        pageLength = 10,
        searching = FALSE,
        ordering = TRUE,
        scrollX = TRUE
      )
    )
    
  })
  # ==========================================
  # Prediction: Column Information
  # ==========================================
  
  output$prediction_column_summary <- renderDT({
    
    req(prediction_file())
    
    data <- prediction_file()
    
    column_summary <- data.frame(
      
      Column = names(data),
      
      Data_Type = vapply(
        data,
        function(x) class(x)[1],
        character(1)
      ),
      
      Unique_Values = vapply(
        data,
        function(x) dplyr::n_distinct(x),
        integer(1)
      )
      
    )
    
    datatable(
      column_summary,
      rownames = FALSE,
      options = list(
        pageLength = 10,
        searching = FALSE,
        ordering = TRUE,
        scrollX = TRUE
      )
    )
    
  })
  # ==========================================
  # Prediction: Dataset Statistics
  # ==========================================
  
  output$prediction_stats <- renderUI({
    
    req(prediction_file())
    
    data <- prediction_file()
    
    total_rows <- nrow(data)
    total_columns <- ncol(data)
    total_missing <- sum(is.na(data))
    total_duplicates <- sum(duplicated(data))
    
    fluidRow(
      
      column(
        3,
        value_box(
          title = "Total Rows",
          value = format(total_rows, big.mark = ","),
          showcase = icon("table")
        )
      ),
      
      column(
        3,
        value_box(
          title = "Total Columns",
          value = total_columns,
          showcase = icon("columns")
        )
      ),
      
      column(
        3,
        value_box(
          title = "Missing Values",
          value = format(total_missing, big.mark = ","),
          showcase = icon("alert-circle")
        )
      ),
      
      column(
        3,
        value_box(
          title = "Duplicate Rows",
          value = format(total_duplicates, big.mark = ","),
          showcase = icon("copy")
        )
      )
      
    )
    
  })
  
  # ==========================================
  # Prediction: Reset Uploaded File
  # ==========================================
  
  observeEvent(input$reset_upload, {

    shinyjs::reset("prediction_file")
    preview_data(NULL)
    prediction_result(NULL)
    prediction_error(NULL)

  },ignoreInit = TRUE)
  }

# ==========================================
# 4. Run app
# ==========================================

shinyApp(ui = ui, server = server)

