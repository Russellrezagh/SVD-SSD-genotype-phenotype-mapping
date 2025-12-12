#####This is the first step after revealing result of the fold version of SVD.
#####I usually use the file with the name of mean.csv for saving svd results.
library(dplyr)
library(patchwork)
library(tidyr)
library(dplyr)
library(ggplot2)
library(tibble)
library(gridExtra)
library(ComplexHeatmap)
library(umap)
library(tidyverse)


# Function to prepare data by calculating mean fitness values for each group
prepare_data <- function(data) {
  data %>%
    group_by(across(c(condition_training_set, condition, genotype, barcode))) %>%  
    summarize(
      true_fitness      = mean(true_fitness, na.rm = TRUE),
      predicted_fitness = mean(predicted_fitness, na.rm = TRUE),
      .groups = "drop"   
    ) %>%
    mutate(T_P = true_fitness - predicted_fitness)  
}

# Function to calculate R-squared for each combination of condition and condition_training_set
calculate_r_squared <- function(data) {
  data %>%
    group_by(condition_training_set, condition) %>%  
    group_split() %>%  
    lapply(function(group_data) { 
      model <- lm(predicted_fitness ~ true_fitness, data = group_data)
      data.frame(
        Condition_Training_Set = unique(group_data$condition_training_set),
        Condition             = unique(group_data$condition), 
        R_squared             = summary(model)$r.squared 
      )
    }) %>%
    bind_rows()
}

# Main function to process the entire pipeline
process_svd_data <- function(file_path) {
  mean_data <- read.csv(file_path, header = TRUE)
  prepared_data <- prepare_data(mean_data)
  r_squared_results <- calculate_r_squared(prepared_data)  
  return(list(prepared_data = prepared_data, r_squared_results = r_squared_results)) 
}

# Function to create a scatter plot for one condition
scatplot_condition <- function(data, condition_name, r_squared_value) {
  ggplot(data, aes(x = true_fitness, y = predicted_fitness)) + 
 
    geom_point(color = "gray50", size = 4, alpha = 0.5) + 
    # Linear regression line with confidence band
    geom_smooth(method = "lm", se = TRUE, fullrange = TRUE, color = "blue3") +
    labs( title = condition_name, x = "True Fitness", y = "Predicted Fitness") +
    # Fixed axes
    scale_x_continuous(breaks = seq(-1, 3, by = 1),limits = c(-2, 3.5),expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(-1, 3, by = 1),limits = c(-2, 3.5),expand = c(0, 0)) +
    # Adding R² to plots
    geom_text(
      x = -1.8, y = 3, 
      label = paste0("R² = ", format(round(r_squared_value, 2), nsmall = 2)), 
      size = 6,hjust = 0) +
    theme_bw(base_size = 16) +
    theme(axis.title  = element_text(size = 20),
          axis.text   = element_text(size = 14),
          plot.title  = element_text(size = 18, face = "bold", hjust = 0.5),
          plot.margin = margin(5, 5, 5, 5))
}

# Function to create and arrange all condition plots
scatplot_conditions <- function(prepared_data, r_squared_results) {
  # Build one plot per condition
  plots <- lapply(unique(prepared_data$condition), function(cond) {
    df_cond  <- subset(prepared_data, condition == cond)
    r2_value <- r_squared_results$R_squared[r_squared_results$Condition == cond]
    scatplot_condition(df_cond, cond, r2_value)
  })
  
  # Combine plots
  combined <- wrap_plots(plots, ncol = 2) +
    plot_layout(guides = "collect")
  
  return(combined)
}


# Function to process SVD datas from all 7Envo models, extract R-squared values, and calculate ΔR² with 8Envo model
adding_envo_effect <- function(file_paths, dropped_conditions, conditions_of_interest, r_squared_reference_data) {
  
  if (length(file_paths) != length(dropped_conditions)) {
    stop("file_paths and dropped_conditions must have the same length.")
  }
    all_results <- list()
  # Iterate over each file path and corresponding dropped Env
  for (i in seq_along(file_paths)) {
    file_path <- file_paths[i]
    dropped_condition <- dropped_conditions[i]
    # Process the data for the current file
    results <- process_svd_data(file_path)
    # Extract the R-squared results
    r_squared_results <- results$r_squared_results
    # Filter the R-squared results for the interest conditions
    filtered_results <- r_squared_results %>%
      filter(Condition %in% conditions_of_interest) %>%
      mutate(Dropped_Condition = dropped_condition) 
    
    all_results[[i]] <- filtered_results
  }
  # Combine all the filtered results into a single data frame
  final_results <- do.call(rbind, all_results)
  rownames(final_results) <- seq_len(nrow(final_results))
  # Join with the reference R-squared data to calculate the ΔR²
  final_results <- left_join(final_results, r_squared_reference_data, 
                             by = c("Condition_Training_Set", "Condition"))

  # Calculate the difference in R-squared values
  final_results <- final_results %>%
    mutate(ΔR2 = R_squared.y - R_squared.x)
  return(final_results)
}


#improvement_calc <- function(E8_data, E7_data) {
  # Combine both datasets, but rename 'predicted_fitness' and 'T_P' columns to distinguish the two datasets
  combined_data <- inner_join(
    E8_data %>%
      rename(
        predicted_fitness_E8 = predicted_fitness,
        T_P_E8 = T_P),
    E7_data %>%
      rename(
        predicted_fitness_E7 = predicted_fitness,
        T_P_E7 = T_P),
    by = c("condition_training_set", "condition", "genotype", "barcode","true_fitness"))
  
  # Calculate improvement (abs(T_P from 8Env model) - abs(T_P from 7Env model))
  combined_data <- combined_data %>%
    mutate(
      Improvement = abs(T_P_E8) - abs(T_P_E7))
  
  # Add a "status" column based on over or under prediction from the 7Env model
  combined_data <- combined_data %>%
    mutate(
      Status = ifelse(T_P_E7 < 0, "Overprediction", "Underprediction"))
  return(combined_data)
}
# Build groups of mutants based on prediction error
#pred_error_clustering <- function(combined_results, condition_value ,n = 50) {
  get_rows <- function(data, col) {
    data %>% arrange({{ col }}) %>% slice_head(n = n)
  }
  filtered_results <- combined_results %>% filter(condition == condition_value)
  # Split and get top/bottom for each group
  list(
    top_n_over = get_rows(filtered_results %>% filter(Status == "Overprediction"), Improvement),
    bottom_n_over = get_rows(filtered_results %>% filter(Status == "Overprediction"), desc(Improvement)),
    top_n_under = get_rows(filtered_results %>% filter(Status == "Underprediction"), Improvement),
    bottom_n_under = get_rows(filtered_results %>% filter(Status == "Underprediction"), desc(Improvement))
  )
}


improvement_calc <- function(E8_data, E7_data) {
  
  # Step 1: Combine both datasets, but rename 'predicted_fitness' and 'T_P' columns to distinguish the two datasets
  combined_data <- inner_join(
    E8_data %>%
      rename(
        predicted_fitness_E8 = predicted_fitness,
        T_P_E8 = T_P
      ),
    E7_data %>%
      rename(
        predicted_fitness_E7 = predicted_fitness,
        T_P_E7 = T_P
      ),
    by = c("condition_training_set", "condition", "genotype", "barcode","true_fitness")
  )
  
  # Step 2: Calculate improvement (abs(T_P from 8Envo model) - abs(T_P from 7Envo model))
  combined_data <- combined_data %>%
    mutate(
      Improvement = abs(T_P_E8) - abs(T_P_E7)
    )
  
  # Step 3: Add a "status" column based on over or under prediction from the 7Envo model
  combined_data <- combined_data %>%
    mutate(
      Status = ifelse(T_P_E7 < 0, "Overprediction", "Underprediction")
    )
  
  return(combined_data)
}

# Function to build groups of mutants based on prediction error
pred_error_clustering <- function(combined_results, condition_value ,n = 50) {
  # Helper to get top/bottom rows
  get_rows <- function(data, col) {
    data %>% arrange({{ col }}) %>% slice_head(n = n)
  }
  filtered_results <- combined_results %>% filter(condition == condition_value)
  # Split and get top/bottom for each group
  list(
    top_n_over = get_rows(filtered_results %>% filter(Status == "Overprediction"), Improvement),
    bottom_n_over = get_rows(filtered_results %>% filter(Status == "Overprediction"), desc(Improvement)),
    top_n_under = get_rows(filtered_results %>% filter(Status == "Underprediction"), Improvement),
    bottom_n_under = get_rows(filtered_results %>% filter(Status == "Underprediction"), desc(Improvement))
  )
}




process_fitness_data <- function(dataset, notnorm_data_path, Envo = NULL) {
  
  # Pivot the data to long format
  long_data <- dataset %>%
    pivot_longer(cols = c(predicted_fitness_E7, predicted_fitness_E8), 
                 names_to = "model", 
                 values_to = "predicted_fitness") %>%
    mutate(model = recode(model, "predicted_fitness_E7" = "7E", "predicted_fitness_E8" = "8E"))
  
  # Adjust columns  
  long_data <- long_data[-c(1, 5:9)]  
  names(long_data) <- c("Drug", "genotype_abbrev", "barcode", "model", "Fitness")
  
  # Extract the list of barcodes
  barcode_list <- dataset$barcode
  
  # Read the fitness data
  notnorm_data <- read.csv(notnorm_data_path, header = TRUE)
  
  # Filter data by barcode
  fitness_profile <- notnorm_data %>%
    filter(barcode %in% barcode_list) %>%
    mutate(model = "True")
  
  # Adjust columns
  fitness_profile <- fitness_profile[, -2]
  
  # Combine the modified table with the true fitness 
  combined_data <- bind_rows(long_data, fitness_profile)
  
  # Filter by specified drugs, otherwise include all drugs
  if (!is.null(Envo)) {
    final_data <- combined_data %>%
      filter(Drug %in% Envo)
  } else {
    final_data <- combined_data  
  }
  return(final_data)
}

# Main function to process any number of datasets with optional drug filtering
fitprofile_prepare <- function(..., Envo = NULL, notnorm_data_path) {
  # Capture the datasets and their names
  datasets <- list(...)
  dataset_names <- as.list(substitute(list(...)))[-1L]  # Capture the names
  # Initialize an empty list to store the results
  processed_data_list <- list()
  # Loop over the datasets, processing each
  for (i in seq_along(datasets)) {
    dataset <- datasets[[i]]
    # Get the name of the dataset
    dataset_name <- as.character(dataset_names[[i]])
    # Process the data and store it in the result list
    processed_data_list[[dataset_name]] <- process_fitness_data(dataset, notnorm_data_path, Envo)
  }
  return(processed_data_list)
}

run_dropped_env_analysis <- function(k,base_path,prefix, suffix,conditions_of_interest,r_squared_reference_data,drop_count_label) {
  # All environments
  all_conditions <- c("DMSO", "No Drug", "High Flu", "High Rad","Low Flu", "Low Rad", "Med Flu", "Med Rad")
  
  #get all permutations of a vector
  permute_vector <- function(x) {if (length(x) == 1) {
    return(list(x))}
    out <- list()
    for (i in seq_along(x)) {
      rest <- x[-i]
      rest_perms <- permute_vector(rest)
      for (j in seq_along(rest_perms)) {
        new_perm <- c(x[i], rest_perms[[j]])
        out[[length(out) + 1]] <- new_perm}
    }
    return(out)
  }
  
  # All combinations of size k
  combos_matrix <- combn(all_conditions, k)
  
  dropped_conditions_vec <- c()
  file_paths_vec <- c()
  
  for (col_idx in 1:ncol(combos_matrix)) {
    combo <- combos_matrix[, col_idx]
    
    # Get all permutations of this combo
    perms <- permute_vector(combo)
    
    for (p_idx in seq_along(perms)) {
      perm <- perms[[p_idx]]
      
      dropped_name <- paste(perm, collapse = "_")
      file_path <- paste0(base_path, prefix, dropped_name, suffix)
      
      dropped_conditions_vec <- c(dropped_conditions_vec, dropped_name)
      file_paths_vec <- c(file_paths_vec, file_path)
    }
  }
  
  # Keep only files that actually exist
  exists_index <- file.exists(file_paths_vec)
  valid_dropped <- dropped_conditions_vec[exists_index]
  valid_paths <- file_paths_vec[exists_index]
  
  if (length(valid_paths) == 0) {
    message("No valid files found for k = ", k, " (drop_count = ", drop_count_label, ").")
    return(NULL)
  }
  
  # Run your existing analysis
  final_results <- adding_envo_effect(file_paths = valid_paths,dropped_conditions = valid_dropped,
                                      conditions_of_interest = conditions_of_interest,r_squared_reference_data = r_squared_reference_data)
  final_results$drop_count <- drop_count_label
  return(final_results)
}

