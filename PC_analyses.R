library(vegan)
library(ggrepel)
library(tidyverse)

# --- 1. Load Transposed Water Quality Data ---
wq_raw <- read.csv("WaterQualityData_transposed.csv", check.names = FALSE) %>%
  rename(Site = SiteID) %>%
  rename_with(str_trim) %>%          # strips trailing spaces e.g. "Conductivity "
  mutate(across(-c(Month, Site),
                ~ as.numeric(na_if(as.character(.), "N/A")))) %>%
  filter(!is.na(Month), str_squish(Month) != "",
         !is.na(Site),   str_squish(Site)   != "") %>%
  mutate(
    SampleID = str_squish(paste(Month, Site)),
    Location = paste("Watershed", substr(Site, 1, 1))
  )

# --- 2. Define Site Groups ---
main_river_sites <- c("AR1", "AR2", "AR3", "AR4", "BR1", "BR2", "BR3", "BR4")
trib_pond_sites  <- c("AT1", "BT1", "BP1", "BP2")

# --- 3. River PCA Function ---
run_pca_rivers <- function(data, site_filter, plot_title) {
  
  data_filtered <- data %>% filter(Site %in% site_filter)
  
  River_clean <- data_filtered %>%
    select(-SampleID, -Month, -Site, -Location,
           -`TDS 0.5`, -`TDS 0.7`,-`Nitrite`, #Duplicated values represented by other variables
           -`Phosphate`, -`DO ppm`, -`DO percent`, #Missing values
           -`Width`, -`Depth`, -`Macrophyte cover`, -`Tree cover`) %>% #Site level
    mutate(across(everything(),
                  ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))
  
  # --- VIF-based backward elimination ---
  cat("\n--- VIF Elimination (River PCA) ---\n")
  River_vif <- River_clean
  
  repeat {
    vif_model <- rda(River_vif, River_vif)
    vif_vals  <- vif.cca(vif_model)
    cat("Current VIF values:\n")
    print(round(vif_vals, 2))
    if (max(vif_vals) <= 10) {
      cat("All VIF values below threshold — elimination complete.\n")
      break
    }
    worst_var <- names(which.max(vif_vals))
    cat(sprintf("Removing: %s (VIF = %.2f)\n", worst_var, max(vif_vals)))
    River_vif <- River_vif %>% select(-all_of(worst_var))
  }
  
  cat("\n--- Variables retained (River PCA) ---\n")
  print(names(River_vif))
  River_clean <- River_vif
  
  complete_rows    <- complete.cases(River_clean)
  River_clean      <- River_clean[complete_rows, ]
  river_data_clean <- data_filtered[complete_rows, ]
  
  pca_river_model <- prcomp(River_clean, center = TRUE, scale. = TRUE)
  
  # --- Eigenvalue Summary ---
  eigenvalues_river   <- pca_river_model$sdev^2
  eigen_summary_river <- data.frame(
    PC             = paste0("PC", seq_along(eigenvalues_river)),
    Eigenvalue     = round(eigenvalues_river, 4),
    Variance_pct   = round(eigenvalues_river / sum(eigenvalues_river) * 100, 2),
    Cumulative_pct = round(cumsum(eigenvalues_river /
                                    sum(eigenvalues_river) * 100), 2)
  )
  cat("\n--- Eigenvalue Summary (River PCA) ---\n")
  print(eigen_summary_river)
  
  pca_river_df           <- as.data.frame(pca_river_model$x)
  pca_river_df$Watershed <- as.factor(river_data_clean$Location)
  pca_river_df$Site      <- river_data_clean$Site
  pca_river_df$Month    <- factor(river_data_clean$Month,
                                   levels = c("April", "May", "June",
                                              "July", "August", "September",
                                              "October"))
  
  loadings_river_scaled <- as.data.frame(pca_river_model$rotation) %>%
    mutate(variable = rownames(.), PC1 = PC1 * 2, PC2 = PC2 * 2)
  
  var_river_explained <- eigenvalues_river / sum(eigenvalues_river) * 100
  
  pca_river_df <- pca_river_df %>% filter(!is.na(Month))
  
  riverp <- ggplot(data = pca_river_df,
                   aes(x = PC1, y = PC2, color = Watershed)) +
    geom_point(aes(shape = Month), alpha = 0.7, size = 4) +
    geom_text_repel(aes(label = Site), size = 3, max.overlaps = 15,
                    show.legend = FALSE) +
    geom_segment(data = loadings_river_scaled,
                 aes(x = 0, y = 0, xend = PC1 * 3, yend = PC2 * 3),
                 arrow = arrow(length = unit(0.2, "cm")),
                 color = "black", linewidth = 1) +
    geom_text_repel(data = loadings_river_scaled,
                    aes(x = PC1 * 3, y = PC2 * 3, label = variable),
                    color = "black", size = 5, max.overlaps = 100) +
    scale_color_manual(values = c("Watershed A" = "royalblue",
                                  "Watershed B" = "#009E73")) +
    scale_shape_manual(values = c("April" = 16, "May" = 17, "June" = 15,
                                  "July"  = 18, "August" = 8,
                                  "September"  = 10, "October" = 12)) +
    labs(title = plot_title,
         x     = paste0("PC1 (", round(var_river_explained[1], 1), "%)"),
         y     = paste0("PC2 (", round(var_river_explained[2], 1), "%)"),
         color = "Watershed", shape = "Month") +
    theme_bw() +
    theme(axis.text    = element_text(size = 11),
          legend.title = element_text(size = 11),
          legend.text  = element_text(size = 11))
  
  cat("\n---", plot_title, "---\n")
  cat(sprintf("PC1 explains %.2f%% of the variance.\n", var_river_explained[1]))
  cat(sprintf("PC2 explains %.2f%% of the variance.\n", var_river_explained[2]))
  cat("\nVariable Loadings:\n")
  print(round(pca_river_model$rotation[, 1:2], 4))
  
  return(riverp)
}

# --- 4. Tributary and Pond PCA Function ---
run_pca_tribs <- function(data, site_filter, plot_title) {
  
  data_filtered <- data %>% filter(Site %in% site_filter)
  
  # Remove metadata and structurally unusable columns only
  PondTrib_clean <- data_filtered %>%
    select(-SampleID, -Month, -Site, -Location,
           -`TDS 0.5`, -`TDS 0.7`,-`Nitrite`, #Duplicated values represented by other variables
           -`DO ppm`, -`DO percent`, #Missing values
           -`Width`, -`Depth`, -`Macrophyte cover`, -`Tree cover`) %>% #Site level
    mutate(across(everything(),
                  ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))
  
  # --- VIF-based backward elimination ---
  cat("\n--- VIF Elimination (Trib/Pond PCA) ---\n")
  PondTrib_vif <- PondTrib_clean
  
  repeat {
    vif_model <- rda(PondTrib_vif, PondTrib_vif)
    vif_vals  <- vif.cca(vif_model)
    
    # Strip any backticks from variable names returned by vif.cca()
    names(vif_vals) <- gsub("`", "", names(vif_vals))
    
    cat("Current VIF values:\n")
    print(round(vif_vals, 2))
    
    if (max(vif_vals) <= 10) {
      cat("All VIF values below threshold — elimination complete.\n")
      break
    }
    
    worst_var <- names(which.max(vif_vals))
    cat(sprintf("Removing: %s (VIF = %.2f)\n", worst_var, max(vif_vals)))
    PondTrib_vif <- PondTrib_vif %>% select(-all_of(worst_var))
  }
  
  cat("\n--- Variables retained (Trib/Pond PCA) ---\n")
  print(names(PondTrib_vif))
  PondTrib_clean <- PondTrib_vif
  
  complete_rows       <- complete.cases(PondTrib_clean)
  PondTrib_clean      <- PondTrib_clean[complete_rows, ]
  pondtrib_data_clean <- data_filtered[complete_rows, ]
  
  pca_pond_model <- prcomp(PondTrib_clean, center = TRUE, scale. = TRUE)
  
  # --- Eigenvalue Summary ---
  eigenvalues_pond   <- pca_pond_model$sdev^2
  eigen_summary_pond <- data.frame(
    PC             = paste0("PC", seq_along(eigenvalues_pond)),
    Eigenvalue     = round(eigenvalues_pond, 4),
    Variance_pct   = round(eigenvalues_pond / sum(eigenvalues_pond) * 100, 2),
    Cumulative_pct = round(cumsum(eigenvalues_pond /
                                    sum(eigenvalues_pond) * 100), 2)
  )
  cat("\n--- Eigenvalue Summary (Trib/Pond PCA) ---\n")
  print(eigen_summary_pond)
  
  pca_pond_df           <- as.data.frame(pca_pond_model$x)
  pca_pond_df$Watershed <- as.factor(pondtrib_data_clean$Location)
  pca_pond_df$Site      <- pondtrib_data_clean$Site
  pca_pond_df$Month    <- factor(pondtrib_data_clean$Month,
                                  levels = c("April", "May", "June",
                                             "July", "August", "September",
                                             "October"))
  
  loadings_pond_scaled <- as.data.frame(pca_pond_model$rotation) %>%
    mutate(variable = rownames(.), PC1 = PC1 * 2, PC2 = PC2 * 2)
  
  var_pond_explained <- eigenvalues_pond / sum(eigenvalues_pond) * 100
  
  pca_pond_df <- pca_pond_df %>% filter(!is.na(Month))
  
  pondp <- ggplot(data = pca_pond_df,
                  aes(x = PC1, y = PC2, color = Watershed)) +
    geom_point(aes(shape = Month), alpha = 0.7, size = 4) +
    geom_text_repel(aes(label = Site), size = 3, max.overlaps = 15,
                    show.legend = FALSE) +
    geom_segment(data = loadings_pond_scaled,
                 aes(x = 0, y = 0, xend = PC1 * 3, yend = PC2 * 3),
                 arrow = arrow(length = unit(0.2, "cm")),
                 color = "black", linewidth = 1) +
    geom_text_repel(data = loadings_pond_scaled,
                    aes(x = PC1 * 3, y = PC2 * 3, label = variable),
                    color = "black", size = 5, max.overlaps = 100) +
    scale_color_manual(values = c("Watershed A" = "royalblue",
                                  "Watershed B" = "#009E73")) +
    scale_shape_manual(values = c("April" = 16, "May" = 17, "June" = 15,
                                  "July"  = 18, "August" = 8,
                                  "September"  = 10, "October" = 12)) +
    labs(title = plot_title,
         x     = paste0("PC1 (", round(var_pond_explained[1], 1), "%)"),
         y     = paste0("PC2 (", round(var_pond_explained[2], 1), "%)"),
         color = "Watershed", shape = "Month") +
    theme_bw() +
    theme(axis.text    = element_text(size = 11),
          legend.title = element_text(size = 11),
          legend.text  = element_text(size = 11))
  
  cat("\n---", plot_title, "---\n")
  cat(sprintf("PC1 explains %.2f%% of the variance.\n", var_pond_explained[1]))
  cat(sprintf("PC2 explains %.2f%% of the variance.\n", var_pond_explained[2]))
  cat("\nVariable Loadings:\n")
  print(round(pca_pond_model$rotation[, 1:2], 4))
  
  return(pondp)
}

# --- 5. Generate Plots ---
pca_rivers <- run_pca_rivers(wq_raw, main_river_sites, " ")
print(pca_rivers)

pca_tribs  <- run_pca_tribs(wq_raw, trib_pond_sites, " ")
print(pca_tribs)