library(tidyverse)
library(ggplot2)
if (!require("dunn.test")) install.packages("dunn.test")
library(dunn.test)

# --- 1. Load and Reshape WHPT Data ---
whpt_raw <- read.csv("Invert_WHPT_ASPT.csv", check.names = FALSE)
colnames(whpt_raw)[1] <- "Metric"

whpt_long <- whpt_raw %>%
  mutate(across(-Metric, as.character)) %>%
  pivot_longer(cols = -Metric, names_to = "SampleID", values_to = "Value") %>%
  mutate(
    Value     = as.numeric(na_if(na_if(Value, "#DIV/0!"), "0")),
    SampleID  = str_squish(gsub("\\s*\\(.*?\\)", "", SampleID))
  ) %>%
  pivot_wider(names_from = Metric, values_from = Value) %>%
  extract(SampleID, into = c("Season", "Site"),
          regex = "([A-Za-z]+)\\s+([A-Z]{2}\\d+)",
          remove = FALSE) %>%
  mutate(
    Watershed = paste("Watershed", substr(Site, 1, 1)),
    Season    = factor(Season, levels = c("April", "July", "October"))
  ) %>%
  # Remove tributary and pond sites
  filter(!Site %in% c("AT1", "BT1", "BP1", "BP2")) %>%
  filter(!is.na(Season), !is.na(Site))

cat("\n--- WHPT Data Preview ---\n")
print(whpt_long)

# --- 2. Watershed Analysis Function (Wilcoxon rank-sum) ---
run_watershed_analysis <- function(data, metric_col, metric_label) {
  
  cat(sprintf("\n========================================\n"))
  cat(sprintf("  Watershed Analysis: %s\n", metric_label))
  cat(sprintf("========================================\n"))
  
  summary_df <- data %>%
    select(Season, Site, Watershed, Value = all_of(metric_col)) %>%
    filter(!is.na(Value))
  
  n_seasons            <- length(unique(summary_df$Season))
  bonferroni_threshold <- 0.05 / n_seasons
  
  wilcox_results <- summary_df %>%
    group_by(Season) %>%
    summarise(
      W_statistic = wilcox.test(
        Value[Watershed == "Watershed A"],
        Value[Watershed == "Watershed B"]
      )$statistic,
      p_value = wilcox.test(
        Value[Watershed == "Watershed A"],
        Value[Watershed == "Watershed B"]
      )$p.value,
      .groups = "drop"
    ) %>%
    mutate(
      Significant = ifelse(p_value < bonferroni_threshold, "Yes", "No"),
      Sig_label   = ifelse(p_value < bonferroni_threshold, "*", "ns")
    )
  
  cat(sprintf("Bonferroni-corrected threshold: %.4f\n", bonferroni_threshold))
  print(wilcox_results)
  
  # Reportable values for significant results
  cat("\n--- Reportable Values ---\n")
  wilcox_results %>%
    filter(Significant == "Yes") %>%
    rowwise() %>%
    mutate(
      n_A    = sum(summary_df$Watershed == "Watershed A" & summary_df$Season == Season),
      n_B    = sum(summary_df$Watershed == "Watershed B" & summary_df$Season == Season),
      Report = sprintf("Season: %s | W = %.1f | n_A = %d | n_B = %d | p = %.3f",
                       Season, W_statistic, n_A, n_B, p_value)
    ) %>%
    pull(Report) %>%
    cat(sep = "\n")
  
  sig_labels <- wilcox_results %>% select(Season, Sig_label, p_value)
  
  p <- ggplot(summary_df, aes(x = Season, y = Value, fill = Watershed)) +
    geom_boxplot(alpha = 0.7, position = position_dodge(0.8)) +
    geom_point(aes(color = Watershed),
               position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8),
               size = 2, show.legend = FALSE) +
    geom_text(data = sig_labels,
              aes(x = Season,
                  y = max(summary_df$Value, na.rm = TRUE) * 1.08,
                  label = paste0(Sig_label, " (p=", round(p_value, 3), ")")),
              inherit.aes = FALSE, size = 4, fontface = "bold") +
    scale_fill_manual(values  = c("Watershed A" = "royalblue",
                                  "Watershed B" = "#009E73")) +
    scale_color_manual(values = c("Watershed A" = "darkblue",
                                  "Watershed B" = "darkgreen")) +
    labs(title   = paste0(metric_label, ": Watershed Comparison by Season"),
         caption = paste0("Wilcoxon rank-sum, Bonferroni correction (α = ",
                          round(bonferroni_threshold, 4), ")"),
         x = "Season", y = metric_label, fill = "Watershed") +
    theme_bw() +
    theme(
      axis.text    = element_text(size = 12),
      axis.title   = element_text(size = 13, face = "bold"),
      legend.title = element_text(size = 12, face = "bold"),
      plot.caption = element_text(size = 10, hjust = 0)
    )
  
  return(p)
}

# --- 3. Seasonal Analysis Function (Kruskal-Wallis + Dunn) ---
run_seasonal_analysis <- function(data, metric_col, metric_label) {
  
  cat(sprintf("\n========================================\n"))
  cat(sprintf("  Seasonal Analysis: %s\n", metric_label))
  cat(sprintf("========================================\n"))
  
  summary_df <- data %>%
    select(Season, Site, Watershed, Value = all_of(metric_col)) %>%
    filter(!is.na(Value))
  
  kw_test <- kruskal.test(Value ~ Season, data = summary_df)
  
  cat(sprintf("Kruskal-Wallis: H(%d) = %.4f, p = %.4f\n",
              kw_test$parameter, kw_test$statistic, kw_test$p.value))
  
  if (kw_test$p.value < 0.05) {
    cat("\nKruskal-Wallis significant — running Dunn post-hoc test:\n")
    dunn.test(summary_df$Value,
              summary_df$Season,
              method = "bonferroni",
              altp   = TRUE)
  } else {
    cat("\nKruskal-Wallis not significant — no post-hoc test required.\n")
  }
  
  kw_label <- sprintf("Kruskal-Wallis p = %.3f", kw_test$p.value)
  
  p <- ggplot(summary_df, aes(x = Season, y = Value, fill = Season)) +
    geom_boxplot(alpha = 0.7) +
    geom_point(position = position_jitter(width = 0.1),
               size = 2, show.legend = FALSE, color = "black", alpha = 0.5) +
    facet_wrap(~ Watershed) +
    labs(title    = paste0(metric_label, ": Seasonal Comparison by Watershed"),
         subtitle = kw_label,
         caption  = "Kruskal-Wallis with Dunn post-hoc (Bonferroni correction)",
         x = "Season", y = metric_label, fill = "Season") +
    theme_bw() +
    theme(
      axis.text    = element_text(size = 12),
      axis.title   = element_text(size = 13, face = "bold"),
      legend.title = element_text(size = 12, face = "bold"),
      strip.text   = element_text(size = 12, face = "bold"),
      plot.caption = element_text(size = 10, hjust = 0)
    )
  
  return(p)
}

# --- 4. Define Metrics to Analyse ---
metrics <- list(
  "WHPT N-Taxa"                  = "WHPT N-Taxa",
  "Abundance related WHPT ASPT"  = "Abundance related WHPT ASPT"
)

# --- 5. Run Both Analyses for All Metrics ---
for (metric_name in names(metrics)) {
  
  p_watershed <- run_watershed_analysis(whpt_long, metrics[[metric_name]], metric_name)
  p_seasonal  <- run_seasonal_analysis(whpt_long,  metrics[[metric_name]], metric_name)
  
  print(p_watershed)
  print(p_seasonal)
}