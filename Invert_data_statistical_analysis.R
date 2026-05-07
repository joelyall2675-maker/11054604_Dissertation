library(tidyverse)
library(ggplot2)
if (!require("dunn.test")) install.packages("dunn.test")
library(dunn.test)

# --- 1. Load Transposed Data ---
invert_t <- read.csv("InvertData_transposed.csv", check.names = FALSE) %>%
  rename(Site = SiteID) %>%
  filter(str_squish(paste(Season, Site)) != "") %>%
  filter(!Site %in% c("AT1", "BT1", "BP1", "BP2"))

# --- 2. Define Family Groups ---
group_families <- list(
  "Abundance"     = c("Ephemeridae", "Heptageniidae", "Baetidae", "Ephemerillidae",
                      "Perlodidae", "Taeniopterygidae", "Leuctridae",
                      "Hydropsychidae", "Rhyacophilidae", "Glossomatidae",
                      "Limnephilidae", "Sericostomatidae", "Polycentropodidae",
                      "Athericidae", "Chironimidae", "Simuliidae", "Muscidae",
                      "Tipulidae", "Diptera sp.", "Sphaeriidae", "Lymnaeidae",
                      "Planorbidae (ramshorn)", "Planorbidae (limpet)", "Mollusca sp.",
                      "OLIGOCHAETA", "HIRUDINEA", "Calyopterygidae", "Dystiscidae (larvae)",
                      "Elmidae", "Corixidae"),
  "EPT"           = c("Ephemeridae", "Heptageniidae", "Baetidae", "Ephemerillidae",
                      "Perlodidae", "Taeniopterygidae", "Leuctridae",
                      "Hydropsychidae", "Rhyacophilidae", "Glossomatidae",
                      "Limnephilidae", "Sericostomatidae", "Polycentropodidae"),
  "Ephemeroptera" = c("Ephemeridae", "Heptageniidae", "Baetidae", "Ephemerillidae"),
  "Plecoptera"    = c("Perlodidae", "Taeniopterygidae", "Leuctridae"),
  "Trichoptera"   = c("Hydropsychidae", "Rhyacophilidae", "Glossomatidae",
                      "Limnephilidae", "Sericostomatidae", "Polycentropodidae"),
)

# --- 3. Shared Data Preparation Function ---
prepare_summary <- function(data, families) {
  data %>%
    mutate(across(-c(Season, Site), ~ replace_na(as.numeric(.), 0))) %>%
    mutate(
      Total_Abundance = rowSums(select(., -Season, -Site)),
      Group_Abundance = rowSums(select(., any_of(families))),
      Group_percent   = (Group_Abundance / Total_Abundance) * 100,
      Watershed       = paste("Watershed", substr(Site, 1, 1)),
      Season          = factor(Season, levels = c("April", "July", "October"))
    ) %>%
    select(Season, Site, Watershed, Group_percent) %>%
    filter(!is.na(Group_percent))
}

# --- 4. Watershed Analysis Function (Wilcoxon rank-sum) ---
run_watershed_analysis <- function(summary_df, group_label) {
  
  cat(sprintf("\n--- Watershed Analysis: %% %s ---\n", group_label))
  
  n_seasons            <- length(unique(summary_df$Season))
  bonferroni_threshold <- 0.05 / n_seasons
  
  wilcox_results <- summary_df %>%
    group_by(Season) %>%
    summarise(
      W_statistic = wilcox.test(
        Group_percent[Watershed == "Watershed A"],
        Group_percent[Watershed == "Watershed B"]
      )$statistic,
      p_value = wilcox.test(
        Group_percent[Watershed == "Watershed A"],
        Group_percent[Watershed == "Watershed B"]
      )$p.value,
      .groups = "drop"
    ) %>%
    mutate(
      Significant = ifelse(p_value < bonferroni_threshold, "Yes", "No"),
      Sig_label   = ifelse(p_value < bonferroni_threshold, "*", "ns")
    )
  
  cat(sprintf("Bonferroni-corrected threshold: %.4f\n", bonferroni_threshold))
  print(wilcox_results)
  
  sig_labels <- wilcox_results %>% select(Season, Sig_label, p_value)
  
  p_watershed <- ggplot(summary_df, 
                        aes(x = Season, y = Group_percent, fill = Watershed)) +
    geom_boxplot(alpha = 0.7, position = position_dodge(0.8)) +
    geom_point(aes(color = Watershed),
               position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8),
               size = 2, show.legend = FALSE) +
    geom_text(data = sig_labels,
              aes(x = Season,
                  y = max(summary_df$Group_percent, na.rm = TRUE) * 1.08,
                  label = paste0(Sig_label, " (p=", round(p_value, 3), ")")),
              inherit.aes = FALSE, size = 4, fontface = "bold") +
    scale_fill_manual(values  = c("Watershed A" = "royalblue",
                                  "Watershed B" = "#009E73")) +
    scale_color_manual(values = c("Watershed A" = "darkblue",
                                  "Watershed B" = "darkgreen")) +
    labs(title   = paste0("% ", group_label, ": Watershed Comparison by Season"),
         caption = paste0("Wilcoxon rank-sum, Bonferroni correction (α = ",
                          round(bonferroni_threshold, 4), ")"),
         x = "Season", y = paste0("% ", group_label), fill = "Watershed") +
    theme_bw() +
    theme(
      axis.text    = element_text(size = 12),
      axis.title   = element_text(size = 13, face = "bold"),
      legend.title = element_text(size = 12, face = "bold"),
      plot.caption = element_text(size = 10, hjust = 0)
    )
  
  return(p_watershed)
}

# --- 5. Seasonal Analysis Function (Kruskal-Wallis + Dunn) ---
run_seasonal_analysis <- function(summary_df, group_label) {
  
  cat(sprintf("\n--- Seasonal Analysis: %% %s ---\n", group_label))
  
  kw_test <- kruskal.test(Group_percent ~ Season, data = summary_df)
  
  cat(sprintf("Kruskal-Wallis: Chi-squared = %.4f, df = %d, p = %.4f\n",
              kw_test$statistic, kw_test$parameter, kw_test$p.value))
  
  if (kw_test$p.value < 0.05) {
    cat("\nKruskal-Wallis significant — running Dunn post-hoc test:\n")
    dunn.test(summary_df$Group_percent,
              summary_df$Season,
              method = "bonferroni",
              altp   = TRUE)
  } else {
    cat("\nKruskal-Wallis not significant — no post-hoc test required.\n")
  }
  
  kw_label <- sprintf("Kruskal-Wallis p = %.3f", kw_test$p.value)
  
  p_seasonal <- ggplot(summary_df, 
                       aes(x = Season, y = Group_percent, fill = Season)) +
    geom_boxplot(alpha = 0.7) +
    geom_point(position = position_jitter(width = 0.1),
               size = 2, show.legend = FALSE, color = "black", alpha = 0.5) +
    facet_wrap(~ Watershed) +
    labs(title    = paste0("% ", group_label, ": Seasonal Comparison by Watershed"),
         subtitle = kw_label,
         caption  = "Kruskal-Wallis with Dunn post-hoc (Bonferroni correction)",
         x = "Season", y = paste0("% ", group_label), fill = "Season") +
    theme_bw() +
    theme(
      axis.text    = element_text(size = 12),
      axis.title   = element_text(size = 13, face = "bold"),
      legend.title = element_text(size = 12, face = "bold"),
      strip.text   = element_text(size = 12, face = "bold"),
      plot.caption = element_text(size = 10, hjust = 0)
    )
  
  return(p_seasonal)
}

# --- 6. Run Both Analyses for All Groups ---
for (group_name in names(group_families)) {
  
  cat(sprintf("\n========================================\n"))
  cat(sprintf("  Group: %% %s\n", group_name))
  cat(sprintf("========================================\n"))
  
  summary_df <- prepare_summary(invert_t, group_families[[group_name]])
  
  p_watershed <- run_watershed_analysis(summary_df, group_name)
  p_seasonal  <- run_seasonal_analysis(summary_df, group_name)
  
  print(p_watershed)
  print(p_seasonal)
}