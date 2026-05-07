library(tidyverse)

# --- 1. Load  data ---
invert_t <- read.csv("InvertData_transposed.csv", check.names = FALSE)

# --- 2. Calculate total abundance per sample ---
abundance_summary <- invert_t %>%
  mutate(Total_Abundance = rowSums(select(., -Season, -SiteID))) %>%
  select(Season, SiteID, Total_Abundance) %>%
  mutate(
    Log_Abundance  = log1p(Total_Abundance),
    Sqrt_Abundance  = sqrt(Total_Abundance)
  )

# --- 3.  Shapiro-Wilk tests  ---
sw_raw  <- shapiro.test(abundance_summary$Total_Abundance)
sw_log  <- shapiro.test(abundance_summary$Log_Abundance)

# --- 4. QQ Plots ---

# Raw
qqnorm(abundance_summary$Total_Abundance,
       main = "Raw Abundance",
       pch = 16, col = "royalblue")
qqline(abundance_summary$Total_Abundance, col = "red", lty = 2)
mtext(sprintf("Shapiro-Wilk: W = %.4f, p = %.4f", sw_raw$statistic, sw_raw$p.value),
      side = 3, line = 0.3, cex = 0.85,
      col = ifelse(sw_raw$p.value < 0.05, "black", "black"))

# Square Root
qqnorm(abundance_summary$Sqrt_Abundance,
       main = "Square Root Transformed",
       pch = 16, col = "royalblue")
qqline(abundance_summary$Sqrt_Abundance, col = "red", lty = 2)
mtext(sprintf("Shapiro-Wilk: W = %.4f, p = %.4f", sw_sqrt$statistic, sw_sqrt$p.value),
      side = 3, line = 0.3, cex = 0.85,
      col = ifelse(sw_sqrt$p.value < 0.05, "black", "black"))

# Log
qqnorm(abundance_summary$Log_Abundance,
       main = "Log Transformed",
       pch = 16, col = "royalblue")
qqline(abundance_summary$Log_Abundance, col = "red", lty = 2)
mtext(sprintf("Shapiro-Wilk: W = %.4f, p = %.4f", sw_log$statistic, sw_log$p.value),
      side = 3, line = 0.3, cex = 0.85,
      col = ifelse(sw_log$p.value < 0.05, "black", "black"))

#par(mfrow = c(1, 1), mar = c(5, 4, 4, 2))  # reset layout and margins

print(sw_log$statistic)