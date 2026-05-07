library(tidyverse)
library(viridis)

# ── 1. Load Data (transposed format: Season & SiteID are columns) ─────────────
wq_data <- read.csv("WaterQualityData_transposed.csv",
                    check.names = FALSE, stringsAsFactors = FALSE,
                    fileEncoding = "UTF-8-BOM")

# Trim any whitespace from column names (e.g. "Conductivity " → "Conductivity")
names(wq_data) <- trimws(names(wq_data))

# ── 2. Reshape to long format ─────────────────────────────────────────────────
wq_long <- wq_data %>%
  filter(!is.na(Season), Season != "") %>%
  # Drop TDS columns
  select(-matches("^TDS")) %>%
  # Convert all parameter columns to character to allow pivot
  mutate(across(-c(Season, SiteID), as.character)) %>%
  pivot_longer(cols      = -c(Season, SiteID),
               names_to  = "Parameter",
               values_to = "Value") %>%
  mutate(Value = suppressWarnings(as.numeric(na_if(as.character(Value), "N/A"))),
         SiteID = str_squish(gsub("\\s*\\(.*?\\)", "", SiteID))) %>%
  filter(!is.na(Value))

# ── 3. Unit map — keys must match trimmed column names exactly ────────────────
unit_map <- c(
  "Nitrate"          = "Nitrate (mg/L)",
  "Phosphate"        = "Phosphate (mg/L)",
  "Conductivity"     = "Conductivity (µS/cm)",
  "Depth"            = "Depth (m)",
  "Width"            = "Width (m)",
  "Tree cover"       = "Tree cover (%)",
  "Macrophyte cover" = "Macrophyte cover (%)",
  "Temperature"      = "Temperature (°C)",
  "pH"               = "pH",
  "DO percent"       = "DO (%)",
  "DO ppm"           = "DO (mg/L)",
  "Nitrite"          = "Nitrite (mg/L)"
)

wq_long <- wq_long %>%
  mutate(
    Parameter_Unit = unit_map[Parameter],
    Season = factor(Season, levels = c("April","May","June","July",
                                       "August","September","October"))
  ) %>%
  filter(!is.na(Parameter_Unit))   # drop unmapped parameters

# ── 4. Site groups ────────────────────────────────────────────────────────────
site_set_ref  <- c("AT1", "AR2")
site_set_a    <- c("AR1", "AR2", "AR3", "AR4")
site_set_b    <- c("BR1", "BR2", "BR3", "BR4")
site_set_trib <- c("BT1", "BP1", "BP2", "BR2")

groups_map <- bind_rows(
  data.frame(SiteID = site_set_ref,  Watershed_Group = "Tributary A -> Outlet"),
  data.frame(SiteID = site_set_a,    Watershed_Group = "Main river A"),
  data.frame(SiteID = site_set_trib, Watershed_Group = "Tributary B and Ponds -> Outlet"),
  data.frame(SiteID = site_set_b,    Watershed_Group = "Main river B")
)

site_order <- c("AT1","AR1","AR2","AR3","AR4",
                "BT1","BP1","BP2","BR1","BR2","BR3","BR4")

wq_plot_data <- wq_long %>%
  inner_join(groups_map, by = "SiteID", relationship = "many-to-many") %>%
  mutate(
    SiteID = factor(SiteID, levels = site_order),
    Watershed_Group = factor(Watershed_Group,
                             levels = c("Tributary A -> Outlet",
                                        "Main river A",
                                        "Tributary B and Ponds -> Outlet",
                                        "Main river B"))
  )

# ── 5. Variable groups ────────────────────────────────────────────────────────
group1_vars <- unit_map[c("Phosphate","Conductivity","Nitrate")]
group2_vars <- unit_map[c("Depth","Width","Tree cover","Macrophyte cover")]
group3_vars <- unit_map[c("DO ppm","DO percent")]

# ── 6. Plotting function ──────────────────────────────────────────────────────
season_colours <- c(
  "April"     = "#5CB85C",
  "May"       = "#8FCC7A",
  "June"      = "#64B3D9",
  "July"      = "#1F7FAD",
  "August"    = "#4A90A4",
  "September" = "#F5A623",
  "October"   = "#C4640A"
)

plot_dense_grid <- function(data, vars, title, bold_site = NULL) {
  
  make_labels <- function(x) {
    lapply(x, function(label) {
      if (!is.null(bold_site) && label == bold_site)
        parse(text = paste0("bold('", label, "')"))[[1]]
      else
        label
    })
  }
  
  data %>%
    filter(Parameter_Unit %in% vars) %>%
    ggplot(aes(x = SiteID, y = Value, group = Season, color = Season)) +
    geom_line(linewidth = 0.6, alpha = 0.6) +
    geom_point(size = 2.2) +
    facet_grid(Parameter_Unit ~ Watershed_Group,
               scales = "free", switch = "both") +
    scale_x_discrete(labels = make_labels) +
    scale_color_manual(values = season_colours) +
    theme_bw() +
    labs(x = NULL, y = NULL, color = "Month") +
    theme(
      legend.position      = "right",
      strip.placement      = "outside",
      strip.background     = element_blank(),
      strip.text.y.left    = element_text(angle = 90, hjust = 0.5,
                                          size = 9,  face = "bold"),
      strip.text.x.bottom  = element_text(face = "bold", size = 10,
                                          margin = margin(t = 10)),
      axis.text.x          = element_text(angle = 45, hjust = 1),
      plot.title           = element_text(face = "bold")
    )
}

# ── 7. Generate and save plots ────────────────────────────────────────────────
wq_A <- wq_plot_data %>%
  filter(Watershed_Group %in% c("Tributary A -> Outlet", "Main river A"))

wq_B <- wq_plot_data %>%
  filter(Watershed_Group %in% c("Tributary B and Ponds -> Outlet", "Main river B"))

p1 <- plot_dense_grid(wq_A, group1_vars, "Watershed A — Chemistry", bold_site="AR2")
p2 <- plot_dense_grid(wq_B, group1_vars, "Watershed B — Chemistry", bold_site="BR2")
p3 <- plot_dense_grid(wq_A, group3_vars, bold_site="AR2")
p4 <- plot_dense_grid(wq_B, group3_vars, bold_site="BR2")

print(p1)
print(p2)
print(p3)
print(p4)
