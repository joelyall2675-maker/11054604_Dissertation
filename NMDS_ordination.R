library(vegan)
library(tidyverse)
library(ggrepel)
library(data.table)

# --- 1. Load Transposed Invertebrate Data ---
invert_raw <- read.csv("InvertData_transposed.csv", check.names = FALSE)
invert_raw <- invert_raw %>% rename(Site = SiteID)

# Create SampleID from Season + Site, then set as rownames
com_mat <- invert_raw %>%
  mutate(SampleID = str_squish(paste(Season, Site))) %>%
  select(-Season, -Site) %>%
  filter(SampleID != "")  %>% 
  column_to_rownames("SampleID") %>%
  mutate(across(everything(), ~ replace_na(as.numeric(.), 0)))

# --- 2. Load and Clean Water Quality Data ---
wq_raw <- read.csv("WaterQualityData.csv", check.names = FALSE)
colnames(wq_raw)[1] <- "Parameter"

env_mat <- wq_raw %>%
  select(Parameter, matches("^(April|May|June|July|August|Sept|October)")) %>%
  mutate(across(-Parameter, as.character)) %>%
  pivot_longer(cols = -Parameter, names_to = "SampleID", values_to = "Value") %>%
  mutate(Value = as.numeric(na_if(Value, "N/A")),
         SampleID = str_squish(gsub("\\s*\\(.*?\\)", "", SampleID))) %>%
  pivot_wider(names_from = Parameter, values_from = Value) %>%
  column_to_rownames("SampleID")

# --- 3. Alignment and Filtering ---
common_samples <- intersect(rownames(com_mat), rownames(env_mat))
com_mat_final  <- com_mat[common_samples, ]
env_mat_final  <- env_mat[common_samples, ]

valid_rows     <- rowSums(com_mat_final) > 0
com_mat_final  <- com_mat_final[valid_rows, ]
env_mat_final  <- env_mat_final[valid_rows, ]

# --- 4. Extract Watershed Metadata from SampleIDs ---
sample_meta <- data.frame(SampleID = rownames(com_mat_final)) %>%
  extract(SampleID, into = c("Season", "Site"),
          regex = "([A-Za-z]+)\\s+([A-Z]{2}\\d+)",
          remove = FALSE) %>%
  mutate(Watershed = paste("Watershed", substr(Site, 1, 1)))

# --- 5. Run NMDS ---
Watershed.mds <- metaMDS(comm = com_mat_final, distance = "bray",
                         trace = FALSE, autotransform = FALSE)
plot(Watershed.mds$points)

# --- 6. Build MDS Dataframe ---
MDS_xy_Watershed <- data.frame(Watershed.mds$points)

MDS_xy_Watershed$Watershed <- sample_meta$Watershed[match(rownames(MDS_xy_Watershed),
                                                          sample_meta$SampleID)]
MDS_xy_Watershed$SampleID  <- sample_meta$Site[match(rownames(MDS_xy_Watershed),
                                                     sample_meta$SampleID)]
MDS_xy_Watershed$Season    <- sample_meta$Season[match(rownames(MDS_xy_Watershed),
                                                       sample_meta$SampleID)]

# --- 7. Compute Convex Hulls ---
setDT(MDS_xy_Watershed)

convex_hulls <- MDS_xy_Watershed[, {
  chull_idx <- chull(MDS1, MDS2)
  data.table(MDS1 = MDS1[chull_idx], MDS2 = MDS2[chull_idx], Watershed = Watershed[1])
}, by = .(Watershed)]

convex_hulls <- convex_hulls[, .(MDS1, MDS2, Watershed)]
stress_value <- sprintf("%.3f", Watershed.mds$stress)

# --- 8. Poster Theme ---
poster_theme <- theme_bw() +
  theme(
    axis.text        = element_text(size = 16),
    axis.title       = element_text(size = 18),
    legend.text      = element_text(size = 14),
    legend.title     = element_text(size = 16),
    #plot.title       = element_text(size = 20, face = "bold"),
    #plot.subtitle    = element_text(size = 16),
    strip.text       = element_text(size = 16, face = "bold"),
    legend.position  = "right",
    panel.spacing    = unit(1.5, "lines")
  )

# --- 9. Plot ---
ggplot(data = MDS_xy_Watershed, aes(MDS1, MDS2, color = Watershed)) +
  geom_polygon(data = convex_hulls, aes(x = MDS1, y = MDS2, fill = Watershed),
               color = "black", alpha = 0.1, size = 0.75) +
  geom_point(aes(shape = Season), size = 5) +
  geom_text_repel(aes(label = SampleID), size = 5,
                  max.overlaps = 15, box.padding = 0.5,
                  point.padding = 0.3, show.legend = FALSE) +
  scale_color_manual(values = c("Watershed A" = "#4169E1", "Watershed B" = "#009E73")) +
  scale_fill_manual(values  = c("Watershed A" = "#4169E1", "Watershed B" = "#009E73")) +
  scale_shape_manual(values = c("April" = 16, "July" = 17, "October" = 15)) +
  labs(
       #title = " ",
       subtitle = paste("Stress =", stress_value),
       x = "NMDS 1", y = "NMDS 2",
       color = "Watershed", fill = "Watershed", shape = "Season") +
  poster_theme

# --- 10. PERMANOVA ---

cat("\n--- Nested PERMANOVA ---\n")

watershed_permanova <- adonis2(com_mat_final ~ Watershed, 
                            data = sample_meta, 
                            strata = sample_meta$Site, 
                            method = "bray", permutations = 999)
print(watershed_permanova)

season_permanova <- adonis2(com_mat_final ~ Season, 
                               data = sample_meta, 
                               strata = sample_meta$Site, 
                               method = "bray", permutations = 999)
print(season_permanova)