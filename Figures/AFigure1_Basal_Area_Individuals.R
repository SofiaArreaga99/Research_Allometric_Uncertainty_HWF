
###########################################################################
# Basal area and stem density per hectare, by species (2021 inventory)
# Output: Table 1 and Figure 1
###########################################################################

library(readr)
library(readxl)
library(dplyr)
library(ggplot2)
library(patchwork)

# ---------------------------------------------------------------------------
# 1. Read data
# ---------------------------------------------------------------------------
data2021_Trees_HA <- read_csv("4_General_Resources/data2021.csv")
SpeciesCode       <- read_excel("4_General_Resources/SpeciesCode.xlsx")

# ---------------------------------------------------------------------------
# 2. Basic checks on the raw data
# ---------------------------------------------------------------------------
colnames(data2021_Trees_HA)
summary(data2021_Trees_HA$DBHcm)   # minimum DBH measured (~11.7 cm)

# Plots, trees and DBH by plot size (should show only POLE and SAW)
data2021_Trees_HA %>%
  group_by(PlotSize) %>%
  summarise(plots    = n_distinct(Plot),
            trees    = n(),
            DBH_min  = min(DBHcm),
            DBH_mean = mean(DBHcm))

# ---------------------------------------------------------------------------
# 3. Plot design
# ---------------------------------------------------------------------------
# Total number of plots sampled. Plots with no trees of a given size class
# still count (they contribute zeros), so we divide by all plots.
n_plots <- n_distinct(data2021_Trees_HA$Plot)
cat("Number of plots:", n_plots, "\n")

area_pole <- 202.343   # m2 per plot, POLE
area_saw  <- 809.372   # m2 per plot, SAW

# ---------------------------------------------------------------------------
# 4. Basal area per tree (m2)
# ---------------------------------------------------------------------------
data2021_Trees_HA <- data2021_Trees_HA %>%
  mutate(BasalAream2 = pi * (DBHcm / 2)^2 / 10000)

# ---------------------------------------------------------------------------
# 5. Merge with species codes
# ---------------------------------------------------------------------------
# Trees whose species code is not in SpeciesCode are dropped by the merge,
# so check how many there are
anti_join(data2021_Trees_HA, SpeciesCode, by = c("Species" = "Code")) %>%
  count(Species)
BS_A_Sp <- merge(data2021_Trees_HA, SpeciesCode,
                 by.x = "Species", by.y = "Code") %>%
  rename(Equation = Equation.x, name_species = Species.y) %>%
  select(-Equation.y)

# ---------------------------------------------------------------------------
# 6. Per-hectare values
# ---------------------------------------------------------------------------
# value per ha = sum over all plots / (n_plots * area of one plot) * 10000
BS_A_Sp_grouped <- BS_A_Sp %>%
  group_by(name_species, Equation, PlotSize) %>%
  summarise(BasalA_m2   = sum(BasalAream2, na.rm = TRUE),
            Individuals = n(),
            .groups = "drop") %>%
  mutate(Area_total_m2  = n_plots * ifelse(PlotSize == "POLE", area_pole, area_saw),
         ConvFactor     = 10000 / Area_total_m2,
         BasalA_m2_ha   = BasalA_m2 * ConvFactor,
         Individuals_ha = Individuals * ConvFactor)

# Totals including the Noncommercial category
BS_A_Sp_grouped %>%
  summarise(BA_total_m2_ha   = sum(BasalA_m2_ha),
            Density_total_ha = sum(Individuals_ha))

# Summary by species (Noncommercial excluded)
BS_A_Sp_grouped_summary <- BS_A_Sp_grouped %>%
  filter(name_species != "Noncommercial") %>%
  group_by(name_species) %>%
  summarise(BasalA      = sum(BasalA_m2_ha, na.rm = TRUE),
            Individuals = sum(Individuals_ha, na.rm = TRUE))

# Plausibility check: expect roughly 20-40 m2/ha and a few hundred stems/ha
BS_A_Sp_grouped_summary %>%
  summarise(BA_total_m2_ha   = sum(BasalA),
            Density_total_ha = sum(Individuals))

# ---------------------------------------------------------------------------
# 7. Order species by basal area and save Table 1
# ---------------------------------------------------------------------------
species_order <- BS_A_Sp_grouped_summary %>%
  arrange(desc(BasalA)) %>%
  pull(name_species)

BS_A_Sp_grouped_summary <- BS_A_Sp_grouped_summary %>%
  mutate(name_species = factor(name_species, levels = species_order)) %>%
  arrange(name_species)

View(BS_A_Sp_grouped_summary)   # Table 1

write.csv(BS_A_Sp_grouped_summary, "Table1_BasalArea_StemDensity.csv",
          row.names = FALSE)

# ---------------------------------------------------------------------------
# 8. Figure 1
# ---------------------------------------------------------------------------
p1 <- ggplot(BS_A_Sp_grouped_summary, aes(name_species, BasalA)) +
  geom_col(fill = "forestgreen", alpha = 0.7) +
  labs(x = NULL, y = expression("Basal area (m"^2*" ha"^-1*")")) +
  theme_classic(base_size = 13) +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, face = "italic"),
        axis.title.y = element_text(color = "forestgreen", face = "bold", size = 15))

p2 <- ggplot(BS_A_Sp_grouped_summary, aes(name_species, Individuals)) +
  geom_col(fill = "steelblue", alpha = 0.7) +
  labs(x = NULL, y = expression("Stem density (ha"^-1*")")) +
  theme_classic(base_size = 13) +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, face = "italic"),
        axis.title.y = element_text(color = "steelblue", face = "bold", size = 15))

Figure1 <- p1 + p2
Figure1

ggsave("Figure1_BasalArea_StemDensity.png", Figure1,
       width = 10, height = 5, dpi = 300)
