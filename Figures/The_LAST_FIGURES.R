# ==============================================================================
# MASTER ANALYSIS SCRIPT: CUMULATIVE CARBON, SPECIES COMPOSITION, &
#                         ALLOMETRIC UNCERTAINTY (ANALYTICAL + 10,000 MC)
# Study Area: Huntington Wildlife Forest (1970, 1981, 1991, 2001, 2011, 2021)
# ==============================================================================

# 1. LIBRARIES
# ------------------------------------------------------------------------------
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggh4x)
library(patchwork)

# 2. CONFIGURATION, DIRECTORIES & PARAMETERS
# ------------------------------------------------------------------------------
data_dir <- "4_General_Resources"
coef_dir <- "1_Coefficients_Species_Uncertainty"
years    <- c(1970, 1981, 1991, 2001, 2011, 2021)

area_pole       <- 202.343
area_saw        <- 809.372
carbon_fraction <- 0.5

species_order <- c(
  "Eastern Hemlock", "Red Maple", "Sugar Maple", "American Beech",
  "Red Spruce", "White Ash", "Yellow Birch"
)

dbh_breaks <- seq(10, 105, by = 5)
dbh_labels <- paste0(dbh_breaks[-length(dbh_breaks)], "-", dbh_breaks[-1])

# Original deterministic coefficients (Monteith 1979)
coef_table <- tibble(
  Equation = 1:7,
  coef_a   = c(5.248, 9.370, 5.337, 6.137, 6.115, 6.018, 3.203),
  coef_b   = c(-0.366, -0.449, -0.326, -0.278, -0.360, -0.282, -0.234),
  coef_c   = c(0.008, 0.007, 0.007, 0.004, 0.006, 0.005, 0.006)
) %>% mutate(Equation = as.integer(Equation))

# Shared visual palettes and themes
year_linetypes <- c(
  "1970" = "solid", "1981" = "dashed", "1991" = "dotted",
  "2001" = "dotdash", "2011" = "longdash", "2021" = "twodash"
)
year_shapes <- c(
  "1970" = 16, "1981" = 17, "1991" = 15, "2001" = 18, "2011" = 3, "2021" = 8
)
year_colors <- c(
  "1970" = "#1B9E77", "1981" = "#D95F02", "1991" = "#7570B3",
  "2001" = "#E7298A", "2011" = "#66A61E", "2021" = "#E6AB02"
)
species_colors <- c(
  "Eastern Hemlock" = "#E41A1C", "Red Maple" = "#FF7F00", "Sugar Maple" = "#4DAF4A",
  "American Beech" = "#377EB8", "Red Spruce" = "#984EA3", "White Ash" = "#A65628",
  "Yellow Birch" = "#F781BF", "All species" = "black"
)
species_shapes <- c(
  "Eastern Hemlock" = 16, "Red Maple" = 17, "Sugar Maple" = 15, "American Beech" = 18,
  "Red Spruce" = 3, "White Ash" = 8, "Yellow Birch" = 4, "All species" = 1
)

scale_x_dbh <- scale_x_continuous(
  breaks = c(12.5, 32.5, 52.5, 72.5, 92.5),
  labels = c("10-15", "30-35", "50-55", "70-75", "90-95"),
  limits = c(10, 105)
)

base_theme <- theme_bw() +
  theme(
    strip.background = element_rect(fill = "grey95", color = "grey50"),
    strip.text       = element_text(face = "bold", size = 10),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y      = element_text(size = 8),
    axis.title       = element_text(size = 11),
    legend.position  = "bottom",
    legend.box       = "horizontal",
    panel.grid.minor = element_blank()
  )

# ==============================================================================
# PART A: ANALYTICAL TREE-LEVEL ALLOMETRIC UNCERTAINTY (phi' Sigma phi)
# ==============================================================================

allcoefficients <- read_csv(file.path(data_dir, "MergeCov_3.csv"), show_col_types = FALSE)

dbh_values   <- seq(2.5, 55, by = 0.25)
dbh_min_plot <- 10

species_coefficients <- list(
  "Sugar Maple"     = c("aHacerSa", "bHacerSa", "cHacerSa"),
  "Yellow Birch"    = c("aBetulaA", "bBetulaA", "cBetulaA"),
  "American Beech"  = c("aFagusG", "bFagusG", "cFagusG"),
  "Eastern Hemlock" = c("aTsuga", "bTsuga", "cTsuga"),
  "Red Maple"       = c("aHacerRu", "bHacerRu", "cHacerRu"),
  "Red Spruce"      = c("aPiceaRu", "bPiceaRu", "cPiceaRu"),
  "White Ash"       = c("aFraxinusA", "bFraxinusA", "cFraxinusA")
)

uncertainty_results <- lapply(names(species_coefficients), function(sp) {
  coefs <- allcoefficients[, species_coefficients[[sp]]]
  Sigma <- cov(coefs, use = "complete.obs")
  mu    <- colMeans(coefs, na.rm = TRUE)
  
  lapply(dbh_values, function(dbh) {
    dbh_mm  <- dbh * 10
    phi     <- c(1, dbh_mm, dbh_mm^2)
    var_bm  <- as.numeric(t(phi) %*% Sigma %*% phi)
    sd_bm   <- sqrt(max(var_bm, 0))
    mean_bm <- sum(phi * mu)
    
    tibble(
      Species         = sp,
      DBH             = dbh,
      Mean_biomass_kg = mean_bm,
      Uncertainty_SD  = sd_bm,
      Relative_SD_pct = if_else(mean_bm > 0, 100 * sd_bm / mean_bm, NA_real_)
    )
  }) %>% bind_rows()
}) %>%
  bind_rows() %>%
  mutate(Species = factor(Species, levels = species_order))

write_csv(uncertainty_results, "Table1_Tree_Level_Cov_Uncertainty.csv")

# --- FIGURE 1: TREE-LEVEL ALLOMETRIC UNCERTAINTY (RELATIVE % VS ABSOLUTE KG) ---
plot_sigma_df <- uncertainty_results %>%
  filter(DBH >= dbh_min_plot) %>%
  pivot_longer(c(Relative_SD_pct, Uncertainty_SD), names_to = "metric", values_to = "value") %>%
  mutate(
    metric = factor(
      metric,
      levels = c("Relative_SD_pct", "Uncertainty_SD"),
      labels = c(
        "A) Uncertainty per unit biomass (SD / mean, %)",
        "B) Absolute allometric uncertainty (SD, kg)"
      )
    )
  )

p_fig1_sigma <- ggplot(
  plot_sigma_df,
  aes(x = DBH, y = value, color = Species, linetype = Species)
) +
  geom_line(linewidth = 1.05) +
  facet_wrap(~ metric, nrow = 1, scales = "free_y") +
  scale_color_manual(values = species_colors[species_order]) +
  scale_linetype_manual(values = c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash", "1234")) +
  coord_cartesian(xlim = c(dbh_min_plot, 55)) +
  labs(
    x = "Diameter at breast height (cm)",
    y = NULL,
    color = "Species",
    linetype = "Species"
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "grey95", color = "grey50"),
    strip.text       = element_text(face = "bold", size = 10.5),
    axis.title       = element_text(face = "bold", size = 11),
    legend.position  = "bottom",
    legend.box       = "horizontal",
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

print(p_fig1_sigma)
ggsave("Fig1_Tree_Level_Allometric_Uncertainty_Sigma.png", p_fig1_sigma, width = 12, height = 5.5, dpi = 300)


# ==============================================================================
# PART B: STAND-LEVEL INVENTORY DATA & 10,000 MONTE CARLO SIMULATIONS
# ==============================================================================

Code_SpEq <- read_csv(file.path(data_dir, "Code_SpEq.csv"), show_col_types = FALSE) %>%
  mutate(Equation = as.integer(Equation))

trees_by_year <- setNames(
  lapply(years, function(yr) {
    read_csv(file.path(data_dir, paste0("data", yr, ".csv")), show_col_types = FALSE)
  }),
  as.character(years)
)

mc_list <- lapply(1:7, function(eq_id) {
  df <- read_csv(file.path(coef_dir, paste0("coefficients_", eq_id, ".csv")), show_col_types = FALSE) %>%
    select(where(is.numeric))
  as.matrix(df[, 1:3])
})
names(mc_list) <- as.character(1:7)

prep_trees <- function(trees) {
  trees %>%
    mutate(
      Equation = as.integer(Equation),
      PlotSize = toupper(trimws(as.character(PlotSize)))
    ) %>%
    left_join(coef_table, by = "Equation") %>%
    mutate(
      trees_ha = case_when(
        PlotSize == "POLE" ~ 10000 / area_pole,
        PlotSize == "SAW"  ~ 10000 / area_saw,
        TRUE ~ NA_real_
      ),
      DBHmm      = DBHcm * 10,
      biomass_kg = coef_a + coef_b * DBHmm + coef_c * DBHmm^2,
      biomass_ha = biomass_kg * trees_ha / 1000 * carbon_fraction
    )
}

trees_by_year <- lapply(trees_by_year, prep_trees)

# Deterministic cumulative carbon and tree density across plots
calc_cumulative_metric <- function(trees, yr, value_col, mean_col_name) {
  plot_class <- trees %>%
    filter(!is.na(DBHcm), DBHcm >= 10, DBHcm < 105, !is.na(.data[[value_col]])) %>%
    mutate(
      DBH_class = cut(
        DBHcm, breaks = dbh_breaks, labels = dbh_labels,
        right = FALSE, include.lowest = TRUE
      )
    ) %>%
    group_by(Plot, Equation, DBH_class) %>%
    summarise(val_ha = sum(.data[[value_col]], na.rm = TRUE), .groups = "drop")
  
  plot_cum <- expand_grid(
    Plot = unique(trees$Plot),
    Equation = coef_table$Equation,
    DBH_class = factor(dbh_labels, levels = dbh_labels)
  ) %>%
    left_join(plot_class, by = c("Plot", "Equation", "DBH_class")) %>%
    mutate(val_ha = replace_na(val_ha, 0)) %>%
    arrange(Plot, Equation, DBH_class) %>%
    group_by(Plot, Equation) %>%
    mutate(cum_plot = cumsum(val_ha)) %>%
    ungroup()
  
  sp_cum <- plot_cum %>%
    group_by(Equation, DBH_class) %>%
    summarise(
      !!mean_col_name := mean(cum_plot, na.rm = TRUE),
      plot_se_ha = sd(cum_plot, na.rm = TRUE) / sqrt(n()),
      .groups = "drop"
    ) %>%
    left_join(Code_SpEq, by = "Equation") %>%
    filter(common_name %in% species_order)
  
  all_cum <- plot_cum %>%
    group_by(Plot, DBH_class) %>%
    summarise(total_plot_cum = sum(cum_plot, na.rm = TRUE), .groups = "drop") %>%
    group_by(DBH_class) %>%
    summarise(
      !!mean_col_name := mean(total_plot_cum, na.rm = TRUE),
      plot_se_ha = sd(total_plot_cum, na.rm = TRUE) / sqrt(n()),
      .groups = "drop"
    ) %>%
    mutate(common_name = "All species")
  
  bind_rows(sp_cum, all_cum) %>%
    mutate(
      DBH_lower    = 10 + (as.integer(DBH_class) - 1) * 5,
      DBH_midpoint = DBH_lower + 2.5,
      year         = as.character(yr)
    )
}

dbh_combined <- lapply(
  names(trees_by_year),
  function(yr) calc_cumulative_metric(trees_by_year[[yr]], as.integer(yr), "biomass_ha", "cumulative_biomass_ha")
) %>%
  bind_rows() %>%
  mutate(
    common_name = factor(common_name, levels = c(species_order, "All species")),
    year        = factor(year, levels = as.character(years))
  )

freq_combined <- lapply(
  names(trees_by_year),
  function(yr) calc_cumulative_metric(trees_by_year[[yr]], as.integer(yr), "trees_ha", "cumulative_trees_ha")
) %>%
  bind_rows() %>%
  mutate(
    common_name = factor(common_name, levels = c(species_order, "All species")),
    year        = factor(year, levels = as.character(years))
  )

# Direct tree-by-tree Monte Carlo allometric uncertainty (10,000 runs)
calc_direct_mc_year <- function(trees, yr) {
  n_plots <- n_distinct(trees$Plot)
  
  valid_trees <- trees %>%
    filter(!is.na(DBHcm), DBHcm >= 10, DBHcm < 105, !is.na(trees_ha), Equation %in% 1:7) %>%
    mutate(
      DBH_class     = cut(DBHcm, breaks = dbh_breaks, labels = dbh_labels, right = FALSE, include.lowest = TRUE),
      DBHmm         = DBHcm * 10,
      factor_MgC_ha = (trees_ha / 1000 * carbon_fraction) / n_plots
    )
  
  sim_by_eq <- lapply(1:7, function(eq_id) {
    sub_trees <- valid_trees %>% filter(Equation == eq_id)
    coefs     <- mc_list[[as.character(eq_id)]]
    
    if (nrow(sub_trees) == 0) {
      mat_zero <- matrix(0, nrow = nrow(coefs), ncol = length(dbh_labels))
      colnames(mat_zero) <- dbh_labels
      return(mat_zero)
    }
    
    X_trees    <- cbind(1, sub_trees$DBHmm, sub_trees$DBHmm^2)
    bio_kg_mat <- X_trees %*% t(coefs)
    bio_ha_mat <- sweep(bio_kg_mat, 1, sub_trees$factor_MgC_ha, "*")
    
    class_mat <- sapply(dbh_labels, function(cl) {
      idx <- which(sub_trees$DBH_class == cl)
      if (length(idx) == 0) return(rep(0, nrow(coefs)))
      colSums(bio_ha_mat[idx, , drop = FALSE])
    })
    
    t(apply(class_mat, 1, cumsum))
  })
  names(sim_by_eq) <- as.character(1:7)
  
  res_sp <- lapply(1:7, function(eq_id) {
    mat <- sim_by_eq[[as.character(eq_id)]]
    tibble(
      Equation    = eq_id,
      DBH_class   = factor(dbh_labels, levels = dbh_labels),
      mc_mean_ha  = colMeans(mat),
      allom_sd_ha = apply(mat, 2, sd),
      allom_q025  = apply(mat, 2, quantile, probs = 0.025),
      allom_q975  = apply(mat, 2, quantile, probs = 0.975)
    )
  }) %>%
    bind_rows() %>%
    left_join(Code_SpEq, by = "Equation") %>%
    filter(common_name %in% species_order)
  
  mat_all <- Reduce("+", sim_by_eq)
  res_all <- tibble(
    common_name = "All species",
    DBH_class   = factor(dbh_labels, levels = dbh_labels),
    mc_mean_ha  = colMeans(mat_all),
    allom_sd_ha = apply(mat_all, 2, sd),
    allom_q025  = apply(mat_all, 2, quantile, probs = 0.025),
    allom_q975  = apply(mat_all, 2, quantile, probs = 0.975)
  )
  
  bind_rows(res_sp, res_all) %>%
    mutate(
      DBH_lower    = 10 + (as.integer(DBH_class) - 1) * 5,
      DBH_midpoint = DBH_lower + 2.5,
      year         = as.character(yr)
    )
}

allom_uncertainty <- lapply(
  names(trees_by_year),
  function(yr) calc_direct_mc_year(trees_by_year[[yr]], as.integer(yr))
) %>%
  bind_rows() %>%
  mutate(
    common_name    = factor(common_name, levels = c(species_order, "All species")),
    year           = factor(year, levels = as.character(years)),
    allom_cv_pct   = if_else(mc_mean_ha > 0, (allom_sd_ha / mc_mean_ha) * 100, NA_real_),
    allom_ci95_pct = if_else(mc_mean_ha > 0, ((allom_q975 - allom_q025) / (2 * mc_mean_ha)) * 100, NA_real_)
  )

# 100% scaled proportions
forest_total_by_year <- dbh_combined %>%
  filter(common_name == "All species") %>%
  group_by(year) %>%
  summarise(forest_total_yr = max(cumulative_biomass_ha, na.rm = TRUE), .groups = "drop")

dbh_prop_100 <- dbh_combined %>%
  left_join(forest_total_by_year, by = "year") %>%
  group_by(year, common_name) %>%
  mutate(
    total_species_yr = max(cumulative_biomass_ha, na.rm = TRUE),
    cum_pct_species  = if_else(total_species_yr > 0, (cumulative_biomass_ha / total_species_yr) * 100, 0),
    cum_pct_forest   = if_else(forest_total_yr > 0, (cumulative_biomass_ha / forest_total_yr) * 100, 0)
  ) %>%
  ungroup()

# Export stand-level master tables
master_table <- dbh_combined %>%
  left_join(
    allom_uncertainty %>%
      select(common_name, year, DBH_class, mc_mean_ha, allom_sd_ha, allom_q025, allom_q975, allom_cv_pct, allom_ci95_pct),
    by = c("common_name", "year", "DBH_class")
  ) %>%
  left_join(
    dbh_prop_100 %>% select(common_name, year, DBH_class, cum_pct_species, cum_pct_forest),
    by = c("common_name", "year", "DBH_class")
  )

write_csv(master_table, "Table2_Master_Carbon_Allometric_Uncertainty_1970_2021.csv")
write_csv(freq_combined, "Table3_Master_Tree_Density_1970_2021.csv")

# ==============================================================================
# PART C: STAND-LEVEL FIGURES (FIGURES 2 TO 6)
# ==============================================================================

# --- FIGURE 2: CUMULATIVE ABOVEGROUND CARBON (Mg C ha^-1) ---
p_fig2_carbon <- ggplot(
  dbh_combined,
  aes(x = DBH_midpoint, y = cumulative_biomass_ha, color = common_name,
      linetype = year, shape = year, group = interaction(common_name, year))
) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 1.6) +
  geom_vline(xintercept = 55, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  facet_wrap2(~ common_name, scales = "free_y", ncol = 4, axes = "all") +
  scale_color_manual(values = species_colors) +
  scale_linetype_manual(values = year_linetypes) +
  scale_shape_manual(values = year_shapes) +
  scale_x_dbh +
  labs(
    x = "DBH class (cm)",
    y = expression(atop("Mean cumulative aboveground carbon", "(Mg C ha"^{-1}*")")),
    color = "Species", linetype = "Inventory year", shape = "Inventory year"
  ) +
  base_theme +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

print(p_fig2_carbon)
ggsave("Fig2_Cumulative_Carbon_MgHa.png", p_fig2_carbon, width = 14, height = 9, dpi = 300)

# --- FIGURE 3: CUMULATIVE TREE DENSITY (trees ha^-1) ---
p_fig3_freq <- ggplot(
  freq_combined,
  aes(x = DBH_midpoint, y = cumulative_trees_ha, color = common_name,
      linetype = year, shape = year, group = interaction(common_name, year))
) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 1.6) +
  geom_vline(xintercept = 55, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  facet_wrap2(~ common_name, scales = "free_y", ncol = 4, axes = "all") +
  scale_color_manual(values = species_colors) +
  scale_linetype_manual(values = year_linetypes) +
  scale_shape_manual(values = year_shapes) +
  scale_x_dbh +
  labs(
    x = "DBH class (cm)",
    y = expression(atop("Cumulative tree density", "(trees ha"^{-1}*")")),
    color = "Species", linetype = "Inventory year", shape = "Inventory year"
  ) +
  base_theme +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

print(p_fig3_freq)
ggsave("Fig3_Cumulative_Tree_Density.png", p_fig3_freq, width = 14, height = 9, dpi = 300)

# --- FIGURE 4: SPECIES COMPOSITION BY YEAR (% OF TOTAL FOREST CARBON) ---
p_fig4_comp_year <- ggplot(
  dbh_prop_100 %>% filter(common_name != "All species"),
  aes(x = DBH_midpoint, y = cum_pct_forest, color = common_name,
      shape = common_name, group = common_name)
) +
  geom_line(linewidth = 0.8, alpha = 0.9) +
  geom_point(size = 1.7) +
  geom_vline(xintercept = 55, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  facet_wrap2(~ year, ncol = 3, axes = "all") +
  scale_color_manual(values = species_colors) +
  scale_shape_manual(values = species_shapes) +
  scale_y_continuous(limits = c(0, NA), breaks = seq(0, 40, by = 5), labels = function(x) paste0(x, "%")) +
  scale_x_dbh +
  labs(
    x = "DBH class (cm)",
    y = expression(atop("Cumulative carbon composition", "(% of total forest carbon)")),
    color = "Species", shape = "Species"
  ) +
  base_theme +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

print(p_fig4_comp_year)
ggsave("Fig4_Species_Composition_Pct_By_Year.png", p_fig4_comp_year, width = 13, height = 8, dpi = 300)

# --- FIGURE 5: 100% SCALED DIAMETER DISTRIBUTION BY SPECIES ---
p_fig5_struct_species <- ggplot(
  dbh_prop_100,
  aes(x = DBH_midpoint, y = cum_pct_species, color = year,
      linetype = year, shape = year, group = interaction(common_name, year))
) +
  geom_line(linewidth = 0.65, alpha = 0.9) +
  geom_point(size = 1.4) +
  geom_vline(xintercept = 55, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  facet_wrap2(~ common_name, ncol = 4, axes = "all") +
  scale_color_manual(values = year_colors) +
  scale_linetype_manual(values = year_linetypes) +
  scale_shape_manual(values = year_shapes) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 20), labels = function(x) paste0(x, "%")) +
  scale_x_dbh +
  labs(
    x = "DBH class (cm)",
    y = expression(atop("Cumulative carbon distribution", "(% of species total)")),
    color = "Inventory year", linetype = "Inventory year", shape = "Inventory year"
  ) +
  base_theme +
  guides(color = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))

print(p_fig5_struct_species)
ggsave("Fig5_Species_Structure_100pct_By_Species.png", p_fig5_struct_species, width = 14, height = 8.5, dpi = 300)

# --- FIGURE 6: COMBINED RELATIVE (%) VS ABSOLUTE (Mg C ha^-1) UNCERTAINTY ---
p_uncert_rel <- ggplot(
  allom_uncertainty %>% filter(!is.na(allom_cv_pct)),
  aes(x = DBH_midpoint, y = allom_cv_pct, color = common_name,
      shape = common_name, group = common_name)
) +
  geom_line(aes(linewidth = ifelse(common_name == "All species", 1.2, 0.75)), alpha = 0.9) +
  scale_linewidth_identity() +
  geom_point(size = 1.5) +
  geom_vline(xintercept = 55, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  facet_wrap2(~ year, ncol = 3, axes = "all") +
  scale_color_manual(values = species_colors) +
  scale_shape_manual(values = species_shapes) +
  scale_x_dbh +
  labs(
    title = "A) Relative allometric uncertainty (%)",
    x = "DBH class (cm)",
    y = expression(atop("Allometric uncertainty (CV)", "(% of cumulative carbon)")),
    color = "Species", shape = "Species"
  ) +
  base_theme +
  theme(
    plot.title  = element_text(face = "bold", size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7)
  ) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

p_uncert_abs <- ggplot(
  allom_uncertainty %>% filter(!is.na(allom_sd_ha)),
  aes(x = DBH_midpoint, y = allom_sd_ha, color = common_name,
      shape = common_name, group = common_name)
) +
  geom_line(aes(linewidth = ifelse(common_name == "All species", 1.2, 0.75)), alpha = 0.9) +
  scale_linewidth_identity() +
  geom_point(size = 1.5) +
  geom_vline(xintercept = 55, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  facet_wrap2(~ year, ncol = 3, axes = "all") +
  scale_color_manual(values = species_colors) +
  scale_shape_manual(values = species_shapes) +
  scale_x_dbh +
  labs(
    title = "B) Absolute allometric uncertainty (Mg C ha⁻¹)",
    x = "DBH class (cm)",
    y = expression(atop("Allometric uncertainty (SD)", "(Mg C ha"^{-1}*")")),
    color = "Species", shape = "Species"
  ) +
  base_theme +
  theme(
    plot.title  = element_text(face = "bold", size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7)
  ) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

p_fig6_combined <- (p_uncert_rel | p_uncert_abs) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.box      = "horizontal"
  )

print(p_fig6_combined)
ggsave("Fig6_Combined_Relative_vs_Absolute_Uncertainty.png", p_fig6_combined, width = 18, height = 8, dpi = 300)

    