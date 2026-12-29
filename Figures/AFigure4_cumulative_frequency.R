###########################################################################
# Diameter distribution, stem density and cumulative-density figure
# (1981 vs 2021). Data are computed here from the raw tree files.
###########################################################################

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggh4x)
library(patchwork)

# ---------------------------------------------------------------------------
# 0. Settings
# ---------------------------------------------------------------------------
dir.create("Figures", showWarnings = FALSE)

# Plot areas (m2). Same design assumed in both years (same DBH minimums)
area_pole <- 202.343
area_saw  <- 809.372

species_order <- c("Eastern Hemlock", "Red Maple", "Sugar Maple",
                   "American Beech", "Red Spruce", "White Ash", "Yellow Birch")
sum_label     <- "Sum of all species"     # name of the last panel

okabe_ito      <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                    "#0072B2", "#D55E00", "#CC79A7")
species_colors <- setNames(okabe_ito, species_order)
all_colors     <- c(species_colors, setNames("gray30", sum_label))

class_levels <- c("10-15", "15-20", "20-25", "25-30", "30-35", "35-40", "40-45",
                  "45-50", "50-55", "55-60", "60-65", "65-70", "70-75", "75-80",
                  "80-85", "85-90", "90-95", "95-100", "100-105")
x_breaks <- c("10-15", "30-35", "50-55", "70-75", "90-95")

# ---------------------------------------------------------------------------
# 1. Read data
# ---------------------------------------------------------------------------
dataTrees1981 <- read_csv("4_General_Resources/data1981.csv")
dataTrees2021 <- read_csv("4_General_Resources/data2021.csv")
Code_SpEq     <- read_csv("4_General_Resources/Code_SpEq.csv")

# w = trees per hectare represented by each measured tree (49.4 POLE, 12.4 SAW)
prep_trees <- function(dat) {
  dat %>%
    filter(!is.na(DBHcm)) %>%
    mutate(w = ifelse(PlotSize == "POLE", 10000 / area_pole, 10000 / area_saw))
}

dataTrees1981 <- prep_trees(dataTrees1981)
dataTrees2021 <- prep_trees(dataTrees2021)

# ---------------------------------------------------------------------------
# 2. Diameter distribution (trees/ha by equation group and 5 cm class)
# ---------------------------------------------------------------------------
# Trees/ha per plot -> zeros for plots without the group/class -> mean over
# ALL plots. Without the zeros the density is inflated.
dist_by_year <- function(trees, yr) {
  max_class <- ceiling(max(trees$DBHcm) / 5) * 5
  
  plots_dbh <- trees %>%
    mutate(DBH_interval = cut(DBHcm,
                              breaks = seq(0, max_class, by = 5),
                              right = FALSE, include.lowest = TRUE,
                              labels = paste0(seq(0, max_class - 5, by = 5), "-",
                                              seq(5, max_class, by = 5))))
  
  all_plots <- unique(plots_dbh$Plot)
  cat(yr, "- number of plots:", length(all_plots), "\n")
  
  plots_dbh %>%
    group_by(Plot, Equation, DBH_interval) %>%
    summarise(trees_ha = sum(w), .groups = "drop") %>%
    complete(Plot = all_plots,
             nesting(Equation, DBH_interval),
             fill = list(trees_ha = 0)) %>%
    group_by(DBH_interval, Equation) %>%
    summarise(mean_trees_ha = mean(trees_ha),
              se_trees_ha   = sd(trees_ha) / sqrt(n()),
              n_plots       = n(),            # should equal the number of plots
              .groups = "drop") %>%
    left_join(Code_SpEq, by = "Equation") %>%
    filter(!is.na(DBH_interval)) %>%
    arrange(Equation, DBH_interval) %>%
    mutate(year = yr)
}

dbh_dis1981 <- dist_by_year(dataTrees1981, 1981)
dbh_dis2021 <- dist_by_year(dataTrees2021, 2021)

# Optional: keep the tables on disk
write_csv(dbh_dis1981, "Figures/diameter_distribution_by_species1981.csv")
write_csv(dbh_dis2021, "Figures/diameter_distribution_by_species2021.csv")

dbh_dis81_21 <- bind_rows(dbh_dis1981, dbh_dis2021) %>%
  mutate(DBH_interval = factor(DBH_interval, levels = class_levels))

sum(is.na(dbh_dis81_21$DBH_interval))     # should be 0 (no classes lost)

# Checks: total density per year and per group
dbh_dis81_21 %>% group_by(year) %>% summarise(total = sum(mean_trees_ha))  # ~322, ~468
dbh_dis81_21 %>% group_by(year, common_name) %>%
  summarise(density = sum(mean_trees_ha), .groups = "drop") %>%
  filter(common_name %in% species_order)

# ---------------------------------------------------------------------------
# 3. Cumulative trees per hectare
# ---------------------------------------------------------------------------
# Individual groups
dbh_cumulative <- dbh_dis81_21 %>%
  filter(common_name %in% species_order) %>%
  group_by(common_name, year) %>%
  arrange(DBH_interval, .by_group = TRUE) %>%
  mutate(cumulative_trees_ha = cumsum(mean_trees_ha)) %>%
  ungroup()

# Sum of the seven groups in each class (not the mean), then accumulate.
dbh_all <- dbh_dis81_21 %>%
  filter(common_name %in% species_order) %>%
  group_by(year, DBH_interval) %>%
  summarise(mean_trees_ha = sum(mean_trees_ha), .groups = "drop") %>%
  group_by(year) %>%
  arrange(DBH_interval, .by_group = TRUE) %>%
  mutate(cumulative_trees_ha = cumsum(mean_trees_ha),
         common_name = sum_label) %>%
  ungroup()

# Check: last value of each year should be ~322 (1981) and ~468 (2021)
dbh_all %>% group_by(year) %>% summarise(total = max(cumulative_trees_ha))

# arrange(year) so 1981 is drawn first and 2021 ends up on top
dbh_combined <- bind_rows(
  dbh_cumulative %>% mutate(panel = as.character(common_name)),
  dbh_all        %>% mutate(panel = sum_label)
) %>%
  mutate(panel = factor(panel, levels = c(species_order, sum_label)),
         year  = factor(year)) %>%
  arrange(year)

# Y limits: one common scale for the seven groups, a separate one for the sum
y_max_sp  <- ceiling(max(dbh_cumulative$cumulative_trees_ha) / 50) * 50
y_max_all <- ceiling(max(dbh_all$cumulative_trees_ha) / 100) * 100

# ---------------------------------------------------------------------------
# 4. Figure
# ---------------------------------------------------------------------------
p <- ggplot(dbh_combined,
            aes(x = DBH_interval, y = cumulative_trees_ha,
                color = common_name, linetype = year, linewidth = year,
                group = interaction(common_name, year))) +
  geom_line() +
  geom_point(aes(shape = year), size = 1.2) +
  ggh4x::facet_wrap2(~ panel, nrow = 2, scales = "free_y", axes = "all") +
  ggh4x::facetted_pos_scales(
    y = list(panel == sum_label ~ scale_y_continuous(limits = c(0, y_max_all)),
             panel != sum_label ~ scale_y_continuous(limits = c(0, y_max_sp)))
  ) +
  scale_x_discrete(breaks = x_breaks) +
  scale_color_manual(values = all_colors, breaks = species_order, name = "Species") +
  scale_linetype_manual(values = c("1981" = "dashed", "2021" = "solid")) +
  scale_linewidth_manual(values = c("1981" = 1.1, "2021" = 0.4)) +
  scale_shape_manual(values = c("1981" = 1, "2021" = 16)) +
  labs(x = "Diameter class (cm)",
       y = expression(paste("Cumulative trees ha"^"-1")),
       linetype = "Year", shape = "Year", linewidth = "Year") +
  theme_classic() +
  theme(axis.text.x       = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y       = element_text(size = 9),
        axis.title        = element_text(face = "bold"),
        axis.title.x      = element_text(margin = margin(t = 10)),
        strip.text        = element_text(size = 9, face = "bold.italic"),
        legend.position   = "bottom",
        legend.box        = "horizontal",
        legend.text      = element_text(size = 9, face = "italic"),
        legend.key.size  = unit(0.7, "lines"),
        legend.spacing.x = unit(0.2, "cm"),
        panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.5)) +
  guides(color     = guide_legend(nrow = 2),
         linetype  = guide_legend(nrow = 1),
         shape     = guide_legend(nrow = 1),
         linewidth = guide_legend(nrow = 1))

# Plot without legend + legend underneath
p_noleg <- p + theme(legend.position = "none")

get_legend <- function(plot) {
  g   <- ggplotGrob(plot + theme(legend.position = "bottom", legend.box = "horizontal"))
  leg <- which(sapply(g$grobs, function(x) x$name) == "guide-box")
  g$grobs[[leg]]
}
legend <- get_legend(p)

fig_cum <- p_noleg / wrap_elements(legend) + plot_layout(heights = c(20, 1))
fig_cum

ggsave("Figures/fig_cumulative_density_1981_2021.png", fig_cum,
       width = 10, height = 6.5, dpi = 300)



