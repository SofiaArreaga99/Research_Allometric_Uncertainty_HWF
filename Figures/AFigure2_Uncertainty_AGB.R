#Last Version# 

library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)

# Data
datos <- data.frame(
  Year = c(1970, 1981, 1991, 2001, 2011, 2021),
  MgC  = c(79.31, 71.24, 76.40, 83.99, 90.89, 94),
  Allometric_SD = c(1.61, 1.48, 1.77, 1.98, 2.25, 2.19),
  Sampling_SD   = c(1.93, 2.03, 2.19, 2.05, 1.98, 2.03),
  Allometric_CV = c(2.03, 2.08, 2.32, 2.36, 2.46, 2.32),
  Sampling_CV   = c(2.64, 2.76, 2.78, 2.38, 2.14, 2.13)
)

# Formato largo para panel superior
datos_long <- datos %>%
  select(Year, Allometric_CV, Sampling_CV) %>%
  pivot_longer(
    cols = c(Allometric_CV, Sampling_CV),
    names_to  = "Source",
    values_to = "Uncertainty_CV"
  ) %>%
  mutate(Source = recode(Source,
                         "Allometric_CV" = "Allometric Uncertainty",
                         "Sampling_CV"   = "Sampling error"
  ))

# Panel superior — CV con eje Y desde 0
p1 <- ggplot(datos_long, aes(x = Year, y = Uncertainty_CV, color = Source, shape = Source)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Allometric Uncertainty" = "#D55E00",
                                "Sampling error"      = "#0000FF")) +
  scale_shape_manual(values = c("Allometric Uncertainty" = 16,
                                "Sampling error"      = 17)) +
  scale_x_continuous(breaks = c(1970, 1981, 1991, 2001, 2011, 2021)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = expression(atop("Coefficient of", "variation (%)")),
       color = NULL, shape = NULL) +
  theme_classic(base_size = 13) +
  theme(
    legend.position   = c(0.75, 0.15),
    legend.background = element_blank(),
    axis.text.x       = element_blank(),
    axis.ticks.x      = element_blank()
  )

# Panel inferior — biomasa en barras con etiquetas enteras
p2 <- ggplot(datos, aes(x = Year, y = MgC)) +
  geom_col(fill = "forestgreen", alpha = 0.75, width = 6) +
  scale_x_continuous(breaks = c(1970, 1981, 1991, 2001, 2011, 2021)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  coord_cartesian(ylim = c(50, NA)) +
  labs(x = "Year", y = expression(atop("Aboveground Live", "Biomass Mg C ha"^-1*""))) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# Unir paneles
p1 / p2 + plot_layout(heights = c(1.5, 1))






