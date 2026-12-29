###########################################################################
# Sugar maple: pseudopopulation, bootstrap coefficients and summary
###########################################################################

library(readr)
library(dplyr)

# ---------------------------------------------------------------------------
# 1. Read data
# ---------------------------------------------------------------------------
coef_df <- read_csv("1_Coefficients_Species_Uncertainty/coefficients_1.csv",
                    show_col_types = FALSE)   # bootstrap coefficients (a, b, c)
pseudo  <- read_csv("1_Coefficients_Species_Uncertainty/HacerSa.csv",
                    show_col_types = FALSE)   # pseudopopulation (dbh_1, BM_1)

str(coef_df)
str(pseudo)

# Published equation (Monteith 1979); DBH in mm
pub <- c(a = 5.248, b = -0.366, c = 0.008)

# Published biomass table (DBH in cm, biomass in kg)
Sugar_Monteith <- data.frame(
  location = "New York",
  source   = "Monteith 1979",
  dbh      = seq(from = 2.5, to = 55, by = 2.5),
  kg       = c(1, 6, 21, 45, 78, 121, 174, 236, 308, 389, 480, 580, 690, 809,
               937, 1076, 1223, 1380, 1547, 1723, 1909, 2104)
)

# ---------------------------------------------------------------------------
# 2. Figure: pseudopopulation and published curve
# ---------------------------------------------------------------------------
plot(pseudo$dbh_1, pseudo$BM_1,
     pch = 19, col = adjustcolor("#E6BE00", alpha.f = 0.05), cex = 1.2,
     xlab = "DBH (cm)", ylab = "Biomass (kg)",
     main = "Acer saccharum")
grid()

lines(Sugar_Monteith$dbh, Sugar_Monteith$kg, col = "red", lwd = 2)

legend("topleft",
       legend = c("Pseudo data", "Monteith 1979"),
       col    = c("#E6BE00", "red"),
       pch    = c(19, NA),
       lty    = c(NA, 1),
       bty    = "n")

# Save the figure (uncomment if needed)
# png("1_Coefficients_Species_Uncertainty/fig_pseudopopulation_AcerS.png",
#     width = 2000, height = 1500, res = 300)
# (repeat the plot code above)
# dev.off()

# ---------------------------------------------------------------------------
# 3. Summary of the bootstrap coefficients
# ---------------------------------------------------------------------------
# "correlative" is only an index, so it is not used
a  <- coef_df$aHacerSa
b  <- coef_df$bHacerSa
c_ <- coef_df$cHacerSa      # c_ so it does not hide the function c()

resumen <- data.frame(
  coefficient = c("a", "b", "c"),
  published   = unname(pub),
  mean        = c(mean(a), mean(b), mean(c_)),
  sd          = c(sd(a),   sd(b),   sd(c_)),
  P2.5        = c(quantile(a, 0.025), quantile(b, 0.025), quantile(c_, 0.025)),
  P50         = c(quantile(a, 0.5),   quantile(b, 0.5),   quantile(c_, 0.5)),
  P97.5       = c(quantile(a, 0.975), quantile(b, 0.975), quantile(c_, 0.975))
)
resumen$pct_dev_median <- (resumen$P50 - resumen$published) /
  abs(resumen$published) * 100

print(resumen, row.names = FALSE)

# ---------------------------------------------------------------------------
# 4. Biomass at a given DBH, one value per bootstrap row
# ---------------------------------------------------------------------------
# The equation uses DBH in mm, so cm * 10
dbh_cm <- 25.4
d  <- dbh_cm * 10
bm <- a + b * d + c_ * d^2          # 10,000 biomasses (kg)

mean(bm)
sd(bm)                               # allometric uncertainty (kg) at 25.4 cm
quantile(bm, c(0.025, 0.5, 0.975))
pub["a"] + pub["b"] * d + pub["c"] * d^2   # published equation at the same DBH

