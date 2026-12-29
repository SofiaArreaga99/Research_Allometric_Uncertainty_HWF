###########################################################################
# Figure S4: bootstrap coefficients of Acer saccharum
# Histograms of a, b, c and relationships between coefficients
###########################################################################

library(readr)

# ---------------------------------------------------------------------------
# 1. Read data
# ---------------------------------------------------------------------------
HacerSa        <- read_csv("1_Coefficients_Species_Uncertainty/HacerSa.csv",
                           show_col_types = FALSE)
coefficients_1 <- read_csv("1_Coefficients_Species_Uncertainty/coefficients_1.csv",
                           show_col_types = FALSE)
par(mar = c(5, 5, 4, 2))   # abajo, izquierda, arriba, derecha

# Published coefficients (Monteith 1979), used for the dashed lines
pub <- c(a = 5.248, b = -0.366, c = 0.008)

# ---------------------------------------------------------------------------
# 2. Histograms of the coefficients (published value as dashed line)
# ---------------------------------------------------------------------------
hist(coefficients_1$aHacerSa,
     main = "Coefficient `a` Acer saccharum",
     xlab = "Coefficient a", ylab = "Frequency",
     col = "#FFD700", border = "white", breaks = 30,
     cex.main = 1.5, cex.lab = 1.2, cex.axis = 1)
abline(v = pub["a"], col = "#999999", lwd = 2, lty = 2)

hist(coefficients_1$bHacerSa,
     main = "Coefficient `b` Acer saccharum",
     xlab = "Coefficient b", ylab = "Frequency",
     col = "#999999", border = "white", breaks = 30,
     cex.main = 1.5, cex.lab = 1.2, cex.axis = 1)
abline(v = pub["b"], col = "#800080", lwd = 2, lty = 2)

hist(coefficients_1$cHacerSa,
     main = "Coefficient `c` Acer saccharum",
     xlab = "Coefficient c", ylab = "Frequency",
     col = "#CC79A7", border = "white", breaks = 30,
     cex.main = 1.5, cex.lab = 1.2, cex.axis = 1)
abline(v = pub["c"], col = "#0000FF", lwd = 2, lty = 2)

# ---------------------------------------------------------------------------
# 3. Relationships between coefficients
# ---------------------------------------------------------------------------

plot(aHacerSa ~ cHacerSa, data = coefficients_1,
     main = "Relationship between a and c",
     xlab = "Coefficient c ",
     ylab = "Coefficient a ",
     pch = 19, col = adjustcolor("#0072B2", alpha.f = 0.05),
     cex = 1, cex.lab = 1.2, cex.main = 1.3, bty = "l")

plot(aHacerSa ~ bHacerSa, data = coefficients_1,
     main = "Relationship between a and b",
     xlab = "Coefficient b ",
     ylab = "Coefficient a ",
     pch = 19, col = adjustcolor("#0072B2", alpha.f = 0.05),
     cex = 1, cex.lab = 1.2, cex.main = 1.3, bty = "l")

plot(bHacerSa ~ cHacerSa, data = coefficients_1,
     main = "Relationship between b and c",
     xlab = "Coefficient c ",
     ylab = "Coefficient b ",
     pch = 19, col = adjustcolor("#0072B2", alpha.f = 0.05),
     cex = 1, cex.lab = 1.2, cex.main = 1.3, bty = "l")



