# =============================================================================
# SIMULACIÓN ALOMÉTRICA COMPLETA (una sola corrida por especie, sin semillas
# múltiples). Exporta pseudopoblaciones + coeficientes y genera los gráficos.
# =============================================================================
library(readr)
library(dplyr)

output_dir <- "1_Coefficients_Species_Uncertainty"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# FUNCIÓN 1: run_allometric_simulation
# Simula la pseudopoblación, elige el nivel de ruido cuyo R2 se parece más al
# publicado y hace el bootstrap (muestreo ponderado Weibull) de a, b, c.
# Con save_files = TRUE escribe:
#   <output_dir>/<prefix>.csv               -> pseudopoblación (dbh en cm, BM)
#   <output_dir>/coefficients_<prefix>.csv  -> coeficientes del bootstrap
# =============================================================================
run_allometric_simulation <- function(species_name,
                                      coeff_prefix,
                                      seed,
                                      rsqp,
                                      minDBH_cm,
                                      maxDBH_cm,
                                      a, b, c, d = 2,
                                      sample_size,
                                      n_trees = 10000,
                                      noise_sd = 0.1,
                                      svar_min = 0.001,
                                      n_levels = 2000,
                                      noiter = 10000,
                                      dbh_sampling = c("weibull", "uniform"),
                                      weibull_shape = 1,
                                      weibull_scale = 287.5,
                                      output_dir = "1_Coefficients_Species_Uncertainty",
                                      save_files = TRUE,
                                      make_plots = FALSE) {
  
  dbh_sampling <- match.arg(dbh_sampling)
  set.seed(seed)
  
  minDBH <- minDBH_cm * 10  # a mm
  maxDBH <- maxDBH_cm * 10
  
  ## 1. Ruido aleatorio
  svar_seq <- exp(seq(log(svar_min), log(200), length.out = n_levels))
  test <- matrix(rnorm(n_trees * n_levels, mean = 0, sd = noise_sd),
                 nrow = n_trees, ncol = n_levels)
  
  ## 2. DBH aleatorio y biomasa teórica
  dbh   <- minDBH + (maxDBH - minDBH) * runif(n_trees)
  meany <- a + b * dbh + c * (dbh^d)
  
  ## 3. Escalamiento (Ecuación 5)
  ys      <- matrix(rep(meany, times = n_levels), nrow = n_trees, ncol = n_levels)
  stdevs2 <- matrix(rep(svar_seq, each = n_trees), nrow = n_trees, ncol = n_levels)
  dbh2    <- matrix(rep(dbh, times = n_levels), nrow = n_trees, ncol = n_levels)
  psuedys <- ys + stdevs2 * test * dbh2
  
  ## 4. Selección del R2 más cercano al publicado
  rsq2 <- numeric(n_levels)
  for (i in 1:n_levels) {
    sst <- sum((psuedys[, i] - mean(psuedys[, i]))^2)
    sse <- sum((psuedys[, i] - meany)^2)
    rsq2[i] <- 1 - (sse / sst)
  }
  diffs <- abs(rsq2 - rsqp)
  I  <- which.min(diffs)
  BM <- psuedys[, I]
  
  if (I <= 2 || I >= (n_levels - 1)) {
    warning(sprintf(
      "Nivel de ruido (svar=%.5f) en el borde del rango [%.5f, 200]. R2 logrado=%.4f vs publicado=%.4f.",
      svar_seq[I], svar_min, rsq2[I], rsqp))
  }
  
  PseudoData <- data.frame(dbh = dbh, BM = BM)
  
  ## 4c. Pesos de muestreo
  if (dbh_sampling == "weibull") {
    sampling_weights <- dweibull(dbh - minDBH, shape = weibull_shape, scale = weibull_scale)
    sampling_weights <- sampling_weights / sum(sampling_weights)
  } else {
    sampling_weights <- rep(1 / n_trees, n_trees)
  }
  
  ## 5. Bootstrap
  subsamples <- list()
  coefficients <- data.frame(a = rep(NA, noiter), b = rep(NA, noiter), c = rep(NA, noiter))
  
  for (i in 1:noiter) {
    idx <- sample(seq_len(n_trees), size = sample_size, replace = FALSE,
                  prob = sampling_weights)
    datatofit <- na.omit(PseudoData[idx, c("dbh", "BM")])
    modelfit  <- lm(BM ~ dbh + I(dbh^2), data = datatofit)
    coefs_i   <- unname(coef(modelfit))
    coefficients[i, ] <- coefs_i
    
    if (i <= 4) {
      subsamples[[i]] <- data.frame(
        iteracion = i, dbh = datatofit$dbh / 10, BM = datatofit$BM,
        intercepto = coefs_i[1], coef_dbh = coefs_i[2], coef_dbh2 = coefs_i[3])
    }
  }
  subsamples_df <- dplyr::bind_rows(subsamples)
  
  ## Preparar para exportar (dbh a cm)
  PseudoData$eq  <- coeff_prefix
  PseudoData$dbh <- PseudoData$dbh / 10
  
  ## 6. Resumen
  resultsTable <- data.frame(
    Coefficient    = c("a", "b", "c"),
    Published      = c(a, b, c),
    Bootstrap_Mean = c(mean(coefficients$a), mean(coefficients$b), mean(coefficients$c)),
    Bootstrap_SD   = c(sd(coefficients$a), sd(coefficients$b), sd(coefficients$c)),
    Bootstrap_P50  = c(median(coefficients$a), median(coefficients$b), median(coefficients$c))
  )
  
  colnames(coefficients) <- paste0(c("a", "b", "c"), coeff_prefix)
  coefficients$correlative <- seq_len(nrow(coefficients))
  
  if (save_files) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    write.csv(coefficients,
              file.path(output_dir, paste0("coefficients_", coeff_prefix, ".csv")),
              row.names = FALSE)
    write.csv(PseudoData,
              file.path(output_dir, paste0(coeff_prefix, ".csv")),
              row.names = FALSE)
    write.csv(subsamples_df,
              file.path(output_dir, paste0("subsamples_", coeff_prefix, ".csv")),
              row.names = FALSE)
  }
  
  return(list(
    species_name        = species_name,
    coeff_prefix        = coeff_prefix,
    selected_index      = I,
    diff_from_published = diffs[I],
    achieved_rsq        = rsq2[I],
    PseudoData          = PseudoData,
    coefficients        = coefficients,
    subsamples          = subsamples_df,
    resultsTable        = resultsTable
  ))
}

# =============================================================================
# FUNCIÓN 2: graficar_especie
# Dibuja: pseudopoblación (+ curva publicada + datos publicados opcionales),
# 3 histogramas de a, b, c y 3 relaciones entre coeficientes.
# Se muestra en pantalla Y se guarda en un PDF por especie
# (<output_dir>/graficos_<prefix>.pdf).
#   res      : lista devuelta por run_allometric_simulation()
#   pub      : vector nombrado c(a=, b=, c=) con los coeficientes publicados
#   monteith : data.frame opcional con columnas dbh (cm) y kg
# =============================================================================
graficar_especie <- function(res, pub, monteith = NULL, monteith_label = "Monteith 1979",
                             output_dir = "1_Coefficients_Species_Uncertainty") {
  
  ps     <- res$PseudoData
  co     <- res$coefficients
  prefix <- res$coeff_prefix
  nombre <- res$species_name
  
  dibujar <- function() {
    ## --- Pseudopoblación ---
    plot(ps$dbh, ps$BM, pch = 19, col = adjustcolor("gold3", alpha.f = 0.5),
         xlab = "DBH (cm)", ylab = "Biomass (kg)", main = nombre, cex = 1.2)
    grid()
    
    # curva publicada (la ecuación usa DBH en mm)
    dbh_cm <- seq(min(ps$dbh), max(ps$dbh), length.out = 200)
    lines(dbh_cm, pub["a"] + pub["b"] * (dbh_cm * 10) + pub["c"] * (dbh_cm * 10)^2,
          col = "red", lwd = 2)
    
    leyenda <- c("Pseudo data", "Monteith 1979")
    colores <- c("gold3", "red")
    pchs    <- c(19, NA)
    ltys    <- c(NA, 1)
    
    if (!is.null(monteith)) {
      points(monteith$dbh, monteith$kg, pch = 1, col = "darkgreen", cex = 1.3)
      leyenda <- c(leyenda, monteith_label)
      colores <- c(colores, "darkgreen")
      pchs    <- c(pchs, 1)
      ltys    <- c(ltys, NA)
    }
    legend("topleft", legend = leyenda, col = colores, pch = pchs, lty = ltys,
           lwd = ifelse(is.na(ltys), NA, 2), bty = "n")
    
    ## --- Histogramas ---
    cols <- c(a = "#FFD700", b = "#999999", c = "#CC79A7")
    lins <- c(a = "#999999", b = "#800080", c = "#0000FF")
    for (k in c("a", "b", "c")) {
      hist(co[[paste0(k, prefix)]],
           main = paste0("Coefficient `", k, "` ", nombre),
           xlab = paste("Coefficient", k), ylab = "Frequency",
           col = cols[k], border = "white", breaks = 30,
           cex.main = 1.5, cex.lab = 1.2, cex.axis = 1)
      abline(v = pub[k], col = lins[k], lwd = 2, lty = 2)
    }
    
    ## --- Relaciones entre coeficientes ---
    pares <- list(c("a", "c"), c("a", "b"), c("b", "c"))
    for (p in pares) {
      plot(co[[paste0(p[2], prefix)]], co[[paste0(p[1], prefix)]],
           main = paste("Relationship between", p[1], "and", p[2]),
           xlab = p[2], ylab = p[1], pch = 1, col = "#0072B2", cex = 1,
           cex.lab = 1.2, cex.main = 1.3, bty = "l")
    }
  }
  
  # 1) en pantalla (panel Plots de RStudio)
  dibujar()
  
  # 2) a PDF
  pdf(file.path(output_dir, paste0("graficos_", prefix, ".pdf")), width = 8, height = 6)
  dibujar()
  dev.off()
  
  invisible(NULL)
}

# =============================================================================
# DEFINICIÓN DE LAS 7 ESPECIES
# =============================================================================
especies <- list(
  AcerS = list(name = "Acer saccharum",        rsqp = 0.981, a = 5.248, b = -0.366, c = 0.008, n = 33, seed = 1000),
  BetulaA = list(name = "Betula alleghaniensis", rsqp = 0.979, a = 9.370, b = -0.449, c = 0.007, n = 31, seed = 2000),
  FagusG = list(name = "Fagus grandifolia",    rsqp = 0.950, a = 5.337, b = -0.326, c = 0.007, n = 32, seed = 3000),
  TsugaC = list(name = "Tsuga canadensis",     rsqp = 0.987, a = 6.137, b = -0.278, c = 0.004, n = 33, seed = 4000),
  AcerR = list(name = "Acer rubrum",           rsqp = 0.971, a = 6.115, b = -0.360, c = 0.006, n = 33, seed = 5000),
  PiceaR = list(name = "Picea rubens",         rsqp = 0.962, a = 6.018, b = -0.282, c = 0.005, n = 33, seed = 6000),
  FraxinusA = list(name = "Fraxinus americana", rsqp = 0.983, a = 3.203, b = -0.234, c = 0.006, n = 32, seed = 7000)
)

# Datos publicados (Monteith, etc.) por especie. Agrega aquí los que tengas;
# cada uno debe ser un data.frame con columnas dbh (cm) y kg.
datos_publicados <- list(
  AcerS = if (exists("Sugar_Monteith")) Sugar_Monteith else NULL
  # BetulaA = ..., FagusG = ..., etc.
)

# =============================================================================
# CORRIDA: simulación + exportación + gráficos para cada especie
# =============================================================================
resultados <- list()

for (pref in names(especies)) {
  e <- especies[[pref]]
  cat("\n=====", e$name, "=====\n")
  
  resultados[[pref]] <- run_allometric_simulation(
    species_name = e$name,
    coeff_prefix = pref,
    seed         = e$seed,
    rsqp         = e$rsqp,
    minDBH_cm    = 2.5,
    maxDBH_cm    = 55,
    a = e$a, b = e$b, c = e$c, d = 2,
    sample_size  = e$n,
    noise_sd     = 0.1,
    noiter       = 10000,
    dbh_sampling = "weibull",
    output_dir   = output_dir,
    save_files   = TRUE,     # <- exporta pseudopoblación y coeficientes
    make_plots   = FALSE     # los gráficos los hace graficar_especie()
  )
  
  cat("R2 logrado:", round(resultados[[pref]]$achieved_rsq, 4),
      "| R2 publicado:", e$rsqp, "\n")
  print(resultados[[pref]]$resultsTable)
  
  graficar_especie(resultados[[pref]],
                   pub      = c(a = e$a, b = e$b, c = e$c),
                   monteith = datos_publicados[[pref]],
                   output_dir = output_dir)
}

# =============================================================================
# ACCESO RÁPIDO A LOS OBJETOS (para View(), head(), etc.)
# =============================================================================
pseudo_AcerS   <- resultados$AcerS$PseudoData
coefs_AcerS    <- resultados$AcerS$coefficients
# View(pseudo_AcerS); head(coefs_AcerS)

# Todas las pseudopoblaciones juntas en un solo CSV
pseudo_todas <- dplyr::bind_rows(lapply(resultados, function(r) r$PseudoData))
write.csv(pseudo_todas, file.path(output_dir, "pseudopop_todas_las_especies.csv"),
          row.names = FALSE)

# =============================================================================
# TABLA RESUMEN: 7 especies (con IC 95% por percentiles y % de desviación)
# =============================================================================
resumen_todas <- data.frame()

for (pref in names(especies)) {
  co  <- resultados[[pref]]$coefficients
  pub <- especies[[pref]]
  
  a_v <- co[[paste0("a", pref)]]
  b_v <- co[[paste0("b", pref)]]
  c_v <- co[[paste0("c", pref)]]
  
  fila <- data.frame(
    Especie      = pref,
    R2_publicado = pub$rsqp,
    R2_logrado   = resultados[[pref]]$achieved_rsq,
    
    a_Published = pub$a, a_Mean = mean(a_v), a_Median = median(a_v), a_SD = sd(a_v),
    b_Published = pub$b, b_Mean = mean(b_v), b_Median = median(b_v), b_SD = sd(b_v),
    c_Published = pub$c, c_Mean = mean(c_v), c_Median = median(c_v), c_SD = sd(c_v),
    
  )
  
  # % de desviación de la mediana respecto al valor publicado
  fila$a_Pct_Dev <- (fila$a_Median - fila$a_Published) / abs(fila$a_Published) * 100
  fila$b_Pct_Dev <- (fila$b_Median - fila$b_Published) / abs(fila$b_Published) * 100
  fila$c_Pct_Dev <- (fila$c_Median - fila$c_Published) / abs(fila$c_Published) * 100
  
  resumen_todas <- rbind(resumen_todas, fila)
}

cat("\n========== RESUMEN FINAL: 7 ESPECIES ==========\n")
print(resumen_todas, row.names = FALSE)
write.csv(resumen_todas, file.path(output_dir, "resumen_7_especies.csv"), row.names = FALSE)
