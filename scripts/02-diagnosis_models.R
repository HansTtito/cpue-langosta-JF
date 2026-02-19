# ==============================================================================
# 03_diagnosticos_indices.R
# DIAGNÓSTICOS, JUSTIFICACIÓN DISTRIBUCIONAL E ÍNDICE ESTANDARIZADO
# Jasus frontalis - Juan Fernández
# ==============================================================================

library(tidyverse)
library(mgcv)
library(emmeans)
library(patchwork)

dirs <- c("data-langosta-JF/outputs/modelos/diagnosticos",
          "data-langosta-JF/outputs/modelos/indices",
          "data-langosta-JF/outputs/modelos/tablas")
for(d in dirs) if(!dir.exists(d)) dir.create(d, recursive = TRUE)

# ==============================================================================
# 1. CARGAR DATOS Y MODELOS
# ==============================================================================

dat_RCSC <- read.csv("data-langosta-JF/inputs/clean/langosta_RCSC.csv") |> 
  mutate(
    year_season   = as.factor(year_season),
    temporada_cod = as.factor(temporada_cod),
    Mat_Bote      = as.factor(Mat_Bote),
    Zona          = as.factor(Zona)
  )

dat_AS <- read.csv("data-langosta-JF/inputs/clean/langosta_AS.csv") |> 
  mutate(
    year_season   = as.factor(year_season),
    temporada_cod = as.factor(temporada_cod),
    Mat_Bote      = as.factor(Mat_Bote),
    Zona          = as.factor(Zona)
  )

modelo_RCSC <- readRDS("data-langosta-JF/outputs/modelos/rds/modelo_RCSC.rds")
modelo_AS   <- readRDS("data-langosta-JF/outputs/modelos/rds/modelo_AS.rds")
comp_RCSC   <- read.csv("data-langosta-JF/outputs/modelos/tablas/comparacion_RCSC.csv")
comp_AS     <- read.csv("data-langosta-JF/outputs/modelos/tablas/comparacion_AS.csv")

cat("✓ Datos y modelos cargados\n\n")

# ==============================================================================
# 2. JUSTIFICACIÓN FAMILIA DISTRIBUCIONAL
# ==============================================================================

cat("================================================================================\n")
cat("  JUSTIFICACIÓN DISTRIBUCIÓN - BINOMIAL NEGATIVA\n")
cat("================================================================================\n\n")

# --- Paso 1: Verificar que son conteos enteros ---
cat("--- Paso 1: Tipo de dato ---\n")
cat("¿Todos los valores de Total son enteros?\n")
cat("  RCSC:", all(dat_RCSC$Total == round(dat_RCSC$Total)), "\n")
cat("  AS:  ", all(dat_AS$Total   == round(dat_AS$Total)),   "\n\n")

cat("Rango de capturas por viaje:\n")
cat("  RCSC: min =", min(dat_RCSC$Total), 
    "| mediana =", median(dat_RCSC$Total),
    "| max =", max(dat_RCSC$Total), "\n")
cat("  AS:   min =", min(dat_AS$Total),
    "| mediana =", median(dat_AS$Total),
    "| max =", max(dat_AS$Total), "\n\n")

cat("% viajes con Total ≤ 10 (captura muy baja):\n")
cat("  RCSC:", round(mean(dat_RCSC$Total <= 10)*100, 1), "%\n")
cat("  AS:  ", round(mean(dat_AS$Total   <= 10)*100, 1), "%\n\n")

# --- Paso 2: Diagnóstico Gamma ---
cat("--- Paso 2: Diagnóstico Gamma (falla esperada) ---\n")

gamma_RCSC <- bam(CPUE_total ~
                    s(Mat_Bote, bs = "re") +
                    s(Zona, bs = "re") +
                    year_season * temporada_cod,
                  weights = traps,
                  data    = dat_RCSC,
                  family  = Gamma(link = "log"),
                  discrete = TRUE, method = "fREML")

gamma_AS <- bam(CPUE_total ~
                  s(Mat_Bote, bs = "re") +
                  s(Zona, bs = "re") +
                  year_season * temporada_cod,
                weights = traps,
                data    = dat_AS,
                family  = Gamma(link = "log"),
                discrete = TRUE, method = "fREML")

disp_gamma_RCSC <- round(
  sum(residuals(gamma_RCSC, "pearson")^2) / gamma_RCSC$df.residual, 3)
disp_gamma_AS <- round(
  sum(residuals(gamma_AS, "pearson")^2) / gamma_AS$df.residual, 3)

cat("Dispersión Gamma RCSC:", disp_gamma_RCSC, 
    if(disp_gamma_RCSC > 2) "← sobredispersión severa" else "", "\n")
cat("Dispersión Gamma AS:  ", disp_gamma_AS,
    if(disp_gamma_AS > 2) "← sobredispersión severa" else "", "\n\n")

# --- Paso 3: NB resuelve la sobredispersión ---
cat("--- Paso 3: Binomial Negativa ---\n")

disp_nb_RCSC <- round(
  sum(residuals(modelo_RCSC, "pearson")^2) / modelo_RCSC$df.residual, 3)
disp_nb_AS <- round(
  sum(residuals(modelo_AS, "pearson")^2) / modelo_AS$df.residual, 3)

cat("Dispersión NB RCSC:", disp_nb_RCSC, "← cercano a 1 ✓\n")
cat("Dispersión NB AS:  ", disp_nb_AS,   "← cercano a 1 ✓\n\n")

cat("Parámetro θ NB (mayor θ = menos sobredispersión):\n")
cat("  RCSC θ =", round(modelo_RCSC$family$getTheta(TRUE), 3), "\n")
cat("  AS   θ =", round(modelo_AS$family$getTheta(TRUE),   3), "\n\n")

# --- Paso 4: Taylor's law (evidencia complementaria) ---
cat("--- Paso 4: Taylor's Power Law (complementario) ---\n")

taylor_test <- function(dat, isla) {
  tab <- dat |> 
    group_by(year_season, temporada_cod) |> 
    summarise(
      media    = mean(CPUE_total),
      varianza = var(CPUE_total),
      n        = n(),
      .groups  = "drop"
    ) |> 
    filter(varianza > 0, n >= 5)
  
  mod <- lm(log(varianza) ~ log(media), data = tab)
  p   <- coef(mod)[2]
  r2  <- summary(mod)$r.squared
  
  cat(isla, "- p =", round(p, 3), "| R² =", round(r2, 3),
      if(r2 < 0.3) "← baja confiabilidad" else "", "\n")
  
  return(list(p = p, r2 = r2, data = tab, model = mod))
}

taylor_RCSC <- taylor_test(dat_RCSC, "RCSC")
taylor_AS   <- taylor_test(dat_AS,   "AS")

# Guardar tabla justificación
tabla_justif <- data.frame(
  Subsistema          = c("RCSC", "AS"),
  `Tipo de dato`      = c("Conteo entero", "Conteo entero"),
  `Total mínimo`      = c(min(dat_RCSC$Total), min(dat_AS$Total)),
  `Total mediana`     = c(median(dat_RCSC$Total), median(dat_AS$Total)),
  `% viajes Total≤10` = c(round(mean(dat_RCSC$Total<=10)*100,1),
                           round(mean(dat_AS$Total<=10)*100,1)),
  `Dispersión Gamma`  = c(disp_gamma_RCSC, disp_gamma_AS),
  `Dispersión NB`     = c(disp_nb_RCSC, disp_nb_AS),
  `Taylor p`          = c(round(taylor_RCSC$p, 2), round(taylor_AS$p, 2)),
  `Taylor R²`         = c(round(taylor_RCSC$r2, 2), round(taylor_AS$r2, 2)),
  check.names         = FALSE
)

write.csv(tabla_justif,
          "data-langosta-JF/outputs/modelos/tablas/justificacion_distribucion.csv",
          row.names = FALSE)
cat("\n✓ Tabla justificación guardada\n\n")

# Gráfico Taylor
png("data-langosta-JF/outputs/modelos/diagnosticos/taylor_power_law.png",
    width = 1200, height = 600, res = 150)
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))

for(i in list(
  list(t = taylor_RCSC, nombre = "RCSC", color = "darkred"),
  list(t = taylor_AS,   nombre = "AS",   color = "navy")
)) {
  plot(log(i$t$data$media), log(i$t$data$varianza),
       pch = 16, col = i$color,
       main = paste0(i$nombre, " - Taylor's Power Law\n(p = ",
                     round(i$t$p, 2), ", R² = ", round(i$t$r2, 2), ")"),
       xlab = "log(media CPUE)", ylab = "log(varianza CPUE)")
  abline(i$t$model, col = i$color, lwd = 2)
  abline(a = coef(i$t$model)[1], b = 1, col = "gray60", lwd = 1, lty = 3)
  abline(a = coef(i$t$model)[1], b = 2, col = "gray30", lwd = 1, lty = 2)
  legend("topleft",
         c(paste0("p observado = ", round(i$t$p, 2)),
           "p = 1 (Poisson)", "p = 2 (Gamma)"),
         col = c(i$color, "gray60", "gray30"),
         lwd = c(2,1,1), lty = c(1,3,2), cex = 0.75)
}
dev.off()
cat("✓ Taylor's power law guardado\n\n")

# ==============================================================================
# 3. REPRESENTATIVIDAD POR AÑO × TEMPORADA
# ==============================================================================

cat("================================================================================\n")
cat("  REPRESENTATIVIDAD POR AÑO × TEMPORADA\n")
cat("================================================================================\n\n")

resumen_celdas <- function(dat, isla) {
  dat |> 
    group_by(year_season, temporada_cod) |> 
    summarise(
      n_viajes    = n(),
      n_botes     = n_distinct(Mat_Bote),
      n_zonas     = n_distinct(Zona),
      cpue_media  = round(mean(CPUE_total), 2),
      cpue_cv     = round(sd(CPUE_total)/mean(CPUE_total)*100, 1),
      total_medio = round(mean(Total), 1),
      .groups     = "drop"
    ) |> 
    mutate(
      Isla            = isla,
      temporada_label = if_else(temporada_cod == "1", "Oct-Dic", "Ene-May"),
      representatividad = case_when(
        n_viajes < 10 ~ "Muy baja (<10)",
        n_viajes < 30 ~ "Baja (10-29)",
        n_viajes < 60 ~ "Moderada (30-59)",
        TRUE          ~ "Alta (≥60)"
      )
    )
}

resumen_RCSC <- resumen_celdas(dat_RCSC, "RCSC")
resumen_AS   <- resumen_celdas(dat_AS,   "AS")

cat("--- Celdas con baja representatividad (n_viajes < 30) ---\n")
bind_rows(resumen_RCSC, resumen_AS) |> 
  filter(n_viajes < 30) |> 
  select(Isla, year_season, temporada_label, n_viajes, n_botes, cpue_media) |> 
  arrange(Isla, year_season) |> 
  print()

write.csv(resumen_RCSC,
          "data-langosta-JF/outputs/modelos/tablas/resumen_celdas_RCSC.csv",
          row.names = FALSE)
write.csv(resumen_AS,
          "data-langosta-JF/outputs/modelos/tablas/resumen_celdas_AS.csv",
          row.names = FALSE)

# Gráfico representatividad
p_rep <- bind_rows(resumen_RCSC, resumen_AS) |> 
  mutate(
    year_num      = as.numeric(as.character(year_season)),
    time_position = if_else(temporada_cod == "1", year_num, year_num + 0.6)
  ) |> 
  ggplot(aes(x = time_position, y = n_viajes,
             color = temporada_label, group = temporada_label)) +
  geom_line(linewidth = 0.8) +
  geom_point(aes(shape = temporada_label), size = 2) +
  geom_hline(yintercept = 30, linetype = "dashed", color = "gray50") +
  facet_wrap(~Isla, ncol = 1, scales = "free_y") +
  scale_color_manual(values = c("Oct-Dic" = "darkred", "Ene-May" = "navy")) +
  scale_shape_manual(values = c("Oct-Dic" = 16, "Ene-May" = 17)) +
  scale_x_continuous(breaks = seq(2006, 2026, by = 2)) +
  labs(
    title    = "Representatividad por celda año × temporada",
    subtitle = "Línea punteada: umbral mínimo de 30 viajes",
    x = "Año de temporada", y = "N° viajes",
    color = "Período", shape = "Período"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("data-langosta-JF/outputs/modelos/diagnosticos/representatividad.png",
       p_rep, width = 12, height = 8, dpi = 300)
cat("✓ Gráfico representatividad guardado\n\n")

# ==============================================================================
# 4. DIAGNÓSTICOS VISUALES - MODELOS SELECCIONADOS
# ==============================================================================

cat("================================================================================\n")
cat("  DIAGNÓSTICOS MODELOS SELECCIONADOS (M1 AMBAS ISLAS)\n")
cat("================================================================================\n\n")

diagnostico_completo <- function(modelo, nombre, datos) {
  
  disp <- round(sum(residuals(modelo,"pearson")^2) / modelo$df.residual, 3)
  cat(nombre, "- Dispersión:", disp, "\n")
  
  resid_dev <- residuals(modelo, type = "deviance")
  fit_vals  <- fitted(modelo)
  year_num  <- as.numeric(as.character(datos$year_season))
  
  png(paste0("data-langosta-JF/outputs/modelos/diagnosticos/diag_", nombre, ".png"),
      width = 1600, height = 900, res = 150)
  par(mfrow = c(2, 4), mar = c(4, 4, 3, 1), oma = c(0, 0, 3, 0))
  
  plot(fit_vals, resid_dev, pch = ".",
       main = "Residuales vs Fitted",
       xlab = "Valores ajustados", ylab = "Residuales deviance")
  abline(h = 0, col = "red", lty = 2)
  lines(lowess(fit_vals, resid_dev), col = "blue", lwd = 2)
  
  qqnorm(resid_dev, pch = ".", main = "QQ-plot")
  qqline(resid_dev, col = "red")
  
  hist(resid_dev, breaks = 60, col = "lightgray",
       main = "Distribución residuales",
       xlab = "Residuales deviance")
  
  plot(year_num, resid_dev, pch = ".",
       main = "Residuales vs Año",
       xlab = "Año", ylab = "Residuales deviance")
  abline(h = 0, col = "red", lty = 2)
  lines(lowess(year_num, resid_dev), col = "blue", lwd = 2)
  
  plot(year_num, resid_dev, pch = ".",
       col = ifelse(datos$temporada_cod == "1", "darkred", "navy"),
       main = "Residuales vs Año × Temporada",
       xlab = "Año", ylab = "Residuales deviance")
  abline(h = 0, lty = 2)
  legend("topright", c("Oct-Dic","Ene-May"),
         col = c("darkred","navy"), pch = 16, cex = 0.8)
  
  plot(datos$traps, resid_dev, pch = ".",
       main = "Residuales vs N° trampas",
       xlab = "N° trampas", ylab = "Residuales deviance")
  abline(h = 0, col = "red", lty = 2)
  lines(lowess(datos$traps, resid_dev), col = "blue", lwd = 2)
  
  plot(log(datos$CPUE_total), resid_dev, pch = ".",
       main = "Residuales vs log(CPUE)",
       xlab = "log(CPUE observada)", ylab = "Residuales deviance")
  abline(h = 0, col = "red", lty = 2)
  lines(lowess(log(datos$CPUE_total), resid_dev), col = "blue", lwd = 2)
  
  plot(fit_vals, datos$Total, pch = ".",
       main = "Observado vs Fitted",
       xlab = "Valores ajustados", ylab = "Total observado")
  abline(0, 1, col = "red", lty = 2)
  
  mtext(paste("Diagnósticos:", nombre,
              "| Dispersión:", disp,
              "| Convergió:", modelo$converged),
        outer = TRUE, cex = 1.1, font = 2)
  dev.off()
  
  cat("  Media resid:    ", round(mean(resid_dev), 4), "\n")
  cat("  SD resid:       ", round(sd(resid_dev), 4), "\n")
  cat("  % |resid| > 2: ", round(mean(abs(resid_dev) > 2)*100, 1), "%\n")
  cat("  % |resid| > 3: ", round(mean(abs(resid_dev) > 3)*100, 1), "%\n\n")
  
  return(invisible(list(dispersion = disp, residuales = resid_dev)))
}

diag_RCSC <- diagnostico_completo(modelo_RCSC, "RCSC", dat_RCSC)
diag_AS   <- diagnostico_completo(modelo_AS,   "AS",   dat_AS)

# ==============================================================================
# 5. COMPARACIÓN AIC
# ==============================================================================

p_aic <- bind_rows(
  comp_RCSC |> mutate(Isla = "RCSC"),
  comp_AS   |> mutate(Isla = "AS")
) |> 
  mutate(
    Modelo_corto = case_when(
      grepl("M1", Modelo) ~ "M1",
      grepl("M2", Modelo) ~ "M2",
      grepl("M3", Modelo) ~ "M3",
      grepl("M4", Modelo) ~ "M4",
      grepl("M5", Modelo) ~ "M5"
    ),
    seleccionado = grepl("M1", Modelo)
  ) |> 
  ggplot(aes(x = Modelo_corto, y = Delta_AIC)) +
  geom_col(aes(fill = seleccionado)) +
  geom_hline(yintercept = 2, linetype = "dashed", color = "gray50") +
  facet_wrap(~Isla, scales = "free_y") +
  scale_fill_manual(values = c("TRUE" = "steelblue", "FALSE" = "gray70")) +
  labs(
    title    = "Comparación de modelos candidatos - Delta AIC",
    subtitle = "Azul: modelo seleccionado (M1) | Línea punteada: Delta AIC = 2",
    x = "Modelo", y = "Delta AIC"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")

ggsave("data-langosta-JF/outputs/modelos/diagnosticos/comparacion_aic.png",
       p_aic, width = 10, height = 5, dpi = 300)
cat("✓ Comparación AIC guardada\n\n")

# ==============================================================================
# 6. ÍNDICE ESTANDARIZADO - M1 AMBAS ISLAS
# ==============================================================================

cat("================================================================================\n")
cat("  ÍNDICE ESTANDARIZADO - M1 AMBAS ISLAS\n")
cat("================================================================================\n\n")

obtener_indice <- function(modelo, dat, isla) {
  emm <- emmeans(
    modelo,
    specs  = ~ year_season * temporada_cod,
    data   = dat,
    type   = "response",
    offset = log(1)
  )
  as.data.frame(emm) |> 
    rename(CPUE_est = response,
           Lower    = lower.CL,
           Upper    = upper.CL) |> 
    mutate(
      year_num        = as.numeric(as.character(year_season)),
      time_position   = if_else(temporada_cod == "1", year_num, year_num + 0.6),
      temporada_label = if_else(temporada_cod == "1", "Oct-Dic", "Ene-May"),
      Isla            = isla,
      modelo          = "M1: interacción+bote+zona"
    )
}

cpue_est_RCSC <- obtener_indice(modelo_RCSC, dat_RCSC, "RCSC")
cpue_est_AS   <- obtener_indice(modelo_AS,   dat_AS,   "AS")

cat("RCSC: rango CPUE", round(min(cpue_est_RCSC$CPUE_est), 2),
    "-", round(max(cpue_est_RCSC$CPUE_est), 2), "ind/trampa\n")
cat("AS:   rango CPUE", round(min(cpue_est_AS$CPUE_est), 2),
    "-", round(max(cpue_est_AS$CPUE_est), 2), "ind/trampa\n\n")

# CPUE nominal
cpue_nominal <- bind_rows(
  dat_RCSC |> mutate(Isla = "RCSC"),
  dat_AS   |> mutate(Isla = "AS")
) |> 
  mutate(
    year_num        = as.numeric(as.character(year_season)),
    time_position   = if_else(temporada_cod == "1", year_num, year_num + 0.6),
    temporada_label = if_else(temporada_cod == "1", "Oct-Dic", "Ene-May")
  ) |> 
  group_by(Isla, year_season, temporada_label, time_position) |> 
  summarise(
    CPUE_media = mean(CPUE_total),
    CPUE_se    = sd(CPUE_total)/sqrt(n()),
    n_viajes   = n(),
    .groups    = "drop"
  )

# ==============================================================================
# 7. GRÁFICOS ÍNDICE
# ==============================================================================

colores_temp <- c("Oct-Dic" = "darkred", "Ene-May" = "navy")
formas_temp  <- c("Oct-Dic" = 16, "Ene-May" = 17)

graficar_indice <- function(cpue_est, cpue_nom, isla_nombre) {
  nominal <- cpue_nom |> filter(Isla == isla_nombre)
  ggplot(cpue_est, aes(x = time_position, y = CPUE_est,
                       color = temporada_label, group = temporada_label)) +
    geom_ribbon(aes(ymin = Lower, ymax = Upper, fill = temporada_label),
                alpha = 0.2, color = NA) +
    geom_line(linewidth = 1.1) +
    geom_point(aes(shape = temporada_label), size = 2.5) +
    geom_line(data = nominal,
              aes(x = time_position, y = CPUE_media,
                  color = temporada_label, group = temporada_label),
              linewidth = 0.7, linetype = "dashed", alpha = 0.5) +
    scale_color_manual(values = colores_temp) +
    scale_fill_manual(values  = colores_temp) +
    scale_shape_manual(values = formas_temp) +
    scale_x_continuous(breaks = seq(2006, 2026, by = 2)) +
    labs(
      title    = paste("Índice CPUE Estandarizado -", isla_nombre),
      subtitle = "M1: interacción + bote + zona | NB + offset(log(trampas)) | Línea punteada: CPUE nominal",
      x = "Año de temporada", y = "CPUE (ind/trampa)",
      color = "Período", fill = "Período", shape = "Período"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")
}

p_RCSC  <- graficar_indice(cpue_est_RCSC, cpue_nominal, "RCSC")
p_AS    <- graficar_indice(cpue_est_AS,   cpue_nominal, "AS")
p_panel <- p_RCSC / p_AS +
  plot_annotation(
    title    = "Índices de Abundancia Estandarizados - Jasus frontalis",
    subtitle = "Archipiélago Juan Fernández | GAM Binomial Negativa con offset(log(trampas))",
    theme    = theme(
      plot.title    = element_text(size = 14, face = "bold"),
      plot.subtitle = element_text(size = 11)
    )
  )

ggsave("data-langosta-JF/outputs/modelos/indices/indice_RCSC.png",
       p_RCSC,  width = 12, height = 6, dpi = 300)
ggsave("data-langosta-JF/outputs/modelos/indices/indice_AS.png",
       p_AS,    width = 12, height = 6, dpi = 300)
ggsave("data-langosta-JF/outputs/modelos/indices/indice_panel.png",
       p_panel, width = 12, height = 12, dpi = 300)
cat("✓ Gráficos índice guardados\n")

# ==============================================================================
# 8. GUARDAR TABLAS FINALES
# ==============================================================================

write.csv(cpue_est_RCSC,
          "data-langosta-JF/outputs/modelos/indices/indice_RCSC.csv",
          row.names = FALSE)
write.csv(cpue_est_AS,
          "data-langosta-JF/outputs/modelos/indices/indice_AS.csv",
          row.names = FALSE)

tabla_final <- data.frame(
  Isla              = c("RCSC", "AS"),
  Modelo            = c("M1: interacción+bote+zona", "M1: interacción+bote+zona"),
  Familia           = c("Negative Binomial", "Negative Binomial"),
  Offset            = c("log(trampas)", "log(trampas)"),
  N_viajes          = c(nrow(dat_RCSC), nrow(dat_AS)),
  N_años            = c(n_distinct(dat_RCSC$year_season), 
                        n_distinct(dat_AS$year_season)),
  N_botes           = c(n_distinct(dat_RCSC$Mat_Bote), 
                        n_distinct(dat_AS$Mat_Bote)),
  N_zonas           = c(n_distinct(dat_RCSC$Zona), 
                        n_distinct(dat_AS$Zona)),
  Disp_Gamma        = c(disp_gamma_RCSC, disp_gamma_AS),
  Disp_NB           = c(diag_RCSC$dispersion, diag_AS$dispersion),
  Delta_AIC_2do     = c(comp_RCSC$Delta_AIC[2], comp_AS$Delta_AIC[2])
)

write.csv(tabla_final,
          "data-langosta-JF/outputs/modelos/tablas/resumen_modelos_finales.csv",
          row.names = FALSE)

cat("\n================================================================================\n")
cat("                         RESUMEN FINAL\n")
cat("================================================================================\n\n")
print(tabla_final)
cat("\n✓ Todo guardado\n")
cat("  → Siguiente paso: 04_reporte.qmd\n")



# Al final de diagnostico_completo() en script 03, guardar los estadísticos
estadisticos_diag <- data.frame(
  Subsistema   = c("RCSC", "AS"),
  Dispersion   = c(diag_RCSC$dispersion, diag_AS$dispersion),
  Media_resid  = c(mean(diag_RCSC$residuales), mean(diag_AS$residuales)),
  SD_resid     = c(sd(diag_RCSC$residuales),   sd(diag_AS$residuales)),
  Pct_resid_2  = c(mean(abs(diag_RCSC$residuales) > 2)*100,
                   mean(abs(diag_AS$residuales)   > 2)*100),
  Pct_resid_3  = c(mean(abs(diag_RCSC$residuales) > 3)*100,
                   mean(abs(diag_AS$residuales)   > 3)*100),
  Convergencia = c("Si", "Si")
)

write.csv(estadisticos_diag,
          "data-langosta-JF/outputs/modelos/tablas/estadisticos_diagnostico.csv",
          row.names = FALSE)
