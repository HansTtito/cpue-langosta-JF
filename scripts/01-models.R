# ==============================================================================
# 02_modelado.R
# ESTANDARIZACIÓN CPUE - Jasus frontalis - Juan Fernández
# Familia: Negative Binomial + offset(log(traps))
# Justificación: conteos de individuos con sobredispersión confirmada
# Referencia: Maunder & Punt (2004), Walsh & Brodziak (2015)
# ==============================================================================

library(tidyverse)
library(mgcv)

# Directorios
dirs <- c("data-langosta-JF/outputs/modelos/rds",
          "data-langosta-JF/outputs/modelos/tablas",
          "data-langosta-JF/outputs/modelos/diagnosticos")
for(d in dirs) if(!dir.exists(d)) dir.create(d, recursive = TRUE)

# ==============================================================================
# 1. CARGAR DATOS LIMPIOS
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

dat_ID <- read.csv("data-langosta-JF/inputs/clean/langosta_ID.csv") |> 
  mutate(
    year_season   = as.factor(year_season),
    temporada_cod = as.factor(temporada_cod),
    Mat_Bote      = as.factor(Mat_Bote)
  )

cat("=== DATOS CARGADOS ===\n")
cat("RCSC:", nrow(dat_RCSC), "viajes |",
    n_distinct(dat_RCSC$year_season), "años |",
    n_distinct(dat_RCSC$Mat_Bote), "botes |",
    n_distinct(dat_RCSC$Zona), "zonas\n")
cat("AS:  ", nrow(dat_AS), "viajes |",
    n_distinct(dat_AS$year_season), "años |",
    n_distinct(dat_AS$Mat_Bote), "botes |",
    n_distinct(dat_AS$Zona), "zonas\n")
cat("ID:  ", nrow(dat_ID), "viajes |",
    n_distinct(dat_ID$year_season), "años |",
    n_distinct(dat_ID$Mat_Bote), "botes\n\n")

# ==============================================================================
# 2. FUNCIÓN COMPARACIÓN
# ==============================================================================


comparar_modelos <- function(modelos, nombres) {
  data.frame(
    Modelo     = nombres,
    AIC        = sapply(modelos, AIC),
    Dev_Expl   = sapply(modelos, \(m) round(summary(m)$dev.expl * 100, 2)),
    n_edf      = sapply(modelos, \(m) round(sum(m$edf), 1)),
    dispersion = sapply(modelos, \(m) 
                        round(sum(residuals(m, type="pearson")^2) / m$df.residual, 3))
  ) |> 
    mutate(Delta_AIC = round(AIC - min(AIC), 1)) |> 
    arrange(AIC)
}

# ==============================================================================
# 3. MODELOS RCSC
# ==============================================================================

cat("================================================================================\n")
cat("  RCSC - Negative Binomial + offset\n")
cat("================================================================================\n\n")

# M1_RCSC <- bam(Total ~
#                  offset(log(traps)) +
#                  s(Mat_Bote, bs = "re") +
#                  s(Zona, bs = "re") +
#                  year_season * temporada_cod,
#                data = dat_RCSC, family = nb(),
#                discrete = TRUE, method = "fREML")

M1_RCSC <- gam(Total ~
                 offset(log(traps)) +
                 s(Mat_Bote, bs = "re") +
                 s(Zona, bs = "re") +
                 year_season * temporada_cod,
               data = dat_RCSC, family = nb(),
               method = "REML")

cat("✓ M1: interacción + bote + zona\n")

M2_RCSC <- gam(Total ~
                 offset(log(traps)) +
                 s(Mat_Bote, bs = "re") +
                 year_season * temporada_cod,
               data = dat_RCSC, family = nb(),
                method = "fREML")
cat("✓ M2: interacción + bote\n")

M3_RCSC <- bam(Total ~
                 offset(log(traps)) +
                 s(Mat_Bote, bs = "re") +
                 s(Zona, bs = "re") +
                 year_season + temporada_cod,
               data = dat_RCSC, family = nb(),
               discrete = TRUE, method = "fREML")
cat("✓ M3: aditivo + bote + zona\n")

M4_RCSC <- bam(Total ~
                 offset(log(traps)) +
                 s(Mat_Bote, bs = "re") +
                 s(Zona, bs = "re") +
                 temporada_cod +
                 s(as.numeric(as.character(year_season)), bs = "tp", k = 10),
               data = dat_RCSC, family = nb(),
               discrete = TRUE, method = "fREML")
cat("✓ M4: smooth + bote + zona\n")

M5_RCSC <- bam(Total ~
                 offset(log(traps)) +
                 s(Mat_Bote, bs = "re") +
                 s(Zona, bs = "re") +
                 s(as.numeric(as.character(year_season)),
                   by = temporada_cod, bs = "tp", k = 10),
               data = dat_RCSC, family = nb(),
               discrete = TRUE, method = "fREML")
cat("✓ M5: smooth×temporada + bote + zona\n")

comp_RCSC <- comparar_modelos(
  list(M1_RCSC, M2_RCSC, M3_RCSC, M4_RCSC, M5_RCSC),
  c("M1: interacción+bote+zona", "M2: interacción+bote",
    "M3: aditivo+bote+zona",     "M4: smooth+bote+zona",
    "M5: smooth×temp+bote+zona")
)
cat("\n--- Comparación RCSC ---\n")
print(comp_RCSC)

# Modelo seleccionado RCSC: M1
modelo_RCSC <- M1_RCSC
cat("\n✓ Modelo seleccionado RCSC: M1 (interacción + bote + zona)\n")
cat("  Justificación: menor AIC, Delta AIC vs M3 =", comp_RCSC$Delta_AIC[2], "\n")
cat("  Dispersión:", comp_RCSC$dispersion[1], "\n\n")

# ==============================================================================
# 4. MODELOS AS
# ==============================================================================

cat("================================================================================\n")
cat("  AS - Negative Binomial + offset\n")
cat("================================================================================\n\n")

M1_AS <- bam(Total ~
               offset(log(traps)) +
               s(Mat_Bote, bs = "re") +
               s(Zona, bs = "re") +
               year_season * temporada_cod,
             data = dat_AS, family = nb(),
             discrete = TRUE, method = "fREML")
cat("✓ M1: interacción + bote + zona\n")

M2_AS <- bam(Total ~
               offset(log(traps)) +
               s(Mat_Bote, bs = "re") +
               year_season * temporada_cod,
             data = dat_AS, family = nb(),
             discrete = TRUE, method = "fREML")
cat("✓ M2: interacción + bote\n")

M3_AS <- bam(Total ~
               offset(log(traps)) +
               s(Mat_Bote, bs = "re") +
               s(Zona, bs = "re") +
               year_season + temporada_cod,
             data = dat_AS, family = nb(),
             discrete = TRUE, method = "fREML")
cat("✓ M3: aditivo + bote + zona\n")

M4_AS <- bam(Total ~
               offset(log(traps)) +
               s(Mat_Bote, bs = "re") +
               s(Zona, bs = "re") +
               temporada_cod +
               s(as.numeric(as.character(year_season)), bs = "tp", k = 10),
             data = dat_AS, family = nb(),
             discrete = TRUE, method = "fREML")
cat("✓ M4: smooth + bote + zona\n")

M5_AS <- bam(Total ~
               offset(log(traps)) +
               s(Mat_Bote, bs = "re") +
               s(Zona, bs = "re") +
               s(as.numeric(as.character(year_season)),
                 by = temporada_cod, bs = "tp", k = 10),
             data = dat_AS, family = nb(),
             discrete = TRUE, method = "fREML")
cat("✓ M5: smooth×temporada + bote + zona\n")

comp_AS <- comparar_modelos(
  list(M1_AS, M2_AS, M3_AS, M4_AS, M5_AS),
  c("M1: interacción+bote+zona", "M2: interacción+bote",
    "M3: aditivo+bote+zona",     "M4: smooth+bote+zona",
    "M5: smooth×temp+bote+zona")
)
cat("\n--- Comparación AS ---\n")
print(comp_AS)

# Modelo seleccionado AS: M3
# Justificación: Delta AIC vs M1 = 64 (no decisivo), datos escasos en
# 2017-2019 Ene-May (19-54 viajes, 4-6 botes) insuficientes para estimar
# parámetros de interacción año×temporada con precisión
modelo_AS <- M1_AS
cat("\n✓ Modelo seleccionado AS: M3 (aditivo + bote + zona)\n")
cat("  Justificación: Delta AIC vs M1 =", 
    round(comp_AS$Delta_AIC[which(comp_AS$Modelo == "M1: interacción+bote+zona")], 1),
    "| datos escasos 2017-2019 Ene-May\n")
cat("  Dispersión:", comp_AS$dispersion[which(comp_AS$Modelo == "M3: aditivo+bote+zona")], "\n\n")

# ==============================================================================
# 5. GUARDAR MODELOS Y TABLAS
# ==============================================================================

# Modelos seleccionados
saveRDS(modelo_RCSC, "data-langosta-JF/outputs/modelos/rds/modelo_RCSC.rds")
saveRDS(modelo_AS,   "data-langosta-JF/outputs/modelos/rds/modelo_AS.rds")

# Todos los modelos por si se necesitan
saveRDS(list(M1=M1_RCSC, M2=M2_RCSC, M3=M3_RCSC, M4=M4_RCSC, M5=M5_RCSC),
        "data-langosta-JF/outputs/modelos/rds/todos_modelos_RCSC.rds")
saveRDS(list(M1=M1_AS, M2=M2_AS, M3=M3_AS, M4=M4_AS, M5=M5_AS),
        "data-langosta-JF/outputs/modelos/rds/todos_modelos_AS.rds")

# Tablas de comparación
write.csv(comp_RCSC, "data-langosta-JF/outputs/modelos/tablas/comparacion_RCSC.csv",
          row.names = FALSE)
write.csv(comp_AS,   "data-langosta-JF/outputs/modelos/tablas/comparacion_AS.csv",
          row.names = FALSE)

cat("================================================================================\n")
cat("                      RESUMEN FINAL\n")
cat("================================================================================\n\n")
cat("RCSC → M1: interacción + bote + zona\n")
cat("       AIC:", round(AIC(modelo_RCSC), 1),
    "| Dev.Expl:", round(summary(modelo_RCSC)$dev.expl*100, 1), "%",
    "| Dispersión:", round(sum(residuals(modelo_RCSC,"pearson")^2)/modelo_RCSC$df.residual, 3), "\n\n")
cat("AS   → M3: aditivo + bote + zona\n")
cat("       AIC:", round(AIC(modelo_AS), 1),
    "| Dev.Expl:", round(summary(modelo_AS)$dev.expl*100, 1), "%",
    "| Dispersión:", round(sum(residuals(modelo_AS,"pearson")^2)/modelo_AS$df.residual, 3), "\n\n")
cat("✓ Modelos guardados en outputs/modelos/rds/\n")
cat("✓ Tablas guardadas en outputs/modelos/tablas/\n")
cat("  → Siguiente paso: 03_diagnosticos_seleccion.R\n")