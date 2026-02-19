# ==============================================================================
# PREPARACIÓN DE DATOS - NUEVO DATASET COMPLETO
# ==============================================================================

library(tidyverse)
library(lubridate)
library(patchwork)
library(scales)

# ==============================================================================
# 1. CARGAR Y LIMPIAR FECHAS
# ==============================================================================

langosta_data <- read.csv("data-langosta-JF/inputs/final_data_JF.csv", 
                          header = TRUE, stringsAsFactors = FALSE) |> 
  mutate(
    Fecha = Fecha |> 
      str_replace_all(c(
        "sept" = "sep",
        "ago"  = "aug",
        "dic"  = "dec",
        "ene"  = "jan",
        "abr"  = "apr"
      )) |> 
      dmy(),
    mes  = month(Fecha),
    año  = year(Fecha),
    Temporada_nueva = if_else(mes >= 10,
                              paste0(año, "-", año + 1),
                              paste0(año - 1, "-", año)),
    temporada_cod = case_when(
      mes >= 10 & mes <= 12 ~ 1,
      mes >= 1  & mes <= 5  ~ 2
    ),
    Isla     = as.factor(Isla),
    Mat_Bote = as.factor(Mat_Bote),
    Zona     = as.factor(Zona)
  ) |> 
  filter(mes %in% c(10:12, 1:5))

cat("NAs en Fecha:", sum(is.na(langosta_data$Fecha)), "\n")
cat("Filas después de filtro de meses:", nrow(langosta_data), "\n")
cat("Islas:", paste(levels(langosta_data$Isla), collapse = ", "), "\n\n")

# ==============================================================================
# 2. FUNCIONES DE AGREGACIÓN
# ==============================================================================

# Agrega a nivel de viaje (sin zona o con zona explícita en grupos)
agregar_viajes <- function(data, por_zona = FALSE) {
  grupos <- if(por_zona) {
    c("Cod_Embarque", "Isla", "Fecha", "Temporada_nueva", 
      "temporada_cod", "Zona", "Mat_Bote")
  } else {
    c("Cod_Embarque", "Isla", "Fecha", "Temporada_nueva", 
      "temporada_cod", "Mat_Bote")
  }
  data |> 
    mutate(trap = 1) |> 
    reframe(
      Com        = sum(Com,    na.rm = TRUE),
      No_com     = sum(No_com, na.rm = TRUE),
      Total      = Com + No_com,
      traps      = sum(trap,   na.rm = TRUE),
      CPUE_total = Total / traps,
      CPUE_com   = Com   / traps,
      .by = all_of(grupos)
    ) |> 
    mutate(
      year_season = as.integer(substr(Temporada_nueva, 1, 4)),
      mes         = month(Fecha)
    )
}

# Agrega a nivel de viaje asignando zona donde más trampas puso el bote
zona_dominante <- function(data) {
  data |> 
    mutate(trap = 1) |> 
    group_by(Cod_Embarque) |> 
    mutate(
      Zona_dom = {
        zt <- table(Zona)
        names(zt)[which.max(zt)]
      }
    ) |> 
    ungroup() |> 
    reframe(
      Com        = sum(Com,    na.rm = TRUE),
      No_com     = sum(No_com, na.rm = TRUE),
      Total      = Com + No_com,
      traps      = sum(trap,   na.rm = TRUE),
      CPUE_total = Total / traps,
      CPUE_com   = Com   / traps,
      Zona       = first(Zona_dom),
      .by = c(Cod_Embarque, Isla, Fecha, Temporada_nueva, temporada_cod, Mat_Bote)
    ) |> 
    mutate(
      year_season = as.integer(substr(Temporada_nueva, 1, 4)),
      mes         = month(Fecha),
      Zona        = as.factor(Zona)
    )
}

# Filtra y convierte factores para modelado
filtrar_modelo <- function(data) {
  out <- data |> 
    filter(traps > 5, CPUE_total > 0) |> 
    mutate(
      year_season   = as.factor(year_season),
      temporada_cod = as.factor(temporada_cod),
      Mat_Bote      = as.factor(Mat_Bote)
    )
  if("Zona" %in% names(out)) {
    out <- out |> mutate(Zona = as.factor(Zona))
  }
  return(out)
}

# ==============================================================================
# 3. CREAR DATASETS
# ==============================================================================

zonas_validas <- c("1","2","3","4","5","6","7","8","9","10","11")

# --- RCSC ---
# Una fila por viaje con zona dominante (para modelar)
langosta_RCSC_mod <- langosta_data |> 
  filter(Isla == "RCSC") |> 
  zona_dominante() |> 
  filtrar_modelo() |> 
  filter(Zona %in% zonas_validas) |> 
  mutate(Zona = droplevels(Zona))

# Agrupado por zona (para descriptivos espaciales)
langosta_RCSC_porzona <- langosta_data |> 
  filter(Isla == "RCSC") |> 
  agregar_viajes(por_zona = TRUE) |> 
  filtrar_modelo() |> 
  filter(Zona %in% zonas_validas) |> 
  mutate(Zona = droplevels(Zona))

# --- AS ---
langosta_AS_mod <- langosta_data |> 
  filter(Isla == "AS") |> 
  zona_dominante() |> 
  filtrar_modelo() |> 
  filter(Zona %in% zonas_validas) |> 
  mutate(Zona = droplevels(Zona))

langosta_AS_porzona <- langosta_data |> 
  filter(Isla == "AS") |> 
  agregar_viajes(por_zona = TRUE) |> 
  filtrar_modelo() |> 
  filter(Zona %in% zonas_validas) |> 
  mutate(Zona = droplevels(Zona))

# --- ID ---
langosta_ID_mod <- langosta_data |> 
  filter(Isla == "ID") |> 
  zona_dominante() |> 
  filtrar_modelo()

# ==============================================================================
# 4. VERIFICACIÓN
# ==============================================================================

cat("=== VERIFICACIÓN ===\n\n")
cat("RCSC (zonadom):  ", nrow(langosta_RCSC_mod), "viajes |",
    n_distinct(langosta_RCSC_mod$Zona), "zonas\n")
cat("RCSC (porzona):  ", nrow(langosta_RCSC_porzona), "filas\n\n")
cat("AS   (zonadom):  ", nrow(langosta_AS_mod), "viajes |",
    n_distinct(langosta_AS_mod$Zona), "zonas\n")
cat("AS   (porzona):  ", nrow(langosta_AS_porzona), "filas\n\n")
cat("ID   (zonadom):  ", nrow(langosta_ID_mod), "viajes\n\n")

cat("¿Una fila por viaje?\n")
cat("RCSC duplicados:", sum(duplicated(langosta_RCSC_mod$Cod_Embarque)), "\n")
cat("AS   duplicados:", sum(duplicated(langosta_AS_mod$Cod_Embarque)), "\n")
cat("ID   duplicados:", sum(duplicated(langosta_ID_mod$Cod_Embarque)), "\n\n")

# ==============================================================================
# 5. GUARDAR
# ==============================================================================

write.csv(langosta_RCSC_mod,     
          "data-langosta-JF/inputs/clean/langosta_RCSC.csv",        row.names = FALSE)
write.csv(langosta_RCSC_porzona, 
          "data-langosta-JF/inputs/clean/langosta_RCSC_porzona.csv", row.names = FALSE)
write.csv(langosta_AS_mod,       
          "data-langosta-JF/inputs/clean/langosta_AS.csv",          row.names = FALSE)
write.csv(langosta_AS_porzona,   
          "data-langosta-JF/inputs/clean/langosta_AS_porzona.csv",  row.names = FALSE)
write.csv(langosta_ID_mod,       
          "data-langosta-JF/inputs/clean/langosta_ID.csv",          row.names = FALSE)

cat("✓ Archivos guardados\n")

# ==============================================================================
# 6. GRÁFICOS DESCRIPTIVOS
# ==============================================================================

theme_set(theme_bw(base_size = 11))
colores_temp <- c("Oct-Dic" = "darkred", "Ene-May" = "navy")
formas_temp  <- c("Oct-Dic" = 16, "Ene-May" = 17)

if(!dir.exists("data-langosta-JF/outputs/descriptivo")) {
  dir.create("data-langosta-JF/outputs/descriptivo", recursive = TRUE)
}

# Usamos sinzona para los gráficos (unidad correcta = viaje)
langosta_todas_mod <- bind_rows(
  langosta_RCSC_mod |> mutate(Isla = "RCSC"),
  langosta_AS_mod   |> mutate(Isla = "AS"),
  langosta_ID_mod   |> mutate(Isla = "ID")
) |> 
  mutate(
    Isla            = factor(Isla, levels = c("RCSC", "AS", "ID")),
    year_numeric    = as.numeric(as.character(year_season)),
    time_position   = case_when(
      temporada_cod == "1" ~ year_numeric,
      temporada_cod == "2" ~ year_numeric + 0.6
    ),
    temporada_label = if_else(temporada_cod == "1", "Oct-Dic", "Ene-May")
  )

cpue_nominal <- langosta_todas_mod |> 
  group_by(Isla, year_season, temporada_label, time_position, year_numeric) |> 
  summarise(
    CPUE_media = mean(CPUE_total),
    CPUE_se    = sd(CPUE_total) / sqrt(n()),
    n_viajes   = n(),
    .groups    = "drop"
  ) |> 
  mutate(
    Lower = CPUE_media - 1.96 * CPUE_se,
    Upper = CPUE_media + 1.96 * CPUE_se
  )

# Gráfico 1: CPUE nominal
p1 <- ggplot(cpue_nominal,
             aes(x = time_position, y = CPUE_media,
                 color = temporada_label, group = temporada_label)) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper, fill = temporada_label),
              alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(aes(shape = temporada_label), size = 2.5) +
  facet_wrap(~Isla, ncol = 1, scales = "free_y") +
  scale_color_manual(values = colores_temp) +
  scale_fill_manual(values = colores_temp) +
  scale_shape_manual(values = formas_temp) +
  scale_x_continuous(breaks = seq(2004, 2028, by = 2)) +
  labs(title    = "CPUE Nominal por subsistema y temporada",
       subtitle = "Promedio ± IC 95% | viajes con CPUE > 0 y traps > 5",
       x = "Año de temporada", y = "CPUE (kg/trampa)",
       color = "Período", fill = "Período", shape = "Período") +
  theme(legend.position = "bottom")

ggsave("data-langosta-JF/outputs/descriptivo/01_cpue_nominal.png",
       p1, width = 12, height = 10, dpi = 300)
cat("✓ Gráfico 1: CPUE nominal\n")

# Gráfico 2: Distribución CPUE
p2a <- ggplot(langosta_todas_mod, aes(x = CPUE_total, fill = Isla)) +
  geom_histogram(bins = 40, color = "white", alpha = 0.8) +
  facet_wrap(~Isla, ncol = 1, scales = "free") +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "CPUE total", x = "kg/trampa", y = "Frecuencia") +
  theme(legend.position = "none")

p2b <- ggplot(langosta_todas_mod, aes(x = log(CPUE_total), fill = Isla)) +
  geom_histogram(bins = 40, color = "white", alpha = 0.8) +
  facet_wrap(~Isla, ncol = 1, scales = "free") +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "log(CPUE total)", x = "log(kg/trampa)", y = "Frecuencia") +
  theme(legend.position = "none")

ggsave("data-langosta-JF/outputs/descriptivo/02_distribucion_cpue.png",
       p2a | p2b, width = 12, height = 9, dpi = 300)
cat("✓ Gráfico 2: Distribución CPUE\n")

# Gráfico 3: Esfuerzo
p3 <- ggplot(cpue_nominal,
             aes(x = time_position, y = n_viajes,
                 color = temporada_label, group = temporada_label)) +
  geom_line(linewidth = 1.1) +
  geom_point(aes(shape = temporada_label), size = 2.5) +
  facet_wrap(~Isla, ncol = 1, scales = "free_y") +
  scale_color_manual(values = colores_temp) +
  scale_shape_manual(values = formas_temp) +
  scale_x_continuous(breaks = seq(2006, 2026, by = 2)) +
  labs(title = "Número de viajes por temporada",
       x = "Año de temporada", y = "N° viajes",
       color = "Período", shape = "Período") +
  theme(legend.position = "bottom")

ggsave("data-langosta-JF/outputs/descriptivo/03_esfuerzo_viajes.png",
       p3, width = 12, height = 10, dpi = 300)
cat("✓ Gráfico 3: Esfuerzo\n")

# Gráfico 4: Boxplot anual
p4 <- ggplot(langosta_todas_mod,
             aes(x = year_season, y = CPUE_total, fill = temporada_label)) +
  geom_boxplot(outlier.size = 0.5, outlier.alpha = 0.3, linewidth = 0.4) +
  facet_wrap(~Isla, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = colores_temp) +
  scale_x_discrete(breaks = as.character(seq(2006, 2026, by = 2))) +
  labs(title    = "Distribución CPUE por año y temporada",
       subtitle = "Variabilidad intra-anual por subsistema",
       x = "Año de temporada", y = "CPUE (kg/trampa)",
       fill = "Período") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom")

ggsave("data-langosta-JF/outputs/descriptivo/04_boxplot_anual.png",
       p4, width = 14, height = 10, dpi = 300)
cat("✓ Gráfico 4: Boxplot anual\n")

cat("\n✓ Todo listo. Próximo paso: modelado\n")





# Taylor's power law - RCSC
taylor_RCSC <- dat_RCSC |> 
  group_by(year_season, temporada_cod) |> 
  summarise(
    media    = mean(CPUE_total),
    varianza = var(CPUE_total),
    .groups  = "drop"
  ) |> 
  filter(varianza > 0)

# Ajustar relación log(var) ~ log(media)
mod_taylor <- lm(log(varianza) ~ log(media), data = taylor_RCSC)
p_taylor   <- coef(mod_taylor)[2]

cat("Exponente p de Taylor (RCSC):", round(p_taylor, 2), "\n")
cat("p ≈ 2 → Gamma o log-normal\n")
cat("p ≈ 3 → Inverse Gaussian\n")



taylor_AS <- dat_AS |> 
  group_by(year_season, temporada_cod) |> 
  summarise(
    media    = mean(CPUE_total),
    varianza = var(CPUE_total),
    .groups  = "drop"
  ) |> 
  filter(varianza > 0)

mod_taylor_AS <- lm(log(varianza) ~ log(media), data = taylor_AS)
p_taylor_AS   <- coef(mod_taylor_AS)[2]

cat("Exponente p de Taylor (AS):", round(p_taylor_AS, 2), "\n")



