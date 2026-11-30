#######################################
### Proyecto final de epidemiologia ###
#######################################

################################################################################
# ANÁLISIS EPIDEMIOLÓGICO TRANSVERSAL: VAPEO Y DIFICULTADES RESPIRATORIAS
# Archivo: Base de Datos Proyecto Final Epidemiología.xlsx
# ##############################################################################

# 1. INSTALACIÓN Y CARGA DE PAQUETES 
paquetes <- c("readxl", "dplyr", "epiR", "logistf")
nuevos <- paquetes[!(paquetes %in% installed.packages()[, "Package"])]
if (length(nuevos)) install.packages(nuevos)

library(readxl)
library(dplyr)
library(epiR)     # Medidas epidemiológicas (OR, RP, Mantel-Haenszel, IC 95%)
library(logistf)  # Regresión logística penalizada de Firth (ideal para n pequeño)

# 2. IMPORTACIÓN Y PREPARACIÓN DE DATOS 
ruta_archivo <- "C:/Users/julio/OneDrive/Documents/Epidemiologia/Proyecto_final/Base de Datos Proyecto Final Epidemiología.xlsx"

df_auditoria <- read_excel(ruta_archivo, sheet = "Base_Completa_Auditoria")

df <- read_excel(ruta_archivo, sheet = "Base_Limpia_Analitica")

# Convertir "No lo recuerdo" (y variantes tipográficas) a NA y crear binarias 1/0
limpiar_binaria <- function(x) {
  ifelse(x == "Sí", 1,
         ifelse(x == "No", 0, NA))
}

df <- df %>%
  mutate(
    # Exposiciones (1 = Sí, 0 = No)
    exp_vape_vida   = limpiar_binaria(Vapeo_Vida_Bin),
    exp_vape_12m    = limpiar_binaria(Vapeo_12m_Bin),
    exp_vape_30d    = limpiar_binaria(Vapeo_30d_Bin),
    exp_cig_30d     = limpiar_binaria(Cigarro_30d_Bin),
    exp_pasiva_vape = limpiar_binaria(Expo_Pasiva_Vapeo_Bin),
    exp_pasiva_tab  = limpiar_binaria(Expo_Pasiva_Tabaco_Bin),
    
    # Desenlaces respiratorios (1 = Sí, 0 = No, "No lo recuerdo" = NA)
    out_sib_12m     = limpiar_binaria(Sib_12m_Bin),
    out_despertares = limpiar_binaria(Despertares_Bin),
    out_tos_noct    = limpiar_binaria(Tos_Nocturna_Bin),
    out_sib_ejerc   = limpiar_binaria(Sib_Ejercicio_Bin),
    out_falta_aire  = limpiar_binaria(Falta_Aire_Bin),
    
    # Covariables / Confusoras
    cov_asma        = limpiar_binaria(Asma_Bin),
    cov_rinitis     = limpiar_binaria(Rinitis_Bin),
    cov_infeccion   = limpiar_binaria(Infeccion_4Sem_Bin),
    
    # Variable ordinal de frecuencia en 30 días para dosis-respuesta
    dosis_vape_30d = factor(
      case_when(
        Vapeo_30Dias %in% c("0 días", "No aplica. Nunca he visto un cigarrillo electrónico") ~ "0 días",
        Vapeo_30Dias %in% c("De 1 a 2 días", "De 3 a 5 días") ~ "1 a 5 días",
        Vapeo_30Dias %in% c("De 6 a 9 días", "De 10 a 19 días") ~ "6 a 19 días",
        TRUE ~ NA_character_
      ),
      levels = c("0 días", "1 a 5 días", "6 a 19 días"),
      ordered = TRUE
    )
  )

################################################################################
# NIVEL 1: ESTADÍSTICA DESCRIPTIVA Y FLUJO DE SELECCIÓN (STROBE)
################################################################################
cat("\n--- 1. AUDITORÍA Y FLUJO DE SELECCIÓN (N = 57) ---\n")
print(table(df_auditoria$Estado_Calidad, useNA = "ifany"))

cat("\n--- 2. DESCRIPTIVOS DE EDAD (n = 42) ---\n")
cat(sprintf("Media: %.2f | DE: %.2f | Mediana: %.1f | RIC: %.1f | Min-Max: %d-%d\n",
            mean(df$Edad), sd(df$Edad), median(df$Edad),
            IQR(df$Edad), min(df$Edad), max(df$Edad)))

# Función para prevalencias puntuales con IC 95% exacto (Clopper-Pearson)
reportar_prevalencia <- function(vector_bin, etiqueta) {
  x <- sum(vector_bin == 1, na.rm = TRUE)
  n <- sum(!is.na(vector_bin))
  test <- binom.test(x, n)
  cat(sprintf("%-30s: %2d/%2d (%.1f%% | IC 95%%: %.1f%% - %.1f%%)\n",
              etiqueta, x, n, (x/n)*100, test$conf.int[1]*100, test$conf.int[2]*100))
}

cat("\n--- 3. PREVALENCIAS CON IC 95% EXACTO ---\n")
reportar_prevalencia(df$exp_vape_vida,   "Vapeo alguna vez")
reportar_prevalencia(df$exp_vape_12m,    "Vapeo últimos 12 meses")
reportar_prevalencia(df$exp_vape_30d,    "Vapeo últimos 30 días")
reportar_prevalencia(df$out_sib_12m,     "Sibilancias últimos 12m")
reportar_prevalencia(df$out_despertares, "Despertares nocturnos")
reportar_prevalencia(df$out_tos_noct,    "Tos seca nocturna")
reportar_prevalencia(df$out_sib_ejerc,   "Sibilancias en ejercicio")
reportar_prevalencia(df$out_falta_aire,  "Falta de aire")
reportar_prevalencia(df$cov_asma,        "Diagnóstico de asma")
reportar_prevalencia(df$cov_rinitis,     "Rinitis alérgica")

cat("\nDistribución de Perfil_Consumo_30d:\n")
print(table(df$Perfil_Consumo_30d))

################################################################################
# NIVEL 2: ANÁLISIS (OR) Y DOSIS-RESPUESTA
################################################################################
# Función estandarizada para tablas 2x2 epidemiológicas:
# Fila 1 = Expuesto (1), Fila 2 = No Expuesto (0)
# Col 1  = Caso (1),     Col 2  = No Caso (0)
analizar_2x2 <- function(datos, col_exp, col_out, titulo) {
  sub <- datos %>% filter(!is.na(.data[[col_exp]]), !is.na(.data[[col_out]]))
  
  a <- sum(sub[[col_exp]] == 1 & sub[[col_out]] == 1)
  b <- sum(sub[[col_exp]] == 1 & sub[[col_out]] == 0)
  c <- sum(sub[[col_exp]] == 0 & sub[[col_out]] == 1)
  d <- sum(sub[[col_exp]] == 0 & sub[[col_out]] == 0)
  
  matriz <- matrix(c(a, c, b, d), nrow = 2,
                   dimnames = list(Exposicion = c("Expuesto", "No Expuesto"),
                                   Desenlace  = c("Caso", "Sano")))
  
  res_epi <- epi.2by2(dat = matriz, method = "cross.sectional", conf.level = 0.95)
  fisher_p <- fisher.test(matriz)$p.value
  
  cat("\n============================================================\n")
  cat("CRUCE:", titulo, sprintf("(n válido = %d)\n", nrow(sub)))
  print(matriz)
  cat(sprintf("Prevalencia en Expuestos: %.1f%% | No expuestos: %.1f%%\n",
              (a/(a+b))*100, (c/(c+d))*100))
  cat(sprintf("OR Cruda: %.2f (IC 95%%: %.2f - %.2f)\n",
              res_epi$massoc.detail$OR.strata.wald$est,
              res_epi$massoc.detail$OR.strata.wald$lower,
              res_epi$massoc.detail$OR.strata.wald$upper))
  cat(sprintf("Razón de Prevalencias (RP): %.2f (IC 95%%: %.2f - %.2f)\n",
              res_epi$massoc.detail$PR.strata.wald$est,
              res_epi$massoc.detail$PR.strata.wald$lower,
              res_epi$massoc.detail$PR.strata.wald$upper))
  cat(sprintf("Valor p Exacto de Fisher: %.4f\n", fisher_p))
}

# Cruce principal y síntomas secundarios
analizar_2x2(df, "exp_vape_12m", "out_sib_12m",     "Vapeo 12m vs. Sibilancias 12m")
analizar_2x2(df, "exp_vape_12m", "out_despertares", "Vapeo 12m vs. Despertares Nocturnos")
analizar_2x2(df, "exp_vape_12m", "out_tos_noct",    "Vapeo 12m vs. Tos Seca Nocturna")
analizar_2x2(df, "exp_vape_12m", "out_sib_ejerc",   "Vapeo 12m vs. Sibilancias Ejercicio")
analizar_2x2(df, "exp_vape_12m", "out_falta_aire",  "Vapeo 12m vs. Falta de Aire")

# Evaluación de gradiente dosis-respuesta (Chi-cuadrado de tendencia)
cat("\n--- GRADIENTE DOSIS-RESPUESTA (Días de vapeo 30d vs. Sibilancias) ---\n")
tabla_dosis <- table(df$dosis_vape_30d, df$out_sib_12m)
print(tabla_dosis)
print(prop.trend.test(x = tabla_dosis[, "1"], n = rowSums(tabla_dosis)))

###################################################################
#### GRAFICOS QUE REPRESENTAN LAS VARIABLES 
###################################################################

library(tidyr)
library(ggplot2)

df <- read_excel(ruta_archivo, sheet = "Base_Limpia_Analitica")

# Gráfico Dosis-Respuesta
df %>%
  filter(Sib_12m_Bin %in% c("Sí", "No")) %>%
  mutate(
    Dosis = case_when(
      Vapeo_30Dias %in% c("0 días", "No aplica. Nunca he visto un cigarrillo electrónico") ~ "0 días",
      Vapeo_30Dias %in% c("De 1 a 2 días", "De 3 a 5 días") ~ "1 a 5 días",
      Vapeo_30Dias %in% c("De 6 a 9 días", "De 10 a 19 días") ~ "6 a 19 días"
    ),
    Dosis = factor(Dosis, levels = c("0 días", "1 a 5 días", "6 a 19 días"))
  ) %>%
  group_by(Dosis) %>%
  summarise(Prevalencia = mean(Sib_12m_Bin == "Sí") * 100, .groups = "drop") %>%
  ggplot(aes(x = Dosis, y = Prevalencia, fill = Dosis)) +
  geom_col(width = 0.55, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%", Prevalencia)), vjust = -0.5, fontface = "bold") +
  scale_y_continuous(limits = c(0, 85)) +
  labs(
    title = "Prevalencia de Sibilancias según Días de Vapeo (30 días)",
    subtitle = "Prueba de tendencia lineal: p = 0.0018",
    x = "Frecuencia de uso en los últimos 30 días",
    y = "Prevalencia de sibilancias (%)"
  ) +
  theme_minimal(base_size = 12)

# Gráfico de Perfil de Consumo (Consumo Dual vs Exclusivo)
df %>%
  filter(Sib_12m_Bin %in% c("Sí", "No")) %>%
  ggplot(aes(x = Perfil_Consumo_30d, fill = Sib_12m_Bin)) +
  geom_bar(position = "stack", width = 0.6) +
  scale_fill_manual(values = c("No" = "#CBD5E8", "Sí" = "#E31A1C"), name = "Sibilancias (12m)") +
  labs(
    title = "Distribución de Sibilancias según Perfil de Consumo (30 días)",
    x = "Perfil de consumo",
    y = "Número de estudiantes (n)"
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 15, hjust = 1))

# Grafico de prevalencias
datos_grafico <- df %>%
  select(
    Vapeo_12m_Bin,
    Sib_12m_Bin,
    Despertares_Bin,
    Tos_Nocturna_Bin,
    Sib_Ejercicio_Bin,
    Falta_Aire_Bin
  ) %>%
  pivot_longer(
    cols = -Vapeo_12m_Bin,
    names_to = "Sintoma_Col",
    values_to = "Respuesta"
  ) %>%
  # Excluir "No lo recuerdo" para mantener los denominadores exactos de cada síntoma
  filter(Respuesta %in% c("Sí", "No"), Vapeo_12m_Bin %in% c("Sí", "No")) %>%
  mutate(
    Sintoma = recode(
      Sintoma_Col,
      "Sib_12m_Bin"       = "Sibilancias\n(12m)",
      "Despertares_Bin"   = "Despertares\nnocturnos",
      "Tos_Nocturna_Bin"  = "Tos seca\nnocturna",
      "Sib_Ejercicio_Bin" = "Sibilancias\nejercicio",
      "Falta_Aire_Bin"    = "Falta de\naire"
    ),
    # Mantener el orden exacto en el eje X
    Sintoma = factor(
      Sintoma,
      levels = c(
        "Sibilancias\n(12m)",
        "Despertares\nnocturnos",
        "Tos seca\nnocturna",
        "Sibilancias\nejercicio",
        "Falta de\naire"
      )
    ),
    Grupo = factor(
      ifelse(Vapeo_12m_Bin == "Sí", "Vapeadores (12m)", "No vapeadores"),
      levels = c("Vapeadores (12m)", "No vapeadores")
    )
  ) %>%
  group_by(Sintoma, Grupo) %>%
  summarise(
    n_validos = n(),
    casos = sum(Respuesta == "Sí"),
    Prevalencia = (casos / n_validos) * 100,
    .groups = "drop"
  )

# 4. Generar el gráfico con ggplot2
grafico_sintomas <- ggplot(datos_grafico, aes(x = Sintoma, y = Prevalencia, fill = Grupo)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  geom_text(
    aes(label = sprintf("%.1f%%", Prevalencia)),
    position = position_dodge(width = 0.75),
    vjust = -0.45,
    size = 3.6,
    fontface = "bold",
    color = "#222222"
  ) +
  scale_fill_manual(
    values = c("Vapeadores (12m)" = "#D95F02", "No vapeadores" = "#7570B3")
  ) +
  scale_y_continuous(
    limits = c(0, 60),
    breaks = seq(0, 60, by = 10),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    title = "Prevalencia de Síntomas Respiratorios según Vapeo (12 meses)",
    subtitle = "Comparación entre estudiantes vapeadores y no vapeadores (n = 42 registros válidos)",
    x = NULL,
    y = "Prevalencia (%)",
    fill = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13.5, hjust = 0.5),
    plot.subtitle = element_text(size = 10, color = "#555555", hjust = 0.5, margin = margin(b = 12)),
    legend.position = "top",
    legend.text = element_text(size = 10.5),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(color = "#222222", size = 10.5),
    axis.title.y = element_text(margin = margin(r = 10))
  )

# Mostrar en pantalla
print(grafico_sintomas)

