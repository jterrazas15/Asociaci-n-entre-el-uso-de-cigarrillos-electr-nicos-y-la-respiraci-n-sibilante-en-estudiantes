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

# 2. IMPORTACIÓN Y PREPARACIÓN DE DATOS ----------------------------------------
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

# ==============================================================================
# NIVEL 1: ESTADÍSTICA DESCRIPTIVA Y FLUJO DE SELECCIÓN (STROBE)
# ==============================================================================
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

# ==============================================================================
# NIVEL 2: ANÁLISIS BIVARIADO CRUDO (OR, RP, FISHER) Y DOSIS-RESPUESTA
# ==============================================================================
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