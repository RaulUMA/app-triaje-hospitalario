library(shiny)
library(bslib)
library(dplyr)
library(ggplot2)

# 1. Carga de objetos precalculados
datos <- readRDS("datos_app.rds")

triage        <- datos$triage
cont_vars     <- datos$cont_vars
triage_bins   <- datos$triage_bins
items_basales <- datos$items_basales
cols_dx       <- datos$cols_dx
cols_rec      <- datos$cols_rec
reglas_all    <- datos$reglas_all
reglas_v2     <- datos$reglas_v2
reglas_contra <- datos$reglas_contra
historico     <- datos$historico

# Limpieza de listas de antecedentes en las reglas
limpiar_lhs <- function(df) {
  df$lhs_list <- lapply(df$lhs_list, function(x) {
    vals <- trimws(as.character(x))
    vals[nzchar(vals)]
  })
  df$RHS <- trimws(as.character(df$RHS))
  df$LHS <- trimws(as.character(df$LHS))
  df
}

reglas_all    <- limpiar_lhs(reglas_all)
reglas_v2     <- limpiar_lhs(reglas_v2)
reglas_contra <- limpiar_lhs(reglas_contra)

# Matriz binaria del histórico para consultas FCA rápidas
mat_hist_df <- historico[, c(cols_dx, cols_rec), drop = FALSE]
mat_dx_rec  <- as.matrix(sapply(mat_hist_df, function(col) {
  v <- as.integer(col == 1)
  v[is.na(v)] <- 0L
  v
}))
colnames(mat_dx_rec) <- c(cols_dx, cols_rec)

# 2. Discretización idéntica a la sección 3.1.2
discretizar_fila <- function(vals) {
  cats <- c(
    Edad_Cat       = as.character(cut(vals$Age_Years,        breaks = c(0, 65, 80, Inf),       labels = c("Adulto", "Mayor_65", "Anciano_80"), right = FALSE)),
    PAS_Cat        = as.character(cut(vals$Systolic_BP_mmHg, breaks = c(0, 90, 140, 180, Inf), labels = c("Hipotension", "Normal", "Hipertension", "Crisis_HTA"), right = FALSE)),
    FC_Cat         = as.character(cut(vals$Heart_Rate_bpm,   breaks = c(0, 60, 100, 120, Inf), labels = c("Bradicardia", "Normal", "Taquicardia", "Taquicardia_Severa"), right = FALSE)),
    SpO2_Cat       = as.character(cut(vals$SpO2_pct,         breaks = c(0, 88, 92, 101),       labels = c("Hipoxemia_Severa", "Hipoxemia_Moderada", "Normal"), right = FALSE)),
    Temp_Cat       = as.character(cut(vals$Temp_C,           breaks = c(0, 36, 38, 39, Inf),   labels = c("Hipotermia", "Normal", "Fiebre", "Fiebre_Alta"), right = FALSE)),
    WBC_Cat        = as.character(cut(vals$WBC_10e3_uL,      breaks = c(0, 4, 12, Inf),        labels = c("Leucopenia", "Normal", "Leucocitosis"), right = FALSE)),
    Troponina_Cat  = as.character(cut(vals$Troponin_I_ng_L,  breaks = c(0, 50, 150, Inf),      labels = c("Normal", "Elevada", "Muy_Elevada"), right = FALSE)),
    Lactato_Cat    = as.character(cut(vals$Lactate_mmol_L,   breaks = c(0, 2, 4, Inf),         labels = c("Normal", "Elevado", "Critico"), right = FALSE)),
    Creatinina_Cat = as.character(cut(vals$Creatinine_mg_dL, breaks = c(0, 1.3, 2.0, Inf),     labels = c("Normal", "Elevada_Leve", "Elevada_Grave"), right = FALSE)),
    Glucosa_Cat    = as.character(cut(vals$Glucose_mg_dL,    breaks = c(0, 250, 400, Inf),     labels = c("Normal", "Hiperglucemia", "Hiperglucemia_Severa"), right = FALSE))
  )
  cats <- cats[!is.na(cats)]
  if (length(cats) == 0) return(character(0))
  etiquetas <- paste0(names(cats), "=", cats)
  etiquetas[!(etiquetas %in% items_basales)]
}

filtrar_activas <- function(items_pac, df_reglas) {
  if (nrow(df_reglas) == 0 || length(items_pac) == 0) {
    return(df_reglas[0, , drop = FALSE])
  }
  idx <- vapply(df_reglas$lhs_list, function(lhs_i) {
    length(lhs_i) > 0 && all(lhs_i %in% items_pac)
  }, logical(1))
  res <- df_reglas[idx, , drop = FALSE]
  if (nrow(res) > 0) {
    res <- res[order(-res$lift, -res$confidence), , drop = FALSE]
  }
  res
}

nombre_bonito <- function(x) {
  gsub("_", " ", sub("^(DX_|REC_|NO_REC_|RF_|SYM_|LAB_)", "", x))
}

# 3. Motor de inferencia (arules + reglas negativas + cierre exacto FCA)
analizar_paciente <- function(items_pac, n_na, df_reglas) {
  activas <- filtrar_activas(items_pac, df_reglas)
  dx      <- unique(activas$RHS[grepl("^DX_", activas$RHS)])
  rec     <- unique(activas$RHS[grepl("^REC_", activas$RHS)])
  alertas <- character(0)
  estado  <- "OK"
  
  if (n_na >= 3) {
    alertas <- c(alertas, paste0("Incertidumbre pre-analítica: faltan ", n_na, " variables continuas (NA)."))
    estado  <- "ALERTA"
  }
  
  # Reglas negativas automáticas (Cuestión A)
  items_mas_dx   <- unique(c(items_pac, dx))
  contra_activas <- filtrar_activas(items_mas_dx, reglas_contra)
  bloq_neg       <- unique(sub("^NO_", "", contra_activas$RHS))
  
  # Controles directos de seguridad ya usados en v2
  bloq_manual <- character(0)
  if ("REC_Avoid_Anticoagulation_IVC_Filter_Endoscopy" %in% rec) {
    bloq_manual <- c(
      bloq_manual,
      "REC_Dual_Antiplatelet_Heparin",
      "REC_CT_Angiogram_Anticoagulation",
      "REC_Stroke_Unit_IV_Thrombolysis"
    )
  }
  if ("REC_Restrict_Fluids_Early_Vasopressors" %in% rec) {
    bloq_manual <- c(
      bloq_manual,
      "REC_ICU_Norepinephrine_Fluids",
      "REC_IV_Furosemide_Oxygen"
    )
  }
  
  rec_bloqueadas <- intersect(rec, unique(c(bloq_neg, bloq_manual)))
  rec_final      <- setdiff(rec, rec_bloqueadas)
  
  if (length(rec_bloqueadas) > 0) {
    alertas <- c(
      alertas,
      paste0(
        "Contraindicación detectada: se bloquean ",
        paste(rec_bloqueadas, collapse = ", "),
        "."
      )
    )
    estado <- "ALERTA"
  }
  
  # Validación y cierre exacto en el histórico (FCA)
  n_exacto        <- 0L
  bloqueado_fca   <- FALSE
  dx_exacto       <- character(0)
  rec_exacto      <- character(0)
  dx_reglas       <- dx
  rec_reglas      <- rec_final
  idx_similares   <- integer(0)
  tipo_similitud  <- "Sin diagnósticos propuestos"
  
  if (length(dx) > 0) {
    dx_validos <- intersect(dx, colnames(mat_dx_rec))
    if (length(dx_validos) > 0) {
      coincidencias <- rowSums(mat_dx_rec[, dx_validos, drop = FALSE])
      mask_exacto   <- coincidencias == length(dx_validos)
      n_exacto      <- sum(mask_exacto)
      
      if (n_exacto > 0) {
        sub_mat        <- mat_dx_rec[mask_exacto, , drop = FALSE]
        cierre         <- colnames(sub_mat)[colSums(sub_mat) == n_exacto]
        dx_exacto      <- intersect(cierre, cols_dx)
        rec_exacto     <- setdiff(intersect(cierre, cols_rec), rec_bloqueadas)
        dx_reglas      <- setdiff(dx, dx_exacto)
        rec_reglas     <- setdiff(rec_final, rec_exacto)
        idx_similares  <- which(mask_exacto)
        tipo_similitud <- "Coincidencia exacta con el concepto formal (mismos DX)"
      } else {
        if (length(dx_validos) >= 3) {
          bloqueado_fca <- TRUE
          estado        <- "BLOQUEADO"
          alertas <- c(
            alertas,
            "Anomalía FCA: esta combinación de 3 o más diagnósticos no aparece en el histórico. Revisar la historia clínica."
          )
        } else {
          estado <- "ALERTA"
          alertas <- c(
            alertas,
            "Combinación de diagnósticos no observada previamente en el histórico."
          )
        }
        max_c <- max(coincidencias)
        if (max_c > 0) {
          idx_similares  <- which(coincidencias == max_c)
          tipo_similitud <- paste0("Coincidencia parcial más cercana (", max_c, " de ", length(dx_validos), " DX)")
        } else {
          tipo_similitud <- "Sin pacientes similares en el histórico"
        }
      }
    }
  } else if (nrow(activas) == 0) {
    alertas <- c(alertas, "No se han activado reglas con los umbrales seleccionados. Puedes probar con todas las reglas no redundantes (v1).")
    estado  <- "SIN REGLAS"
  }
  
  list(
    estado          = estado,
    n_na            = n_na,
    items_pac       = items_pac,
    activas         = activas,
    contra_activas  = contra_activas,
    dx_total        = dx,
    rec_final       = rec_final,
    rec_bloqueadas  = rec_bloqueadas,
    dx_exacto       = dx_exacto,
    rec_exacto      = rec_exacto,
    dx_reglas       = dx_reglas,
    rec_reglas      = rec_reglas,
    n_exacto        = n_exacto,
    bloqueado_fca   = bloqueado_fca,
    idx_similares   = idx_similares,
    tipo_similitud  = tipo_similitud,
    alertas         = alertas
  )
}

# 4. Interfaz de usuario
ui <- fluidPage(
  theme = bs_theme(version = 5, bootswatch = "flatly"),
  titlePanel("Soporte a la decisión en triaje hospitalario"),
  p(class = "text-muted", "Reglas de asociación (arules), reglas negativas y validación exacta basada en FCA."),
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      radioButtons(
        "modo",
        "Entrada de paciente:",
        choices = c("Caso de triaje (15 casos)" = "triage", "Paciente manual" = "manual"),
        selected = "triage"
      ),
      radioButtons(
        "motor",
        "Conjunto de reglas:",
        choices = c(
          "Reglas precisas (v2: conf >= 0,85 y lift >= 5)" = "v2",
          "Todas no redundantes (v1)" = "v1"
        ),
        selected = "v2"
      ),
      hr(),
      conditionalPanel(
        condition = "input.modo == 'triage'",
        selectInput("caso_id", "Selecciona un caso:", choices = triage$Case_ID, selected = triage$Case_ID[1]),
        uiOutput("resumen_lateral_triage")
      ),
      conditionalPanel(
        condition = "input.modo == 'manual'",
        p(class = "small text-muted", "Deja en blanco cualquier prueba no realizada (se tratará como NA)."),
        numericInput("m_Age_Years",        "Edad (años)",          value = 68,   min = 0, max = 120),
        numericInput("m_Systolic_BP_mmHg", "PAS (mmHg)",           value = 115,  min = 30, max = 300),
        numericInput("m_Heart_Rate_bpm",   "FC (lpm)",             value = 105,  min = 20, max = 250),
        numericInput("m_SpO2_pct",         "SpO2 (%)",             value = 94,   min = 40, max = 100),
        numericInput("m_Temp_C",           "Temperatura (°C)",     value = 37.0, min = 30, max = 44, step = 0.1),
        numericInput("m_WBC_10e3_uL",      "Leucocitos (10^3/uL)", value = NA,   min = 0, max = 100, step = 0.1),
        numericInput("m_Troponin_I_ng_L",  "Troponina I (ng/L)",   value = NA,   min = 0, max = 50000),
        numericInput("m_Lactate_mmol_L",   "Lactato (mmol/L)",     value = NA,   min = 0, max = 30, step = 0.1),
        numericInput("m_Creatinine_mg_dL", "Creatinina (mg/dL)",   value = NA,   min = 0, max = 25, step = 0.1),
        numericInput("m_Glucose_mg_dL",    "Glucosa (mg/dL)",      value = NA,   min = 0, max = 1500),
        selectizeInput(
          "m_bins",
          "Antecedentes, síntomas y alarmas:",
          choices = setNames(triage_bins, sapply(triage_bins, nombre_bonito)),
          multiple = TRUE,
          options = list(placeholder = "Busca síntomas, RF o LAB...")
        )
      )
    ),
    
    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel(
          "Diagnóstico y recomendación",
          br(),
          uiOutput("panel_kpis"),
          uiOutput("panel_alertas"),
          fluidRow(
            column(
              6,
              div(
                class = "card mb-3",
                div(class = "card-header fw-bold", "Inferencia exacta (cierre FCA del histórico)"),
                div(class = "card-body", uiOutput("panel_fca"))
              )
            ),
            column(
              6,
              div(
                class = "card mb-3",
                div(class = "card-header fw-bold", "Reglas probabilísticas adicionales (arules)"),
                div(class = "card-body", uiOutput("panel_arules"))
              )
            )
          ),
          div(
            class = "card mb-3",
            div(class = "card-header fw-bold", "Perfil activo del paciente"),
            div(class = "card-body", uiOutput("panel_perfil"))
          )
        ),
        
        tabPanel(
          "Reglas activadas y clúster histórico",
          br(),
          h5("Reglas positivas activadas para este paciente"),
          tableOutput("tabla_reglas_pac"),
          hr(),
          h5("Reglas negativas de contraindicación activadas"),
          uiOutput("ui_contra_pac"),
          hr(),
          h5("Pacientes históricos más similares"),
          uiOutput("info_cluster"),
          tableOutput("tabla_similares")
        ),
        
        tabPanel(
          "Explorador del hospital",
          br(),
          fluidRow(
            column(
              4,
              selectInput(
                "filtro_unidad",
                "Unidad hospitalaria:",
                choices = c("Todas", sort(unique(historico$Hospital_Unit))),
                selected = "Todas"
              )
            ),
            column(
              4,
              selectInput(
                "filtro_dx",
                "Síndrome / Diagnóstico (DX):",
                choices = c("Todos", setNames(cols_dx, sapply(cols_dx, nombre_bonito))),
                selected = "Todos"
              )
            ),
            column(
              4,
              sliderInput("min_lift", "Lift mínimo:", min = 1, max = 40, value = 5, step = 1)
            )
          ),
          fluidRow(
            column(
              6,
              h6("Frecuencia de diagnósticos en la unidad seleccionada"),
              plotOutput("plot_unidad", height = "320px")
            ),
            column(
              6,
              h6("Grafo de asociaciones (top 15 reglas filtradas)"),
              plotOutput("plot_grafo", height = "320px")
            )
          ),
          hr(),
          h6("Reglas filtradas"),
          tableOutput("tabla_explorador")
        )
      )
    )
  )
)

# 5. Lógica del servidor
server <- function(input, output, session) {
  
  datos_paciente <- reactive({
    if (input$modo == "triage") {
      fila <- triage[triage$Case_ID == input$caso_id, , drop = FALSE]
      vals_cont <- fila[, cont_vars, drop = FALSE]
      items_cont <- discretizar_fila(vals_cont)
      bins_activos <- triage_bins[vapply(triage_bins, function(col) isTRUE(fila[[col]] == 1), logical(1))]
      items_pac <- unique(c(items_cont, bins_activos))
      n_na <- sum(is.na(vals_cont))
      vars_na <- cont_vars[is.na(vals_cont)]
      list(
        id = fila$Case_ID[1],
        vals_cont = vals_cont,
        items_cont = items_cont,
        bins_activos = bins_activos,
        items_pac = items_pac,
        n_na = n_na,
        vars_na = vars_na
      )
    } else {
      vals_cont <- data.frame(
        Age_Years        = as.numeric(input$m_Age_Years),
        Systolic_BP_mmHg = as.numeric(input$m_Systolic_BP_mmHg),
        Heart_Rate_bpm   = as.numeric(input$m_Heart_Rate_bpm),
        SpO2_pct         = as.numeric(input$m_SpO2_pct),
        Temp_C           = as.numeric(input$m_Temp_C),
        WBC_10e3_uL      = as.numeric(input$m_WBC_10e3_uL),
        Troponin_I_ng_L  = as.numeric(input$m_Troponin_I_ng_L),
        Lactate_mmol_L   = as.numeric(input$m_Lactate_mmol_L),
        Creatinine_mg_dL = as.numeric(input$m_Creatinine_mg_dL),
        Glucose_mg_dL    = as.numeric(input$m_Glucose_mg_dL)
      )
      items_cont <- discretizar_fila(vals_cont)
      bins_activos <- if (is.null(input$m_bins)) character(0) else input$m_bins
      items_pac <- unique(c(items_cont, bins_activos))
      n_na <- sum(is.na(vals_cont))
      vars_na <- cont_vars[is.na(vals_cont)]
      list(
        id = "Paciente manual",
        vals_cont = vals_cont,
        items_cont = items_cont,
        bins_activos = bins_activos,
        items_pac = items_pac,
        n_na = n_na,
        vars_na = vars_na
      )
    }
  })
  
  resultado <- reactive({
    p <- datos_paciente()
    df_r <- if (input$motor == "v2") reglas_v2 else reglas_all
    analizar_paciente(p$items_pac, p$n_na, df_r)
  })
  
  output$resumen_lateral_triage <- renderUI({
    p <- datos_paciente()
    tagList(
      p(class = "small mb-1", strong("Ítems activos: "), length(p$items_pac)),
      p(class = "small mb-0", strong("Pruebas ausentes (NA): "), p$n_na)
    )
  })
  
  output$panel_kpis <- renderUI({
    res <- resultado()
    clase_estado <- switch(
      res$estado,
      "OK"         = "card bg-success text-white mb-3",
      "ALERTA"     = "card bg-warning text-dark mb-3",
      "BLOQUEADO"  = "card bg-danger text-white mb-3",
      "card bg-secondary text-white mb-3"
    )
    fluidRow(
      column(
        4,
        div(
          class = clase_estado,
          div(
            class = "card-body text-center",
            div(class = "small", "Estado de seguridad"),
            div(class = "fs-4 fw-bold", res$estado)
          )
        )
      ),
      column(
        4,
        div(
          class = "card bg-light mb-3",
          div(
            class = "card-body text-center",
            div(class = "small text-muted", "Variables continuas en NA"),
            div(class = "fs-4 fw-bold", res$n_na)
          )
        )
      ),
      column(
        4,
        div(
          class = "card bg-light mb-3",
          div(
            class = "card-body text-center",
            div(class = "small text-muted", "Casos históricos exactos (FCA)"),
            div(class = "fs-4 fw-bold", res$n_exacto)
          )
        )
      )
    )
  })
  
  output$panel_alertas <- renderUI({
    res <- resultado()
    if (length(res$alertas) == 0) {
      return(div(class = "alert alert-success", role = "alert", "Sin alertas de seguridad ni incompatibilidades detectadas."))
    }
    clase <- if (res$bloqueado_fca) "alert alert-danger" else "alert alert-warning"
    tagList(lapply(res$alertas, function(a) {
      div(class = clase, role = "alert", a)
    }))
  })
  
  output$panel_fca <- renderUI({
    res <- resultado()
    if (res$bloqueado_fca) {
      return(p(class = "text-danger fw-bold mb-0", "Recomendación bloqueada: revisar historia clínica."))
    }
    if (res$n_exacto == 0) {
      return(p(class = "text-muted mb-0", "No existe un concepto exacto con estos diagnósticos en el histórico."))
    }
    tagList(
      p(class = "small text-muted", paste0("Atributos compartidos por los ", res$n_exacto, " episodios del mismo grupo:")),
      p(strong("DX exactos: "), if (length(res$dx_exacto) > 0) paste(res$dx_exacto, collapse = ", ") else "Ninguno"),
      p(class = "mb-0", strong("REC exactas: "), if (length(res$rec_exacto) > 0) paste(res$rec_exacto, collapse = ", ") else "Ninguna")
    )
  })
  
  output$panel_arules <- renderUI({
    res <- resultado()
    if (res$bloqueado_fca) {
      return(p(class = "text-danger mb-0", "Salidas probabilísticas retenidas por anomalía FCA."))
    }
    tagList(
      p(strong("DX por reglas (no en cierre exacto): "), if (length(res$dx_reglas) > 0) paste(res$dx_reglas, collapse = ", ") else "Ninguno"),
      p(strong("REC por reglas (no en cierre exacto): "), if (length(res$rec_reglas) > 0) paste(res$rec_reglas, collapse = ", ") else "Ninguna"),
      if (length(res$rec_bloqueadas) > 0) {
        p(class = "text-danger mb-0", strong("REC bloqueadas por seguridad: "), paste(res$rec_bloqueadas, collapse = ", "))
      } else {
        p(class = "text-muted small mb-0", "Ningún tratamiento ha sido bloqueado.")
      }
    )
  })
  
  output$panel_perfil <- renderUI({
    p <- datos_paciente()
    tagList(
      p(strong("Constantes alteradas (escalado cut): "), if (length(p$items_cont) > 0) paste(p$items_cont, collapse = ", ") else "Ninguna"),
      p(strong("Antecedentes, síntomas y alarmas: "), if (length(p$bins_activos) > 0) paste(p$bins_activos, collapse = ", ") else "Ninguno"),
      p(class = "mb-0", strong("Variables en NA: "), if (length(p$vars_na) > 0) paste(p$vars_na, collapse = ", ") else "Ninguna")
    )
  })
  
  output$tabla_reglas_pac <- renderTable({
    res <- resultado()
    if (nrow(res$activas) == 0) {
      return(data.frame(Mensaje = "No se activan reglas con el umbral actual."))
    }
    cols <- intersect(c("LHS", "RHS", "support", "confidence", "lift", "kulczynski"), names(res$activas))
    df <- head(res$activas[, cols, drop = FALSE], 25)
    for (col in intersect(c("support", "confidence", "lift", "kulczynski"), names(df))) {
      df[[col]] <- round(df[[col]], 3)
    }
    df
  })
  
  output$ui_contra_pac <- renderUI({
    res <- resultado()
    if (nrow(res$contra_activas) == 0) {
      return(p(class = "text-muted", "No se ha activado ninguna regla negativa de contraindicación."))
    }
    df <- res$contra_activas[, intersect(c("LHS", "RHS", "support", "confidence", "lift", "count"), names(res$contra_activas)), drop = FALSE]
    for (col in intersect(c("support", "confidence", "lift"), names(df))) {
      df[[col]] <- round(df[[col]], 3)
    }
    renderTable(df)
  })
  
  output$info_cluster <- renderUI({
    res <- resultado()
    tagList(
      p(class = "mb-1", strong("Tipo de coincidencia: "), res$tipo_similitud),
      p(class = "text-muted small", strong("Episodios encontrados: "), length(res$idx_similares))
    )
  })
  
  output$tabla_similares <- renderTable({
    res <- resultado()
    if (length(res$idx_similares) == 0) {
      return(data.frame(Mensaje = "Sin episodios similares para mostrar."))
    }
    sub_idx <- head(res$idx_similares, 15)
    sub_h   <- historico[sub_idx, , drop = FALSE]
    dx_txt  <- apply(mat_dx_rec[sub_idx, cols_dx, drop = FALSE], 1, function(r) paste(cols_dx[r == 1], collapse = ", "))
    rec_txt <- apply(mat_dx_rec[sub_idx, cols_rec, drop = FALSE], 1, function(r) paste(cols_rec[r == 1], collapse = ", "))
    data.frame(
      Patient_ID = sub_h$Patient_ID,
      Unidad     = sub_h$Hospital_Unit,
      DX         = dx_txt,
      REC        = rec_txt,
      stringsAsFactors = FALSE
    )
  })
  
  reglas_explorador <- reactive({
    df <- reglas_all[reglas_all$lift >= input$min_lift, , drop = FALSE]
    if (input$filtro_unidad != "Todas") {
      idx_u <- which(historico$Hospital_Unit == input$filtro_unidad)
      mat_u <- mat_dx_rec[idx_u, , drop = FALSE]
      items_u <- colnames(mat_u)[colSums(mat_u) > 0]
      df <- df[df$RHS %in% items_u, , drop = FALSE]
    }
    if (input$filtro_dx != "Todos") {
      df <- df[df$RHS == input$filtro_dx | grepl(input$filtro_dx, df$LHS, fixed = TRUE), , drop = FALSE]
    }
    df <- df[order(-df$lift, -df$confidence), , drop = FALSE]
    df
  })
  
  output$plot_unidad <- renderPlot({
    if (input$filtro_unidad == "Todas") {
      mat_u <- mat_dx_rec[, cols_dx, drop = FALSE]
    } else {
      idx_u <- which(historico$Hospital_Unit == input$filtro_unidad)
      mat_u <- mat_dx_rec[idx_u, cols_dx, drop = FALSE]
    }
    freq <- colSums(mat_u)
    df_f <- data.frame(
      DX = sapply(names(freq), nombre_bonito),
      Episodios = as.integer(freq),
      stringsAsFactors = FALSE
    )
    df_f <- df_f[df_f$Episodios > 0, , drop = FALSE]
    validate(need(nrow(df_f) > 0, "No hay diagnósticos en esta unidad."))
    df_f <- head(df_f[order(-df_f$Episodios), , drop = FALSE], 12)
    
    ggplot(df_f, aes(x = reorder(DX, Episodios), y = Episodios)) +
      geom_col(fill = "#2C7FB8") +
      coord_flip() +
      theme_minimal() +
      labs(x = NULL, y = "Número de episodios")
  })
  
  output$plot_grafo <- renderPlot({
    df <- head(reglas_explorador(), 15)
    validate(need(nrow(df) > 0, "No hay reglas que cumplan estos filtros."))
    
    lhs_nodes <- unique(df$LHS)
    rhs_nodes <- unique(df$RHS)
    
    pos_lhs <- data.frame(
      nodo = lhs_nodes,
      x = 1,
      y = seq(length(lhs_nodes), 1, length.out = length(lhs_nodes)),
      etiqueta = sapply(lhs_nodes, function(s) gsub(",", " + ", s)),
      stringsAsFactors = FALSE
    )
    pos_rhs <- data.frame(
      nodo = rhs_nodes,
      x = 2,
      y = seq(length(rhs_nodes), 1, length.out = length(rhs_nodes)),
      etiqueta = rhs_nodes,
      stringsAsFactors = FALSE
    )
    
    aristas <- df |>
      left_join(pos_lhs[, c("nodo", "x", "y")], by = c("LHS" = "nodo")) |>
      rename(x_ini = x, y_ini = y) |>
      left_join(pos_rhs[, c("nodo", "x", "y")], by = c("RHS" = "nodo")) |>
      rename(x_fin = x, y_fin = y)
    
    ggplot() +
      geom_segment(
        data = aristas,
        aes(x = x_ini, y = y_ini, xend = x_fin, yend = y_fin, color = lift),
        linewidth = 0.9,
        alpha = 0.8
      ) +
      geom_point(data = pos_lhs, aes(x = x, y = y), size = 3, color = "#1F4E79") +
      geom_point(data = pos_rhs, aes(x = x, y = y), size = 3, color = "#C0392B") +
      geom_text(data = pos_lhs, aes(x = x - 0.04, y = y, label = etiqueta), hjust = 1, size = 2.6) +
      geom_text(data = pos_rhs, aes(x = x + 0.04, y = y, label = etiqueta), hjust = 0, size = 2.6) +
      scale_color_gradient(low = "#93C5FD", high = "#1E3A8A") +
      coord_cartesian(xlim = c(-0.4, 3.1), clip = "off") +
      theme_void() +
      theme(legend.position = "bottom") +
      labs(color = "Lift")
  })
  
  output$tabla_explorador <- renderTable({
    df <- head(reglas_explorador(), 20)
    if (nrow(df) == 0) {
      return(data.frame(Mensaje = "No hay reglas que cumplan estos filtros."))
    }
    cols <- intersect(c("LHS", "RHS", "support", "confidence", "lift", "kulczynski"), names(df))
    res <- df[, cols, drop = FALSE]
    for (col in intersect(c("support", "confidence", "lift", "kulczynski"), names(res))) {
      res[[col]] <- round(res[[col]], 3)
    }
    res
  })
}

shinyApp(ui = ui, server = server)