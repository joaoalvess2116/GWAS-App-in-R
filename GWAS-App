# ── Libraries ─────────────────────────────────────────────────────────────────
library(shiny)
library(DT)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(tidyr)
library(rrBLUP)
library(HardyWeinberg)
library(corrplot)
library(RColorBrewer)

options(scipen = 999)

# ── Tema dos gráficos ─────────────────────────────────────────────────────────
exp_theme <- function() {
  theme_minimal(base_size = 12) +
    theme(
      plot.title       = element_text(face = "bold", size = 13, color = "#2c3e50"),
      plot.subtitle    = element_text(size = 10, color = "#7f8c8d"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#ecf0f1"),
      axis.title       = element_text(size = 11, color = "#2c3e50"),
      axis.text        = element_text(size = 10, color = "#555"),
      legend.title     = element_text(size = 10, face = "bold"),
      legend.text      = element_text(size = 9),
      strip.text       = element_text(face = "bold")
    )
}

COR_PRIM <- "#2980b9"
COR_SEC  <- "#e67e22"

# ── Funções auxiliares ────────────────────────────────────────────────────────

# Filtragem de genótipos: MM=missing marcador, IM=missing indivíduo, H=heterozigotia
# Os limiares são passados como proporções (0-1), não percentagens
filter.fun <- function(geno, IM, MM, H) {
  m <- as.matrix(geno)
  storage.mode(m) <- "numeric"
  if (nrow(m) == 0 || ncol(m) == 0) return(m)
  ind_miss <- rowMeans(is.na(m))  # proporção de NAs por indivíduo
  mrk_miss <- colMeans(is.na(m))  # proporção de NAs por marcador
  f1 <- m[ind_miss < IM, mrk_miss < MM, drop = FALSE]
  if (nrow(f1) == 0 || ncol(f1) == 0) return(f1)
  het <- colMeans(f1 == 0, na.rm = TRUE) 
  het[is.na(het)] <- 1
  f1[, het < H, drop = FALSE]
}

# Definição da Função de Equilíbrio de Hardy-Weinberg
# Conta os três genótipos (AA, AB, BB) e aplica o teste exato de HW
# Devolve NA se o SNP não tiver observações válidas
calc_hw_pvalue <- function(snp) {
  snp <- snp[!is.na(snp)]
  if (length(snp) == 0) return(NA)
  hw_res <- HWExact(c(AA = sum(snp == -1),  # homozigótico de referência
                      AB = sum(snp ==  0),  # heterozigótico
                      BB = sum(snp ==  1)), # homozigótico alternativo
                    verbose = FALSE)
  hw_res$pval
}

# Definição da Função de Limiar de Significância BH (Benjamini-Hochberg)
# Calcula o p-value máximo que ainda passa o critério FDR para um dado alpha
# Devolver 0 significa que nenhum p-value passa (tabela fica vazia no filtro
bh_theoretical_cutoff <- function(pvals, alpha = 0.05) {
  p_sorted <- sort(pvals)
  m        <- length(p_sorted)
  bh_lim   <- (seq_len(m) / m) * alpha # limiar de BH para cada rank
  passed   <- which(p_sorted <= bh_lim)
  if (length(passed) == 0) return(0)
  (max(passed) / m) * alpha
}

# Helper: Painel de valor
value_box <- function(value, title, subtitle = NULL, color = "#2980b9") {
  div(
    style = paste0("background:", color, "; color:white; border-radius:8px;",
                   "padding:16px 20px; text-align:center; height:100%;"),
    tags$div(style = "font-size:11px; font-weight:600; text-transform:uppercase;
                       letter-spacing:1px; opacity:0.85;", title),
    tags$div(style = "font-size:36px; font-weight:700; line-height:1.1;
                       margin:6px 0 2px;", value),
    if (!is.null(subtitle))
      tags$div(style = "font-size:11px; opacity:0.75;", subtitle)
  )
}

# ── Elementos do Design ────────────────────────────────────────────────────────────────
app_css <- "
  .navbar { background-color:#2c3e50 !important; border:none; }
  .navbar-default .navbar-brand,
  .navbar-default .navbar-nav > li > a { color:#ecf0f1 !important; }
  .navbar-default .navbar-nav > .active > a,
  .navbar-default .navbar-nav > li > a:hover {
    color:#fff !important; background-color:#1a252f !important;
  }
  body { background-color:#f8f9fa; }
  .section-title {
    color:#2c3e50; font-weight:700; font-size:15px;
    border-left:4px solid #2980b9; padding-left:10px;
    margin:18px 0 12px;
  }
  .info-text { color:#7f8c8d; font-size:11px; margin-top:4px; }
  .interp-panel {
    background:#eaf4fb; border-left:4px solid #2980b9;
    border-radius:4px; padding:14px 16px; margin-bottom:12px;
  }
  .interp-panel h5 { color:#1a5276; font-weight:700; margin-bottom:8px; margin-top:0; }
  .interp-panel p  { color:#2c3e50; font-size:12px; margin:0; }
  .desc-table { width:100%; font-size:12px; border-collapse:collapse; }
  .desc-table th {
    background:#2c3e50; color:white; padding:7px 10px;
    font-weight:600; font-size:11px; text-align:left;
  }
  .desc-table td { padding:6px 10px; border-bottom:1px solid #dee2e6; }
  .desc-table tr:nth-child(even) td { background:#f2f4f6; }
  .desc-table tr:hover td { background:#d6eaf8; }
  hr { border-color:#dee2e6; margin:14px 0; }

  /* ── Ecrã de upload ── */
  .upload-screen {
    min-height:100vh; display:flex; align-items:center;
    justify-content:center; background:#f0f4f8;
  }
  .upload-card {
    background:white; border-radius:12px;
    box-shadow:0 4px 24px rgba(0,0,0,0.10);
    padding:48px 56px; max-width:480px; width:100%;
    text-align:center;
  }
  .upload-card h2 {
    color:#2c3e50; font-weight:700; margin-bottom:4px;
  }
  .upload-card .subtitle {
    color:#7f8c8d; font-size:13px; margin-bottom:32px;
  }
  .upload-card .group-badge {
    display:inline-block; background:#eaf4fb; color:#2980b9;
    border-radius:20px; padding:4px 14px; font-size:11px;
    font-weight:600; margin-bottom:28px;
  }
  .upload-status {
    margin-top:18px; font-size:12px;
    min-height:20px;
  }
  .upload-status.ok   { color:#27ae60; font-weight:600; }
  .upload-status.err  { color:#e74c3c; font-weight:600; }
  /* Estilizar o fileInput do Shiny */
  .upload-card .btn-file {
    background:#2980b9 !important; color:white !important;
    border:none !important; border-radius:6px !important;
    padding:10px 22px !important; font-size:13px !important;
    font-weight:600 !important; cursor:pointer !important;
  }
  .upload-card .form-control[readonly] { display:none !important; }
  .upload-card .input-group-btn { width:100%; }
"

# ── UI ────────────────────────────────────────────────────────────────────────
ui <- fluidPage(
  tags$head(tags$style(HTML(app_css))),
  
  # Mostra ecrã de upload OU a app completa
  uiOutput("root_ui")
)

# ── Server ────────────────────────────────────────────────────────────────────
server <- function(input, output, session) {
  
  # ── Estado global dos dados ──────────────────────────────────────────────
  dados <- reactiveValues(
    pronto     = FALSE,  # TRUE quando o RData foi carregado com sucesso
    pheno_clean = NULL,
    geno_clean  = NULL,
    map         = NULL,
    nome_fich   = NULL,
    erro        = NULL
  )
  
  rv <- reactiveValues(
    geno_qc    = NULL,  # Matriz de genótipos após controlo de qualidade
    K_mat      = NULL,  # Matriz de genótipos após controlo de qualidade
    n_mrk_hwe  = NULL,  # Número de marcadores após filtro Hardy-Weinberg
    svd_obj    = NULL,  # Resultado da decomposição SVD (para PCA)
    pca_scores = NULL,  # Coordenadas dos indivíduos no espaço PCA
    var_exp    = NULL,  # Variância explicada por cada componente principal
    gwas_res   = NULL,  # Resultados do GWAS
    gwas_model = NULL   # Modelo estatístico usado no GWAS
  )
  
  # ── Processamento do ficheiro carregado ─────────────────────────────────
  observeEvent(input$ficheiro_rdata, {
    req(input$ficheiro_rdata)
    dados$erro   <- NULL
    dados$pronto <- FALSE
    
    tryCatch({
      # Carregar o RData num ambiente temporário para não poluir o global
      env_tmp <- new.env(parent = emptyenv())
      load(input$ficheiro_rdata$datapath, envir = env_tmp)
      
      # Verificar que os três objectos necessários existem
      objs <- ls(env_tmp)
      faltam <- setdiff(c("pheno","geno","map"), objs)
      if (length(faltam) > 0)
        stop(paste("O ficheiro não contém:", paste(faltam, collapse = ", ")))
      
      pheno <- env_tmp$pheno
      geno  <- env_tmp$geno
      map   <- env_tmp$map
      
      # 2.1 Pheno
      pheno_clean <- pheno |>
        rename(GID = ID) |>  # Renomear ID para GID e adicionar o "Ind" (= ao Geno)
        mutate(GID = paste0("Ind", GID),
               Age = ifelse(Age < 0, NA, Age)) |> # Valores < 0 viram NA
        drop_na(Age, Sex, Smoker, Disease) # Remover doentes com NAs
      
      # 2.2 Geno
      geno_df <- geno
      rownames(geno_df) <- as.character(geno_df$ID) # Definir nomes das linhas
      
      id_col <- which(colnames(geno_df) == "ID") # Remover posição da coluna ID
      if (length(id_col)) geno_df <- geno_df[, -id_col, drop = FALSE]
      
      geno_mat_raw <- as.matrix(geno_df)
      storage.mode(geno_mat_raw) <- "numeric"
      
      colnames(geno_mat_raw) <- gsub("Marker", "M", colnames(geno_mat_raw)) # Abreviar nomes de marcadores
      
      geno_mat_raw <- geno_mat_raw - 1  # # Recodificar Marcadores Génicos: {0,1,2} -> {-1,0,1}
      
      geno_recode  <- as.data.frame(geno_mat_raw)
      geno_clean   <- geno_recode[rownames(geno_recode) %in% pheno_clean$GID, ] # Filtrar por indivíduos que existam em pheno_clean
      
      # 2.3 Map
      # Padronizar nomes de colunas
      colnames(map)[colnames(map) == "Marker"]     <- "Markers"
      colnames(map)[colnames(map) == "Chromosome"] <- "chrom"
      colnames(map)[colnames(map) == "Locus"]      <- "loc"
      map$Markers <- gsub("Marker", "M", map$Markers)
      
      # Guardar nos reactiveValues
      dados$pheno_clean <- pheno_clean
      dados$geno_clean  <- geno_clean
      dados$map         <- map
      dados$nome_fich   <- input$ficheiro_rdata$name
      dados$pronto      <- TRUE
      
      # Reset ao GWAS quando se carrega um ficheiro novo
      rv$geno_qc <- rv$K_mat <- rv$n_mrk_hwe <- NULL
      rv$svd_obj <- rv$pca_scores <- rv$var_exp <- NULL
      rv$gwas_res <- rv$gwas_model <- NULL
      
    }, error = function(e) {
      dados$erro <- conditionMessage(e)
    })
  })
  
  # ── UI raiz: upload OU app ───────────────────────────────────────────────
  output$root_ui <- renderUI({
    if (!dados$pronto) {
      # ── Ecrã de upload ──
      div(class = "upload-screen",
          div(class = "upload-card",
              tags$h2(icon("dna"), " GWAS"),
              div(class = "group-badge", "Grupo 2 · Bioinformática Clínica 2025/2026"),
              div(class = "subtitle",
                  "Carregue o ficheiro ", tags$code(".RData"),
                  " do seu grupo para iniciar a análise."),
              fileInput("ficheiro_rdata",
                        label     = NULL,
                        accept    = ".RData",
                        buttonLabel = tags$span(icon("folder-open"), " Escolher ficheiro"),
                        placeholder = "Nenhum ficheiro selecionado"),
              # Feedback de erro
              if (!is.null(dados$erro))
                div(class = "upload-status err",
                    icon("times-circle"), " Erro: ", dados$erro)
              else
                div(class = "upload-status",
                    "Formatos aceites: .RData com objectos pheno, geno e map")
          )
      )
    } else {
      # ── App principal ──
      uiOutput("app_ui")
    }
  })
  
  # ── App principal (navbarPage) ──────────────────────────────────────────
  output$app_ui <- renderUI({
    req(dados$pronto)
    tagList(
      # Navbar com nome do ficheiro carregado
      navbarPage(
        title = tags$span(
          tags$b("GWAS"),
          tags$span(" — Grupo 2", style = "font-weight:300; color:#bdc3c7;")
        ),
        id = "main_tabs", collapsible = TRUE,
        header = tags$div(
          # Botão para trocar o ficheiro — aparece na navbar
          tags$style(HTML("
            .navbar-right-info {
              float:right; color:#bdc3c7; font-size:11px;
              padding:15px 16px 0 0; line-height:1.4;
            }
            .btn-trocar {
              background:transparent !important; border:1px solid #7f8c8d !important;
              color:#bdc3c7 !important; font-size:10px !important;
              padding:2px 8px !important; border-radius:4px !important;
              margin-left:8px !important; vertical-align:middle !important;
            }
            .btn-trocar:hover { background:#1a252f !important; color:white !important; }
          ")),
          div(class = "navbar-right-info",
              icon("file"), " ", dados$nome_fich,
              actionButton("btn_trocar", "Trocar ficheiro",
                           class = "btn-trocar btn-xs")
          )
        ),
        
        tabPanel(tags$span(icon("chart-bar"), " Exploratória"),
                 fluidPage(
                   br(),
                   fluidRow(column(12,
                                   div(class = "section-title", "Análise Exploratória dos Dados"),
                                   checkboxInput("excl_outliers",
                                                 tags$span("Excluir outliers do Score (IQR × 1.5)", style="font-size:12px;"),
                                                 value = FALSE)
                   )),
                   hr(),
                   div(class = "section-title", "Estatísticas Descritivas"),
                   uiOutput("tbl_desc_stats"),
                   hr(),
                   fluidRow(
                     column(6,
                            div(class = "section-title", "Análise Univariada"),
                            selectInput("uni_var", "Variável:",
                                        choices  = c("Score","Age","BMI","Hemoglobin","Sex","Smoker","Disease"),
                                        selected = "Score", width = "220px"),
                            plotOutput("plot_uni", height = "300px")
                     ),
                     column(6,
                            div(class = "section-title", "Análise Bivariada"),
                            fluidRow(
                              column(6, selectInput("bi_x", "Variável X:",
                                                    choices  = c("Score","Age","BMI","Hemoglobin","Sex","Smoker","Disease"),
                                                    selected = "Score", width = "100%")),
                              column(6, selectInput("bi_y", "Variável Y:",
                                                    choices  = c("Disease","Score","Age","BMI","Hemoglobin","Sex","Smoker"),
                                                    selected = "Disease", width = "100%"))
                            ),
                            plotOutput("plot_bi", height = "300px")
                     )
                   )
                 )
        ),
        
        tabPanel(tags$span(icon("filter"), " QC + HWE"),
                 fluidPage(br(),
                           fluidRow(
                             column(3,
                                    div(class = "section-title", "Filtros de Qualidade"),
                                    sliderInput("qc_im", "Missing / Indivíduo (%)", 0, 100, 40, step=1, post="%"),
                                    sliderInput("qc_mm", "Missing / Marcador (%)",  0, 100, 60, step=1, post="%"),
                                    sliderInput("qc_h",  "Heterozigotia máx. (%)",  0, 100, 75, step=1, post="%"),
                                    hr(),
                                    div(class = "section-title", "Hardy-Weinberg"),
                                    selectInput("qc_hwe", "Cutoff HWE:",
                                                choices  = c("Lax (1e-3)"="1e-3","Standard (1e-5)"="1e-5",
                                                             "Conservative (1e-6)"="1e-6","Bonferroni"="bonf"),
                                                selected = "1e-5"),
                                    hr(),
                                    div(class = "section-title", "Imputação + MAF"),
                                    sliderInput("qc_maf", "MAF mínimo (%):", 0, 5, 5, step=0.01, post="%"),
                                    selectInput("qc_imp", "Método de imputação:",
                                                choices = c("Média"="mean","Expectation-Maximization"="EM")),
                                    br(),
                                    actionButton("btn_qc", icon("play"), label=" APLICAR QC",
                                                 class="btn btn-primary btn-block",
                                                 style="font-weight:700; letter-spacing:.5px;")
                             ),
                             column(9,
                                    div(class = "section-title", "Resultado da Filtragem"),
                                    fluidRow(
                                      column(4, uiOutput("card_ind")),
                                      column(4, uiOutput("card_mrk_qc")),
                                      column(4, uiOutput("card_mrk_hwe"))
                                    ),
                                    hr(),
                                    div(class = "section-title", "Gráfico Ternário — Equilíbrio Hardy-Weinberg"),
                                    fluidRow(
                                      column(2, numericInput("hw_alpha","Alpha (α):",0.05,step=0.01,min=0.001,max=0.2)),
                                      column(2, selectInput("hw_region","Região:",choices=c("1","2","3","4","7"),selected="1")),
                                      column(2, br(), checkboxInput("hw_curve","Curva HW",value=TRUE)),
                                      column(2, br(), checkboxInput("hw_vbound","V-bounds",value=TRUE))
                                    ),
                                    plotOutput("plot_ternary", height="340px")
                             )
                           )
                 )
        ),
        
        tabPanel(tags$span(icon("sitemap"), " Estrutura Pop."),
                 fluidPage(br(), uiOutput("ui_struct"))
        ),
        
        tabPanel(tags$span(icon("dna"), " GWAS"),
                 fluidPage(br(), uiOutput("ui_gwas"))
        ),
        
        tabPanel(tags$span(icon("table"), " Resultados"),
                 fluidPage(br(), uiOutput("ui_results"))
        )
      )
    )
  })
  
  # Botão "Trocar ficheiro" — volta ao ecrã de upload
  observeEvent(input$btn_trocar, {
    dados$pronto     <- FALSE
    dados$nome_fich  <- NULL
    dados$erro       <- NULL
    rv$geno_qc <- rv$K_mat <- rv$n_mrk_hwe <- NULL
    rv$svd_obj <- rv$pca_scores <- rv$var_exp <- NULL
    rv$gwas_res <- rv$gwas_model <- NULL
  })
  
  # ══════════════════════════════════════════════════════════════════════════
  # Atalhos para os dados reactivos
  # ══════════════════════════════════════════════════════════════════════════
  pheno_clean_r <- reactive({ req(dados$pheno_clean); dados$pheno_clean })
  geno_clean_r  <- reactive({ req(dados$geno_clean);  dados$geno_clean  })
  map_r         <- reactive({ req(dados$map);         dados$map         })
  
  # ══════════════════════════════════════════════════════════════════════════
  # Tab 1 — Exploratória
  # ══════════════════════════════════════════════════════════════════════════
  
  pheno_exp <- reactive({
    df <- pheno_clean_r()
    if (isTRUE(input$excl_outliers)) {
      q   <- quantile(df$Score, c(0.25, 0.75), na.rm = TRUE)
      iqr <- q[2] - q[1]
      df  <- df[df$Score >= q[1] - 1.5*iqr & df$Score <= q[2] + 1.5*iqr, ]
    }
    df
  })
  
  cont_vars <- c("Age","BMI","Hemoglobin","Score")
  
  # Tabela de estatísticas descritivas
  output$tbl_desc_stats <- renderUI({
    df <- pheno_exp()
    
    # Variáveis contínuas: média, desvio-padrão, mínimo, mediana, máximo
    rows_cont <- lapply(cont_vars, function(v) {
      x <- df[[v]][!is.na(df[[v]])]
      tags$tr(tags$td(tags$b(v)), tags$td(length(x)),
              tags$td(round(mean(x),2)), tags$td(round(sd(x),2)),
              tags$td(round(min(x),2)), tags$td(round(median(x),2)),
              tags$td(round(max(x),2)), tags$td("—"))
    })
    
    # Variáveis categóricas: contagens por categoria
    cat_vars <- c("Sex","Smoker","Disease")
    rows_cat <- lapply(cat_vars, function(v) {
      tbl <- table(df[[v]])
      tags$tr(tags$td(tags$b(v)), tags$td(nrow(df)),
              tags$td("—"),tags$td("—"),tags$td("—"),tags$td("—"),tags$td("—"),
              tags$td(paste(paste0(names(tbl),": ",as.integer(tbl)), collapse=" | ")))
    })
    
    tags$table(class="desc-table",
               tags$thead(tags$tr(
                 tags$th("Variável"),tags$th("n"),tags$th("Média"),
                 tags$th("DP"),tags$th("Mín"),tags$th("Mediana"),tags$th("Máx"),
                 tags$th("Categorias"))),
               tags$tbody(c(rows_cont, rows_cat)))
  })
  
  # Gráfico Univariado
  output$plot_uni <- renderPlot({
    req(input$uni_var)
    df  <- pheno_exp()
    var <- input$uni_var
    
    if (var %in% cont_vars) { # Para variáveis contínuas
      # Histograma com curva de densidade
      ggplot(df, aes(x = .data[[var]])) +
        geom_histogram(aes(y = after_stat(density)), fill=COR_PRIM,
                       color="white", bins=22, alpha=0.85) +
        geom_density(color=COR_SEC, linewidth=1.1) +
        exp_theme() +
        labs(title=paste("Distribuição de",var),
             subtitle=paste0("n=",sum(!is.na(df[[var]])),
                             "  |  Média=",round(mean(df[[var]],na.rm=TRUE),2),
                             "  |  DP=",round(sd(df[[var]],na.rm=TRUE),2)),
             x=var, y="Densidade")
      
    } else { # Para variáveis categóricas
      # Gráfico de barras
      tbl <- as.data.frame(table(df[[var]]))
      ggplot(tbl, aes(x=Var1, y=Freq, fill=Var1)) +
        geom_col(alpha=0.85, width=0.6) +
        geom_text(aes(label=Freq), vjust=-0.4, size=3.5, fontface="bold") +
        scale_fill_brewer(palette="Set2", guide="none") +
        exp_theme() +
        labs(title=paste("Contagens de",var), x=var, y="Contagem")
    }
  })
  
  # O gráfico bivariado varia consoante a natureza das variáveis:
  #  (a) Contínua x Contínua     = Dispersão + Linha de Regressão
  #  (b) Contínua x Categórica   = Boxplot
  #  (c) Categórica x Categórica = Gráfico de Barras empilhadas com proporção
  
  # Gráfico Bivariado
  output$plot_bi <- renderPlot({
    req(input$bi_x, input$bi_y)
    df <- pheno_exp()
    
    # Classificação das Variáveis enquanto categóricas ou contínuas
    x  <- input$bi_x; y <- input$bi_y
    xc <- x %in% cont_vars; yc <- y %in% cont_vars
    
    # A. Contínua x Contínua => Dispersão + Linha de Regressão
    if (xc && yc) {
      r <- round(cor(df[[x]], df[[y]], use="complete.obs"), 3)
      ggplot(df, aes(x=.data[[x]], y=.data[[y]])) +
        geom_point(alpha=0.5, color=COR_PRIM, size=1.8) +
        geom_smooth(method="lm", se=TRUE, color=COR_SEC, fill="#fdebd0") +
        exp_theme() +
        labs(title=paste(x,"vs",y),
             subtitle=paste0("Correlação de Pearson r = ",r), x=x, y=y)
      
    # B. Contínua x Categórica => Boxplot (mas aqui invertemos os eixos)
    #   Por norma, é mais legível "ler" um boxplot com o eixo X com a variável categórica, e o eixo do Y com a variável contínua  
    } else if (xc && !yc) {
      df[[y]] <- factor(df[[y]])
      ggplot(df, aes(x=.data[[y]], y=.data[[x]], fill=.data[[y]])) +
        geom_boxplot(alpha=0.75, outlier.colour="firebrick", width=0.5) +
        geom_jitter(width=0.15, alpha=0.25, color="black", size=1) +
        scale_fill_brewer(palette="Set2", guide="none") +
        exp_theme() + labs(x=y, y=x, title=paste(x,"por",y))
      
    # C. Contínua x Categórica => Boxplot
    } else if (!xc && yc) {
      df[[x]] <- factor(df[[x]])
      ggplot(df, aes(x=.data[[x]], y=.data[[y]], fill=.data[[x]])) +
        geom_boxplot(alpha=0.75, outlier.colour="firebrick", width=0.5) +
        geom_jitter(width=0.15, alpha=0.25, color="black", size=1) +
        scale_fill_brewer(palette="Set2", guide="none") +
        exp_theme() + labs(x=x, y=y, title=paste(y,"por",x))
      
    # D. Categórica x Categórica => Gráfico de Barras empilhadas com proporção  
    } else {
      df[[x]] <- factor(df[[x]]); df[[y]] <- factor(df[[y]])
      ggplot(df, aes(x=.data[[x]], fill=.data[[y]])) +
        geom_bar(position="fill", alpha=0.85, width=0.6) +
        scale_y_continuous(labels=scales::percent_format()) +
        scale_fill_brewer(palette="Set2") +
        exp_theme() +
        labs(x=x, y="Proporção", fill=y, title=paste("Proporção de",y,"por",x))
    }
  })
  
  # ══════════════════════════════════════════════════════════════════════════
  # Tab 2 — QC + HWE
  # ══════════════════════════════════════════════════════════════════════════
  
  # Cards de resumo com value_box
  
  # (a) O dos indivíduos (o número de indivíduos que passaram o QC)
  output$card_ind <- renderUI({
    n <- if (!is.null(rv$geno_qc)) nrow(rv$geno_qc) else "—"
    value_box(n,"Indivíduos",
              subtitle=paste("de",nrow(geno_clean_r()),"originais"),color="#2980b9")
  })
  
  # (b) O dos marcadores (após a filtragem de missingness e heterozigotia)
  output$card_mrk_qc <- renderUI({
    n <- if (!is.null(rv$geno_qc)) ncol(rv$geno_qc) else "—"
    value_box(n,"Marcadores após QC",
              subtitle=paste("de",ncol(geno_clean_r())),color="#27ae60")
  })
  
  # (c) Após o HWE, o MAF e o QC (combinação de todos os filtros)
  output$card_mrk_hwe <- renderUI({
    n <- if (!is.null(rv$n_mrk_hwe)) rv$n_mrk_hwe else "—"
    value_box(n,"Após HWE + MAF",subtitle="marcadores passam",color="#8e44ad")
  })
  
  # Contagens genotípicas por SNP (AA, AB, BB) usadas no gráfico ternário
  # Calculadas de forma reativa para atualizar o ternário sem clicar em "Aplicar QC"
  hw_counts <- reactive({
    req(input$qc_im, input$qc_mm, input$qc_h)
    g <- filter.fun(geno_clean_r(),
                    IM=input$qc_im/100, 
                    MM=input$qc_mm/100, 
                    H=input$qc_h/100)
    if (nrow(g)==0 || ncol(g)==0) return(NULL)
    t(apply(g, 2, function(snp)
      c(AA=sum(snp==-1,na.rm=TRUE), 
        AB=sum(snp==0,na.rm=TRUE), 
        BB=sum(snp==1,na.rm=TRUE))
      ))
  })
  
  output$plot_ternary <- renderPlot({
    counts <- hw_counts(); req(counts, input$hw_alpha, input$hw_region)
    if (nrow(counts) < 2) {
      plot.new(); text(0.5,0.5,"Poucos marcadores para o gráfico ternário.",cex=1.2,col="#888")
      return()
    }
    tryCatch(
      HWTernaryPlot(counts, 
                    region=as.numeric(input$hw_region),   # Zona do triângulo a sombrear
                    hwcurve=isTRUE(input$hw_curve),       # Curva HW teórica
                    vbounds=isTRUE(input$hw_vbound),      # Limites verticais
                    alpha=input$hw_alpha,                 # Nível de significância estatística
                    vertexlab=c("AA","AR","RR")),         # Etiquetas dos vértices
      error=function(e){ 
        plot.new(); text(0.5,0.5,paste("Erro:",e$message),cex=1,col="#888") 
        }
    )
  })
  
  # Aplicar o QC
  observeEvent(input$btn_qc, {
    withProgress(message="A calcular QC...", {
      gc <- geno_clean_r()
      
      # Filtrar por missingness e heterozigotia
      geno_filt <- filter.fun(gc, 
                              IM=input$qc_im/100, 
                              MM=input$qc_mm/100, 
                              H=input$qc_h/100)
      if (nrow(geno_filt)==0 || ncol(geno_filt)==0) {
        showNotification("Filtros QC demasiado restritivos — sem dados restantes.",
                         type="error", duration=8); return()
      }
      setProgress(0.2, detail="HWE...")
      
      # Equilíbrio de HW
      hwe_cut  <- if (input$qc_hwe=="bonf") 0.05/ncol(geno_filt) else as.numeric(input$qc_hwe)
      hw_p     <- apply(geno_filt, 2, calc_hw_pvalue)
      keep_hwe <- which(!is.na(hw_p) & hw_p >= hwe_cut)
      if (length(keep_hwe)==0) {
        showNotification("Nenhum marcador passa o filtro HWE com o cut-off actual.",
                         type="error", duration=8); return()
      }
      
      geno_hwe <- geno_filt[, keep_hwe, drop=FALSE]
      setProgress(0.4, detail="Imputação / A.mat...")
      
      # Imputação e Kinship Matrix
      # A.mat calcula a matriz de parentesco genómico (K) e imputa os NAs restantes
      geno_matrix <- as.matrix(geno_hwe); storage.mode(geno_matrix) <- "numeric"
      imp_method  <- if (input$qc_imp=="EM") "EM" else "mean"
      imp <- A.mat(geno_matrix, 
                   impute.method=imp_method,
                   return.imputed=TRUE, 
                   min.MAF=input$qc_maf/100)
      setProgress(0.6, detail="SVD / PCA...")
      
      # Nomes de linhas têm de ser restaurados depois da imputação
      rownames(imp$imputed) <- rownames(geno_matrix)
      rownames(imp$A)       <- rownames(geno_matrix)
      colnames(imp$A)       <- rownames(geno_matrix)
      
      # ACP via decomposição SVD (mais estável numericamente do que prcomp para matrizes largas)
      geno_scale <- scale(imp$imputed, center=TRUE, scale=FALSE) # centrar mas não escalar
      svd_obj    <- svd(geno_scale)
      pca_scores <- geno_scale %*% svd_obj$v # coordenadas dos indivíduos nas PCs
      colnames(pca_scores) <- paste0("PC", seq_len(ncol(pca_scores)))
      var_exp <- (svd_obj$d^2 / sum(svd_obj$d^2)) * 100 # % variância por componente
      setProgress(0.9, detail="Finalizando...")
      
      rv$geno_qc   <- imp$imputed
      rv$K_mat     <- imp$A
      rv$n_mrk_hwe <- ncol(imp$imputed)
      rv$svd_obj   <- svd_obj
      rv$pca_scores <- pca_scores
      rv$var_exp   <- var_exp
      rv$gwas_res  <- NULL
      rv$gwas_model <- NULL
      
      showNotification(
        paste0("✓ QC concluído! ",nrow(imp$imputed)," indivíduos · ",
               ncol(imp$imputed)," marcadores retidos."),
        type="message", duration=6)
    })
  })
  
  # ══════════════════════════════════════════════════════════════════════════
  # Tab 3 — Estrutura Populacional
  # ══════════════════════════════════════════════════════════════════════════
  output$ui_struct <- renderUI({
    if (is.null(rv$geno_qc))
      return(div(class="alert alert-warning", icon("exclamation-triangle"),
                 " Aplique o QC primeiro (Tab QC + HWE)."))
    tabsetPanel(
      tabPanel(tags$span(icon("chart-line")," Screeplot"), br(),
               fluidRow(
                 column(3, div(class="section-title","Parâmetros"),
                        sliderInput("sc_npcs","Nº de PCs a mostrar:",2,20,10),
                        sliderInput("sc_corte","Linha de corte (% cumulativa):",0,100,80),
                        div(class="info-text",icon("info-circle"),
                            " Se fora do intervalo, é mostrada uma nota no gráfico.")),
                 column(9, plotOutput("plot_scree", height="400px"))
               )
      ),
      tabPanel(tags$span(icon("project-diagram")," Dendrograma"), br(),
               fluidRow(
                 column(3, div(class="section-title","Parâmetros"),
                        selectInput("dist_method","Métrica de distância:",choices=c("euclidean","manhattan")),
                        selectInput("linkage","Método de linkage:",choices=c("ward.D2","complete","average")),
                        sliderInput("k_opt","Número de clusters (k):",2,10,6),
                        div(class="info-text",icon("info-circle")," O k definido aqui é usado no PCA.")),
                 column(9, plotOutput("plot_dendro", height="430px"))
               )
      ),
      tabPanel(tags$span(icon("braille")," PCA"), br(),
               fluidRow(
                 column(3, div(class="section-title","Eixos"),
                        numericInput("pc_x","Eixo X (nº do PC):",1,min=1),
                        numericInput("pc_y","Eixo Y (nº do PC):",2,min=1),
                        hr(), div(class="section-title","Clustering activo"),
                        uiOutput("pca_clust_info")),
                 column(5, plotOutput("plot_pca_scatter", height="380px")),
                 column(4, plotOutput("plot_pca_disease", height="380px"))
               )
      )
    )
  })
  
  output$plot_scree <- renderPlot({
    req(rv$var_exp)
    n  <- min(input$sc_npcs, length(rv$var_exp))
    df <- data.frame(PC=factor(seq_len(n)),
                     Var=rv$var_exp[seq_len(n)],
                     Cumul=cumsum(rv$var_exp)[seq_len(n)])
    p <- ggplot(df, aes(x=PC)) +
      geom_col(aes(y=Var), fill=COR_PRIM, alpha=0.8, width=0.7) +
      geom_line(aes(y=Cumul,group=1), color=COR_SEC, linewidth=1.2) +
      geom_point(aes(y=Cumul), color=COR_SEC, size=2.5) +
      geom_text(aes(y=Var,label=paste0(round(Var,1),"%")),vjust=-0.5,size=3,color="#2c3e50") +
      labs(title=paste0("Screeplot — ",n," Componentes Principais"),
           subtitle="Barras = variância individual | Linha = variância cumulativa",
           x="Componente Principal", y="% Variância Explicada") + 
      exp_theme()
    # A linha de corte só é desenhada se estiver dentro do intervalo visível
    cut <- input$sc_corte
    if (cut >= min(df$Cumul) && cut <= max(df$Cumul))
      p <- p + geom_hline(yintercept=cut, linetype="dashed", color="#e74c3c", linewidth=0.9)
    else
      p <- p + labs(caption=paste0("Nota: linha de corte de ",cut,"% está fora do intervalo visível."))
    p
  })
  
  # Clustering hierárquico — reativo para que o dendrograma e o PCA usem sempre o mesmo resultado
  clustering_rv <- reactive({
    req(rv$geno_qc, input$dist_method, input$linkage, input$k_opt)
    fit <- hclust(dist(rv$geno_qc, method=input$dist_method), method=input$linkage)
    list(fit=fit, groups=cutree(fit, k=input$k_opt)) # grupos para colorir o PCA
  })
  
  output$plot_dendro <- renderPlot({
    cl <- clustering_rv(); req(cl)
    k  <- input$k_opt
    # Paleta com k cores distintas para os retângulos dos clusters
    pal <- c("#2980b9","#e74c3c","#27ae60","#8e44ad","#e67e22",
             "#f1c40f","#a6761d","#16a085","#7f8c8d","#c0392b")[seq_len(k)]
    par(mar=c(3,4,3,1)) 
    plot(cl$fit, labels=FALSE, hang=-1, # hang = -1 alinha todas as folhas na base
         main=paste0("Dendrograma Hierárquico  (k=",k,")"),
         sub=paste0("Distância: ",input$dist_method,"  |  Linkage: ",input$linkage),
         xlab="Indivíduos", ylab="Distância")
    rect.hclust(cl$fit, k=k, border=pal) # desenhar retângulos a delimitar os k clusters
  })
  
  output$pca_clust_info <- renderUI({
    req(input$k_opt, input$dist_method, input$linkage)
    tagList(
      tags$table(style="font-size:12px;width:100%;",
                 tags$tr(tags$td(tags$b("Distância:")), tags$td(input$dist_method)),
                 tags$tr(tags$td(tags$b("Linkage:")),   tags$td(input$linkage)),
                 tags$tr(tags$td(tags$b("k:")),
                         tags$td(tags$span(style="color:#8e44ad;font-weight:700;",input$k_opt)))
      ),
      div(class="info-text",style="margin-top:6px;",
          icon("arrow-left")," Editar no separador Dendrograma.")
    )
  })
  
  output$plot_pca_scatter <- renderPlot({
    req(rv$pca_scores)
    cl <- clustering_rv(); req(cl)
    k <- input$k_opt
    n_pcs <- ncol(rv$pca_scores)
    
    # Clampar o input para não ultrapassar o número de PCs calculadas
    pc_x <- min(max(1L,as.integer(input$pc_x)),n_pcs)
    pc_y <- min(max(1L,as.integer(input$pc_y)),n_pcs)
    pcts <- round(rv$var_exp,2)
    pal  <- c("#2980b9","#e74c3c","#27ae60","#8e44ad","#e67e22",
              "#f1c40f","#a6761d","#16a085","#7f8c8d","#c0392b")[seq_len(k)]
    cnt  <- table(cl$groups)
    lbls <- paste0("Cluster ",seq_len(k)," (n=",cnt,")")
    pca_df <- data.frame(EixoX=rv$pca_scores[,pc_x], EixoY=rv$pca_scores[,pc_y],
                         Cluster=factor(cl$groups))
    ggplot(pca_df, aes(x=EixoX, y=EixoY, color=Cluster)) +
      geom_point(alpha=0.7, size=2.2) +
      stat_ellipse(aes(fill=Cluster), geom="polygon", alpha=0.08, level=0.90, show.legend=FALSE) + # elipse de 90% de confiança
      scale_color_manual(values=pal, labels=lbls, name="Cluster") +
      scale_fill_manual(values=pal) +
      labs(title=paste0("ACP — PC",pc_x," vs PC",pc_y),
           subtitle=paste0("k=",k," clusters (",input$linkage,")"),
           x=paste0("PC",pc_x," (",pcts[pc_x],"%)"),
           y=paste0("PC",pc_y," (",pcts[pc_y],"%)")) + exp_theme()
  })
  
  output$plot_pca_disease <- renderPlot({
    req(rv$pca_scores, rv$geno_qc)
    cl <- clustering_rv(); req(cl)
    pc <- pheno_clean_r()
    # Alinhar o fenótipo Disease com a ordem das linhas da matriz de genótipos
    dis <- factor(pc$Disease[match(rownames(rv$geno_qc), pc$GID)],
                  levels=c(0,1), labels=c("Sem doença","Com doença"))
    df2 <- data.frame(Cluster=factor(cl$groups), Disease=dis)
    ggplot(df2, aes(x=Cluster, fill=Disease)) +
      geom_bar(position="fill", alpha=0.85, width=0.65) + # barras empilhadas a 100%
      scale_y_continuous(labels=scales::percent_format()) +
      scale_fill_manual(values=c("#2980b9","#e74c3c"), name="Estado") +
      exp_theme() +
      labs(title="Distribuição da Doença por Cluster", x="Cluster Genético", y="Proporção")
  })
  
  # ══════════════════════════════════════════════════════════════════════════
  # Tab 4 — GWAS
  # ══════════════════════════════════════════════════════════════════════════
  output$ui_gwas <- renderUI({
    if (is.null(rv$geno_qc))
      return(div(class="alert alert-warning", icon("exclamation-triangle"),
                 " Aplique o QC primeiro (Tab QC + HWE)."))
    fluidRow(
      column(3,
             div(class="section-title","Modelo Estatístico"),
             radioButtons("gwas_model_sel", NULL,
                          choices=c("Naive (sem controlos)"="naive",
                                    "Estrutura Populacional (PS)"="ps",
                                    "Matriz de Parentesco (K)"="k",
                                    "Ambos — PS + K  (recomendado)"="psk"), selected="psk"),
             hr(), div(class="section-title","Parâmetros"),
             conditionalPanel(
               condition="input.gwas_model_sel=='ps'||input.gwas_model_sel=='psk'",
               sliderInput("gwas_npcs","Nº de PCs como covariáveis:",2,20,6)),
             conditionalPanel(
               condition="input.gwas_model_sel=='naive'||input.gwas_model_sel=='k'",
               div(class="info-text",icon("info-circle")," PCs não aplicáveis para este modelo.")),
             sliderInput("gwas_alpha","Nível de significância α:",0.01,0.10,0.05,step=0.01),
             div(class="info-text",icon("info-circle"),
                 " Altera os limiares nos gráficos sem re-executar o GWAS."),
             br(),
             actionButton("btn_gwas", icon("play"), label=" CORRER GWAS",
                          class="btn btn-warning btn-block",
                          style="font-weight:700;font-size:13px;letter-spacing:.5px;"),
             div(class="info-text",style="margin-top:8px;text-align:center;",
                 icon("arrow-right")," Resultados disponíveis no separador Resultados.")
      ),
      column(4, div(class="section-title", uiOutput("qq_title")),
             plotOutput("plot_qq", height="380px")),
      column(5, div(class="section-title", uiOutput("mht_title")),
             plotOutput("plot_manhattan", height="380px"))
    )
  })
  
  observeEvent(input$btn_gwas, {
    req(rv$geno_qc, rv$K_mat)
    withProgress(message="A correr GWAS...", {
      # Filtrar e alinhar fenótipos com a ordem da matriz de genótipos após QC
      pc      <- pheno_clean_r()
      pheno_f <- pc[pc$GID %in% rownames(rv$geno_qc), ]
      pheno_f <- pheno_f[match(rownames(rv$geno_qc), pheno_f$GID), ]
      # Matriz de efeitos fixos: Sex, Smoker e Disease como covariáveis
      X        <- model.matrix(~ -1 + Sex + Smoker + Disease, data=pheno_f)
      pheno_gw <- data.frame(GID=pheno_f$GID, X, Score=pheno_f$Score)

      # Garantir que os marcadores existem no mapa — pode haver diferenças após QC
      mp         <- map_r()
      common_mrk <- intersect(colnames(rv$geno_qc), mp$Markers)
      if (length(common_mrk)==0) {
        showNotification("Nenhum marcador em comum entre geno_qc e o mapa.",type="error")
        return()
      }
      geno_f  <- rv$geno_qc[, common_mrk, drop=FALSE]
      map_f   <- mp[mp$Markers %in% common_mrk, ]
      map_f   <- map_f[match(colnames(geno_f), map_f$Markers), ]
      # rrBLUP espera o genotipo transposto: marcadores nas linhas, indivíduos nas colunas
      geno_t  <- as.data.frame(t(as.matrix(geno_f)))
      geno_gw <- data.frame(mark=colnames(geno_f), chr=map_f$chrom,
                            loc=map_f$loc, geno_t, check.names=FALSE)
      colnames(geno_gw)[4:ncol(geno_gw)] <- rownames(geno_f)
      
      # Subconjunto da kinship matrix para os indivíduos com fenótipo disponível
      K_use      <- rv$K_mat[rownames(rv$K_mat) %in% pheno_gw$GID,
                             colnames(rv$K_mat) %in% pheno_gw$GID]
      fixed_cols <- colnames(pheno_gw)[2:(ncol(pheno_gw)-1)] # todas as colunas exceto GID e Score
      # n.PC = 0 quando o modelo não usa estrutura populacional
      n_pc  <- if (input$gwas_model_sel %in% c("naive","k")) 0L 
      else as.integer(input$gwas_npcs)
      # K = NULL quando o modelo não usa matriz de parentesco
      K_arg <- if (input$gwas_model_sel %in% c("naive","ps")) NULL 
      else K_use
      
      res <- GWAS(pheno_gw, geno_gw, fixed=fixed_cols, K=K_arg, n.PC=n_pc, plot=FALSE)
      setProgress(0.9)
      
      rv$gwas_res   <- res
      rv$gwas_model <- input$gwas_model_sel
      
      # Notificação de sucesso
      n_bonf <- sum(res$Score >= -log10(input$gwas_alpha/nrow(res)), na.rm=TRUE)
      showNotification(
        paste0("✓ GWAS concluído! ",nrow(res)," marcadores testados · ",
               n_bonf," significativos (Bonferroni)"),
        type="message", duration=7)
    })
  })
  
  
  # Limiares de significância — reativo para atualizar os gráficos quando o α muda
  # sem precisar de re-correr o GWAS
  thresholds <- reactive({
    req(rv$gwas_res, input$gwas_alpha)
    n_mrk  <- nrow(rv$gwas_res)
    t_bonf <- -log10(input$gwas_alpha / n_mrk) # Bonferroni: α dividido pelo nº de testes
    p_raw  <- 10^(-rv$gwas_res$Score)
    t_fdr  <- -log10(bh_theoretical_cutoff(p_raw, input$gwas_alpha)) # FDR pelo método BH
    list(bonf=t_bonf, fdr=t_fdr)
  })
  
  # Label do modelo para os títulos dos gráficos (QQ e Manhattan)
  model_label <- reactive({
    req(rv$gwas_model)
    npcs <- if (!is.null(input$gwas_npcs)) input$gwas_npcs else 6
    switch(rv$gwas_model, naive="Naive",
           ps=paste0("PS (n.PC=",npcs,")"), k="K",
           psk=paste0("PS+K (n.PC=",npcs,")"))
  })
  
  output$qq_title  <- renderUI({ tags$span(paste("QQ Plot —", if(!is.null(rv$gwas_model)) model_label() else "—")) })
  output$mht_title <- renderUI({ tags$span(paste("Manhattan Plot —", if(!is.null(rv$gwas_model)) model_label() else "—")) })
  
  output$plot_qq <- renderPlot({
    req(rv$gwas_res)
    N  <- nrow(rv$gwas_res)
    # p-values esperados sob H0 (distribuição uniforme) vs observados
    df <- data.frame(
      expected=sort(-log10(seq_len(N)/N)), 
      observed=sort(rv$gwas_res$Score)
      )
    ggplot(df, aes(x=expected, y=observed)) +
      geom_point(color=COR_PRIM, size=1.6, alpha=0.65) +
      geom_abline(intercept=0, slope=1, color="#e74c3c", linewidth=1.1) + # diagonal H0
      exp_theme() +
      labs(title="QQ Plot", subtitle="Desvio da diagonal indica inflação genómica",
           x="Expected –log₁₀(p)", 
           y="Observed –log₁₀(p)")
  })
  
  output$plot_manhattan <- renderPlot({
    req(rv$gwas_res)
    thr <- thresholds()
    df <- rv$gwas_res
    df$chr_f <- factor(df$chr)
    df$x_pos <- seq_len(nrow(df)) # posição no eixo X (índice global, não posição física)
    mid <- tapply(df$x_pos, df$chr, mean) # posição central de cada cromossoma para o label
    # Alternar duas tonalidades de azul por cromossoma (padrão clássico do Manhattan plot)
    pal <- rep(c(COR_PRIM,"#85c1e9"), length(levels(df$chr_f)))
    
    p <- ggplot(df, aes(x=x_pos, y=Score, color=chr_f)) +
      geom_point(size=1.1, alpha=0.7) +
      geom_hline(yintercept=thr$bonf, color="#e74c3c", linetype="dashed", linewidth=0.85) +
      annotate("text", x=max(df$x_pos)*0.98, y=thr$bonf+0.25,
               label=paste0("Bonferroni (α=",input$gwas_alpha,")"),
               hjust=1, size=3, color="#e74c3c", fontface="bold") +
      scale_x_continuous(breaks=mid, labels=names(mid)) +
      scale_color_manual(values=pal, guide="none") + exp_theme() +
      labs(title="Manhattan Plot", subtitle=paste0("Modelo: ",model_label()),
           x="Cromossoma", y="–log₁₀(p)")
    
    # Linha FDR só é desenhada se existirem marcadores que a passem
    if (is.finite(thr$fdr) && thr$fdr > 0)
      p <- p +
      geom_hline(yintercept=thr$fdr, color="#8e44ad", linetype="dashed", linewidth=0.85) +
      annotate("text", x=max(df$x_pos)*0.98, y=thr$fdr+0.25,
               label="FDR", hjust=1, size=3, color="#8e44ad", fontface="bold")
    p
  })
  
  # ══════════════════════════════════════════════════════════════════════════
  # Tab 5 — Resultados
  # ══════════════════════════════════════════════════════════════════════════
  output$ui_results <- renderUI({
    if (is.null(rv$gwas_res))
      return(div(class="alert alert-warning", icon("exclamation-triangle"),
                 " Corra o GWAS primeiro (separador GWAS)."))
    mdl_lbl <- switch(rv$gwas_model, naive="Naive", ps="PS", k="K", psk="PS+K")
    
    tagList(
      div(class="alert alert-info",
          icon("info-circle"), tags$b(" Modelo activo: "), mdl_lbl,
          tags$span(style="margin:0 12px;","·"),
          tags$b("α = "), isolate(input$gwas_alpha),
          tags$span(style="margin:0 12px;","·"),
          tags$b("Marcadores testados: "), nrow(rv$gwas_res)),
      tabsetPanel(
        # ── Tabela ──
        tabPanel(tags$span(icon("table")," Tabela"), br(),
                 fluidRow(
                   column(6, radioButtons("tbl_filter","Mostrar:",
                                          choices=c("Apenas Significativos"="sig","Todos os Marcadores"="all"),
                                          selected="sig", inline=TRUE)),
                   column(6, div(class="info-text",style="padding-top:8px;",
                                 icon("info-circle")," Use 'Todos' se a tabela estiver vazia com o α actual."))
                 ),
                 DTOutput("tbl_gwas")
        ),
        # ── Interpretação ──
        tabPanel(tags$span(icon("book-open")," Interpretação"), 
                 br(), 
                 uiOutput("ui_interpretacao")
                 ),
        # ── Corrplot ──
        tabPanel(tags$span(icon("th")," Corrplot LD"), br(),
                 div(class="section-title","Correlação (LD) entre SNPs Significativos"),
                 plotOutput("plot_corrplot", height="480px")
                 ),
        # ── Top SNP ──
        tabPanel(tags$span(icon("star")," Top SNP"), br(),
                 fluidRow(
                   column(3, div(class="section-title","SNP mais significativo"), uiOutput("top_snp_info")),
                   column(9, plotOutput("plot_snp_effect", height="430px"))
                 ))
      )
    )
  })
  
  # Tabela de resultados com MAF
  output$tbl_gwas <- renderDT({
    req(rv$gwas_res, input$tbl_filter)
    df <- rv$gwas_res; thr <- thresholds()
    
    # MAF calculado a partir da matriz imputada (escala {-1,0,1})
    # freq_alt = (média + 1) / 2  =>  MAF = min(freq_alt, 1 - freq_alt)
    maf_vec <- rep(NA_real_, nrow(df))
    if (!is.null(rv$geno_qc)) {
      mrk_match <- match(as.character(df$mark), colnames(rv$geno_qc))
      valid     <- !is.na(mrk_match)
      freq_alt  <- colMeans(rv$geno_qc[,mrk_match[valid],drop=FALSE]+1, na.rm=TRUE)/2
      maf_vec[valid] <- round(pmin(freq_alt, 1-freq_alt), 3)
    }
    
    df_tbl <- data.frame(
      SNP=as.character(df$mark), Cromossoma=df$chr, Posicao=df$loc, MAF=maf_vec,
      p_value=signif(10^(-df$Score),3), log10p=round(df$Score,3),
      Threshold=ifelse(df$Score>=thr$bonf,"Bonferroni",
                       ifelse(is.finite(thr$fdr)&df$Score>=thr$fdr,"FDR","NS")),
      stringsAsFactors=FALSE)
    
    if (input$tbl_filter=="sig") 
      df_tbl <- df_tbl[df_tbl$Threshold!="NS",]
    df_tbl <- df_tbl[order(-df_tbl$log10p),]
    
    if (nrow(df_tbl)==0)
      df_tbl <- data.frame(SNP="Nenhum marcador significativo — tente 'Todos os Marcadores'.",
                           Cromossoma=NA,Posicao=NA,MAF=NA,p_value=NA,log10p=NA,Threshold=NA)
    
    datatable(df_tbl, rownames=FALSE,
              options=list(pageLength=15,scrollX=TRUE,dom="Bfrtip"),
              colnames=c("SNP","Cromossoma","Posição","MAF","p-value","–log₁₀(p)","Threshold")) |>
      formatStyle("Threshold",
                  backgroundColor=styleEqual(c("Bonferroni","FDR"),c("#e74c3c","#8e44ad")),
                  color=styleEqual(c("Bonferroni","FDR"),c("white","white"))) |>
      formatStyle("log10p",
                  background=styleColorBar(range(df_tbl$log10p,na.rm=TRUE),"#d6eaf8"),
                  backgroundSize="100% 80%",backgroundRepeat="no-repeat",backgroundPosition="center")
  }, server=FALSE)
  
  # Interpretação automática
  output$ui_interpretacao <- renderUI({
    req(rv$gwas_res)
    thr     <- thresholds(); df <- rv$gwas_res
    alpha   <- isolate(input$gwas_alpha)
    mdl     <- switch(rv$gwas_model,naive="Naive",ps="PS",k="K",psk="PS+K")
    n_total <- nrow(df)
    n_bonf  <- sum(df$Score>=thr$bonf, na.rm=TRUE)
    n_fdr   <- if(is.finite(thr$fdr)&&thr$fdr>0) sum(df$Score>=thr$fdr&df$Score<thr$bonf,na.rm=TRUE) else 0
    idx     <- which.max(df$Score)
    top_snp <- as.character(df$mark[idx]); top_chr <- df$chr[idx]
    top_logp <- round(df$Score[idx],3); top_p <- signif(10^(-df$Score[idx]),3)
    chr_hits <- if(n_bonf>0) paste(unique(df$chr[df$Score>=thr$bonf]),collapse=", ") else "nenhum"
    bonf_p   <- signif(alpha/n_total,3)
    
    tagList(
      div(class="interp-panel",
          tags$h5(icon("microscope")," 1. Visão Geral do Estudo"),
          tags$p(HTML(paste0("GWAS realizado com o modelo <b>",mdl,"</b> sobre <b>",n_total,
                             "</b> marcadores SNP. Fenótipo: <em>Score</em>. α = <b>",alpha,"</b>.")))
          ),
      div(class="interp-panel",
          tags$h5(icon("balance-scale")," 2. Correção para Testes Múltiplos"),
          tags$p(HTML(paste0(
            "<b>Bonferroni</b>: divide α pelo nº de testes → p &lt; <b>",bonf_p,
            "</b>. Controla o FWER. Método conservador — minimiza falsos positivos.<br><br>",
            "<b>FDR (Benjamini-Hochberg)</b>: controla a proporção esperada de falsos positivos. ",
            "Menos conservador, adequado quando se esperam múltiplas associações verdadeiras.")))
          ),
      div(class="interp-panel",
          tags$h5(icon("poll")," 3. Resultados"),
          tags$p(HTML(paste0(
            "Identificados <b>",n_bonf,"</b> SNP(s) significativos pelo critério Bonferroni",
            if(n_fdr>0) paste0(" e <b>",n_fdr,"</b> adicionais pelo critério FDR") else "",
            ". Cromossomas com hits: <b>",chr_hits,"</b>.<br><br>",
            "SNP mais significativo: <b>",top_snp,"</b> (cromossoma ",top_chr,
            ") — –log₁₀(p) = <b>",top_logp,"</b>  (p = ",top_p,").")))
          ),
      div(class="interp-panel",
          tags$h5(icon("chart-line")," 4. QQ Plot e Inflação Genómica"),
          tags$p(HTML(paste0(
            "O QQ plot compara os p-values observados com os esperados sob H₀. ",
            "Desvio acima da diagonal sugere inflação genómica. ",
            if(rv$gwas_model %in% c("k","psk"))
              "O modelo actual inclui a matriz de parentesco (K), o que mitiga este efeito."
            else
              "<b>Sugestão:</b> considere o modelo PS+K para controlar possível estratificação."))))
    )
  })
  
  output$plot_corrplot <- renderPlot({
    req(rv$gwas_res, rv$geno_qc); thr <- thresholds(); df <- rv$gwas_res
    
    # Selecionar apenas SNPs que passam Bonferroni ou FDR
    snps <- as.character(df$mark[df$Score>=thr$bonf|
                                   (is.finite(thr$fdr)&df$Score>=thr$fdr)])
    
    snps <- snps[snps %in% colnames(rv$geno_qc)]
    if (length(snps)<2) {
      plot.new()
      text(0.5,0.5,"Nenhum SNP significativo com o α actual.\nAumente α ou use o critério FDR.",
           cex=1.1,col="#888",adj=0.5); return()
    }
    corr_m <- cor(rv$geno_qc[,snps], use="complete.obs") # correlação = LD entre SNPs
    par(oma=c(2,2,4,2))
    corrplot(corr_m, order="hclust", tl.pos="lt", diag=FALSE, type="upper",
             tl.col="#2c3e50", tl.cex=0.75, tl.srt=45,
             col=colorRampPalette(c("#2980b9","white","#e74c3c"))(200),
             cl.length=11, insig="blank", addCoef.col=NULL)
    mtext("Correlação (LD) entre SNPs Significativos",outer=TRUE,line=1,cex=1.1,font=2,col="#2c3e50")
  })
  
  output$top_snp_info <- renderUI({
    req(rv$gwas_res)
    idx <- which.max(rv$gwas_res$Score) # SNP com o menor p-value (maior -log10p)
    df <- rv$gwas_res
    tagList(
      div(class="alert alert-info", style="font-size:12px;padding:10px 14px;",
          tags$p(tags$b("SNP: "),       as.character(df$mark[idx])),
          tags$p(tags$b("Cromossoma: "),df$chr[idx]),
          tags$p(tags$b("–log₁₀(p): "),round(df$Score[idx],3)),
          tags$p(tags$b("p-value: "),   signif(10^(-df$Score[idx]),3))),
      div(class="info-text", icon("info-circle"),
          " Distribuição do fenótipo Score pelos 3 genótipos possíveis.")
    )
  })
  
  output$plot_snp_effect <- renderPlot({
    req(rv$gwas_res, rv$geno_qc)
    idx      <- which.max(rv$gwas_res$Score)
    snp_name <- as.character(rv$gwas_res$mark[idx])
    req(snp_name %in% colnames(rv$geno_qc))
    pc      <- pheno_clean_r()
    pheno_f <- pc[pc$GID %in% rownames(rv$geno_qc), ]
    df_plot <- data.frame(
      Genotipo = factor(round(rv$geno_qc[,snp_name])), # round para -1, 0, 1 após imputação
      Score    = pheno_f$Score[match(rownames(rv$geno_qc), pheno_f$GID)])
    geno_labels <- c("-1"="Hom. Ref (-1)",
                     "0"="Heterozigótico (0)",
                     "1"="Hom. Alt (+1)")
    if (nlevels(df_plot$Genotipo)<2) {
      plot.new(); text(0.5,0.5,"Top SNP tem apenas um genótipo nesta amostra.",cex=1.1,col="#888")
      return()
    }
    ggplot(df_plot, aes(x=Genotipo, y=Score, fill=Genotipo)) +
      geom_boxplot(outlier.colour="#e74c3c", alpha=0.75, width=0.5, outlier.size=2) +
      geom_jitter(width=0.12, alpha=0.35, color="#2c3e50", size=1.2) +
      stat_summary(fun=mean, geom="point", shape=18, size=4, color="#e67e22", show.legend=FALSE) +
      scale_fill_brewer(palette="Pastel1", labels=geno_labels, name="Genótipo") +
      exp_theme() +
      labs(title=paste("Efeito do Top SNP:",snp_name),
           subtitle=paste0("–log₁₀(p) = ",round(rv$gwas_res$Score[idx],3),
                           "   |   Losango laranja = média"),
           x="Genótipo (escala rrBLUP)", 
           y="Score (fenótipo)")
  })
}

# ── Run App ─────────────────────────────────────────────────────────────────
shinyApp(ui, server)
