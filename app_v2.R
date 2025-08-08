library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(reutils)
library(xml2)
library(ggiraph)
library(ggplot2)
library(ggrepel)
library(ggtext)
library(shiny)
library(bslib)
library(shinyjs)
library(waiter) # Para indicadores de carga
library(shinydashboard) # Para notificaciones mejoradas
library(shinyanimate) # Para animaciones
library(shinycssloaders) # Para spinners mejorados
library(shinyWidgets) # Para widgets adicionales
library(tippy) # Para tooltips mejorados

# Tamaño máximo de archivo 500MB
options(shiny.maxRequestSize = 500 * 1024^2)

# Tema personalizado mejorado
theme_custom <- bs_theme(
  bg = "#F8F9FA",   # Fondo de la aplicación
  fg = "#343A40",   # Color de texto
  primary = "#2C3E50",  # Color del encabezado principal
  secondary = "#6C757D",  # Color secundario
  base_font = font_google("Roboto"),
  "navbar-bg" = "#2C3E50",  # Color de fondo de la barra de navegación
  "navbar-light-brand-color" = "#FFFFFF",  # Color del texto del título
  "navbar-light-color" = "#FFFFFF",  # Color de los enlaces
  "navbar-light-hover-color" = "#18BC9C",  # Color hover de los enlaces
  "navbar-light-active-color" = "#18BC9C",  # Color activo de los enlaces
  # Personalización adicional para botones y elementos interactivos
  "btn-primary" = "#007BFF",
  "btn-success" = "#28a745",
  "input-border-color" = "#ced4da",
  "border-radius" = ".25rem"
) %>%
  bs_add_rules(sass::sass_file("custom.scss"))

# Función para el cálculo de composición de secuencias
calculate_sequence_composition <- function(gen_sequence) {
  longitud_total <- nchar(gen_sequence)
  # Calcular la cantidad de cada letra
  conteo_A <- sum(strsplit(gen_sequence, NULL)[[1]] == "A")
  conteo_T <- sum(strsplit(gen_sequence, NULL)[[1]] == "T")
  conteo_C <- sum(strsplit(gen_sequence, NULL)[[1]] == "C")
  conteo_G <- sum(strsplit(gen_sequence, NULL)[[1]] == "G")
  # Calcular el porcentaje de cada letra
  porcentaje_A <- (conteo_A / longitud_total) * 100
  porcentaje_T <- (conteo_T / longitud_total) * 100
  porcentaje_C <- (conteo_C / longitud_total) * 100
  porcentaje_G <- (conteo_G / longitud_total) * 100
  
  list(
    composition = sprintf("Sequence Composition: A = %.2f%%\tT = %.2f%%  C = %.2f%%  G = %.2f%%", 
                          porcentaje_A, porcentaje_T, porcentaje_C, porcentaje_G),
    length = longitud_total
  )
}

# Función para búsqueda de genes en archivos GFF
search_gene_in_file <- function(file_path, gene_name) {
  tryCatch({
    comando <- sprintf("grep -i -w -E \"$(echo '%s' | tr '[:lower:]' '[:upper:]' | sed 's/;/[;,-._]/g')\" %s | awk 'BEGIN{FS=\"\\t\"}{if($3==\"gene\")print $9}' | sed -n -e 's/.*ID=\\([^;]*\\);.*/\\1/p' -e 's/.*gene_id \"\\([^\"]*\\)\".*/\\1/p'", 
                      gene_name, file_path)
    search_w <- system(comando, intern = TRUE)
    
    if (length(search_w) == 0 || all(search_w == "")) {
      return(NULL)
    }
    
    comandos <- sprintf("grep '%s' %s", search_w, file_path)
    output <- system(comandos, intern = TRUE)
    
    if (length(output) == 0 || all(output == "")) {
      return(NULL)
    }
    
    read.table(text = output, sep = "\t", header = FALSE, stringsAsFactors = FALSE)
  }, error = function(e) {
    message("Error al buscar gen: ", e$message)
    NULL
  })
}

# Función para obtener secuencia genética y metadatos desde NCBI
fetch_gene_data <- function(chr_name, gene_coords) {
  tryCatch({
    # Agregar pausa entre llamadas para evitar errores de rate limit
    Sys.sleep(0.5)
    
    # Obtener información del gen
    get_info <- efetch(chr_name, db = "nuccore", rettype = "docsum")
    if (is.null(get_info)) {
      return(list(
        title = chr_name,
        sequence = "",
        file_content = ""
      ))
    }
    title_result <- get_info$xmlValue("//DocSum/Item[@Name='Title']")
    if (is.null(title_result) || length(title_result) == 0) {
      title_result <- chr_name
    }
    
    # Obtener secuencia
    seq_result <- efetch(uid = chr_name, db = "nucleotide", rettype = "fasta", 
                         seqstart = gene_coords$start, seqstop = gene_coords$end, 
                         retmode = "xml")
    if (is.null(seq_result)) {
      return(list(
        title = title_result,
        sequence = "",
        file_content = ""
      ))
    }
    
    gen_sequence <- seq_result$xmlValue("//TSeq_sequence")
    gen_accver <- seq_result$xmlValue("//TSeq_accver")
    gen_defline <- seq_result$xmlValue("//TSeq_defline")
    
    if (is.null(gen_sequence) || length(gen_sequence) == 0) {
      gen_sequence <- ""
    }
    if (is.null(gen_accver) || length(gen_accver) == 0) {
      gen_accver <- chr_name
    }
    if (is.null(gen_defline) || length(gen_defline) == 0) {
      gen_defline <- title_result
    }
    
    # Crear contenido del archivo
    file_content <- sprintf(">%s:%s-%s %s\n%s", 
                           gen_accver, gene_coords$start, gene_coords$end, 
                           sub(",.*", "", gen_defline), gen_sequence)
    
    list(
      title = sub(",.*", "", title_result),
      sequence = gen_sequence,
      file_content = file_content
    )
  }, error = function(e) {
    message("Error al obtener datos de NCBI: ", e$message)
    list(
      title = chr_name,
      sequence = "",
      file_content = ""
    )
  })
}

# Plot module UI function para homólogos
plotUIHomologous <- function(id) {
  ns <- NS(id)
  tagList(
    div(style = "width: 100%; height: 300px; display: flex; justify-content: center; align-items: center; margin: 0 auto;",
      girafeOutput(ns("plot"), height = "500px", width = "100%")
    )
  )
}

# Plot module UI function para ortólogos
plotUIOrtologous <- function(id) {
  ns <- NS(id)
  tagList(
    div(style = "width: 100%; height: 300px; display: flex; justify-content: center; align-items: center; margin: 0 auto;",
      girafeOutput(ns("plot"), height = "500px", width = "100%")
    )
  )
}

# Función server del módulo de Plot para homólogos
plotServerHomologous <- function(id, data, max_gene_length, min_gene_coord, max_gene_coord, genSequences, plotIndex, gene_name, use_blast = TRUE) {
  moduleServer(
    id,
    function(input, output, session) {
      output$plot <- renderGirafe({
        req(data)
        
        # Procesamiento de datos
        df_separated <- data %>% 
          separate(V9, into = paste0("V9_", 1:12), sep = "; ", fill = "right")
        
        df_gene <- df_separated %>% filter(V3 == "gene")
        df_other <- df_separated %>% 
          filter(V3 %in% c("exon", "start_codon", "stop_codon") | grepl("UTR", V3)) %>%
          mutate(group = case_when(
            V3 == "exon" ~ 1,
            V3 %in% c("start_codon", "stop_codon") ~ 2,
            grepl("UTR", V3) ~ 3,
            TRUE ~ NA_real_
          )) %>%
          mutate(text = pmap_chr(
            list(V9_1, V9_2, V9_3, V9_4, V9_5, V9_6, V9_7, V9_8, V9_9, V9_10, V9_11, V9_12), 
            ~ str_c(na.omit(c(...)), collapse = "\n")
          ))
        
        df <- data.frame(
          y = rep(1, nrow(df_other)),
          xstart = df_other$V4,
          xend = df_other$V5,
          group = factor(df_other$group),
          text = df_other$text
        )
        
        # Agregar columna largo a df_gene y df
        df$largo <- df$xend - df$xstart + 1
        df_gene$largo <- df_gene$V5 - df_gene$V4 + 1
        
        # Obtener información del gen desde NCBI solo si use_blast es TRUE
        if (use_blast) {
          gene_data <- fetch_gene_data(
            df_gene$V1, 
            list(start = df_gene$V4, end = df_gene$V5)
          )
          
          # Guardar secuencia del gen
          current_genSequences <- genSequences()
          current_genSequences[[plotIndex]] <- gene_data$file_content
          genSequences(current_genSequences)
          
          # Calcular composición de la secuencia
          seq_info <- calculate_sequence_composition(gene_data$sequence)
          composicion_secuencia <- seq_info$composition
          card_titulo <- sprintf("%s | Gene: %s", gene_data$title, gene_name)
        } else {
          composicion_secuencia <- "BLAST information disabled"
          current_genSequences <- genSequences()
          current_genSequences[[plotIndex]] <- "BLAST information disabled"
          genSequences(current_genSequences)
          card_titulo <- sprintf("Gene: %s", gene_name)
        }
        
        largo_secuencia <- sprintf("Gene Length: %d pb", df_gene$largo)
        
        # Calcular dimensiones para el gráfico
        current_gene_length <- max(df_gene$V5) - min(df_gene$V4)
        length_difference <- max_gene_length() - current_gene_length
        
        # Calcular longitudes de intrones
        df_sorted <- df %>% arrange(xstart)
        df_sorted$intron_length <- c(0, diff(df_sorted$xstart) - lag(df_sorted$largo)[-1])
        
        # Definir colores y estilos
        custom_colors <- c(
          "1" = "#FF6B6B",  # Exones en rojo suave
          "2" = "#4ECDC4",  # Codones start/stop en turquesa
          "3" = "#45B7D1"   # UTRs en azul claro
        )
        
        # Crear gráfico interactivo con ggiraph
        gg_lines <- ggplot() +
          # Línea base del gen con gradiente
          geom_segment(data = data.frame(
            x = ifelse(df_gene$V7 == "-", df_gene$V4 - 0.05 * current_gene_length, df_gene$V4),
            xend = ifelse(df_gene$V7 == "+", df_gene$V5 + 0.05 * current_gene_length + length_difference, df_gene$V5 + length_difference),
            y = 1, yend = 1
          ), aes(x = x, xend = xend, y = y, yend = yend),
          color = "#FFFFFF", linewidth = 0.8) +
          
          # Flecha de dirección (ahora detrás de los elementos)
          geom_segment(aes(
            x = ifelse(df_gene$V7 == "-", df_gene$V4 - 0.1 * df_gene$largo, df_gene$V4),
            xend = ifelse(df_gene$V7 == "+", df_gene$V5 + 0.1 * df_gene$largo, df_gene$V5),
            y = 1, yend = 1),
            colour = "#2C3E50",
            linewidth = 0.8,
            arrow = arrow(angle = 30, length = unit(0.16, "inches"),
                        ends = ifelse(df_gene$V7 == "+", "last", "first"),
                        type = "closed")) +
          
          # Intrones con etiquetas
          geom_segment(data = df_sorted %>% filter(intron_length > 0),
                      aes(x = lag(xend), xend = xstart, y = 1, yend = 1),
                      color = "#808080", linewidth = 0.5, linetype = "solid") +
          
          # Elementos génicos (exones, UTRs, etc.) - mucho más altos
          geom_rect_interactive(data = df,
                              aes(xmin = xstart, xmax = xend,
                                  ymin = 0.95, ymax = 1.05,
                                  fill = group,
                                  tooltip = sprintf("%s\nLength: %d pb", text, largo),
                                  data_id = xstart),
                              alpha = 1) +
          
          # Configuración de colores y tema
          scale_fill_manual(values = custom_colors) +
          coord_cartesian(
            xlim = c(min(df_gene$V4) - 0.05 * current_gene_length,
                    max(df_gene$V5) + 0.05 * current_gene_length + length_difference),
            ylim = c(0.8, 1.2)
          ) +
          theme_minimal() +
          theme(
            aspect.ratio = 1/16,  # Más ancho horizontal
            legend.position = "none",
            panel.grid = element_blank(),
            panel.background = element_rect(fill = "#FFFFFF", colour = "#FFFFFF"),
            axis.title.x = element_blank(),
            axis.title.y = element_blank(),
            axis.text.x = element_blank(),
            axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            plot.margin = margin(5, 5, 5, 5)  # Reducido aún más el margen
          ) +
          # Información sobre la secuencia
          geom_richtext(
            aes(x = min(df_gene$V4), y = 0.852,
                label = composicion_secuencia),
            size = 7.5, hjust = 0, color = "#2C3E50"
          ) +
          geom_richtext(
            aes(x = min(df_gene$V4), y = 1.152,
                label = largo_secuencia),
            size = 7.5, hjust = 0, color = "#2C3E50"
          )
        
        # Configurar opciones de interactividad
        girafe(ggobj = gg_lines,
               height = 5.5,  # Aumentado aún más
               width_svg = 20,  # Ancho máximo
               options = list(
                 opts_hover(css = "fill:#FFD700;stroke:black;stroke-width:2px;"),
                 opts_hover_inv(css = "opacity:0.98;"),
                 opts_selection(css = "fill:#FFD700;stroke:black;stroke-width:2px;"),
                 opts_toolbar(position = "topright"),
                 opts_sizing(rescale = TRUE, width = 1) # Ajuste para ocupar el ancho completo
               ))
      })
    }
  )
}

# Función server del módulo de Plot para ortólogos
plotServerOrtologous <- function(id, data, max_gene_length, min_gene_coord, max_gene_coord, genSequences, plotIndex, gene_name, use_blast = TRUE) {
  moduleServer(
    id,
    function(input, output, session) {
      output$plot <- renderGirafe({
        req(data)
        
        # Procesamiento de datos
        df_separated <- data %>% 
          separate(V9, into = paste0("V9_", 1:12), sep = "; ", fill = "right")
        
        df_gene <- df_separated %>% filter(V3 == "gene")
        df_other <- df_separated %>% 
          filter(V3 %in% c("exon", "start_codon", "stop_codon") | grepl("UTR", V3)) %>%
          mutate(group = case_when(
            V3 == "exon" ~ 1,
            V3 %in% c("start_codon", "stop_codon") ~ 2,
            grepl("UTR", V3) ~ 3,
            TRUE ~ NA_real_
          )) %>%
          mutate(text = pmap_chr(
            list(V9_1, V9_2, V9_3, V9_4, V9_5, V9_6, V9_7, V9_8, V9_9, V9_10, V9_11, V9_12), 
            ~ str_c(na.omit(c(...)), collapse = "\n")
          ))
        
        df <- data.frame(
          y = rep(1, nrow(df_other)),
          xstart = df_other$V4,
          xend = df_other$V5,
          group = factor(df_other$group),
          text = df_other$text
        )
        
        # Agregar columna largo a df_gene y df
        df$largo <- df$xend - df$xstart + 1
        df_gene$largo <- df_gene$V5 - df_gene$V4 + 1
        
        # Obtener información del gen desde NCBI solo si use_blast es TRUE
        if (use_blast) {
          gene_data <- fetch_gene_data(
            df_gene$V1, 
            list(start = df_gene$V4, end = df_gene$V5)
          )
          
          # Guardar secuencia del gen
          current_genSequences <- genSequences()
          current_genSequences[[plotIndex]] <- gene_data$file_content
          genSequences(current_genSequences)
          
          # Calcular composición de la secuencia
          seq_info <- calculate_sequence_composition(gene_data$sequence)
          composicion_secuencia <- seq_info$composition
          card_titulo <- sprintf("%s | Gene: %s", gene_data$title, gene_name)
        } else {
          composicion_secuencia <- "BLAST information disabled"
          current_genSequences <- genSequences()
          current_genSequences[[plotIndex]] <- "BLAST information disabled"
          genSequences(current_genSequences)
          card_titulo <- sprintf("Gene: %s", gene_name)
        }
        
        largo_secuencia <- sprintf("Gene Length: %d pb", df_gene$largo)
        
        # Calcular dimensiones para el gráfico
        current_gene_length <- max(df_gene$V5) - min(df_gene$V4)
        length_difference <- max_gene_length() - current_gene_length
        
        # Calcular longitudes de intrones
        df_sorted <- df %>% arrange(xstart)
        df_sorted$intron_length <- c(0, diff(df_sorted$xstart) - lag(df_sorted$largo)[-1])
        
        # Definir colores y estilos
        custom_colors <- c(
          "1" = "#FF6B6B",  # Exones en rojo suave
          "2" = "#4ECDC4",  # Codones start/stop en turquesa
          "3" = "#45B7D1"   # UTRs en azul claro
        )
        
        # Crear gráfico interactivo con ggiraph
        gg_lines <- ggplot() +
          # Línea base del gen con gradiente
          geom_segment(data = data.frame(
            x = ifelse(df_gene$V7 == "-", df_gene$V4 - 0.05 * current_gene_length, df_gene$V4),
            xend = ifelse(df_gene$V7 == "+", df_gene$V5 + 0.05 * current_gene_length + length_difference, df_gene$V5 + length_difference),
            y = 1, yend = 1
          ), aes(x = x, xend = xend, y = y, yend = yend),
          color = "#FFFFFF", linewidth = 0.8) +
          
          # Flecha de dirección (ahora detrás de los elementos)
          geom_segment(aes(
            x = ifelse(df_gene$V7 == "-", df_gene$V4 - 0.1 * df_gene$largo, df_gene$V4),
            xend = ifelse(df_gene$V7 == "+", df_gene$V5 + 0.1 * df_gene$largo, df_gene$V5),
            y = 1, yend = 1),
            colour = "#2C3E50",
            linewidth = 0.8,
            arrow = arrow(angle = 30, length = unit(0.16, "inches"),
                        ends = ifelse(df_gene$V7 == "+", "last", "first"),
                        type = "closed")) +
          
          # Intrones con etiquetas
          geom_segment(data = df_sorted %>% filter(intron_length > 0),
                      aes(x = lag(xend), xend = xstart, y = 1, yend = 1),
                      color = "#808080", linewidth = 0.5, linetype = "dashed") +
          
          # Elementos génicos (exones, UTRs, etc.) - mucho más altos
          geom_rect_interactive(data = df,
                              aes(xmin = xstart, xmax = xend,
                                  ymin = 0.95, ymax = 1.05,
                                  fill = group,
                                  tooltip = sprintf("%s\nLength: %d pb", text, largo),
                                  data_id = xstart),
                              alpha = 1) +
          
          # Configuración de colores y tema
          scale_fill_manual(values = custom_colors) +
          coord_cartesian(
            xlim = c(min(df_gene$V4) - 0.05 * current_gene_length,
                    max(df_gene$V5) + 0.05 * current_gene_length + length_difference),
            ylim = c(0.8, 1.2)
          ) +
          theme_minimal() +
          theme(
            aspect.ratio = 1/16,  # Más ancho horizontal
            legend.position = "none",
            panel.grid = element_blank(),
            panel.background = element_rect(fill = "#FFFFFF", colour = "#FFFFFF"),
            axis.title.x = element_blank(),
            axis.title.y = element_blank(),
            axis.text.x = element_blank(),
            axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            plot.margin = margin(0, 0, 0, 0)  # Reducido aún más el margen
          ) +
          # Información sobre la secuencia
          geom_richtext(
            aes(x = min(df_gene$V4), y = 0.852,
                label = composicion_secuencia),
            size = 7.5, hjust = 0, color = "#2C3E50"
          ) +
          geom_richtext(
            aes(x = min(df_gene$V4), y = 1.152,
                label = largo_secuencia),
            size = 7.5, hjust = 0, color = "#2C3E50"
          )
        
        # Configurar opciones de interactividad
        girafe(ggobj = gg_lines,
               height = 5.5,  # Aumentado aún más
               width_svg = 20,  # Ancho máximo
               options = list(
                 opts_hover(css = "fill:#FFD700;stroke:black;stroke-width:2px;"),
                 opts_hover_inv(css = "opacity:0.98;"),
                 opts_selection(css = "fill:#FFD700;stroke:black;stroke-width:2px;"),
                 opts_toolbar(position = "topright"),
                 opts_sizing(rescale = TRUE, width = 1) # Ajuste para ocupar el ancho completo
               ))
      })
    }
  )
}

# UI Principal
ui <- fluidPage(
  # Configuración general
  tags$head(
    tags$style(HTML("
      .navbar {
        background-color: #2C3E50 !important;
      }
      .navbar-brand, .nav-link {
        color: #FFFFFF !important;
      }
      .nav-link.active {
        color: #18BC9C !important;
      }
      .nav-link:hover {
        color: #18BC9C !important;
      }
      .btn-primary {
        background-color: #18BC9C !important;
        border-color: #18BC9C !important;
      }
      .btn-primary:hover {
        background-color: #128F76 !important;
        border-color: #128F76 !important;
      }
      .btn-download {
        position: absolute;
        right: 10px;
        top: 10px;
        padding: 2px 5px;
        font-size: 12px;
        background-color: #18BC9C !important;
        border-color: #18BC9C !important;
      }
      .card {
        box-shadow: 0 4px 8px 0 rgba(0,0,0,0.1);
        transition: 0.3s;
        border-radius: 5px;
        margin-bottom: 20px;
      }
      .card:hover {
        box-shadow: 0 8px 16px 0 rgba(0,0,0,0.2);
      }
      .card-header {
        background: #2C3E50 !important;
        color: white !important;
        font-weight: bold;
        border-radius: 5px 5px 0 0 !important;
      }
      .card-body {
        display: flex;
        justify-content: center;
        align-items: center;
        padding: 0 !important;
      }
      .ggiraph-container {
        margin: 0 auto;
        text-align: center;
        width: 100% !important;
      }
      .ggiraph-svg {
        margin: 0 auto !important;
        display: block !important;
      }
      .alert {
        position: fixed;
        bottom: 20px;
        right: 20px;
        z-index: 9999;
        min-width: 300px;
        animation: slideIn 0.5s ease-in-out;
      }
      @keyframes slideIn {
        from {
          transform: translateX(100%);
          opacity: 0;
        }
        to {
          transform: translateX(0);
          opacity: 1;
        }
      }
      .waiter-overlay {
        background-color: rgba(255, 255, 255, 0.8);
      }
      .loading-message {
        color: #2C3E50;
        font-size: 1.2em;
        margin-top: 10px;
      }
      .panel-content {
        background-color: white;
        padding: 20px;
        border-radius: 5px;
        box-shadow: 0 2px 4px rgba(0,0,0,0.05);
      }
      .blast-option {
        margin: 10px 0;
        display: flex;
        align-items: center;
        gap: 5px;
      }
      .blast-info-icon {
        color: #18BC9C;
        cursor: help;
        margin-left: 5px;
      }
      .blast-info-icon:hover {
        color: #128F76;
      }
    "))
  ),
  # Cargar módulos
  shinyjs::useShinyjs(),
  use_waiter(), # Para indicadores de carga
  theme = theme_custom,
  
  # Navegación principal
  navbarPage(
    title = "Gene Annotation Viewer",
    id = "navtabs",
    collapsible = TRUE,
    
    # Pestaña de búsqueda de homólogos
    tabPanel(
      "Homologous search",
      value = "homologous",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          div(class = "panel-content",
            fileInput(inputId = "file1", 
                     label = "Upload annotation file",
                     accept = c(".gff", ".gff3", ".txt")),
            textInput(inputId = "filter1", 
                     label = "Search gene",
                     placeholder = "Enter gene name"),
            div(class = "blast-option",
                checkboxInput(inputId = "use_blast1",
                            label = "Enhanced with BLAST",
                            value = TRUE),
                icon("info-circle", class = "blast-info-icon"),
                title = "Enable to fetch additional gene information including sequence and nucleotide composition from NCBI BLAST database. This may slow down the visualization generation."
            ),
            actionButton(inputId = "generate1", 
                        label = "Generate visualization", 
                        class = "btn-primary btn-block",
                        icon = icon("dna")),
            hr(),
            div(id = "messages")
          )
        ),
        mainPanel(
          width = 9,
          div(class = "content-wrapper",
            # Contenedor para el spinner localizado
            div(id = "plot-container",
                style = "position: relative; min-height: 200px;",
          uiOutput("plotUI")
            )
          )
        )
      )
    ),
    
    # Pestaña de búsqueda de ortólogos
    tabPanel(
      "Ortholog Search",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          div(class = "panel-content",
            fileInput(inputId = "files", 
                     label = "Upload annotation files", 
                     multiple = TRUE,
                     accept = c(".gff", ".gff3", ".txt")),
            textInput(inputId = "gene_name", 
                     label = "Gene name",
                     placeholder = "Enter gene name"),
            div(class = "blast-option",
                checkboxInput(inputId = "use_blast_ortho",
                            label = "Enhanced with BLAST",
                            value = TRUE),
                icon("info-circle", class = "blast-info-icon"),
                title = "Enable to fetch additional gene information including sequence and nucleotide composition from NCBI BLAST database. This may slow down the visualization generation."
            ),
            actionButton(inputId = "search_gene", 
                        label = "Search", 
                        class = "btn-primary btn-block",
                        icon = icon("search")),
            hr(),
            div(id = "orthologous_messages")
          )
        ),
        mainPanel(
          width = 9,
          div(class = "content-wrapper",
          uiOutput("orthologous_plots_ui")
          )
        )
      )
    ),
    
    # Nueva pestaña de ayuda
    tabPanel(
      "Help",
      fluidRow(
        column(10, offset = 1,
          div(class = "help-content",
            tags$style(HTML("
              .help-content {
                padding: 20px;
                background: white;
                border-radius: 10px;
                box-shadow: 0 4px 6px rgba(0,0,0,0.1);
              }
              .help-section {
                margin-bottom: 30px;
                padding: 20px;
                background: #f8f9fa;
                border-radius: 8px;
                transition: all 0.3s ease;
              }
              .help-section:hover {
                transform: translateY(-2px);
                box-shadow: 0 6px 12px rgba(0,0,0,0.1);
              }
              .help-section h3 {
                color: #2C3E50;
                margin-bottom: 15px;
                font-weight: 600;
              }
              .help-section p {
                color: #666;
                line-height: 1.6;
              }
              .help-section ul, .help-section ol {
                padding-left: 20px;
              }
              .help-section li {
                margin-bottom: 8px;
                color: #666;
              }
              .help-icon {
                font-size: 24px;
                margin-right: 10px;
                color: #18BC9C;
              }
              .feature-card {
                background: white;
                padding: 15px;
                border-radius: 8px;
                margin-bottom: 15px;
                border-left: 4px solid #18BC9C;
              }
              .feature-card h4 {
                color: #2C3E50;
                margin-bottom: 10px;
              }
              .feature-card p {
                color: #666;
                margin-bottom: 0;
              }
            ")),
            div(class = "help-section",
              h3(icon("dna", class = "help-icon"), "Homolog Search"),
              p("This function allows you to visualize the structure of a specific gene:"),
              tags$ol(
                tags$li("Upload a genomic annotation file in GFF3 format."),
                tags$li("Enter the name of the gene you want to search."),
                tags$li("Choose whether to enable BLAST information retrieval."),
                tags$li("Click 'Generate visualization'."),
                tags$li("The application will show the gene structure with exons, introns, and other features.")
              )
            ),
            div(class = "help-section",
              h3(icon("search", class = "help-icon"), "Ortholog Search"),
              p("This function allows you to compare the structure of a gene in different organisms:"),
              tags$ol(
                tags$li("Upload multiple genomic annotation files."),
                tags$li("Enter the name of the gene you want to search in all files."),
                tags$li("Choose whether to enable BLAST information retrieval."),
                tags$li("Click 'Search'."),
                tags$li("The application will show the gene structure in each organism for comparison.")
              )
            ),
            div(class = "help-section",
              h3(icon("chart-bar", class = "help-icon"), "Results Interpretation"),
              p("The graphs show the gene structure with the following features:"),
              div(class = "feature-card",
                h4("Basic Structure"),
                p("• Exons represented as bars\n• Transcription direction indicated by an arrow\n• Length of elements in base pairs")
              ),
              div(class = "feature-card",
                h4("Enhanced Information (BLAST enabled)"),
                p("• Sequence composition (percentage of A, T, G, C)\n• Detailed gene information from NCBI\n• Option to download the DNA sequence")
              ),
              div(class = "feature-card",
                h4("Interactive Features"),
                p("• Hover over elements to see detailed information\n• Click on elements to highlight them\n• Download sequences for further analysis")
              )
            )
          )
        )
      )
    )
  )
)

# Servidor
server <- function(input, output, session) {
  # Variables reactivas para homólogos
  plotCounterHomologous <- reactiveVal(0)
  titlesHomologous <- reactiveVal(list())
  existingPlotsHomologous <- reactiveVal(list())
  fileDataHomologous <- reactiveVal(list())
  chrNamesHomologous <- reactiveVal(list())
  genSequencesHomologous <- reactiveVal(list())
  blastStatesHomologous <- reactiveVal(list())
  
  # Variables reactivas para ortólogos
  plotCounterOrthologous <- reactiveVal(0)
  titlesOrthologous <- reactiveVal(list())
  existingPlotsOrthologous <- reactiveVal(list())
  fileDataOrthologous <- reactiveVal(list())
  chrNamesOrthologous <- reactiveVal(list())
  genSequencesOrthologous <- reactiveVal(list())
  blastStatesOrthologous <- reactiveVal(list())
  
  # Variables compartidas para dimensiones
  max_gene_length <- reactiveVal(0)
  min_gene_coord <- reactiveVal(Inf)
  max_gene_coord <- reactiveVal(-Inf)
  
  # Spinner de carga personalizado para cada gráfico
  plot_loading <- function(plot_id, is_orthologous = FALSE) {
    div_id <- if(is_orthologous) {
      sprintf("plot-container-ortho-%s", plot_id)
    } else {
      sprintf("plot-container-homo-%s", plot_id)
    }
    Waiter$new(
      id = div_id,
      html = tagList(
        spin_3(),
        div(
          style = "color: #18BC9C;",
          class = "loading-message", 
          "Generando visualización..."
        )
      ),
      color = transparent(.8)
    )
  }

  # Observador para cambios de pestaña
  observeEvent(input$navtabs, {
    # Limpiar inmediatamente el contenido de la pestaña anterior
    if (input$navtabs == "homologous") {
      # Limpiar contenido de ortólogos
      plotCounterOrthologous(0)
      titlesOrthologous(list())
      existingPlotsOrthologous(list())
      fileDataOrthologous(list())
      chrNamesOrthologous(list())
      genSequencesOrthologous(list())
      blastStatesOrthologous(list())
      
      # Reiniciar variables de homólogos
      plotCounterHomologous(0)
      titlesHomologous(list())
      existingPlotsHomologous(list())
      fileDataHomologous(list())
      chrNamesHomologous(list())
      genSequencesHomologous(list())
      blastStatesHomologous(list())
      
      # Limpiar inputs
      shinyjs::reset("file1")
      shinyjs::reset("filter1")
      shinyjs::enable("file1")
    } else {
      # Limpiar contenido de homólogos
      plotCounterHomologous(0)
      titlesHomologous(list())
      existingPlotsHomologous(list())
      fileDataHomologous(list())
      chrNamesHomologous(list())
      genSequencesHomologous(list())
      blastStatesHomologous(list())
      
      # Reiniciar variables de ortólogos
      plotCounterOrthologous(0)
      titlesOrthologous(list())
      existingPlotsOrthologous(list())
      fileDataOrthologous(list())
      chrNamesOrthologous(list())
      genSequencesOrthologous(list())
      blastStatesOrthologous(list())
      
      # Limpiar inputs
      shinyjs::reset("files")
      shinyjs::reset("gene_name")
    }
    # Reiniciar dimensiones compartidas
    max_gene_length(0)
    min_gene_coord(Inf)
    max_gene_coord(-Inf)
  })

  # Gestión de archivos para ortólogos
  observeEvent(input$files, {
    req(input$files)
    lapply(seq_along(input$files$datapath), function(i) {
      showNotification(
        sprintf("File %s uploaded successfully", input$files$name[i]),
        type = "message",
        duration = 3
      )
    })
  })

  # Gestión de la búsqueda de genes homólogos
  observe({
    lapply(1, function(i) {
      observeEvent(input[[paste0("file", i)]], {
        shinyjs::disable(paste0("file", i))
        showNotification(
          "File uploaded successfully",
          type = "message",
          duration = 3
        )
      })
      
      filteredData <- reactive({
        req(input[[paste0("file", i)]])
        
        if (input[[paste0("filter", i)]] != "") {
          ruta_archivo <- input[[paste0("file", i)]]$datapath
          filter_text <- isolate(input[[paste0("filter", i)]])
          
          search_gene_in_file(ruta_archivo, filter_text)
        } else {
          data.frame()
        }
      })
      
      # Generación de visualización para homólogos
      observeEvent(input[[paste0("generate", i)]], {
        data <- filteredData()
        if (is.null(data) || nrow(data) == 0) {
          showNotification(
            "Gene not found in file",
            type = "error",
            duration = 5
          )
          return()
        }

        newCount <- plotCounterHomologous() + 1
        w_plot <- plot_loading(newCount, FALSE)
        w_plot$show()
        
        showNotification(
          "Gene found. Generating visualization...",
          type = "message",
          duration = NULL,
          id = "search-status"
        )
        
        tryCatch({
          plotCounterHomologous(newCount)
          
          df_gene <- data %>% filter(V3 == "gene")
          
          if (nrow(df_gene) > 0) {
            chr_name <- df_gene$V1[1]
            
            if (!is.na(chr_name)) {
            filter_text <- isolate(input[[paste0("filter", i)]])
            
              # Obtener información del gen desde NCBI si BLAST está habilitado
              if (input$use_blast1) {
                gene_data <- fetch_gene_data(
                  chr_name,
                  list(start = df_gene$V4, end = df_gene$V5)
                )
                card_titulo <- sprintf("%s | Gene: %s", gene_data$title, filter_text)
              } else {
                card_titulo <- sprintf("Gene: %s", filter_text)
              }
            
            current_gene_length <- max(df_gene$V5) - min(df_gene$V4)
            if (current_gene_length > max_gene_length()) {
              max_gene_length(current_gene_length)
              }
              min_gene_coord(min(min_gene_coord(), min(df_gene$V4)))
              max_gene_coord(max(max_gene_coord(), max(df_gene$V5)))
              
              titlesHomologous(c(titlesHomologous(), card_titulo))
              fileDataHomologous(c(fileDataHomologous(), list(data)))
              chrNamesHomologous(c(chrNamesHomologous(), chr_name))
              
              existingPlotsHomologous(c(existingPlotsHomologous(), list(
                plotServerHomologous(
                  paste0("plot_homo_", newCount),
                data,
                max_gene_length,
                min_gene_coord,
                max_gene_coord,
                  genSequencesHomologous,
                  newCount,
                  filter_text,
                  input$use_blast1
                )
              )))
              
              # Guardar el estado de BLAST para este gráfico
              current_blast_states <- blastStatesHomologous()
              current_blast_states[[newCount]] <- input$use_blast1
              blastStatesHomologous(current_blast_states)
              
              removeNotification(id = "search-status")
              showNotification(
                "Visualization generated successfully",
                type = "message",
                duration = 5
              )
            }
          }
        }, error = function(e) {
          removeNotification(id = "search-status")
          showNotification(
            sprintf("Error: %s", e$message),
            type = "error",
            duration = 5
          )
        }, finally = {
          w_plot$hide()
        })
      })
    })
  })
  
  # Búsqueda de ortólogos
  observeEvent(input$search_gene, {
    req(input$files)
    req(input$gene_name)
    
    w_ortho <- plot_loading("orthologous_plots_ui", TRUE)
    w_ortho$show()
    
    showNotification(
      "Searching gene in multiple files...",
      type = "message",
      duration = NULL,
      id = "ortho-search-status"
    )
    
    files <- input$files$datapath
    gene_name <- input$gene_name
    found_count <- 0
    
    results <- lapply(seq_along(files), function(j) {
      file <- files[j]
      data <- search_gene_in_file(file, gene_name)
      
      if (is.null(data) || nrow(data) == 0) {
        return(NULL)
      }
      
      found_count <<- found_count + 1
      
      isolate({
        newCount <- plotCounterOrthologous() + 1
        plotCounterOrthologous(newCount)
        
        df_gene <- data %>% filter(V3 == "gene")
        
        if (nrow(df_gene) >= 1) {
          chr_name <- df_gene %>% select(V1) %>% slice(1) %>% pull()
          
          if (!is.na(chr_name)) {
            current_gene_length <- max(df_gene$V5) - min(df_gene$V4)
            if (current_gene_length > max_gene_length()) {
              max_gene_length(current_gene_length)
              min_gene_coord(min(min_gene_coord(), min(df_gene$V4)))
              max_gene_coord(max(max_gene_coord(), max(df_gene$V5)))
            }
            
            # Obtener información del gen desde NCBI si BLAST está habilitado
            if (input$use_blast_ortho) {
              gene_data <- fetch_gene_data(
                chr_name,
                list(start = df_gene$V4, end = df_gene$V5)
              )
              card_titulo <- sprintf("%s | Gene: %s", gene_data$title, gene_name)
            } else {
              card_titulo <- sprintf("Gene: %s", gene_name)
            }
            
            titlesOrthologous(c(titlesOrthologous(), card_titulo))
            fileDataOrthologous(c(fileDataOrthologous(), list(data)))
            chrNamesOrthologous(c(chrNamesOrthologous(), chr_name))
            
            existingPlotsOrthologous(c(existingPlotsOrthologous(), list(
              plotServerOrtologous(
                paste0("plot_ortho_", newCount),
                data,
                max_gene_length,
                min_gene_coord,
                max_gene_coord,
                genSequencesOrthologous,
                newCount,
                gene_name,
                input$use_blast_ortho
              )
            )))
            
            # Guardar el estado de BLAST para este gráfico
            current_blast_states <- blastStatesOrthologous()
            current_blast_states[[newCount]] <- input$use_blast_ortho
            blastStatesOrthologous(current_blast_states)
            
            return(TRUE)
          }
        }
        return(NULL)
      })
    })
    
    removeNotification(id = "ortho-search-status")
    if (sum(!sapply(results, is.null)) > 0) {
      showNotification(
        sprintf("Gene found in %d file(s). Visualization generated successfully.", found_count),
        type = "message",
        duration = 5
      )
    } else {
      showNotification(
        "Gene not found in any file",
        type = "error",
        duration = 5
      )
    }
    
    w_ortho$hide()
  })

  # Renderizado de la interfaz de visualización para homólogos
  output$plotUI <- renderUI({
    req(plotCounterHomologous() > 0)
    
    plotUIs <- lapply(seq_len(plotCounterHomologous()), function(i) {
      div_id <- sprintf("plot-container-homo-%s", i)
      div(class = "card mb-3", style = "height: 180px; width: 100%;",
          div(class = "card-header", style = "background-color: #E7E7E8; color: black; padding: 10px 15px;",
              titlesHomologous()[[i]],
              if(blastStatesHomologous()[[i]]) {
                downloadButton(paste0("download_homo_", i), 
                             "Download sequence", 
                             class = "btn-download")
              }),
          div(class = "card-body", style = "background-color: white; overflow: hidden; padding: 0px; width: 100%;",
              div(id = div_id, style = "position: relative; height: 100%; width: 100%;",
                  plotUIHomologous(paste0("plot_homo_", i))
              )
          )
      )
    })
    
    tagList(plotUIs)
  })

  # Renderizado de la interfaz de visualización para ortólogos
  output$orthologous_plots_ui <- renderUI({
    req(plotCounterOrthologous() > 0)
    
    plotUIs <- lapply(seq_len(plotCounterOrthologous()), function(i) {
      div_id <- sprintf("plot-container-ortho-%s", i)
      div(class = "card mb-3", style = "height: 180px; width: 100%;",
          div(class = "card-header", style = "background-color: #E7E7E8; color: black; padding: 10px 15px;",
              titlesOrthologous()[[i]],
              if(blastStatesOrthologous()[[i]]) {
                downloadButton(paste0("download_ortho_", i), 
                             "Download sequence", 
                             class = "btn-download")
              }),
          div(class = "card-body", style = "background-color: white; overflow: hidden; padding: 0px; width: 100%;",
              div(id = div_id, style = "position: relative; height: 100%; width: 100%;",
                  plotUIOrtologous(paste0("plot_ortho_", i))
              )
          )
      )
    })
    
    tagList(plotUIs)
  })
  
  # Gestión de descargas para homólogos
  observe({
    lapply(seq_len(plotCounterHomologous()), function(i) {
      output[[paste0("download_homo_", i)]] <- downloadHandler(
        filename = function() {
          paste0("gene_sequence_", i, ".txt")
        },
        content = function(file) {
          writeLines(genSequencesHomologous()[[i]], file)
        }
      )
    })
  })

  # Gestión de descargas para ortólogos
  observe({
    lapply(seq_len(plotCounterOrthologous()), function(i) {
      output[[paste0("download_ortho_", i)]] <- downloadHandler(
        filename = function() {
          paste0("ortholog_sequence_", i, ".txt")
        },
        content = function(file) {
          writeLines(genSequencesOrthologous()[[i]], file)
        }
      )
    })
  })
}

shinyApp(ui = ui, server = server)