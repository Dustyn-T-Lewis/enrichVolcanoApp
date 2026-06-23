# enrichVolcanoApp interactive GUI for enrichVolcano >= 0.3.0.
#
# Launch with enrichVolcanoApp::ev_app(). The app takes two tidy CSVs
# (differential abundance + enrichment), maps column names, and renders
# enrichVolcano::volcano_ring() live.

library(shiny)
library(enrichVolcano)

palettes <- c("default", "viridis", "okabe")
magnitudes <- c("neg_log_padj", "size")
label_modes <- c("none", "top_per_direction", "by_significance", "by_genes")

example_path <- function(name) {
  system.file("extdata", "examples", name, package = "enrichVolcano")
}

read_one <- function(path) {
  utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}

read_csv_input <- function(input_value, example_name) {
  if (isTRUE(input_value$use_example)) {
    fp <- example_path(example_name)
    validate(need(nzchar(fp), paste("Example", example_name, "not installed.")))
    return(read_one(fp))
  }
  req(input_value$file)
  read_one(input_value$file$datapath)
}

ui <- fluidPage(
  titlePanel("enrichVolcanoApp - volcano-in-ring builder"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      checkboxInput("use_example", "Load YvO example", value = TRUE),
      conditionalPanel(
        "!input.use_example",
        fileInput("da_file", "Differential abundance CSV", accept = ".csv"),
        fileInput("en_file", "Enrichment CSV", accept = ".csv")
      ),
      selectInput("contrast", "Contrast", choices = NULL),
      tags$hr(),
      tags$strong("Column overrides (defaults: limma + fgsea)"),
      fluidRow(
        column(6, textInput("gene_col", "gene_col", value = "gene")),
        column(6, textInput("logfc_col", "logfc_col", value = "logFC"))
      ),
      fluidRow(
        column(6, textInput("pval_col", "pval_col", value = "P.Value")),
        column(6, textInput("padj_col", "padj_col", value = "padj"))
      ),
      fluidRow(
        column(6, textInput("term_col", "term_col", value = "pathway")),
        column(6, textInput("nes_col", "nes_col", value = "NES"))
      ),
      fluidRow(
        column(6, textInput("size_col", "size_col", value = "size")),
        column(6, textInput("genes_col", "genes_col (auto if blank)",
          value = ""
        ))
      ),
      tags$hr(),
      selectInput("magnitude", "Arc thickness encoding", magnitudes),
      selectInput("palette", "Palette", palettes),
      selectInput("label_mode", "Volcano labels", label_modes),
      numericInput("label_n", "label_n", value = 5, min = 0, max = 30),
      sliderInput("p_threshold", "p threshold", 0.001, 0.2, 0.05, 0.005),
      tags$hr(),
      actionButton("build", "Build figure", class = "btn-primary"),
      tags$hr(),
      downloadButton("dl_pdf", "Download PDF"),
      downloadButton("dl_png", "Download PNG")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel("Figure", plotOutput("plot", height = "680px")),
        tabPanel("Enrichment", tableOutput("enrich_tbl")),
        tabPanel("DA", tableOutput("da_tbl")),
        tabPanel("Input summary", verbatimTextOutput("summary"))
      )
    )
  )
)

server <- function(input, output, session) {
  da_raw <- reactive({
    read_csv_input(
      list(use_example = input$use_example, file = input$da_file),
      "yvo_da.csv"
    )
  })

  en_raw <- reactive({
    read_csv_input(
      list(use_example = input$use_example, file = input$en_file),
      "yvo_enrichment.csv"
    )
  })

  observeEvent(da_raw(), {
    cn <- if ("contrast" %in% names(da_raw())) {
      unique(da_raw()$contrast)
    } else {
      "(no contrast column)"
    }
    updateSelectInput(session, "contrast", choices = cn, selected = cn[1])
  })

  slice_to_contrast <- function(d) {
    if ("contrast" %in% names(d) && nzchar(input$contrast %||% "")) {
      d[d$contrast == input$contrast, , drop = FALSE]
    } else {
      d
    }
  }

  da_slice <- reactive({
    d <- slice_to_contrast(da_raw())
    needs_padj <- input$padj_col == "padj" && !"padj" %in% names(d)
    if (needs_padj && "adj.P.Val" %in% names(d)) {
      names(d)[names(d) == "adj.P.Val"] <- "padj"
    }
    d
  })

  en_slice <- reactive({
    slice_to_contrast(en_raw())
  })

  output$summary <- renderText({
    da <- da_raw()
    en <- en_raw()
    da_cols <- paste(names(da), collapse = ", ")
    en_cols <- paste(names(en), collapse = ", ")
    paste0(
      "DA rows:      ", nrow(da), "  cols: ", da_cols, "\n",
      "Enrich rows:  ", nrow(en), "  cols: ", en_cols, "\n",
      "Contrasts:    ", paste(unique(da$contrast), collapse = ", ")
    )
  })

  output$da_tbl <- renderTable(utils::head(da_slice(), 50))
  output$enrich_tbl <- renderTable(utils::head(en_slice(), 50))

  result <- eventReactive(input$build, {
    req(da_slice(), en_slice())
    th <- volcano_ring_theme(palette = input$palette)
    args <- list(
      volc_df = da_slice(),
      enrich_df = en_slice(),
      gene_col = input$gene_col,
      logfc_col = input$logfc_col,
      pval_col = input$pval_col,
      padj_col = input$padj_col,
      term_col = input$term_col,
      nes_col = input$nes_col,
      size_col = input$size_col,
      magnitude = input$magnitude,
      p_threshold = input$p_threshold,
      label_mode = input$label_mode,
      label_n = input$label_n,
      theme = th,
      title = input$contrast
    )
    if (nzchar(input$genes_col)) args$genes_col <- input$genes_col
    withProgress(message = "Drawing the composite ...", {
      do.call(volcano_ring, args)
    })
  })

  output$plot <- renderPlot(
    {
      print(result())
    },
    res = 96
  )

  out_plot <- function(file, device, w = 9, h = 9) {
    ggplot2::ggsave(file, result(), device = device, width = w, height = h)
  }
  output$dl_pdf <- downloadHandler(
    filename = function() paste0("volcano_ring_", input$contrast, ".pdf"),
    content  = function(file) out_plot(file, "pdf")
  )
  output$dl_png <- downloadHandler(
    filename = function() paste0("volcano_ring_", input$contrast, ".png"),
    content  = function(file) out_plot(file, "png")
  )
}

`%||%` <- function(x, y) if (is.null(x) || !nzchar(x)) y else x

shinyApp(ui, server)
