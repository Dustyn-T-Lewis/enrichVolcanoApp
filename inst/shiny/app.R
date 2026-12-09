# The enrichVolcanoApp GUI. Launch with enrichVolcanoApp::ev_app().

library(shiny)
library(enrichVolcano)

palettes <- c("default", "viridis", "okabe")

read_table <- function(path) utils::read.csv(path, check.names = FALSE)

# Blank text boxes mean "let the package find the column".
named_columns <- function(...) {
  cols <- lapply(list(...), trimws)
  cols[nzchar(cols)]
}

split_genes <- function(text) {
  genes <- trimws(strsplit(text, "[,;[:space:]]+")[[1]])
  genes <- genes[nzchar(genes)]
  if (length(genes) > 0) genes
}

example_inputs <- function() {
  fgsea <- system.file("extdata", "examples", "yvo_fgsea.csv.gz", package = "enrichVolcano")
  list(
    da = suppressMessages(read_example("yvo"))$da,
    enrichment = suppressMessages(as_enrichment(read_table(fgsea)))
  )
}

# as_enrichment() uses column names only for a table it is told is custom.
uploaded_inputs <- function(da_path, enrichment_path, da_columns = list(), enrichment_columns = list()) {
  if (length(enrichment_columns) > 0) enrichment_columns$enrichment_test <- "custom"
  list(
    da = suppressMessages(do.call(as_da, c(list(read_table(da_path)), da_columns))),
    enrichment = suppressMessages(do.call(as_enrichment, c(list(read_table(enrichment_path)), enrichment_columns)))
  )
}

shared_contrasts <- function(inputs) {
  intersect(unique(inputs$enrichment@results$contrast), unique(inputs$da$contrast))
}

# A package error is something the user can fix, so show its text in the panel.
or_message <- function(expr) {
  tryCatch(expr, enrichVolcano_error = function(e) {
    validate(need(FALSE, cli::ansi_strip(conditionMessage(e))))
  })
}

ui <- fluidPage(
  titlePanel("enrichVolcano"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      checkboxInput("use_example", "Load the YvO example", value = TRUE),
      conditionalPanel(
        "!input.use_example",
        fileInput("da_file", "Differential abundance CSV", accept = c(".csv", ".gz")),
        fileInput("enrichment_file", "Enrichment CSV", accept = c(".csv", ".gz")),
        tags$details(
          tags$summary("My columns have other names"),
          helpText("Leave the boxes empty for limma, limpa, proteoDA, MSstats, fgsea, fry or clusterProfiler tables."),
          fluidRow(
            column(6, textInput("gene", "Gene", "")),
            column(6, textInput("logfc", "Log fold change", ""))
          ),
          fluidRow(
            column(6, textInput("p", "P value", "")),
            column(6, textInput("padj", "Adjusted P", ""))
          ),
          fluidRow(
            column(6, textInput("term", "Term", "")),
            column(6, textInput("score", "Score", ""))
          ),
          fluidRow(
            column(6, textInput("term_padj", "Term adjusted P", "")),
            column(6, textInput("size", "Set size", ""))
          )
        )
      ),
      tags$hr(),
      selectInput("palette", "Palette", palettes),
      sliderInput("term_threshold", "Term FDR", 0.01, 0.25, 0.05, 0.01),
      tags$hr(),
      downloadButton("download", "Download this plot (PDF)")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tab",
        tabPanel(
          "Ring",
          fluidRow(
            column(3, selectInput("contrast", "Contrast", choices = NULL)),
            column(2, numericInput("ring_terms", "Terms", 12, min = 1, max = 30)),
            column(3, sliderInput("p_threshold", "Protein P", 0.001, 0.2, 0.05, 0.001)),
            column(4, textInput("label_genes", "Genes to label", "", placeholder = "MYH7, TTN"))
          ),
          plotOutput("ring", height = "720px")
        ),
        tabPanel(
          "Scatter",
          fluidRow(
            column(3, selectInput("x", "Horizontal", choices = NULL)),
            column(3, selectInput("y", "Vertical", choices = NULL)),
            column(3, selectInput("comparison", "Highlight", c("concordance", "reversal"))),
            column(3, numericInput("scatter_labels", "Labels", 20, min = 0, max = 60))
          ),
          plotOutput("scatter", height = "720px")
        ),
        tabPanel(
          "Dot matrix",
          fluidRow(
            column(5, selectInput("matrix_contrasts", "Contrasts", choices = NULL, multiple = TRUE)),
            column(2, numericInput("matrix_terms", "Terms each", 5, min = 1, max = 20)),
            column(2, checkboxInput("leading_edge", "Leading edge", FALSE)),
            column(2, checkboxInput("counts", "Counts", FALSE))
          ),
          plotOutput("matrix", height = "720px")
        ),
        tabPanel(
          "Inputs",
          h4("Enrichment"), tableOutput("enrichment_table"),
          h4("Differential abundance"), tableOutput("da_table")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  inputs <- reactive({
    if (isTRUE(input$use_example)) {
      return(example_inputs())
    }
    req(input$da_file, input$enrichment_file)
    or_message(uploaded_inputs(
      input$da_file$datapath, input$enrichment_file$datapath,
      named_columns(gene = input$gene, logfc = input$logfc, p = input$p, padj = input$padj),
      named_columns(term = input$term, score = input$score, padj = input$term_padj, size = input$size)
    ))
  })

  observeEvent(inputs(), {
    ring <- shared_contrasts(inputs())
    all <- unique(inputs()$enrichment@results$contrast)
    updateSelectInput(session, "contrast", choices = ring)
    updateSelectInput(session, "x", choices = all, selected = all[1])
    updateSelectInput(session, "y", choices = all, selected = all[min(2, length(all))])
    updateSelectInput(session, "matrix_contrasts", choices = all, selected = all)
  })

  theme <- reactive(plot_theme(palette = input$palette))

  ring <- reactive({
    req(input$contrast)
    or_message(suppressMessages(plot_volcano_ring(
      inputs()$da, inputs()$enrichment,
      contrast = input$contrast, databases = NULL, n_terms = input$ring_terms,
      term_threshold = input$term_threshold, p_threshold = input$p_threshold,
      label_genes = split_genes(input$label_genes), title = input$contrast, theme = theme()
    )))
  })

  scatter <- reactive({
    req(input$x, input$y)
    validate(need(input$x != input$y, "Choose two different contrasts."))
    or_message(suppressMessages(plot_scatter(
      inputs()$enrichment, input$x, input$y,
      comparison = input$comparison, term_threshold = input$term_threshold,
      label_n = input$scatter_labels, theme = theme()
    )))
  })

  dot_matrix <- reactive({
    req(input$matrix_contrasts)
    or_message(suppressMessages(plot_dot_matrix(
      inputs()$enrichment,
      contrasts = input$matrix_contrasts, n_terms = input$matrix_terms,
      term_threshold = input$term_threshold, leading_edge = input$leading_edge,
      counts = input$counts, theme = theme()
    )))
  })

  output$ring <- renderPlot(ring(), res = 96)
  output$scatter <- renderPlot(scatter(), res = 96)
  output$matrix <- renderPlot(dot_matrix(), res = 96)

  output$enrichment_table <- renderTable({
    shown <- inputs()$enrichment@results
    utils::head(shown[!vapply(shown, is.list, logical(1))], 20)
  })
  output$da_table <- renderTable(utils::head(as.data.frame(inputs()$da), 20))

  current <- reactive({
    switch(input$tab,
      Ring = list(Ring = ring()),
      Scatter = list(Scatter = scatter()),
      `Dot matrix` = list(`Dot matrix` = dot_matrix()),
      validate(need(FALSE, "Open a plot tab to download it."))
    )
  })

  output$download <- downloadHandler(
    filename = function() paste0("enrichVolcano_", tolower(gsub(" ", "_", input$tab)), ".pdf"),
    content = function(file) write_plot(current(), file)
  )
}

shinyApp(ui, server)
