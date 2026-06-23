#' Launch the enrichVolcano Shiny GUI
#'
#' Opens a small Shiny app that takes a differential abundance table and an
#' enrichment table (uploaded or read from the installed `enrichVolcano`
#' example fixtures) and renders `enrichVolcano::volcano_ring()`. The full
#' v0.3.0 column-mapping contract is exposed in the sidebar.
#'
#' @param ... Forwarded to [shiny::runApp()] (`launch.browser`, `port`, ...).
#' @return Invisibly `NULL`; called for the side effect.
#' @export
ev_app <- function(...) {
  if (!requireNamespace("shiny", quietly = TRUE)) {
    cli::cli_abort(
      c("The {.pkg shiny} package is required for {.fn ev_app}.",
        "i" = "Install it with {.code install.packages(\"shiny\")}."
      ),
      class = "enrichVolcanoApp_shiny_missing"
    )
  }
  if (!requireNamespace("enrichVolcano", quietly = TRUE)) {
    repo <- "Dustyn-T-Lewis/enrichVolcano"
    cli::cli_abort(
      c("The {.pkg enrichVolcano} package (>= 0.3.0) is required.",
        i = paste0("Install with remotes::install_github('", repo, "').")
      ),
      class = "enrichVolcanoApp_dep_missing"
    )
  }
  app_dir <- system.file("shiny", package = "enrichVolcanoApp")
  if (!nzchar(app_dir)) {
    cli::cli_abort("Could not locate the bundled Shiny app.",
      class = "enrichVolcanoApp_app_missing"
    )
  }
  shiny::runApp(app_dir, ...)
}
