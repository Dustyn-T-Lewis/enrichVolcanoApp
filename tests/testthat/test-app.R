app <- new.env()
source(system.file("shiny", "app.R", package = "enrichVolcanoApp"), local = app)

write_csv <- function(tbl) {
  path <- withr::local_tempfile(fileext = ".csv", .local_envir = parent.frame())
  utils::write.csv(tbl, path, row.names = FALSE)
  path
}

toy_da <- function() {
  withr::local_seed(1)
  genes <- paste0("G", 1:60)
  one <- function(contrast) {
    p <- stats::runif(60)
    data.frame(
      protein = paste0("P", 1:60), gene = genes, contrast = contrast,
      logFC = stats::rnorm(60), t = stats::rnorm(60), P.Value = p, adj.P.Val = stats::p.adjust(p, "BH")
    )
  }
  rbind(one("A"), one("B"))
}

toy_fgsea <- function() {
  one <- function(contrast, nes) {
    data.frame(
      pathway = paste0("SET_", 1:6), pval = 0.001, padj = 0.01, ES = nes / 3, NES = nes, size = 20,
      leadingEdge = "G1;G2;G3", contrast = contrast
    )
  }
  rbind(one("A", c(2, 1.8, -2, -1.7, 1.5, -1.6)), one("B", c(1.9, -1.8, -2.1, 1.7, 1.6, -1.5)))
}

test_that("the example loads as package objects with contrasts in common", {
  inputs <- app$example_inputs()
  expect_s3_class(inputs$enrichment, "enrichVolcano::enrichment")
  expect_gt(nrow(inputs$da), 0)
  expect_true(all(c("Aging", "Training_Young") %in% app$shared_contrasts(inputs)))
})

test_that("uploaded tables are read, with or without named columns", {
  inputs <- app$uploaded_inputs(write_csv(toy_da()), write_csv(toy_fgsea()))
  expect_setequal(app$shared_contrasts(inputs), c("A", "B"))

  renamed <- toy_da()
  names(renamed)[names(renamed) == "logFC"] <- "effect"
  inputs <- app$uploaded_inputs(write_csv(renamed), write_csv(toy_fgsea()), da_columns = list(logfc = "effect"))
  expect_equal(inputs$da$logFC, toy_da()$logFC)

  own <- data.frame(set = paste0("S", 1:3), effect = c(2, -1, 1.5), q = 0.01, contrast = "A")
  inputs <- app$uploaded_inputs(
    write_csv(toy_da()), write_csv(own),
    enrichment_columns = list(term = "set", score = "effect", padj = "q")
  )
  expect_identical(inputs$enrichment@results$term, own$set)
  expect_equal(inputs$enrichment@results$score, own$effect)
})

test_that("blank column boxes are dropped and gene lists are split", {
  expect_identical(app$named_columns(gene = " ", logfc = " effect "), list(logfc = "effect"))
  expect_identical(app$split_genes("MYH7, TTN;ACTA1  DES"), c("MYH7", "TTN", "ACTA1", "DES"))
  expect_null(app$split_genes("  "))
})

test_that("a package error becomes a message and other errors pass through", {
  expect_error(app$or_message(enrichVolcano::as_da(data.frame(x = 1))), class = "shiny.silent.error")
  expect_error(app$or_message(stop("boom")), "boom")
  expect_identical(app$or_message(1), 1)
})

test_that("the example draws all three plots", {
  shiny::testServer(app$server, {
    session$setInputs(
      use_example = TRUE, palette = "default", term_threshold = 0.05,
      contrast = "Aging", ring_terms = 6, p_threshold = 0.05, label_genes = "",
      x = "Aging", y = "Training_Young", comparison = "concordance", scatter_labels = 5,
      matrix_contrasts = c("Aging", "Training_Young"), matrix_terms = 3, leading_edge = TRUE, counts = TRUE,
      tab = "Ring"
    )
    expect_s3_class(ring(), "ggplot")
    expect_s3_class(scatter(), "ggplot")
    expect_s3_class(dot_matrix(), "patchwork")
    expect_named(current(), "Ring")
    session$setInputs(tab = "Dot matrix")
    expect_named(current(), "Dot matrix")
    session$setInputs(tab = "Inputs")
    expect_error(current(), class = "shiny.silent.error")
    session$setInputs(y = "Aging")
    expect_error(scatter(), "two different contrasts")
  })
})

test_that("uploads draw, and a table the package cannot read gives a message", {
  da <- write_csv(toy_da())
  fgsea <- write_csv(toy_fgsea())
  bad <- write_csv(data.frame(x = 1:3))
  shiny::testServer(app$server, {
    session$setInputs(
      use_example = FALSE, da_file = list(datapath = da), enrichment_file = list(datapath = fgsea),
      gene = "", logfc = "", p = "", padj = "", term = "", score = "", term_padj = "", size = "",
      palette = "okabe", term_threshold = 0.05, contrast = "A", ring_terms = 6, p_threshold = 0.05,
      label_genes = "G1, G2"
    )
    expect_s3_class(ring(), "ggplot")
    session$setInputs(da_file = list(datapath = bad))
    expect_error(ring(), class = "shiny.silent.error")
  })
})

test_that("ev_app aborts cleanly when shiny is unavailable", {
  skip_if(requireNamespace("shiny", quietly = TRUE))
  expect_error(ev_app(), class = "enrichVolcanoApp_shiny_missing")
})
