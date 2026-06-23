test_that("the bundled Shiny app file parses", {
  app <- system.file("shiny", "app.R", package = "enrichVolcanoApp")
  expect_true(nzchar(app))
  expect_no_error(parse(app))
})

test_that("ev_app aborts cleanly when shiny is unavailable", {
  skip_if(requireNamespace("shiny", quietly = TRUE))
  expect_error(ev_app(), class = "enrichVolcanoApp_shiny_missing")
})
