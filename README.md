# enrichVolcanoApp

The optional Shiny GUI for [`enrichVolcano`](https://github.com/Dustyn-T-Lewis/enrichVolcano).

`enrichVolcano` v0.3.0 is plotting-only — bring your own tidy
differential-abundance (DA) table and your own tidy enrichment table.
This package is the point-and-click version of that: upload two CSVs,
map the columns, draw the volcano-in-ring composite, download the figure.

## Install

```r
# install.packages("remotes")
remotes::install_github("Dustyn-T-Lewis/enrichVolcano")     # >= 0.3.0
remotes::install_github("Dustyn-T-Lewis/enrichVolcanoApp")
```

## Launch

```r
enrichVolcanoApp::ev_app()
```

The app opens in your browser. By default it loads the bundled YvO
example from the installed `enrichVolcano`; uncheck "Load YvO example"
to upload your own CSVs.

## What it does

- Reads a DA CSV and an enrichment CSV (or the YvO example) and offers
  every column-naming argument from `volcano_ring()` in the sidebar.
- Slices to a single contrast and renders `volcano_ring()` live.
- Lets you swap palette (`default` / `viridis` / `okabe`), arc-thickness
  encoding (`neg_log_padj` / `size`), label mode, and the p-threshold.
- Downloads PDF and PNG at the right size for journal figures.

## What it does not do

It does not compute enrichment. Run that upstream with `fgsea`,
`clusterProfiler`, `enrichR`, or whatever fits your study, then load the
result here. See `vignette("input-contract", package = "enrichVolcano")`
for the supported column conventions and a limma / DESeq2 / edgeR / DEP
cross-walk.

## License

MIT.
