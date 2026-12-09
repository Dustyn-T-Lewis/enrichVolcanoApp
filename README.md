# enrichVolcanoApp

A Shiny front end for
[`enrichVolcano`](https://github.com/Dustyn-T-Lewis/enrichVolcano): upload two
tables, look at three plots, download the one you want.

## Install

```r
# install.packages("remotes")
remotes::install_github("Dustyn-T-Lewis/enrichVolcano@v3.0.0")
remotes::install_github("Dustyn-T-Lewis/enrichVolcanoApp")
```

The app needs enrichVolcano 3.0.0 or later.

## Launch

```r
enrichVolcanoApp::ev_app()
```

It opens in your browser on the YvO example. Untick "Load the YvO example" to
upload your own tables.

## What it takes

| Table | Read as it is from |
|---|---|
| Differential abundance CSV | limma, limpa, proteoDA, MSstats |
| Enrichment CSV | fgsea, fry, mroast, clusterProfiler `GSEA()` |

Each table needs a `contrast` column. For any other layout, open "My columns
have other names" and type them in; an enrichment table then needs at least a
term, a score and an adjusted P value.

## What it draws

| Tab | Plot | Needs |
|---|---|---|
| Ring | `plot_volcano_ring()`: one contrast's proteins inside its enriched terms | one contrast in both tables |
| Scatter | `plot_scatter()`: two contrasts' term scores against each other | two contrasts |
| Dot matrix | `plot_dot_matrix()`: terms by contrasts | one contrast or more |

"Download this plot" saves the open tab as a PDF with embedded fonts.

## What it does not do

It does not compute enrichment. Run `enrichVolcano::run_enrichment()` or your
own tool first, then load the result here. `vignette("enrichVolcano", package =
"enrichVolcano")` covers both.

## License

MIT.
