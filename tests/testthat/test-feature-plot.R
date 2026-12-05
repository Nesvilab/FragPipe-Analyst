# Selecting rows in the DE results table must give IDs that plot_feature()
# can find in the data, for every data type. A mismatch shows up in the app as
# "An error has occurred" in the Feature Plot tab (e.g. TMT site, where the
# Protein ID column was used instead of Index).

for (dt in all_data_types) {
  exp <- dt[1]
  level <- dt[2]

  test_that(paste(exp, level, "- results table selection maps to data rows"), {
    built <- build_dep(exp, level)
    results <- get_results_proteins_customized(built$dep)
    id_col <- feature_id_column(built$dep)

    expect_true(id_col %in% colnames(results))
    expect_true(all(results[[id_col]] %in% rownames(built$se)))

    selected <- get_selected_features(built$dep, results, c(1, 3))
    expect_length(selected, 2)
    expect_true(all(selected %in% rownames(built$se)))
  })

  test_that(paste(exp, level, "- feature plot renders for selected rows"), {
    built <- build_dep(exp, level)
    results <- get_results_proteins_customized(built$dep)
    selected <- get_selected_features(built$dep, results, c(1, 3))

    for (type in c("boxplot", "violin")) {
      for (show_gene in c(FALSE, TRUE)) {
        label <- paste0("type=", type, ", show_gene=", show_gene)
        p <- suppressMessages(suppressWarnings(
          plot_feature(built$se, selected, type, id = "label", show_gene = show_gene)))
        expect_s3_class(p, "plotly")
        # plotly is lazy: build it to surface errors that only appear when drawn
        built_plot <- suppressMessages(suppressWarnings(plotly::plotly_build(p)))
        x <- unlist(lapply(built_plot$x$data, `[[`, "x"))
        expect_length(unique(x), 2)
        expect_false(any(grepl("^NA_|^NA$", x)), info = label)
      }
    }
  })
}
