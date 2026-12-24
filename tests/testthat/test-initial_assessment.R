test_that("sample_mean_plots", {
    pb_test_load_example_data()

    matrix <- example_proteome_matrix[1:20, ]
    pb_test_expect_warnings(
        meanplot <- plot_sample_mean(
            matrix,
            example_sample_annotation,
            order_col = "order",
            batch_col = "MS_batch",
            color_by_batch = TRUE
        ),
        c(
            "inferring order-related batch borders for a plot;",
            "color_scheme will be inferred automatically"
        ),
        fixed = TRUE
    )

    expect_equal(meanplot$labels$colour, "MS_batch")
    expect_equal(meanplot$labels$x, "order")
    expect_equal(meanplot$labels$y, "Mean_Intensity")
})


test_that("boxplot_plots", {
    data(example_proteome, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    proteome <- example_proteome[1:20, ]
    pb_test_expect_warnings(
        boxplot <- plot_boxplot(
            proteome,
            example_sample_annotation,
            batch_col = "MS_batch"
        ),
        c(
            "color_scheme will be inferred automatically",
            "Mismatch between sample_annotation and df_long sample"
        ),
        fixed = TRUE
    )

    expect_equal(boxplot$labels$fill, "MS_batch")
    expect_equal(rlang::as_name(boxplot$mapping$group), "order")
    expect_equal(rlang::as_name(boxplot$mapping$x), "order")
    expect_equal(rlang::as_name(boxplot$mapping$y), "Intensity")

    expect_equal(boxplot$plot_env$color_by_batch, TRUE)
    expect_equal(boxplot$plot_env$facet_col, NULL)
})


test_that("mean plot adds vertical lines and y limits", {
    matrix <- matrix(1:9, nrow = 3)
    colnames(matrix) <- paste0("S", 1:3)
    sample_annotation <- data.frame(
        FullRunName = paste0("S", 1:3),
        MS_batch = factor(c("A", "B", "B")),
        order = 1:3
    )

    expect_warning(
        meanplot <- plot_sample_mean(
            matrix,
            sample_annotation,
            order_col = "order",
            batch_col = "MS_batch",
            vline_color = "blue",
            ylimits = c(0, 10)
        )
    )

    expect_true(any(vapply(
        meanplot$layers,
        function(x) inherits(x$geom, "GeomVline"),
        logical(1)
    )))
    expect_equal(meanplot$coordinates$limits$y, c(0, 10))
})


test_that("axis rotation when order is character", {
    matrix <- matrix(1:9, nrow = 3)
    colnames(matrix) <- paste0("S", 1:3)
    sample_annotation <- data.frame(
        FullRunName = paste0("S", 1:3),
        MS_batch = factor(c("A", "A", "B")),
        order = 1:3
    )

    expect_warning(
        meanplot <- plot_sample_mean(
            matrix,
            sample_annotation,
            order_col = "FullRunName",
            batch_col = "MS_batch"
        )
    )

    expect_equal(meanplot$theme$axis.text.x$angle, 90)
})


test_that("boxplot without outliers", {
    sample_annotation <- data.frame(
        FullRunName = paste0("S", 1:4),
        MS_batch = factor(c("A", "A", "B", "B")),
        order = 1:4
    )
    df_long <- data.frame(
        FullRunName = sample_annotation$FullRunName,
        Intensity = 1:4,
        peptide_group_label = paste0("p", 1:4)
    )
    df_long <- merge(df_long, sample_annotation, by = "FullRunName")

    color_scheme <- sample_annotation_to_colors(
        sample_annotation,
        factor_columns = c("MS_batch"),
        numeric_columns = c("order")
    )
    expect_warning(
        boxplot <- plot_boxplot(
            df_long,
            sample_annotation,
            order_col = "order",
            batch_col = "MS_batch",
            outliers = FALSE,
            color_scheme = color_scheme
        ),
        "outliers will be removed"
    )

    expect_true(
        is.null(boxplot$layers[[1]]$geom_params$outlier.shape) ||
            is.na(boxplot$layers[[1]]$geom_params$outlier.shape)
    )
})


test_that("plot_sample_mean with ProBatchFeatures", {
    pb_test_load_example_data()

    pbf <- ProBatchFeatures(
        data_matrix = log2(example_proteome_matrix + 1),
        sample_annotation = example_sample_annotation,
        sample_id_col = "FullRunName",
        name = "raw"
    )
    expect_warning(
        meanplot <- plot_sample_mean(
            pbf,
            sample_id_col = "FullRunName",
            batch_col = "MS_batch",
            pbf_name = "feature::raw"
        ),
        "inferring order-related batch borders for a plot"
    )
    expect_equal(meanplot$labels$x, "order")
    expect_equal(meanplot$labels$y, "Mean_Intensity")
    expect_equal(meanplot$labels$title, "feature, raw")
    expect_equal(meanplot$plot_env$color_by_batch, FALSE)
    expect_equal(meanplot$plot_env$facet_col, NULL)
})

test_that("plot_boxplot ProBatchFeatures arranges assays and preserves subset order", {
    skip_if_not_installed("gridExtra")

    pbf <- pb_test_make_pbf(n_rows = 30, n_cols = 5, add_log2 = TRUE)

    res <- suppressWarnings(plot_boxplot(
        pbf,
        sample_id_col = "FullRunName",
        return_gridExtra = TRUE
    ))

    expect_type(res, "list")
    expect_equal(length(res$plots), length(names(pbf)))
    expect_true(all(vapply(res$plots, inherits, logical(1), "ggplot")))
    expect_equal(
        vapply(
            res$plots,
            function(x) x$labels$title,
            character(1),
            USE.NAMES = FALSE
        ),
        c("feature, raw", "feature, log2-raw")
    )

    subset_assays <- names(pbf)[2:1]
    res_subset <- suppressWarnings(plot_boxplot(
        pbf,
        pbf_name = subset_assays,
        sample_id_col = "FullRunName",
        return_gridExtra = TRUE
    ))

    expect_type(res_subset, "list")
    expect_equal(names(res_subset$plots), subset_assays)
    expect_true(all(vapply(res_subset$plots, inherits, logical(1), "ggplot")))
    expect_equal(
        vapply(
            res_subset$plots,
            function(x) x$labels$title,
            character(1),
            USE.NAMES = FALSE
        ),
        c("feature, log2-raw", "feature, raw")
    )
})

test_that("plot_boxplot ProBatchFeatures returns ggplot for single assay", {
    pbf <- pb_test_make_pbf(n_rows = 30, n_cols = 5, add_log2 = FALSE)

    res <- suppressWarnings(plot_boxplot(
        pbf,
        pbf_name = names(pbf)[1],
        sample_id_col = "FullRunName"
    ))

    expect_s3_class(res, "ggplot")
})

expect_blank_x_axis <- function(gg) {
    expect_true(inherits(gg$theme$axis.text.x, "element_blank"))
    expect_true(inherits(gg$theme$axis.ticks.x, "element_blank"))
}

test_that("label_samples = FALSE hides x-axis labels of matrix and long plots", {
    data_matrix <- matrix(1:9, nrow = 3)
    colnames(data_matrix) <- paste0("S", 1:3)
    sample_annotation <- data.frame(
        FullRunName = paste0("S", 1:3),
        MS_batch = factor(c("A", "A", "B")),
        order = 1:3
    )
    df_long <- data.frame(
        FullRunName = rep(sample_annotation$FullRunName, each = 2),
        Intensity = seq_len(6),
        peptide_group_label = rep(c("p1", "p2"), times = 3)
    )
    plot_mean <- function(...) {
        suppressWarnings(plot_sample_mean(
            data_matrix,
            sample_annotation,
            order_col = "FullRunName",
            batch_col = "MS_batch",
            ...
        ))
    }
    plot_box <- function(...) {
        suppressWarnings(plot_boxplot(
            df_long,
            sample_annotation,
            order_col = "FullRunName",
            batch_col = "MS_batch",
            ...
        ))
    }

    for (plot_fun in list(plot_mean, plot_box)) {
        labelled <- plot_fun()
        unlabelled <- plot_fun(label_samples = FALSE)

        expect_equal(labelled$theme$axis.text.x$angle, 90)
        expect_false(inherits(labelled$theme$axis.ticks.x, "element_blank"))
        expect_blank_x_axis(unlabelled)
        expect_identical(unlabelled$labels$x, labelled$labels$x)
    }

    for (invalid in list(NA, "no", c(TRUE, FALSE), 1)) {
        expect_error(
            plot_sample_mean(
                data_matrix,
                sample_annotation,
                label_samples = invalid
            ),
            "`label_samples` must be TRUE or FALSE.",
            fixed = TRUE
        )
        expect_error(
            plot_boxplot(df_long, sample_annotation, label_samples = invalid),
            "`label_samples` must be TRUE or FALSE.",
            fixed = TRUE
        )
    }
})

test_that("ProBatchFeatures plots apply label_samples to every assay", {
    skip_if_not_installed("gridExtra")

    pbf <- pb_test_make_pbf(n_rows = 30, n_cols = 5, add_log2 = TRUE)

    unlabelled <- suppressWarnings(plot_boxplot(
        pbf,
        sample_id_col = "FullRunName",
        return_gridExtra = TRUE,
        label_samples = FALSE
    ))
    expect_named(unlabelled$plots, names(pbf))
    for (plot in unlabelled$plots) {
        expect_blank_x_axis(plot)
    }

    labelled <- suppressWarnings(plot_boxplot(
        pbf,
        sample_id_col = "FullRunName",
        return_gridExtra = TRUE
    ))
    for (plot in labelled$plots) {
        expect_false(inherits(plot$theme$axis.text.x, "element_blank"))
    }

    single <- suppressWarnings(plot_boxplot(
        pbf,
        pbf_name = names(pbf)[1],
        sample_id_col = "FullRunName",
        label_samples = FALSE
    ))
    expect_s3_class(single, "ggplot")
    expect_blank_x_axis(single)

    meanplot <- suppressWarnings(plot_sample_mean(
        pbf,
        pbf_name = "feature::raw",
        sample_id_col = "FullRunName",
        batch_col = "MS_batch",
        label_samples = FALSE
    ))
    expect_blank_x_axis(meanplot)

    expect_error(
        plot_boxplot(pbf, sample_id_col = "FullRunName", label_samples = NA),
        "`label_samples` must be TRUE or FALSE.",
        fixed = TRUE
    )
    expect_error(
        plot_sample_mean(pbf, label_samples = "no"),
        "`label_samples` must be TRUE or FALSE.",
        fixed = TRUE
    )
})
