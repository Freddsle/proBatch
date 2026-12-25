test_that("check_sample_consistency", {
    data(example_proteome, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    df_test <- check_sample_consistency(
        sample_annotation = example_sample_annotation,
        df_long = example_proteome,
        sample_id_col = "FullRunName",
        batch_col = NULL,
        order_col = NULL,
        facet_col = NULL
    )

    expect_equal(
        ncol(df_test),
        ncol(example_sample_annotation) + ncol(example_proteome) - 1
    )
    expect_equal(nrow(df_test), nrow(example_proteome))

    expect_warning(check_sample_consistency(
        sample_annotation = NULL,
        df_long = example_proteome,
        sample_id_col = "FullRunName",
        batch_col = NULL,
        order_col = NULL,
        facet_col = NULL
    ))

    falsified_annotation <- example_sample_annotation
    colnames(falsified_annotation)[
        colnames(falsified_annotation) == "FullRunName"
    ] <- "FalseRunName"
    expect_error(check_sample_consistency(
        sample_annotation = falsified_annotation,
        df_long = example_proteome,
        sample_id_col = "FullRunName",
        batch_col = NULL,
        order_col = NULL,
        facet_col = NULL
    ))

    duplicate_annotation <- example_sample_annotation
    duplicate_annotation$FullRunName[2] <-
        duplicate_annotation$FullRunName[1]
    expect_error(
        check_sample_consistency(
            sample_annotation = duplicate_annotation,
            df_long = example_proteome,
            sample_id_col = "FullRunName",
            batch_col = NULL,
            order_col = NULL,
            facet_col = NULL
        ),
        "duplicate identifiers"
    )
})

test_that("define_sample_order", {
    data(example_proteome, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")
    order_col <- "order"
    sample_order <- define_sample_order(
        order_col = order_col,
        sample_annotation = example_sample_annotation,
        facet_col = NULL,
        batch_col = "MS_batch",
        df_long = example_proteome,
        sample_id_col = "FullRunName",
        color_by_batch = TRUE
    )
    new_order_col <- sample_order$order_col
    df_long <- sample_order$df_long

    expect_type(df_long[[new_order_col]], "double")

    order_col <- NULL
    pb_test_expect_warnings(
        sample_order <- define_sample_order(
            order_col = order_col,
            sample_annotation = example_sample_annotation,
            facet_col = NULL,
            batch_col = "MS_batch",
            df_long = example_proteome,
            sample_id_col = "FullRunName",
            color_by_batch = TRUE
        ),
        c("Order column is NULL", "ordering the samples by batch"),
        fixed = TRUE
    )
    new_order_col <- sample_order$order_col
    df_long <- sample_order$df_long

    expect_s3_class(df_long[[new_order_col]], "factor")
})

test_that("adjust_units converts to inches", {
    inches <- list(unit = "in", width = 1, height = 2)
    expect_equal(adjust_units("mm", width = 25.4, height = 50.8), inches)
    expect_equal(adjust_units("cm", width = 2.54, height = 5.08), inches)
    expect_equal(adjust_units("in", width = 1, height = 2), inches)
})

test_that("long-matrix preparation forwards canonical missing policy", {
    long <- data.frame(
        Feature = rep(c("f1", "f2"), times = 2),
        FullRunName = rep(c("s1", "s2"), each = 2),
        Intensity = c(1, 2, NA_real_, 4),
        stringsAsFactors = FALSE
    )
    annotation <- data.frame(
        FullRunName = c("s1", "s2"),
        row.names = c("s1", "s2"),
        stringsAsFactors = FALSE
    )

    qualified <- long
    qualified$Intensity[3] <- 3
    qualified$quality <- c("ok", "ok", "masked", "ok")
    filled_mask <- suppressMessages(proBatch:::.pb_prepare_long_matrix(
        df_long = qualified,
        sample_annotation = annotation,
        sample_id_col = "FullRunName",
        feature_id_col = "Feature",
        measure_col = "Intensity",
        fill_the_missing = "fill",
        fill_value = 0,
        warning_message = "missing values",
        qual_col = "quality",
        qual_value = "masked"
    ))
    expect_false(anyNA(filled_mask$data_matrix))
    expect_identical(unname(filled_mask$data_matrix["f1", "s2"]), 0)
    expect_identical(
        filled_mask$df_long$Intensity[
            filled_mask$df_long$Feature == "f1" &
                filled_mask$df_long$FullRunName == "s2"
        ],
        3
    )

    kept <- suppressMessages(proBatch:::.pb_prepare_long_matrix(
        df_long = qualified,
        sample_annotation = annotation,
        sample_id_col = "FullRunName",
        feature_id_col = "Feature",
        measure_col = "Intensity",
        fill_the_missing = "keep",
        warning_message = "missing values",
        qual_col = "quality",
        qual_value = "masked"
    ))

    expect_identical(kept$df_long$Intensity, qualified$Intensity)
    expect_true(anyNA(kept$data_matrix))
})

test_that("check_sample_consistency reports IDs unique to each input", {
    annotation <- data.frame(
        sample = c("shared", "ann-b", "ann-a"),
        stringsAsFactors = FALSE
    )
    df_long <- data.frame(
        sample = c("shared", "df-b", "df-a"),
        value = seq_len(3),
        stringsAsFactors = FALSE
    )

    result <- pb_test_expect_warnings(
        check_sample_consistency(
            sample_annotation = annotation,
            sample_id_col = "sample",
            df_long = df_long,
            merge = FALSE
        ),
        paste0(
            "Mismatch between sample_annotation and df_long samples; ",
            "will merge on intersecting IDs only. ",
            "2 sample(s) only in sample_annotation: ann-b, ann-a; ",
            "2 sample(s) only in df_long: df-b, df-a."
        ),
        fixed = TRUE
    )

    expect_identical(result, df_long)
})
