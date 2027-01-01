test_that("center_feature_batch_medians", {
    data(example_proteome, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    rows <- which(
        example_proteome$peptide_group_label == "10062_NVGVSFYADKPEVTQEQK_3"
    )

    proteome <- example_proteome[rows, ]
    median_proteome <- center_feature_batch(
        proteome,
        example_sample_annotation,
        no_fit_imputed = FALSE,
        stat = "median",
        format = "long"
    )

    n_batch <- length(unique(median_proteome$MS_batch))
    expect_equal(length(unique(median_proteome$diff_medians)), n_batch)
    expect_equal(length(unique(median_proteome$median_batch)), n_batch)

    # each batch column must be in the data or in the annotation
    expect_error(
        center_feature_batch(
            proteome,
            example_sample_annotation,
            batch_col = c("MS_batch", "digestion_bach"),
            no_fit_imputed = FALSE,
            format = "long"
        ),
        "Batch column 'digestion_bach' was not found",
        fixed = TRUE
    )
    expect_error(
        center_feature_batch(
            proteome,
            example_sample_annotation,
            feature_id_col = "peptide_grup_label",
            no_fit_imputed = FALSE,
            format = "long"
        ),
        "Feature ID column 'peptide_grup_label' was not found",
        fixed = TRUE
    )
    proteome$MS_batch <- median_proteome$MS_batch
    expect_warning(
        without_annotation <- center_feature_batch(
            proteome,
            sample_annotation = NULL,
            no_fit_imputed = FALSE,
            format = "long"
        ),
        "Sample annotation is not provided",
        fixed = TRUE
    )
    expect_equal(without_annotation$Intensity, median_proteome$Intensity)
})

test_that("centering leaves flagged values out of the batch medians", {
    long <- data.frame(
        peptide_group_label = "f1",
        FullRunName = paste0("s", 1:6),
        Intensity = c(1, 3, 100, 5, 7, 9),
        m_score = c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE)
    )
    annotation <- data.frame(
        FullRunName = long$FullRunName,
        MS_batch = rep(c("b1", "b2"), each = 3)
    )

    centered <- center_feature_batch(
        long,
        annotation,
        format = "long",
        qual_col = "m_score",
        qual_value = TRUE
    )
    combined <- correct_batch_effects(
        long,
        annotation,
        format = "long",
        discrete_func = "MedianCentering",
        qual_col = "m_score",
        qual_value = TRUE,
        fill_the_missing = "keep"
    )

    # medians without the flagged value: 2 and 7 per batch, 5 overall
    expect_equal(centered$Intensity, c(4, 6, 103, 3, 5, 7))
    expect_equal(centered$preBatchCorr_Intensity, long$Intensity)
    expect_equal(combined$Intensity, centered$Intensity)
})

test_that("center_feature_batch validates wide inputs by sample identity", {
    data_matrix <- matrix(
        c(1, 3, NA, 4),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )
    annotation <- data.frame(
        FullRunName = c("s1", "s2", "unused"),
        MS_batch = c("b1", "b2", "b3"),
        stringsAsFactors = FALSE
    )

    expect_warning(
        centered <- center_feature_batch(
            data_matrix,
            annotation,
            format = "wide",
            stat = "means",
            no_fit_imputed = FALSE
        ),
        "will merge on intersecting IDs only",
        fixed = TRUE
    )

    # NA, not NaN, because f1 has no value in batch b2
    expect_identical(
        centered,
        matrix(c(1, 3.5, NA, 3.5), 2, dimnames = dimnames(data_matrix))
    )

    expect_error(
        center_feature_batch(
            as.data.frame(data_matrix),
            annotation,
            format = "wide",
            no_fit_imputed = FALSE
        ),
        "format='wide' requires a numeric matrix",
        fixed = TRUE
    )
    expect_error(
        center_feature_batch(
            matrix(
                as.character(data_matrix),
                nrow = nrow(data_matrix),
                dimnames = dimnames(data_matrix)
            ),
            annotation,
            format = "wide",
            no_fit_imputed = FALSE
        ),
        "format='wide' requires a numeric matrix",
        fixed = TRUE
    )
    expect_error(
        center_feature_batch(
            data_matrix,
            sample_annotation = NULL,
            format = "wide",
            no_fit_imputed = FALSE
        ),
        "requires `sample_annotation` and column names",
        fixed = TRUE
    )
    expect_error(
        center_feature_batch(
            unname(data_matrix),
            annotation,
            format = "wide",
            no_fit_imputed = FALSE
        ),
        "requires `sample_annotation` and column names",
        fixed = TRUE
    )
    expect_error(
        center_feature_batch(
            data_matrix,
            annotation[annotation$FullRunName != "s2", , drop = FALSE],
            format = "wide",
            no_fit_imputed = FALSE
        ),
        "Not all matrix column names found in sample_annotation[[sample_id_col]].",
        fixed = TRUE
    )
    expect_error(
        center_feature_batch(
            data_matrix,
            annotation[1:2, ],
            batch_col = "MS_bach",
            format = "wide",
            no_fit_imputed = FALSE
        ),
        "Batch column 'MS_bach' was not found",
        fixed = TRUE
    )
})

test_that("adjust_batch_trend", {
    data(example_proteome, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    short_df <- example_proteome[
        example_proteome[["peptide_group_label"]] %in%
            c("10062_NVGVSFYADKPEVTQEQK_3", "101233_QGFNVVVESGAGEASK_2"),
    ]

    adjusted <- adjust_batch_trend_df(
        short_df,
        example_sample_annotation,
        span = 0.7,
        abs_threshold = 5,
        pct_threshold = 0.20,
        keep_all = "all",
        no_fit_imputed = FALSE
    )

    n_batch <- length(unique(example_sample_annotation$MS_batch))

    expect_equal(
        adjusted[["peptide_group_label"]][1],
        "10062_NVGVSFYADKPEVTQEQK_3"
    )
    expect_equal(length(unique(adjusted$MS_batch)), n_batch)
    expect_equal(adjusted$fit[[1]], 1830358, tolerance = 1, ignore_attr = TRUE)
    expect_false("diff.na" %in% names(adjusted))

    expect_error(
        adjust_batch_trend_df(
            short_df,
            example_sample_annotation,
            batch_col = "MS_bach",
            no_fit_imputed = FALSE
        ),
        "Batch column 'MS_bach' was not found",
        fixed = TRUE
    )
    expect_error(
        adjust_batch_trend_df(
            short_df,
            example_sample_annotation,
            feature_id_col = "peptide_grup_label",
            no_fit_imputed = FALSE
        ),
        "Feature ID column 'peptide_grup_label' was not found",
        fixed = TRUE
    )

    # Features with the same observed runs are fitted together, whatever the
    # order and the groups of their rows. A row with NA ends a series of
    # measurements, an absent row does not.
    long <- expand.grid(order = 1:12, peptide_group_label = 1:26)
    long$FullRunName <- letters[long$order]
    long$MS_batch <- "b1"
    long$Intensity <- 20 + sin(seq_len(nrow(long))^2)
    long <- long[order(long$Intensity), ]
    long$Intensity[long$order == 5] <- NA
    long <- long[!is.na(long$Intensity) | long$peptide_group_label <= 13, ]
    adjust <- function(df_long) {
        adjust_batch_trend_df(df_long, no_fit_imputed = FALSE, span = 1)
    }
    pb_test_expect_warnings(
        together <- adjust(dplyr::group_by(long, peptide_group_label)),
        c("annotation is not provided", "enough points to fit")
    )
    expect_warning(
        alone <- adjust(long[long$peptide_group_label == 26, ]),
        "annotation is not provided"
    )
    expect_equal(together[together$peptide_group_label == 26, ], alone)
    expect_identical(
        unname(is.na(together$fit)),
        together$peptide_group_label <= 13
    )
})

test_that("correct_with_ComBat matches sva for long data", {
    data(example_proteome, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    short_df <- example_proteome[
        example_proteome[["peptide_group_label"]] %in%
            c("10062_NVGVSFYADKPEVTQEQK_3", "10063_NVGVSFYADKPEVTQEQKK_3"),
    ]
    combat_df <- correct_with_ComBat(
        short_df,
        example_sample_annotation,
        format = "long",
        fill_the_missing = "error"
    )

    # Example: using ComBat directly
    feature_ids <- sort(unique(short_df$peptide_group_label))
    sample_ids <- sort(unique(short_df$FullRunName))
    example_matrix <- matrix(
        NA_real_,
        nrow = length(feature_ids),
        ncol = length(sample_ids),
        dimnames = list(feature_ids, sample_ids)
    )
    matrix_indices <- cbind(
        match(short_df$peptide_group_label, feature_ids),
        match(short_df$FullRunName, sample_ids)
    )
    example_matrix[matrix_indices] <- short_df$Intensity
    annotation_indices <- match(
        colnames(example_matrix),
        example_sample_annotation$FullRunName
    )
    combat_example <- ComBat(
        dat = example_matrix,
        batch = as.factor(
            example_sample_annotation$MS_batch[annotation_indices]
        )
    )

    cells <- cbind(
        match(combat_df$peptide_group_label, feature_ids),
        match(combat_df$FullRunName, sample_ids)
    )
    expect_equal(combat_df$Intensity, unname(combat_example[cells]))
})

test_that("ComBat / removeBatchEffect tolerate unused batch factor levels", {
    engine_calls <- list()
    testthat::local_mocked_bindings(
        ComBat = function(dat, batch, mod, ...) {
            engine_calls$combat <<- list(batch = batch, design = mod)
            dat
        },
        removeBatchEffect = function(x, batch, design, ...) {
            engine_calls$remove_batch_effect <<- list(
                batch = batch,
                design = design
            )
            x
        },
        .package = "proBatch"
    )

    data_matrix <- matrix(
        seq_len(32),
        nrow = 4,
        dimnames = list(
            paste0("f", seq_len(4)),
            paste0("s", seq_len(8))
        )
    )
    annotation <- data.frame(
        FullRunName = colnames(data_matrix),
        MS_batch = factor(
            rep(c("b1", "b2"), each = 4),
            levels = c("ghost_batch", "b1", "b2")
        ),
        condition = factor(
            rep(c("A", "B"), times = 4),
            levels = c("ghost_condition", "A", "B")
        ),
        row.names = colnames(data_matrix)
    )

    combat_out <- correct_with_ComBat(
        data_matrix,
        annotation,
        format = "wide",
        covariates_cols = "condition",
        fill_the_missing = "error"
    )
    remove_batch_effect_out <- correct_with_removeBatchEffect(
        data_matrix,
        annotation,
        format = "wide",
        batch_col = "MS_batch",
        covariates_cols = "condition",
        fill_the_missing = "error"
    )

    expect_identical(dim(combat_out), dim(data_matrix))
    expect_identical(dim(remove_batch_effect_out), dim(data_matrix))
    for (engine_call in engine_calls) {
        expect_identical(levels(engine_call$batch), c("b1", "b2"))
        expect_false(any(grepl(
            "ghost",
            colnames(engine_call$design),
            fixed = TRUE
        )))
        expect_identical(qr(engine_call$design)$rank, ncol(engine_call$design))
    }
})

test_that("ComBat entry points forward supported engine arguments", {
    calls <- list()
    testthat::local_mocked_bindings(
        run_ComBat_core = function(...) {
            arguments <- list(...)
            calls[[length(calls) + 1L]] <<- arguments
            arguments$data_matrix
        },
        .package = "proBatch"
    )

    data_matrix <- matrix(
        seq_len(8),
        nrow = 2,
        dimnames = list(
            c("f1", "f2"),
            c("s1", "s2", "s3", "s4")
        )
    )
    annotation <- data.frame(
        FullRunName = colnames(data_matrix),
        MS_batch = c("b1", "b1", "b2", "b2"),
        row.names = colnames(data_matrix),
        stringsAsFactors = FALSE
    )
    long <- data.frame(
        Feature = rep(rownames(data_matrix), times = ncol(data_matrix)),
        FullRunName = rep(colnames(data_matrix), each = nrow(data_matrix)),
        Intensity = as.vector(data_matrix),
        stringsAsFactors = FALSE
    )

    direct_long <- correct_with_ComBat(
        long,
        annotation,
        feature_id_col = "Feature",
        format = "long",
        fill_the_missing = "error",
        mean.only = TRUE,
        ref.batch = "b1"
    )

    expect_s3_class(direct_long, "data.frame")
    expect_length(calls, 1L)
    for (arguments in calls) {
        expect_true(arguments$mean.only)
        expect_identical(arguments$ref.batch, "b1")
    }
})

test_that("batch annotation alignment preserves identifier and role classes", {
    for (identifiers in list(
        factor(c("1", "2"), levels = c("2", "1", "unused")),
        c(1L, 2L)
    )) {
        annotation <- data.frame(
            sample = identifiers,
            batch = factor(c("A", "B"), levels = c("B", "A", "unused")),
            acquired = as.Date(c("2024-01-01", "2024-01-02")),
            row.names = c("original_1", "original_2")
        )

        aligned <- expect_silent(proBatch:::.align_sample_annotation(
            annotation,
            sample_ids = c("2", "1"),
            sample_id_col = "sample"
        ))

        expect_identical(aligned, annotation[c(2L, 1L), , drop = FALSE])
    }
})

test_that("batch annotation alignment owns fallback and extra-row warnings", {
    annotation <- data.frame(
        sample = c("s1", " \t", "s2"),
        batch = c("A", "unused", "B"),
        row.names = c("s1", " \t", "s2")
    )
    required <- c("s2", "s1")
    expected <- annotation[c(3L, 1L), , drop = FALSE]

    aligned <- pb_test_expect_warnings(
        proBatch:::.align_sample_annotation(
            annotation,
            sample_ids = required,
            sample_id_col = "sample"
        ),
        "1 sample(s) only in sample_annotation",
        fixed = TRUE
    )
    expect_identical(aligned, expected)

    for (id_column in list(NULL, "absent")) {
        fallback <- expect_silent(proBatch:::.align_sample_annotation(
            annotation,
            sample_ids = required,
            sample_id_col = id_column
        ))
        expect_identical(fallback, expected)
    }
    expect_error(
        proBatch:::.align_sample_annotation(NULL, required),
        "sample_annotation must be provided"
    )
})

test_that("batch annotation alignment rejects invalid matches before subsetting", {
    annotation <- data.frame(
        sample = c("s1", "s2", "unused", "unused"),
        batch = c("A", "B", "C", "D")
    )
    expect_error(
        proBatch:::.align_sample_annotation(
            annotation,
            sample_ids = c("s2", "s1"),
            sample_id_col = "sample"
        ),
        "duplicate identifiers.*unused"
    )
    expect_error(
        proBatch:::.align_sample_annotation(
            annotation[1:2, , drop = FALSE],
            sample_ids = c("s1", "s1"),
            sample_id_col = "sample"
        ),
        "duplicate identifiers.*s1"
    )

    incomplete <- data.frame(batch = "A", row.names = "s1")
    expect_error(
        proBatch:::.align_sample_annotation(
            incomplete,
            sample_ids = c("s2", "s1")
        ),
        "missing.*s2"
    )
})

test_that("removeBatchEffect maps keep, drop, and fill missing outcomes", {
    engine_calls <- list()
    testthat::local_mocked_bindings(
        removeBatchEffect = function(x, batch, design, ...) {
            engine_calls[[length(engine_calls) + 1L]] <<- list(
                matrix = x,
                dots = list(...)
            )
            x
        },
        .package = "proBatch"
    )

    data_matrix <- matrix(
        c(1, 2, NA_real_, 4, 5, 6, 7, 8),
        nrow = 2,
        dimnames = list(
            c("f1", "f2"),
            c("s1", "s2", "s3", "s4")
        )
    )
    annotation <- data.frame(
        FullRunName = colnames(data_matrix),
        MS_batch = rep(c("b1", "b2"), each = 2),
        row.names = colnames(data_matrix),
        stringsAsFactors = FALSE
    )
    df_long <- data.frame(
        Feature = rep(rownames(data_matrix), times = ncol(data_matrix)),
        FullRunName = rep(colnames(data_matrix), each = nrow(data_matrix)),
        Intensity = as.vector(data_matrix),
        order = 1:8,
        stringsAsFactors = FALSE
    )

    expect_error(
        correct_with_removeBatchEffect(
            data_matrix,
            annotation,
            format = "wide"
        ),
        "cannot operate with missing values"
    )
    expect_error(
        correct_with_removeBatchEffect(
            df_long,
            annotation,
            feature_id_col = "Feature",
            format = "long"
        ),
        "cannot operate with missing values"
    )

    kept_wide <- expect_silent(correct_with_removeBatchEffect(
        data_matrix,
        annotation,
        format = "wide",
        fill_the_missing = "keep"
    ))
    kept_long <- expect_silent(correct_with_removeBatchEffect(
        df_long[8:1, ],
        annotation,
        feature_id_col = "Feature",
        format = "long",
        fill_the_missing = "keep"
    ))

    expect_identical(kept_wide, data_matrix)
    expect_equal(sum(is.na(kept_long$Intensity)), 1L)
    # rows by feature, then sample; other columns are kept
    expect_identical(kept_long$order, c(1L, 3L, 5L, 7L, 2L, 4L, 6L, 8L))

    dropped <- pb_test_expect_warnings(
        correct_with_removeBatchEffect(
            df_long,
            annotation,
            feature_id_col = "Feature",
            format = "long",
            fill_the_missing = "drop_features"
        ),
        "removed 1 rows and 0 columns",
        fixed = TRUE
    )

    expect_identical(unique(dropped$Feature), "f2")

    filled <- expect_silent(
        correct_with_removeBatchEffect(
            df_long,
            annotation,
            feature_id_col = "Feature",
            format = "long",
            fill_the_missing = "fill",
            fill_value = 0
        )
    )

    filled_value <- filled$Intensity[
        filled$Feature == "f1" & filled$FullRunName == "s2"
    ]
    expect_identical(filled_value, 0)
    expect_false(anyNA(filled$Intensity))
    expect_true(is.na(filled$preBatchCorr_Intensity[
        filled$Feature == "f1" & filled$FullRunName == "s2"
    ]))

    legacy_keep <- pb_test_expect_warnings(
        correct_with_removeBatchEffect(
            data_matrix,
            annotation,
            format = "wide",
            fill_the_missing = FALSE
        ),
        "deprecated.*keep"
    )
    expect_identical(legacy_keep, data_matrix)

    expect_length(engine_calls, 5L)
    for (call in engine_calls) {
        expect_false("fill_value" %in% names(call$dots))
    }
})

test_that("unified centering fills working values without rewriting provenance", {
    df_long <- data.frame(
        Feature = rep(c("f1", "f2"), times = 2),
        FullRunName = rep(c("s1", "s2"), each = 2),
        Intensity = c(1, 2, NA_real_, 4),
        stringsAsFactors = FALSE
    )
    annotation <- data.frame(
        FullRunName = c("s1", "s2"),
        MS_batch = c("b1", "b2"),
        stringsAsFactors = FALSE
    )

    for (method in c("MedianCentering", "MeanCentering")) {
        corrected <- expect_silent(correct_batch_effects(
            df_long,
            annotation,
            format = "long",
            discrete_func = method,
            feature_id_col = "Feature",
            fill_the_missing = "fill",
            fill_value = 0,
            no_fit_imputed = FALSE
        ))

        missing_row <- corrected$Feature == "f1" &
            corrected$FullRunName == "s2"
        expect_false(is.na(corrected$Intensity[missing_row]))
        expect_true(is.na(corrected$preBatchCorr_Intensity[missing_row]))

        corrected_keys <- paste(corrected$Feature, corrected$FullRunName)
        input_keys <- paste(df_long$Feature, df_long$FullRunName)
        expected_original <- df_long$Intensity[
            match(corrected_keys, input_keys)
        ]
        expect_equal(
            corrected$preBatchCorr_Intensity,
            expected_original
        )

        # NA, not NaN, because f1 has no value in batch b2
        kept <- correct_batch_effects(
            df_long,
            annotation,
            format = "long",
            discrete_func = method,
            feature_id_col = "Feature",
            fill_the_missing = "keep",
            no_fit_imputed = FALSE
        )
        expect_identical(kept$Intensity[missing_row], NA_real_)
    }
})

test_that("continuous correction provenance is policy independent", {
    testthat::local_mocked_bindings(
        adjust_batch_trend_df = function(df_long, measure_col, ...) {
            df_long[[paste0("preTrendFit_", measure_col)]] <-
                df_long[[measure_col]]
            df_long$fit <- 10
            df_long[[measure_col]] <- df_long[[measure_col]] + df_long$fit
            df_long
        },
        .package = "proBatch"
    )

    df_long <- data.frame(
        Feature = rep(c("f1", "f2"), times = 4),
        FullRunName = rep(paste0("s", 1:4), each = 2),
        Intensity = seq_len(8),
        stringsAsFactors = FALSE
    )
    annotation <- data.frame(
        FullRunName = paste0("s", 1:4),
        MS_batch = rep(c("b1", "b2"), each = 2),
        stringsAsFactors = FALSE
    )

    corrected <- lapply(c("error", "keep"), function(policy) {
        expect_silent(correct_batch_effects(
            df_long,
            annotation,
            format = "long",
            continuous_func = "mock_trend",
            discrete_func = "MedianCentering",
            feature_id_col = "Feature",
            fill_the_missing = policy,
            no_fit_imputed = FALSE
        ))
    })

    input_keys <- paste(df_long$Feature, df_long$FullRunName)
    for (result in corrected) {
        result_keys <- paste(result$Feature, result$FullRunName)
        expect_equal(
            result$preBatchCorr_Intensity,
            df_long$Intensity[match(result_keys, input_keys)]
        )
    }
})

test_that("ComBat applies canonical fill policy before engine dispatch", {
    engine_calls <- list()
    testthat::local_mocked_bindings(
        run_ComBat_core = function(...) {
            arguments <- list(...)
            engine_calls[[length(engine_calls) + 1L]] <<- arguments
            arguments$data_matrix
        },
        .package = "proBatch"
    )

    data_matrix <- matrix(
        c(1, 2, NA_real_, 4, 5, 6, 7, 8),
        nrow = 2,
        dimnames = list(
            c("f1", "f2"),
            c("s1", "s2", "s3", "s4")
        )
    )
    annotation <- data.frame(
        FullRunName = colnames(data_matrix),
        MS_batch = rep(c("b1", "b2"), each = 2),
        row.names = colnames(data_matrix),
        stringsAsFactors = FALSE
    )

    expect_error(
        correct_with_ComBat(
            data_matrix,
            annotation,
            format = "wide"
        ),
        "ComBat received missing values under fill_the_missing = \"error\"",
        fixed = TRUE
    )

    filled <- expect_silent(correct_with_ComBat(
        data_matrix,
        annotation,
        format = "wide",
        fill_the_missing = "fill",
        fill_value = 0
    ))

    expect_false(anyNA(filled))
    expect_identical(unname(filled[1, 2]), 0)
    expect_length(engine_calls, 1L)
    expect_false("fill_value" %in% names(engine_calls[[1L]]))
})

test_that("ComBat keep passes NA to sva after a per-batch support check", {
    engine_calls <- list()
    testthat::local_mocked_bindings(
        ComBat = function(dat, batch, mod, ...) {
            engine_calls[[length(engine_calls) + 1L]] <<- c(
                list(dat = dat),
                list(...)
            )
            dat
        },
        .package = "proBatch"
    )

    data_matrix <- matrix(
        as.numeric(seq_len(24)),
        nrow = 4,
        dimnames = list(paste0("f", seq_len(4)), paste0("s", seq_len(6)))
    )
    data_matrix["f1", "s1"] <- NA_real_
    annotation <- data.frame(
        FullRunName = colnames(data_matrix),
        MS_batch = rep(c("b1", "b2"), each = 3),
        row.names = colnames(data_matrix),
        stringsAsFactors = FALSE
    )

    kept <- expect_silent(correct_with_ComBat(
        data_matrix,
        annotation,
        format = "wide",
        fill_the_missing = "keep"
    ))
    expect_identical(kept, data_matrix)
    expect_identical(engine_calls[[1L]]$dat, data_matrix)

    sparse <- data_matrix
    sparse["f2", c("s4", "s5")] <- NA_real_
    sparse["f3", c("s1", "s2", "s3")] <- NA_real_
    expect_error(
        correct_with_ComBat(
            sparse,
            annotation,
            format = "wide",
            fill_the_missing = "keep"
        ),
        paste0(
            "2 feature(s) fall short: f2, f3. ",
            "Other options: \"drop_features\", \"fill\"."
        ),
        fixed = TRUE
    )
    expect_error(
        correct_with_ComBat(
            sparse,
            annotation,
            format = "wide",
            fill_the_missing = "keep",
            mean.only = TRUE
        ),
        paste0(
            "needs at least 1 observed value(s) per feature in every batch; ",
            "1 feature(s) fall short: f3"
        ),
        fixed = TRUE
    )
    sparse["f3", "s2"] <- 10
    expect_silent(correct_with_ComBat(
        sparse,
        annotation,
        format = "wide",
        fill_the_missing = "keep",
        mean.only = TRUE
    ))
    expect_length(engine_calls, 2L)
    expect_true(engine_calls[[2L]]$mean.only)
})

test_that("ComBat keep matches native correction with missing observations", {
    withr::local_seed(12)
    data_matrix <- matrix(rnorm(120), 20,
        dimnames = list(paste0("f", 1:20), paste0("s", 1:6)))
    data_matrix[1, ] <- c(1, 2, NA, 3, 4, 5)
    annotation <- data.frame(
        FullRunName = colnames(data_matrix),
        MS_batch = rep(c("b1", "b2"), each = 3)
    )

    for (mode in c("parametric", "nonparametric", "singleton")) {
        samples <- annotation
        if (mode == "singleton") {
            samples$MS_batch <- c("b1", rep("b2", 5))
        }
        parametric <- mode != "nonparametric"
        expected <- suppressMessages(sva::ComBat(
            data_matrix, batch = samples$MS_batch, par.prior = parametric
        ))
        actual <- suppressMessages(correct_with_ComBat(
            data_matrix, samples, format = "wide",
            fill_the_missing = "keep", par.prior = parametric
        ))
        expect_equal(actual, expected, info = mode)
        expect_identical(dimnames(actual), dimnames(data_matrix))
        expect_identical(is.na(actual), is.na(data_matrix))
        expect_true(all(is.finite(actual[!is.na(data_matrix)])))
    }

    long <- data.frame(
        Feature = rep(rownames(data_matrix), ncol(data_matrix)),
        FullRunName = rep(colnames(data_matrix), each = nrow(data_matrix)),
        Intensity = as.vector(data_matrix)
    )
    expected <- suppressMessages(sva::ComBat(
        data_matrix, batch = annotation$MS_batch
    ))
    corrected <- suppressMessages(correct_with_ComBat(
        long, annotation, format = "long", feature_id_col = "Feature",
        fill_the_missing = "keep", no_fit_imputed = FALSE
    ))
    cells <- cbind(match(corrected$Feature, rownames(data_matrix)),
        match(corrected$FullRunName, colnames(data_matrix)))
    expect_equal(corrected$Intensity, unname(expected[cells]))
    expect_identical(is.na(corrected$Intensity), is.na(data_matrix[cells]))
    expect_equal(corrected$preBatchCorr_Intensity, unname(data_matrix[cells]))
})

test_that("ComBat support uses native mean-only argument matching", {
    withr::local_seed(12)
    data_matrix <- matrix(rnorm(120), 20,
        dimnames = list(paste0("f", 1:20), paste0("s", 1:6)))
    data_matrix[1, ] <- c(1, NA, NA, 2, 3, 4)
    annotation <- data.frame(
        FullRunName = colnames(data_matrix),
        MS_batch = rep(c("b1", "b2"), each = 3)
    )

    for (mode in list(list(mean.only = TRUE), list(mean.on = TRUE),
            list(mean.only = 1))) {
        expected <- suppressMessages(do.call(sva::ComBat,
            c(list(dat = data_matrix, batch = annotation$MS_batch), mode)))
        actual <- suppressMessages(do.call(correct_with_ComBat,
            c(list(x = data_matrix, sample_annotation = annotation,
                format = "wide", fill_the_missing = "keep"), mode)))
        expect_equal(actual, expected)
        expect_identical(dimnames(actual), dimnames(data_matrix))
        expect_identical(is.na(actual), is.na(data_matrix))
        expect_true(all(is.finite(actual[!is.na(data_matrix)])))
    }
})

test_that("ComBat preserves native zero-variance passthrough rows", {
    withr::local_seed(12)
    data_matrix <- matrix(rnorm(120), 20,
        dimnames = list(paste0("f", 1:20), paste0("s", 1:6)))
    data_matrix[1, ] <- c(1, NA, NA, 2, 2, 2)
    data_matrix[2, ] <- c(NA, NA, NA, 3, 3, 3)
    annotation <- data.frame(
        FullRunName = colnames(data_matrix),
        MS_batch = rep(c("b1", "b2"), each = 3)
    )

    for (reference in list(NULL, "b2")) {
        capture.output(expected <- suppressMessages(sva::ComBat(
            data_matrix, batch = annotation$MS_batch, ref.batch = reference
        )))
        capture.output(actual <- suppressMessages(correct_with_ComBat(
            data_matrix, annotation, format = "wide",
            fill_the_missing = "keep", ref.batch = reference
        )))
        expect_equal(actual, expected)
        expect_identical(actual[1:2, ], data_matrix[1:2, ])
        expect_identical(dimnames(actual), dimnames(data_matrix))
        expect_identical(is.na(actual), is.na(data_matrix))
        expect_true(all(is.finite(actual[!is.na(data_matrix)])))
    }
})

test_that("ComBat exemptions require exact variance without NA removal", {
    data_matrix <- matrix(as.numeric(seq_len(18)), 3,
        dimnames = list(paste0("f", 1:3), paste0("s", 1:6)))
    annotation <- data.frame(
        FullRunName = colnames(data_matrix),
        MS_batch = rep(c("b1", "b2"), each = 3)
    )

    for (row in list(c(1, NA, NA, 2, 2, NA),
            c(1, NA, NA, 2, 2 + 1e-8, 2 + 2e-8))) {
        data_matrix[1, ] <- row
        expect_error(correct_with_ComBat(
            data_matrix, annotation, format = "wide",
            fill_the_missing = "keep"
        ), "1 feature(s) fall short: f1", fixed = TRUE)
    }
})

test_that("correct_batch_effects returns long data", {
    data(example_proteome, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    short_df <- example_proteome[
        example_proteome[["peptide_group_label"]] %in%
            c("10062_NVGVSFYADKPEVTQEQK_3", "101233_QGFNVVVESGAGEASK_2"),
    ]

    corrected <- correct_batch_effects(
        short_df,
        example_sample_annotation,
        continuous_func = "loess_regression",
        discrete_func = "MedianCentering",
        span = 0.7,
        min_measurements = 8,
        no_fit_imputed = FALSE,
        fill_the_missing = "keep",
        format = "long"
    )

    expect_true("fit" %in% names(corrected))
    expect_equal(nrow(corrected), nrow(short_df))
})

defunct_wrappers <- c(
    center_feature_batch_medians_df = "center_feature_batch",
    center_feature_batch_medians_dm = "center_feature_batch",
    center_feature_batch_means_df = "center_feature_batch",
    center_feature_batch_means_dm = "center_feature_batch",
    correct_with_ComBat_df = "correct_with_ComBat",
    correct_with_ComBat_dm = "correct_with_ComBat",
    correct_with_removeBatchEffect_df = "correct_with_removeBatchEffect",
    correct_with_removeBatchEffect_dm = "correct_with_removeBatchEffect",
    correct_batch_effects_df = "correct_batch_effects",
    correct_batch_effects_dm = "correct_batch_effects"
)

test_that("suffixed correction wrappers are defunct", {
    for (wrapper in names(defunct_wrappers)) {
        error <- expect_error(do.call(wrapper, list()), class = "defunctError")
        expect_identical(error$new, defunct_wrappers[[wrapper]])
    }
})

test_that("adjust_batch_trend_dm forwards arguments", {
    observed <- new.env(parent = emptyenv())
    testthat::local_mocked_bindings(
        adjust_batch_trend_df = function(
            df_long,
            sample_annotation,
            span,
            ...
        ) {
            observed$span <- span
            df_long
        },
        .package = "proBatch"
    )
    input <- matrix(
        1:4,
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )
    annotation <- data.frame(
        FullRunName = c("s1", "s2"),
        stringsAsFactors = FALSE
    )

    result <- adjust_batch_trend_dm(
        input,
        annotation,
        return_fit_df = FALSE,
        span = 0.37
    )

    expect_identical(observed$span, 0.37)
    expect_equal(result, input)
})

test_that("correct_batch_effects reports sample mismatches and orders survivors", {
    data_matrix <- matrix(
        seq_len(6),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s3", "s1", "s2"))
    )
    annotation <- data.frame(
        FullRunName = c("s2", "s3", "s4"),
        MS_batch = c("b1", "b2", "b3"),
        stringsAsFactors = FALSE
    )

    corrected <- pb_test_expect_warnings(
        correct_batch_effects(
            data_matrix,
            annotation,
            format = "wide",
            discrete_func = "MedianCentering",
            fill_the_missing = "keep",
            no_fit_imputed = FALSE
        ),
        paste0(
            "Mismatch between sample_annotation and df_long samples; ",
            "will merge on intersecting IDs only. ",
            "1 sample(s) only in sample_annotation: s4; ",
            "1 sample(s) only in df_long: s1."
        ),
        fixed = TRUE
    )

    expect_identical(colnames(corrected), c("s3", "s2"))
})

test_that("correct_batch_effects rejects limma details", {
    expect_error(
        correct_batch_effects(
            matrix(1),
            data.frame(),
            format = "wide",
            discrete_func = "removeBatchEffect",
            details = TRUE
        ),
        "`details = TRUE` is not supported by correct_batch_effects()",
        fixed = TRUE
    )
})

test_that("limma details preserve native complete and partial numerical results with one fit", {
    samples <- paste0("s", seq_len(9))
    annotation <- data.frame(FullRunName = samples,
        MS_batch = factor(c(rep("b1", 6), rep("b2", 3))),
        condition = factor(rep(c("C", "D", "E"), 3)), row.names = samples)
    # The unbalanced batches also distinguish sum coding from a centered
    # continuous-covariate replacement of the batch argument.
    complete <- matrix(sin(seq_len(27)) + seq_len(27) / 10, 3,
        dimnames = list(c("complete", "no_E", "one_batch"), samples))
    partial <- complete
    partial["no_E", annotation$condition == "E"] <- NA_real_
    # limma omits nonfinite responses from fitting, including log(0) = -Inf.
    partial["one_batch", annotation$MS_batch == "b2"] <- c(-Inf, Inf, -Inf)
    native <- limma::removeBatchEffect
    calls <- 0L
    testthat::local_mocked_bindings(removeBatchEffect = function(...) {
        calls <<- calls + 1L
        native(...)
    }, .package = "proBatch")

    for (input in list(complete, partial)) {
        expected <- suppressWarnings(native(input, batch = annotation$MS_batch,
            design = stats::model.matrix(~condition, annotation)))
        baseline <- suppressWarnings(correct_with_removeBatchEffect(input,
            annotation, format = "wide", covariates_cols = "condition",
            fill_the_missing = "keep"))
        before <- calls
        detailed_call <- function() correct_with_removeBatchEffect(input,
            annotation[rev(seq_len(nrow(annotation))), ], format = "wide",
            covariates_cols = "condition", fill_the_missing = "keep",
            details = TRUE, support_contrasts = list(D_C = c(conditionD = 1)))
        if (anyNA(input)) {
            expect_warning(detailed <- detailed_call(), "Partial NA coefficients")
        } else {
            detailed <- detailed_call()
        }
        expect_identical(calls - before, 1L)
        expect_equal(baseline, expected)
        expect_equal(detailed$data, expected)
        expect_identical(is.na(detailed$data), is.na(input))
        expect_identical(detailed$support$design_columns,
            c("(Intercept)", "conditionD", "conditionE", "batch1"))
        expect_true(detailed$support$global$full_rank)
    }
    expect_identical(detailed$support$features$n_observed, c(9L, 6L, 6L))
    expect_identical(detailed$support$features$rank, c(4L, 3L, 3L))
    expect_true(detailed$support$contrasts$features["no_E", "D_C"])
    expect_true(detailed$support$contrasts$features["one_batch", "D_C"])
})

test_that("limma details refuse globally unsupported models before native fitting", {
    input <- matrix(seq_len(12), 2,
        dimnames = list(c("f1", "f2"), paste0("s", seq_len(6))))
    annotation <- data.frame(FullRunName = colnames(input),
        MS_batch = rep(c("b1", "b2"), each = 3),
        condition = rep(c("C", "D"), each = 3), row.names = colnames(input))
    calls <- 0L
    testthat::local_mocked_bindings(removeBatchEffect = function(x, ...) {
        calls <<- calls + 1L
        x
    }, .package = "proBatch")
    expect_error(correct_with_removeBatchEffect(input, annotation,
        format = "wide", covariates_cols = "condition", details = TRUE),
        "design of covariates and batch is not of full rank")
    annotation$condition <- "constant"
    expect_error(correct_with_removeBatchEffect(input, annotation,
        format = "wide", covariates_cols = "condition", details = TRUE),
        "no term was removed")
    expect_error(correct_with_removeBatchEffect(input, annotation,
        format = "wide", details = TRUE, batch2 = annotation$MS_batch),
        "Unsupported limma arguments.*batch2")
    expect_identical(calls, 0L)
    expect_warning(correct_with_removeBatchEffect(input, annotation,
        format = "wide", covariates_cols = "condition"), "Dropping covariates")
    expect_identical(calls, 1L)
})

test_that("limma details use positive weights after missing policies in wide and long data", {
    input <- matrix(cos(seq_len(24)) + seq_len(24), 3,
        dimnames = list(c("drop", "one_batch", "full"), paste0("s", seq_len(8))))
    input["drop", "s1"] <- NA_real_
    annotation <- data.frame(FullRunName = colnames(input),
        MS_batch = factor(rep(c("b1", "b2"), each = 4)),
        condition = factor(rep(c("C", "D"), 4)), row.names = colnames(input))
    weights <- matrix(1, nrow(input), ncol(input), dimnames = dimnames(input))
    weights["one_batch", annotation$MS_batch == "b2"] <- 0
    weights["full", "s1"] <- 0
    retained <- c("one_batch", "full")
    expected <- suppressWarnings(limma::removeBatchEffect(input[retained, ],
        batch = annotation$MS_batch, design = stats::model.matrix(~condition, annotation),
        weights = weights[retained, ]))
    wide <- suppressWarnings(correct_with_removeBatchEffect(input, annotation,
        format = "wide", covariates_cols = "condition", weights = weights,
        fill_the_missing = "drop_features", details = TRUE))
    expect_equal(wide$data, expected)
    expect_identical(wide$support$features$feature_id, retained)
    expect_identical(wide$support$features$n_observed, c(4L, 7L))
    expect_identical(wide$support$features$rank, c(2L, 3L))

    long_input <- data.frame(Feature = rep(rownames(input), times = ncol(input)),
        FullRunName = rep(colnames(input), each = nrow(input)),
        Intensity = as.vector(input))
    long <- suppressWarnings(correct_with_removeBatchEffect(long_input,
        annotation, feature_id_col = "Feature", format = "long",
        covariates_cols = "condition", weights = weights,
        fill_the_missing = "drop_features", details = TRUE))
    restored <- long_to_matrix(long$data, feature_id_col = "Feature")
    expect_equal(restored[retained, colnames(input)], expected)
    expect_identical(long$support, wide$support)
    for (result in list(wide, long)) {
        expect_identical(class(result), "list")
        expect_named(result, c("data", "support"))
    }

    filled <- correct_with_removeBatchEffect(input, annotation, format = "wide",
        covariates_cols = "condition", weights = 2,
        fill_the_missing = "fill", fill_value = 0, details = TRUE)
    expect_false(anyNA(filled$data))
    expect_identical(filled$support$features$n_observed, rep(8L, 3))
    expect_true(all(filled$support$features$full_rank))

    # Blocked least squares uses limma's GLS weight floor, even at correlation 0.
    weights["one_batch", annotation$MS_batch == "b2"] <- 1e-16
    weights["full", "s1"] <- 1e-15
    block <- rep(seq_len(4), each = 2)
    blocked <- suppressWarnings(correct_with_removeBatchEffect(input[retained, ],
        annotation, format = "wide", covariates_cols = "condition",
        weights = weights[retained, ], block = block, correlation = 0,
        details = TRUE))
    expected_blocked <- suppressWarnings(limma::removeBatchEffect(input[retained, ],
        batch = annotation$MS_batch, design = stats::model.matrix(~condition, annotation),
        weights = weights[retained, ], block = block, correlation = 0))
    expect_equal(blocked$data, expected_blocked)
    expect_identical(blocked$support$features$n_observed, c(4L, 8L))
    expect_identical(blocked$support$features$rank, c(2L, 3L))
})
