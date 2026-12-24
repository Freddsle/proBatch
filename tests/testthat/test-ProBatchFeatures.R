test_that("constructor (wide) builds a valid ProBatchFeatures object", {
    data(example_proteome_matrix, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    # basic construct
    pbf <- ProBatchFeatures(
        data_matrix = example_proteome_matrix,
        sample_annotation = example_sample_annotation,
        sample_id_col = "FullRunName",
        name = "raw"
    )

    expect_s4_class(pbf, "ProBatchFeatures")
    expect_true(is(pbf, "QFeatures"))
    expect_true(validObject(pbf))

    # object-level colData must preserve sample annotation (columns + values)
    expect_equal(nrow(colData(pbf)), ncol(example_proteome_matrix))
    expect_gt(ncol(colData(pbf)), 0L)
    expect_true(all(
        colnames(example_sample_annotation) %in% colnames(colData(pbf))
    ))

    # Expected sample annotation in matrix-column order
    exp_sa <- example_sample_annotation[
        match(
            colnames(example_proteome_matrix),
            example_sample_annotation$FullRunName
        ),
        ,
        drop = FALSE
    ]
    rownames(exp_sa) <- exp_sa$FullRunName

    # values equal (ignore attributes/factors)
    expect_equal(
        as.data.frame(colData(pbf))[,
            colnames(example_sample_annotation),
            drop = FALSE
        ],
        exp_sa,
        ignore_attr = TRUE
    )

    # per-assay colData must equal top-level colData
    se0 <- pbf[["feature::raw"]]
    expect_equal(
        as.data.frame(colData(pbf)),
        as.data.frame(colData(se0)),
        ignore_attr = TRUE
    )

    # initial state
    log <- get_operation_log(pbf)
    expect_s4_class(log, "DataFrame")
    expect_identical(nrow(log), 0L)
    expect_true(is.list(log$params)) # list column
    expect_true(inherits(log$timestamp, "POSIXct"))
    expect_identical(get_chain(pbf), character())
    expect_identical(get_chain(pbf, as_string = TRUE), "")
    expect_identical(pb_pipeline_name(pbf), "raw")

    # assay accessors
    expect_identical(pb_current_assay(pbf), "feature::raw")
    m <- pb_assay_matrix(pbf) # default "intensity"
    expect_true(is.matrix(m))
    expect_equal(dim(m), dim(example_proteome_matrix))
    expect_equal(rownames(m), rownames(example_proteome_matrix))
    expect_equal(colnames(m), colnames(example_proteome_matrix))

    # colData alignment: rownames should match sample order
    se <- pbf[["feature::raw"]]
    expect_equal(rownames(colData(se)), colnames(example_proteome_matrix))
})

test_that("strict assay extraction preserves missing and nonfinite values", {
    input <- matrix(
        c(NA_real_, NaN, Inf, -Inf, 5, 6),
        nrow = 3L,
        dimnames = list(c("f3", " f1 ", "f2"), c("s2", "s1"))
    )
    object <- suppressMessages(ProBatchFeatures(input, name = "raw"))
    before <- object

    expect_identical(
        suppressMessages(pb_assay_matrix(object, strict = TRUE)),
        input
    )
    expect_identical(
        suppressMessages(pb_assay_matrix(
            object,
            "feature::raw",
            strict = TRUE
        )),
        input
    )
    expect_identical(object, before)

    unnamed <- input
    rownames(unnamed) <- NULL
    legacy <- suppressMessages(ProBatchFeatures(unnamed, name = "raw"))
    expect_identical(
        suppressMessages(pb_assay_matrix(legacy)),
        unnamed
    )
    expect_error(
        suppressMessages(pb_assay_matrix(legacy, strict = TRUE)),
        "feature axis must be named"
    )

    for (strict in list(NULL, NA, logical(), c(TRUE, FALSE), 1, "TRUE")) {
        expect_error(
            suppressMessages(pb_assay_matrix(object, strict = strict)),
            "strict"
        )
    }
})

test_that("pipeline inputs are validated before registered methods are called", {
    step <- "pipeline_input_validation_test"
    pb_unregister_steps("testthat", steps = step)
    on.exit(pb_unregister_steps("testthat", steps = step), add = TRUE)
    input <- matrix(
        seq_len(4L),
        nrow = 2L,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )
    object <- suppressMessages(ProBatchFeatures(input, name = "raw"))
    before <- object
    calls <- 0L
    pb_register_step(
        step,
        function(data_matrix) {
            calls <<- calls + 1L
            data_matrix
        },
        package = "testthat"
    )

    invalid <- list(
        seq_len(4L),
        as.data.frame(input),
        matrix("1", 2L, 2L, dimnames = dimnames(input)),
        matrix(TRUE, 2L, 2L, dimnames = dimnames(input)),
        array(seq_len(8L), c(2L, 2L, 2L)),
        input[FALSE, , drop = FALSE],
        input[, FALSE, drop = FALSE]
    )
    for (axis in seq_len(2L)) {
        for (ids in list(
            NULL,
            c("duplicate", "duplicate"),
            c(NA_character_, "valid"),
            c("", "valid"),
            c(" \t\r\n", "valid")
        )) {
            bad <- input
            axes <- dimnames(bad)
            axes[axis] <- list(ids)
            dimnames(bad) <- axes
            invalid[[length(invalid) + 1L]] <- bad
        }
    }
    if (requireNamespace("DelayedArray", quietly = TRUE)) {
        invalid[[length(invalid) + 1L]] <- DelayedArray::DelayedArray(input)
    }

    # QFeatures rejects some malformed assays before pipeline validation.
    # Substitute only the low-level read from an otherwise valid container.
    returned <- input
    testthat::local_mocked_bindings(
        assay = function(...) returned,
        .package = "proBatch"
    )
    for (bad in invalid) {
        returned <- bad
        expect_error(
            suppressMessages(pb_transform(
                object,
                from = "feature::raw",
                steps = step,
                backend = "memory"
            )),
            "numeric matrix|at least one feature and one sample|axis"
        )
        expect_identical(calls, 0L)
        expect_error(
            suppressMessages(pb_eval(
                object,
                from = "feature::raw",
                steps = step
            )),
            "numeric matrix|at least one feature and one sample|axis"
        )
        expect_identical(calls, 0L)

        returned <- input
        expect_error(
            suppressMessages(proBatch:::.pb_apply_step(
                object,
                from = "feature::raw",
                step = step,
                fun = step,
                .base_m = bad,
                backend = "memory"
            )),
            "numeric matrix|at least one feature and one sample|axis"
        )
        expect_identical(calls, 0L)
    }
    expect_identical(object, before)
})

test_that("pipeline validation preserves missing and nonfinite method inputs", {
    step <- "pipeline_nonfinite_input_test"
    pb_unregister_steps("testthat", steps = step)
    on.exit(pb_unregister_steps("testthat", steps = step), add = TRUE)
    input <- matrix(
        c(NA_real_, NaN, Inf, -Inf, 5, 6),
        nrow = 3L,
        dimnames = list(c("f3", " f1 ", "f2"), c("s2", "s1"))
    )
    object <- suppressMessages(ProBatchFeatures(input, name = "raw"))
    before <- object
    seen <- list()
    pb_register_step(
        step,
        function(data_matrix) {
            seen[[length(seen) + 1L]] <<- data_matrix
            data_matrix
        },
        package = "testthat"
    )

    transformed <- suppressMessages(pb_transform(
        object,
        from = "feature::raw",
        steps = rep(step, 2L),
        fast_steps = step,
        store_fast_steps = FALSE,
        final_name = "feature::nonfinite",
        backend = "memory"
    ))
    expect_identical(seen, list(input, input))
    expect_false(get_operation_log(transformed)$to[[1L]] %in% names(transformed))
    expect_identical(
        suppressMessages(pb_assay_matrix(transformed, "feature::nonfinite")),
        input
    )

    seen <- list()
    expect_identical(
        suppressMessages(pb_eval(
            object,
            from = "feature::raw",
            steps = rep(step, 2L)
        )),
        input
    )
    expect_identical(seen, list(input, input))
    expect_identical(object, before)
})

test_that("invalid virtual assay inputs never reach the requested method", {
    steps <- c("pipeline_replay_input_test", "pipeline_replay_consumer_test")
    pb_unregister_steps("testthat", steps = steps)
    on.exit(pb_unregister_steps("testthat", steps = steps), add = TRUE)
    input <- matrix(
        seq_len(4L),
        nrow = 2L,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )
    returned <- input
    calls <- 0L
    pb_register_step(
        steps[[1L]],
        function(data_matrix) returned,
        package = "testthat"
    )
    pb_register_step(
        steps[[2L]],
        function(data_matrix) {
            calls <<- calls + 1L
            data_matrix
        },
        package = "testthat"
    )
    object <- suppressMessages(ProBatchFeatures(input, name = "raw"))
    virtual <- suppressMessages(pb_transform(
        object,
        from = "feature::raw",
        steps = rep(steps[[1L]], 2L),
        fast_steps = steps[[1L]],
        store_fast_steps = FALSE,
        backend = "memory"
    ))
    target <- get_operation_log(virtual)$to[[1L]]
    expect_false(target %in% names(virtual))
    before <- virtual
    rownames(returned) <- NULL
    expect_error(
        suppressMessages(pb_transform(
            virtual,
            from = target,
            steps = steps[[2L]],
            backend = "memory"
        )),
        "feature axis must be named"
    )
    expect_identical(calls, 0L)
    expect_error(
        suppressMessages(pb_eval(
            virtual,
            from = target,
            steps = steps[[2L]]
        )),
        "feature axis must be named"
    )
    expect_identical(calls, 0L)
    expect_identical(virtual, before)
})

test_that("strict assay extraction rejects malformed stored matrix axes", {
    input <- matrix(
        seq_len(6L),
        nrow = 3L,
        dimnames = list(paste0("f", 1:3), c("s1", "s2"))
    )
    object <- suppressMessages(ProBatchFeatures(input, name = "raw"))
    returned <- input

    # QFeatures rejects some malformed axes before extraction can inspect them.
    # Keep a real container and substitute only its low-level assay read.
    testthat::local_mocked_bindings(
        assay = function(...) returned,
        .package = "proBatch"
    )
    for (axis in seq_len(2L)) {
        for (ids in list(
            NULL,
            c(NA_character_, "f2", "f3"),
            c("", "f2", "f3"),
            c(" \t\n", "f2", "f3"),
            rep("duplicate", 3L)
        )) {
            returned <- input
            axes <- dimnames(returned)
            axes[axis] <- list(
                if (is.null(ids)) {
                    NULL
                } else {
                    ids[seq_len(dim(input)[axis])]
                }
            )
            dimnames(returned) <- axes
            before <- returned
            expect_error(
                suppressMessages(pb_assay_matrix(object, strict = TRUE)),
                "axis"
            )
            expect_identical(returned, before)
        }
    }
    for (invalid in list(
        input[FALSE, , drop = FALSE],
        input[, FALSE, drop = FALSE],
        matrix("value", nrow = 3L, ncol = 2L, dimnames = dimnames(input)),
        as.data.frame(input)
    )) {
        returned <- invalid
        expect_error(
            suppressMessages(pb_assay_matrix(object, strict = TRUE)),
            "numeric matrix|at least one feature and one sample"
        )
        expect_identical(returned, invalid)
    }
})

test_that("strict assay extraction validates the matrix returned by replay", {
    step <- "strict_assay_replay_test"
    pb_unregister_steps("testthat", steps = step)
    on.exit(pb_unregister_steps("testthat", steps = step), add = TRUE)
    input <- matrix(
        c(NA_real_, NaN, Inf, -Inf, 5, 6),
        nrow = 3L,
        dimnames = list(paste0("f", 1:3), c("s1", "s2"))
    )
    state <- new.env(parent = emptyenv())
    state$output <- input
    state$calls <- 0L
    pb_register_step(
        step,
        function(data_matrix) {
            state$calls <- state$calls + 1L
            state$output
        },
        package = "testthat"
    )
    object <- suppressMessages(ProBatchFeatures(input, name = "raw"))
    virtual <- suppressMessages(pb_transform(
        object,
        from = "feature::raw",
        steps = rep(step, 2L),
        fast_steps = step,
        store_fast_steps = FALSE,
        backend = "memory"
    ))
    target <- paste0("feature::", step, "_on_raw")
    expect_false(target %in% names(virtual))
    before <- virtual
    calls <- state$calls
    expect_identical(
        suppressMessages(pb_assay_matrix(virtual, target, strict = TRUE)),
        input
    )
    expect_identical(state$calls, calls + 1L)
    expect_identical(virtual, before)

    rownames(state$output) <- NULL
    expect_identical(
        suppressMessages(pb_assay_matrix(virtual, target)),
        state$output
    )
    expect_error(
        suppressMessages(pb_assay_matrix(virtual, target, strict = TRUE)),
        "feature axis must be named"
    )
    expect_identical(virtual, before)
})

test_that("strict assay extraction rejects delayed storage without coercion", {
    skip_if_not_installed("DelayedArray")
    input <- matrix(
        c(NA_real_, 2, 3, 4),
        nrow = 2L,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )
    object <- suppressMessages(ProBatchFeatures(input, name = "raw"))
    delayed <- DelayedArray::DelayedArray(input)
    stored <- object[["feature::raw"]]
    SummarizedExperiment::assay(stored, "intensity") <- delayed
    object[["feature::raw"]] <- stored
    before <- object

    expect_identical(
        suppressMessages(pb_assay_matrix(object)),
        delayed
    )
    expect_error(
        suppressMessages(pb_assay_matrix(object, strict = TRUE)),
        "numeric matrix"
    )
    expect_identical(object, before)
})

test_that("constructor errors on malformed inputs (wide)", {
    data(example_proteome_matrix, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    # no colnames => error
    dm <- example_proteome_matrix
    colnames(dm) <- NULL
    expect_error(
        ProBatchFeatures(
            dm,
            example_sample_annotation,
            sample_id_col = "FullRunName"
        ),
        "must have column names"
    )

    # sample_id_col not present => error
    expect_error(
        ProBatchFeatures(
            example_proteome_matrix,
            example_sample_annotation,
            sample_id_col = "NOPE"
        ),
        "not found in sample_annotation"
    )

    # missing sample in annotation => error
    ann2 <- example_sample_annotation
    # drop one sample row
    ann2 <- ann2[
        ann2$FullRunName != colnames(example_proteome_matrix)[1],
        ,
        drop = FALSE
    ]
    expect_error(
        ProBatchFeatures(
            example_proteome_matrix,
            ann2,
            sample_id_col = "FullRunName"
        ),
        "Sample annotation missing for"
    )

    # NA/empty IDs => error
    ann3 <- example_sample_annotation
    ann3$FullRunName[1] <- NA
    expect_error(
        ProBatchFeatures(
            example_proteome_matrix,
            ann3,
            sample_id_col = "FullRunName"
        ),
        "NA or empty identifiers"
    )

    # duplicate matrix and annotation identifiers => error
    dm_dup <- example_proteome_matrix[, 1:2, drop = FALSE]
    colnames(dm_dup) <- rep(colnames(dm_dup)[1], 2)
    expect_error(
        ProBatchFeatures(dm_dup),
        "duplicate identifiers"
    )

    ann4 <- example_sample_annotation
    ann4$FullRunName[2] <- ann4$FullRunName[1]
    expect_error(
        ProBatchFeatures(
            example_proteome_matrix,
            ann4,
            sample_id_col = "FullRunName"
        ),
        "duplicate identifiers"
    )

    for (invalid_name in list("", NA_character_, c("raw", "other"))) {
        expect_error(
            ProBatchFeatures(
                example_proteome_matrix,
                example_sample_annotation,
                sample_id_col = "FullRunName",
                name = invalid_name
            ),
            "Assay name must be a non-empty character scalar"
        )
    }
})

test_that("constructor (long) delegates to long_to_matrix", {
    data(example_proteome, package = "proBatch") # LONG
    data(example_sample_annotation, package = "proBatch") # SA

    # Build from LONG
    pbf_long <- ProBatchFeatures_from_long(
        df_long = example_proteome,
        sample_annotation = example_sample_annotation,
        feature_id_col = "peptide_group_label",
        sample_id_col = "FullRunName",
        measure_col = "Intensity",
        name = "raw"
    )

    expect_s4_class(pbf_long, "ProBatchFeatures")
    expect_true(validObject(pbf_long))
    expect_identical(pb_current_assay(pbf_long), "feature::raw")

    # object-level colData must be non-empty and consistent with per-assay
    expect_gt(ncol(colData(pbf_long)), 0L)
    se_long <- pbf_long[["feature::raw"]]
    expect_equal(
        as.data.frame(colData(pbf_long)),
        as.data.frame(colData(se_long)),
        ignore_attr = TRUE
    )
})

test_that("pb_as_long reuses matrix_to_long and round-trips vs direct call", {
    data(example_proteome_matrix, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    pbf <- ProBatchFeatures(
        data_matrix = example_proteome_matrix,
        sample_annotation = example_sample_annotation,
        sample_id_col = "FullRunName",
        name = "raw"
    )

    # via helper
    long_a <- pb_as_long(
        pbf,
        feature_id_col = "peptide_group_label",
        sample_id_col = "FullRunName",
        measure_col = "Intensity"
    )

    # direct call (reference)
    se <- pbf[["feature::raw"]]
    long_b <- proBatch::matrix_to_long(
        data_matrix = pb_as_wide(pbf),
        sample_annotation = as.data.frame(colData(se)),
        feature_id_col = "peptide_group_label",
        measure_col = "Intensity",
        sample_id_col = "FullRunName"
    )

    # Compare after sorting; we only check essential columns
    keep <- c("peptide_group_label", "FullRunName", "Intensity")
    long_a2 <- long_a[, keep]
    long_b2 <- long_b[, keep]

    ord_a <- do.call(order, long_a2[, c("peptide_group_label", "FullRunName")])
    ord_b <- do.call(order, long_b2[, c("peptide_group_label", "FullRunName")])

    expect_equal(long_a2[ord_a, , drop = FALSE], long_b2[ord_b, , drop = FALSE])
})

test_that("pb_subset_samples filters all assays using sample metadata", {
    pb_test_load_example_data()

    matrix_small <- example_proteome_matrix[1:10, 1:6, drop = FALSE]
    sample_ids <- colnames(matrix_small)
    sample_ann <- example_sample_annotation[
        match(sample_ids, example_sample_annotation$FullRunName),
        ,
        drop = FALSE
    ]
    sample_ann$SampleName <- sample_ann$FullRunName
    sample_ann$Group <- c(
        "Pool",
        "Study",
        "StPool",
        "Study",
        "Pool",
        "Study"
    )

    pbf <- suppressMessages(ProBatchFeatures(
        data_matrix = matrix_small,
        sample_annotation = sample_ann,
        sample_id_col = "SampleName",
        name = "feature::raw"
    ))
    pbf <- suppressMessages(pb_transform(
        pbf,
        from = "feature::raw",
        steps = "log2",
        store_fast_steps = TRUE
    ))

    keep_mask <- sample_ann$Group %in% c("Pool", "StPool")
    expected_ids <- sample_ann$SampleName[keep_mask]
    pbf_pool <- pb_subset_samples(
        pbf,
        sample_id_col = "SampleName",
        subset_by = "Group",
        subset_values = c("Pool", "StPool")
    )

    expect_s4_class(pbf_pool, "ProBatchFeatures")
    expect_true(validObject(pbf_pool))
    expect_identical(names(pbf_pool), names(pbf))
    expect_identical(pb_current_assay(pbf_pool), pb_current_assay(pbf))
    expect_identical(rownames(colData(pbf_pool)), expected_ids)
    expect_identical(
        as.character(colData(pbf_pool)$Group),
        sample_ann$Group[keep_mask]
    )
    expect_identical(get_chain(pbf_pool), get_chain(pbf))
    expect_identical(get_operation_log(pbf_pool), get_operation_log(pbf))

    for (assay_name in names(pbf_pool)) {
        expect_identical(
            colnames(SummarizedExperiment::assay(
                pbf_pool[[assay_name]],
                "intensity"
            )),
            expected_ids
        )
    }
})

test_that("pb_subset_samples errors when the subset column is absent", {
    pbf <- pb_test_make_pbf(n_rows = 10, n_cols = 4)

    expect_error(
        pb_subset_samples(
            pbf,
            sample_id_col = "FullRunName",
            subset_by = "Group",
            subset_values = "Pool"
        ),
        "Column 'Group' not found in `colData\\(object\\)`\\."
    )
})

test_that("three-index sample subsetting preserves assays", {
    pb_test_load_example_data()

    matrix_small <- example_proteome_matrix[1:10, 1:6, drop = FALSE]
    sample_ids <- colnames(matrix_small)
    sample_ann <- example_sample_annotation[
        match(sample_ids, example_sample_annotation$FullRunName),
        ,
        drop = FALSE
    ]
    pbf <- suppressMessages(ProBatchFeatures(
        data_matrix = matrix_small,
        sample_annotation = sample_ann,
        sample_id_col = "FullRunName",
        name = "feature::raw"
    ))
    pbf <- suppressMessages(pb_transform(
        pbf,
        from = "feature::raw",
        steps = "log2",
        store_fast_steps = TRUE
    ))

    keep <- c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE)
    subsetted <- pbf[, keep, , drop = FALSE]

    expect_s4_class(subsetted, "ProBatchFeatures")
    expect_true(validObject(subsetted))
    expect_identical(names(subsetted), names(pbf))
    expect_identical(rownames(colData(subsetted)), sample_ids[keep])
    expect_identical(get_chain(subsetted), get_chain(pbf))
    expect_identical(get_operation_log(subsetted), get_operation_log(pbf))

    for (assay_name in names(subsetted)) {
        expect_identical(
            colnames(SummarizedExperiment::assay(
                subsetted[[assay_name]],
                "intensity"
            )),
            sample_ids[keep]
        )
    }
})

test_that("internal logging helper updates oplog and chain", {
    data(example_proteome_matrix, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    pbf <- ProBatchFeatures(
        example_proteome_matrix,
        example_sample_annotation,
        "FullRunName",
        "raw"
    )

    # use internal helper via triple colon
    pbf <- proBatch:::.pb_add_log_entry(
        pbf,
        step = "log",
        fun = "log_transform_dm",
        from = "feature::raw",
        to = "feature::raw_log",
        params = list(base = 2),
        pkg = "proBatch"
    )

    expect_true(validObject(pbf))
    log <- get_operation_log(pbf)
    expect_identical(nrow(log), 1L)
    expect_identical(as.character(log$step), "log")
    expect_identical(get_chain(pbf), "log")
    expect_identical(pb_pipeline_name(pbf), "raw")

    # add another step
    pbf <- proBatch:::.pb_add_log_entry(
        pbf,
        step = "medianNorm",
        fun = "normalize_data_dm",
        from = "raw_log",
        to = "raw_log_mednorm",
        params = list(method = "medianCentering"),
        pkg = "proBatch"
    )
    expect_identical(get_chain(pbf), c("log", "medianNorm"))
    expect_identical(pb_pipeline_name(pbf), "raw")
})

test_that("stored assay retries require identical data and parent lineage", {
    matrix <- matrix(
        seq_len(6),
        nrow = 3,
        dimnames = list(paste0("f", 1:3), c("S1", "S2"))
    )
    sample_annotation <- data.frame(
        FullRunName = colnames(matrix),
        row.names = colnames(matrix)
    )
    pbf <- ProBatchFeatures(
        matrix,
        sample_annotation,
        "FullRunName",
        name = "raw"
    )
    target <- "feature::copy"
    identity_step <- function(value) value

    transformed <- pb_transform(
        pbf,
        from = "feature::raw",
        steps = "copy",
        funs = list(identity_step),
        final_name = target
    )
    retried <- pb_transform(
        transformed,
        from = "feature::raw",
        steps = "copy",
        funs = list(identity_step),
        final_name = target
    )

    expect_identical(names(retried), names(transformed))
    expect_identical(
        nrow(get_operation_log(retried)),
        nrow(get_operation_log(transformed))
    )
    expect_identical(
        pb_assay_matrix(retried, target),
        pb_assay_matrix(transformed, target)
    )

    expect_error(
        pb_transform(
            transformed,
            from = "feature::raw",
            steps = "copy",
            funs = list(function(value) value + 1),
            final_name = target
        ),
        "conflicting data"
    )

    other_se <- SummarizedExperiment(
        assays = list(intensity = matrix),
        colData = colData(transformed[["feature::raw"]])
    )
    with_other_parent <- proBatch:::.pb_add_assay_with_link(
        transformed,
        se = other_se,
        to = "feature::other",
        from = "feature::raw"
    )
    expect_error(
        pb_transform(
            with_other_parent,
            from = "feature::other",
            steps = "copy",
            funs = list(identity_step),
            final_name = target
        ),
        "different parent"
    )
})

test_that("pb_add_level validates exact retries and target reservations", {
    matrix <- matrix(
        seq_len(6),
        nrow = 3,
        dimnames = list(paste0("f", 1:3), c("S1", "S2"))
    )
    sample_annotation <- data.frame(
        FullRunName = colnames(matrix),
        row.names = colnames(matrix)
    )
    pbf <- ProBatchFeatures(
        matrix,
        sample_annotation,
        "FullRunName",
        name = "raw"
    )
    target <- "copy::raw"
    added <- pb_add_level(
        pbf,
        from = "feature::raw",
        new_matrix = matrix,
        to_level = "copy",
        name = target
    )
    retried <- pb_add_level(
        added,
        from = "feature::raw",
        new_matrix = matrix,
        to_level = "copy",
        name = target
    )

    expect_identical(names(retried), names(added))
    expect_identical(
        nrow(get_operation_log(retried)),
        nrow(get_operation_log(added))
    )
    expect_error(
        pb_add_level(
            pbf,
            from = "feature::raw",
            new_matrix = matrix,
            to_level = "copy",
            name = c("copy::raw", "copy::other")
        ),
        "Assay name must be a non-empty character scalar"
    )
    expect_error(
        pb_add_level(
            added,
            from = "feature::raw",
            new_matrix = matrix + 1,
            to_level = "copy",
            name = target
        ),
        "conflicting data"
    )
    expect_error(
        pb_add_level(
            added,
            from = "feature::raw",
            new_matrix = matrix,
            to_level = "different_level",
            name = target
        ),
        "different parent or stable lineage origin"
    )

    other_se <- SummarizedExperiment(
        assays = list(intensity = matrix),
        colData = colData(added[["feature::raw"]])
    )
    with_other_parent <- proBatch:::.pb_add_assay_with_link(
        added,
        se = other_se,
        to = "feature::other",
        from = "feature::raw"
    )
    expect_error(
        pb_add_level(
            with_other_parent,
            from = "feature::other",
            new_matrix = matrix,
            to_level = "copy",
            name = target
        ),
        "different parent"
    )

    reserved_target <- "copy::reserved"
    reserved <- proBatch:::.pb_add_log_entry(
        pbf,
        step = "reserved",
        fun = "identity",
        from = "feature::raw",
        to = reserved_target,
        params = list(),
        pkg = "proBatch"
    )
    expect_error(
        pb_add_level(
            reserved,
            from = "feature::raw",
            new_matrix = matrix,
            to_level = "copy",
            name = reserved_target
        ),
        "reserved by the operation log"
    )
    expect_false(reserved_target %in% names(reserved))
})

test_that("pb_add_level validates numeric data and both identifier axes", {
    input <- matrix(
        seq_len(6),
        nrow = 3,
        dimnames = list(paste0("f", 1:3), c("S1", "S2"))
    )
    annotation <- data.frame(
        FullRunName = colnames(input),
        row.names = colnames(input)
    )
    object <- ProBatchFeatures(
        input,
        annotation,
        sample_id_col = "FullRunName",
        name = "raw"
    )
    add_invalid <- function(value) {
        pb_add_level(
            object,
            from = "feature::raw",
            new_matrix = value,
            to_level = "copy"
        )
    }

    character_matrix <- matrix(
        letters[seq_along(input)],
        nrow = nrow(input),
        dimnames = dimnames(input)
    )
    expect_error(add_invalid(character_matrix), "numeric matrix")

    empty_matrix <- input[FALSE, , drop = FALSE]
    expect_error(add_invalid(empty_matrix), "at least one feature")

    unnamed_features <- input
    rownames(unnamed_features) <- NULL
    expect_error(add_invalid(unnamed_features), "feature axis must be named")

    duplicate_features <- input
    rownames(duplicate_features)[[2L]] <- rownames(duplicate_features)[[1L]]
    expect_error(add_invalid(duplicate_features), "duplicate identifiers")

    empty_sample <- input
    colnames(empty_sample)[[1L]] <- ""
    expect_error(add_invalid(empty_sample), "NA or empty identifiers")

    duplicate_samples <- input
    colnames(duplicate_samples)[[2L]] <- colnames(duplicate_samples)[[1L]]
    expect_error(add_invalid(duplicate_samples), "duplicate identifiers")
})

test_that("virtual targets reserve the stored assay namespace", {
    matrix <- matrix(
        c(2, 4, 8, 16),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("S1", "S2"))
    )
    sample_annotation <- data.frame(
        FullRunName = colnames(matrix),
        row.names = colnames(matrix)
    )
    pbf <- ProBatchFeatures(
        matrix,
        sample_annotation,
        "FullRunName",
        name = "raw"
    )
    logged <- pb_transform(
        pbf,
        from = "feature::raw",
        steps = "log2"
    )
    target <- "feature::log2_on_raw"

    expect_false(target %in% names(logged))
    expect_true(target %in% as.character(get_operation_log(logged)$to))

    exact_retry <- pb_transform(
        logged,
        from = "feature::raw",
        steps = "log2"
    )
    expect_false(target %in% names(exact_retry))
    expect_identical(
        nrow(get_operation_log(exact_retry)),
        nrow(get_operation_log(logged))
    )

    materialized_retry <- pb_transform(
        logged,
        from = "feature::raw",
        steps = "log2",
        store_fast_steps = TRUE
    )
    expect_true(target %in% names(materialized_retry))
    expect_identical(
        nrow(get_operation_log(materialized_retry)),
        nrow(get_operation_log(logged))
    )
    expect_identical(
        pb_assay_matrix(materialized_retry, target),
        log2(matrix + 1)
    )

    expect_error(
        pb_transform(
            logged,
            from = "feature::raw",
            steps = "copy",
            funs = list(function(value) value),
            final_name = target
        ),
        "already exists or is reserved"
    )
    expect_false(target %in% names(logged))
})

test_that("lineage identity includes package and permits self edges", {
    matrix <- matrix(
        seq_len(4),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("S1", "S2"))
    )
    sample_annotation <- data.frame(
        FullRunName = colnames(matrix),
        row.names = colnames(matrix)
    )
    pbf <- ProBatchFeatures(
        matrix,
        sample_annotation,
        "FullRunName",
        name = "raw"
    )
    target <- "feature::result"
    logged <- proBatch:::.pb_add_log_entry(
        pbf,
        step = "copy",
        fun = "identity",
        from = "feature::raw",
        to = target,
        params = list(mode = "strict"),
        pkg = "providerA"
    )

    exact_retry <- proBatch:::.pb_add_log_entry(
        logged,
        step = "copy",
        fun = "identity",
        from = "feature::raw",
        to = target,
        params = list(mode = "strict"),
        pkg = "providerA"
    )
    expect_identical(
        nrow(get_operation_log(exact_retry)),
        nrow(get_operation_log(logged))
    )

    expect_error(
        proBatch:::.pb_add_log_entry(
            logged,
            step = "different_step",
            fun = "identity",
            from = "feature::raw",
            to = target,
            params = list(mode = "strict"),
            pkg = "providerA"
        ),
        "different non-self parent or stable origin"
    )
    expect_error(
        proBatch:::.pb_add_log_entry(
            logged,
            step = "copy",
            fun = "different_fun",
            from = "feature::raw",
            to = target,
            params = list(mode = "strict"),
            pkg = "providerA"
        ),
        "different non-self parent or stable origin"
    )
    expect_error(
        proBatch:::.pb_add_log_entry(
            logged,
            step = "copy",
            fun = "identity",
            from = "feature::raw",
            to = target,
            params = list(mode = "strict"),
            pkg = "providerB"
        ),
        "different non-self parent or stable origin"
    )
    expect_error(
        proBatch:::.pb_add_log_entry(
            logged,
            step = "copy",
            fun = "identity",
            from = "feature::raw",
            to = target,
            params = list(mode = "relaxed"),
            pkg = "providerA"
        ),
        "different non-self parent or stable origin"
    )
    expect_error(
        proBatch:::.pb_add_log_entry(
            logged,
            step = "copy",
            fun = "identity",
            from = "feature::other",
            to = target,
            params = list(mode = "strict"),
            pkg = "providerA"
        ),
        "different non-self parent"
    )

    different_target <- proBatch:::.pb_add_log_entry(
        logged,
        step = "copy",
        fun = "identity",
        from = "feature::raw",
        to = "feature::other_result",
        params = list(mode = "strict"),
        pkg = "providerA"
    )
    expect_identical(nrow(get_operation_log(different_target)), 2L)
    expect_identical(get_chain(different_target), c("copy", "copy"))

    with_self_edges <- proBatch:::.pb_add_log_entry(
        logged,
        step = "zeroIsNA",
        fun = "zeroIsNA",
        from = target,
        to = target,
        params = list(),
        pkg = "proBatch"
    )
    with_self_edges <- proBatch:::.pb_add_log_entry(
        with_self_edges,
        step = "infIsNA",
        fun = "infIsNA",
        from = target,
        to = target,
        params = list(),
        pkg = "proBatch"
    )
    expect_identical(
        get_chain(with_self_edges, assay = target),
        c("copy", "zeroIsNA", "infIsNA")
    )
    expect_identical(
        nrow(get_operation_log(with_self_edges)),
        3L
    )

    self_retry <- proBatch:::.pb_add_log_entry(
        with_self_edges,
        step = "infIsNA",
        fun = "infIsNA",
        from = target,
        to = target,
        params = list(),
        pkg = "proBatch"
    )
    expect_identical(
        nrow(get_operation_log(self_retry)),
        nrow(get_operation_log(with_self_edges))
    )

    expect_error(
        proBatch:::.pb_add_log_entry(
            pbf,
            step = "inplace",
            fun = "identity",
            from = "feature::orphan",
            to = "feature::orphan",
            params = list(),
            pkg = "proBatch"
        ),
        "requires an existing stored or virtual result"
    )
    expect_error(
        proBatch:::.pb_add_log_entry(
            logged,
            step = "inplace",
            fun = "identity",
            from = "feature::orphan",
            to = "feature::orphan",
            params = list(),
            pkg = "proBatch"
        ),
        "requires an existing stored or virtual result"
    )

    replay_target <- "feature::ordered_replay"
    replay_log <- proBatch:::.pb_add_log_entry(
        pbf,
        step = "log2",
        fun = "log_transform_dm",
        from = "feature::raw",
        to = replay_target,
        params = list(log_base = 2, offset = 1),
        pkg = "proBatch"
    )
    replay_log <- proBatch:::.pb_add_log_entry(
        replay_log,
        step = "unlog",
        fun = "unlog_dm",
        from = replay_target,
        to = replay_target,
        params = list(log_base = 2, offset = 1),
        pkg = "proBatch"
    )
    replay_log <- proBatch:::.pb_add_log_entry(
        replay_log,
        step = "log",
        fun = "log_transform_dm",
        from = replay_target,
        to = replay_target,
        params = list(base = 10, pseudo = 2),
        pkg = "proBatch"
    )
    expect_equal(
        suppressMessages(pb_assay_matrix(replay_log, replay_target)),
        log(matrix + 2, base = 10)
    )
})

test_that("lineage traversal rejects ambiguous and cyclic logs", {
    matrix <- matrix(
        seq_len(4),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("S1", "S2"))
    )
    sample_annotation <- data.frame(
        FullRunName = colnames(matrix),
        row.names = colnames(matrix)
    )
    pbf <- ProBatchFeatures(
        matrix,
        sample_annotation,
        "FullRunName",
        name = "raw"
    )
    target <- "feature::virtual"
    logged <- proBatch:::.pb_add_log_entry(
        pbf,
        step = "copy",
        fun = "identity",
        from = "feature::raw",
        to = target,
        params = list(),
        pkg = "proBatch"
    )

    expect_error(
        proBatch:::.pb_add_log_entry(
            logged,
            step = "back",
            fun = "identity",
            from = target,
            to = "feature::raw",
            params = list(),
            pkg = "proBatch"
        ),
        "cyclic lineage"
    )

    duplicate_entry <- get_operation_log(logged)[1, , drop = FALSE]
    duplicate_entry$timestamp <- duplicate_entry$timestamp + 1
    duplicated <- logged
    duplicated@oplog <- rbind(
        get_operation_log(duplicated),
        duplicate_entry
    )
    expect_identical(get_chain(duplicated, assay = target), "copy")
    expect_identical(
        suppressMessages(pb_assay_matrix(duplicated, target)),
        matrix
    )

    conflicting_entry <- get_operation_log(logged)[1, , drop = FALSE]
    conflicting_entry$from <- "feature::other"
    conflicting_entry$pkg <- "otherPackage"
    ambiguous <- logged
    ambiguous@oplog <- rbind(
        get_operation_log(ambiguous),
        conflicting_entry
    )

    expect_error(
        get_chain(ambiguous, assay = target),
        "Ambiguous operation-log lineage"
    )
    expect_error(
        get_chain(ambiguous),
        "Ambiguous operation-log lineage"
    )
    expect_error(
        pb_assay_matrix(ambiguous, target),
        "Ambiguous operation-log lineage"
    )
    reversed_ambiguous <- ambiguous
    reversed_ambiguous@oplog <- get_operation_log(ambiguous)[
        rev(seq_len(nrow(get_operation_log(ambiguous)))),
        ,
        drop = FALSE
    ]
    expect_error(
        get_chain(reversed_ambiguous, assay = target),
        "Ambiguous operation-log lineage"
    )
    expect_error(
        pb_assay_matrix(reversed_ambiguous, target),
        "Ambiguous operation-log lineage"
    )

    back_edge <- get_operation_log(logged)[1, , drop = FALSE]
    back_edge$step <- "back"
    back_edge$from <- target
    back_edge$to <- "feature::raw"
    cyclic <- logged
    cyclic@oplog <- rbind(get_operation_log(cyclic), back_edge)

    expect_error(
        get_chain(cyclic, assay = target),
        "Cyclic operation-log lineage"
    )
    expect_error(
        get_chain(cyclic),
        "Cyclic operation-log lineage"
    )
    expect_error(
        pb_assay_matrix(cyclic, target),
        "Cyclic operation-log lineage"
    )
})

local({
    lineage_object <- function() {
        input <- matrix(
            seq_len(4),
            nrow = 2,
            dimnames = list(c("f1", "f2"), c("S1", "S2"))
        )
        ProBatchFeatures(input, name = "raw")
    }

    lineage_edge <- function(object, from, to, step = "copy", params = list()) {
        proBatch:::.pb_add_log_entry(
            object,
            step = step,
            fun = "unregistered_lineage_function",
            from = from,
            to = to,
            params = params,
            pkg = "proBatchUnavailableLineageProvider"
        )
    }

    test_that("pb_assay_lineage returns the selected branch and stable metadata", {
        root <- "feature::raw"
        middle <- "feature::middle"
        target <- "feature::target"
        params <- list(
            list(offset = 2L, annotation = data.frame(group = c("a", "b"))),
            list(options = list(center = TRUE), weights = c(S1 = 1, S2 = 2))
        )
        object <- lineage_edge(
            lineage_object(),
            root,
            middle,
            "first",
            params[[1L]]
        )
        object <- lineage_edge(object, root, "feature::branch", "unrelated")
        object <- lineage_edge(object, middle, target, "second", params[[2L]])
        object@oplog <- get_operation_log(object)[c(3L, 2L, 1L), , drop = FALSE]
        before <- serialize(object, NULL)

        result <- pb_assay_lineage(object, target)

        expect_identical(names(result), c("root", "operations"))
        expect_identical(result$root, root)
        expect_s4_class(result$operations, "DataFrame")
        expect_identical(
            names(result$operations),
            c("step", "fun", "from", "to", "params", "pkg")
        )
        expect_null(rownames(result$operations))
        expect_identical(result$operations$step, c("first", "second"))
        expect_identical(result$operations$from, c(root, middle))
        expect_identical(result$operations$to, c(middle, target))
        expect_identical(result$operations$params[[1L]], params[[1L]])
        expect_identical(result$operations$params[[2L]], params[[2L]])
        expect_identical(
            result$operations$fun,
            rep("unregistered_lineage_function", 2L)
        )
        expect_identical(
            result$operations$pkg,
            rep("proBatchUnavailableLineageProvider", 2L)
        )
        expect_identical(
            result$operations$step,
            get_chain(object, assay = target)
        )
        expect_identical(serialize(object, NULL), before)
    })

    test_that("pb_assay_lineage handles roots and defaults to the current assay", {
        object <- lineage_object()
        empty <- pb_assay_lineage(object)
        expect_identical(empty$root, "feature::raw")
        expect_s4_class(empty$operations, "DataFrame")
        expect_identical(nrow(empty$operations), 0L)
        expect_identical(
            names(empty$operations),
            c("step", "fun", "from", "to", "params", "pkg")
        )
        expect_identical(empty$operations$step, character())
        expect_true(is.list(empty$operations$params))
        expect_null(rownames(empty$operations))

        object <- pb_transform(
            object,
            from = "feature::raw",
            steps = "log2",
            store_fast_steps = TRUE,
            final_name = "feature::stored"
        )
        object <- lineage_edge(object, "feature::raw", "feature::virtual")
        expect_identical(pb_current_assay(object), "feature::stored")
        expect_identical(
            pb_assay_lineage(object),
            pb_assay_lineage(object, "feature::stored")
        )
        expect_identical(pb_assay_lineage(object)$operations$step, "log2")
        expect_identical(pb_assay_lineage(object, "feature::raw"), empty)

        object <- lineage_edge(
            object,
            "feature::external_root",
            "feature::external"
        )
        external <- pb_assay_lineage(object, "feature::external_root")
        expect_identical(external$root, "feature::external_root")
        expect_identical(nrow(external$operations), 0L)
        expect_identical(
            pb_assay_lineage(object, "feature::external")$root,
            "feature::external_root"
        )
    })

    test_that("pb_assay_lineage retains ordered in-place operations at every node", {
        root <- "feature::raw"
        middle <- "feature::middle"
        target <- "feature::target"
        object <- lineage_edge(lineage_object(), root, root, "root_inplace")
        object <- lineage_edge(object, root, middle, "repeat")
        object <- lineage_edge(
            object,
            middle,
            middle,
            "repeat",
            list(pass = 1L)
        )
        object <- lineage_edge(
            object,
            middle,
            middle,
            "repeat",
            list(pass = 2L)
        )
        object <- lineage_edge(object, middle, target, "repeat")
        object <- lineage_edge(object, target, target, "target_first")
        object <- lineage_edge(object, target, target, "target_last")

        result <- pb_assay_lineage(object, target)
        expect_identical(result$root, root)
        expect_identical(
            result$operations$step,
            c("root_inplace", rep("repeat", 4L), "target_first", "target_last")
        )
        expect_identical(
            result$operations$from,
            c(root, root, middle, middle, middle, target, target)
        )
        expect_identical(
            result$operations$to,
            c(root, middle, middle, middle, target, target, target)
        )
        expect_identical(result$operations$params[[3L]], list(pass = 1L))
        expect_identical(result$operations$params[[4L]], list(pass = 2L))
        expect_identical(
            result$operations$step,
            get_chain(object, assay = target)
        )
        expect_identical(
            pb_assay_lineage(object, root)$operations$step,
            "root_inplace"
        )
    })

    test_that("pb_assay_lineage collapses stable duplicate parent and self edges", {
        target <- "feature::target"
        object <- lineage_edge(lineage_object(), "feature::raw", target)
        object <- lineage_edge(
            object,
            target,
            target,
            "inplace",
            list(pass = 1L)
        )
        expected <- pb_assay_lineage(object, target)
        duplicate <- get_operation_log(object)
        duplicate$timestamp <- duplicate$timestamp + 1
        object@oplog <- rbind(get_operation_log(object), duplicate)

        expect_identical(pb_assay_lineage(object, target), expected)
        expect_identical(nrow(pb_assay_lineage(object, target)$operations), 2L)
    })

    test_that("pb_assay_lineage rejects ambiguous and cyclic selected lineages", {
        target <- "feature::target"
        object <- lineage_edge(lineage_object(), "feature::raw", target)
        conflict <- get_operation_log(object)
        conflict$params[[1L]] <- list(changed = TRUE)
        ambiguous <- object
        ambiguous@oplog <- rbind(get_operation_log(object), conflict)
        before <- serialize(ambiguous, NULL)
        expect_error(
            pb_assay_lineage(ambiguous, target),
            "Ambiguous operation-log lineage"
        )
        expect_identical(serialize(ambiguous, NULL), before)
        ambiguous@oplog <- get_operation_log(ambiguous)[2:1, , drop = FALSE]
        expect_error(
            pb_assay_lineage(ambiguous, target),
            "Ambiguous operation-log lineage"
        )

        back <- get_operation_log(object)
        back$from <- target
        back$to <- "feature::raw"
        cyclic <- object
        cyclic@oplog <- rbind(get_operation_log(object), back)
        before <- serialize(cyclic, NULL)
        expect_error(
            pb_assay_lineage(cyclic, target),
            "Cyclic operation-log lineage"
        )
        expect_identical(serialize(cyclic, NULL), before)
    })

    test_that("pb_assay_lineage reads virtual provider metadata without replay", {
        target <- "feature::virtual"
        object <- lineage_edge(lineage_object(), "feature::raw", target)
        before <- serialize(object, NULL)
        expect_false(pb_has_step("unregistered_lineage_function"))
        expect_false(target %in% names(object))

        result <- pb_assay_lineage(object, target)

        expect_identical(result$root, "feature::raw")
        expect_identical(result$operations$fun, "unregistered_lineage_function")
        expect_identical(
            result$operations$pkg,
            "proBatchUnavailableLineageProvider"
        )
        expect_false(target %in% names(object))
        expect_identical(serialize(object, NULL), before)
    })

    test_that("pb_assay_lineage validates objects and assay identifiers", {
        object <- lineage_object()
        expect_error(pb_assay_lineage(list()), "ProBatchFeatures")
        invalid <- list(
            character(),
            "",
            NA_character_,
            1L,
            TRUE,
            c("a", "b"),
            factor("feature::raw"),
            list("feature::raw")
        )
        for (assay in invalid) {
            expect_error(pb_assay_lineage(object, assay), "assay")
        }
        expect_error(pb_assay_lineage(object, "feature::unknown"), "not found")

        empty <- methods::new(
            "ProBatchFeatures",
            QFeatures::QFeatures(),
            oplog = get_operation_log(object)
        )
        expect_error(pb_assay_lineage(empty), "no current stored assay")
    })
})

test_that("internal add-assay-with-link links one-to-one when rows match", {
    data(example_proteome_matrix, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    pbf <- ProBatchFeatures(
        example_proteome_matrix,
        example_sample_annotation,
        "FullRunName",
        name = "raw"
    )

    # create a new assay with identical rownames -> should link 1:1
    se_new <- SummarizedExperiment(
        assays = list(intensity = pb_as_wide(pbf)),
        colData = colData(pbf[["feature::raw"]])
    )

    pbf2 <- proBatch:::.pb_add_assay_with_link(
        pbf,
        se = se_new,
        to = "feature::raw_copy",
        from = "feature::raw"
    )
    expect_true(validObject(pbf2))
    expect_true(isTRUE(S4Vectors::metadata(pbf2)$linked_last))

    # Now modify rownames to break 1:1 -> should not link
    se_mod <- se_new
    rn <- rownames(se_mod)
    rn[1] <- paste0(rn[1], "_X")
    rownames(se_mod) <- rn

    # remove a DateTime column to avoid colData conflict error
    colData(se_mod)$DateTime <- NULL

    pbf3 <- proBatch:::.pb_add_assay_with_link(
        pbf2,
        se = se_mod,
        to = "feature::raw_changed",
        from = "feature::raw_copy"
    )
    expect_false(isTRUE(S4Vectors::metadata(pbf3)$linked_last))
})

test_that("internal add-assay-with-link skips duplicated feature axes", {
    source_matrix <- matrix(
        seq_len(6),
        nrow = 3,
        dimnames = list(paste0("f", 1:3), c("S1", "S2"))
    )
    sample_annotation <- data.frame(
        FullRunName = colnames(source_matrix),
        row.names = colnames(source_matrix)
    )
    pbf <- ProBatchFeatures(
        source_matrix,
        sample_annotation,
        "FullRunName",
        name = "raw"
    )
    child_matrix <- rbind(source_matrix, f4 = c(7, 8))
    se_new <- SummarizedExperiment(
        assays = list(intensity = child_matrix),
        colData = colData(pbf[["feature::raw"]])
    )
    S4Vectors::metadata(se_new)$mock_duplicate_axis <- TRUE

    # QFeatures rejects duplicate stored row names before the helper sees them.
    # Mock only the helper's assay view to exercise its defensive guard while
    # retaining a valid object and a real addAssay() call.
    real_assay <- SummarizedExperiment::assay
    testthat::local_mocked_bindings(
        assay = function(x, i, ...) {
            value <- real_assay(x, i, ...)
            if (isTRUE(S4Vectors::metadata(x)$mock_duplicate_axis)) {
                feature_names <- rownames(value)
                feature_names[length(feature_names)] <- feature_names[1]
                rownames(value) <- feature_names
            }
            value
        },
        .package = "proBatch"
    )

    result <- proBatch:::.pb_add_assay_with_link(
        pbf,
        se = se_new,
        to = "feature::raw_duplicate",
        from = "feature::raw"
    )

    expect_true(validObject(result))
    expect_true("feature::raw_duplicate" %in% names(result))
    expect_false(isTRUE(S4Vectors::metadata(result)$linked_last))
})

test_that("internal add-assay-with-link skips missing feature axes", {
    source_matrix <- matrix(
        seq_len(6),
        nrow = 3,
        dimnames = list(NULL, c("S1", "S2"))
    )
    sample_annotation <- data.frame(
        FullRunName = colnames(source_matrix),
        row.names = colnames(source_matrix)
    )
    pbf <- ProBatchFeatures(
        source_matrix,
        sample_annotation,
        "FullRunName",
        name = "raw"
    )
    se_new <- SummarizedExperiment(
        assays = list(intensity = source_matrix),
        colData = colData(pbf[["feature::raw"]])
    )

    result <- proBatch:::.pb_add_assay_with_link(
        pbf,
        se = se_new,
        to = "feature::raw_copy",
        from = "feature::raw"
    )

    expect_true(validObject(result))
    expect_true("feature::raw_copy" %in% names(result))
    expect_false(isTRUE(S4Vectors::metadata(result)$linked_last))

    expect_error(
        pb_transform(
            pbf,
            from = "feature::raw",
            steps = "log2",
            store_fast_steps = TRUE
        ),
        "feature axis must be named"
    )
    expect_error(
        pb_eval(
            pbf,
            from = "feature::raw",
            steps = "log2"
        ),
        "feature axis must be named"
    )
})

test_that("show() prints chain and step count", {
    data(example_proteome_matrix, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    pbf <- ProBatchFeatures(
        example_proteome_matrix,
        example_sample_annotation,
        "FullRunName",
        name = "raw"
    )

    out0 <- paste(capture.output(show(pbf)), collapse = "\n")
    expect_match(out0, "Processing chain: unprocessed data")

    # add a dummy log entry so show() reflects it
    pbf <- proBatch:::.pb_add_log_entry(
        pbf,
        step = "log",
        fun = "log_transform_dm",
        from = "raw",
        to = "raw_log",
        params = list(base = 2),
        pkg = "proBatch"
    )

    out1 <- paste(capture.output(show(pbf)), collapse = "\n")
    expect_match(out1, "Processing chain:\\n +\\[1\\] log")
    expect_match(out1, "Steps logged: 1")
})

test_that("validity checks fail on malformed oplog", {
    data(example_proteome_matrix, package = "proBatch")
    data(example_sample_annotation, package = "proBatch")

    pbf <- ProBatchFeatures(
        example_proteome_matrix,
        example_sample_annotation,
        "FullRunName",
        "raw"
    )

    # Remove a required column
    bad <- get_operation_log(pbf)
    bad$fun <- NULL
    pbf_bad <- pbf
    pbf_bad@oplog <- bad
    expect_error(validObject(pbf_bad), "oplog lacks required columns")

    # Wrong types for params/timestamp
    bad2 <- S4Vectors::DataFrame(
        step = "x",
        fun = "f",
        from = "a",
        to = "b",
        params = 1L, # not list
        timestamp = "2020-01-01", # not POSIXct
        pkg = "p"
    )
    pbf_bad2 <- pbf
    pbf_bad2@oplog <- bad2
    expect_error(validObject(pbf_bad2), "oplog\\$params|oplog\\$timestamp")
})

test_that("pb_add_level: 1:1 linking works and uses addAssayLinkOneToOne", {
    skip_if_not_installed("QFeatures")
    skip_if_not_installed("SummarizedExperiment")

    # Build a tiny peptide assay
    set.seed(1)
    m_pep <- matrix(
        round(rnorm(6), 3),
        nrow = 3,
        dimnames = list(paste0("pep", 1:3), paste0("S", 1:2))
    )
    sa <- data.frame(
        FullRunName = colnames(m_pep),
        Lab = c("A", "A"),
        Condition = c("X", "Y"),
        row.names = colnames(m_pep),
        stringsAsFactors = FALSE
    )

    pbf <- ProBatchFeatures(
        data_matrix = m_pep,
        sample_annotation = sa,
        sample_id_col = "FullRunName",
        level = "peptide" # => "peptide::raw"
    )

    # Add a child assay with IDENTICAL rownames (1:1). Different pipeline.
    pbf2 <- pb_add_level(
        object = pbf,
        from = "peptide::raw",
        new_matrix = m_pep,
        to_level = "peptide",
        to_pipeline = "copy"
    )

    # The child exists
    expect_true("peptide::copy" %in% names(pbf2))

    # One-to-one link should be established (hits == nrow)
    al <- QFeatures::assayLink(pbf2, "peptide::copy")
    expect_s4_class(al, "AssayLink")
    expect_equal(length(al@hits), nrow(m_pep))

    # colData preserved and ordered
    se_from <- pbf2[["peptide::raw"]]
    se_to <- pbf2[["peptide::copy"]]
    expect_identical(
        rownames(colData(se_from)),
        rownames(colData(se_to))
    )

    # Log updated by pb_add_level
    log <- get_operation_log(pbf2)
    expect_true(nrow(log) >= 1L)
    expect_true(any(grepl("^add_level\\(peptide\\)_", as.character(log$step))))
})

test_that("pb_add_level: many-to-one linking (peptide -> protein) with map_strategy=first/longest (no splitting)", {
    skip_if_not_installed("QFeatures")
    skip_if_not_installed("SummarizedExperiment")

    # Peptide matrix (3 peptides x 2 samples)
    m_pep <- matrix(
        # fmt: skip
        c(
            10, 11,
            20, 21,
            30, 31
        ),
        nrow = 3,
        byrow = TRUE,
        dimnames = list(c("PEP1", "PEP2", "PEP3"), c("S1", "S2"))
    )
    sa <- data.frame(
        FullRunName = c("S1", "S2"),
        Lab = "LAB",
        Condition = c("C1", "C2"),
        row.names = c("S1", "S2"),
        stringsAsFactors = FALSE
    )
    pbf <- ProBatchFeatures(m_pep, sa, "FullRunName", level = "peptide")

    # Protein matrix (child rows are exact group strings)
    m_prot <- matrix(
        # fmt: skip
        c(
            100, 101,
            200, 201,
            300, 301,
            400, 401
        ),
        nrow = 4,
        byrow = TRUE,
        dimnames = list(c("A", "B", "BBB;B", "C"), c("S1", "S2"))
    )

    # Mapping: duplicates per parent possible; selection among EXACT child strings only
    map <- data.frame(
        Precursor.Id = c("PEP1", "PEP2", "PEP3", "PEP3", "PEP4"),
        Protein.Ids = c("A", "A", "B", "BBB;B", "A"),
        stringsAsFactors = FALSE
    )

    # -------- Strategy: first (PEP3 -> "B" because it's the first exact candidate)
    p_first <- pb_add_level(
        object = pbf,
        from = "peptide::raw",
        new_matrix = m_prot,
        to_level = "protein",
        mapping_df = map,
        from_id = "Precursor.Id",
        to_id = "Protein.Ids",
        map_strategy = "first"
    )
    rf <- rowData(p_first[["peptide::raw"]])$ProteinID
    expect_identical(unname(rf), c("A", "A", "B"))

    p_first_retry <- pb_add_level(
        object = p_first,
        from = "peptide::raw",
        new_matrix = m_prot,
        to_level = "protein",
        mapping_df = map,
        from_id = "Precursor.Id",
        to_id = "Protein.Ids",
        map_strategy = "first"
    )
    expect_identical(names(p_first_retry), names(p_first))
    expect_identical(
        nrow(get_operation_log(p_first_retry)),
        nrow(get_operation_log(p_first))
    )

    changed_map <- map[c(1L, 2L, 4L, 3L, 5L), , drop = FALSE]
    expect_error(
        pb_add_level(
            object = p_first,
            from = "peptide::raw",
            new_matrix = m_prot,
            to_level = "protein",
            mapping_df = changed_map,
            from_id = "Precursor.Id",
            to_id = "Protein.Ids",
            map_strategy = "first"
        ),
        "different parent or stable lineage origin"
    )

    al_first <- QFeatures::assayLink(p_first, "protein::raw")
    expect_s4_class(al_first, "AssayLink")
    expect_true(length(al_first@hits) >= 3L)

    # -------- Strategy: longest (PEP3 -> "BBB;B" : 2 proteins vs 1 in "B"; tie-breaks then by nchar, then order)
    p_longest <- pb_add_level(
        object = pbf,
        from = "peptide::raw",
        new_matrix = m_prot,
        to_level = "protein",
        mapping_df = map,
        from_id = "Precursor.Id",
        to_id = "Protein.Ids",
        map_strategy = "longest"
    )
    rl <- rowData(p_longest[["peptide::raw"]])$ProteinID
    expect_identical(unname(rl), c("A", "A", "BBB;B"))

    al_long <- QFeatures::assayLink(p_longest, "protein::raw")
    expect_s4_class(al_long, "AssayLink")
    expect_true(length(al_long@hits) >= 3L)

    # colData preserved in both
    expect_identical(
        rownames(colData(p_first[["peptide::raw"]])),
        rownames(colData(p_first[["protein::raw"]]))
    )
    expect_identical(
        rownames(colData(p_longest[["peptide::raw"]])),
        rownames(colData(p_longest[["protein::raw"]]))
    )
})

test_that("pb_add_level: map_strategy='as_is' errors on duplicate parents", {
    skip_if_not_installed("QFeatures")
    skip_if_not_installed("SummarizedExperiment")

    m_pep <- matrix(
        1,
        nrow = 2,
        ncol = 2,
        dimnames = list(c("PEP1", "PEP2"), c("S1", "S2"))
    )
    sa <- data.frame(
        FullRunName = c("S1", "S2"),
        Lab = "L",
        Condition = c("C1", "C2"),
        row.names = c("S1", "S2"),
        stringsAsFactors = FALSE
    )
    pbf <- ProBatchFeatures(m_pep, sa, "FullRunName", level = "peptide")

    m_prot <- matrix(
        1,
        nrow = 2,
        ncol = 2,
        dimnames = list(c("A", "B"), c("S1", "S2"))
    )
    # Duplicate mapping for PEP1 -> A and PEP1 -> B
    map_dup <- data.frame(
        Precursor.Id = c("PEP1", "PEP1", "PEP2"),
        Protein.Ids = c("A", "B", "A"),
        stringsAsFactors = FALSE
    )

    expect_error(
        pb_add_level(
            object = pbf,
            from = "peptide::raw",
            new_matrix = m_prot,
            to_level = "protein",
            mapping_df = map_dup,
            from_id = "Precursor.Id",
            to_id = "Protein.Ids",
            map_strategy = "as_is"
        ),
        "map_strategy='as_is'"
    )
})

test_that("addAssay colData conflict on DateTime is avoided by using object-level colData", {
    skip_if_not_installed("QFeatures")
    skip_if_not_installed("SummarizedExperiment")

    # synthetic data with POSIXct DateTime in colData
    m <- matrix(1:6, nrow = 3, dimnames = list(paste0("f", 1:3), c("S1", "S2")))
    dt <- as.POSIXct(
        c("2024-01-01 00:00:00", "2024-01-02 00:00:00"),
        tz = "UTC"
    )
    sa <- data.frame(
        FullRunName = c("S1", "S2"),
        DateTime = dt,
        Lab = "A",
        Condition = c("X", "Y"),
        row.names = c("S1", "S2"),
        stringsAsFactors = FALSE
    )

    pbf <- ProBatchFeatures(m, sa, "FullRunName", level = "feature") # feature::raw

    # First child assay with identical colData: ok
    se1 <- SummarizedExperiment(
        assays = list(intensity = m),
        colData = colData(pbf) # object-level colData (good)
    )
    pbf <- proBatch:::.pb_add_assay_with_link(
        pbf,
        se = se1,
        to = "feature::copy",
        from = "feature::raw"
    )
    expect_true(isTRUE(S4Vectors::metadata(pbf)$linked_last))

    # Now create a NEW assay but (intentionally) give it assay-level colData copy and mutate DateTime
    se2 <- SummarizedExperiment(
        assays = list(intensity = m),
        colData = colData(pbf[["feature::copy"]])
    )
    colData(se2)$DateTime[1] <- se2$DateTime[1] + 3600 # conflict

    colData(se2) <- colData(pbf)
    pbf2 <- proBatch:::.pb_add_assay_with_link(
        pbf,
        se = se2,
        to = "feature::copy2",
        from = "feature::copy"
    )
    expect_true(validObject(pbf2))
})

test_that(".pb_harmonize_colData accepts matching integer-like factors", {
    skip_if_not_installed("SummarizedExperiment")
    skip_if_not_installed("S4Vectors")

    sample_ids <- c("s1", "s2", "s3")
    mat <- matrix(
        1:6,
        nrow = 2,
        dimnames = list(c("f1", "f2"), sample_ids)
    )
    factor_cd <- S4Vectors::DataFrame(
        run_number = factor(c("1", "2", "3")),
        row.names = sample_ids
    )
    integer_cd <- S4Vectors::DataFrame(
        run_number = c(1L, 2L, 3L),
        row.names = sample_ids
    )
    factor_se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(intensity = mat),
        colData = factor_cd
    )
    integer_se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(intensity = mat + 10L),
        colData = integer_cd
    )

    harmonized <- proBatch:::.pb_harmonize_colData(
        factor_se,
        integer_se,
        from_assay = "factor"
    )
    reverse_harmonized <- proBatch:::.pb_harmonize_colData(
        integer_se,
        factor_se,
        from_assay = "integer"
    )

    expect_identical(colData(harmonized)$run_number, factor_cd$run_number)
    expect_identical(
        colData(reverse_harmonized)$run_number,
        integer_cd$run_number
    )

    colData(factor_se)$run_number <- factor(rep(NA_character_, 3L))
    colData(integer_se)$run_number <- rep(NA_integer_, 3L)
    missing_harmonized <- proBatch:::.pb_harmonize_colData(
        factor_se,
        integer_se,
        from_assay = "factor"
    )
    expect_true(is.factor(colData(missing_harmonized)$run_number))
    expect_true(all(is.na(colData(missing_harmonized)$run_number)))
})

test_that(".pb_harmonize_colData rejects different factor and numeric values", {
    skip_if_not_installed("SummarizedExperiment")
    skip_if_not_installed("S4Vectors")

    sample_ids <- c("s1", "s2", "s3")
    mat <- matrix(
        1:6,
        nrow = 2,
        dimnames = list(c("f1", "f2"), sample_ids)
    )
    object <- SummarizedExperiment::SummarizedExperiment(
        assays = list(intensity = mat),
        colData = S4Vectors::DataFrame(
            run_number = factor(c("1", "2", "3")),
            row.names = sample_ids
        )
    )
    incoming <- SummarizedExperiment::SummarizedExperiment(
        assays = list(intensity = mat + 10L),
        colData = S4Vectors::DataFrame(
            run_number = c(1, 20, 3),
            row.names = sample_ids
        )
    )

    expect_error(
        proBatch:::.pb_harmonize_colData(
            object,
            incoming,
            from_assay = "factor"
        ),
        "Conflicting colData values in columns: run_number",
        fixed = TRUE
    )

    colData(object)$run_number <- factor(c("1", "not numeric", "3"))
    expect_error(
        proBatch:::.pb_harmonize_colData(
            object,
            incoming,
            from_assay = "factor"
        ),
        "Conflicting colData values in columns: run_number",
        fixed = TRUE
    )
})

test_that(".pb_add_assay_with_link links 1:1 even if row order differs", {
    skip_if_not_installed("QFeatures")
    skip_if_not_installed("SummarizedExperiment")

    m <- matrix(
        runif(6),
        nrow = 3,
        dimnames = list(paste0("f", 1:3), c("S1", "S2"))
    )
    sa <- data.frame(FullRunName = c("S1", "S2"), row.names = c("S1", "S2"))
    pbf <- ProBatchFeatures(m, sa, "FullRunName", name = "raw")

    m2 <- m[sample(rownames(m)), ] # shuffled rows
    se2 <- SummarizedExperiment(
        assays = list(intensity = m2),
        colData = colData(pbf)
    )
    pbf2 <- proBatch:::.pb_add_assay_with_link(
        pbf,
        se = se2,
        to = "feature::copy",
        from = "feature::raw"
    )
    expect_true(isTRUE(metadata(pbf2)$linked_last))
})

test_that("pb_add_level preserves object-level colData and avoids conflicts", {
    skip_if_not_installed("QFeatures")
    skip_if_not_installed("SummarizedExperiment")

    m_pep <- matrix(
        runif(6),
        nrow = 3,
        dimnames = list(paste0("PEP", 1:3), c("S1", "S2"))
    )
    dt <- as.POSIXct(
        c("2024-06-01 08:00:00", "2024-06-01 08:10:00"),
        tz = "UTC"
    )
    sa <- data.frame(FullRunName = c("S1", "S2"), row.names = c("S1", "S2"))
    pbf <- ProBatchFeatures(m_pep, sa, "FullRunName", level = "peptide") # peptide::raw

    # protein matrix and mapping (many-to-one)
    m_prot <- matrix(
        runif(6),
        nrow = 3,
        dimnames = list(c("A", "B", "C"), c("S1", "S2"))
    )
    map <- data.frame(
        Precursor.Id = rownames(m_pep),
        Protein.Ids = c("A", "A", "B")
    )
    pbf2 <- pb_add_level(
        object = pbf,
        from = "peptide::raw",
        new_matrix = m_prot,
        to_level = "protein",
        mapping_df = map,
        from_id = "Precursor.Id",
        to_id = "Protein.Ids",
        map_strategy = "first"
    )
    expect_true(validObject(pbf2))
    expect_true("protein::raw" %in% names(pbf2))
    # identical colData across assays
    expect_identical(
        rownames(colData(pbf2)),
        rownames(colData(pbf2[["protein::raw"]]))
    )
})

test_that("pb_add_level errors if any parent (from) is missing in mapping_df", {
    skip_if_not_installed("QFeatures")
    skip_if_not_installed("SummarizedExperiment")

    m_pep <- matrix(
        1,
        nrow = 2,
        ncol = 2,
        dimnames = list(c("PEP1", "PEP2"), c("S1", "S2"))
    )
    sa <- data.frame(FullRunName = c("S1", "S2"), row.names = c("S1", "S2"))
    pbf <- ProBatchFeatures(m_pep, sa, "FullRunName", level = "peptide")

    m_prot <- matrix(1, nrow = 1, ncol = 2, dimnames = list("A", c("S1", "S2")))
    # Only PEP1 mapped; PEP2 missing
    map <- data.frame(
        Precursor.Id = "PEP1",
        Protein.Ids = "A",
        stringsAsFactors = FALSE
    )

    expect_error(
        pb_add_level(
            object = pbf,
            from = "peptide::raw",
            new_matrix = m_prot,
            to_level = "protein",
            mapping_df = map,
            from_id = "Precursor.Id",
            to_id = "Protein.Ids",
            map_strategy = "as_is"
        ),
        "Mapping incomplete|parent IDs.*no mapping"
    )
})

test_that("pb_add_level errors when selection leaves NA parents (no exact child match)", {
    skip_if_not_installed("QFeatures")
    skip_if_not_installed("SummarizedExperiment")

    m_pep <- matrix(
        1,
        nrow = 1,
        ncol = 2,
        dimnames = list("PEP1", c("S1", "S2"))
    )
    sa <- data.frame(FullRunName = c("S1", "S2"), row.names = c("S1", "S2"))
    pbf <- ProBatchFeatures(m_pep, sa, "FullRunName", level = "peptide")

    m_prot <- matrix(1, nrow = 1, ncol = 2, dimnames = list("A", c("S1", "S2")))
    # Map to non-existing child "Z" (not in r_to), so no exact match remains
    map <- data.frame(
        Precursor.Id = "PEP1",
        Protein.Ids = "Z",
        stringsAsFactors = FALSE
    )

    expect_error(
        pb_add_level(
            object = pbf,
            from = "peptide::raw",
            new_matrix = m_prot,
            to_level = "protein",
            mapping_df = map,
            from_id = "Precursor.Id",
            to_id = "Protein.Ids",
            map_strategy = "first" # or "longest" — both should fail here
        ),
        "no exact match|have no exact match|Linking failed"
    )
})

test_that("show() lists global and level-specific pipelines", {
    skip_if_not_installed("QFeatures")
    skip_if_not_installed("SummarizedExperiment")

    m_pep <- matrix(
        1:6,
        nrow = 3,
        dimnames = list(paste0("p", 1:3), c("S1", "S2"))
    )
    sa <- data.frame(
        FullRunName = c("S1", "S2"),
        row.names = c("S1", "S2"),
        stringsAsFactors = FALSE
    )
    pbf <- ProBatchFeatures(m_pep, sa, "FullRunName", level = "peptide")

    m_prot <- matrix(
        c(10, 11, 20, 21),
        nrow = 2,
        dimnames = list(paste0("prot", 1:2), c("S1", "S2"))
    )
    map <- data.frame(
        Precursor.Id = c("p1", "p2", "p3"),
        Protein.Ids = c("prot1", "prot1", "prot2"),
        stringsAsFactors = FALSE
    )
    pbf <- pb_add_level(
        object = pbf,
        from = "peptide::raw",
        new_matrix = m_prot,
        to_level = "protein",
        mapping_df = map,
        from_id = "Precursor.Id",
        to_id = "Protein.Ids",
        map_strategy = "first"
    )

    pbf <- pb_transform(
        pbf,
        from = "peptide::raw",
        steps = "log2",
        store_fast_steps = TRUE
    )
    pbf <- pb_transform(
        pbf,
        from = "protein::raw",
        steps = "log2",
        store_fast_steps = TRUE
    )

    out <- paste(capture.output(show(pbf)), collapse = "\n")
    expect_match(out, "add_level\\(protein\\)_byVar")
    expect_match(out, "peptide: log2_on_raw")
    expect_match(out, "protein: log2_on_raw")
})

test_that("pb_assay_matrix and pb_as_long compute fast logged assays on demand", {
    skip_if_not_installed("QFeatures")
    skip_if_not_installed("SummarizedExperiment")

    mat <- matrix(
        c(10, 20, 30, 40),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )
    sa <- data.frame(
        Sample = c("s1", "s2"),
        row.names = c("s1", "s2"),
        stringsAsFactors = FALSE
    )
    pbf <- ProBatchFeatures(
        mat,
        sa,
        sample_id_col = "Sample",
        level = "peptide"
    )

    pbf <- log_transform_dm(
        pbf,
        log_base = 2,
        offset = 1,
        pbf_name = "peptide::raw"
    )

    expect_false("peptide::log2_on_raw" %in% names(pbf))

    base_mat <- assay(pbf[["peptide::raw"]], "intensity")
    expected <- log_transform_dm.default(base_mat, log_base = 2, offset = 1)

    resolved <- pb_assay_matrix(pbf, "peptide::log2_on_raw")
    expect_equal(resolved, expected)
    expect_equal(
        pb_as_wide(pbf, assay = "peptide::log2_on_raw"),
        expected
    )

    long_fast <- pb_as_long(
        pbf,
        feature_id_col = "Feature",
        sample_id_col = "Sample",
        measure_col = "Intensity",
        pbf_name = "peptide::log2_on_raw"
    )
    manual_long <- matrix_to_long(
        data_matrix = expected,
        sample_annotation = as.data.frame(colData(pbf[["peptide::raw"]])),
        feature_id_col = "Feature",
        measure_col = "Intensity",
        sample_id_col = "Sample"
    )

    ord <- order(long_fast$Feature, long_fast$Sample)
    expect_equal(long_fast[ord, ], manual_long[ord, ], ignore_attr = TRUE)
})

test_that("as_ProBatchFeatures wraps single-assay QFeatures with renaming", {
    skip_if_not_installed("QFeatures")

    pb_test_load_example_data()

    sample_order <- match(
        colnames(example_proteome_matrix),
        example_sample_annotation$FullRunName
    )
    expect_false(anyNA(sample_order))
    cd <- S4Vectors::DataFrame(
        example_sample_annotation[sample_order, , drop = FALSE]
    )
    rownames(cd) <- example_sample_annotation$FullRunName[sample_order]

    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(intensity = example_proteome_matrix),
        colData = cd
    )

    qf <- QFeatures::QFeatures(
        experiments = list(peptideRaw = se),
        colData = cd
    )

    pbf <- as_ProBatchFeatures(qf, level = "peptide")

    expect_s4_class(pbf, "ProBatchFeatures")
    expect_true(validObject(pbf))
    expect_identical(names(pbf), "peptide::raw")
    expect_identical(pb_current_assay(pbf), "peptide::raw")
    expect_identical(get_chain(pbf), character())
    expect_identical(nrow(get_operation_log(pbf)), 0L)
    expect_equal(
        pb_assay_matrix(pbf),
        as.matrix(SummarizedExperiment::assay(qf[[1]])),
        ignore_attr = TRUE
    )
    cd_pbf <- as.data.frame(colData(pbf))
    cd_qf <- as.data.frame(colData(qf))
    expect_equal(cd_pbf[names(cd_qf)], cd_qf, ignore_attr = TRUE)
    expect_true("sample_id" %in% names(cd_pbf))
    expect_identical(
        cd_pbf$sample_id,
        rownames(SummarizedExperiment::colData(qf))
    )

    qf2 <- QFeatures::QFeatures(
        experiments = list(peptideRaw = se),
        colData = cd
    )
    pbf2 <- as_ProBatchFeatures(qf2, level = "peptide", pipeline = "custom")
    expect_identical(names(pbf2), "peptide::custom")
})

test_that("as_ProBatchFeatures warns on multi-assay naming mismatches", {
    skip_if_not_installed("QFeatures")

    pb_test_load_example_data()

    sample_order <- match(
        colnames(example_proteome_matrix),
        example_sample_annotation$FullRunName
    )
    expect_false(anyNA(sample_order))
    cd <- S4Vectors::DataFrame(
        example_sample_annotation[sample_order, , drop = FALSE]
    )
    rownames(cd) <- example_sample_annotation$FullRunName[sample_order]

    se1 <- SummarizedExperiment::SummarizedExperiment(
        assays = list(intensity = example_proteome_matrix),
        colData = cd
    )
    se2 <- SummarizedExperiment::SummarizedExperiment(
        assays = list(intensity = example_proteome_matrix),
        colData = cd
    )

    qf_multi <- QFeatures::QFeatures(
        experiments = list(peptideRaw = se1, proteinNorm = se2),
        colData = cd
    )

    expect_warning(
        as_ProBatchFeatures(qf_multi),
        "Some assay names do not follow"
    )
})


test_that("pb_step_target_name follows the existing pipeline naming rules", {
    expect_identical(
        pb_step_target_name("feature::raw", "log2"),
        "feature::log2_on_raw"
    )
    expect_identical(
        pb_step_target_name("peptide::medianNorm_on_log2_on_raw", "adjust"),
        "peptide::adjust_on_medianNorm_on_log2_on_raw"
    )
    expect_identical(
        pb_step_target_name(
            "peptide::medianNorm_on_log2_on_raw",
            "adjust",
            new_level = "protein"
        ),
        "protein::adjust_on_medianNorm_on_log2_on_raw"
    )
    expect_identical(
        pb_step_target_name("feature::raw_on_", "adjust"),
        "feature::adjust_on_raw"
    )
    expect_identical(
        pb_step_target_name("feature::raw", "custom::step", new_level = "a::b"),
        "a::b::custom::step_on_raw"
    )
})

test_that("pb_step_target_name validates scalar arguments and source names", {
    invalid <- list(
        NULL,
        character(),
        "",
        NA_character_,
        1L,
        TRUE,
        c("a", "b"),
        factor("feature::raw"),
        list("feature::raw")
    )
    for (value in invalid) {
        expect_error(pb_step_target_name(value, "copy"), "Assay name")
        expect_error(pb_step_target_name("feature::raw", value), "step")
    }
    for (value in invalid[-1L]) {
        expect_error(
            pb_step_target_name("feature::raw", "copy", new_level = value),
            "new_level"
        )
    }
    for (from in c("raw", "::raw", "feature::", "feature::raw::extra")) {
        expect_error(pb_step_target_name(from, "copy"), "<level>::<pipeline>")
    }
    expect_identical(
        pb_step_target_name("feature::raw", "copy", new_level = NULL),
        "feature::copy_on_raw"
    )
})

test_that("pb_step_target_name preserves literal steps without registry changes", {
    provider <- "proBatchTargetNameProvider"
    canonical <- "target_name_canonical"
    alias <- "target-name-alias"
    unregistered <- "target_name_unregistered"
    on.exit(pb_unregister_steps(provider, steps = canonical), add = TRUE)
    pb_register_step(
        canonical,
        function(x) stop("Prediction must not invoke a provider."),
        package = provider,
        aliases = alias
    )
    before <- pb_list_steps(details = TRUE)
    expect_false(pb_has_step(alias, available = TRUE))
    expect_false(pb_has_step(unregistered))

    expect_identical(
        pb_step_target_name("feature::raw", alias),
        "feature::target-name-alias_on_raw"
    )
    expected <- "feature::target_name_unregistered_on_raw"
    expect_identical(
        pb_step_target_name("feature::raw", unregistered),
        expected
    )
    expect_identical(
        pb_step_target_name("feature::raw", unregistered),
        expected
    )
    expect_false(pb_has_step(unregistered))
    expect_identical(pb_list_steps(details = TRUE), before)
})

test_that("pb_step_target_name agrees with transform and materialization targets", {
    provider <- "testthat"
    canonical <- "target_name_identity"
    alias <- "target-name-copy"
    on.exit(pb_unregister_steps(provider, steps = canonical), add = TRUE)
    pb_register_step(
        canonical,
        function(x) x + 1,
        package = provider,
        aliases = alias
    )
    input <- matrix(
        seq_len(4),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("S1", "S2"))
    )
    result <- pb_step_result(input + 1)
    sources <- c(
        "peptide::raw",
        "peptide::medianNorm_on_log2_on_raw",
        "peptide::raw_on_"
    )
    for (from in sources) {
        object <- ProBatchFeatures(input, name = from)
        predicted <- pb_step_target_name(from, alias)
        transformed <- pb_transform(
            object,
            from = from,
            steps = alias,
            backend = "memory"
        )
        materialized <- pb_materialize_step_result(
            object,
            from = from,
            step = alias,
            result = result,
            backend = "memory"
        )
        for (updated in list(transformed, materialized)) {
            expect_identical(pb_current_assay(updated), predicted)
            expect_identical(get_operation_log(updated)$to, predicted)
        }
    }

    predicted <- pb_step_target_name(from, alias, new_level = "protein")
    transformed <- pb_transform(
        object,
        from = from,
        steps = alias,
        level = "protein",
        backend = "memory"
    )
    explicit_transform <- pb_transform(
        object,
        from = from,
        steps = alias,
        final_name = predicted,
        backend = "memory"
    )
    explicit_materialization <- pb_materialize_step_result(
        object,
        from = from,
        step = alias,
        result = result,
        final_name = predicted,
        backend = "memory"
    )
    updates <- list(transformed, explicit_transform, explicit_materialization)
    for (updated in updates) {
        expect_identical(pb_current_assay(updated), predicted)
        expect_identical(get_operation_log(updated)$to, predicted)
    }
})

test_that("pb_transform honors final_name without colliding with pipeline-derived assay", {
    pb_test_load_example_data()

    pbf <- ProBatchFeatures(
        data_matrix = example_proteome_matrix,
        sample_annotation = example_sample_annotation,
        sample_id_col = "FullRunName",
        name = "raw"
    )

    pbf <- pb_transform(
        pbf,
        from = "feature::raw",
        steps = "log2",
        store_fast_steps = TRUE
    )

    pbf <- pb_transform(
        pbf,
        from = "feature::log2_on_raw",
        steps = "medianNorm",
        params_list = list(list(
            sample_annotation = example_sample_annotation,
            sample_id_col = "FullRunName"
        ))
    )

    expect_true("feature::medianNorm_on_log2_on_raw" %in% names(pbf))

    suppressWarnings(
        pbf <- pb_transform(
            pbf,
            from = "feature::log2_on_raw",
            steps = "medianNorm",
            final_name = "feature::medianNorm_zeroNA",
            params_list = list(list(
                sample_annotation = example_sample_annotation,
                sample_id_col = "FullRunName",
                fill_the_missing = 0
            ))
        )
    )

    expect_true("feature::medianNorm_on_log2_on_raw" %in% names(pbf))
    expect_true("feature::medianNorm_zeroNA" %in% names(pbf))
})

test_that("pb_transform materializes explicitly named final log assays", {
    m <- matrix(
        c(100, 200, 300, 400, 500, 600),
        nrow = 3,
        dimnames = list(paste0("P", 1:3), paste0("S", 1:2))
    )
    sa <- data.frame(
        file = c("S1", "S2"),
        row.names = c("S1", "S2")
    )
    pbf <- ProBatchFeatures(
        m,
        sa,
        sample_id_col = "file",
        level = "PGs"
    )

    final_name <- "PGs::log2_on_raw"
    transformed <- pb_transform(
        pbf,
        from = "PGs::raw",
        steps = "log2",
        params_list = list(list(log_base = 2, offset = 1)),
        final_name = final_name
    )

    expect_true("PGs::raw" %in% names(transformed))
    expect_true(final_name %in% names(transformed))
    expect_true(validObject(transformed))
    expect_true(isTRUE(S4Vectors::metadata(transformed)$linked_last))
    expect_equal(pb_assay_matrix(transformed, "PGs::raw"), m)
    expect_equal(
        pb_assay_matrix(transformed, final_name),
        log2(m + 1),
        tolerance = 1e-6
    )

    operation_log <- get_operation_log(transformed)
    expect_identical(tail(as.character(operation_log$from), 1), "PGs::raw")
    expect_identical(tail(as.character(operation_log$to), 1), final_name)
    expect_identical(get_chain(transformed, assay = final_name), "log2")
    expect_identical(pb_pipeline_name(transformed, final_name), "log2_on_raw")

    aliased <- pb_transform(
        pbf,
        from = "PGs::raw",
        steps = "log2",
        final_name = "PGs::custom"
    )
    expect_identical(get_chain(aliased, assay = "PGs::custom"), "log2")
    expect_identical(pb_pipeline_name(aliased, "PGs::custom"), "log2_on_raw")

    expect_equal(
        pb_eval(
            pbf,
            from = "PGs::raw",
            steps = "log",
            params_list = list(list(base = 10, pseudo = 2))
        ),
        log(m + 2, base = 10)
    )
    expect_equal(
        pb_eval(
            pbf,
            from = "PGs::raw",
            steps = "log",
            params_list = list(list(10, 2))
        ),
        log(m + 2, base = 10)
    )
    expect_equal(
        pb_eval(
            pbf,
            from = "PGs::raw",
            steps = "log2",
            params_list = list(list(2))
        ),
        log2(m + 2)
    )
})

test_that("pb_transform validates explicit final assay names", {
    m <- matrix(
        1:4,
        nrow = 2,
        dimnames = list(paste0("P", 1:2), paste0("S", 1:2))
    )
    sa <- data.frame(
        file = colnames(m),
        row.names = colnames(m)
    )
    pbf <- ProBatchFeatures(
        m,
        sa,
        sample_id_col = "file",
        level = "PGs"
    )

    expect_error(
        pb_transform(
            pbf,
            from = "PGs::raw",
            steps = "log2",
            final_name = "malformed"
        ),
        "must use the '<level>::<pipeline>' form",
        fixed = TRUE
    )
    expect_error(
        pb_transform(
            pbf,
            from = "PGs::raw",
            steps = "log2",
            final_name = "PGs::custom::"
        ),
        "must use the '<level>::<pipeline>' form",
        fixed = TRUE
    )
    expect_error(
        pb_transform(
            pbf,
            from = "PGs::raw",
            steps = "log2",
            final_name = "PGs::raw"
        ),
        "`final_name` conflicts with the source assay",
        fixed = TRUE
    )
})

test_that("provider aliases log canonical identity and replay strictly", {
    provider <- "testthat"
    alternate_provider <- "stats"
    canonical <- "pbf_fake_provider_step"
    alias <- "PBF-fake-provider"
    pb_unregister_steps(provider)
    pb_unregister_steps(alternate_provider)
    on.exit(
        {
            pb_unregister_steps(provider)
            pb_unregister_steps(alternate_provider)
        },
        add = TRUE
    )

    provider_step <- function(data_matrix, sample_annotation, increment = 1) {
        expect_identical(
            rownames(sample_annotation),
            colnames(data_matrix)
        )
        data_matrix + increment
    }
    register_fake_provider <- function(package = provider) {
        pb_register_step(
            name = canonical,
            fun = provider_step,
            package = package,
            kind = "transform",
            requires = "utils",
            aliases = alias,
            label = "In-package fake provider"
        )
    }
    register_fake_provider()

    input <- matrix(
        seq_len(6),
        nrow = 3,
        dimnames = list(paste0("f", 1:3), c("s1", "s2"))
    )
    annotation <- data.frame(
        FullRunName = rev(colnames(input)),
        batch = c("B", "A"),
        row.names = rev(colnames(input)),
        stringsAsFactors = FALSE
    )
    object <- ProBatchFeatures(
        input,
        annotation,
        sample_id_col = "FullRunName",
        name = "raw"
    )

    transformed <- pb_transform(
        object,
        from = "feature::raw",
        steps = c(alias, "log2"),
        fast_steps = c(alias, "log2"),
        store_fast_steps = FALSE
    )
    operation_log <- get_operation_log(transformed)
    provider_entry <- operation_log[1L, , drop = FALSE]
    provider_target <- as.character(provider_entry$to[[1L]])

    expect_false(provider_target %in% names(transformed))
    expect_identical(as.character(provider_entry$step[[1L]]), alias)
    expect_identical(as.character(provider_entry$fun[[1L]]), canonical)
    expect_identical(as.character(provider_entry$pkg[[1L]]), provider)
    expect_false(
        "sample_annotation" %in% names(provider_entry$params[[1L]])
    )
    expect_identical(
        suppressMessages(pb_assay_matrix(transformed, provider_target)),
        input + 1
    )
    expect_identical(
        pb_eval(object, from = "feature::raw", steps = alias),
        input + 1
    )

    pb_unregister_steps(provider)
    expect_error(
        suppressMessages(pb_assay_matrix(transformed, provider_target)),
        "recorded from provider 'testthat'.*not registered"
    )

    register_fake_provider(alternate_provider)
    expect_error(
        suppressMessages(pb_assay_matrix(transformed, provider_target)),
        "not recorded provider 'testthat'"
    )
    pb_unregister_steps(alternate_provider)

    register_fake_provider()
    expect_identical(
        suppressMessages(pb_assay_matrix(transformed, provider_target)),
        input + 1
    )

    explicit_annotation <- as.data.frame(colData(object[["feature::raw"]]))
    explicit_annotation <- explicit_annotation[
        rev(seq_len(nrow(explicit_annotation))),
        ,
        drop = FALSE
    ]
    explicit <- pb_transform(
        object,
        from = "feature::raw",
        steps = alias,
        params_list = list(list(
            sample_annotation = explicit_annotation
        )),
        final_name = "feature::explicit_annotation"
    )
    explicit_log <- get_operation_log(explicit)
    expect_true(
        "sample_annotation" %in%
            names(explicit_log$params[[nrow(explicit_log)]])
    )
    expect_identical(
        rownames(explicit_log$params[[nrow(explicit_log)]]$sample_annotation),
        rev(colnames(input))
    )
})

test_that("structured provider results store artifacts only when materialized", {
    provider <- "testthat"
    canonical <- "pbf_structured_provider_step"
    alias <- "PBF-structured-provider"
    pb_unregister_steps(provider)
    on.exit(pb_unregister_steps(provider), add = TRUE)

    artifacts <- list(
        model = list(converged = TRUE),
        scores = c(0.25, 0.75)
    )
    structured_step <- function(data_matrix, sample_annotation = NULL) {
        pb_step_result(data_matrix * 2, artifacts = artifacts)
    }
    pb_register_step(
        name = canonical,
        fun = structured_step,
        package = provider,
        aliases = alias,
        label = "Structured fake provider"
    )

    input <- matrix(
        seq_len(6),
        nrow = 3,
        dimnames = list(paste0("f", 1:3), c("s1", "s2"))
    )
    annotation <- data.frame(
        FullRunName = colnames(input),
        row.names = colnames(input),
        stringsAsFactors = FALSE
    )
    object <- ProBatchFeatures(
        input,
        annotation,
        sample_id_col = "FullRunName",
        name = "raw"
    )

    transformed <- pb_transform(
        object,
        from = "feature::raw",
        steps = alias
    )
    target <- paste0("feature::", alias, "_on_raw")
    expect_true(target %in% names(transformed))
    expect_identical(pb_assay_matrix(transformed, target), input * 2)
    expect_identical(
        S4Vectors::metadata(transformed[[target]])$pb_step_artifacts,
        artifacts
    )
    operation_log <- get_operation_log(transformed)
    expect_identical(tail(as.character(operation_log$fun), 1L), canonical)
    expect_identical(tail(as.character(operation_log$pkg), 1L), provider)
    expect_false(
        "sample_annotation" %in%
            names(operation_log$params[[nrow(operation_log)]])
    )

    retried <- pb_transform(
        transformed,
        from = "feature::raw",
        steps = alias
    )
    expect_identical(names(retried), names(transformed))
    expect_identical(
        nrow(get_operation_log(retried)),
        nrow(operation_log)
    )
    expect_identical(
        S4Vectors::metadata(retried[[target]])$pb_step_artifacts,
        artifacts
    )
    expect_identical(
        pb_eval(object, from = "feature::raw", steps = alias),
        input * 2
    )

    virtual <- pb_transform(
        object,
        from = "feature::raw",
        steps = c(alias, "log2"),
        fast_steps = c(alias, "log2"),
        store_fast_steps = FALSE
    )
    virtual_target <- as.character(get_operation_log(virtual)$to[[1L]])
    expect_false(virtual_target %in% names(virtual))
    expect_identical(
        suppressMessages(pb_assay_matrix(virtual, virtual_target)),
        input * 2
    )
})

test_that("pipeline steps reject reordered or incomplete sample axes", {
    input <- matrix(
        seq_len(6),
        nrow = 3,
        dimnames = list(paste0("f", 1:3), c("s1", "s2"))
    )
    annotation <- data.frame(
        FullRunName = colnames(input),
        row.names = colnames(input)
    )
    object <- ProBatchFeatures(
        input,
        annotation,
        sample_id_col = "FullRunName",
        name = "raw"
    )
    reorder_samples <- function(data_matrix) {
        data_matrix[, rev(seq_len(ncol(data_matrix))), drop = FALSE]
    }
    drop_sample <- function(data_matrix) {
        data_matrix[, 1L, drop = FALSE]
    }

    expect_error(
        pb_eval(
            object,
            from = "feature::raw",
            steps = "reorder",
            funs = list(reorder_samples)
        ),
        "preserve input feature and sample order"
    )
    expect_error(
        pb_transform(
            object,
            from = "feature::raw",
            steps = "drop",
            funs = list(drop_sample)
        ),
        "preserve every input sample"
    )
})

test_that("legacy Core replay ignores unrelated registry ownership", {
    provider <- "stats"
    pb_unregister_steps(provider)
    on.exit(pb_unregister_steps(provider), add = TRUE)
    pb_register_step(
        "identity",
        function(data_matrix) data_matrix + 100,
        package = provider
    )

    input <- matrix(
        seq_len(4),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )
    annotation <- data.frame(
        FullRunName = colnames(input),
        row.names = colnames(input)
    )
    object <- ProBatchFeatures(
        input,
        annotation,
        sample_id_col = "FullRunName",
        name = "raw"
    )
    target <- "feature::legacy_identity"
    object <- proBatch:::.pb_add_log_entry(
        object,
        step = "copy",
        fun = "identity",
        from = "feature::raw",
        to = target,
        params = list(),
        pkg = "proBatch"
    )

    expect_identical(
        suppressMessages(pb_assay_matrix(object, target)),
        input
    )
})

test_that("ordinary registrations retain NA provider identity in replay", {
    canonical <- "pbf_ordinary_provider_step"
    alias <- "PBF-ordinary-provider"
    records <- proBatch:::.pb_step_records
    aliases <- proBatch:::.pb_step_aliases
    cleanup <- function() {
        if (exists(alias, envir = aliases, inherits = FALSE)) {
            rm(list = alias, envir = aliases)
        }
        if (exists(canonical, envir = records, inherits = FALSE)) {
            rm(list = canonical, envir = records)
        }
    }
    cleanup()
    on.exit(cleanup(), add = TRUE)

    ordinary_environment <- new.env(parent = baseenv())
    ordinary_step <- eval(
        quote(function(data_matrix, sample_annotation) {
            if (
                !identical(
                    rownames(sample_annotation),
                    colnames(data_matrix)
                )
            ) {
                stop("sample annotation was not aligned")
            }
            data_matrix + 3
        }),
        envir = ordinary_environment
    )
    pb_register_step(
        canonical,
        ordinary_step,
        aliases = alias,
        label = "Ordinary fake provider"
    )

    input <- matrix(
        seq_len(4),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )
    annotation <- data.frame(
        FullRunName = rev(colnames(input)),
        row.names = rev(colnames(input))
    )
    object <- ProBatchFeatures(
        input,
        annotation,
        sample_id_col = "FullRunName",
        name = "raw"
    )
    virtual <- pb_transform(
        object,
        from = "feature::raw",
        steps = c(alias, "log2"),
        fast_steps = c(alias, "log2"),
        store_fast_steps = FALSE
    )
    operation_log <- get_operation_log(virtual)
    target <- as.character(operation_log$to[[1L]])

    expect_identical(as.character(operation_log$step[[1L]]), alias)
    expect_identical(as.character(operation_log$fun[[1L]]), canonical)
    expect_true(is.na(operation_log$pkg[[1L]]))
    expect_false(
        "sample_annotation" %in% names(operation_log$params[[1L]])
    )
    expect_identical(
        suppressMessages(pb_assay_matrix(virtual, target)),
        input + 3
    )
})
