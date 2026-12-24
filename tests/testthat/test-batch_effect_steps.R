test_that("pb_transform applies combat step via registry", {
    pb_test_load_example_data()

    batch1_ids <- head(
        example_sample_annotation$FullRunName[
            example_sample_annotation$MS_batch == "Batch_1"
        ],
        4
    )
    batch2_ids <- head(
        example_sample_annotation$FullRunName[
            example_sample_annotation$MS_batch == "Batch_2"
        ],
        4
    )
    sample_ids <- unique(c(batch1_ids, batch2_ids))
    sample_ids <- sample_ids[!is.na(sample_ids)]

    expect_gt(length(sample_ids), 4L)

    sample_ann <- example_sample_annotation[
        match(sample_ids, example_sample_annotation$FullRunName),
        ,
        drop = FALSE
    ]

    feature_ids <- head(rownames(example_proteome_matrix), 6)
    sub_matrix <- example_proteome_matrix[feature_ids, sample_ids, drop = FALSE]

    pbf <- ProBatchFeatures(
        data_matrix = sub_matrix,
        sample_annotation = sample_ann,
        sample_id_col = "FullRunName",
        name = "raw"
    )

    params <- list(
        sample_annotation = as.data.frame(colData(pbf)),
        batch_col = "MS_batch",
        sample_id_col = "FullRunName",
        par.prior = TRUE,
        fill_the_missing = "error"
    )

    pbf2 <- pb_transform(
        pbf,
        from = "feature::raw",
        steps = "combat",
        params_list = list(params)
    )

    expect_true("feature::combat_on_raw" %in% names(pbf2))

    log <- get_operation_log(pbf2)
    combat_idx <- which(as.character(log$step) == "combat")
    expect_gt(length(combat_idx), 0L)
    combat_entry <- log[combat_idx[length(combat_idx)], , drop = FALSE]
    expect_identical(as.character(combat_entry$from), "feature::raw")
    expect_identical(as.character(combat_entry$to), "feature::combat_on_raw")
    expect_equal(combat_entry$params[[1]]$batch_col, "MS_batch")

    m_raw <- pb_assay_matrix(pbf, "feature::raw")
    m_combat <- pb_assay_matrix(pbf2, "feature::combat_on_raw")
    expect_equal(dim(m_combat), dim(m_raw))
    expect_gt(sum(abs(m_combat - m_raw)), 0)
})

test_that("pb_transform applies limmaRBE step via registry", {
    pb_test_load_example_data()

    batch_ids <- example_sample_annotation$FullRunName[
        example_sample_annotation$MS_batch %in% c("Batch_1", "Batch_2")
    ]
    sample_ids <- unique(batch_ids)
    sample_ids <- sample_ids[!is.na(sample_ids)]

    sample_ann <- example_sample_annotation[
        match(sample_ids, example_sample_annotation$FullRunName),
        ,
        drop = FALSE
    ]

    sub_matrix <- example_proteome_matrix[, sample_ids, drop = FALSE]
    # drop rows with NAs
    sub_matrix <- sub_matrix[complete.cases(sub_matrix), , drop = FALSE]

    pbf <- ProBatchFeatures(
        data_matrix = sub_matrix,
        sample_annotation = sample_ann,
        sample_id_col = "FullRunName",
        name = "raw"
    )

    params <- list(
        sample_annotation = as.data.frame(colData(pbf)),
        batch_col = "MS_batch",
        covariates_cols = c("Diet", "Sex"),
        fill_the_missing = "error"
    )

    pbf2 <- pb_transform(
        pbf,
        from = "feature::raw",
        steps = "limmaRBE",
        params_list = list(params)
    )

    expect_true("feature::limmaRBE_on_raw" %in% names(pbf2))

    log <- get_operation_log(pbf2)
    limma_idx <- which(as.character(log$step) == "limmaRBE")
    expect_gt(length(limma_idx), 0L)
    limma_entry <- log[limma_idx[length(limma_idx)], , drop = FALSE]
    expect_identical(as.character(limma_entry$from), "feature::raw")
    expect_identical(as.character(limma_entry$to), "feature::limmaRBE_on_raw")
    expect_equal(limma_entry$params[[1]]$covariates_cols, c("Diet", "Sex"))

    m_raw <- pb_assay_matrix(pbf, "feature::raw")
    m_limma <- pb_assay_matrix(pbf2, "feature::limmaRBE_on_raw")
    expect_equal(dim(m_limma), dim(m_raw))
    expect_gt(sum(abs(m_limma - m_raw), na.rm = TRUE), 0)
})

pb_test_limma_details_fixture <- function() {
    samples <- paste0("s", seq_len(8))
    input <- matrix(
        cos(seq_len(32)) + seq_len(32) / 4,
        nrow = 4,
        dimnames = list(paste0("f", seq_len(4)), samples)
    )
    input["f2", "s1"] <- NA_real_
    # f4 is observed in batch b1 only, so its batch effect is not estimable.
    input["f4", samples[5:8]] <- NA_real_
    annotation <- data.frame(
        FullRunName = samples,
        MS_batch = factor(rep(c("b1", "b2"), each = 4)),
        condition = factor(rep(c("C", "D"), 4)),
        row.names = samples
    )
    list(
        input = input,
        annotation = annotation,
        object = ProBatchFeatures(
            data_matrix = input,
            sample_annotation = annotation,
            sample_id_col = "FullRunName",
            name = "raw"
        ),
        params = list(
            batch_col = "MS_batch",
            covariates_cols = "condition",
            fill_the_missing = "drop_features",
            details = TRUE
        ),
        target = "feature::limmaRBE_on_raw"
    )
}

# drop_features removes f2 and f4 with this warning.
pb_test_limma_drop_warning <- "removed 2 rows and 0 columns"

pb_test_limma_details_transform <- function(
    object,
    params,
    warnings = pb_test_limma_drop_warning
) {
    pb_test_expect_warnings(
        pb_transform(
            object,
            from = "feature::raw",
            steps = "limmaRBE",
            params_list = list(params)
        ),
        warnings
    )
}

pb_test_limma_details_direct <- function(fixture) {
    pb_test_expect_warnings(
        correct_with_removeBatchEffect(
            fixture$input,
            fixture$annotation,
            format = "wide",
            batch_col = "MS_batch",
            covariates_cols = "condition",
            fill_the_missing = "drop_features",
            details = TRUE
        ),
        pb_test_limma_drop_warning
    )
}

test_that("limmaRBE details store the support report with the corrected assay", {
    fixture <- pb_test_limma_details_fixture()
    params <- fixture$params
    target <- fixture$target

    stored <- pb_test_limma_details_transform(fixture$object, params)
    expected <- pb_test_limma_details_direct(fixture)
    artifacts <- pb_step_artifacts(stored, target)
    stored_data <- suppressMessages(pb_assay_matrix(stored, target))

    expect_named(artifacts, "support")
    expect_identical(artifacts$support, expected$support)
    expect_equal(stored_data, expected$data)
    expect_identical(rownames(stored_data), c("f1", "f3"))
    expect_identical(
        artifacts$support$features$feature_id,
        rownames(stored_data)
    )

    log <- get_operation_log(stored)
    entry <- log[as.character(log$to) == target, , drop = FALSE]
    expect_identical(entry$params[[1]], params)

    evaluated <- pb_test_expect_warnings(
        pb_eval(
            fixture$object,
            from = "feature::raw",
            steps = "limmaRBE",
            params_list = list(params)
        ),
        pb_test_limma_drop_warning
    )
    expect_true(is.matrix(evaluated))
    expect_equal(evaluated, stored_data)

    plain <- pb_test_limma_details_transform(
        fixture$object,
        params[names(params) != "details"]
    )
    expect_identical(pb_step_artifacts(plain, target), list())
    expect_equal(suppressMessages(pb_assay_matrix(plain, target)), stored_data)
})

test_that("limmaRBE details report per-feature support under the keep policy", {
    fixture <- pb_test_limma_details_fixture()
    params <- utils::modifyList(fixture$params, list(fill_the_missing = "keep"))

    # f4 has no b2 observations, so limma reports its batch coefficient as NA.
    stored <- pb_test_limma_details_transform(
        fixture$object,
        params,
        warnings = "Partial NA coefficients"
    )
    support <- pb_step_artifacts(stored, fixture$target)$support

    expect_identical(support$features$feature_id, paste0("f", seq_len(4)))
    expect_identical(support$features$n_observed, c(8L, 7L, 8L, 4L))
    expect_identical(support$features$rank, c(3L, 3L, 3L, 2L))
    expect_identical(
        is.na(suppressMessages(pb_assay_matrix(stored, fixture$target))),
        is.na(fixture$input)
    )
})

test_that("limmaRBE details retries are idempotent and report conflicts", {
    fixture <- pb_test_limma_details_fixture()
    params <- fixture$params
    target <- fixture$target
    default_params <- params[names(params) != "details"]

    stored <- pb_test_limma_details_transform(fixture$object, params)
    expect_identical(pb_test_limma_details_transform(stored, params), stored)

    origin_conflict <- "different parent or stable lineage origin"
    expect_error(
        pb_test_limma_details_transform(
            stored,
            utils::modifyList(params, list(details = FALSE))
        ),
        origin_conflict
    )
    expect_error(
        pb_test_limma_details_transform(stored, default_params),
        origin_conflict
    )
    plain <- pb_test_limma_details_transform(fixture$object, default_params)
    expect_error(
        pb_test_limma_details_transform(plain, params),
        origin_conflict
    )

    tampered <- stored
    tampered_assay <- tampered[[target]]
    tampered_metadata <- S4Vectors::metadata(tampered_assay)
    artifact_key <- proBatch:::.pb_step_artifacts_key
    tampered_metadata[[artifact_key]]$support$features$rank <- c(2L, 3L)
    S4Vectors::metadata(tampered_assay) <- tampered_metadata
    tampered[[target]] <- tampered_assay
    expect_error(
        pb_test_limma_details_transform(tampered, params),
        "conflicting structured artifacts"
    )
})

test_that("precomputed limmaRBE details materialize like pb_transform", {
    fixture <- pb_test_limma_details_fixture()
    params <- fixture$params
    computed <- pb_test_limma_details_direct(fixture)

    materialized <- pb_materialize_step_result(
        fixture$object,
        from = "feature::raw",
        step = "limmaRBE",
        result = pb_step_result(
            computed$data,
            list(support = computed$support)
        ),
        params = params
    )
    transformed <- pb_test_limma_details_transform(fixture$object, params)

    expect_identical(
        pb_step_artifacts(materialized, fixture$target),
        pb_step_artifacts(transformed, fixture$target)
    )
    expect_identical(
        pb_test_limma_details_transform(materialized, params),
        materialized
    )
})

test_that("medianNorm step handles fill_the_missing via pb_transform", {
    pb_test_load_example_data()

    sub_matrix <- example_proteome_matrix[1:5, 1:5, drop = FALSE]
    sub_matrix[1, 2] <- NA_real_

    sample_ann <- example_sample_annotation[
        match(colnames(sub_matrix), example_sample_annotation$FullRunName),
        ,
        drop = FALSE
    ]

    pbf <- ProBatchFeatures(
        data_matrix = sub_matrix,
        sample_annotation = sample_ann,
        sample_id_col = "FullRunName",
        name = "raw"
    )

    params <- list(
        sample_annotation = as.data.frame(colData(pbf)),
        sample_id_col = "FullRunName",
        fill_the_missing = "fill",
        fill_value = 0
    )

    pbf2 <- pb_transform(
        pbf,
        from = "feature::raw",
        steps = "medianNorm",
        params_list = list(params),
        store_fast_steps = TRUE
    )

    assay_name <- "feature::medianNorm_on_raw"
    expect_true(assay_name %in% names(pbf2))

    m_norm <- pb_assay_matrix(pbf2, assay_name)
    expect_false(anyNA(m_norm))

    log <- get_operation_log(pbf2)
    median_idx <- which(as.character(log$step) == "medianNorm")
    expect_gt(length(median_idx), 0L)
    median_entry <- log[median_idx[length(median_idx)], , drop = FALSE]
    expect_identical(median_entry$params[[1]]$fill_the_missing, "fill")
    expect_identical(median_entry$params[[1]]$fill_value, 0)
})

test_that("loessLimmaRBE step is registered", {
    testthat::skip_if_not_installed("proBatch")
    expect_true(pb_has_step("loessLimmaRBE"))
})

test_that("loessLimmaRBE step rejects details with a clear error", {
    input <- matrix(seq_len(16), 2,
        dimnames = list(c("f1", "f2"), paste0("s", seq_len(8))))
    annotation <- data.frame(FullRunName = colnames(input),
        MS_batch = rep(c("b1", "b2"), each = 4), order = seq_len(8))
    pbf <- ProBatchFeatures(data_matrix = input,
        sample_annotation = annotation, sample_id_col = "FullRunName",
        name = "raw")

    expect_error(pb_eval(pbf, from = "feature::raw", steps = "loessLimmaRBE",
        params_list = list(list(details = TRUE))),
        "is not supported by correct_batch_effects() or the loessLimmaRBE step",
        fixed = TRUE)
})

test_that("batch-correction steps have descriptive labels", {
    details <- pb_list_steps(details = TRUE)
    rows <- match(c("combat", "limmaRBE", "loessLimmaRBE"), details$name)
    expect_identical(
        as.character(details$label[rows]),
        c(
            "ComBat batch correction",
            "limma removeBatchEffect correction",
            "LOESS drift and limma removeBatchEffect correction"
        )
    )
})

test_that("pb_transform applies loessLimmaRBE step via registry", {
    testthat::skip_if_not_installed("proBatch")
    pb_test_load_example_data()

    batch1_ids <- example_sample_annotation$FullRunName[
        example_sample_annotation$MS_batch == "Batch_1"
    ]
    batch2_ids <- example_sample_annotation$FullRunName[
        example_sample_annotation$MS_batch == "Batch_2"
    ]
    batch1_ids <- unique(batch1_ids[!is.na(batch1_ids)])
    batch2_ids <- unique(batch2_ids[!is.na(batch2_ids)])
    keep_n <- min(length(batch1_ids), length(batch2_ids), 12L)
    testthat::skip_if(
        keep_n < 6L,
        "Need at least 6 samples per batch for loessLimmaRBE test"
    )

    sample_ids <- c(head(batch1_ids, keep_n), head(batch2_ids, keep_n))
    sample_ids <- unique(sample_ids)

    sample_ann <- example_sample_annotation[
        match(sample_ids, example_sample_annotation$FullRunName),
        ,
        drop = FALSE
    ]

    candidate_matrix <- example_proteome_matrix[, sample_ids, drop = FALSE]
    complete_feature_ids <- rownames(candidate_matrix)[complete.cases(
        candidate_matrix
    )]
    testthat::skip_if(
        length(complete_feature_ids) < 8L,
        "Need at least 8 complete features for loessLimmaRBE test"
    )
    sub_matrix <- candidate_matrix[
        head(complete_feature_ids, 8),
        ,
        drop = FALSE
    ]
    testthat::skip_if(
        nrow(sub_matrix) < 2L,
        "Need at least two complete features for loessLimmaRBE test"
    )

    candidate_covariates <- c("Diet", "Sex")
    valid_covariates <- candidate_covariates[vapply(
        candidate_covariates,
        function(column_name) {
            column_name %in%
                names(sample_ann) &&
                length(unique(sample_ann[[column_name]][
                    !is.na(sample_ann[[column_name]])
                ])) >=
                    2L
        },
        logical(1)
    )]
    if (!length(valid_covariates)) {
        valid_covariates <- NULL
    }

    pbf <- ProBatchFeatures(
        data_matrix = sub_matrix,
        sample_annotation = sample_ann,
        sample_id_col = "FullRunName",
        name = "raw"
    )

    params <- list(
        batch_col = "MS_batch",
        sample_id_col = "FullRunName",
        order_col = "order",
        covariates_cols = valid_covariates,
        fill_the_missing = "keep",
        min_measurements = 6,
        no_fit_imputed = FALSE,
        span = 1
    )

    pbf2 <- suppressWarnings(
        pb_transform(
            pbf,
            from = "feature::raw",
            steps = "loessLimmaRBE",
            params_list = list(params)
        )
    )

    expect_true("feature::loessLimmaRBE_on_raw" %in% names(pbf2))

    log <- get_operation_log(pbf2)
    loess_idx <- which(as.character(log$step) == "loessLimmaRBE")
    expect_gt(length(loess_idx), 0L)
    loess_entry <- log[loess_idx[length(loess_idx)], , drop = FALSE]
    expect_identical(as.character(loess_entry$from), "feature::raw")
    expect_identical(
        as.character(loess_entry$to),
        "feature::loessLimmaRBE_on_raw"
    )
    expect_identical(loess_entry$params[[1]]$order_col, "order")

    m_step <- pb_assay_matrix(pbf2, "feature::loessLimmaRBE_on_raw")
    m_expected <- suppressWarnings(
        correct_batch_effects(
            x = pb_assay_matrix(pbf, "feature::raw"),
            sample_annotation = as.data.frame(colData(pbf)),
            format = "wide",
            continuous_func = "loess_regression",
            discrete_func = "removeBatchEffect",
            batch_col = "MS_batch",
            sample_id_col = "FullRunName",
            order_col = "order",
            covariates_cols = valid_covariates,
            fill_the_missing = "keep",
            min_measurements = 6,
            no_fit_imputed = FALSE,
            span = 1
        )
    )

    expect_equal(dim(m_step), dim(m_expected))
    expect_equal(m_step, m_expected, tolerance = 1e-8)
})
