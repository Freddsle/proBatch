# The first n samples of two batches of the example data.
pb_test_two_batches <- function(n) {
    pb_test_load_example_data()
    runs <- split(
        example_sample_annotation$FullRunName,
        example_sample_annotation$MS_batch
    )
    columns <- c(head(runs$Batch_1, n), head(runs$Batch_2, n))
    complete <- complete.cases(example_proteome_matrix[, columns])
    ProBatchFeatures(
        head(example_proteome_matrix[complete, columns], 8),
        example_sample_annotation,
        "FullRunName",
        name = "raw"
    )
}

test_that("pb_transform applies combat step via registry", {
    pbf <- pb_test_two_batches(4)
    corrected <- pb_transform(
        pbf,
        from = "feature::raw",
        steps = "combat",
        params_list = list(list(batch_col = "MS_batch"))
    )

    expect_equal(
        pb_assay_matrix(corrected, "feature::combat_on_raw"),
        correct_with_ComBat(
            pb_assay_matrix(pbf, "feature::raw"),
            as.data.frame(colData(pbf)),
            format = "wide"
        )
    )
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

pb_test_limma_details_transform <- function(object, params) {
    pb_test_expect_warnings(
        pb_transform(
            object,
            from = "feature::raw",
            steps = "limmaRBE",
            params_list = list(params)
        ),
        pb_test_limma_drop_warning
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

    plain <- pb_test_limma_details_transform(
        fixture$object,
        params[names(params) != "details"]
    )
    expect_identical(pb_step_artifacts(plain, target), list())
    expect_equal(suppressMessages(pb_assay_matrix(plain, target)), stored_data)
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
    sub_matrix <- example_proteome_matrix[1:5, 1:5]
    sub_matrix[1, 2] <- NA_real_
    pbf <- ProBatchFeatures(
        sub_matrix,
        example_sample_annotation,
        "FullRunName",
        name = "raw"
    )

    normalized <- pb_transform(
        pbf,
        from = "feature::raw",
        steps = "medianNorm",
        params_list = list(list(fill_the_missing = "fill", fill_value = 0)),
        store_fast_steps = TRUE
    )
    expect_false(anyNA(
        pb_assay_matrix(normalized, "feature::medianNorm_on_raw")
    ))
})

test_that("centering steps match center_feature_batch and keep missing values", {
    fixture <- pb_test_limma_details_fixture()
    stats <- c(centerFeatureMedians = "medians", centerFeatureMeans = "means")
    for (step in names(stats)) {
        centered <- pb_transform(
            fixture$object,
            from = "feature::raw",
            steps = step,
            params_list = list(list(
                batch_col = "MS_batch",
                fill_the_missing = "keep"
            ))
        )
        values <- pb_assay_matrix(
            centered,
            paste0("feature::", step, "_on_raw")
        )

        expect_equal(
            values,
            center_feature_batch(
                fixture$input,
                fixture$annotation,
                format = "wide",
                stat = stats[[step]],
                no_fit_imputed = FALSE
            )
        )
        expect_identical(is.na(values), is.na(fixture$input))
    }
})

test_that("pb_transform applies loessLimmaRBE step via registry", {
    pbf <- pb_test_two_batches(12)
    params <- list(
        batch_col = "MS_batch",
        sample_id_col = "FullRunName",
        order_col = "order",
        covariates_cols = c("Diet", "Sex"),
        fill_the_missing = "keep",
        min_measurements = 6,
        no_fit_imputed = FALSE,
        span = 1
    )

    corrected <- suppressWarnings(pb_transform(
        pbf,
        from = "feature::raw",
        steps = "loessLimmaRBE",
        params_list = list(params)
    ))
    expected <- suppressWarnings(do.call(
        correct_batch_effects,
        c(
            list(
                x = pb_assay_matrix(pbf, "feature::raw"),
                sample_annotation = as.data.frame(colData(pbf)),
                format = "wide",
                continuous_func = "loess_regression",
                discrete_func = "removeBatchEffect"
            ),
            params
        )
    ))
    expect_equal(
        pb_assay_matrix(corrected, "feature::loessLimmaRBE_on_raw"),
        expected
    )
})
