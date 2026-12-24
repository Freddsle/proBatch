impute_test_matrix <- function() {
    matrix(
        c(
            4,
            NA,
            10,
            8,
            2,
            NA,
            NA,
            6,
            20,
            16,
            NA,
            40
        ),
        nrow = 3,
        dimnames = list(c("f1", "f2", "f3"), c("s1", "s2", "s3", "s4"))
    )
}

impute_missing_cells <- function() {
    rbind(
        c("f2", "s1"),
        c("f3", "s2"),
        c("f1", "s3"),
        c("f2", "s4")
    )
}

expect_impute_invariants <- function(result, input) {
    expect_true(is.matrix(result))
    expect_identical(dim(result), dim(input))
    expect_identical(dimnames(result), dimnames(input))
    expect_false(anyNA(result))
    observed <- !is.na(input)
    expect_identical(result[observed], input[observed])
    invisible(result)
}

impute_settings <- function(...) {
    settings <- list(
        method = "minimum",
        value = NULL,
        scope = NULL,
        fraction = 0.5,
        log_base = NULL,
        cap_quantile = NULL,
        cap_scope = NULL,
        quantile_type = 7L
    )
    updates <- list(...)
    for (name in names(updates)) {
        settings[name] <- list(updates[[name]])
    }
    settings
}

test_that("constant fill replaces every missing value and nothing else", {
    input <- impute_test_matrix()
    result <- simple_impute_dm(input, value = 0)
    expect_impute_invariants(result, input)
    expect_identical(result[impute_missing_cells()], rep(0, 4))

    negative <- simple_impute_dm(input, method = "constant", value = -1)
    expect_identical(negative[impute_missing_cells()], rep(-1, 4))

    complete <- input
    complete[is.na(complete)] <- 1
    expect_identical(simple_impute_dm(complete, value = 0), complete)
})

test_that("constant fill keeps integer storage and reports plain artifacts", {
    integer_input <- matrix(
        c(1L, NA, 3L, 4L),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )
    integer_result <- simple_impute_dm(integer_input, value = 0L)
    expect_type(integer_result, "integer")
    expect_identical(
        integer_result,
        matrix(
            c(1L, 0L, 3L, 4L),
            nrow = 2,
            dimnames = dimnames(integer_input)
        )
    )
    expect_type(simple_impute_dm(integer_input, value = 0), "double")
    expect_type(simple_impute_dm(integer_input, value = 0.5), "double")

    result <- simple_impute_dm(
        integer_input,
        value = c(fill = 0L),
        details = TRUE
    )
    expect_s3_class(result, "pb_step_result")
    expect_identical(
        names(result$artifacts),
        c(
            "fill_values",
            "caps",
            "imputed",
            "n_imputed",
            "settings"
        )
    )
    expect_identical(result$artifacts$fill_values, 0L)
    expect_null(result$artifacts$caps)
    expect_identical(result$artifacts$imputed, is.na(integer_input))
    expect_identical(result$artifacts$n_imputed, 1L)
    expect_identical(
        result$artifacts$settings,
        list(
            method = "constant",
            value = 0L,
            scope = NULL,
            fraction = NULL,
            log_base = NULL,
            cap_quantile = NULL,
            cap_scope = NULL,
            quantile_type = NULL
        )
    )
    expect_identical(result$data, integer_result)
})

test_that("constant fill rejects invalid values and minimum-only arguments", {
    input <- impute_test_matrix()
    expect_error(
        simple_impute_dm(input),
        "`value` must be one finite, non-missing numeric value"
    )
    expect_error(
        simple_impute_dm(input, value = Inf),
        "`value` must be one finite, non-missing numeric value"
    )
    expect_error(
        simple_impute_dm(input, value = 0, scope = "feature"),
        "`scope` is only valid when `method = \"minimum\"`"
    )
    expect_error(
        simple_impute_dm(input, value = 0, log_base = 2),
        "`log_base` is only valid when `method = \"minimum\"`"
    )
    expect_error(
        simple_impute_dm(input, value = 0, cap_quantile = 0.2),
        "`cap_quantile` and `cap_scope` are only valid"
    )
    expect_error(
        simple_impute_dm(input, value = 0, cap_scope = "sample"),
        "`cap_quantile` and `cap_scope` are only valid"
    )
    # Arguments with non-NULL defaults are ignored for the constant rule.
    expect_identical(
        simple_impute_dm(input, value = 0, fraction = 1, quantile_type = 6),
        simple_impute_dm(input, value = 0)
    )
})

test_that("method and details are validated strictly", {
    input <- impute_test_matrix()
    for (bad in list(
        "const",
        "CONSTANT",
        c("constant", "minimum"),
        NA_character_,
        1,
        structure("constant", class = "impute_method"),
        c(method = "constant")
    )) {
        expect_error(
            simple_impute_dm(input, method = bad, value = 0),
            "`method` must be one of \"constant\", \"minimum\""
        )
    }
    for (bad in list(NA, c(TRUE, FALSE), "TRUE", 1)) {
        expect_error(
            simple_impute_dm(input, value = 0, details = bad),
            "`details` must be one non-missing logical value"
        )
    }
})

test_that("feature-scope minimum matches hand-computed raw and log2 fills", {
    input <- impute_test_matrix()
    cells <- impute_missing_cells()

    half <- simple_impute_dm(input, method = "minimum", scope = "feature")
    expect_impute_invariants(half, input)
    expect_equal(half[cells], c(1, 5, 2, 1))

    plain <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "feature",
        fraction = 1
    )
    expect_equal(plain[cells], c(2, 10, 4, 2))

    quarter <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "feature",
        fraction = 0.25
    )
    expect_equal(quarter[cells], c(0.5, 2.5, 1, 0.5))

    log_input <- log2(input)
    log_half <- simple_impute_dm(
        log_input,
        method = "minimum",
        scope = "feature",
        fraction = 0.5,
        log_base = 2
    )
    expect_impute_invariants(log_half, log_input)
    expect_equal(log_half[cells], log2(c(2, 10, 4, 2)) - 1)
    expect_equal(log_half[cells], log2(half[cells]))

    log_plain <- simple_impute_dm(
        log_input,
        method = "minimum",
        scope = "feature",
        fraction = 1,
        log_base = 2
    )
    expect_equal(log_plain[cells], log2(c(2, 10, 4, 2)))

    natural <- simple_impute_dm(
        log(input),
        method = "minimum",
        scope = "feature",
        fraction = 0.5,
        log_base = exp(1)
    )
    expect_equal(natural[cells], log(c(2, 10, 4, 2)) + log(0.5))
})

test_that("feature-scope artifacts report fills, mask, count and settings", {
    input <- impute_test_matrix()
    result <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "feature",
        details = TRUE
    )
    expect_s3_class(result, "pb_step_result")
    expect_identical(
        result$data,
        simple_impute_dm(input, method = "minimum", scope = "feature")
    )
    artifacts <- result$artifacts
    expect_identical(
        names(artifacts),
        c(
            "fill_values",
            "caps",
            "imputed",
            "n_imputed",
            "settings"
        )
    )
    expect_equal(artifacts$fill_values, c(f1 = 2, f2 = 1, f3 = 5))
    expect_null(artifacts$caps)
    expect_identical(artifacts$imputed, is.na(input))
    expect_identical(dimnames(artifacts$imputed), dimnames(input))
    expect_identical(artifacts$n_imputed, 4L)
    expect_identical(artifacts$settings, impute_settings(scope = "feature"))

    log_result <- simple_impute_dm(
        log2(input),
        method = "minimum",
        scope = "feature",
        fraction = 1,
        log_base = 2,
        details = TRUE
    )
    expect_equal(
        log_result$artifacts$fill_values,
        c(f1 = 2, f2 = 1, f3 = log2(10))
    )
    expect_identical(
        log_result$artifacts$settings,
        impute_settings(scope = "feature", fraction = 1, log_base = 2)
    )
})

test_that("sample and global scopes match hand-computed fills", {
    input <- impute_test_matrix()
    cells <- impute_missing_cells()

    sample_plain <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "sample",
        fraction = 1,
        details = TRUE
    )
    expect_impute_invariants(sample_plain$data, input)
    expect_equal(sample_plain$data[cells], c(4, 2, 6, 16))
    expect_equal(
        sample_plain$artifacts$fill_values,
        c(s1 = 4, s2 = 2, s3 = 6, s4 = 16)
    )
    expect_identical(
        sample_plain$artifacts$settings,
        impute_settings(scope = "sample", fraction = 1)
    )

    sample_half <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "sample"
    )
    expect_equal(sample_half[cells], c(2, 1, 3, 8))

    sample_log <- simple_impute_dm(
        log2(input),
        method = "minimum",
        scope = "sample",
        fraction = 0.5,
        log_base = 2
    )
    expect_equal(sample_log[cells], log2(c(4, 2, 6, 16)) - 1)

    global_plain <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "global",
        fraction = 1,
        details = TRUE
    )
    expect_impute_invariants(global_plain$data, input)
    expect_equal(global_plain$data[cells], rep(2, 4))
    expect_identical(global_plain$artifacts$fill_values, 2)
    expect_null(names(global_plain$artifacts$fill_values))

    global_half <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "global"
    )
    expect_equal(global_half[cells], rep(1, 4))

    global_log <- simple_impute_dm(
        log2(input),
        method = "minimum",
        scope = "global",
        fraction = 0.5,
        log_base = 2
    )
    expect_equal(global_log[cells], rep(log2(2) - 1, 4))
})

test_that("sample and global caps bind only where the fill exceeds them", {
    input <- impute_test_matrix()
    cells <- impute_missing_cells()

    sample_cap <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "feature",
        fraction = 1,
        cap_quantile = 0.5,
        cap_scope = "sample",
        details = TRUE
    )
    expect_impute_invariants(sample_cap$data, input)
    expect_equal(
        sample_cap$artifacts$caps,
        c(s1 = 7, s2 = 5, s3 = 13, s4 = 28)
    )
    expect_equal(
        sample_cap$artifacts$fill_values,
        c(f1 = 4, f2 = 2, f3 = 10)
    )
    expect_equal(sample_cap$data[cells], c(2, 5, 4, 2))
    expect_identical(
        sample_cap$artifacts$settings,
        impute_settings(
            scope = "feature",
            fraction = 1,
            cap_quantile = 0.5,
            cap_scope = "sample"
        )
    )

    global_cap <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "feature",
        fraction = 1,
        cap_quantile = 0.2,
        cap_scope = "global",
        details = TRUE
    )
    expect_equal(global_cap$artifacts$caps, 4.8)
    expect_null(names(global_cap$artifacts$caps))
    expect_equal(global_cap$data[cells], c(2, 4.8, 4, 2))

    type_six <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "feature",
        fraction = 1,
        cap_quantile = 0.2,
        cap_scope = "global",
        quantile_type = 6,
        details = TRUE
    )
    expect_equal(type_six$artifacts$caps, 3.6)
    expect_equal(type_six$data[cells], c(2, 3.6, 3.6, 2))
    expect_identical(type_six$artifacts$settings$quantile_type, 6L)

    sample_scope_global_cap <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "sample",
        fraction = 1,
        cap_quantile = 0.2,
        cap_scope = "global"
    )
    expect_equal(sample_scope_global_cap[cells], c(4, 2, 4.8, 4.8))

    log_input <- log2(input)
    log_cap <- simple_impute_dm(
        log_input,
        method = "minimum",
        scope = "feature",
        fraction = 0.5,
        log_base = 2,
        cap_quantile = 0.5,
        cap_scope = "sample",
        details = TRUE
    )
    expect_equal(
        log_cap$artifacts$caps,
        c(
            s1 = mean(log2(c(4, 10))),
            s2 = 2,
            s3 = mean(log2(c(6, 20))),
            s4 = mean(log2(c(16, 40)))
        )
    )
    expect_equal(log_cap$data["f3", "s2"], 2)
    expect_equal(log_cap$data["f1", "s3"], 1)
    expect_equal(log_cap$data["f2", "s1"], 0)
    expect_equal(log_cap$data["f2", "s4"], 0)
})

test_that("cap arguments are validated and no-op combinations error", {
    input <- impute_test_matrix()
    impute <- function(...) {
        simple_impute_dm(input, method = "minimum", ...)
    }

    for (pair in list(
        c("sample", "sample"),
        c("global", "global"),
        c("global", "sample")
    )) {
        for (log_base in list(NULL, 2)) {
            expect_error(
                impute(
                    scope = pair[1],
                    log_base = log_base,
                    cap_quantile = 0.2,
                    cap_scope = pair[2]
                ),
                "A cap cannot bind"
            )
        }
    }

    for (bad in list(0, 1, 1.2, -0.1, NA_real_, Inf, c(0.2, 0.3), "0.2")) {
        expect_error(
            impute(scope = "feature", cap_quantile = bad, cap_scope = "sample"),
            "`cap_quantile` must be one finite numeric value in \\(0, 1\\)"
        )
    }
    expect_error(
        impute(scope = "feature", cap_quantile = 0.2),
        "`cap_quantile` and `cap_scope` must be supplied together"
    )
    expect_error(
        impute(scope = "feature", cap_scope = "sample"),
        "`cap_quantile` and `cap_scope` must be supplied together"
    )
    for (bad in list("feature", "samp", NA_character_, 1)) {
        expect_error(
            impute(scope = "feature", cap_quantile = 0.2, cap_scope = bad),
            "`cap_scope` must be one of \"sample\", \"global\""
        )
    }
    for (bad in list(0, 10, 7.5, NA_real_, Inf, "7", c(7, 7))) {
        expect_error(
            impute(scope = "feature", quantile_type = bad),
            "`quantile_type` must be one integer from 1 to 9"
        )
    }
})

test_that("minimum imputation keeps invariants and accepts one observation", {
    input <- impute_test_matrix()
    for (scope in c("feature", "sample", "global")) {
        result <- simple_impute_dm(input, method = "minimum", scope = scope)
        expect_impute_invariants(result, input)
    }

    complete <- input
    complete[is.na(complete)] <- 3
    expect_identical(
        simple_impute_dm(complete, method = "minimum", scope = "feature"),
        complete
    )
    complete_details <- simple_impute_dm(
        complete,
        method = "minimum",
        scope = "sample",
        cap_quantile = 0.2,
        cap_scope = "global",
        details = TRUE
    )
    expect_identical(complete_details$data, complete)
    expect_identical(complete_details$artifacts$n_imputed, 0L)
    expect_false(any(complete_details$artifacts$imputed))
    expect_equal(
        complete_details$artifacts$fill_values,
        c(s1 = 1.5, s2 = 1, s3 = 1.5, s4 = 1.5)
    )

    single <- input
    single["f2", "s2"] <- NA
    single_result <- simple_impute_dm(
        single,
        method = "minimum",
        scope = "feature",
        fraction = 1
    )
    expect_identical(single_result["f2", "s1"], 6)
    expect_identical(single_result["f2", "s2"], 6)
    expect_identical(single_result["f2", "s4"], 6)

    # An all-missing feature is fine when only sample minima are needed.
    empty_feature <- rbind(input, f9 = NA_real_)
    sample_only <- simple_impute_dm(
        empty_feature,
        method = "minimum",
        scope = "sample",
        fraction = 1
    )
    expect_equal(unname(sample_only["f9", ]), c(4, 2, 6, 16))

    # An all-missing sample is fine when only feature minima are needed.
    empty_sample <- cbind(input, s9 = NA_real_)
    feature_only <- simple_impute_dm(
        empty_sample,
        method = "minimum",
        scope = "feature",
        fraction = 1
    )
    expect_equal(unname(feature_only[, "s9"]), c(4, 2, 10))
})

test_that("minimum imputation errors describe the offending input", {
    input <- impute_test_matrix()
    impute <- function(x = input, ...) {
        simple_impute_dm(x, method = "minimum", ...)
    }

    empty_feature <- rbind(input, f9 = NA_real_, f8 = NA_real_)
    expect_error(
        impute(empty_feature, scope = "feature"),
        "2 feature\\(s\\) have no observed value \\(first: f9, f8\\)"
    )
    empty_sample <- cbind(input, s9 = NA_real_)
    expect_error(
        impute(empty_sample, scope = "sample"),
        "1 sample\\(s\\) have no observed value \\(first: s9\\)"
    )
    expect_error(
        impute(
            empty_sample,
            scope = "feature",
            cap_quantile = 0.2,
            cap_scope = "sample"
        ),
        "1 sample\\(s\\) have no observed value \\(first: s9\\)"
    )
    all_missing <- input
    all_missing[] <- NA_real_
    expect_error(
        impute(all_missing, scope = "feature"),
        "3 feature\\(s\\) have no observed value \\(first: f1, f2, f3\\)"
    )
    expect_error(
        impute(all_missing, scope = "sample"),
        "4 sample\\(s\\) have no observed value \\(first: s1, s2, s3, s4\\)"
    )
    expect_error(
        impute(all_missing, scope = "global"),
        "contains no observed values"
    )

    zero <- input
    zero["f1", "s1"] <- 0
    expect_error(
        impute(zero, scope = "feature"),
        "1 feature\\(s\\) have a non-positive minimum \\(first: f1\\)"
    )
    expect_error(
        impute(zero, scope = "sample", fraction = 1),
        "1 sample\\(s\\) have a non-positive minimum \\(first: s1\\)"
    )
    expect_error(
        impute(zero, scope = "global"),
        "the global minimum is 0"
    )
    negative <- input
    negative["f3", "s4"] <- -2
    expect_error(impute(negative, scope = "feature"), "must be positive")
    zero_log <- impute(zero, scope = "feature", log_base = 2)
    expect_impute_invariants(zero_log, zero)
    expect_identical(zero_log["f1", "s3"], -1)

    for (bad in list(0, -0.5, 1.5, NA_real_, NaN, Inf, "0.5", c(0.5, 1))) {
        expect_error(
            impute(scope = "feature", fraction = bad),
            "`fraction` must be one finite numeric value in \\(0, 1\\]"
        )
    }
    for (bad in list(0, -2, 0.5, 1, NA_real_, Inf, "2", c(2, 10))) {
        expect_error(
            impute(scope = "feature", log_base = bad),
            "`log_base` must be one finite numeric value greater than 1"
        )
    }
    expect_error(
        impute(),
        "`scope` is required when `method = \"minimum\"`"
    )
    for (bad in list("row", "feat", NA_character_, 2, c("feature", "sample"))) {
        expect_error(
            impute(scope = bad),
            "`scope` must be one of \"feature\", \"sample\", \"global\""
        )
    }
    expect_error(
        impute(scope = "feature", value = 0),
        "`value` is only valid when `method = \"constant\"`"
    )

    nan_input <- input
    nan_input["f1", "s2"] <- NaN
    nan_input["f3", "s4"] <- NaN
    expect_error(
        impute(nan_input, scope = "feature"),
        paste0(
            "contains 2 NaN value\\(s\\); NaN is not treated as missing. ",
            "First cell\\(s\\): f1/s2, f3/s4"
        )
    )
    expect_error(
        simple_impute_dm(nan_input, value = 0),
        "contains 2 NaN value\\(s\\)"
    )
    infinite_input <- input
    infinite_input["f2", "s3"] <- Inf
    expect_error(
        impute(infinite_input, scope = "feature"),
        "contains 1 infinite value\\(s\\). First cell\\(s\\): f2/s3"
    )
    expect_error(
        simple_impute_dm(infinite_input, value = 0),
        "contains 1 infinite value\\(s\\)"
    )

    unnamed <- unname(input)
    expect_error(impute(unnamed, scope = "feature"), "`data_matrix`")
    expect_error(
        simple_impute_dm(as.data.frame(input), value = 0),
        "`data_matrix` must be a numeric matrix"
    )
})

test_that("imputation steps are registered as Core imputation steps", {
    expect_true(pb_has_step("imputeConstant"))
    expect_true(pb_has_step("imputeMinimum"))
    expect_setequal(
        pb_list_steps("^impute"),
        c("imputeConstant", "imputeMinimum")
    )
    details <- pb_list_steps("^impute", details = TRUE)
    expect_setequal(as.character(details$kind), "imputation")
    expect_setequal(as.character(details$package), "proBatch")
})

test_that("pb_transform applies imputation steps with lineage and artifacts", {
    input <- impute_test_matrix()
    pbf <- suppressMessages(ProBatchFeatures(input, name = "raw"))

    minimum_params <- list(scope = "feature", fraction = 0.5)
    imputed <- pb_transform(
        pbf,
        from = "feature::raw",
        steps = "imputeMinimum",
        params_list = list(minimum_params)
    )
    target <- "feature::imputeMinimum_on_raw"
    expect_true(target %in% names(imputed))
    stored <- pb_assay_matrix(imputed, target)
    expected <- simple_impute_dm(
        input,
        method = "minimum",
        scope = "feature",
        fraction = 0.5,
        details = TRUE
    )
    expect_false(anyNA(stored))
    expect_equal(stored, expected$data)
    expect_identical(pb_step_artifacts(imputed, target), expected$artifacts)
    expect_true(anyNA(pb_assay_matrix(imputed, "feature::raw")))

    log <- get_operation_log(imputed)
    entry <- log[as.character(log$step) == "imputeMinimum", , drop = FALSE]
    expect_identical(nrow(entry), 1L)
    expect_identical(as.character(entry$from), "feature::raw")
    expect_identical(as.character(entry$to), target)
    expect_identical(as.character(entry$pkg), "proBatch")
    expect_identical(entry$params[[1]], minimum_params)

    retry <- pb_transform(
        imputed,
        from = "feature::raw",
        steps = "imputeMinimum",
        params_list = list(minimum_params)
    )
    expect_identical(names(retry), names(imputed))
    expect_identical(
        nrow(get_operation_log(retry)),
        nrow(get_operation_log(imputed))
    )

    constant_params <- list(value = 0)
    constant <- pb_transform(
        pbf,
        from = "feature::raw",
        steps = "imputeConstant",
        params_list = list(constant_params)
    )
    constant_target <- "feature::imputeConstant_on_raw"
    expect_true(constant_target %in% names(constant))
    expect_equal(
        pb_assay_matrix(constant, constant_target),
        simple_impute_dm(input, value = 0)
    )
    constant_artifacts <- pb_step_artifacts(constant, constant_target)
    expect_identical(constant_artifacts$fill_values, 0)
    expect_identical(constant_artifacts$imputed, is.na(input))
    expect_identical(constant_artifacts$settings$method, "constant")
    constant_log <- get_operation_log(constant)
    constant_entry <- constant_log[
        as.character(constant_log$step) == "imputeConstant",
        ,
        drop = FALSE
    ]
    expect_identical(constant_entry$params[[1]], constant_params)

    capped_params <- list(
        scope = "feature",
        fraction = 0.5,
        log_base = 2,
        cap_quantile = 0.2,
        cap_scope = "sample",
        quantile_type = 7
    )
    chained <- pb_transform(
        pbf,
        from = "feature::raw",
        steps = c("log2", "imputeMinimum"),
        params_list = list(list(offset = 0), capped_params)
    )
    chained_target <- "feature::imputeMinimum_on_log2_on_raw"
    expect_true(chained_target %in% names(chained))
    chained_expected <- simple_impute_dm(
        log2(input),
        method = "minimum",
        scope = "feature",
        fraction = 0.5,
        log_base = 2,
        cap_quantile = 0.2,
        cap_scope = "sample",
        details = TRUE
    )
    expect_equal(
        pb_assay_matrix(chained, chained_target),
        chained_expected$data
    )
    expect_identical(
        pb_step_artifacts(chained, chained_target),
        chained_expected$artifacts
    )
    chained_log <- get_operation_log(chained)
    chained_entry <- chained_log[
        as.character(chained_log$to) == chained_target,
        ,
        drop = FALSE
    ]
    expect_identical(chained_entry$params[[1]], capped_params)

    expect_error(
        pb_transform(pbf, from = "feature::raw", steps = "imputeMinimum"),
        "`scope` is required when `method = \"minimum\"`"
    )
    expect_error(
        pb_transform(
            pbf,
            from = "feature::raw",
            steps = "imputeMinimum",
            params_list = list(
                list(scope = "feature", fill_the_missing = "keep")
            )
        ),
        "unused argument"
    )

    evaluated <- pb_eval(
        pbf,
        from = "feature::raw",
        steps = "imputeMinimum",
        params_list = list(minimum_params)
    )
    expect_true(is.matrix(evaluated))
    expect_equal(evaluated, expected$data)
})

test_that("pb_apply_matrix_method reaches imputation steps with keep", {
    input <- impute_test_matrix()

    result <- pb_apply_matrix_method(
        input,
        "imputeConstant",
        missing = "keep",
        value = 0
    )
    expect_s3_class(result, "pb_step_result")
    expect_identical(result$data, simple_impute_dm(input, value = 0))
    expect_identical(result$artifacts$fill_values, 0)
    expect_identical(result$artifacts$imputed, is.na(input))

    minimum <- pb_apply_matrix_method(
        input,
        "imputeMinimum",
        missing = "keep",
        scope = "sample",
        fraction = 1
    )
    expect_identical(
        minimum$data,
        simple_impute_dm(
            input,
            method = "minimum",
            scope = "sample",
            fraction = 1
        )
    )
    expect_equal(
        minimum$artifacts$fill_values,
        c(s1 = 4, s2 = 2, s3 = 6, s4 = 16)
    )

    expect_error(
        pb_apply_matrix_method(input, "imputeConstant", value = 0),
        "missing values"
    )
})
