test_that("pb_step_result constructs a small validated carrier", {
    data <- matrix(
        1:4,
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )
    artifacts <- list(model = list(converged = TRUE), scores = c(1, 2))

    result <- pb_step_result(data, artifacts)

    expect_s3_class(result, "pb_step_result")
    expect_named(result, c("data", "artifacts"))
    expect_identical(result$data, data)
    expect_identical(result$artifacts, artifacts)
    expect_error(
        pb_step_result(data, artifacts = 1),
        "`artifacts` must be a list",
        fixed = TRUE
    )
})

test_that("pb_validate_step_result invisibly preserves valid containers", {
    subclass <- structure(
        list(
            data = structure(c(NA_real_, NaN, Inf, -Inf), note = "data"),
            artifacts = structure(
                list(new.env(parent = emptyenv()), identity),
                note = "artifacts"
            )
        ),
        class = c("custom_result", "pb_step_result"),
        note = "result"
    )
    for (value in list(
        pb_step_result(NULL),
        pb_step_result(data.frame(value = "text"), list(model = list(rank = 1))),
        subclass
    )) {
        expect_identical(
            withVisible(pb_validate_step_result(value)),
            list(value = value, visible = FALSE)
        )
    }
})

test_that("pb_validate_step_result rejects invalid container structure", {
    for (value in list(NULL, list(data = NULL, artifacts = list()))) {
        expect_error(
            pb_validate_step_result(value),
            "`value` must inherit from pb_step_result",
            fixed = TRUE
        )
    }
    for (value in list(
        c(data = 1, artifacts = 2),
        list(data = NULL),
        list(artifacts = list()),
        list(data = NULL, artifacts = list(), extra = TRUE),
        list(data = NULL, artifacts = list(), artifacts = list()),
        list(artifacts = list(), data = NULL),
        list(NULL, list()),
        list(data = NULL, artifacts = 1)
    )) {
        expect_error(
            pb_validate_step_result(structure(value, class = "pb_step_result")),
            "Invalid `pb_step_result`",
            fixed = TRUE
        )
    }
})

test_that("step-result helpers unwrap plain and structured values", {
    data <- matrix(
        1:4,
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )

    for (value in list(data, list(data = data, artifacts = list()))) {
        expect_identical(
            proBatch:::.pb_step_result_parts(value),
            list(data = value, artifacts = list(), structured = FALSE)
        )
    }

    structured <- proBatch:::.pb_step_result_parts(
        pb_step_result(data, list(token = "kept"))
    )
    expect_true(structured$structured)
    expect_identical(structured$data, data)
    expect_identical(structured$artifacts, list(token = "kept"))

    malformed <- structure(
        list(data = data, artifacts = "not a list"),
        class = "pb_step_result"
    )
    expect_error(
        proBatch:::.pb_step_result_parts(malformed),
        "Invalid `pb_step_result`",
        fixed = TRUE
    )
})

test_that("matrix-result validation and artifact attachment are explicit", {
    data <- matrix(
        1:4,
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )
    parts <- proBatch:::.pb_step_result_matrix_parts(
        pb_step_result(data, list(token = TRUE)),
        "Provider result"
    )
    expect_identical(parts$data, data)

    expect_error(
        proBatch:::.pb_step_result_matrix_parts(
            as.data.frame(data),
            "Provider result"
        ),
        "Provider result must be a numeric matrix",
        fixed = TRUE
    )
    expect_error(
        proBatch:::.pb_step_result_matrix_parts(
            pb_step_result(as.data.frame(data)),
            "Provider result"
        ),
        "Provider result must contain a numeric matrix in `data`",
        fixed = TRUE
    )

    assay <- SummarizedExperiment::SummarizedExperiment(
        assays = list(data = data)
    )
    attached <- proBatch:::.pb_attach_step_artifacts(
        assay,
        list(token = "stored")
    )
    expect_identical(
        S4Vectors::metadata(attached)$pb_step_artifacts,
        list(token = "stored")
    )
    expect_error(
        proBatch:::.pb_attach_step_artifacts(assay, "invalid"),
        "`artifacts` must be a list",
        fixed = TRUE
    )
})
