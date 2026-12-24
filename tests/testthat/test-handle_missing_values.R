test_that("public missing-policy validation returns canonical settings visibly", {
    default <- withVisible(pb_validate_missing_policy())
    expect_true(default$visible)
    expect_identical(default$value, list(policy = "error", fill_value = NULL))

    for (policy in c("error", "keep", "drop_features")) {
        validated <- expect_silent(withVisible(pb_validate_missing_policy(
            policy
        )))
        expect_true(validated$visible)
        expect_identical(
            validated$value,
            list(policy = policy, fill_value = NULL)
        )
    }

    for (fill in list(
        0L,
        pi,
        c(replacement = -1L),
        structure(0, class = "missing_fill"),
        matrix(0L, 1, 1, dimnames = list("value", "fill")),
        structure(0, provenance = list(source = "unchanged"))
    )) {
        validated <- expect_silent(withVisible(pb_validate_missing_policy(
            "fill",
            fill_value = fill
        )))
        expect_true(validated$visible)
        expect_identical(
            validated$value,
            list(policy = "fill", fill_value = fill)
        )
    }
})

test_that("public missing-policy validation rejects noncanonical policies", {
    invalid <- list(
        NULL,
        character(),
        c("error", "keep"),
        NA_character_,
        "",
        "anything",
        "k",
        "error ",
        "ERROR",
        "remove",
        "rm",
        "REMOVE",
        TRUE,
        FALSE,
        0,
        list("keep"),
        factor("keep")
    )
    for (policy in invalid) {
        pb_test_expect_warnings(
            expect_error(pb_validate_missing_policy(policy), "`missing`"),
            character()
        )
    }
})

test_that("canonical policies reject attributes instead of stripping them", {
    for (policy in c("keep", "fill")) {
        attributed <- list(
            c(selected = policy),
            structure(policy, class = "missing_policy"),
            matrix(policy, 1, 1),
            structure(policy, provenance = "caller")
        )
        for (value in attributed) {
            expect_error(
                pb_validate_missing_policy(
                    value,
                    fill_value = if (policy == "fill") 0 else NULL
                ),
                "without attributes"
            )
        }
    }
})

test_that("canonical fill requires one finite non-missing numeric value", {
    invalid <- list(
        NULL,
        numeric(),
        c(0, 1),
        NA_real_,
        NaN,
        Inf,
        -Inf,
        TRUE,
        "0",
        list(0),
        factor("0"),
        as.Date("2024-01-01"),
        1 + 2i,
        structure(Inf, class = "missing_fill")
    )
    for (fill in invalid) {
        expect_error(
            pb_validate_missing_policy("fill", fill_value = fill),
            "`fill_value`.*finite.*numeric"
        )
    }

    for (policy in c("error", "keep", "drop_features")) {
        for (fill in list(0, numeric())) {
            expect_error(
                pb_validate_missing_policy(policy, fill_value = fill),
                "`fill_value` is only valid"
            )
        }
    }
})

test_that("missing-value policy defaults to an explicit error", {
    matrix <- matrix(
        c(1, NA_real_, 3, 4),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )

    expect_error(
        handle_missing_values(
            matrix,
            "method cannot operate with missing values"
        ),
        "method cannot operate with missing values"
    )
    expect_error(
        handle_missing_values(
            matrix,
            "unused",
            fill_the_missing = NULL
        ),
        "NULL.*ambiguous"
    )

    complete <- matrix
    complete[is.na(complete)] <- 0
    expect_error(
        handle_missing_values(
            complete,
            "unused",
            fill_the_missing = NULL
        ),
        "NULL.*ambiguous"
    )
})

test_that("canonical keep, drop_features, and fill policies are deterministic", {
    matrix <- matrix(
        c(1, NA_real_, 3, 4, 5, 6),
        nrow = 3,
        byrow = TRUE,
        dimnames = list(c("f1", "f2", "f3"), c("s1", "s2"))
    )

    kept <- expect_silent(handle_missing_values(
        matrix,
        "unused",
        fill_the_missing = "keep"
    ))
    expect_identical(kept, matrix)

    dropped <- pb_test_expect_warnings(
        handle_missing_values(
            matrix,
            "unused",
            fill_the_missing = "drop_features"
        ),
        "removed 1 rows and 0 columns",
        fixed = TRUE
    )
    expect_identical(rownames(dropped), c("f2", "f3"))
    expect_identical(colnames(dropped), colnames(matrix))

    filled <- expect_silent(handle_missing_values(
        matrix,
        "unused",
        fill_the_missing = "fill",
        fill_value = -1
    ))
    expect_false(anyNA(filled))
    expect_identical(unname(filled[1, 2]), -1)
})

test_that("drop_features never removes matching sample columns", {
    matrix <- matrix(
        # fmt: skip
        c(
            1, 2, 3,
            2, 1, NA,
            3, NA, 1
        ),
        nrow = 3,
        byrow = TRUE,
        dimnames = list(paste0("f", 1:3), paste0("s", 1:3))
    )

    result <- pb_test_expect_warnings(
        handle_missing_values(
            matrix,
            "unused",
            fill_the_missing = "drop_features"
        ),
        "removed 2 rows and 0 columns",
        fixed = TRUE
    )

    expect_identical(dim(result), c(1L, 3L))
    expect_identical(rownames(result), "f1")
    expect_identical(colnames(result), colnames(matrix))
})

test_that("drop_features reports only removals that occur", {
    complete <- matrix(
        1:6,
        nrow = 3,
        dimnames = list(paste0("f", 1:3), paste0("s", 1:2))
    )
    expect_identical(
        expect_silent(handle_missing_values(
            complete,
            "unused",
            fill_the_missing = "drop_features"
        )),
        complete
    )

    incomplete <- complete
    incomplete[, 1] <- NA_real_
    result <- pb_test_expect_warnings(
        handle_missing_values(
            incomplete,
            "unused",
            fill_the_missing = "drop_features"
        ),
        "removed 3 rows and 0 columns",
        fixed = TRUE
    )
    expect_identical(dim(result), c(0L, 2L))
})

test_that("legacy missing values translate with one deprecation warning", {
    matrix <- matrix(
        c(1, NA_real_, 3, 4),
        nrow = 2,
        byrow = TRUE,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )

    kept <- pb_test_expect_warnings(
        handle_missing_values(
            matrix,
            "unused",
            fill_the_missing = FALSE
        ),
        "deprecated.*keep"
    )
    expect_true(anyNA(kept))

    filled <- pb_test_expect_warnings(
        handle_missing_values(
            matrix,
            "unused",
            fill_the_missing = 0
        ),
        "deprecated.*fill"
    )
    expect_identical(unname(filled[1, 2]), 0)

    for (legacy in c("remove", "rm", "REMOVE")) {
        dropped <- pb_test_expect_warnings(
            handle_missing_values(
                matrix,
                "unused",
                fill_the_missing = legacy
            ),
            c("deprecated.*drop_features", "removed 1 rows and 0 columns")
        )
        expect_identical(rownames(dropped), "f2")
    }
})

test_that("legacy numeric translation preserves scalar storage and attributes", {
    for (legacy in list(
        c(replacement = 0L),
        structure(0, class = "missing_fill"),
        matrix(0L, 1, 1)
    )) {
        translated <- pb_test_expect_warnings(
            .pb_normalize_missing_policy(legacy),
            "deprecated.*fill"
        )
        expect_identical(
            translated,
            list(policy = "fill", fill_value = legacy)
        )
    }
})

test_that("legacy translation retains validation and deprecation warning order", {
    for (legacy in list(numeric(), c(0, 1), NA_real_, Inf)) {
        pb_test_expect_warnings(
            expect_error(
                .pb_normalize_missing_policy(legacy),
                "legacy numeric.*finite"
            ),
            character()
        )
    }
    pb_test_expect_warnings(
        expect_error(
            .pb_normalize_missing_policy(0, fill_value = 1),
            "legacy numeric"
        ),
        character()
    )

    for (legacy in list(FALSE, "remove")) {
        pb_test_expect_warnings(
            expect_error(
                .pb_normalize_missing_policy(legacy, fill_value = 0),
                "`fill_value` is only valid"
            ),
            "deprecated"
        )
    }
})

test_that("matrix handling validates canonical settings even on complete input", {
    complete <- matrix(1:4, nrow = 2)
    expect_error(
        handle_missing_values(
            complete,
            "unused",
            fill_the_missing = c(selected = "keep")
        ),
        "`fill_the_missing`.*without attributes"
    )
})

test_that("missing-value handling requires a numeric matrix", {
    matrix <- matrix(
        c(1, NA_real_, 3, 4),
        nrow = 2,
        dimnames = list(c("f1", "f2"), c("s1", "s2"))
    )

    expect_error(
        handle_missing_values(
            as.data.frame(matrix),
            "unused",
            fill_the_missing = "keep"
        ),
        "numeric matrix"
    )

    character_matrix <- matrix(c("1", NA_character_), nrow = 1)
    expect_error(
        handle_missing_values(
            character_matrix,
            "unused",
            fill_the_missing = "keep"
        ),
        "numeric matrix"
    )
})
