test_that("supplied designs align rows without converting storage or columns", {
    design <- matrix(
        1:6,
        3,
        dimnames = list(c("s3", "s1", "s2"), c(" second ", "first"))
    )
    required <- factor(c("s2", "s3", "s1"))
    for (input in list(
        design,
        design + 0,
        structure(design, class = c("numeric_design", "matrix", "array"))
    )) {
        before <- serialize(input, NULL)
        result <- pb_validate_design(input, required)
        expect_type(result, typeof(input))
        expect_identical(rownames(result), as.character(required))
        expect_identical(colnames(result), colnames(design))
        expect_equal(as.vector(result), c(3, 1, 2, 6, 4, 5))
        expect_identical(serialize(input, NULL), before)
    }

    singular <- design
    singular[, 2L] <- singular[, 1L]
    expect_identical(pb_validate_design(singular, rownames(singular)), singular)
})

test_that("supplied designs retain literal whitespace identifiers", {
    design <- matrix(
        1:6,
        3,
        dimnames = list(c("s1 ", "\u00a0", "\f"), c(" ", "\u00a0"))
    )
    result <- pb_validate_design(design, rev(rownames(design)))
    expect_identical(rownames(result), c("\f", "\u00a0", "s1 "))
    expect_identical(colnames(result), colnames(design))
    expect_error(
        pb_validate_design(design, c("s1", "\u00a0", "\f")),
        "missing required identifiers"
    )
})

test_that("supplied designs require finite values and exact row membership", {
    design <- matrix(1:4, 2, dimnames = list(c("s1", "s2"), c("a", "b")))
    for (value in c(NA_real_, NaN, Inf, -Inf)) {
        bad <- design
        bad[1L, 1L] <- value
        expect_error(pb_validate_design(bad, rownames(design)), "finite")
    }
    expect_error(
        pb_validate_design(design, c("s1", "absent")),
        "missing required"
    )
    expect_error(pb_validate_design(design, "s1"), "extra identifiers")
    expect_error(pb_validate_design(NULL, rownames(design)), "numeric matrix")
    expect_error(
        pb_validate_design(design[FALSE, , drop = FALSE], character()),
        "at least one"
    )
    colnames(design) <- c("a", "a")
    expect_error(
        pb_validate_design(design, c("s1", "s2")),
        "duplicate identifiers"
    )
})

test_that("matrix output policies control each axis membership and order", {
    input <- matrix(
        1:9,
        3,
        dimnames = list(c("f3", "f1", "f2"), c("s2", "s3", "s1"))
    )
    for (axis in c("features", "samples")) {
        take <- function(indices) {
            if (axis == "features") {
                input[indices, , drop = FALSE]
            } else {
                input[, indices, drop = FALSE]
            }
        }
        subset <- take(c(1L, 3L))
        args <- list(result = subset, input_matrix = input)
        expect_error(
            do.call(pb_validate_matrix_output, args),
            "preserve every input"
        )
        other <- setdiff(c("features", "samples"), axis)
        args[[other]] <- "subset"
        expect_error(
            do.call(pb_validate_matrix_output, args),
            "preserve every input"
        )
        args[[other]] <- "exact"
        args[[axis]] <- "subset"
        expect_identical(do.call(pb_validate_matrix_output, args), subset)

        reordered <- take(c(3L, 1L, 2L))
        expect_error(
            pb_validate_matrix_output(reordered, input),
            "preserve input"
        )
        expect_identical(
            pb_validate_matrix_output(reordered, input, preserve_order = FALSE),
            reordered
        )
        args$result <- take(c(3L, 1L))
        expect_error(do.call(pb_validate_matrix_output, args), "preserve input")
        args$preserve_order <- FALSE
        expect_identical(do.call(pb_validate_matrix_output, args), args$result)

        identifiers <- dimnames(args$result)
        identifiers[[match(axis, c("features", "samples"))]][[1L]] <- "unknown"
        dimnames(args$result) <- identifiers
        expect_error(
            do.call(pb_validate_matrix_output, args),
            "unknown identifier"
        )
    }
})

test_that("matrix output exceptional-value permissions are independent", {
    input <- matrix(1:4, 2, dimnames = list(c("f1", "f2"), c("s1", "s2")))
    values <- list(NA_real_, NaN, Inf, -Inf)
    flags <- c("allow_na", "allow_nan", "allow_infinite", "allow_infinite")
    for (i in seq_along(values)) {
        result <- input
        result[1L, 1L] <- values[[i]]
        args <- list(result = result, input_matrix = input)
        expect_error(
            do.call(pb_validate_matrix_output, args),
            "missing|infinite"
        )
        args[[flags[[i]]]] <- TRUE
        expect_identical(do.call(pb_validate_matrix_output, args), result)
        for (flag in unique(flags)) {
            args[[flag]] <- flag != flags[[i]]
        }
        expect_error(
            do.call(pb_validate_matrix_output, args),
            "missing|infinite"
        )
    }
})

test_that("matrix output validation preserves results and reads only reference axes", {
    result <- matrix(1:4, 2, dimnames = list(c("f1", "f2"), c("s1", "s2")))
    class(result) <- c("numeric_output", "matrix", "array")
    names(dimnames(result)) <- c("features", "samples")
    attr(result, "provenance") <- list(source = "unchanged")
    before <- serialize(result, NULL)
    reference <- matrix("ignored", 2, 2, dimnames = dimnames(result))
    for (input in list(reference, as.data.frame(reference))) {
        input_before <- serialize(input, NULL)
        validated <- withVisible(pb_validate_matrix_output(result, input))
        expect_false(validated$visible)
        expect_identical(validated$value, result)
        expect_identical(serialize(input, NULL), input_before)
    }
    expect_identical(serialize(result, NULL), before)
    rownames(result)[[1L]] <- " \t"
    expect_error(
        pb_validate_matrix_output(result, reference),
        "whitespace-only identifiers"
    )
})

test_that("matrix output validation rejects invalid policy choices and flags", {
    input <- matrix(1, dimnames = list("f1", "s1"))
    for (argument in c("features", "samples")) {
        for (value in list(
            NULL,
            character(),
            NA_character_,
            "sub",
            TRUE,
            c("exact", "subset")
        )) {
            args <- c(
                list(result = input, input_matrix = input),
                setNames(list(value), argument)
            )
            expect_error(do.call(pb_validate_matrix_output, args), argument)
        }
    }
    for (argument in c(
        "preserve_order",
        "allow_na",
        "allow_nan",
        "allow_infinite"
    )) {
        for (value in list(NULL, logical(), NA, 1, "TRUE", c(TRUE, FALSE))) {
            args <- c(
                list(result = input, input_matrix = input),
                setNames(list(value), argument)
            )
            expect_error(do.call(pb_validate_matrix_output, args), argument)
        }
    }
})
