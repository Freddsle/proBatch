test_that("public identifier matching returns unnamed positions in required order", {
    required <- c(second = "s2", first = "s1")
    supplied <- c(left = "s1", right = "s2")
    before <- serialize(list(required, supplied), NULL)

    expect_silent(positions <- pb_match_identifiers(required, supplied))
    expect_identical(positions, c(2L, 1L))
    expect_identical(serialize(list(required, supplied), NULL), before)
})

test_that("public identifier matching applies explicit extra identifier policies", {
    required <- c("s2", "s1")
    supplied <- c("s1", "extra", "s2")

    expect_error(
        pb_match_identifiers(required, supplied),
        "extra identifiers.*extra"
    )
    expect_error(
        pb_match_identifiers(required, supplied, extras = "error"),
        "extra identifiers.*extra"
    )
    expect_silent(
        positions <- pb_match_identifiers(required, supplied, extras = "ignore")
    )
    expect_identical(positions, c(3L, 1L))

    for (extras in list(
        NULL,
        character(),
        NA_character_,
        TRUE,
        "err",
        "ign",
        "unknown",
        c("error", "ignore"),
        factor("error")
    )) {
        expect_error(
            pb_match_identifiers("s1", "s1", extras = extras),
            "`extras`"
        )
    }
})

test_that("public identifier matching requires every requested identifier", {
    for (extras in c("error", "ignore")) {
        expect_error(
            pb_match_identifiers(c("s2", "s1"), "s1", extras = extras),
            "missing required identifiers.*s2"
        )
        expect_error(
            pb_match_identifiers("s1", "other", extras = extras),
            "missing required identifiers.*s1"
        )
    }
})

test_that("public identifier matching rejects duplicates on both sides", {
    for (extras in c("error", "ignore")) {
        expect_error(
            pb_match_identifiers(c("s1", "s1"), "s1", extras = extras),
            "required.*duplicate identifiers.*s1"
        )
        expect_error(
            pb_match_identifiers("s1", c("s1", "s1"), extras = extras),
            "supplied.*duplicate identifiers.*s1"
        )
        expect_error(
            pb_match_identifiers(
                "s1",
                c("extra", "s1", "extra"),
                extras = extras
            ),
            "supplied.*duplicate identifiers.*extra"
        )
    }
})

test_that("public identifier matching rejects missing and empty identifiers", {
    for (invalid in list(
        c("s1", NA_character_),
        c("s1", ""),
        factor(c("s1", NA_character_)),
        factor(c("s1", ""))
    )) {
        expect_error(
            pb_match_identifiers(invalid, "s1"),
            "required.*NA or empty"
        )
        expect_error(
            pb_match_identifiers("s1", invalid, extras = "ignore"),
            "supplied.*NA or empty"
        )
    }
})

test_that("public identifier matching accepts characters and factor labels only", {
    required <- factor(c("s2", "s1"), levels = c("s2", "s1", "unused"))
    supplied <- ordered(c("s1", "s2"), levels = c("unused", "s1", "s2"))
    expect_identical(pb_match_identifiers(required, supplied), c(2L, 1L))
    expect_identical(
        pb_match_identifiers(required, c("s1", "s2")),
        c(2L, 1L)
    )
    expect_identical(
        pb_match_identifiers(c("s2", "s1"), supplied),
        c(2L, 1L)
    )

    invalid <- list(
        NULL,
        1,
        1L,
        TRUE,
        1 + 1i,
        as.raw(1L),
        list("s1"),
        matrix("s1"),
        array("s1", c(1L, 1L, 1L)),
        data.frame(id = "s1")
    )
    for (value in invalid) {
        expect_error(
            pb_match_identifiers(value, "s1"),
            "required.*character vector or factor"
        )
        expect_error(
            pb_match_identifiers("s1", value),
            "supplied.*character vector or factor"
        )
    }
})

test_that("public identifier matching distinguishes empty vectors from NULL", {
    for (empty in list(character(), factor(character(), levels = "unused"))) {
        expect_identical(pb_match_identifiers(empty, empty), integer())
        expect_identical(
            pb_match_identifiers(empty, "s1", extras = "ignore"),
            integer()
        )
        expect_error(
            pb_match_identifiers(empty, "s1", extras = "error"),
            "extra identifiers.*s1"
        )
        expect_error(
            pb_match_identifiers("s1", empty, extras = "ignore"),
            "missing required identifiers.*s1"
        )
    }
})

test_that("public identifier matching preserves literal whitespace", {
    supplied <- c("s1", " s1", "s1 ", " ", "\t")
    expect_identical(
        pb_match_identifiers(c("\t", " ", "s1 ", " s1", "s1"), supplied),
        c(5L, 4L, 3L, 2L, 1L)
    )
    expect_error(
        pb_match_identifiers("s1", " s1", extras = "ignore"),
        "missing required identifiers"
    )
})

test_that("identifier positions preserve annotation and role storage types", {
    annotation <- S4Vectors::DataFrame(
        group = ordered(
            c("low", "high", "low"),
            levels = c("low", "high", "unused")
        ),
        numeric_role = c(1.5, 2.5, 3.5),
        integer_role = 1:3,
        row.names = c("s1", "extra", "s2")
    )
    annotation$payload <- list(list(source = "s1"), NULL, c("a", "b"))
    annotation$compressed <- S4Vectors::Rle(c(1L, 1L, 3L))
    S4Vectors::metadata(annotation) <- list(origin = "typed annotation")
    before <- serialize(annotation, NULL)

    positions <- pb_match_identifiers(
        c("s2", "s1"),
        rownames(annotation),
        extras = "ignore"
    )
    aligned <- annotation[positions, , drop = FALSE]

    expect_s4_class(aligned, "DataFrame")
    expect_identical(rownames(aligned), c("s2", "s1"))
    expect_identical(
        aligned$group,
        ordered(c("low", "low"), levels = c("low", "high", "unused"))
    )
    expect_identical(aligned$numeric_role, c(3.5, 1.5))
    expect_identical(aligned$integer_role, c(3L, 1L))
    expect_identical(aligned$payload, list(c("a", "b"), list(source = "s1")))
    expect_identical(aligned$compressed, S4Vectors::Rle(c(3L, 1L)))
    expect_identical(
        S4Vectors::metadata(aligned),
        S4Vectors::metadata(annotation)
    )
    expect_identical(annotation$group[positions], aligned$group)
    expect_identical(annotation$integer_role[positions], aligned$integer_role)
    expect_identical(serialize(annotation, NULL), before)
})

test_that("shared identifier validation rejects missing and duplicate IDs", {
    expect_error(
        proBatch:::.pb_validate_identifiers(NULL, "Sample axis"),
        "must be named"
    )
    expect_error(
        proBatch:::.pb_validate_identifiers(c("s1", ""), "Sample axis"),
        "NA or empty"
    )
    expect_error(
        proBatch:::.pb_validate_identifiers(c("s1", "s1"), "Sample axis"),
        "duplicate identifiers.*s1"
    )
    expect_identical(
        proBatch:::.pb_validate_identifiers(
            c("s1", "s1"),
            "Long samples",
            require_unique = FALSE
        ),
        c("s1", "s1")
    )
})

test_that("long-key validation rejects duplicate feature/sample pairs", {
    duplicate <- data.frame(
        feature = c("f1", "f1"),
        sample = c("s1", "s1"),
        value = c(1, 2)
    )

    expect_error(
        proBatch:::.pb_validate_long_keys(
            duplicate,
            feature_id_col = "feature",
            sample_id_col = "sample"
        ),
        "duplicate feature/sample keys.*f1/s1"
    )
})
