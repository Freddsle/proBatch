test_that("per-assay arguments are matched by position or name and recycled", {
    assays <- paste0("assay", 1:4)
    split_arg <- proBatch:::.pb_split_arg_by_assay
    titles <- c("title1", "title2", "title3")

    expect_true(all(vapply(split_arg(titles, assays), identical, NA, titles)))
    expect_identical(
        proBatch:::.pb_resolve_titles(assays, titles),
        c("title1", "title2", "title3", "title3")
    )
    named <- split_arg(c(assay1 = "x", assay3 = "z"), assays[1:3])
    expect_identical(unlist(named, use.names = FALSE), c("x", "z", "z"))
})
test_that(".pb_resolve_assay_for_input validates NA assay names", {
    object <- structure(list(), class = "ProBatchFeatures")

    expect_error(
        proBatch:::`.pb_resolve_assay_for_input`(
            object,
            pbf_name = NA_character_
        ),
        "`pbf_name` must contain exactly one non-empty assay name."
    )
})

test_that(".pb_resolve_assays_for_input validates and deduplicates selections", {
    object <- structure(
        list(assay1 = 1, assay2 = 2),
        class = "ProBatchFeatures"
    )

    expect_equal(
        proBatch:::`.pb_resolve_assays_for_input`(
            object = object,
            pbf_name = c("assay1", "assay1", "assay2"),
            deduplicate = TRUE
        ),
        c("assay1", "assay2")
    )
    expect_error(
        proBatch:::`.pb_resolve_assays_for_input`(
            object = object,
            pbf_name = c("assay1", "", NA_character_)
        ),
        "non-missing, non-empty assay names"
    )
    expect_error(
        proBatch:::`.pb_resolve_assays_for_input`(
            object = object,
            pbf_name = character()
        ),
        "non-missing, non-empty assay names"
    )
})

test_that(".pb_prepare_multi_assay splits off a shared title", {
    object <- structure(
        list(
            "feature::log2_on_raw" = 1,
            "feature::log2_on_medianNorm_on_raw" = 2
        ),
        class = "ProBatchFeatures"
    )
    prepared <- proBatch:::.pb_prepare_multi_assay(
        object = object,
        pbf_name = NULL,
        dots = list(),
        plot_title = NULL,
        default_title_fun = function(x) x
    )

    expect_identical(prepared$shared_title, "feature::log2")
    expect_identical(unname(prepared$titles), c("raw", "medianNorm - raw"))
})

test_that(".pb_handle_missing_wrapper preserves diagnostic legacy policies", {
    symmetric <- diag(3)
    dimnames(symmetric) <- list(paste0("f", 1:3), paste0("f", 1:3))
    symmetric[1, 3] <- NA_real_
    symmetric[3, 1] <- NA_real_

    removed <- pb_test_expect_warnings(
        suppressMessages(proBatch:::.pb_handle_missing_wrapper(
            data_matrix = symmetric,
            warning_message = "diagnostic requires complete data",
            fill_the_missing = NULL
        )),
        c(
            "diagnostic requires complete data",
            "removed 2 rows and 2 columns"
        ),
        fixed = TRUE
    )
    expect_identical(dim(removed), c(1L, 1L))
    expect_identical(rownames(removed), "f2")
    expect_identical(colnames(removed), "f2")
})
