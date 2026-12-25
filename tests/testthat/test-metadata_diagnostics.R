test_that("find_duplicated_columns detects duplicates in data frames", {
    df <- data.frame(
        a = c(1, NA, 3, NA),
        b = c(1, NA, 3, NA),
        c = c(0, 2, 4, 6),
        d = c("x", "y", "z", "w"),
        e = c("x", "y", "z", "w"),
        stringsAsFactors = FALSE
    )

    duplicates <- find_duplicated_columns(df)
    pairs <- vapply(
        duplicates,
        function(x) paste(sort(x), collapse = ","),
        character(1)
    )

    expect_setequal(pairs, c("a,b", "d,e"))
    expect_identical(find_duplicated_columns(df["a"]), list())
})

test_that("find_duplicated_columns assigns default names when absent", {
    unnamed <- data.frame(c(1, 2), c(1, 2))
    colnames(unnamed) <- NULL

    duplicates <- find_duplicated_columns(unnamed)
    expect_identical(duplicates, list(c("V1", "V2")))
})

# Example data with a duplicated column in the sample and feature annotations
make_metadata_pbf <- function() {
    pb_test_load_example_data()
    data(
        example_peptide_annotation,
        package = "proBatch",
        envir = environment()
    )
    example_sample_annotation$Diet_copy <- example_sample_annotation$Diet
    pbf <- ProBatchFeatures(
        data_matrix = example_proteome_matrix,
        sample_annotation = example_sample_annotation,
        sample_id_col = "FullRunName",
        name = "raw"
    )

    peptides <- example_peptide_annotation[
        match(
            rownames(example_proteome_matrix),
            example_peptide_annotation$peptide_group_label
        ),
    ]
    peptides$Protein_copy <- peptides$ProteinName
    SummarizedExperiment::rowData(pbf[["feature::raw"]]) <-
        S4Vectors::DataFrame(data.frame(
            peptides,
            row.names = "peptide_group_label"
        ))
    pbf
}

test_that("find_duplicated_columns.ProBatchFeatures inspects sample, feature, and custom data", {
    pbf <- make_metadata_pbf()
    expect_identical(
        find_duplicated_columns(pbf),
        list(c("Diet", "Diet_copy"))
    )

    row_pairs <- find_duplicated_columns(
        pbf,
        component = "rowData",
        assay = "feature::raw"
    )
    row_strings <- vapply(
        row_pairs,
        function(x) paste(sort(x), collapse = ","),
        character(1)
    )
    expect_true("ProteinName,Protein_copy" %in% row_strings)

    custom_df <- data.frame(x = 1:3, y = 1:3)
    custom_pairs <- find_duplicated_columns(pbf, df = custom_df)
    expect_identical(custom_pairs, list(c("x", "y")))
})

test_that("metadata diagnostics accept data.table inputs", {
    dt <- data.table::data.table(
        a = c(1, NA, 3, NA),
        b = c(1, NA, 3, NA),
        c = c("x", "y", "z", "w"),
        d = c("x", "y", "z", "w")
    )

    dup <- find_duplicated_columns(dt)
    dup_pairs <- vapply(
        dup,
        function(x) paste(sort(x), collapse = ","),
        character(1)
    )
    expect_setequal(dup_pairs, c("a,b", "c,d"))

    summary_dt <- metadata_column_summary(dt)
    expect_s3_class(summary_dt, "data.frame")
    expect_true("a" %in% summary_dt$colname)

    filtered_dt <- filter_metadata_columns(
        data.table::copy(dt),
        duplicate_keep = "pattern",
        duplicate_pattern = "^a$",
        min_non_na = 2
    )
    expect_s3_class(filtered_dt, "data.table")
    expect_identical(names(filtered_dt), c("a", "c"))
    expect_setequal(attr(filtered_dt, "dropped_duplicates"), c("b", "d"))
})

test_that("metadata_column_summary handles data frames", {
    df <- data.frame(
        a = c(1, 1, NA, 2),
        b = c(NA, NA, NA, NA),
        c = c("x", "y", "z", "z"),
        stringsAsFactors = FALSE
    )

    summary_sorted <- metadata_column_summary(df)
    expect_equal(summary_sorted$colname, c("b", "a", "c"))
    expect_equal(summary_sorted$n_unique[summary_sorted$colname == "b"], 0)
    expect_equal(summary_sorted$n_NA[summary_sorted$colname == "a"], 1)
    expect_equal(summary_sorted$pct_NA[summary_sorted$colname == "a"], 25)

    summary_unsorted <- metadata_column_summary(df, sort = FALSE)
    expect_equal(summary_unsorted$colname, c("a", "b", "c"))
})

test_that("metadata_column_summary.ProBatchFeatures summarises object metadata", {
    pbf <- make_metadata_pbf()
    col_summary <- metadata_column_summary(pbf)
    diet_row <- col_summary[col_summary$colname == "Diet_copy", , drop = FALSE]
    expect_equal(
        diet_row$n_unique,
        length(unique(colData(pbf)$Diet))
    )

    row_summary <- metadata_column_summary(
        pbf,
        component = "rowData",
        assay = "feature::raw"
    )
    expect_true("Protein_copy" %in% row_summary$colname)

    custom_df <- data.frame(u = c(1, 2, 3), v = c(1, 2, 3))
    custom_summary <- metadata_column_summary(pbf, df = custom_df)
    expect_identical(custom_summary$colname, c("u", "v"))
})

test_that("ProBatchFeatures metadata methods share rowData assay resolution rules", {
    pbf <- pb_test_make_pbf()
    for (method in list(
        find_duplicated_columns,
        metadata_column_summary,
        filter_metadata_columns
    )) {
        expect_no_error(method(pbf, component = "rowData"))
        expect_error(
            method(pbf, component = "rowData", assay = character(0)),
            "Provide an assay name via `assay` or ensure the object stores assays."
        )
    }
})

test_that("filter_metadata_columns handles duplicates by pattern", {
    df <- data.frame(
        check.names = FALSE,
        `factor value intensity` = c(1, 2, 3),
        intensity = c(1, 2, 3),
        other = c(3, 2, 1)
    )

    filtered <- filter_metadata_columns(
        df,
        duplicate_keep = "pattern",
        duplicate_pattern = "^factor value"
    )

    expect_equal(colnames(filtered), c("factor value intensity", "other"))
    dropped <- attr(filtered, "dropped_duplicates")
    expect_identical(dropped, "intensity")

    filtered_last <- filter_metadata_columns(df, duplicate_keep = "last")
    expect_equal(colnames(filtered_last), c("intensity", "other"))
})

test_that("filter_metadata_columns removes columns based on missingness thresholds", {
    df <- data.frame(
        a = c(1, NA, 3, 4),
        b = c(NA, NA, NA, NA),
        c = c(1, 2, NA, NA),
        stringsAsFactors = FALSE
    )

    filtered <- filter_metadata_columns(df, min_non_na = 3)
    expect_equal(colnames(filtered), "a")
    expect_equal(attr(filtered, "dropped_missing"), c("b", "c"))

    filtered_pct <- filter_metadata_columns(df, max_pct_na = 50)
    expect_equal(colnames(filtered_pct), "a")
})

test_that("filter_metadata_columns.ProBatchFeatures filters metadata and can update inplace", {
    pbf <- make_metadata_pbf()
    filtered_df <- filter_metadata_columns(
        pbf,
        duplicate_keep = "pattern",
        duplicate_pattern = "_copy$"
    )
    expect_false("Diet" %in% colnames(filtered_df))
    expect_true("Diet_copy" %in% colnames(filtered_df))

    assay_name <- "feature::raw"
    updated <- filter_metadata_columns(
        pbf,
        component = "rowData",
        duplicate_keep = "pattern",
        duplicate_pattern = "^Protein_copy$",
        inplace = TRUE
    )

    row_meta <- SummarizedExperiment::rowData(updated[[assay_name]])
    expect_false("ProteinName" %in% colnames(row_meta))
    expect_true("Protein_copy" %in% colnames(row_meta))
    info <- metadata(updated)$filter_metadata_columns
    expect_type(info, "list")
    expect_identical(info$component, "rowData")
    expect_identical(info$assay, assay_name)
    expect_true("ProteinName" %in% info$dropped_columns)
})
