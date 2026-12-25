# Helper: small tolerance for numeric comparisons
tol <- 1e-8


test_that("log_transform_dm: numeric matrix transforms correctly", {
    # Construct a small numeric matrix, including zeros and positive values
    mat <- matrix(c(0, 1, 2.5, 10), nrow = 2, ncol = 2)

    # Case 1: log2 with offset 0.5
    offset <- 0.5
    base <- 2
    expected_log2 <- log(mat + offset, base = base)
    result_log2 <- log_transform_dm(mat, log_base = base, offset = offset)
    expect_equal(result_log2, expected_log2)

    # Case 2: log10 with offset 1
    offset2 <- 1
    base2 <- 10
    expected_log10 <- log(mat + offset2, base = base2)
    result_log10 <- log_transform_dm(mat, log_base = base2, offset = offset2)
    expect_equal(result_log10, expected_log10)

    # Round-trip: log → unlog approximates original
    unlogged2 <- unlog_dm(result_log2, log_base = base, offset = offset)
    # Because of floating arithmetic, allow small tolerance
    expect_equal(unlogged2, mat, tolerance = tol)

    unlogged10 <- unlog_dm(result_log10, log_base = base2, offset = offset2)
    expect_equal(unlogged10, mat, tolerance = tol)
})

test_that("log_transform_dm: error on non-numeric matrix", {
    mat_char <- matrix(c("a", "b", "c", "d"), nrow = 2)
    expect_error(
        log_transform_dm(mat_char, log_base = 2, offset = 1),
        regexp = "data_matrix must be numeric"
    )
})

test_that("log functions warn when log_base is NULL", {
    mat <- matrix(1:4, nrow = 2)
    expect_warning(
        {
            out <- log_transform_dm(mat, log_base = NULL, offset = 1)
            # Should return original matrix
            expect_identical(out, mat)
        },
        regexp = "Log base is NULL"
    )

    expect_warning(
        {
            out2 <- unlog_dm(mat, log_base = NULL, offset = 1)
            expect_identical(out2, mat)
        },
        regexp = "Log base is NULL"
    )
    df_long <- data.frame(Intensity = 1:4)
    expect_warning(log_transform_df(df_long, log_base = NULL))
    expect_warning(unlog_df(df_long, log_base = NULL))
})

test_that("log_transform_df: data frame long format transforms correctly", {
    # Create a simple tibble with an "Intensity" column
    df_long <- tibble(
        Sample = rep(c("A", "B"), each = 3),
        Intensity = c(0, 1, 4, 0.2, 2.5, 10)
    )

    # Case: log_base = 2, offset = 0.5
    base <- 2
    offset <- 0.5
    df_logged <- log_transform_df(
        df_long,
        log_base = base,
        offset = offset,
        measure_col = "Intensity"
    )

    # Expect a new column "beforeLog_Intensity" equal to original
    expect_true("beforeLog_Intensity" %in% names(df_logged))
    expect_equal(df_logged$beforeLog_Intensity, df_long$Intensity)

    # Expect transformed column equals log(Intensity + offset, base = 2)
    expect_equal(
        df_logged$Intensity,
        log(df_long$Intensity + offset, base = base)
    )

    # Round-trip via unlog_df
    df_unlogged <- unlog_df(
        df_logged,
        log_base = base,
        offset = offset,
        measure_col = "Intensity"
    )
    # Should add "beforeUnLog_Intensity"
    expect_true("beforeUnLog_Intensity" %in% names(df_unlogged))
    # The “beforeUnLog_Intensity” should equal the logged values
    expect_equal(df_unlogged$beforeUnLog_Intensity, df_logged$Intensity)
    # The final Intensity should approximate original df_long$Intensity
    expect_equal(df_unlogged$Intensity, df_long$Intensity, tolerance = tol)
})
