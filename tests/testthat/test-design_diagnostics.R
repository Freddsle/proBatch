test_that("validate_batch_design flags duplicates, missingness, singleton batches, and nesting", {
    df <- data.frame(
        sample_id = c("s1", "s2", "s3", "s4", "s5", "s5"),
        batch = c("b1", "b1", "b2", "b2", "b2", "b3"),
        condition = c("A", "A", "A", "A", "A", "B"),
        cov1 = c(1, 2, NA, 4, 5, 6),
        stringsAsFactors = FALSE
    )

    res <- validate_batch_design(
        df,
        batch_col = "batch",
        condition_col = "condition",
        covariates = "cov1",
        sample_id_col = "sample_id",
        strict = FALSE
    )

    expect_s3_class(res, "pb_design_check")
    expect_true(any(grepl("Duplicated", res$errors)))
    expect_true(any(grepl("missing values", res$errors, ignore.case = TRUE)))
    expect_true(any(grepl("Single-sample", res$warnings)))
    expect_true(any(grepl("nested", res$warnings, ignore.case = TRUE)))
})

test_that("summarize_design detects rank deficiency with confounded factors", {
    df <- data.frame(
        batch = factor(rep(c("b1", "b2"), each = 3)),
        condition = factor(rep(c("b1", "b2"), each = 3))
    )

    summary <- summarize_design(
        df,
        batch_col = "batch",
        condition_col = "condition"
    )

    expect_s3_class(summary, "pb_design_summary")
    expect_true(summary$deficiency > 0)
    expect_true(length(summary$aliased_terms) > 0)
})

test_that("summarize_design drops non-informative one-level terms", {
    df <- data.frame(
        batch = factor(rep("b1", 6)),
        condition = factor(rep(c("A", "B"), each = 3)),
        covariate = factor(rep("only_level", 6)),
        stringsAsFactors = FALSE
    )

    summary <- summarize_design(
        df,
        batch_col = "batch",
        condition_col = "condition",
        covariates = "covariate"
    )

    expect_s3_class(summary, "pb_design_summary")
    expect_equal(summary$design_matrix_dim[["n_terms"]], 2)
    expect_true(any(grepl(
        "Dropped non-informative design terms",
        summary$notes
    )))
})

test_that("detect_nested_batches identifies nesting in synthetic metadata", {
    df <- data.frame(
        site = c("S1", "S1", "S2", "S2", "S3", "S3"),
        run = c("R1", "R1", "R1", "R1", "R2", "R2"),
        plate = c("P1", "P2", "P1", "P2", "P1", "P2"),
        stringsAsFactors = FALSE
    )

    res <- detect_nested_batches(df, batch_cols = c("site", "run", "plate"))

    expect_s3_class(res, "pb_nested_batches")
    expect_true(res$adjacency["run", "site"])
    expect_false(res$adjacency["site", "run"])
    expect_true(
        is.null(res$ordering) ||
            match("run", res$ordering) < match("site", res$ordering)
    )
})

test_that("detect_outlier_samples flags an injected outlier", {
    mat <- matrix(0, nrow = 2, ncol = 6)
    colnames(mat) <- paste0("s", 1:6)
    mat[, 6] <- 100

    out <- detect_outlier_samples(mat, n_pcs = 1, robust = FALSE, cutoff = 0.95)

    expect_s3_class(out, "pb_outliers")
    expect_true(out$is_outlier[out$sample_id == "s6"])
    expect_identical(attr(out, "outlier_mode"), "classical")
})

test_that("detect_outlier_samples falls back when robust fit flags whole batches", {
    skip_if_not_installed("MASS")

    set.seed(7)
    n_features <- 400
    batch_sizes <- c(40, 40, 10, 10, 10)
    batch_labels <- paste0("B", seq_along(batch_sizes))
    shift_means <- c(0, 0.2, 1.6, 2.0, 2.4)

    mat_list <- lapply(seq_along(batch_labels), function(i) {
        batch_noise <- matrix(
            rnorm(n_features * batch_sizes[i], sd = 0.9),
            nrow = n_features
        )
        batch_shift <- rnorm(n_features, mean = shift_means[i], sd = 0.2)
        batch_noise + batch_shift
    })
    mat <- do.call(cbind, mat_list)
    colnames(mat) <- paste0("s", seq_len(ncol(mat)))

    meta <- data.frame(
        batch = rep(batch_labels, times = batch_sizes),
        stringsAsFactors = FALSE
    )
    rownames(meta) <- colnames(mat)

    expect_warning(
        out <- detect_outlier_samples(
            mat,
            sample_annotation = meta,
            batch_col = "batch",
            n_pcs = 5,
            robust = TRUE,
            cutoff = 0.99
        ),
        "falling back to classical covariance"
    )

    batch_summary <- attr(out, "batch_summary")
    expect_true(max(batch_summary$pct_outliers, na.rm = TRUE) < 100)
    expect_identical(attr(out, "outlier_mode"), "classical_fallback")
})

test_that("subbatch_detection splits a batch with two clusters", {
    set.seed(42)
    n_features <- 40
    cluster1 <- matrix(rnorm(n_features * 10, mean = 0), nrow = n_features)
    cluster2 <- matrix(rnorm(n_features * 10, mean = 5), nrow = n_features)
    mat <- cbind(cluster1, cluster2)
    colnames(mat) <- paste0("s", 1:20)

    meta <- data.frame(
        sample_id = colnames(mat),
        batch = rep("B1", ncol(mat)),
        stringsAsFactors = FALSE
    )

    res <- subbatch_detection(
        mat,
        sample_annotation = meta,
        batch_col = "batch",
        n_pcs = 5,
        method = "kmeans",
        k_max = 3
    )

    expect_s3_class(res, "pb_subbatches")
    b1_row <- res$summary[res$summary$batch == "B1", , drop = FALSE]
    expect_true(nrow(b1_row) == 1)
    expect_true(b1_row$k >= 2)
    expect_true(length(unique(res$assignments$subbatch)) >= 2)
})

test_that("design diagnostics accept ProBatchFeatures inputs", {
    mat_outlier <- matrix(0, nrow = 2, ncol = 6)
    colnames(mat_outlier) <- paste0("s", 1:6)
    mat_outlier[, 6] <- 100
    meta_outlier <- data.frame(
        FullRunName = colnames(mat_outlier),
        batch = "B1",
        stringsAsFactors = FALSE
    )

    pbf_outlier <- suppressMessages(ProBatchFeatures(
        data_matrix = mat_outlier,
        sample_annotation = meta_outlier,
        sample_id_col = "FullRunName",
        name = "feature::raw"
    ))

    outliers <- detect_outlier_samples(
        pbf_outlier,
        batch_col = "batch",
        n_pcs = 1,
        robust = FALSE,
        cutoff = 0.95
    )
    expect_s3_class(outliers, "pb_outliers")
    expect_true(outliers$is_outlier[outliers$sample_id == "s6"])

    set.seed(42)
    n_features <- 40
    cluster1 <- matrix(rnorm(n_features * 10, mean = 0), nrow = n_features)
    cluster2 <- matrix(rnorm(n_features * 10, mean = 5), nrow = n_features)
    mat_subbatch <- cbind(cluster1, cluster2)
    colnames(mat_subbatch) <- paste0("s", 1:20)
    meta_subbatch <- data.frame(
        FullRunName = colnames(mat_subbatch),
        batch = rep("B1", ncol(mat_subbatch)),
        stringsAsFactors = FALSE
    )

    pbf_subbatch <- suppressMessages(ProBatchFeatures(
        data_matrix = mat_subbatch,
        sample_annotation = meta_subbatch,
        sample_id_col = "FullRunName",
        name = "feature::raw"
    ))

    subbatches <- subbatch_detection(
        pbf_subbatch,
        batch_col = "batch",
        n_pcs = 5,
        method = "kmeans",
        k_max = 3
    )
    expect_s3_class(subbatches, "pb_subbatches")
    b1_row <- subbatches$summary[
        subbatches$summary$batch == "B1",
        ,
        drop = FALSE
    ]
    expect_true(nrow(b1_row) == 1)
    expect_true(b1_row$k >= 2)
})

test_that("design diagnostics honor explicit pbf_name assay selection", {
    set.seed(1)
    n_features <- 120
    n_per_batch <- 20

    batch1 <- matrix(
        rexp(n_features * n_per_batch, rate = 1 / 100),
        nrow = n_features
    )
    batch2 <- matrix(
        rexp(n_features * n_per_batch, rate = 1 / 100),
        nrow = n_features
    )
    shifted_idx <- sample(seq_len(n_features), size = round(0.35 * n_features))
    batch2[shifted_idx, ] <- batch2[shifted_idx, ] *
        runif(length(shifted_idx), 1.8, 5.0)

    mat_raw <- cbind(batch1, batch2)
    rownames(mat_raw) <- paste0("f", seq_len(nrow(mat_raw)))
    colnames(mat_raw) <- paste0("s", seq_len(ncol(mat_raw)))
    mat_log <- log2(mat_raw + 1)

    meta <- data.frame(
        FullRunName = colnames(mat_raw),
        batch = rep(c("B1", "B2"), each = n_per_batch),
        stringsAsFactors = FALSE
    )

    pbf <- suppressMessages(ProBatchFeatures(
        data_matrix = mat_raw,
        sample_annotation = meta,
        sample_id_col = "FullRunName",
        name = "feature::raw"
    ))
    pbf <- pb_transform(pbf, from = "feature::raw", steps = "log2")

    raw_assay <- "feature::raw"
    log_assay <- as.character(utils::tail(get_operation_log(pbf)$to, 1))
    expect_false(identical(raw_assay, log_assay))

    out_raw_mat <- detect_outlier_samples(
        mat_raw,
        sample_annotation = meta,
        batch_col = "batch",
        n_pcs = 5,
        robust = FALSE,
        cutoff = 0.99
    )
    out_log_mat <- detect_outlier_samples(
        mat_log,
        sample_annotation = meta,
        batch_col = "batch",
        n_pcs = 5,
        robust = FALSE,
        cutoff = 0.99
    )
    out_raw_pbf <- detect_outlier_samples(
        pbf,
        pbf_name = raw_assay,
        sample_annotation = meta,
        batch_col = "batch",
        n_pcs = 5,
        robust = FALSE,
        cutoff = 0.99
    )
    out_log_pbf <- detect_outlier_samples(
        pbf,
        pbf_name = log_assay,
        sample_annotation = meta,
        batch_col = "batch",
        n_pcs = 5,
        robust = FALSE,
        cutoff = 0.99
    )

    expect_equal(out_raw_pbf$is_outlier, out_raw_mat$is_outlier)
    expect_equal(out_log_pbf$is_outlier, out_log_mat$is_outlier)
    expect_false(identical(out_raw_pbf$is_outlier, out_log_pbf$is_outlier))

    set.seed(123)
    sub_raw_mat <- subbatch_detection(
        mat_raw,
        sample_annotation = meta,
        batch_col = "batch",
        n_pcs = 5,
        method = "kmeans",
        k_max = 4
    )
    set.seed(123)
    sub_log_mat <- subbatch_detection(
        mat_log,
        sample_annotation = meta,
        batch_col = "batch",
        n_pcs = 5,
        method = "kmeans",
        k_max = 4
    )
    set.seed(123)
    sub_raw_pbf <- subbatch_detection(
        pbf,
        pbf_name = raw_assay,
        sample_annotation = meta,
        batch_col = "batch",
        n_pcs = 5,
        method = "kmeans",
        k_max = 4
    )
    set.seed(123)
    sub_log_pbf <- subbatch_detection(
        pbf,
        pbf_name = log_assay,
        sample_annotation = meta,
        batch_col = "batch",
        n_pcs = 5,
        method = "kmeans",
        k_max = 4
    )

    expect_equal(sub_raw_pbf$summary$k, sub_raw_mat$summary$k)
    expect_equal(sub_log_pbf$summary$k, sub_log_mat$summary$k)
    expect_false(identical(sub_raw_pbf$summary$k, sub_log_pbf$summary$k))
})


test_that("exact-design support separates rank from selected contrast estimability", {
    # Two complete C/D/E batches: absence of E does not erase D-C.
    design <- cbind(intercept = 1, D = rep(c(0, 1, 0), 2),
        E = rep(c(0, 0, 1), 2), batch2 = rep(c(0, 1), each = 3))
    rownames(design) <- paste0("s", seq_len(6))
    observed <- rbind(complete = rep(TRUE, 6),
        no_E = rep(c(TRUE, TRUE, FALSE), 2),
        no_C = rep(c(FALSE, TRUE, TRUE), 2),
        one_batch = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE),
        none = rep(FALSE, 6), no_E_again = rep(c(TRUE, TRUE, FALSE), 2))
    colnames(observed) <- rownames(design)
    contrasts <- list(D_C = c(D = 1), D_E = c(E = -1, D = 1),
        batch = c(batch2 = 1), zero = c(D = 0),
        tiny_D_C = c(D = 1e-12), scaled_D_C = c(D = -1e12))

    # Reordered samples require ID alignment; E first exercises QR pivoting
    # when that coefficient has no observations.
    support <- pb_design_support(design[c(6, 2, 4, 1, 5, 3),
        c("E", "intercept", "D", "batch2")], observed, contrasts)

    expect_identical(support$policy, "observed-design-qr-v2")
    expect_identical(support$tolerance, 1e-7)
    expect_identical(support$global,
        list(n_samples = 6L, n_columns = 4L, rank = 4L, full_rank = TRUE))
    expect_identical(support$design_columns, c("E", "intercept", "D", "batch2"))
    expect_identical(support$features$feature_id, rownames(observed))
    expect_identical(support$features$n_observed, c(6L, 4L, 4L, 3L, 0L, 4L))
    expect_identical(support$features$rank, c(4L, 3L, 3L, 3L, 0L, 3L))
    expect_identical(support$features$full_rank, c(TRUE, rep(FALSE, 5)))
    expected <- rbind(c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
        c(TRUE, FALSE, TRUE, TRUE, TRUE, TRUE),
        c(FALSE, TRUE, TRUE, TRUE, FALSE, FALSE),
        c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE),
        c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
        c(TRUE, FALSE, TRUE, TRUE, TRUE, TRUE))
    dimnames(expected) <- list(rownames(observed), names(contrasts))
    expect_identical(support$contrasts$features, expected)
    expect_identical(support$contrasts$global,
        setNames(rep(TRUE, length(contrasts)), names(contrasts)))
})

test_that("exact-design support reports global confounding without rejecting its contrasts", {
    design <- cbind(intercept = 1, condition = c(0, 0, 1, 1),
        batch = c(0, 0, 1, 1))
    rownames(design) <- paste0("s", seq_len(4))
    observed <- matrix(TRUE, 1, 4,
        dimnames = list("feature", rownames(design)))
    support <- pb_design_support(design, observed,
        list(sum = c(condition = 1, batch = 1), condition = c(condition = 1)))
    expect_identical(support$global$rank, 2L)
    expect_false(support$global$full_rank)
    expect_identical(support$contrasts$global, c(sum = TRUE, condition = FALSE))
    expect_identical(unname(support$contrasts$features[1, ]), c(TRUE, FALSE))
})

test_that("exact-design support detects confounding across nuisance units and offsets", {
    condition <- rep(c(0, 0, 1, 1), 2)
    x <- c(0, 0, 1, 1, 1, 1, 0, 0)
    z <- c(0, 0, 1, 1, 1e9, 2e9, 3e9, 4e9)
    covariates <- list(ordinary_units = x, scaled_nuisance = x * 1e-10,
        offset_baseline = z, shifted_nuisance = z + 1e9,
        small_units = x * 2^-400, large_units = x * 2^400,
        negative_units = -x * 2^400, large_offset = x + 2^40,
        small_shifted_units = (x + 2^30) * 2^-400,
        negative_shifted_units = (x - 2^30) * -2^400)
    observed <- matrix(c(rep(TRUE, 4), rep(FALSE, 4)), nrow = 1,
        dimnames = list("feature", paste0("s", 1:8)))

    for (case in names(covariates)) {
        design <- cbind(intercept = 1, condition = condition,
            covariate = covariates[[case]])
        rownames(design) <- colnames(observed)
        support <- pb_design_support(design, observed,
            list(effect = c(condition = 1)))

        # Globally the nuisance is independent. On observed rows it is a + b*g
        # with nonzero b, so (-a, -b, 1) is a null vector that changes g's
        # coefficient. Powers of two keep the added variations representable.
        expect_identical(support$global$rank, 3L, info = case)
        expect_identical(support$features$rank, 2L, info = case)
        expect_true(support$contrasts$global[["effect"]], info = case)
        expect_false(support$contrasts$features[1, 1], info = case)
    }
})

test_that("exact-design support preserves functionals under affine reparameterization", {
    design <- cbind(intercept = 1, condition = rep(c(0, 0, 1, 1), 2),
        covariate = c(0, 0, 1, 1, 1, 1, 0, 0))
    rownames(design) <- paste0("s", 1:8)
    observed <- rbind(partial = c(rep(TRUE, 4), rep(FALSE, 4)),
        complete = rep(TRUE, 8), again = c(rep(TRUE, 4), rep(FALSE, 4)),
        none = rep(FALSE, 8))
    colnames(observed) <- rownames(design)
    original <- cbind(effect = c(0, 1, 0), baseline = c(1, 0, 0),
        combined = c(0, 1, 1), zero = c(0, 0, 0))
    rownames(original) <- colnames(design)
    expected <- rbind(c(FALSE, TRUE, TRUE, TRUE), rep(TRUE, 4),
        c(FALSE, TRUE, TRUE, TRUE), c(FALSE, FALSE, FALSE, TRUE))
    dimnames(expected) <- list(rownames(observed), colnames(original))
    parameters <- list(c(offset = 0, scale = 2^-400),
        c(offset = 0, scale = 2^400), c(offset = 2^30, scale = 1),
        c(offset = 2^-370, scale = 2^-400),
        c(offset = 2^430, scale = -2^400))

    # On partial support, baseline is a design row and combined is the
    # difference of two rows. The individual effect is not orthogonal to
    # null vector (0, 1, -1). These truths do not require a decomposition.
    for (parameters_i in parameters) {
        transform <- diag(3)
        dimnames(transform) <- list(colnames(design), colnames(design))
        transform["intercept", "covariate"] <- parameters_i[["offset"]]
        transform["covariate", "covariate"] <- parameters_i[["scale"]]
        changed <- design %*% transform
        equivalent <- t(transform) %*% original
        contrasts <- lapply(seq_len(ncol(equivalent)), function(i) {
            equivalent[, i]
        })
        names(contrasts) <- colnames(equivalent)
        support <- pb_design_support(changed, observed, contrasts)
        expect_identical(support$features$rank, c(2L, 3L, 2L, 0L))
        expect_identical(support$contrasts$features, expected)

        if (parameters_i[["offset"]] != 0) {
            # Leaving the contrast unchanged changes the functional: the new
            # intercept alone has nonzero inner product with (-a, -b, 1).
            unchanged <- pb_design_support(changed, observed,
                list(intercept = c(intercept = 1)))
            expect_false(unchanged$contrasts$features["partial", "intercept"])
        }
    }
})

test_that("exact-design support retains residual contrast weights for constant columns", {
    observed <- matrix(TRUE, 1, 2,
        dimnames = list("feature", c("s1", "s2")))
    original <- cbind(intercept = c(1, 1), nuisance = c(0, 0))
    rownames(original) <- colnames(observed)
    shifted <- original
    shifted[, "nuisance"] <- 1e9
    before <- pb_design_support(original, observed,
        list(unsupported = c(intercept = 1, nuisance = 1),
            row_functional = c(intercept = 1)))
    after <- pb_design_support(shifted, observed,
        list(unsupported = c(intercept = 1, nuisance = 1e9 + 1),
            row_functional = c(intercept = 1, nuisance = 1e9)))

    # The shift transforms (1, 1) to (1, 1e9 + 1). Both differ from a row
    # functional by exactly one unit in the unobserved nuisance direction.
    expect_identical(before$global$rank, 1L)
    expect_identical(after$global$rank, 1L)
    expect_identical(before$contrasts$global,
        c(unsupported = FALSE, row_functional = TRUE))
    expect_identical(after$contrasts, before$contrasts)
})

test_that("exact-design support does not assume an intercept when shifting a nuisance", {
    design <- cbind(condition = rep(c(0, 0, 1, 1), 2),
        nuisance = c(0, 0, 1, 1, 1, 1, 0, 0))
    rownames(design) <- paste0("s", 1:8)
    observed <- matrix(c(rep(TRUE, 4), rep(FALSE, 4)), nrow = 1,
        dimnames = list("feature", rownames(design)))
    before <- pb_design_support(design, observed,
        list(effect = c(condition = 1)))
    design[, "nuisance"] <- design[, "nuisance"] + 1
    after <- pb_design_support(design, observed,
        list(effect = c(condition = 1)))

    # Without an intercept, the shift changes the model: observed rows
    # (0, 1) and (1, 2) span both coordinates, unlike (0, 0) and (1, 1).
    expect_identical(before$global$rank, 2L)
    expect_identical(after$global$rank, 2L)
    expect_identical(before$features$rank, 1L)
    expect_identical(after$features$rank, 2L)
    expect_false(before$contrasts$features[1, 1])
    expect_true(after$contrasts$features[1, 1])
})

test_that("exact-design support handles zero columns and empty support at extreme units", {
    observed <- rbind(partial = c(TRUE, FALSE), none = c(FALSE, FALSE),
        complete = c(TRUE, TRUE))
    colnames(observed) <- c("s1", "s2")
    contrasts <- list(location = c(location = 1), absent = c(absent = 1),
        zero = c(location = 0))
    expected <- rbind(c(TRUE, FALSE, TRUE), c(FALSE, FALSE, TRUE),
        c(TRUE, FALSE, TRUE))
    dimnames(expected) <- list(rownames(observed), names(contrasts))

    for (constant in c(2^400, -2^-400, 0)) {
        design <- cbind(absent = c(0, 0), location = rep(constant, 2))
        rownames(design) <- colnames(observed)
        support <- pb_design_support(design, observed, contrasts)
        if (constant == 0) {
            expected[, "location"] <- FALSE
        }
        expect_identical(support$global$rank, as.integer(constant != 0))
        expect_identical(support$features$rank,
            as.integer(c(constant != 0, FALSE, constant != 0)))
        expect_identical(support$contrasts$features, expected)
    }
})

test_that("exact-design support applies its tolerance to equilibrated near-dependence", {
    u <- c(-1, -1, 1, 1)
    w <- c(-1, 1, -1, 1)
    observed <- matrix(TRUE, 1, 4,
        dimnames = list("feature", paste0("s", 1:4)))

    # u and w are orthogonal and have equal norms. The residual of u + eps*w
    # after projecting onto 1 and u has relative norm approximately eps.
    # Both values are far from 1e-7; exact rank alone would be three in both.
    for (epsilon in c(1e-9, 1e-4)) {
        design <- cbind(intercept = 1, condition = u,
            nuisance = (u + epsilon * w) * 2^-400)
        rownames(design) <- colnames(observed)
        support <- pb_design_support(design, observed,
            list(effect = c(condition = 1)))
        expected_rank <- if (epsilon < 1e-7) 2L else 3L
        expect_identical(support$global$rank, expected_rank)
        expect_identical(support$features$rank, expected_rank)
        expect_identical(support$contrasts$global[["effect"]],
            epsilon > 1e-7)
    }
})

test_that("exact-design support preserves contrasts across floating-point magnitudes", {
    observed <- rbind(complete = c(TRUE, TRUE), none = c(FALSE, FALSE))
    colnames(observed) <- c("s1", "s2")
    for (units in list(c(design = 1e-308, contrast = 1e308),
            c(design = 1e308, contrast = 1e-308))) {
        design <- cbind(left = c(0, 1), right = c(0, 1)) * units[["design"]]
        rownames(design) <- colnames(observed)
        contrasts <- list(sum = c(left = 1, right = 1) * units[["contrast"]],
            individual = c(left = units[["contrast"]]), zero = c(left = 0))
        support <- pb_design_support(design, observed, contrasts)

        # Equal columns have null vector (1, -1), irrespective of units:
        # equal weights are estimable and an individual weight is not.
        expected <- rbind(c(TRUE, FALSE, TRUE), c(FALSE, FALSE, TRUE))
        dimnames(expected) <- list(rownames(observed), names(contrasts))
        expect_identical(support$features$rank, c(1L, 0L))
        expect_identical(support$contrasts$features, expected)

        design[,] <- 0
        unsupported <- pb_design_support(design, observed, contrasts)
        expected[, "sum"] <- FALSE
        expect_identical(unsupported$global$rank, 0L)
        expect_identical(unsupported$contrasts$features, expected)
    }

    design <- cbind(anchor = rep(1e-308, 2), left = c(2, 4), right = c(2, 4))
    rownames(design) <- colnames(observed)
    support <- pb_design_support(design, observed,
        list(anchor = c(anchor = 1), individual = c(left = 1)))
    # Twice the first row minus the second gives (1e-308, 0, 0), so the
    # anchor functional belongs to the row space even at these small units.
    expect_identical(support$global$rank, 2L)
    expect_identical(support$contrasts$global,
        c(anchor = TRUE, individual = FALSE))
    expect_identical(unname(support$contrasts$features["none", ]),
        c(FALSE, FALSE))
})

test_that("exact-design support handles large scaled row functionals with offsets", {
    design <- cbind(intercept = c(1, 1), left = c(2, 3), right = c(2, 3))
    rownames(design) <- c("s1", "s2")
    observed <- matrix(TRUE, 1, 2,
        dimnames = list("feature", rownames(design)))
    support <- pb_design_support(design, observed,
        list(row_functional = c(intercept = 8e307, left = 1.6e308,
                right = 1.6e308),
            unsupported = c(intercept = 8e307, left = 1.6e308)))

    # The first functional is 8e307 times the first design row; the second
    # is not orthogonal to null vector (0, 1, -1). Both inputs are finite.
    expect_identical(support$global$rank, 2L)
    expect_identical(support$contrasts$global,
        c(row_functional = TRUE, unsupported = FALSE))
    expect_identical(unname(support$contrasts$features[1, ]), c(TRUE, FALSE))
})

test_that("exact-design support rejects unusable masks and contrast identifiers", {
    design <- matrix(1, 2, 1, dimnames = list(c("s1", "s2"), "intercept"))
    observed <- matrix(TRUE, 1, 2, dimnames = list("f1", rownames(design)))
    expect_null(pb_design_support(design, observed)$contrasts)
    missing_mask <- observed
    missing_mask[1, 1] <- NA
    expect_error(pb_design_support(design, missing_mask), "logical matrix without NA")
    expect_error(pb_design_support(design, observed * 1), "logical matrix")
    expect_error(pb_design_support(design, observed, list(unknown = c(absent = 1))),
        "missing required identifiers")
    colnames(observed)[2] <- "absent_sample"
    expect_error(pb_design_support(design, observed), "missing required identifiers")
})
