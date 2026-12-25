test_that("pvca_plot", {
    pb_test_load_example_data()

    matrix_test <- example_proteome_matrix[1:150, ]
    warn <- getOption("warn")
    pb_test_expect_warnings(
        pvca <- plot_PVCA(
            matrix_test,
            example_sample_annotation,
            technical_factors = c("MS_batch", "digestion_batch"),
            biological_factors = c("Diet", "Sex", "Strain")
        ),
        c(
            "PVCA cannot operate with missing values in the matrix",
            "filling missing values with -1"
        ),
        fixed = TRUE
    )

    expect_equal(
        pvca$data$weights[1],
        0.39166175,
        tolerance = 3e-2,
        ignore_attr = TRUE
    )
    expect_equal(
        as.character(pvca$data$label[3]),
        "MS_batch",
        ignore_attr = TRUE
    )
    expect_equal(
        as.character(pvca$data$label[2]),
        "Sex:Strain",
        ignore_attr = TRUE
    )

    expect_equal(pvca$data$category[1], "biological")
    expect_equal(pvca$data$category[3], "technical")
    expect_identical(getOption("warn"), warn)
})

test_that("calculate_PVCA rejects factors without sampled variation", {
    data_matrix <- matrix(
        seq_len(8),
        nrow = 2,
        dimnames = list(c("feature_1", "feature_2"), paste0("sample_", 1:4))
    )
    sample_annotation <- data.frame(
        FullRunName = colnames(data_matrix),
        constant_factor = rep("one_level", ncol(data_matrix)),
        stringsAsFactors = FALSE
    )

    expect_error(
        calculate_PVCA.default(
            data_matrix,
            sample_annotation,
            feature_id_col = NULL,
            factors_for_PVCA = "constant_factor"
        ),
        "^No PVCA factors with more than one sampled level\\.$"
    )
    expect_error(
        calculate_PVCA.default(
            data_matrix,
            sample_annotation["FullRunName"],
            feature_id_col = NULL,
            factors_for_PVCA = NULL
        ),
        "^No PVCA factors with more than one sampled level\\.$"
    )
})

pb_test_pvca_fixture <- function() {
    set.seed(11L)
    annotation <- data.frame(
        FullRunName = paste0("sample_", seq_len(20)),
        batch = rep(c("a", "b"), each = 10),
        condition = rep(rep(c("C", "D"), each = 5), 2),
        stringsAsFactors = FALSE
    )
    data_matrix <- matrix(
        stats::rnorm(200 * 20),
        nrow = 200,
        dimnames = list(
            paste0("feature_", seq_len(200)),
            annotation$FullRunName
        )
    )
    data_matrix[1:40, annotation$condition == "D"] <-
        data_matrix[1:40, annotation$condition == "D"] + 2
    data_matrix[, annotation$batch == "b"] <-
        data_matrix[, annotation$batch == "b"] + stats::rnorm(200, sd = 3)
    list(data_matrix = data_matrix, sample_annotation = annotation)
}

test_that("fixed PVCA measures a feature-specific batch effect and its removal", {
    fixture <- pb_test_pvca_fixture()
    args <- c(
        fixture,
        list(
            feature_id_col = NULL,
            factors_for_PVCA = c("batch", "condition"),
            model = "fixed",
            variance_threshold = 0
        )
    )
    before <- do.call(calculate_PVCA, args)
    expect_identical(names(before), c("weights", "label"))
    expect_identical(before$label, c("batch", "condition", "resid"))
    expect_equal(sum(before$weights), 1)
    expect_equal(
        before$weights[before$label == "batch"],
        0.88,
        tolerance = 0.02
    )
    expect_identical(do.call(calculate_PVCA, args), before)

    for (batch in c("a", "b")) {
        selected <- fixture$sample_annotation$batch == batch
        args$data_matrix[, selected] <- args$data_matrix[, selected] -
            rowMeans(args$data_matrix[, selected])
    }
    after <- do.call(calculate_PVCA, args)
    expect_equal(sum(after$weights), 1)
    expect_lt(after$weights[after$label == "batch"], 1e-3)
    expect_gt(
        after$weights[after$label == "condition"],
        before$weights[before$label == "condition"]
    )

    args$data_matrix <- fixture$data_matrix
    args$model <- "random"
    random <- suppressMessages(suppressWarnings(do.call(calculate_PVCA, args)))
    annotation <- fixture$sample_annotation
    rownames(annotation) <- annotation$FullRunName
    expression <- Biobase::ExpressionSet(
        assayData = fixture$data_matrix,
        phenoData = Biobase::AnnotatedDataFrame(annotation)
    )
    # pvca versions differ in preprocessing; preserve the installed backend.
    reference <- suppressMessages(suppressWarnings(pvca::pvcaBatchAssess(
        expression,
        c("batch", "condition"),
        threshold = 0.6
    )))
    expect_equal(random$weights, as.vector(reference$dat))
    expect_identical(random$label, reference$label)
    args$model <- NULL
    expect_equal(
        suppressMessages(suppressWarnings(do.call(calculate_PVCA, args))),
        random
    )
})

test_that("fixed PVCA follows sequential ANOVA and declared unbalanced term order", {
    fixture <- pb_test_pvca_fixture()
    selected <- c(1:10, 11:13, 16:20)
    data_matrix <- fixture$data_matrix[, selected, drop = FALSE]
    annotation <- fixture$sample_annotation[selected, , drop = FALSE]
    eig <- eigen(
        stats::cor(data_matrix - rowMeans(data_matrix)),
        symmetric = TRUE
    )
    positive <- which(eig$values > max(eig$values) * 1e-10)
    results <- list()

    for (threshold in c(0.6, 1)) {
        retained <- if (threshold == 1) {
            length(positive)
        } else {
            max(
                3L,
                which(
                    cumsum(eig$values[positive]) /
                        sum(eig$values[positive]) >=
                        threshold
                )[1]
            )
        }
        components <- seq_len(retained)
        eigen_weights <- eig$values[components] / sum(eig$values[components])
        for (term_order in list(
            c("batch", "condition"),
            c("condition", "batch")
        )) {
            reference <- vapply(
                components,
                function(component) {
                    fit_data <- data.frame(
                        score = eig$vectors[, component],
                        batch = factor(annotation$batch),
                        condition = factor(annotation$condition)
                    )
                    fit <- stats::lm(
                        stats::reformulate(term_order, response = "score"),
                        data = fit_data
                    )
                    ss <- stats::anova(fit)[["Sum Sq"]]
                    ss / sum(ss)
                },
                numeric(3)
            )
            actual <- calculate_PVCA(
                data_matrix,
                annotation,
                feature_id_col = NULL,
                factors_for_PVCA = c("batch", "condition"),
                model = "fixed",
                term_order = term_order,
                pca_threshold = threshold,
                variance_threshold = 0
            )
            expect_identical(actual$label, c(term_order, "resid"))
            expect_equal(actual$weights, as.vector(reference %*% eigen_weights))
            if (threshold == 0.6) {
                results[[term_order[[1]]]] <-
                    stats::setNames(actual$weights, actual$label)
            }
        }
    }
    expect_gt(
        abs(results$batch[["batch"]] - results$condition[["batch"]]),
        0.01
    )
})

test_that("fixed PVCA aligns samples and balanced categorical effects ignore order", {
    fixture <- pb_test_pvca_fixture()
    args <- c(
        fixture,
        list(
            feature_id_col = NULL,
            factors_for_PVCA = c("batch", "condition"),
            model = "fixed",
            variance_threshold = 0
        )
    )
    original <- do.call(calculate_PVCA, args)
    args$term_order <- c("condition", "batch")
    reversed <- do.call(calculate_PVCA, args)
    expect_equal(
        reversed$weights[match(original$label, reversed$label)],
        original$weights
    )

    args$term_order <- NULL
    args$sample_annotation <- args$sample_annotation[20:1, , drop = FALSE]
    args$sample_annotation$condition <-
        as.integer(factor(args$sample_annotation$condition))
    expect_equal(do.call(calculate_PVCA, args), original)

    args$sample_annotation$constant <- "same"
    args$factors_for_PVCA <- c("batch", "constant", "condition")
    args$term_order <- c("batch", "condition")
    expect_equal(do.call(calculate_PVCA, args), original)
})

test_that("PVCA restricts both backends to the annotated samples", {
    fixture <- pb_test_pvca_fixture()
    annotated <- fixture$sample_annotation[1:16, , drop = FALSE]
    subset_matrix <- fixture$data_matrix[, annotated$FullRunName, drop = FALSE]
    args <- list(
        sample_annotation = annotated,
        feature_id_col = NULL,
        factors_for_PVCA = c("batch", "condition"),
        variance_threshold = 0
    )

    for (model in c("fixed", "random")) {
        expected <- suppressMessages(suppressWarnings(do.call(
            calculate_PVCA,
            c(list(data_matrix = subset_matrix, model = model), args)
        )))
        # Unannotated matrix columns only warn; the result must ignore them.
        actual <- suppressMessages(suppressWarnings(do.call(
            calculate_PVCA,
            c(list(data_matrix = fixture$data_matrix, model = model), args)
        )))
        expect_equal(actual, expected)
    }
})

test_that("fixed PVCA includes pairwise interactions only when requested", {
    fixture <- pb_test_pvca_fixture()
    annotation <- fixture$sample_annotation
    set.seed(35)
    interaction <- ifelse(annotation$batch == "b", 1, -1) *
        ifelse(annotation$condition == "D", 1, -1)
    data_matrix <- matrix(stats::rnorm(200 * 20), nrow = 200) +
        outer(stats::rnorm(200, sd = 4), interaction)
    dimnames(data_matrix) <- dimnames(fixture$data_matrix)
    args <- list(
        data_matrix = data_matrix,
        sample_annotation = annotation,
        feature_id_col = NULL,
        factors_for_PVCA = c("batch", "condition"),
        model = "fixed",
        variance_threshold = 0
    )
    additive <- do.call(calculate_PVCA, args)
    args$interactions <- TRUE
    interactive <- do.call(calculate_PVCA, args)
    expect_identical(additive$label, c("batch", "condition", "resid"))
    expect_identical(
        interactive$label,
        c("batch", "condition", "batch:condition", "resid")
    )
    expect_gt(interactive$weights[interactive$label == "batch:condition"], 0.8)
    expect_lt(
        interactive$weights[interactive$label == "resid"],
        additive$weights[additive$label == "resid"]
    )
    expect_equal(sum(interactive$weights), 1)
})

test_that("fixed PVCA handles aliased factors and fewer than three positive components", {
    fixture <- pb_test_pvca_fixture()
    annotation <- fixture$sample_annotation
    annotation$copy <- annotation$batch
    aliased <- calculate_PVCA(
        fixture$data_matrix,
        annotation,
        feature_id_col = NULL,
        factors_for_PVCA = c("batch", "copy", "condition"),
        model = "fixed",
        variance_threshold = 0
    )
    expect_identical(aliased$label, c("batch", "copy", "condition", "resid"))
    expect_equal(aliased$weights[aliased$label == "copy"], 0)
    expect_equal(sum(aliased$weights), 1)

    for (samples in list(c(1L, 11L), c(1L, 2L, 11L, 12L))) {
        small <- outer(
            c(-2, 1, 3),
            ifelse(annotation$batch[samples] == "a", -1, 1)
        )
        dimnames(small) <- list(
            paste0("feature_", 1:3),
            annotation$FullRunName[samples]
        )
        result <- calculate_PVCA(
            small,
            annotation[samples, , drop = FALSE],
            feature_id_col = NULL,
            factors_for_PVCA = "batch",
            model = "fixed",
            interactions = TRUE,
            pca_threshold = 1,
            variance_threshold = 0
        )
        expect_identical(result$label, c("batch", "resid"))
        expect_equal(result$weights, c(1, 0))
    }
})

test_that("fixed PVCA rejects invalid models, designs, and undefined correlation", {
    fixture <- pb_test_pvca_fixture()
    args <- c(
        fixture,
        list(
            feature_id_col = NULL,
            factors_for_PVCA = c("batch", "condition"),
            model = "fixed",
            variance_threshold = 0
        )
    )
    invalid <- list(
        list(model = "unknown"),
        list(interactions = NA),
        list(interactions = 1),
        list(interactions = c(TRUE, FALSE)),
        list(term_order = "batch"),
        list(term_order = c("batch", "batch")),
        list(term_order = c("batch", "unknown")),
        list(pca_threshold = 0),
        list(pca_threshold = 1.1),
        list(pca_threshold = NA),
        list(model = "random", interactions = TRUE),
        list(model = "random", term_order = c("batch", "condition"))
    )
    for (replacement in invalid) {
        expect_error(do.call(
            calculate_PVCA,
            utils::modifyList(args, replacement)
        ))
    }

    args$sample_annotation$batch[1] <- NA
    expect_error(do.call(calculate_PVCA, args), "missing|Missing|NA")
    args$sample_annotation <- fixture$sample_annotation
    args$data_matrix[1, 1] <- Inf
    expect_error(do.call(calculate_PVCA, args), "finite")
    args$data_matrix <- matrix(
        rep(seq_len(200), 20),
        nrow = 200,
        dimnames = dimnames(fixture$data_matrix)
    )
    expect_error(
        do.call(calculate_PVCA, args),
        "correlation|variation|variance"
    )
    args$data_matrix <- fixture$data_matrix[1, , drop = FALSE]
    expect_error(do.call(calculate_PVCA, args), "two|2")
})

test_that("calculate_PVCA ProBatchFeatures routes assays and preserves return shape", {
    pbf <- pb_test_make_pbf(n_rows = 8, n_cols = 4, add_log2 = TRUE)
    selected_assays <- rev(names(pbf))
    default_annotation <- as.data.frame(SummarizedExperiment::colData(pbf))

    annotations <- setNames(
        lapply(rev(selected_assays), function(assay_name) {
            annotation <- default_annotation
            annotation$route_marker <- assay_name
            annotation
        }),
        rev(selected_assays)
    )

    calls <- list()
    testthat::local_mocked_bindings(
        calculate_PVCA.default = function(
            data_matrix,
            sample_annotation,
            feature_id_col,
            sample_id_col,
            ...
        ) {
            calls[[length(calls) + 1L]] <<- list(
                data_matrix = data_matrix,
                sample_annotation = sample_annotation,
                dots = list(...)
            )
            data.frame(
                weights = nrow(data_matrix),
                label = sample_annotation$route_marker[[1]],
                stringsAsFactors = FALSE
            )
        },
        .package = "proBatch"
    )

    multi <- suppressMessages(calculate_PVCA(
        pbf,
        pbf_name = selected_assays,
        sample_annotation = annotations,
        pca_threshold = 0.75,
        model = "fixed",
        interactions = TRUE,
        term_order = c("condition", "batch")
    ))

    expect_type(multi, "list")
    expect_named(multi, selected_assays)
    expect_equal(
        unname(vapply(multi, function(result) result$label[[1]], character(1))),
        selected_assays
    )
    expect_length(calls, length(selected_assays))
    expect_equal(
        vapply(calls, function(call) call$dots$pca_threshold, numeric(1)),
        rep(0.75, length(selected_assays))
    )
    expect_equal(
        vapply(
            calls,
            function(call) call$sample_annotation$route_marker[[1]],
            character(1)
        ),
        selected_assays
    )
    for (i in seq_along(selected_assays)) {
        expect_equal(
            calls[[i]]$data_matrix,
            suppressMessages(pb_assay_matrix(pbf, selected_assays[[i]]))
        )
        expect_identical(calls[[i]]$dots$model, "fixed")
        expect_identical(calls[[i]]$dots$interactions, TRUE)
        expect_identical(calls[[i]]$dots$term_order, c("condition", "batch"))
    }

    calls <- list()
    single_assay <- selected_assays[[1]]
    single <- suppressMessages(calculate_PVCA(
        pbf,
        pbf_name = single_assay,
        sample_annotation = annotations[[single_assay]],
        pca_threshold = 0.5
    ))

    expect_s3_class(single, "data.frame")
    expect_identical(single$label[[1]], single_assay)
    expect_length(calls, 1L)
    expect_identical(calls[[1]]$dots$pca_threshold, 0.5)
})

test_that("prepare_PVCA_df normalizes residual labels and optionally writes CSV", {
    calculated <- data.frame(
        weights = c(0.20, 0.15, 0.10, 0.05, 0.03, 0.18, 0.17, 0.12),
        label = c(
            "Residuals",
            "Residual",
            "resid",
            "RESIDUAL",
            "bElOw 1%",
            "batch",
            "biology",
            "batch:biology"
        ),
        stringsAsFactors = FALSE
    )
    calculation_args <- NULL
    testthat::local_mocked_bindings(
        calculate_PVCA = function(...) {
            calculation_args <<- list(...)
            calculated
        },
        .package = "proBatch"
    )

    output_dir <- tempfile("prepared_pvca_")
    on.exit(unlink(output_dir, recursive = TRUE), add = TRUE)

    prepared <- prepare_PVCA_df.default(
        data_matrix = matrix(1, nrow = 1, ncol = 1),
        sample_annotation = data.frame(FullRunName = "sample_1"),
        feature_id_col = NULL,
        technical_factors = "batch",
        biological_factors = "biology",
        variance_threshold = 0.01,
        path_to_save_results = output_dir,
        model = "fixed",
        interactions = TRUE,
        term_order = c("biology", "batch")
    )

    expect_identical(calculation_args$model, "fixed")
    expect_identical(calculation_args$interactions, TRUE)
    expect_identical(calculation_args$term_order, c("biology", "batch"))

    residual_labels <- c(
        "Residuals",
        "Residual",
        "resid",
        "RESIDUAL",
        "bElOw 1%"
    )
    expect_true(all(
        prepared$category[prepared$label %in% residual_labels] == "residual"
    ))
    expect_identical(prepared$category[prepared$label == "batch"], "technical")
    expect_identical(
        prepared$category[prepared$label == "biology"],
        "biological"
    )
    expect_identical(
        prepared$category[prepared$label == "batch:biology"],
        "biol:techn"
    )

    output_file <- file.path(output_dir, "PVCA_results_aggregated.csv")
    expect_true(file.exists(output_file))
    saved <- utils::read.csv(output_file, stringsAsFactors = FALSE)
    expected <- as.data.frame(prepared, stringsAsFactors = FALSE)
    rownames(expected) <- NULL
    expect_equal(saved, expected)
})

test_that("PVCA plotting and multi-assay preparation forward fixed model options", {
    fixture <- pb_test_pvca_fixture()
    args <- c(
        fixture,
        list(
            feature_id_col = NULL,
            technical_factors = "batch",
            biological_factors = "condition",
            model = "fixed",
            interactions = TRUE,
            term_order = c("condition", "batch"),
            variance_threshold = 0
        )
    )
    prepared <- do.call(prepare_PVCA_df, args)
    plotted <- do.call(plot_PVCA, args)
    expect_s3_class(plotted, "ggplot")
    expect_equal(plotted$data$weights, prepared$weights)
    expect_equal(as.character(plotted$data$label), prepared$label)
    expect_true("condition:batch" %in% prepared$label)

    pbf <- suppressMessages(ProBatchFeatures(
        data_matrix = fixture$data_matrix,
        sample_annotation = fixture$sample_annotation,
        sample_id_col = "FullRunName",
        name = "feature::raw"
    ))
    pbf <- suppressMessages(pb_transform(
        pbf,
        from = "feature::raw",
        steps = "log2",
        store_fast_steps = TRUE,
        params_list = list(list(offset = 20))
    ))
    selected_assays <- rev(names(pbf))
    args$data_matrix <- pbf
    args$pbf_name <- selected_assays
    multi <- suppressMessages(do.call(prepare_PVCA_df, args))
    expect_named(multi, selected_assays)
    expect_equal(multi[["feature::raw"]], prepared)
    expect_true(all(vapply(
        multi,
        function(result) "condition:batch" %in% result$label,
        logical(1)
    )))

    args$stacked_bar <- TRUE
    stacked <- suppressMessages(do.call(plot_PVCA, args))
    expect_s3_class(stacked, "ggplot")
    expect_setequal(as.character(unique(stacked$data$assay)), selected_assays)
    for (assay in selected_assays) {
        actual <- stacked$data[stacked$data$assay == assay, ]
        expect_equal(
            actual$weights[match(
                multi[[assay]]$label,
                as.character(actual$label)
            )],
            multi[[assay]]$weights
        )
    }
})

test_that("plot_PVCA.df adds values to prepared data", {
    prepared <- data.frame(
        weights = c(0.2, 0.3, 0.5),
        label = c("Residual", "batch", "biology"),
        category = c("residual", "technical", "biological"),
        stringsAsFactors = FALSE
    )

    pvca_plot <- plot_PVCA.df(prepared, add_values = TRUE)

    expect_s3_class(pvca_plot, "ggplot")
    text_layers <- vapply(
        pvca_plot$layers,
        function(layer) inherits(layer$geom, "GeomText"),
        logical(1)
    )
    expect_true(any(text_layers))

    built <- ggplot2::ggplot_build(pvca_plot)
    expect_setequal(
        built$data[[which(text_layers)[1]]]$label,
        sprintf("%.2f", prepared$weights)
    )
})

test_that("plot_PVCA_stacked_from_saved rebuilds a core stacked summary", {
    pvca_dir <- tempfile("saved_pvca_")
    assay_a <- file.path(pvca_dir, "assay_a")
    assay_b <- file.path(pvca_dir, "assay_b")
    dir.create(assay_a, recursive = TRUE)
    dir.create(assay_b, recursive = TRUE)
    on.exit(unlink(pvca_dir, recursive = TRUE), add = TRUE)

    utils::write.csv(
        data.frame(
            label = c("Diet", "resid"),
            weights = c(0.7, 0.3),
            category = c("biological", "residual")
        ),
        file.path(assay_a, "PVCA_results_aggregated.csv"),
        row.names = FALSE
    )
    utils::write.csv(
        data.frame(
            label = c("Diet", "resid"),
            weights = c(0.2, 0.8),
            category = c("biological", "residual")
        ),
        file.path(assay_b, "PVCA_results_aggregated.csv"),
        row.names = FALSE
    )

    stacked <- plot_PVCA_stacked_from_saved(
        pvca_dir,
        sort_stacked = "Diet",
        stacked_plot_title = c("Saved", "PVCA"),
        category_order = c("biological", "residual")
    )

    expect_s3_class(stacked, "ggplot")
    expect_equal(stacked$labels$title, "Saved\nPVCA")
    expect_setequal(
        as.character(unique(stacked$data$assay)),
        c("assay_a", "assay_b")
    )
    expect_equal(levels(stacked$data$assay), c("assay_b", "assay_a"))
})
