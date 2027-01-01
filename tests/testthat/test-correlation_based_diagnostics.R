test_that("corr_matrix_plots", {
    data(example_proteome_matrix, package = "proBatch")
    peptides <- c("10231_QDVDVWLWQQEGSSK_2", "10768_RLESELDGLR_2")

    matrix_test <- example_proteome_matrix[peptides, ]
    corr_matrix <- cor(t(matrix_test), use = "complete.obs")
    expect_warning(
        corr_matrix_pheatmap <- plot_corr_matrix(corr_matrix),
        "annotation_row and / or annotation_col are not specified for heatmap"
    )
    expect_s3_class(corr_matrix_pheatmap, "pheatmap")
    expect_equal(
        corr_matrix_pheatmap$gtable$layout$name[4],
        "legend",
        ignore_attr = TRUE
    )
})

test_that("protein_corrplot_plots", {
    data(example_proteome_matrix, package = "proBatch")
    data(example_peptide_annotation, package = "proBatch")

    expect_warning(
        color_list <- sample_annotation_to_colors(
            sample_annotation = example_peptide_annotation,
            factor_columns = "Gene"
        ),
        "The following columns will not be mapped to colors: peptide_group_label, ProteinName"
    )
    suppressWarnings(
        corrplot <- plot_protein_corrplot(
            example_proteome_matrix,
            protein_name = "Haao",
            peptide_annotation = example_peptide_annotation,
            protein_col = "Gene",
            cluster_rows = TRUE,
            cluster_cols = TRUE,
            color_list = color_list
        )
    )

    expect_equal(corrplot$tree_row$method, "complete", ignore_attr = TRUE)
    expect_equal(corrplot$tree_row$dist.method, "euclidean", ignore_attr = TRUE)

    expect_equal(
        corrplot$tree_row$labels[1],
        "10231_QDVDVWLWQQEGSSK_2",
        ignore_attr = TRUE
    )
    expect_equal(
        corrplot$tree_row$labels[2],
        "10768_RLESELDGLR_2",
        ignore_attr = TRUE
    )
    expect_equal(
        corrplot$tree_row$labels[3],
        "1131_AQGSVALSVTQDPAR_2",
        ignore_attr = TRUE
    )
})

test_that("sample_corr_heatmap", {
    pb_test_load_example_data()

    specified_samples <- example_sample_annotation$FullRunName[
        which(example_sample_annotation$order %in% 110:115)
    ]

    expect_warning(
        sample_heatmap <- plot_sample_corr_heatmap(
            example_proteome_matrix,
            samples_to_plot = specified_samples,
            cluster_rows = TRUE,
            cluster_cols = TRUE,
            annotation_names_col = TRUE,
            annotation_legend = FALSE,
            show_colnames = FALSE
        ),
        "annotation_row and / or annotation_col are not specified for heatmap"
    )

    expect_equal(sample_heatmap$tree_row$method, "complete", ignore_attr = TRUE)
    expect_equal(
        sample_heatmap$tree_row$dist.method,
        "euclidean",
        ignore_attr = TRUE
    )

    expect_equal(sample_heatmap$tree_col$method, "complete", ignore_attr = TRUE)
    expect_equal(
        sample_heatmap$tree_col$dist.method,
        "euclidean",
        ignore_attr = TRUE
    )

    expect_equal(
        sample_heatmap$tree_row$labels[1],
        "I171013_BXD61_CD_ET2145_Run113",
        ignore_attr = TRUE
    )
    expect_equal(
        sample_heatmap$tree_row$labels[2],
        "I171013_BXD70_HF_ET1728_Run114",
        ignore_attr = TRUE
    )
    expect_equal(
        sample_heatmap$tree_row$labels[3],
        "I171016_BXD89_CD_ET2078_Run115",
        ignore_attr = TRUE
    )

    expect_equal(
        sample_heatmap$gtable$layout[[1]],
        c(1, 2, 4, 4, 4, 3),
        ignore_attr = TRUE
    )
    expect_equal(
        sample_heatmap$gtable$layout$name[[4]],
        "matrix",
        ignore_attr = TRUE
    )
})

test_that("sample_distribution_plot", {
    pb_test_load_example_data()

    matrix_test <- example_proteome_matrix[1:20, ]
    sample_dist <- plot_sample_corr_distribution(
        matrix_test,
        example_sample_annotation,
        batch_col = "MS_batch",
        biospecimen_id_col = "EarTag",
        plot_param = "batch_replicate"
    )

    expect_equal(
        as_label(sample_dist$mapping$x),
        "batch_replicate",
        ignore_attr = TRUE
    )
    expect_equal(
        as_label(sample_dist$mapping$y),
        "correlation",
        ignore_attr = TRUE
    )
})

test_that("calculate_sample_corr_distribution", {
    pb_test_load_example_data()

    matrix_test <- example_proteome_matrix[1:20, ]
    matrix_test[, 1] <- NA
    corr_distribution <- calculate_sample_corr_distr(
        data_matrix = matrix_test,
        repeated_samples = NULL,
        sample_annotation = example_sample_annotation,
        biospecimen_id_col = "EarTag",
        sample_id_col = "FullRunName",
        batch_col = "MS_batch"
    )

    expect_s3_class(corr_distribution, "data.frame")
    # Pairs without a correlation are kept
    expect_equal(nrow(corr_distribution), choose(ncol(matrix_test), 2))

    sample_cols <- paste("FullRunName", seq_len(2), sep = "_")

    expect_equal(
        "batch_replicate" %in% names(corr_distribution),
        TRUE,
        ignore_attr = TRUE
    )
    expect_equal(
        "correlation" %in% names(corr_distribution),
        TRUE,
        ignore_attr = TRUE
    )
    expect_equal(
        "replicate" %in% names(corr_distribution),
        TRUE,
        ignore_attr = TRUE
    )
    expect_equal(
        all(sample_cols %in% names(corr_distribution)),
        TRUE,
        ignore_attr = TRUE
    )
})

test_that("peptide_distribution_plots", {
    data(example_proteome_matrix, package = "proBatch")
    data(example_peptide_annotation, package = "proBatch")

    matrix_test <- example_proteome_matrix[1:20, ]
    peptide_dist <- plot_peptide_corr_distribution(
        data_matrix = matrix_test,
        peptide_annotation = example_peptide_annotation,
        protein_col = "Gene"
    )

    expect_equal(
        as_label(peptide_dist$mapping$x),
        "same_protein",
        ignore_attr = TRUE
    )
    expect_equal(
        as_label(peptide_dist$mapping$y),
        "correlation",
        ignore_attr = TRUE
    )

    expect_s3_class(peptide_dist$plot_env$corr_distribution, "data.frame")
    expect_equal(
        peptide_dist$plot_env$median_same_prot,
        0.7337642,
        tolerance = 1e-6
    )
})

make_corr_pbf_fixture <- function() {
    pb_test_load_example_data()
    data(example_peptide_annotation, package = "proBatch")

    matrix_small <- example_proteome_matrix[1:120, 1:20]
    sample_ann <- example_sample_annotation[
        match(colnames(matrix_small), example_sample_annotation$FullRunName),
    ]
    pbf <- suppressMessages(ProBatchFeatures(
        data_matrix = matrix_small,
        sample_annotation = sample_ann,
        sample_id_col = "FullRunName",
        name = "feature::raw"
    ))
    pbf <- suppressMessages(pb_transform(
        pbf,
        from = "feature::raw",
        steps = "log2",
        store_fast_steps = TRUE
    ))

    assay_name <- pb_current_assay(pbf)
    matrix_log <- suppressMessages(pb_assay_matrix(pbf, assay = assay_name))
    peptide_ann <- example_peptide_annotation[
        match(
            rownames(matrix_log),
            example_peptide_annotation$peptide_group_label
        ),
    ]
    peptide_ann <- peptide_ann[
        !is.na(peptide_ann$peptide_group_label),
        ,
        drop = FALSE
    ]

    list(
        pbf = pbf,
        sample_ann = sample_ann,
        peptide_ann = peptide_ann,
        # The same annotations with their identifiers only in the row names
        sample_ann_rows = data.frame(sample_ann, row.names = "FullRunName"),
        peptide_ann_rows = data.frame(
            peptide_ann,
            row.names = "peptide_group_label"
        )
    )
}

test_that("calculate_sample_corr_distr() supports explicit PBF assay selection", {
    fixture <- make_corr_pbf_fixture()
    pbf <- fixture$pbf
    sample_ann <- fixture$sample_ann

    current_assay <- pb_current_assay(pbf)
    raw_assay <- names(pbf)[1]

    corr_default <- calculate_sample_corr_distr(
        pbf,
        sample_annotation = fixture$sample_ann_rows,
        batch_col = "MS_batch",
        biospecimen_id_col = "EarTag"
    )
    corr_current <- calculate_sample_corr_distr(
        pbf,
        sample_annotation = sample_ann,
        batch_col = "MS_batch",
        biospecimen_id_col = "EarTag",
        pbf_name = current_assay
    )
    expect_equal(corr_default$correlation, corr_current$correlation)

    corr_raw <- calculate_sample_corr_distr(
        pbf,
        sample_annotation = sample_ann,
        batch_col = "MS_batch",
        biospecimen_id_col = "EarTag",
        pbf_name = raw_assay
    )
    corr_raw_expected <- calculate_sample_corr_distr(
        pb_assay_matrix(pbf, assay = raw_assay),
        sample_annotation = sample_ann,
        batch_col = "MS_batch",
        biospecimen_id_col = "EarTag"
    )
    expect_equal(corr_raw$correlation, corr_raw_expected$correlation)
})

test_that("plot_sample_corr_distribution() supports explicit PBF assay selection", {
    fixture <- make_corr_pbf_fixture()
    pbf <- fixture$pbf
    sample_ann <- fixture$sample_ann

    raw_assay <- names(pbf)[1]

    plot_raw <- plot_sample_corr_distribution(
        pbf,
        sample_annotation = sample_ann,
        batch_col = "MS_batch",
        biospecimen_id_col = "EarTag",
        plot_param = "batch_replicate",
        pbf_name = raw_assay
    )
    plot_raw_expected <- plot_sample_corr_distribution(
        pb_assay_matrix(pbf, assay = raw_assay),
        sample_annotation = sample_ann,
        batch_col = "MS_batch",
        biospecimen_id_col = "EarTag",
        plot_param = "batch_replicate"
    )
    expect_equal(
        plot_raw$plot_env$corr_distribution$correlation,
        plot_raw_expected$plot_env$corr_distribution$correlation
    )
})

test_that("plot_sample_corr_heatmap() supports explicit PBF assay selection", {
    fixture <- make_corr_pbf_fixture()
    pbf <- fixture$pbf
    sample_ann <- fixture$sample_ann

    raw_assay <- names(pbf)[1]
    samples_subset <- sample_ann$FullRunName[1:6]

    heatmap_default <- suppressWarnings(plot_sample_corr_heatmap(
        pbf,
        sample_annotation = sample_ann,
        samples_to_plot = samples_subset,
        sample_id_col = "FullRunName",
        cluster_rows = TRUE,
        cluster_cols = TRUE
    ))
    expect_false(inherits(heatmap_default, "pheatmap"))

    heatmap_raw <- plot_sample_corr_heatmap(
        pbf,
        sample_annotation = fixture$sample_ann_rows,
        samples_to_plot = samples_subset,
        sample_id_col = "FullRunName",
        cluster_rows = TRUE,
        cluster_cols = TRUE,
        pbf_name = raw_assay
    )
    heatmap_raw_expected <- plot_sample_corr_heatmap(
        pb_assay_matrix(pbf, assay = raw_assay),
        sample_annotation = sample_ann,
        samples_to_plot = samples_subset,
        sample_id_col = "FullRunName",
        cluster_rows = TRUE,
        cluster_cols = TRUE
    )
    expect_equal(
        heatmap_raw$tree_row$height,
        heatmap_raw_expected$tree_row$height
    )
    expect_equal(
        heatmap_raw$tree_col$height,
        heatmap_raw_expected$tree_col$height
    )
})

test_that("calculate_peptide_corr_distr() handles PBF assays and repeated annotation IDs", {
    fixture <- make_corr_pbf_fixture()
    pbf <- fixture$pbf
    peptide_ann <- fixture$peptide_ann

    current_assay <- pb_current_assay(pbf)
    raw_assay <- names(pbf)[1]

    corr_default <- calculate_peptide_corr_distr(
        pbf,
        peptide_annotation = fixture$peptide_ann_rows,
        protein_col = "Gene"
    )
    corr_current <- calculate_peptide_corr_distr(
        pbf,
        peptide_annotation = peptide_ann,
        protein_col = "Gene",
        pbf_name = current_assay
    )
    expect_equal(corr_default$correlation, corr_current$correlation)

    corr_raw <- calculate_peptide_corr_distr(
        pbf,
        peptide_annotation = peptide_ann,
        protein_col = "Gene",
        pbf_name = raw_assay
    )
    corr_raw_expected <- calculate_peptide_corr_distr(
        pb_assay_matrix(pbf, assay = raw_assay),
        peptide_annotation = peptide_ann,
        protein_col = "Gene"
    )
    expect_equal(corr_raw$correlation, corr_raw_expected$correlation)

    # p1 has two proteins, p10 is not annotated, and p3 has no values
    data_matrix <- rbind(
        p2 = c(1, 2, 3, 4),
        p10 = c(1, 3, 2, 4),
        p3 = NA,
        p1 = c(4, 3, 2, 1)
    )
    annotation <- data.frame(
        peptide_group_label = c("p1", "p2", "p3", "p1"),
        ProteinName = c("A", "A", "A", "B")
    )
    expect_equal(
        calculate_peptide_corr_distr(data_matrix, annotation),
        data.frame(
            peptide_group_label_2 = c("p1", "p1", "p1", "p1", "p10"),
            peptide_group_label_1 = c("p10", "p10", "p2", "p2", "p2"),
            correlation = c(-0.8, -0.8, -1, -1, 0.8),
            ProteinName1 = c(NA, NA, "A", "A", "A"),
            ProteinName2 = c("A", "B", "A", "B", NA),
            same_protein = c(
                NA,
                NA,
                "same protein",
                "different proteins",
                NA
            )
        )
    )
})

test_that("plot_peptide_corr_distribution() supports explicit PBF assay selection", {
    fixture <- make_corr_pbf_fixture()
    pbf <- fixture$pbf
    peptide_ann <- fixture$peptide_ann

    raw_assay <- names(pbf)[1]

    plot_raw <- plot_peptide_corr_distribution(
        pbf,
        peptide_annotation = peptide_ann,
        protein_col = "Gene",
        pbf_name = raw_assay
    )
    plot_raw_expected <- plot_peptide_corr_distribution(
        pb_assay_matrix(pbf, assay = raw_assay),
        peptide_annotation = peptide_ann,
        protein_col = "Gene"
    )
    expect_equal(
        plot_raw$plot_env$corr_distribution$correlation,
        plot_raw_expected$plot_env$corr_distribution$correlation
    )
})

test_that("plot_protein_corrplot() accepts ProBatchFeatures inputs", {
    fixture <- make_corr_pbf_fixture()
    protein_corrplot <- suppressWarnings(plot_protein_corrplot(
        fixture$pbf,
        protein_name = "Acadl",
        peptide_annotation = fixture$peptide_ann_rows,
        protein_col = "Gene",
        cluster_rows = TRUE,
        cluster_cols = TRUE
    ))
    expect_s3_class(protein_corrplot, "pheatmap")
})

test_that("sample correlation heatmaps use pairwise-complete observations", {
    data_matrix <- rbind(
        c(1, 1, NA),
        c(2, 2, NA),
        c(1, NA, 1),
        c(2, NA, 2),
        c(NA, 1, 1),
        c(NA, 2, 2)
    )
    dimnames(data_matrix) <- list(
        paste0("f", seq_len(nrow(data_matrix))),
        paste0("s", seq_len(ncol(data_matrix)))
    )

    testthat::local_mocked_bindings(
        plot_corr_matrix = function(corr_matrix, ...) corr_matrix,
        .package = "proBatch"
    )

    corr_matrix <- NULL
    expect_message(
        corr_matrix <- plot_sample_corr_heatmap(
            data_matrix,
            cluster_rows = FALSE,
            cluster_cols = FALSE
        ),
        paste0(
            "Sample correlation heatmap: 0/6 features fully observed; ",
            "using pairwise.complete.obs."
        )
    )

    expect_equal(
        corr_matrix,
        stats::cor(data_matrix, use = "pairwise.complete.obs")
    )
})
