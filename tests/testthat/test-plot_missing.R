toy_matrix <- matrix(
    # fmt: skip
    c(
        10, NA, 12,
        7, 8, 9,
        NA, 5, 6
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(paste0("prot", 1:3), paste0("S", 1:3))
)

toy_matrix2 <- matrix(
    # fmt: skip
    c(
        NA, 2, 3,
        4, NA, 6,
        7, 8, 9
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(paste0("prot", 1:3), paste0("S", 1:3))
)

toy_sa <- data.frame(
    FullRunName = colnames(toy_matrix),
    Condition = c("A", "B", "B"),
    Lab = c("L1", "L1", "L2"),
    Label = paste("Sample", seq_len(ncol(toy_matrix))),
    stringsAsFactors = FALSE
)
rownames(toy_sa) <- toy_sa$FullRunName

pbf_toy <- ProBatchFeatures(
    data_matrix = toy_matrix,
    sample_annotation = toy_sa,
    sample_id_col = "FullRunName",
    name = "toy"
)

toy_assay <- pb_current_assay(pbf_toy)
toy_assay_alt <- paste0(toy_assay, "_alt")

se_alt <- SummarizedExperiment(
    assays = list(intensity = toy_matrix2),
    colData = colData(pbf_toy[[toy_assay]])
)

pbf_multi <- proBatch:::.pb_add_assay_with_link(
    pbf_toy,
    se = se_alt,
    to = toy_assay_alt,
    from = toy_assay
)

test_that(".pb_truncate_heatmap_labels shortens long labels by default", {
    labels <- c(
        "short_label",
        "123456789012345",
        "1234567890123456",
        NA_character_
    )

    expect_equal(
        .pb_truncate_heatmap_labels(labels),
        c("short_label", "123456789012345", "1234567890...", NA_character_)
    )
    expect_null(.pb_truncate_heatmap_labels(NULL))
})

test_that(".pb_group_missing_matrix aggregates observed fractions by group", {
    grouped <- .pb_group_missing_matrix(
        data_matrix = toy_matrix,
        sample_annotation = toy_sa,
        sample_id_col = "FullRunName",
        color_by = "Condition",
        drop_complete = FALSE
    )

    expected <- matrix(
        # fmt: skip
        c(
            1, 1, 0,
            0.5, 1, 1
        ),
        nrow = 3,
        dimnames = list(
            rownames(toy_matrix),
            c("Condition=A", "Condition=B")
        )
    )

    expect_equal(grouped$matrix, expected)
    expect_equal(grouped$annotation$Condition, c("A", "B"))
    expect_equal(grouped$annotation$.group_size, c(1L, 2L))
    expect_equal(
        grouped$annotation$.group_label,
        c("Condition=A (n=1)", "Condition=B (n=2)")
    )
})

test_that(".pb_group_missing_matrix binarizes grouped fractions at 0.5 when requested", {
    grouped <- .pb_group_missing_matrix(
        data_matrix = toy_matrix,
        sample_annotation = toy_sa,
        sample_id_col = "FullRunName",
        color_by = "Condition",
        drop_complete = FALSE,
        force_binarization = TRUE
    )

    expected <- matrix(
        # fmt: skip
        c(
            1, 1, 0,
            1, 1, 1
        ),
        nrow = 3,
        dimnames = list(
            rownames(toy_matrix),
            c("Condition=A", "Condition=B")
        )
    )

    expect_equal(grouped$matrix, expected)
})

test_that(".pb_group_missing_matrix applies numeric binarization before drop_complete", {
    grouped <- .pb_group_missing_matrix(
        data_matrix = toy_matrix,
        sample_annotation = toy_sa,
        sample_id_col = "FullRunName",
        color_by = "Condition",
        drop_complete = TRUE,
        force_binarization = 0.75
    )

    expected <- matrix(
        # fmt: skip
        c(
            1, 0,
            0, 1
        ),
        nrow = 2,
        dimnames = list(
            c("prot1", "prot3"),
            c("Condition=A", "Condition=B")
        )
    )

    expect_equal(grouped$matrix, expected)
})

test_that(".pb_group_missing_matrix supports multi-column grouping", {
    grouped <- .pb_group_missing_matrix(
        data_matrix = toy_matrix,
        sample_annotation = toy_sa,
        sample_id_col = "FullRunName",
        color_by = c("Condition", "Lab"),
        drop_complete = TRUE
    )

    expected <- matrix(
        # fmt: skip
        c(
            1, 0,
            0, 1,
            1, 1
        ),
        nrow = 2,
        dimnames = list(
            c("prot1", "prot3"),
            c(
                "Condition=A | Lab=L1",
                "Condition=B | Lab=L1",
                "Condition=B | Lab=L2"
            )
        )
    )

    expect_equal(grouped$matrix, expected)
    expect_equal(grouped$annotation$Condition, c("A", "B", "B"))
    expect_equal(grouped$annotation$Lab, c("L1", "L1", "L2"))
    expect_equal(grouped$annotation$.group_size, c(1L, 1L, 1L))
})

test_that(".pb_group_missing_matrix preserves one-feature matrix dimensions", {
    one_feature <- toy_matrix[1L, , drop = FALSE]
    grouped <- .pb_group_missing_matrix(
        data_matrix = one_feature,
        sample_annotation = toy_sa,
        sample_id_col = "FullRunName",
        color_by = "Condition",
        drop_complete = FALSE
    )

    expected <- matrix(
        c(1, 0.5),
        nrow = 1L,
        dimnames = list(
            rownames(one_feature),
            c("Condition=A", "Condition=B")
        )
    )
    expect_equal(grouped$matrix, expected)

    result <- plot_grouped_NA_heatmap(
        one_feature,
        sample_annotation = toy_sa,
        color_by = "Condition",
        drop_complete = FALSE,
        draw = FALSE
    )
    expect_s3_class(result, "pheatmap")
})

test_that("binary distances match dist when the last block has one row", {
    rows <- seq_len(501L)
    binary <- outer(rows, 2:51, function(i, j) i %% j == 0L)
    rownames(binary) <- paste0("f", rows)

    distances <- .pb_binary_dist(binary)
    expect_identical(as.numeric(distances), as.numeric(stats::dist(binary)))
    expect_identical(attr(distances, "Labels"), rownames(binary))
})

test_that("missing-value heatmaps cluster features and support a single group", {
    observed <- outer(1:510, 0:53, function(i, j) i %/% 2^(j %% 9) %% 2)
    dimnames(observed) <- list(paste0("f", 1:510), paste0("S", 0:53))
    values <- replace(observed, observed == 0, NA)
    expect_row_tree <- function(expected, ...) {
        tree <- plot_NA_heatmap(values, draw = FALSE, ...)$tree_row
        parts <- setdiff(names(expected), "call")
        expect_identical(tree[parts], expected[parts])
    }
    expect_row_tree(hclust(dist(observed)))
    expect_row_tree(
        hclust(dist(observed, "manhattan")),
        clustering_distance_r = "manhattan"
    )

    one_group_annotation <- toy_sa
    one_group_annotation$Condition <- "only"

    result <- plot_grouped_NA_heatmap(
        toy_matrix,
        sample_annotation = one_group_annotation,
        color_by = "Condition",
        drop_complete = FALSE,
        draw = FALSE
    )

    expect_s3_class(result, "pheatmap")
})

test_that(".pb_group_missing_matrix keeps delimiter-bearing tuples separate", {
    collision_matrix <- matrix(
        c(1, NA_real_),
        nrow = 1L,
        dimnames = list("feature", c("S1", "S2"))
    )
    collision_annotation <- data.frame(
        First = c("x", "x | y"),
        Second = c("y | z", "z"),
        row.names = colnames(collision_matrix),
        stringsAsFactors = FALSE
    )

    grouped <- .pb_group_missing_matrix(
        data_matrix = collision_matrix,
        sample_annotation = collision_annotation,
        sample_id_col = NULL,
        color_by = c("First", "Second"),
        drop_complete = FALSE
    )

    expect_equal(dim(grouped$matrix), c(1L, 2L))
    expect_equal(unname(grouped$matrix), matrix(c(1, 0), nrow = 1L))
})

test_that(".pb_group_missing_matrix distinguishes missing and literal NA labels", {
    missing_matrix <- matrix(
        c(1, NA_real_),
        nrow = 1L,
        dimnames = list("feature", c("S1", "S2"))
    )
    missing_annotation <- data.frame(
        Group = c(NA_character_, "<NA>"),
        row.names = colnames(missing_matrix),
        stringsAsFactors = FALSE
    )

    grouped <- .pb_group_missing_matrix(
        data_matrix = missing_matrix,
        sample_annotation = missing_annotation,
        sample_id_col = NULL,
        color_by = "Group",
        drop_complete = FALSE
    )

    expect_equal(ncol(grouped$matrix), 2L)
    expect_equal(sort(as.numeric(grouped$matrix)), c(0, 1))
    expect_length(unique(colnames(grouped$matrix)), 2L)
    expect_true(any(startsWith(colnames(grouped$matrix), "Group=<missing>")))
    expect_true(any(startsWith(colnames(grouped$matrix), "Group=<NA>")))
    expect_equal(sum(is.na(grouped$annotation$Group)), 1L)
    expect_equal(sum(grouped$annotation$Group == "<NA>", na.rm = TRUE), 1L)

    prepared <- .pb_prepare_sample_annotation(
        sample_annotation = grouped$annotation,
        sample_id_col = NULL,
        color_by = "Group",
        label_by = ".group_label",
        sample_order = colnames(grouped$matrix),
        col_vector = NULL,
        allow_color_disable = FALSE
    )
    expect_equal(sum(is.na(prepared$annotation_col$Group)), 1L)
    expect_named(prepared$annotation_colors$Group, "<NA>")
})

test_that(".pb_group_missing_matrix protects generated metadata columns", {
    for (reserved_name in c(".group_key", ".group_size", ".group_label")) {
        reserved_annotation <- data.frame(
            value = c("small", "large", "large"),
            row.names = colnames(toy_matrix),
            stringsAsFactors = FALSE
        )
        names(reserved_annotation) <- reserved_name

        expect_error(
            .pb_group_missing_matrix(
                data_matrix = toy_matrix,
                sample_annotation = reserved_annotation,
                sample_id_col = NULL,
                color_by = reserved_name,
                drop_complete = FALSE
            ),
            "reserved names"
        )
    }
})

test_that(".pb_group_missing_matrix accepts a grouping column named No", {
    no_annotation <- data.frame(
        No = c("first", "second", "second"),
        row.names = colnames(toy_matrix),
        stringsAsFactors = FALSE
    )

    grouped <- .pb_group_missing_matrix(
        data_matrix = toy_matrix,
        sample_annotation = no_annotation,
        sample_id_col = NULL,
        color_by = "No",
        drop_complete = FALSE
    )

    expect_equal(ncol(grouped$matrix), 2L)
    result <- plot_grouped_NA_heatmap(
        toy_matrix,
        sample_annotation = no_annotation,
        color_by = "No",
        cluster_samples = FALSE,
        cluster_features = FALSE,
        draw = FALSE
    )
    expect_s3_class(result, "pheatmap")

    prepared <- .pb_prepare_sample_annotation(
        sample_annotation = grouped$annotation,
        sample_id_col = NULL,
        color_by = grouped$color_by,
        label_by = ".group_label",
        sample_order = colnames(grouped$matrix),
        col_vector = NULL,
        allow_color_disable = FALSE
    )
    expect_named(prepared$annotation_col, "No")
})

test_that("plot_grouped_NA_heatmap.default requires color_by", {
    expect_error(
        plot_grouped_NA_heatmap(
            toy_matrix,
            sample_annotation = toy_sa,
            draw = FALSE
        ),
        "require one or more metadata columns in `color_by`"
    )
})

test_that("plot_grouped_NA_heatmap.default validates force_binarization", {
    expect_error(
        plot_grouped_NA_heatmap(
            toy_matrix,
            sample_annotation = toy_sa,
            color_by = "Condition",
            force_binarization = 1.1,
            draw = FALSE
        ),
        "`force_binarization` must be FALSE, TRUE, or a single numeric value between 0 and 1."
    )
})


test_that("plot_NA_heatmap.ProBatchFeatures arranges multiple assays", {
    res <- plot_NA_heatmap(
        pbf_multi,
        pbf_name = c(toy_assay, toy_assay_alt),
        color_by = "Condition",
        label_by = "FullRunName",
        cluster_samples = FALSE,
        cluster_features = FALSE,
        show_row_dend = FALSE,
        show_column_dend = FALSE,
        drop_complete = FALSE,
        draw = FALSE
    )

    expect_type(res, "list")
    expect_s3_class(res$grob, "gtable")
    expect_length(res$heatmaps, 2L)
    expect_equal(names(res$heatmaps), c(toy_assay, toy_assay_alt))
    expect_true(all(vapply(
        res$heatmaps,
        inherits,
        logical(1),
        what = "pheatmap"
    )))

    all_assays <- plot_NA_heatmap(pbf_multi, draw = FALSE)
    expect_named(all_assays$heatmaps, names(pbf_multi))
})

test_that("plot_NA_heatmap.ProBatchFeatures accepts explicit main without collision", {
    res <- plot_NA_heatmap(
        pbf_toy,
        color_by = "Condition",
        label_by = "FullRunName",
        cluster_samples = FALSE,
        cluster_features = FALSE,
        show_row_dend = FALSE,
        show_column_dend = FALSE,
        drop_complete = FALSE,
        draw = FALSE,
        main = "Custom NA heatmap title"
    )

    expect_s3_class(res, "pheatmap")
})

test_that("plot_grouped_NA_heatmap.ProBatchFeatures supports grouped observed fractions", {
    res <- plot_grouped_NA_heatmap(
        pbf_multi,
        pbf_name = c(toy_assay, toy_assay_alt),
        color_by = c("Condition", "Lab"),
        cluster_samples = FALSE,
        cluster_features = FALSE,
        show_row_dend = FALSE,
        show_column_dend = FALSE,
        drop_complete = FALSE,
        draw = FALSE
    )

    expect_type(res, "list")
    expect_s3_class(res$grob, "gtable")
    expect_length(res$heatmaps, 2L)
    expect_equal(names(res$heatmaps), c(toy_assay, toy_assay_alt))
    expect_true(all(vapply(
        res$heatmaps,
        inherits,
        logical(1),
        what = "pheatmap"
    )))

    all_assays <- plot_grouped_NA_heatmap(
        pbf_multi,
        color_by = "Condition",
        draw = FALSE
    )
    expect_named(all_assays$heatmaps, names(pbf_multi))
})

test_that("multiple requested heatmaps remain arranged with one surviving assay", {
    complete_matrix <- matrix(
        seq_len(length(toy_matrix)),
        nrow = nrow(toy_matrix),
        dimnames = dimnames(toy_matrix)
    )
    complete_assay <- paste0(toy_assay, "_complete")
    complete_se <- SummarizedExperiment(
        assays = list(intensity = complete_matrix),
        colData = colData(pbf_toy[[toy_assay]])
    )
    pbf_with_complete <- proBatch:::.pb_add_assay_with_link(
        pbf_toy,
        se = complete_se,
        to = complete_assay,
        from = toy_assay
    )

    plot_file <- tempfile(fileext = ".pdf")
    grDevices::pdf(plot_file)
    on.exit(
        {
            grDevices::dev.off()
            unlink(plot_file)
        },
        add = TRUE
    )

    res <- pb_test_expect_warnings(
        plot_grouped_NA_heatmap(
            pbf_with_complete,
            pbf_name = c(toy_assay, complete_assay),
            color_by = "Condition",
            cluster_samples = FALSE,
            cluster_features = FALSE,
            drop_complete = TRUE,
            draw = TRUE
        ),
        c(
            paste0(
                "Assay '",
                complete_assay,
                "' has no rows with missing values"
            ),
            paste0("Skipping assay '", complete_assay, "'")
        ),
        fixed = TRUE
    )

    expect_type(res, "list")
    expect_s3_class(res$grob, "gtable")
    expect_length(res$heatmaps, 1L)
    expect_named(res$heatmaps, toy_assay)
    expect_s3_class(res$heatmaps[[1L]], "pheatmap")
})

# Opens another device first, as earlier plots do in an Rscript, and then the
# caller's png() device. Returns the device active after `draw_fun()` and
# whether the png() file was written.
draw_beside_other_device <- function(draw_fun) {
    target_file <- tempfile(fileext = ".png")
    grDevices::pdf(NULL)
    other_device <- grDevices::dev.cur()
    grDevices::png(target_file)
    target_device <- grDevices::dev.cur()
    on.exit(
        {
            for (device in c(target_device, other_device)) {
                if (device %in% grDevices::dev.list()) {
                    grDevices::dev.off(device)
                }
            }
            unlink(target_file)
        },
        add = TRUE
    )

    draw_fun()
    active_device <- grDevices::dev.cur()
    grDevices::dev.off(target_device)

    list(
        target_device = target_device,
        active_device = active_device,
        written = file.exists(target_file)
    )
}

test_that("missing-value heatmaps draw on the caller's active device", {
    skip_if_not(isTRUE(capabilities("png")), "png() is unavailable")

    draw_heatmap <- function(plot_fun, pbf_name, draw) {
        function() {
            plot_fun(
                pbf_multi,
                pbf_name = pbf_name,
                color_by = "Condition",
                cluster_samples = FALSE,
                cluster_features = FALSE,
                drop_complete = FALSE,
                draw = draw
            )
        }
    }
    both_assays <- c(toy_assay, toy_assay_alt)

    multiple <- draw_beside_other_device(
        draw_heatmap(plot_NA_heatmap, both_assays, draw = TRUE)
    )
    expect_identical(multiple$active_device, multiple$target_device)
    expect_true(multiple$written)

    single <- draw_beside_other_device(
        draw_heatmap(plot_NA_heatmap, toy_assay, draw = TRUE)
    )
    expect_identical(single$active_device, single$target_device)
    expect_true(single$written)

    grouped <- draw_beside_other_device(
        draw_heatmap(plot_grouped_NA_heatmap, both_assays, draw = TRUE)
    )
    expect_identical(grouped$active_device, grouped$target_device)
    expect_true(grouped$written)

    not_drawn <- draw_beside_other_device(
        draw_heatmap(plot_NA_heatmap, both_assays, draw = FALSE)
    )
    expect_identical(not_drawn$active_device, not_drawn$target_device)
    expect_false(not_drawn$written)
})


test_that("missing-value heatmaps match color_scheme by name", {
    lab_colors <- c(L2 = "#222222", L1 = "#111111", unused = "#333333")
    prepare <- function(...) {
        .pb_prepare_sample_annotation(
            sample_annotation = toy_sa,
            sample_id_col = NULL,
            color_by = c("Lab", "Condition"),
            label_by = NULL,
            sample_order = colnames(toy_matrix),
            ...
        )$annotation_colors
    }

    from_list <- prepare(
        col_vector = NULL,
        color_scheme = list(Lab = lab_colors)
    )
    expect_identical(from_list$Lab, lab_colors[c("L1", "L2")])
    expect_identical(
        from_list$Condition,
        prepare(col_vector = NULL)$Condition
    )

    partial <- prepare(col_vector = NULL, color_scheme = lab_colors["L1"])
    expect_named(partial$Lab, c("L1", "L2"))
    expect_identical(partial$Lab[["L1"]], "#111111")

    override <- prepare(col_vector = "#444444", color_scheme = lab_colors)
    expect_identical(override$Lab, c(L1 = "#444444", L2 = "#444444"))
})

test_that("missing-value heatmaps color numeric annotations by the scheme", {
    numeric_sa <- transform(toy_sa, order = 1:3)
    prepared <- .pb_prepare_sample_annotation(
        sample_annotation = numeric_sa,
        sample_id_col = NULL,
        color_by = "order",
        label_by = NULL,
        sample_order = colnames(toy_matrix),
        col_vector = NULL,
        color_scheme = list(order = c("#000000", "#FFFFFF"))
    )

    expect_type(prepared$annotation_col$order, "integer")
    expect_identical(
        prepared$annotation_colors$order,
        c("#000000", "#FFFFFF")
    )
})

heatmap_grob <- function(heatmap, name) {
    heatmap$gtable$grobs[[match(name, heatmap$gtable$layout$name)]]
}

test_that("missing-value heatmaps draw cell borders only on request", {
    border <- function(...) {
        heatmap <- plot_NA_heatmap(toy_matrix, draw = FALSE, ...)
        heatmap_grob(heatmap, "matrix")$children[[1L]]$gp$col
    }
    expect_true(is.na(border()))
    expect_identical(border(border_color = "red"), "red")
})

test_that("missing-value heatmaps keep the annotation legend in the figure", {
    short_labels <- transform(toy_sa, Lab = c("lab_A", "lab_A", "lab_B"))
    fontsize <- 14
    grDevices::pdf(NULL, width = 4, height = 3)
    device <- grDevices::dev.cur()
    on.exit(grDevices::dev.off(device), add = TRUE)
    # The gtable's viewport sets the font size that its widths depend on.
    grid::pushViewport(
        grid::viewport(gp = grid::gpar(fontsize = fontsize))
    )
    inches <- function(x) grid::convertWidth(x, "in", valueOnly = TRUE)

    heatmap <- plot_NA_heatmap(
        toy_matrix,
        sample_annotation = short_labels,
        color_by = "Lab",
        fontsize = fontsize,
        draw = FALSE
    )
    layout <- heatmap$gtable$layout
    legend_col <- layout$l[[match("annotation_legend", layout$name)]]
    texts <- Filter(
        function(grob) inherits(grob, "text"),
        heatmap_grob(heatmap, "annotation_legend")$children
    )
    expect_length(texts, 2L)
    for (text in texts) {
        expect_gt(
            inches(heatmap$gtable$widths[legend_col]),
            inches(text$x[1L] + grid::grobWidth(text))
        )
    }
    expect_equal(inches(sum(heatmap$gtable$widths)), 4)
})

test_that("grouped missing-value heatmaps label few groups in full size", {
    label_size <- function(n_groups, ...) {
        samples <- paste0("S", seq_len(n_groups))
        values <- matrix(
            c(NA, 1),
            nrow = 2L,
            ncol = n_groups,
            dimnames = list(c("f1", "f2"), samples)
        )
        heatmap <- plot_grouped_NA_heatmap(
            values,
            sample_annotation = data.frame(
                Group = samples,
                row.names = samples
            ),
            color_by = "Group",
            fontsize = 10,
            cluster_samples = FALSE,
            cluster_features = FALSE,
            draw = FALSE,
            ...
        )
        heatmap_grob(heatmap, "col_names")$gp$fontsize
    }
    expect_equal(label_size(20L), 10)
    expect_equal(label_size(21L), 6)
    expect_equal(label_size(2L, fontsize_col = 7), 7)
})


test_that("plot_NA_density.default summarises intensity distribution", {
    density_plot <- plot_NA_density(toy_matrix)

    expect_s3_class(density_plot, "ggplot")
    expect_equal(
        sort(unique(density_plot$data$Type)),
        sort(c("Missing Value", "Valid Value"))
    )
    expect_equal(density_plot$labels$x, "Intensity")
    expect_equal(density_plot$labels$y, "Density")
})

test_that("plot_NA_density.default supports grouped densities", {
    density_plot <- plot_NA_density(
        toy_matrix,
        sample_annotation = toy_sa,
        sample_id_col = "FullRunName",
        color_by = "Condition"
    )

    expect_s3_class(density_plot, "ggplot")
    grouped_data <- density_plot$data[,
        c("mean", "Type", ".pb_density_group"),
        drop = FALSE
    ]
    grouped_data <- grouped_data[
        order(grouped_data$.pb_density_group, grouped_data$mean),
        ,
        drop = FALSE
    ]
    expected <- data.frame(
        mean = c(7, 10, 5.5, 8.5, 12),
        Type = c(
            "Valid Value",
            "Valid Value",
            "Valid Value",
            "Valid Value",
            "Missing Value"
        ),
        .pb_density_group = c(
            rep("A", 2L),
            rep("B", 3L)
        ),
        stringsAsFactors = FALSE
    )

    expect_equal(grouped_data, expected, ignore_attr = TRUE)
    expect_equal(density_plot$labels$colour, "Condition")
    expect_equal(density_plot$labels$linetype, "Value Type")
})

test_that("plot_NA_density.default keeps colliding group keys distinct", {
    collision_annotation <- data.frame(
        Group = c(NA_character_, "<missing>", "other"),
        row.names = colnames(toy_matrix),
        stringsAsFactors = FALSE
    )
    density_data <- .pb_missing_density_df(
        data_matrix = toy_matrix,
        assay_nm = "",
        missing_label = "Missing Value",
        valid_label = "Valid Value",
        sample_annotation = collision_annotation,
        color_by = "Group"
    )
    group_keys <- unique(density_data$.pb_density_group)

    expect_false(anyNA(group_keys))
    expect_setequal(
        group_keys,
        c("<missing>", "<missing> #1", "other")
    )

    collision_scheme <- setNames(
        c("#111111", "#222222", "#333333"),
        c("<missing>", "<missing> #1", "other")
    )
    density_plot <- plot_NA_density(
        toy_matrix,
        sample_annotation = collision_annotation,
        color_by = "Group",
        color_scheme = collision_scheme
    )
    built <- suppressWarnings(ggplot_build(density_plot))

    expect_setequal(
        unique(built$data[[1L]]$colour),
        unname(collision_scheme)
    )
})

test_that("plot_NA_density.default forwards density parameters", {
    density_plot <- plot_NA_density(
        toy_matrix,
        adjust = 2,
        na.rm = FALSE
    )

    expect_equal(density_plot$layers[[1L]]$stat_params$adjust, 2)
    expect_false(density_plot$layers[[1L]]$stat_params$na.rm)
})


test_that("plot_NA_density.ProBatchFeatures supports grouped densities", {
    density_plot <- plot_NA_density(
        pbf_multi,
        pbf_name = c(toy_assay, toy_assay_alt),
        color_by = "Condition",
        nrow = 1,
        ncol = 2
    )

    expect_s3_class(density_plot, "ggplot")
    expect_setequal(
        unique(as.character(density_plot$data$pbf_name)),
        c(toy_assay, toy_assay_alt)
    )
    expect_setequal(
        unique(density_plot$data$.pb_density_group),
        c("A", "B")
    )
    expect_equal(density_plot$labels$colour, "Condition")
    expect_equal(density_plot$labels$linetype, "Value Type")

    all_assays <- plot_NA_density(pbf_multi, color_by = "Condition")
    expect_identical(all_assays$data, density_plot$data)
})

test_that("plot_NA_density.default applies grouped color schemes", {
    named_plot <- plot_NA_density(
        toy_matrix,
        sample_annotation = toy_sa,
        sample_id_col = "FullRunName",
        color_by = "Condition",
        color_scheme = c(B = "#222222", A = "#111111")
    )
    named_built <- suppressWarnings(ggplot_build(named_plot))

    expect_setequal(
        unique(named_built$data[[1L]]$colour),
        c("#111111", "#222222")
    )
    named_scale <- named_built$plot$scales$get_scales("colour")
    expect_equal(
        unname(named_scale$map(c("A", "B"))),
        c("#111111", "#222222")
    )

    brewer_plot <- plot_NA_density(
        toy_matrix,
        sample_annotation = toy_sa,
        sample_id_col = "FullRunName",
        color_by = "Condition",
        color_scheme = "brewer"
    )
    brewer_built <- suppressWarnings(ggplot_build(brewer_plot))

    expect_setequal(
        unique(brewer_built$data[[1L]]$colour),
        c("#E41A1C", "#377EB8")
    )

    override_plot <- plot_NA_density(
        toy_matrix,
        sample_annotation = toy_sa,
        sample_id_col = "FullRunName",
        color_by = "Condition",
        color_scheme = c(A = "#111111", B = "#222222"),
        col_vector = "#333333"
    )
    override_built <- suppressWarnings(ggplot_build(override_plot))

    expect_equal(unique(override_built$data[[1L]]$colour), "#333333")
})

test_that("plot_NA_density.ProBatchFeatures accepts color scheme lists", {
    density_plot <- plot_NA_density(
        pbf_multi,
        pbf_name = c(toy_assay, toy_assay_alt),
        color_by = "Condition",
        color_scheme = list(
            Condition = c(B = "#222222", A = "#111111")
        )
    )
    built <- suppressWarnings(ggplot_build(density_plot))

    expect_setequal(
        unique(built$data[[1L]]$colour),
        c("#111111", "#222222")
    )
})


test_that("plot_NA_frequency.default summarises observation counts", {
    frequency_plot <- plot_NA_frequency(toy_matrix)

    expect_s3_class(frequency_plot, "ggplot")
    freq_data <- frequency_plot$data
    freq_data <- freq_data[order(freq_data$valid_counts), , drop = FALSE]
    expected <- data.frame(
        valid_counts = c(2L, 3L),
        count = c(2L, 1L)
    )
    expect_equal(freq_data, expected, ignore_attr = TRUE)
})


test_that("plot_NA_frequency.ProBatchFeatures facets assays", {
    frequency_plot <- plot_NA_frequency(
        pbf_multi,
        pbf_name = c(toy_assay, toy_assay_alt),
        nrow = 1,
        ncol = 2
    )

    expect_s3_class(frequency_plot, "ggplot")
    freq_data <- frequency_plot$data
    freq_data$pbf_name <- as.character(freq_data$pbf_name)
    freq_data <- freq_data[
        order(freq_data$pbf_name, freq_data$valid_counts),
        ,
        drop = FALSE
    ]
    expected <- data.frame(
        valid_counts = rep(c(2L, 3L), 2L),
        count = rep(c(2L, 1L), 2L),
        pbf_name = rep(c(toy_assay, toy_assay_alt), each = 2L),
        stringsAsFactors = FALSE
    )
    expect_equal(freq_data, expected, ignore_attr = TRUE)

    expect_identical(plot_NA_frequency(pbf_multi)$data, frequency_plot$data)
})


test_that("plot_NA_upset.default counts features by the groups that detect them", {
    skip_if_not_installed("ggupset")
    upset <- function(...) {
        plot_NA_upset(
            toy_matrix,
            sample_annotation = toy_sa,
            color_by = "Condition",
            ...
        )
    }
    counts <- function(plot) {
        setNames(plot$data$count, gsub("\x1f", "+", plot$data$combination))
    }

    all_combinations <- upset()
    expect_identical(counts(all_combinations), c("A+B" = 2L, B = 1L))
    expect_null(all_combinations$labels$caption)
    expect_mapequal(
        counts(upset(min_fraction = 0.75)),
        c("A+B" = 1L, A = 1L, B = 1L)
    )
    expect_identical(
        upset(n_intersections = 1)$labels$caption,
        "1 of 2 combinations, 2 of 3 features"
    )
})

test_that("plot_NA_upset.ProBatchFeatures plots all assays in object order", {
    skip_if_not_installed("ggupset")
    local_mocked_bindings(
        .pb_arrange_plot_list = function(plot_list, ...) plot_list
    )
    plots <- plot_NA_upset(pbf_multi, color_by = "Condition")

    expect_identical(
        lapply(plots, function(plot) plot$labels$title),
        as.list(names(pbf_multi))
    )
    expect_identical(
        lapply(plots, function(plot) plot$data$count),
        list(c(2L, 1L), c(2L, 1L))
    )
})
