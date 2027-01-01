#' Plot missing-value heatmap(s)
#'
#' Functions for visualising the missingness pattern of assay intensities as a
#' binary heatmap. The `ProBatchFeatures` method supports drawing multiple
#' assays at once by arranging the resulting heatmaps into a
#' user-controlled grid layout.
#'
#' For a grouped view that collapses samples by metadata and shows the
#' proportion of observed values per group, see [plot_grouped_NA_heatmap()].
#'
#' @param x A data container. For the `ProBatchFeatures` method this must be a
#'   `ProBatchFeatures` object. The default method accepts any matrix-like
#'   input (including `SummarizedExperiment`).
#' @param pbf_name Character scalar or vector with assay names to plot. When
#'   `NULL`, all stored assays are plotted. Only used by the
#'   `ProBatchFeatures` method.
#' @param sample_annotation Optional data frame with sample-level metadata. Row
#'   names (or the column specified via `sample_id_col`) must match the column
#'   names of the intensity matrix. When `x` is a `ProBatchFeatures` object the
#'   sample annotation defaults to `as.data.frame(colData(x))`.
#' @param sample_id_col Optional column in `sample_annotation` providing unique
#'   sample identifiers. Use this when the data frame lacks row names
#'   matching the assay column names.
#' @param color_by Optional column name or character vector of column names in
#'   `sample_annotation` used to annotate heatmap columns. Use `NULL` (default)
#'   or the string "No" to omit the annotation bar.
#' @param label_by Optional column name (or character vector) used for column
#'   labels. Use `NULL` for default assay column names or the string "No" to
#'   suppress column labels entirely.
#' @param cluster_samples,cluster_features Logical flags controlling whether the
#'   heatmap columns/rows are clustered.
#' @param show_row_dend,show_column_dend Logical, whether dendrograms should be
#'   drawn for the clustered rows/columns.
#' @param missing_color,valid_color Colours used for missing (`0`) and observed
#'   (`1`) values respectively.
#' @param col_vector Optional vector of colours recycled over the unique values
#'   of `color_by` in order of appearance. Takes precedence over
#'   `color_scheme`.
#' @param drop_complete Logical, drop features without any missing values before
#'   plotting. Defaults to `TRUE` to focus on missingness patterns.
#' @param nrow,ncol Integers controlling the layout when multiple assays are
#'   plotted. If both are `NULL`, a roughly square layout
#'   is chosen automatically.
#' @param draw Logical, draw the heatmap(s) on the active graphics device,
#'   which stays active afterwards. Set to
#'   `FALSE` to obtain the grob(s) without plotting. For multiple assays, the
#'   arranged grob is returned invisibly when `draw = TRUE`.
#' @param main Optional title passed to
#'   [pheatmap::pheatmap()] for single assays.
#' @param use_subset Logical; randomly subset to 5000 rows/columns when assays
#'   exceed that size (only used for `ProBatchFeatures` inputs).
#' @param ... Additional parameters forwarded to [pheatmap::pheatmap()]. Cells
#'   have no borders unless `border_color` is supplied.
#' @param color_scheme Colours of the `color_by` annotation: `"brewer"`
#'   (default), a vector of colours named by the values of `color_by`, or a
#'   named list such as returned by [sample_annotation_to_colors()].
#'
#' @return For a single assay the returned value is the `pheatmap` object. When
#'   multiple assays are requested a list is returned invisibly with elements
#'   `grob` (the arranged heatmaps) and `heatmaps` (individual `pheatmap`
#'   objects). Assays without missing values are skipped with a warning.
#'
#' @examples
#' missing_matrix <- matrix(
#'     seq_len(24),
#'     nrow = 6,
#'     dimnames = list(
#'         paste0("feature_", seq_len(6)),
#'         paste0("sample_", seq_len(4))
#'     )
#' )
#' missing_matrix[cbind(seq_len(4), seq_len(4))] <- NA
#' na_heatmap <- plot_NA_heatmap(
#'     missing_matrix,
#'     cluster_samples = FALSE,
#'     cluster_features = FALSE,
#'     draw = FALSE
#' )

#' @export
plot_NA_heatmap <- function(x, ...) UseMethod("plot_NA_heatmap")

#' @rdname plot_NA_heatmap
#' @method plot_NA_heatmap default
#' @export
plot_NA_heatmap.default <- function(
    x,
    sample_annotation = NULL,
    sample_id_col = NULL,
    color_by = NULL,
    label_by = NULL,
    cluster_samples = TRUE,
    cluster_features = TRUE,
    show_row_dend = TRUE,
    show_column_dend = FALSE,
    missing_color = "black",
    valid_color = "grey90",
    col_vector = NULL,
    drop_complete = TRUE,
    draw = TRUE,
    main = NULL,
    ...,
    color_scheme = "brewer"
) {
    data_matrix <- x

    if (is(data_matrix, "SummarizedExperiment")) {
        if (is.null(sample_annotation)) {
            sample_annotation <- as.data.frame(colData(data_matrix))
        }
        data_matrix <- assay(data_matrix)
    }

    data_matrix <- .pb_coerce_missing_plot_matrix(data_matrix)
    if (is.null(data_matrix)) {
        return(NULL)
    }

    binary_matrix <- .pb_binary_missing_matrix(
        data_matrix,
        drop_complete = drop_complete
    )
    heatmap_scale <- .pb_missing_binary_heatmap_scale(
        missing_color = missing_color,
        valid_color = valid_color
    )
    .pb_draw_missing_heatmap(
        plot_matrix = binary_matrix,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        color_by = color_by,
        label_by = label_by,
        allow_color_disable = TRUE,
        cluster_samples = cluster_samples,
        cluster_features = cluster_features,
        show_row_dend = show_row_dend,
        show_column_dend = show_column_dend,
        col_vector = col_vector,
        color_scheme = color_scheme,
        draw = draw,
        main = main,
        heatmap_colors = heatmap_scale$heatmap_colors,
        heatmap_breaks = heatmap_scale$heatmap_breaks,
        legend_breaks = heatmap_scale$legend_breaks,
        legend_labels = heatmap_scale$legend_labels,
        label_max_chars = 15L,
        label_keep_chars = 10L,
        plot_params = list(...)
    )
}

#' @rdname plot_NA_heatmap
#' @method plot_NA_heatmap ProBatchFeatures
#' @export
plot_NA_heatmap.ProBatchFeatures <- function(
    x,
    pbf_name = NULL,
    color_by = NULL,
    label_by = NULL,
    sample_id_col = NULL,
    cluster_samples = TRUE,
    cluster_features = TRUE,
    show_row_dend = TRUE,
    show_column_dend = FALSE,
    missing_color = "black",
    valid_color = "grey90",
    col_vector = NULL,
    drop_complete = TRUE,
    nrow = NULL,
    ncol = NULL,
    draw = TRUE,
    use_subset = TRUE,
    ...,
    color_scheme = "brewer"
) {
    object <- x
    assays <- .pb_assays_to_plot(object, pbf_name)
    sample_annotation <- .pb_prepare_missing_heatmap_sample_annotation(
        object = object,
        assays = assays,
        sample_id_col = sample_id_col
    )

    .pb_plot_missing_heatmaps_pbf(
        object = object,
        assays = assays,
        sample_annotation = sample_annotation,
        plot_fun = plot_NA_heatmap.default,
        color_by = color_by,
        label_by = label_by,
        cluster_samples = cluster_samples,
        cluster_features = cluster_features,
        show_row_dend = show_row_dend,
        show_column_dend = show_column_dend,
        missing_color = missing_color,
        valid_color = valid_color,
        col_vector = col_vector,
        color_scheme = color_scheme,
        drop_complete = drop_complete,
        nrow = nrow,
        ncol = ncol,
        draw = draw,
        use_subset = use_subset,
        subset_columns = TRUE,
        extra_args = list(...)
    )
}

#' Plot grouped missing-value heatmap(s)
#'
#' Visualise assay missingness after collapsing samples into groups defined by
#' one or more metadata columns. Each heatmap cell stores the proportion of
#' samples in the group with an observed value. The annotation bar mirrors the
#' grouping variables, so multiple `color_by` columns appear as
#' multiple annotation tracks.
#'
#' @inheritParams plot_NA_heatmap
#' @param color_by One or more column names in `sample_annotation` used both to
#'   define the sample groups and to annotate the grouped heatmap columns.
#'   `.group_key`, `.group_size`, and `.group_label` are reserved for
#'   generated group metadata.
#' @param label_by Optional grouping column used for the grouped column labels.
#'   The default, `NULL`, displays generated labels containing all grouping
#'   values and the group size. The generated label column
#'   is named `.group_label`. For up to 20 groups, the labels use the full
#'   `fontsize` unless `fontsize_col` is supplied.
#' @param use_subset Logical; for `ProBatchFeatures` inputs, randomly subset
#'   assays over 5000 rows. All sample columns are retained so proportions and
#'   group sizes remain exact.
#' @param force_binarization Optional threshold used to binarize the proportions
#'   of observed values. Use `FALSE` (default) to retain proportions, `TRUE` to
#'   use `0.5`, or a single numeric value in `[0, 1]` to mark group cells with a
#'   proportion greater than or equal to the threshold as present and lower
#'   values as missing.
#'
#' @return For a single assay the returned value is the `pheatmap` object. When
#'   multiple assays are requested a list is returned invisibly with elements
#'   `grob` (the arranged heatmaps) and `heatmaps` (individual `pheatmap`
#'   objects). Assays without missing values, or with none left after
#'   `force_binarization`, are skipped with a warning.
#'
#' @examples
#' missing_matrix <- matrix(
#'     seq_len(24),
#'     nrow = 6,
#'     dimnames = list(
#'         paste0("feature_", seq_len(6)),
#'         paste0("sample_", seq_len(4))
#'     )
#' )
#' missing_matrix[cbind(seq_len(4), seq_len(4))] <- NA
#' sample_annotation <- data.frame(
#'     condition = rep(c("control", "treated"), each = 2),
#'     row.names = colnames(missing_matrix)
#' )
#' grouped_heatmap <- plot_grouped_NA_heatmap(
#'     missing_matrix,
#'     sample_annotation = sample_annotation,
#'     color_by = "condition",
#'     cluster_samples = FALSE,
#'     cluster_features = FALSE,
#'     draw = FALSE
#' )
#' @export
plot_grouped_NA_heatmap <- function(x, ...) UseMethod("plot_grouped_NA_heatmap")

#' @rdname plot_grouped_NA_heatmap
#' @method plot_grouped_NA_heatmap default
#' @export
plot_grouped_NA_heatmap.default <- function(
    x,
    sample_annotation = NULL,
    sample_id_col = NULL,
    color_by = NULL,
    label_by = NULL,
    cluster_samples = TRUE,
    cluster_features = TRUE,
    show_row_dend = TRUE,
    show_column_dend = FALSE,
    missing_color = "black",
    valid_color = "grey90",
    col_vector = NULL,
    drop_complete = TRUE,
    draw = TRUE,
    main = NULL,
    force_binarization = FALSE,
    ...,
    color_scheme = "brewer"
) {
    data_matrix <- x

    if (is(data_matrix, "SummarizedExperiment")) {
        if (is.null(sample_annotation)) {
            sample_annotation <- as.data.frame(colData(data_matrix))
        }
        data_matrix <- assay(data_matrix)
    }

    data_matrix <- .pb_coerce_missing_plot_matrix(data_matrix)
    if (is.null(data_matrix)) {
        return(NULL)
    }

    grouped <- .pb_group_missing_matrix(
        data_matrix = data_matrix,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        color_by = color_by,
        drop_complete = drop_complete,
        force_binarization = force_binarization
    )
    color_by <- grouped$color_by
    heatmap_scale <- .pb_grouped_missing_heatmap_scale(
        missing_color = missing_color,
        valid_color = valid_color,
        force_binarization = force_binarization
    )

    if (is.null(label_by)) {
        label_by <- ".group_label"
    }

    .pb_draw_missing_heatmap(
        plot_matrix = grouped$matrix,
        sample_annotation = grouped$annotation,
        sample_id_col = NULL,
        color_by = color_by,
        label_by = label_by,
        allow_color_disable = FALSE,
        cluster_samples = cluster_samples,
        cluster_features = cluster_features,
        show_row_dend = show_row_dend,
        show_column_dend = show_column_dend,
        col_vector = col_vector,
        color_scheme = color_scheme,
        draw = draw,
        main = main,
        heatmap_colors = heatmap_scale$heatmap_colors,
        heatmap_breaks = heatmap_scale$heatmap_breaks,
        legend_breaks = heatmap_scale$legend_breaks,
        legend_labels = heatmap_scale$legend_labels,
        label_max_chars = 40L,
        label_keep_chars = 30L,
        col_label_scale = if (ncol(grouped$matrix) <= 20L) 1 else 0.6,
        plot_params = list(...)
    )
}

#' @rdname plot_grouped_NA_heatmap
#' @method plot_grouped_NA_heatmap ProBatchFeatures
#' @export
plot_grouped_NA_heatmap.ProBatchFeatures <- function(
    x,
    pbf_name = NULL,
    color_by = NULL,
    label_by = NULL,
    sample_id_col = NULL,
    cluster_samples = TRUE,
    cluster_features = TRUE,
    show_row_dend = TRUE,
    show_column_dend = FALSE,
    missing_color = "black",
    valid_color = "grey90",
    col_vector = NULL,
    drop_complete = TRUE,
    nrow = NULL,
    ncol = NULL,
    draw = TRUE,
    use_subset = TRUE,
    force_binarization = FALSE,
    ...,
    color_scheme = "brewer"
) {
    object <- x
    assays <- .pb_assays_to_plot(object, pbf_name)
    sample_annotation <- .pb_prepare_missing_heatmap_sample_annotation(
        object = object,
        assays = assays,
        sample_id_col = sample_id_col
    )

    .pb_plot_missing_heatmaps_pbf(
        object = object,
        assays = assays,
        sample_annotation = sample_annotation,
        plot_fun = plot_grouped_NA_heatmap.default,
        color_by = color_by,
        label_by = label_by,
        cluster_samples = cluster_samples,
        cluster_features = cluster_features,
        show_row_dend = show_row_dend,
        show_column_dend = show_column_dend,
        missing_color = missing_color,
        valid_color = valid_color,
        col_vector = col_vector,
        color_scheme = color_scheme,
        drop_complete = drop_complete,
        nrow = nrow,
        ncol = ncol,
        draw = draw,
        use_subset = use_subset,
        subset_columns = FALSE,
        extra_args = c(
            list(force_binarization = force_binarization),
            list(...)
        )
    )
}

#' Plot an UpSet plot of the features detected in each sample group
#'
#' Count the features by the combination of sample groups in which they are
#' detected. For the observed proportions of each feature, see
#' [plot_grouped_NA_heatmap()].
#'
#' @inheritParams plot_NA_heatmap
#' @param color_by One or more column names in `sample_annotation` that define
#'   the sample groups.
#' @param min_fraction Smallest proportion of observed values, from 0 to 1, at
#'   which a feature counts as detected in a group. With the default, `0`, one
#'   observed value is enough. Features detected in no group have a bar without
#'   dots.
#' @param n_intersections Number of combinations to show, starting with the most
#'   frequent one. If this leaves any out, a caption says how many combinations
#'   and features are shown.
#' @param fill Colour of the bars.
#' @param main Optional title. For several assays, a vector with one title per
#'   assay; the default is the assay names.
#' @param ... Additional arguments are currently ignored.
#'
#' @return A `ggplot` object. Several assays are arranged in one plot.
#'
#' @examples
#' missing_matrix <- matrix(
#'     seq_len(24),
#'     nrow = 6,
#'     dimnames = list(
#'         paste0("feature_", seq_len(6)),
#'         paste0("sample_", seq_len(4))
#'     )
#' )
#' missing_matrix[1:2, 1:2] <- NA
#' sample_annotation <- data.frame(
#'     condition = rep(c("control", "treated"), each = 2),
#'     row.names = colnames(missing_matrix)
#' )
#' if (requireNamespace("ggupset", quietly = TRUE)) {
#'     plot_NA_upset(
#'         missing_matrix,
#'         sample_annotation = sample_annotation,
#'         color_by = "condition"
#'     )
#' }
#' @export
plot_NA_upset <- function(x, ...) UseMethod("plot_NA_upset")

#' @rdname plot_NA_upset
#' @method plot_NA_upset default
#' @export
plot_NA_upset.default <- function(
    x,
    sample_annotation = NULL,
    sample_id_col = NULL,
    color_by = NULL,
    min_fraction = 0,
    n_intersections = 10,
    fill = "#2A78D6",
    main = NULL,
    ...
) {
    if (!requireNamespace("ggupset", quietly = TRUE)) {
        stop(
            "Package 'ggupset' is required for plot_NA_upset(); install it ",
            "with install.packages('ggupset').",
            call. = FALSE
        )
    }

    if (is(x, "SummarizedExperiment") && is.null(sample_annotation)) {
        sample_annotation <- as.data.frame(colData(x))
    }
    data_matrix <- .pb_coerce_missing_plot_matrix(x)
    if (is.null(data_matrix)) {
        return(ggplot())
    }

    grouped <- .pb_group_missing_matrix(
        data_matrix = data_matrix,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        color_by = color_by,
        drop_complete = FALSE
    )
    groups <- grouped$annotation$.group_key
    min_fraction <- .pb_validate_embedding_number(
        min_fraction,
        "min_fraction",
        lower = 0,
        upper = 1
    )
    detected <- grouped$matrix > 0 & grouped$matrix >= min_fraction

    # ggupset splits the axis labels at `sep` to draw the dots.
    sep <- "\x1f"
    combinations <- apply(detected, 1L, function(in_group) {
        paste(groups[in_group], collapse = sep)
    })
    counts <- sort(table(combinations), decreasing = TRUE)
    shown <- head(counts, n_intersections)
    counts_df <- data.frame(
        combination = factor(names(shown), levels = names(shown)),
        count = as.integer(shown)
    )
    caption <- if (length(shown) < length(counts)) {
        sprintf(
            "%d of %d combinations, %d of %d features",
            length(shown),
            length(counts),
            sum(shown),
            sum(counts)
        )
    }

    ggplot(counts_df, aes(x = .data$combination, y = .data$count)) +
        geom_col(fill = fill, width = 0.62) +
        geom_text(aes(label = .data$count), vjust = -0.45, size = 3) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
        labs(
            title = main,
            x = NULL,
            y = "Number of Features",
            caption = caption
        ) +
        theme_minimal() +
        theme(
            panel.grid.major.x = element_blank(),
            panel.grid.minor = element_blank()
        ) +
        ggupset::axis_combmatrix(sep = sep, levels = groups) +
        ggupset::theme_combmatrix(
            combmatrix.panel.striped_background = FALSE
        )
}

#' @rdname plot_NA_upset
#' @method plot_NA_upset ProBatchFeatures
#' @export
plot_NA_upset.ProBatchFeatures <- function(
    x,
    pbf_name = NULL,
    color_by = NULL,
    sample_id_col = NULL,
    min_fraction = 0,
    n_intersections = 10,
    fill = "#2A78D6",
    main = NULL,
    nrow = NULL,
    ncol = NULL,
    ...
) {
    object <- x
    assays <- .pb_assays_to_plot(object, pbf_name)
    sample_annotation <- .pb_prepare_missing_heatmap_sample_annotation(
        object = object,
        assays = assays,
        sample_id_col = sample_id_col
    )

    collected <- .pb_collect_missing_assay_data(
        object,
        assays,
        function(data_matrix, assay_nm) data_matrix
    )
    keep <- collected$keep
    if (!any(keep)) {
        warning("No features available for the requested assays.")
        return(ggplot())
    }

    plots <- Map(
        plot_NA_upset.default,
        collected$df_list[keep],
        main = .pb_resolve_titles(assays, main, default_fun = identity)[keep],
        MoreArgs = list(
            sample_annotation = sample_annotation,
            color_by = color_by,
            min_fraction = min_fraction,
            n_intersections = n_intersections,
            fill = fill
        )
    )
    layout <- .pb_missing_layout(length(plots), nrow = nrow, ncol = ncol)

    # Parentheses make the invisible result print as other ggplots do.
    (.pb_arrange_plot_list(
        plots,
        convert_fun = ggplotGrob,
        draw = FALSE,
        plot_ncol = layout$ncol
    ))
}

#' Plot intensity density by missingness
#'
#' Compare the distribution of average intensities between features with and
#' without missing observations. When `color_by` is supplied, densities are
#' computed within each sample group, colours distinguish groups, and linetypes
#' distinguish `missing_label` from `valid_label`.
#'
#' @inheritParams plot_NA_heatmap
#' @param sample_annotation Optional data frame with sample-level metadata. Row
#'   names (or the column specified via `sample_id_col`) must match the column
#'   names of the intensity matrix. When `x` is a `SummarizedExperiment`,
#'   `colData(x)` is used by default.
#' @param sample_id_col Optional column in `sample_annotation` providing unique
#'   sample identifiers. Use this when the data frame lacks row names
#'   matching the assay column names.
#' @param color_by Optional column name or character vector of column names in
#'   `sample_annotation` used to split grouped densities. When supplied,
#'   colours encode groups and linetypes encode
#'   `missing_label` and `valid_label`.
#' @param missing_label,valid_label Labels used to distinguish rows with and
#'   without missing values.
#' @param palette Named vector of colours mapped to `missing_label` and
#'   `valid_label` when `color_by` is not supplied.
#' @param color_scheme Colour mapping used for grouped densities when
#'   `color_by` is supplied. Accepts `"brewer"` (default), a named vector of
#'   colours, or a named list such as returned by
#'   [sample_annotation_to_colors()].
#' @param col_vector Optional vector of colours recycled across grouped density
#'   lines defined by `color_by`. When supplied, this older argument
#'   takes precedence over `color_scheme`.
#' @param facet_scales Scaling behaviour passed to [ggplot2::facet_wrap()] when
#'   multiple assays are plotted.
#' @param ... Additional arguments forwarded to [ggplot2::geom_density()].
#'
#' @return A `ggplot` object.
#'
#' @examples
#' density_matrix <- matrix(
#'     seq_len(32),
#'     nrow = 8,
#'     dimnames = list(
#'         paste0("feature_", seq_len(8)),
#'         paste0("sample_", seq_len(4))
#'     )
#' )
#' density_matrix[cbind(seq_len(4), seq_len(4))] <- NA
#' density_plot <- plot_NA_density(density_matrix)
#' @export
plot_NA_density <- function(x, ...) UseMethod("plot_NA_density")

#' @rdname plot_NA_density
#' @method plot_NA_density default
#' @export
plot_NA_density.default <- function(
    x,
    missing_label = "Missing Value",
    valid_label = "Valid Value",
    palette = c(`Missing Value` = "#A92C23", `Valid Value` = "#345995"),
    sample_annotation = NULL,
    sample_id_col = NULL,
    color_by = NULL,
    col_vector = NULL,
    color_scheme = "brewer",
    ...
) {
    data_matrix <- x

    if (is(data_matrix, "SummarizedExperiment")) {
        if (
            !.pb_missing_grouping_disabled(color_by) &&
                is.null(sample_annotation)
        ) {
            sample_annotation <- as.data.frame(colData(data_matrix))
        }
        data_matrix <- assay(data_matrix)
    }

    data_matrix <- .pb_coerce_missing_plot_matrix(data_matrix)
    if (is.null(data_matrix)) {
        return(ggplot())
    }

    has_observation <- rowSums(!is.na(data_matrix)) > 0
    if (!any(has_observation)) {
        warning("All rows contain only missing values; nothing to plot.")
        return(ggplot())
    }

    df <- .pb_missing_density_df(
        data_matrix = data_matrix,
        assay_nm = "",
        missing_label = missing_label,
        valid_label = valid_label,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        color_by = color_by
    )
    if (is.null(df) || !nrow(df)) {
        warning("No finite mean intensities available for plotting.")
        return(ggplot())
    }
    if (.pb_missing_grouping_disabled(color_by)) {
        df <- df[, c("mean", "Type"), drop = FALSE]
    }

    .pb_plot_missing_density(
        df = df,
        palette = .pb_match_palette(
            palette,
            c(missing_label, valid_label)
        ),
        color_scheme = .pb_resolve_missing_density_color_scheme(
            color_scheme = color_scheme,
            color_by = color_by,
            col_vector = col_vector,
            group_values = unique(df$.pb_density_group)
        ),
        group_label = .pb_missing_density_group_title(color_by),
        missing_label = missing_label,
        valid_label = valid_label,
        density_params = list(...)
    )
}

#' @rdname plot_NA_density
#' @method plot_NA_density ProBatchFeatures
#' @export
plot_NA_density.ProBatchFeatures <- function(
    x,
    pbf_name = NULL,
    missing_label = "Missing Value",
    valid_label = "Valid Value",
    palette = c(`Missing Value` = "#A92C23", `Valid Value` = "#345995"),
    nrow = NULL,
    ncol = NULL,
    facet_scales = "free_y",
    color_by = NULL,
    sample_id_col = NULL,
    col_vector = NULL,
    color_scheme = "brewer",
    ...
) {
    object <- x
    assays <- .pb_assays_to_plot(object, pbf_name)
    sample_annotation <- NULL
    if (!.pb_missing_grouping_disabled(color_by)) {
        sample_annotation <- .pb_prepare_missing_heatmap_sample_annotation(
            object = object,
            assays = assays,
            sample_id_col = sample_id_col
        )
    }

    collected <- .pb_collect_missing_assay_data(
        object,
        assays,
        function(mat, assay_nm) {
            .pb_missing_density_df(
                data_matrix = mat,
                assay_nm = assay_nm,
                missing_label = missing_label,
                valid_label = valid_label,
                sample_annotation = sample_annotation,
                sample_id_col = NULL,
                color_by = color_by
            )
        }
    )
    df_list <- collected$df_list
    keep <- collected$keep
    if (!any(keep)) {
        warning(
            "No finite mean intensities available across the requested assays."
        )
        return(ggplot())
    }

    combined <- do.call(rbind, df_list[keep])
    combined$pbf_name <- factor(combined$pbf_name, levels = assays[keep])

    .pb_plot_missing_density(
        df = combined,
        palette = .pb_match_palette(
            palette,
            c(missing_label, valid_label)
        ),
        color_scheme = .pb_resolve_missing_density_color_scheme(
            color_scheme = color_scheme,
            color_by = color_by,
            col_vector = col_vector,
            group_values = unique(combined$.pb_density_group)
        ),
        group_label = .pb_missing_density_group_title(color_by),
        missing_label = missing_label,
        valid_label = valid_label,
        nrow = nrow,
        ncol = ncol,
        facet_scales = facet_scales,
        density_params = list(...)
    )
}

#' Plot in how many samples each feature is observed
#'
#' Display how many features are observed in a given number of samples.
#'
#' @inheritParams plot_NA_heatmap
#' @param fill Colour used for the columns in the frequency plot.
#' @param facet_scales Scaling behaviour for facets when plotting multiple
#'   assays.
#' @param show_percent Logical; display percentages instead of feature numbers.
#' @param ... Additional arguments are currently ignored.
#'
#' @return A `ggplot` object showing this distribution.
#'
#' @examples
#' missing_matrix <- matrix(
#'     seq_len(24),
#'     nrow = 6,
#'     dimnames = list(
#'         paste0("feature_", seq_len(6)),
#'         paste0("sample_", seq_len(4))
#'     )
#' )
#' missing_matrix[cbind(seq_len(4), seq_len(4))] <- NA
#' frequency_plot <- plot_NA_frequency(
#'     missing_matrix,
#'     show_percent = TRUE
#' )
#' @export
plot_NA_frequency <- function(x, ...) UseMethod("plot_NA_frequency")

#' @rdname plot_NA_frequency
#' @method plot_NA_frequency default
#' @export
plot_NA_frequency.default <- function(
    x,
    show_percent = FALSE,
    fill = "#345995",
    ...
) {
    data_matrix <- .pb_coerce_missing_plot_matrix(x)
    if (is.null(data_matrix)) {
        return(ggplot())
    }

    freq_df <- .pb_missing_frequency_df(data_matrix, "")
    if (is.null(freq_df) || !nrow(freq_df)) {
        warning("No frequency data available.")
        return(ggplot())
    }
    freq_df <- freq_df[, c("valid_counts", "count"), drop = FALSE]

    if (show_percent) {
        total <- sum(freq_df$count)
        if (total == 0) {
            warning("Total count is zero; cannot compute percentages.")
            return(ggplot())
        }
        freq_df$Percent <- as.numeric(freq_df$count) / total * 100
    }

    .pb_plot_missing_frequency(
        freq_df = freq_df,
        fill = fill,
        show_percent = show_percent,
        percent_label = "Percent of Features"
    )
}

#' @rdname plot_NA_frequency
#' @method plot_NA_frequency ProBatchFeatures
#' @export
plot_NA_frequency.ProBatchFeatures <- function(
    x,
    pbf_name = NULL,
    fill = "#345995",
    nrow = NULL,
    ncol = NULL,
    facet_scales = "free_y",
    show_percent = FALSE,
    ...
) {
    object <- x
    assays <- .pb_assays_to_plot(object, pbf_name)

    collected <- .pb_collect_missing_assay_data(
        object,
        assays,
        .pb_missing_frequency_df
    )
    df_list <- collected$df_list
    keep <- collected$keep
    if (!any(keep)) {
        warning("No frequency data available for the requested assays.")
        return(ggplot())
    }

    if (show_percent) {
        df_list <- lapply(df_list, function(df) {
            if (is.null(df) || nrow(df) == 0) {
                return(NULL)
            }
            total <- sum(df$count)
            if (total == 0) {
                return(NULL)
            }
            df$Percent <- as.numeric(df$count) / total * 100
            df
        })
        keep <- vapply(
            df_list,
            function(df) !is.null(df) && nrow(df) > 0,
            logical(1)
        )
        if (!any(keep)) {
            warning("No frequency data available for the requested assays.")
            return(ggplot())
        }
    }

    combined <- do.call(rbind, df_list[keep])
    combined$pbf_name <- factor(combined$pbf_name, levels = assays[keep])

    .pb_plot_missing_frequency(
        freq_df = combined,
        fill = fill,
        show_percent = show_percent,
        nrow = nrow,
        ncol = ncol,
        facet_scales = facet_scales,
        percent_label = "Percent"
    )
}

.pb_coerce_missing_plot_matrix <- function(x) {
    data_matrix <- x
    if (is(data_matrix, "SummarizedExperiment")) {
        data_matrix <- assay(data_matrix)
    }
    if (!is.matrix(data_matrix)) {
        data_matrix <- as.matrix(data_matrix)
    }
    if (!nrow(data_matrix) || !ncol(data_matrix)) {
        warning("Input matrix has zero rows or columns; nothing to plot.")
        return(NULL)
    }
    data_matrix
}

.pb_binary_missing_matrix <- function(data_matrix, drop_complete = TRUE) {
    binary <- ifelse(is.na(data_matrix), 0, 1)
    if (drop_complete) {
        keep <- rowSums(binary) < ncol(binary)
        binary <- binary[keep, , drop = FALSE]
    }
    binary
}

.pb_missing_binary_heatmap_scale <- function(missing_color, valid_color) {
    list(
        heatmap_colors = c(missing_color, valid_color),
        heatmap_breaks = c(-0.5, 0.5, 1.5),
        legend_breaks = c(0, 1),
        legend_labels = c("Missing", "Valid")
    )
}

.pb_grouped_missing_heatmap_scale <- function(
    missing_color,
    valid_color,
    force_binarization = FALSE
) {
    if (!identical(force_binarization, FALSE)) {
        return(.pb_missing_binary_heatmap_scale(
            missing_color = missing_color,
            valid_color = valid_color
        ))
    }

    list(
        heatmap_colors = grDevices::colorRampPalette(
            c(missing_color, valid_color)
        )(101L),
        heatmap_breaks = seq(0, 1, length.out = 102L),
        legend_breaks = c(0, 0.25, 0.5, 0.75, 1),
        legend_labels = c("0%", "25%", "50%", "75%", "100%")
    )
}

.pb_resolve_grouped_missing_binarization <- function(
    force_binarization = FALSE
) {
    if (identical(force_binarization, FALSE)) {
        return(FALSE)
    }
    if (identical(force_binarization, TRUE)) {
        return(0.5)
    }
    if (
        is.numeric(force_binarization) &&
            length(force_binarization) == 1L &&
            !is.na(force_binarization) &&
            is.finite(force_binarization) &&
            force_binarization >= 0 &&
            force_binarization <= 1
    ) {
        return(as.numeric(force_binarization))
    }

    stop(
        "`force_binarization` must be FALSE, TRUE, or a single numeric value between 0 and 1.",
        call. = FALSE
    )
}

.pb_missing_grouping_disabled <- function(color_by) {
    is.null(color_by) || !length(color_by) || isFALSE(color_by)
}

.pb_prepare_grouped_missing_annotation <- function(
    sample_annotation,
    sample_id_col,
    color_by,
    sample_order,
    empty_message,
    sample_message
) {
    if (.pb_missing_grouping_disabled(color_by)) {
        stop(empty_message)
    }
    if (!is.character(color_by) || anyNA(color_by) || any(!nzchar(color_by))) {
        stop("`color_by` must be a character vector of non-empty column names.")
    }
    color_by <- unique(color_by)

    if (
        is.null(sample_order) ||
            anyNA(sample_order) ||
            any(!nzchar(sample_order)) ||
            anyDuplicated(sample_order)
    ) {
        stop(sample_message)
    }

    aligned_annotation <- .pb_align_sample_annotation_rows(
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        sample_order = sample_order
    )

    missing_cols <- setdiff(color_by, colnames(aligned_annotation))
    if (length(missing_cols)) {
        stop(
            "Columns ",
            paste(sprintf("'%s'", missing_cols), collapse = ", "),
            " not found in `sample_annotation`."
        )
    }

    reserved_cols <- intersect(
        color_by,
        c(".group_key", ".group_size", ".group_label")
    )
    if (length(reserved_cols)) {
        stop(
            "Grouped missingness metadata columns cannot use reserved names: ",
            paste(sprintf("'%s'", reserved_cols), collapse = ", "),
            "."
        )
    }

    raw_grouping <- aligned_annotation[, color_by, drop = FALSE]
    grouping_codes <- lapply(raw_grouping, function(column) {
        values <- as.character(column)
        value_factor <- factor(values, exclude = NULL)
        factor(
            as.integer(value_factor),
            levels = seq_along(levels(value_factor))
        )
    })
    group_factor <- do.call(
        interaction,
        c(grouping_codes, list(drop = TRUE, lex.order = TRUE, sep = "."))
    )
    group_indices <- split(seq_along(sample_order), group_factor)
    group_rows <- unname(vapply(group_indices, `[`, integer(1), 1L))

    grouped_annotation <- as.data.frame(
        lapply(raw_grouping, as.character),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    grouped_annotation <- grouped_annotation[group_rows, , drop = FALSE]
    grouping_display <- grouped_annotation
    grouping_display[] <- lapply(grouping_display, function(values) {
        values[is.na(values)] <- "<missing>"
        values
    })
    display_ids <- unname(vapply(
        seq_len(nrow(grouping_display)),
        function(index) {
            values <- unlist(
                grouping_display[index, color_by, drop = FALSE],
                use.names = FALSE
            )
            paste(sprintf("%s=%s", color_by, values), collapse = " | ")
        },
        character(1)
    ))
    group_ids <- make.unique(display_ids, sep = " #")
    group_keys <- if (length(color_by) == 1L) {
        make.unique(grouping_display[[color_by]], sep = " #")
    } else {
        group_ids
    }
    group_sizes <- unname(vapply(group_indices, length, integer(1)))
    grouped_annotation$.group_key <- group_keys
    grouped_annotation$.group_size <- group_sizes
    grouped_annotation$.group_label <- paste0(
        group_ids,
        " (n=",
        group_sizes,
        ")"
    )
    rownames(grouped_annotation) <- group_ids

    list(
        group_indices = group_indices,
        annotation = grouped_annotation,
        group_ids = group_ids,
        color_by = color_by
    )
}

.pb_group_missing_matrix <- function(
    data_matrix,
    sample_annotation,
    sample_id_col,
    color_by,
    drop_complete = TRUE,
    force_binarization = FALSE
) {
    force_binarization <- .pb_resolve_grouped_missing_binarization(
        force_binarization
    )
    group_info <- .pb_prepare_grouped_missing_annotation(
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        color_by = color_by,
        sample_order = colnames(data_matrix),
        empty_message = paste(
            "Grouped missing-value plots require one or more metadata",
            "columns in `color_by`."
        ),
        sample_message = paste(
            "Grouped missing-value plots require unique, non-missing",
            "sample column names."
        )
    )
    group_indices <- group_info$group_indices
    grouped_annotation <- group_info$annotation
    group_ids <- group_info$group_ids

    observed_matrix <- !is.na(data_matrix)
    grouped_values <- vapply(
        group_indices,
        function(index) {
            rowMeans(observed_matrix[, index, drop = FALSE])
        },
        numeric(nrow(observed_matrix))
    )
    grouped_matrix <- matrix(
        grouped_values,
        nrow = nrow(observed_matrix),
        ncol = length(group_indices),
        dimnames = list(rownames(data_matrix), group_ids)
    )

    if (!identical(force_binarization, FALSE)) {
        grouped_matrix <- (grouped_matrix >= force_binarization) * 1
    }

    if (drop_complete) {
        keep <- rowSums(grouped_matrix < 1) > 0
        grouped_matrix <- grouped_matrix[keep, , drop = FALSE]
    }

    list(
        matrix = grouped_matrix,
        annotation = grouped_annotation,
        color_by = group_info$color_by
    )
}

.pb_prepare_missing_heatmap_sample_annotation <- function(
    object,
    assays,
    sample_id_col = NULL
) {
    sample_annotation <- as.data.frame(colData(object))
    if (!is.null(sample_id_col)) {
        if (!sample_id_col %in% names(sample_annotation)) {
            stop("Column '", sample_id_col, "' not found in `colData(object)`.")
        }
        sample_annotation[[sample_id_col]] <-
            as.character(sample_annotation[[sample_id_col]])
        rownames(sample_annotation) <- sample_annotation[[sample_id_col]]
    } else if (
        is.null(rownames(sample_annotation)) ||
            any(is.na(rownames(sample_annotation)))
    ) {
        reference_matrix <- pb_assay_matrix(object, assay = assays[[1]])
        rownames(sample_annotation) <- colnames(reference_matrix)
    }

    sample_annotation
}

.pb_plot_missing_heatmaps_pbf <- function(
    object,
    assays,
    sample_annotation,
    plot_fun,
    color_by,
    label_by,
    cluster_samples,
    cluster_features,
    show_row_dend,
    show_column_dend,
    missing_color,
    valid_color,
    col_vector,
    color_scheme,
    drop_complete,
    nrow = NULL,
    ncol = NULL,
    draw = TRUE,
    use_subset = TRUE,
    subset_columns = TRUE,
    extra_args = list()
) {
    multiple_requested <- length(assays) > 1L
    heatmaps <- vector("list", length(assays))
    names(heatmaps) <- assays
    produced <- logical(length(assays))

    for (idx in seq_along(assays)) {
        assay_nm <- assays[[idx]]
        data_matrix <- pb_assay_matrix(object, assay = assay_nm)
        assay_args <- extra_args
        main_arg <- assay_nm
        if ("main" %in% names(assay_args)) {
            main_arg <- assay_args$main
            assay_args$main <- NULL
        }

        if (nrow(data_matrix) > 5000 && use_subset) {
            warning(
                "Assay '",
                assay_nm,
                "' has more than 5000 rows; plotting a random subset of 5000 rows."
            )
            row_idx <- sort(sample(seq_len(nrow(data_matrix)), 5000))
            data_matrix <- data_matrix[row_idx, , drop = FALSE]
        }
        if (isTRUE(subset_columns) && ncol(data_matrix) > 5000 && use_subset) {
            col_idx <- sort(sample(seq_len(ncol(data_matrix)), 5000))
            data_matrix <- data_matrix[, col_idx, drop = FALSE]
            warning(
                "Assay '",
                assay_nm,
                "' has more than 5000 columns; plotting a random subset of 5000 columns."
            )
        }

        res <- do.call(
            plot_fun,
            c(
                list(
                    data_matrix,
                    sample_annotation = sample_annotation,
                    sample_id_col = NULL,
                    color_by = color_by,
                    label_by = label_by,
                    cluster_samples = cluster_samples,
                    cluster_features = cluster_features,
                    show_row_dend = show_row_dend,
                    show_column_dend = show_column_dend,
                    missing_color = missing_color,
                    valid_color = valid_color,
                    col_vector = col_vector,
                    color_scheme = color_scheme,
                    drop_complete = drop_complete,
                    draw = draw && !multiple_requested,
                    main = main_arg
                ),
                assay_args
            )
        )
        if (is.null(res)) {
            warning(
                "Skipping assay '",
                assay_nm,
                "' because it has no rows with missing values after filtering."
            )
        } else {
            heatmaps[[idx]] <- res
            produced[[idx]] <- TRUE
        }
    }

    heatmaps <- heatmaps[produced]
    if (!length(heatmaps)) {
        return(invisible(NULL))
    }

    if (!multiple_requested) {
        return(heatmaps[[1L]])
    }

    if (!requireNamespace("gridExtra", quietly = TRUE)) {
        stop(
            "Install the `gridExtra` package to arrange multiple heatmaps: ",
            "install.packages(\"gridExtra\")."
        )
    }

    layout <- .pb_missing_layout(length(heatmaps), nrow = nrow, ncol = ncol)
    grob_list <- lapply(heatmaps, function(ht) ht$gtable)
    arranged <- do.call(
        gridExtra::arrangeGrob,
        c(
            list(
                grobs = grob_list,
                nrow = layout$nrow,
                ncol = layout$ncol
            ),
            list()
        )
    )
    if (draw) {
        grid::grid.newpage()
        grid::grid.draw(arranged)
    }

    invisible(list(grob = arranged, heatmaps = heatmaps))
}

.pb_draw_missing_heatmap <- function(
    plot_matrix,
    sample_annotation,
    sample_id_col,
    color_by,
    label_by,
    allow_color_disable,
    cluster_samples,
    cluster_features,
    show_row_dend,
    show_column_dend,
    col_vector,
    color_scheme,
    draw,
    main,
    heatmap_colors,
    heatmap_breaks,
    legend_breaks,
    legend_labels,
    label_max_chars,
    label_keep_chars,
    plot_params,
    col_label_scale = 0.6
) {
    if (nrow(plot_matrix) == 0L) {
        msg <- if (is.null(main)) {
            "No rows with missing values remain after filtering."
        } else {
            sprintf(
                "Assay '%s' has no rows with missing values after filtering.",
                main
            )
        }
        warning(msg)
        return(NULL)
    }

    sample_order <- colnames(plot_matrix)
    ann_info <- .pb_prepare_sample_annotation(
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        color_by = color_by,
        label_by = label_by,
        sample_order = sample_order,
        col_vector = col_vector,
        color_scheme = color_scheme,
        allow_color_disable = allow_color_disable
    )

    main <- if (is.null(main)) NA else main
    cluster_features <- isTRUE(cluster_features) && nrow(plot_matrix) > 1L
    cluster_samples <- isTRUE(cluster_samples) && ncol(plot_matrix) > 1L
    treeheight_row <- if (cluster_features && show_row_dend) 50 else 0
    treeheight_col <- if (cluster_samples && show_column_dend) 50 else 0

    annotation_col <- ann_info$annotation_col
    annotation_colors <- ann_info$annotation_colors
    labels_col <- ann_info$labels_col
    show_column_names <- ann_info$show_column_names

    if (!"fontsize" %in% names(plot_params)) {
        plot_params$fontsize <- 10
    }
    if (!"fontsize_row" %in% names(plot_params)) {
        plot_params$fontsize_row <- 0.6 * plot_params$fontsize
    }
    if (!"fontsize_col" %in% names(plot_params)) {
        plot_params$fontsize_col <- col_label_scale * plot_params$fontsize
    }
    # By default, pheatmap() draws borders only if the cells are large enough on
    # its temporary device, whatever the size of the figure.
    if (!"border_color" %in% names(plot_params)) {
        plot_params$border_color <- NA
    }
    if (!"labels_row" %in% names(plot_params)) {
        plot_params$labels_row <- .pb_truncate_heatmap_labels(
            rownames(plot_matrix)
        )
    }
    if (!"labels_col" %in% names(plot_params) && show_column_names) {
        default_col_labels <- if (is.null(labels_col)) {
            colnames(plot_matrix)
        } else {
            labels_col
        }
        plot_params$labels_col <- .pb_truncate_heatmap_labels(
            default_col_labels,
            max_chars = label_max_chars,
            keep_chars = label_keep_chars
        )
    }

    res <- .pb_build_pheatmap(c(
        list(
            mat = plot_matrix,
            cluster_rows = cluster_features,
            cluster_cols = cluster_samples,
            show_colnames = show_column_names,
            color = heatmap_colors,
            breaks = heatmap_breaks,
            legend_breaks = legend_breaks,
            legend_labels = legend_labels,
            annotation_col = annotation_col,
            annotation_colors = annotation_colors,
            treeheight_row = treeheight_row,
            treeheight_col = treeheight_col,
            main = main
        ),
        plot_params
    ))
    res$gtable <- .pb_fit_annotation_legend(res$gtable)
    # pheatmap() writes `filename` itself and then draws nothing.
    filename <- plot_params[["filename"]]
    writes_file <- !is.null(filename) && !is.na(filename[[1L]])
    if (draw && !writes_file) {
        grid::grid.newpage()
        grid::grid.draw(res$gtable)
    }

    res
}

# pheatmap() lays out its gtable on a temporary pdf(NULL) device. Closing that
# device activates the next open device, which need not be the caller's, so a
# drawing could land on another device. Build the heatmap without drawing and
# reactivate the caller's device, also when pheatmap() fails.
.pb_build_pheatmap <- function(args) {
    caller_device <- grDevices::dev.cur()
    on.exit(.pb_reactivate_device(caller_device), add = TRUE)
    # With many samples, pheatmap() spends most of its time on dist(). Replace it
    # unless an argument, whose name may be shortened, sets the distance or
    # changes the rows before clustering. As an expression, the distances stay
    # out of the calls that errors show.
    if (
        ncol(args$mat) >= 50L &&
            all(is.na(charmatch(
                names(args),
                c("clustering_distance_rows", "kmeans_k", "scale")
            ))) &&
            all(args$mat %in% c(0, 1))
    ) {
        args$clustering_distance_rows <- quote(.pb_binary_dist(args$mat))
    }
    do.call(pheatmap, c(args, list(silent = TRUE)))
}

.pb_reactivate_device <- function(device) {
    if (device > 1L && device %in% grDevices::dev.list()) {
        grDevices::dev.set(device)
    }
    invisible(NULL)
}

# dist() for the rows of a matrix of 0 and 1. With the values coded as 1 and -1,
# a matrix product gives the equal minus the different columns of two rows.
# Blocks of rows keep the products small.
.pb_binary_dist <- function(binary) {
    signs <- 2 * binary - 1
    n <- nrow(signs)
    blocks <- lapply(seq(1L, n, by = 500L), function(first) {
        last <- min(first + 499L, n)
        product <- tcrossprod(
            signs[seq.int(first, n), , drop = FALSE],
            signs[seq.int(first, last), , drop = FALSE]
        )
        sqrt((ncol(signs) - product[lower.tri(product)]) / 2)
    })
    structure(
        unlist(blocks),
        Size = n,
        Labels = rownames(binary),
        method = "euclidean",
        class = "dist"
    )
}

# pheatmap() estimates the width of the annotation legend and reserves too
# little for short labels, which then cross the edge of the figure. Widen the
# legend column to its content and narrow the heatmap by the difference.
.pb_fit_annotation_legend <- function(heatmap_table) {
    layout <- heatmap_table$layout
    index <- match("annotation_legend", layout$name)
    if (is.na(index)) {
        return(heatmap_table)
    }
    texts <- Filter(
        function(grob) inherits(grob, "text"),
        heatmap_table$grobs[[index]]$children
    )
    text_widths <- lapply(texts, function(grob) {
        grob$x[1L] + grid::grobWidth(grob) + grid::unit(3, "bigpts")
    })
    legend_col <- layout$l[[index]]
    reserved <- heatmap_table$widths[legend_col]
    fitted <- do.call(grid::unit.pmax, c(list(reserved), unname(text_widths)))
    heatmap_table$widths[legend_col] <- fitted
    matrix_col <- layout$l[[match("matrix", layout$name)]]
    heatmap_table$widths[matrix_col] <-
        heatmap_table$widths[matrix_col] - (fitted - reserved)
    heatmap_table
}

.pb_truncate_heatmap_labels <- function(
    labels,
    max_chars = 15L,
    keep_chars = 10L
) {
    if (is.null(labels)) {
        return(NULL)
    }

    labels <- as.character(labels)
    is_long <- !is.na(labels) & nchar(labels, type = "chars") > max_chars
    if (any(is_long)) {
        labels[is_long] <- paste0(
            substr(labels[is_long], 1L, keep_chars),
            "..."
        )
    }

    labels
}

.pb_prepare_sample_annotation <- function(
    sample_annotation,
    sample_id_col,
    color_by,
    label_by,
    sample_order,
    col_vector,
    color_scheme = "brewer",
    allow_color_disable = TRUE
) {
    sample_annotation <- .pb_align_sample_annotation_rows(
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        sample_order = sample_order
    )

    annotation_col <- NA
    annotation_colors <- NA
    labels_col <- NULL
    show_column_names <- TRUE

    if (!is.null(color_by)) {
        disable_annotation <- isTRUE(allow_color_disable) &&
            length(color_by) == 1L &&
            (isFALSE(color_by) ||
                (is.character(color_by) && identical(tolower(color_by), "no")))
        if (!disable_annotation) {
            if (!is.character(color_by)) {
                stop("`color_by` must be a character vector of column names.")
            }
            missing_cols <- setdiff(color_by, colnames(sample_annotation))
            if (length(missing_cols)) {
                stop(
                    "Columns ",
                    paste(sprintf("'%s'", missing_cols), collapse = ", "),
                    " not found in `sample_annotation`."
                )
            }
            annotation_col <- sample_annotation[, color_by, drop = FALSE]
            annotation_colors <- setNames(
                vector("list", length(color_by)),
                color_by
            )
            for (col_nm in color_by) {
                annotation_colors[[col_nm]] <-
                    .pb_build_annotation_colors(
                        annotation_col[[col_nm]],
                        col_vector
                    )
            }
            if (is.null(col_vector) && !identical(color_scheme, "brewer")) {
                if (!is.list(color_scheme)) {
                    color_scheme <- rep(list(color_scheme), length(color_by))
                    names(color_scheme) <- color_by
                }
                matched <- .pb_filter_annotation_colors(
                    color_scheme,
                    annotation_col
                )
                annotation_colors[names(matched)] <- matched
            }
        }
    }

    if (!is.null(label_by)) {
        if (
            isFALSE(label_by) ||
                (length(label_by) == 1L && identical(tolower(label_by), "no"))
        ) {
            show_column_names <- FALSE
        } else if (length(label_by) == 1L) {
            if (!label_by %in% colnames(sample_annotation)) {
                stop(
                    "Column '",
                    label_by,
                    "' not found in `sample_annotation`."
                )
            }
            labels_col <- as.character(sample_annotation[[label_by]])
        } else if (length(label_by) == length(sample_order)) {
            labels_col <- as.character(label_by)
        } else {
            stop(
                "`label_by` must be a column name or a vector with length equal to the number of samples."
            )
        }

        if (!is.null(labels_col) && anyDuplicated(labels_col)) {
            warning(
                "Duplicate column labels detected; consider providing unique labels via `label_by`."
            )
        }
    }

    list(
        annotation_col = annotation_col,
        annotation_colors = annotation_colors,
        labels_col = labels_col,
        show_column_names = show_column_names
    )
}

.pb_align_sample_annotation_rows <- function(
    sample_annotation,
    sample_id_col,
    sample_order
) {
    if (is.null(sample_annotation)) {
        sample_annotation <- data.frame(row.names = sample_order)
    } else {
        sample_annotation <- as.data.frame(
            sample_annotation,
            stringsAsFactors = FALSE
        )
        if (!is.null(sample_id_col)) {
            if (!sample_id_col %in% names(sample_annotation)) {
                stop(
                    "Column '",
                    sample_id_col,
                    "' not found in `sample_annotation`."
                )
            }
            sample_annotation[[sample_id_col]] <- as.character(
                sample_annotation[[sample_id_col]]
            )
            rownames(sample_annotation) <- sample_annotation[[sample_id_col]]
        }
    }

    if (is.null(rownames(sample_annotation))) {
        stop(
            "`sample_annotation` must have row names that match the sample ",
            "order or provide `sample_id_col`."
        )
    }

    missing_samples <- setdiff(sample_order, rownames(sample_annotation))
    if (length(missing_samples)) {
        stop(
            "`sample_annotation` is missing entries for: ",
            paste(missing_samples, collapse = ", ")
        )
    }

    sample_annotation[sample_order, , drop = FALSE]
}

.pb_build_annotation_colors <- function(values, col_vector = NULL) {
    values <- unique(as.character(values))
    values <- values[!is.na(values)]
    n <- length(values)
    if (n == 0L) {
        return(character())
    }
    if (is.null(col_vector)) {
        qual_info <- brewer.pal.info
        qual_info <- qual_info[qual_info$category == "qual", , drop = FALSE]
        palette <- unlist(
            mapply(brewer.pal, qual_info$maxcolors, rownames(qual_info))
        )
        palette <- rev(palette)
        if (length(palette) < n) {
            palette <- rep_len(palette, n)
        }
    } else {
        palette <- rep_len(col_vector, n)
    }
    setNames(palette[seq_len(n)], values)
}

.pb_missing_layout <- function(k, nrow = NULL, ncol = NULL) {
    if (k <= 0L) {
        stop("Layout requires at least one panel.")
    }
    if (is.null(nrow) && is.null(ncol)) {
        ncol <- ceiling(sqrt(k))
        nrow <- ceiling(k / ncol)
    } else if (is.null(nrow)) {
        nrow <- ceiling(k / ncol)
    } else if (is.null(ncol)) {
        ncol <- ceiling(k / nrow)
    }
    list(nrow = max(1L, as.integer(nrow)), ncol = max(1L, as.integer(ncol)))
}

.pb_collect_missing_assay_data <- function(object, assays, builder) {
    df_list <- lapply(assays, function(assay_nm) {
        mat <- pb_assay_matrix(object, assay = assay_nm)
        builder(mat, assay_nm)
    })
    keep <- vapply(
        df_list,
        function(df) !is.null(df) && nrow(df) > 0,
        logical(1)
    )
    list(df_list = df_list, keep = keep)
}

.pb_plot_missing_density <- function(
    df,
    palette,
    color_scheme,
    group_label,
    missing_label,
    valid_label,
    nrow = NULL,
    ncol = NULL,
    facet_scales = "free_y",
    density_params = list()
) {
    if (".pb_density_group" %in% names(df)) {
        density_defaults <- list(na.rm = TRUE)
        density_defaults[
            intersect(names(density_defaults), names(density_params))
        ] <- NULL
        density_layer <- do.call(
            geom_density,
            c(density_defaults, density_params)
        )
        linetype_values <- c(
            setNames("dashed", missing_label),
            setNames("solid", valid_label)
        )
        p <- ggplot(
            df,
            aes(
                x = .data$mean,
                linetype = .data$Type,
                group = interaction(
                    .data$.pb_density_group,
                    .data$Type
                )
            )
        ) +
            density_layer
        p <- color_discrete(
            color_scheme = color_scheme,
            batch_col = ".pb_density_group",
            n_batches = length(unique(df$.pb_density_group)),
            fill_or_color = "color",
            gg = p
        ) +
            labs(
                x = "Intensity",
                y = "Density",
                colour = group_label,
                linetype = "Value Type"
            ) +
            scale_linetype_manual(
                values = linetype_values,
                breaks = c(missing_label, valid_label),
                drop = FALSE
            )
    } else {
        density_defaults <- list(na.rm = TRUE)
        density_defaults[
            intersect(names(density_defaults), names(density_params))
        ] <- NULL
        density_layer <- do.call(
            geom_density,
            c(density_defaults, density_params)
        )
        p <- ggplot(df, aes(x = .data$mean, colour = .data$Type)) +
            density_layer +
            labs(x = "Intensity", y = "Density", colour = "Value Type") +
            scale_colour_manual(
                values = palette,
                breaks = c(missing_label, valid_label)
            )
    }

    if ("pbf_name" %in% names(df) && length(unique(df$pbf_name)) > 1L) {
        layout <- .pb_missing_layout(
            length(unique(df$pbf_name)),
            nrow = nrow,
            ncol = ncol
        )
        p <- p +
            facet_wrap(
                ~pbf_name,
                nrow = layout$nrow,
                ncol = layout$ncol,
                scales = facet_scales
            )
    }

    p + .pb_missing_density_theme()
}

.pb_plot_missing_frequency <- function(
    freq_df,
    fill,
    show_percent = FALSE,
    nrow = NULL,
    ncol = NULL,
    facet_scales = "free_y",
    percent_label = "Percent of Features"
) {
    y_col <- if (show_percent) "Percent" else "count"
    p <- ggplot(
        freq_df,
        aes(
            x = .data$valid_counts,
            y = .data[[y_col]]
        )
    ) +
        geom_col(fill = fill) +
        labs(
            x = "Identified in Number of Samples",
            y = if (show_percent) percent_label else "Number of Features"
        )

    if (
        "pbf_name" %in% names(freq_df) && length(unique(freq_df$pbf_name)) > 1L
    ) {
        layout <- .pb_missing_layout(
            length(unique(freq_df$pbf_name)),
            nrow = nrow,
            ncol = ncol
        )
        p <- p +
            facet_wrap(
                ~pbf_name,
                nrow = layout$nrow,
                ncol = layout$ncol,
                scales = facet_scales
            )
    }

    p
}

.pb_missing_density_df <- function(
    data_matrix,
    assay_nm,
    missing_label,
    valid_label,
    sample_annotation = NULL,
    sample_id_col = NULL,
    color_by = NULL
) {
    if (!is.matrix(data_matrix)) {
        data_matrix <- as.matrix(data_matrix)
    }
    if (!nrow(data_matrix) || !ncol(data_matrix)) {
        return(NULL)
    }

    if (!.pb_missing_grouping_disabled(color_by)) {
        group_info <- .pb_prepare_grouped_missing_annotation(
            sample_annotation = sample_annotation,
            sample_id_col = sample_id_col,
            color_by = color_by,
            sample_order = colnames(data_matrix),
            empty_message = paste(
                "Grouped density plots require one or more metadata columns",
                "in `color_by`."
            ),
            sample_message = paste(
                "Grouped density plots require unique, non-missing sample",
                "column names."
            )
        )
        df_list <- lapply(
            seq_along(group_info$group_indices),
            function(index) {
                group_matrix <- data_matrix[,
                    group_info$group_indices[[index]],
                    drop = FALSE
                ]
                df <- .pb_missing_density_df(
                    data_matrix = group_matrix,
                    assay_nm = assay_nm,
                    missing_label = missing_label,
                    valid_label = valid_label
                )
                if (is.null(df) || !nrow(df)) {
                    return(NULL)
                }
                df$.pb_density_group <-
                    group_info$annotation$.group_key[[index]]
                df
            }
        )
        df_list <- Filter(Negate(is.null), df_list)
        if (!length(df_list)) {
            return(NULL)
        }
        return(do.call(rbind, df_list))
    }

    has_observation <- rowSums(!is.na(data_matrix)) > 0
    if (!any(has_observation)) {
        return(NULL)
    }
    row_means <- rowMeans(
        data_matrix[has_observation, , drop = FALSE],
        na.rm = TRUE
    )
    missing_flag <- apply(
        data_matrix[has_observation, , drop = FALSE],
        1,
        function(v) any(is.na(v))
    )
    df <- data.frame(
        mean = row_means,
        Type = ifelse(missing_flag, missing_label, valid_label),
        pbf_name = assay_nm,
        stringsAsFactors = FALSE
    )
    df[is.finite(df$mean), , drop = FALSE]
}

.pb_missing_density_group_title <- function(color_by) {
    if (.pb_missing_grouping_disabled(color_by)) {
        return(NULL)
    }
    color_by <- unique(color_by)
    if (length(color_by) == 1L) {
        return(as.character(color_by))
    }

    "Group"
}

.pb_resolve_missing_density_color_scheme <- function(
    color_scheme,
    color_by,
    col_vector = NULL,
    group_values = NULL
) {
    uses_col_vector <- !is.null(col_vector)
    resolved <- if (uses_col_vector) {
        col_vector
    } else if (is.null(color_scheme)) {
        "brewer"
    } else if (is.list(color_scheme)) {
        color_by <- unique(color_by)
        if (
            length(color_by) == 1L &&
                !is.null(names(color_scheme)) &&
                color_by %in% names(color_scheme)
        ) {
            color_scheme[[color_by]]
        } else {
            "brewer"
        }
    } else {
        color_scheme
    }

    is_brewer <- is.character(resolved) &&
        length(resolved) == 1L &&
        identical(unname(resolved), "brewer")
    resolved_names <- names(resolved)
    if (
        !is.null(group_values) &&
            !is_brewer &&
            is.atomic(resolved) &&
            length(resolved) &&
            (uses_col_vector ||
                is.null(resolved_names) ||
                all(!nzchar(resolved_names)))
    ) {
        resolved <- rep_len(
            unname(resolved),
            length(unique(as.character(group_values)))
        )
    }

    resolved
}

.pb_missing_density_theme <- function() {
    theme_bw() +
        theme(
            panel.grid.major = element_line(color = "grey92"),
            panel.grid.minor = element_blank()
        )
}

.pb_missing_frequency_df <- function(data_matrix, assay_nm) {
    if (!is.matrix(data_matrix)) {
        data_matrix <- as.matrix(data_matrix)
    }
    if (!nrow(data_matrix) || !ncol(data_matrix)) {
        return(NULL)
    }
    valid_counts <- rowSums(!is.na(data_matrix))
    freq_df <- as.data.frame(table(valid_counts), stringsAsFactors = FALSE)
    if (!nrow(freq_df)) {
        return(NULL)
    }
    freq_df$valid_counts <- as.integer(as.character(freq_df$valid_counts))
    data.frame(
        valid_counts = freq_df$valid_counts,
        count = freq_df$Freq,
        pbf_name = assay_nm,
        stringsAsFactors = FALSE
    )
}

.pb_match_palette <- function(palette, values) {
    if (is.null(palette)) {
        return(NULL)
    }
    if (is.null(names(palette))) {
        names(palette) <- values[seq_along(palette)]
    }
    missing <- setdiff(values, names(palette))
    if (length(missing)) {
        palette <- c(
            palette,
            setNames(rep_len(palette, length(missing)), missing)
        )
    }
    palette[values]
}
