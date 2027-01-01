#' cluster the samples to see which technical or biological factor dominates
#' @md
#'
#' @inheritParams proBatch
#' @param distance distance metric used for clustering
#' @param agglomeration agglomeration methods as used by \code{hclust}
#' @param label_samples if \code{TRUE} sample IDs (column names of
#' \code{data_matrix}) will be printed
#' @param label_font size of the font. Is active if \code{label_samples} is
#' \code{TRUE}, ignored otherwise
#' @param fill_the_missing numeric value that replaces missing values. If
#' \code{NULL}, features with missing values are excluded.
#' @param ... other parameters of \code{plotDendroAndColors} from
#' \code{WGCNA} package
#' @param return_ggplot logical; when \code{TRUE}, the dendrogram is captured
#'   as a `ggplot` object, which requires the `ggplotify` package; its title is
#'   then drawn as the ggplot title. When \code{FALSE}, the dendrogram is drawn
#'   with base graphics on the active device. Defaults to \code{FALSE} for the
#'   default method; the `ProBatchFeatures` method uses \code{TRUE} unless
#'   \code{return_ggplot = FALSE} is passed through \code{...}.
#' @param return_gridExtra logical; when plotting multiple assays from a
#'   `ProBatchFeatures` object, returning \code{TRUE} provides a list with the
#'   arranged grob and individual plots (see `gridExtra::arrangeGrob`).
#'   Requires captured `ggplot` output: with base graphics and several assays,
#'   \code{TRUE} is an error. Ignored by the default method.
#' @param plot_ncol optional integer controlling the number of columns when
#'   arranging multiple assays. Requires captured `ggplot` output: with base
#'   graphics and several assays, a non-\code{NULL} value is an error. Ignored
#'   by the default method.
#' @param data_matrix Input object: matrix-like data or a
#'   `ProBatchFeatures` object.
#' @param pbf_name Assay name(s) used when `data_matrix` is a
#'   `ProBatchFeatures`.
#' @param color_key logical; draw a key of the color bars to the right of the
#'   dendrogram. Columns with more than 20 distinct values are left out.
#'
#' @name plot_hierarchical_clustering
#'
#' @return For the default method, a `ggplot` object when
#'   `return_ggplot = TRUE`; otherwise the dendrogram is drawn with base
#'   graphics and the value of [WGCNA::plotDendroAndColors()] is returned
#'   invisibly. The `ProBatchFeatures` method returns the single-assay result
#'   for one assay. Several captured assays are arranged and returned
#'   invisibly; with `return_gridExtra = TRUE`, an invisible list containing
#'   the arranged `grob` and named per-assay `plots` is returned. With base
#'   graphics, including when `ggplotify` is unavailable, each assay is drawn
#'   on its own page of the active device, and an invisible list of per-assay
#'   results is returned, named and ordered by assay.
#' @examples
#' # Load necessary datasets
#' data(
#'     list = c("example_proteome_matrix", "example_sample_annotation"),
#'     package = "proBatch"
#' )
#'
#' selected_batches <- example_sample_annotation$MS_batch %in%
#'     c("Batch_1", "Batch_2")
#' selected_samples <- example_sample_annotation$FullRunName[selected_batches]
#' test_matrix <- example_proteome_matrix[, selected_samples]
#'
#' # with defined color scheme:
#' color_list <- sample_annotation_to_colors(example_sample_annotation,
#'     factor_columns = c("MS_batch", "Strain", "Diet", "digestion_batch"),
#'     numeric_columns = c("DateTime", "order")
#' )
#' hierarchical_clustering_plot <- plot_hierarchical_clustering(
#'     example_proteome_matrix, example_sample_annotation,
#'     factors_to_plot = c("MS_batch", "Strain", "DateTime", "digestion_batch"),
#'     color_list = color_list, # can be NULL
#'     distance = "euclidean", agglomeration = "complete",
#'     label_samples = FALSE
#' )
#'
#' @export
#'
#' @seealso \code{\link[stats]{hclust}},
#'   \code{\link{sample_annotation_to_colors}},
#'   \code{\link[WGCNA]{plotDendroAndColors}}
plot_hierarchical_clustering.default <- function(
    data_matrix,
    sample_annotation,
    sample_id_col = "FullRunName",
    color_list = NULL,
    factors_to_plot = NULL,
    fill_the_missing = 0,
    distance = "euclidean",
    agglomeration = "complete",
    label_samples = TRUE,
    label_font = .2,
    filename = NULL,
    width = 38,
    height = 25,
    units = c("cm", "in", "mm"),
    plot_title = NULL,
    return_ggplot = FALSE,
    ...,
    color_key = TRUE
) {
    dots <- list(...)
    alignment <- .pb_align_matrix_and_annotation(
        data_matrix = data_matrix,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col
    )
    data_matrix <- alignment$data_matrix
    sample_annotation <- alignment$sample_annotation

    data_matrix <- .pb_handle_missing_wrapper(
        data_matrix = data_matrix,
        warning_message = "Hierarchical clustering cannot operate with missing values in the matrix",
        fill_the_missing = fill_the_missing
    )

    dist_matrix <- dist(t(as.matrix(data_matrix)), method = distance)
    hierarchical_clust <- hclust(dist_matrix, method = agglomeration)
    if (label_samples) {
        cex.dendroLabels <- label_font
        if (ncol(data_matrix) > 80) {
            warning(
                "Too many samples, adjust the font with `label_font` argument or
              remove labels by setting `label_samples = FALSE` in
              function call"
            )
        }
    } else {
        cex.dendroLabels <- 0.9
    }

    color_list <- .pb_resolve_color_list(
        color_list = color_list,
        annotation_df = sample_annotation,
        id_col = sample_id_col,
        columns = factors_to_plot,
        warn_message = "color_list for samples annotation not defined, inferring automatically. Numeric/factor columns are guessed, for more controlled color mapping use sample_annotation_to_colors()"
    )

    color_df <- NULL
    if (!is.null(sample_annotation)) {
        color_source <- color_list
        if (is.null(color_source)) {
            color_source <- list()
        }
        color_df <- color_list_to_df(
            color_source,
            sample_annotation,
            sample_id_col
        )
    }
    key <- if (color_key) .pb_color_key_grob(color_df, sample_annotation)

    device <- .pb_open_graphics_device(
        filename = filename,
        width = width,
        height = height,
        units = units,
        plot_title = plot_title
    )
    if (isTRUE(device$opened)) {
        on.exit(device$close(), add = TRUE)
    }

    plot_call <- c(
        list(
            dendro = hierarchical_clust,
            colors = color_df,
            rowTextAlignment = "left",
            main = plot_title,
            hang = -0.1,
            addGuide = TRUE,
            dendroLabels = if (label_samples) NULL else FALSE,
            cex.dendroLabels = cex.dendroLabels
        ),
        dots
    )

    capture_as_ggplot <- isTRUE(return_ggplot)
    if (capture_as_ggplot && !requireNamespace("ggplotify", quietly = TRUE)) {
        warning(
            "Package 'ggplotify' is required to return the dendrogram as a ggplot object; drawing with base graphics instead."
        )
        capture_as_ggplot <- FALSE
    }

    if (capture_as_ggplot) {
        # The base-graphics capture clips the top of multi-line titles, so
        # ggplot draws the title and the dendrogram keeps a one-line top
        # margin (WGCNA's default `marAll` is c(1, 5, 3, 1)).
        capture_title <- .pb_collapsed_plot_title(plot_title)
        capture_call <- plot_call
        if (!is.null(capture_title)) {
            capture_call["main"] <- list(NULL)
            if (!"marAll" %in% names(dots)) {
                capture_call$marAll <- c(1, 5, 1, 1)
            }
        }
        plot_fun <- function() {
            oldpar <- graphics::par(no.readonly = TRUE)
            on.exit(graphics::par(oldpar), add = TRUE)
            do.call(plotDendroAndColors, capture_call)
        }
        gg <- ggplotify::as.ggplot(plot_fun)
        if (!is.null(capture_title)) {
            gg <- gg +
                ggtitle(capture_title) +
                theme(plot.title = element_text(face = "bold", hjust = 0.5))
        }
        if (!is.null(key)) {
            gg <- gg + guides(color_key = guide_custom(key))
        }

        if (isTRUE(device$opened)) {
            # draw ggplot without using print() to satisfy
            # linting/tools expecting show methods
            grid::grid.newpage()
            grid::grid.draw(ggplot2::ggplotGrob(gg))
        }

        return(gg)
    }

    if (is.null(key)) {
        return(do.call(plotDendroAndColors, plot_call))
    }
    oldpar <- graphics::par(oma = graphics::par("oma") + c(0, 0, 0, 7))
    on.exit(graphics::par(oldpar), add = TRUE, after = FALSE)
    result <- do.call(plotDendroAndColors, plot_call)
    key_position <- grid::viewport(
        x = 1,
        width = grid::grobWidth(key),
        just = "right"
    )
    grid.draw(grobTree(key, vp = key_position))
    invisible(result)
}

#' @rdname plot_hierarchical_clustering
#' @method plot_hierarchical_clustering ProBatchFeatures
#' @export
plot_hierarchical_clustering.ProBatchFeatures <- function(
    data_matrix,
    pbf_name = NULL,
    sample_annotation = NULL,
    sample_id_col = "FullRunName",
    plot_title = NULL,
    return_gridExtra = FALSE,
    plot_ncol = NULL,
    ...
) {
    object <- data_matrix
    dots <- list(...)
    if (!"return_ggplot" %in% names(dots)) {
        dots$return_ggplot <- TRUE
    }
    # Without a ggplot capture, plotDendroAndColors() draws every assay on its
    # own page of the active device, so the dendrograms cannot be arranged and
    # a title shared by the arrangement would never be drawn.
    capture <- isTRUE(dots$return_ggplot) &&
        requireNamespace("ggplotify", quietly = TRUE)
    prep <- .pb_prepare_multi_assay(
        object = object,
        pbf_name = pbf_name,
        dots = dots,
        plot_title = plot_title,
        default_title_fun = function(x) x,
        allow_shared_title = capture
    )
    assays <- prep$assays
    dots <- prep$dots
    filename_list <- prep$filename_list
    split_arg <- prep$split_arg
    titles <- prep$titles
    shared_title <- prep$shared_title

    if (
        !capture &&
            length(assays) > 1L &&
            (isTRUE(return_gridExtra) || !is.null(plot_ncol))
    ) {
        stop(
            "`plot_ncol` and `return_gridExtra = TRUE` arrange dendrograms ",
            "captured as ggplot objects, which requires ",
            "`return_ggplot = TRUE` and the 'ggplotify' package. ",
            "Base graphics draw each assay on its own page.",
            call. = FALSE
        )
    }

    default_sample_annotation <- .pb_default_sample_annotation(
        object = object,
        sample_id_col = sample_id_col
    )
    sample_ann_list <- split_arg(sample_annotation)

    plot_list <- vector("list", length(assays))
    names(plot_list) <- assays

    for (i in seq_along(assays)) {
        assay_nm <- assays[[i]]
        data_matrix <- pb_assay_matrix(object, assay_nm)
        sample_ann <- sample_ann_list[[i]]
        if (is.null(sample_ann)) {
            sample_ann <- default_sample_annotation
        }

        call_args <- .pb_per_assay_dots(dots, filename_list, i)

        call_args <- c(
            list(
                data_matrix = data_matrix,
                sample_annotation = sample_ann,
                sample_id_col = sample_id_col,
                plot_title = titles[i]
            ),
            call_args
        )

        # Single-bracket assignment keeps the element when a result is NULL.
        plot_list[i] <- list(do.call(
            plot_hierarchical_clustering.default,
            call_args
        ))
    }

    if (!capture) {
        if (length(plot_list) == 1L) {
            return(invisible(plot_list[[1L]]))
        }
        return(invisible(plot_list))
    }

    plot_list <- .pb_attach_shared_title(plot_list, shared_title)

    .pb_arrange_plot_list(
        plot_list,
        convert_fun = ggplotGrob,
        plot_ncol = plot_ncol,
        return_gridExtra = return_gridExtra
    )
}

#' @export
plot_hierarchical_clustering <-
    function(data_matrix, ...) UseMethod("plot_hierarchical_clustering")

#' Plot the heatmap of samples (cols) vs features (rows)
#' @md
#'
#' @inheritParams proBatch
#' @param factors_to_plot vector of technical and biological factors to be
#' plotted in this diagnostic plot (assumed to be present in
#' \code{sample_annotation})
#' @param fill_the_missing numeric value that the missing values are
#'   replaced with, or \code{NULL} if features with missing
#'   values are to be excluded.
#' @param color_for_missing special color to mark missing values.
#' Usually black or white, depending on \code{heatmap_color}
#' @param heatmap_color vector of colors used in heatmap (typically a gradient)
#' @param cluster_rows boolean value determining if rows
#' should be clustered
#' @param cluster_cols boolean value determining if columns
#' should be clustered
#' @param factors_of_feature_ann vector of factors that characterize features,
#' as listed in \code{peptide_annotation}
#' @param color_list_features list, as returned by
#' \code{sample_annotation_to_colors}, but mapping \code{peptide_annotation}
#' where each item contains a color vector for each factor
#' to be mapped to the color.
#' @param ... other parameters of \code{link[pheatmap]{pheatmap}}
#' @param data_matrix Input object: matrix-like data or a
#'   `ProBatchFeatures` object.
#' @param pbf_name Assay name(s) used when `data_matrix`
#'   is a `ProBatchFeatures`.
#' @param return_gridExtra Logical; for multiple assays, return an invisible
#'   list with `grob`, the arranged plot, and `plots`, the named per-assay
#'   results.
#' @param plot_ncol Number of columns when arranging multiple assay plots.
#'
#' @return For matrix input or one selected `ProBatchFeatures` assay, a
#'   `pheatmap` object. For multiple assays, an arranged plot is returned
#'   invisibly; with `return_gridExtra = TRUE`, an invisible list containing
#'   `grob` and the named per-assay `plots` is returned.
#' @export
#'
#' @examples
#' # Load necessary datasets
#' data(
#'     list = c("example_proteome_matrix", "example_sample_annotation"),
#'     package = "proBatch"
#' )
#'
#' # Use a smaller subset for the example
#' example_proteome_matrix_small <- example_proteome_matrix[1:50, ]
#'
#' log_transformed_matrix <- log_transform_dm(example_proteome_matrix_small)
#' color_list <- sample_annotation_to_colors(example_sample_annotation,
#'     factor_columns = c(
#'         "MS_batch", "EarTag", "Strain",
#'         "Diet", "digestion_batch", "Sex"
#'     ),
#'     numeric_columns = c("DateTime", "order")
#' )
#'
#' heatmap_plot <- plot_heatmap_diagnostic(log_transformed_matrix,
#'     example_sample_annotation,
#'     factors_to_plot = c("MS_batch", "digestion_batch", "Diet", "DateTime"),
#'     cluster_cols = TRUE, cluster_rows = FALSE,
#'     color_list = color_list, # can be NULL
#'     show_rownames = FALSE, show_colnames = FALSE
#' )
#'
#' @seealso \code{\link{sample_annotation_to_colors}},
#' \code{\link[pheatmap]{pheatmap}}
#'
#' @name plot_heatmap_diagnostic
plot_heatmap_diagnostic.default <- function(
    data_matrix,
    sample_annotation = NULL,
    sample_id_col = "FullRunName",
    factors_to_plot = NULL,
    fill_the_missing = -1,
    color_for_missing = "black",
    heatmap_color = colorRampPalette(
        rev(brewer.pal(
            n = 7,
            name = "RdYlBu"
        ))
    )(100),
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    color_list = NULL,
    peptide_annotation = NULL,
    feature_id_col = NULL,
    factors_of_feature_ann = NULL,
    color_list_features = NULL,
    filename = NULL,
    width = 7,
    height = 7,
    units = c("cm", "in", "mm"),
    plot_title = NULL,
    ...
) {
    alignment <- .pb_align_matrix_and_annotation(
        data_matrix = data_matrix,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col
    )
    data_matrix <- alignment$data_matrix
    sample_annotation <- alignment$sample_annotation

    # infer the color scheme for sample annotation (cols)
    color_list <- .pb_resolve_color_list(
        color_list = color_list,
        annotation_df = sample_annotation,
        id_col = sample_id_col,
        columns = factors_to_plot,
        warn_message = "color_list for samples (cols) not defined, inferring automatically. Numeric/factor columns are guessed, for more controlled color mapping use sample_annotation_to_colors()"
    )

    if (is.null(factors_of_feature_ann) && !is.null(peptide_annotation)) {
        # in case c("KEGG_pathway","evolutionary_distance") are present in
        # the annotation, use them
        factors_of_feature_ann <- intersect(
            c("KEGG_pathway", "evolutionary_distance"),
            names(peptide_annotation)
        )
    }

    # infer the color scheme for feature annotation (rows)
    if (!is.null(peptide_annotation)) {
        if (is.null(factors_of_feature_ann)) {
            factors_of_feature_ann <- names(peptide_annotation)[vapply(
                peptide_annotation,
                function(x) is.factor(x) || is.character(x),
                logical(1)
            )]
        }
        if (is.null(feature_id_col)) {
            stop(
                "feature_id_col must be specified when peptide_annotation is provided"
            )
        }
    }

    color_list_features <- .pb_resolve_color_list(
        color_list = color_list_features,
        annotation_df = peptide_annotation,
        id_col = feature_id_col,
        columns = factors_of_feature_ann,
        warn_message = "color_list_features for features (rows) not defined, inferring automatically. Numeric/factor columns are guessed, for more controlled color mapping use sample_annotation_to_colors()"
    )

    p <- plot_heatmap_generic(
        data_matrix,
        column_annotation_df = sample_annotation,
        row_annotation_df = peptide_annotation,
        fill_the_missing = fill_the_missing,
        col_ann_id_col = sample_id_col,
        row_ann_id_col = feature_id_col,
        columns_for_cols = factors_to_plot,
        columns_for_rows = factors_of_feature_ann,
        cluster_rows = cluster_rows,
        cluster_cols = cluster_cols,
        annotation_color_cols = color_list,
        annotation_color_rows = color_list_features,
        heatmap_color = heatmap_color,
        color_for_missing = color_for_missing,
        filename = filename,
        width = width,
        height = height,
        units = units,
        plot_title = plot_title,
        ...
    )
    return(p)
}

#' @rdname plot_heatmap_diagnostic
#' @method plot_heatmap_diagnostic ProBatchFeatures
#' @export
plot_heatmap_diagnostic.ProBatchFeatures <- function(
    data_matrix,
    pbf_name = NULL,
    sample_annotation = NULL,
    sample_id_col = "FullRunName",
    peptide_annotation = NULL,
    feature_id_col = "peptide_group_label",
    plot_title = NULL,
    return_gridExtra = FALSE,
    plot_ncol = NULL,
    ...
) {
    object <- data_matrix
    prep <- .pb_prepare_multi_assay(
        object = object,
        pbf_name = pbf_name,
        dots = list(...),
        plot_title = plot_title,
        default_title_fun = function(x) x,
        set_silent = TRUE
    )
    assays <- prep$assays
    dots <- prep$dots
    filename_list <- prep$filename_list
    split_arg <- prep$split_arg
    titles <- prep$titles
    shared_title <- prep$shared_title

    default_sample_annotation <- .pb_default_sample_annotation(
        object = object,
        sample_id_col = sample_id_col
    )
    sample_ann_list <- split_arg(sample_annotation)
    peptide_ann_list <- split_arg(peptide_annotation)

    plot_list <- vector("list", length(assays))
    names(plot_list) <- assays

    for (i in seq_along(assays)) {
        assay_nm <- assays[[i]]
        data_matrix <- pb_assay_matrix(object, assay_nm)
        sample_ann <- sample_ann_list[[i]]
        if (is.null(sample_ann)) {
            sample_ann <- default_sample_annotation
        }
        peptide_ann <- peptide_ann_list[[i]]
        if (is.null(peptide_ann)) {
            peptide_ann <- .pb_default_feature_annotation(
                object = object,
                assay_name = assay_nm,
                feature_annotation = NULL,
                feature_id_col = feature_id_col
            )
        }

        call_args <- .pb_per_assay_dots(dots, filename_list, i)

        call_args <- c(
            list(
                data_matrix = data_matrix,
                sample_annotation = sample_ann,
                sample_id_col = sample_id_col,
                peptide_annotation = peptide_ann,
                feature_id_col = feature_id_col,
                plot_title = titles[i]
            ),
            call_args
        )

        plot_list[[i]] <- do.call(plot_heatmap_diagnostic.default, call_args)
    }

    plot_list <- .pb_attach_shared_title(plot_list, shared_title)

    .pb_arrange_plot_list(
        plot_list,
        convert_fun = function(x) x$gtable,
        plot_ncol = plot_ncol,
        return_gridExtra = return_gridExtra
    )
}

#' @export
plot_heatmap_diagnostic <-
    function(data_matrix, ...) UseMethod("plot_heatmap_diagnostic")

#' Plot the heatmap
#' @md
#'
#' @inheritParams proBatch
#' @param data_matrix the matrix of data to be plotted
#' @param column_annotation_df data frame annotating columns of
#' \code{data_matrix}
#' @param row_annotation_df data frame annotating rows of \code{data_matrix}
#' @param col_ann_id_col column of \code{column_annotation_df} whose values are
#' unique identifiers of columns in \code{data_matrix}
#' @param row_ann_id_col column of \code{row_annotation_df} whose values are
#' unique identifiers of rows in \code{data_matrix}
#' @param columns_for_cols vector of factors (columns) of
#' \code{column_annotation_df} that will be mapped to color
#' annotation of heatmap columns
#' @param columns_for_rows vector of factors (columns) of
#' \code{row_annotation_df} that will be mapped to color
#' annotation of heatmap rows
#' @param cluster_rows boolean: whether the rows should be clustered
#' @param cluster_cols boolean: whether the columns should be clustered
#' @param annotation_color_cols list of color vectors for column annotation,
#' for each factor to be plotted; for factor-like variables a named vector
#' (names should correspond to the levels of factors). Advisable to supply here
#' color list returned by \code{sample_annotation_to_colors}
#' @param annotation_color_rows list of color vectors for row annotation,
#' for each factor to be plotted; for factor-like variables a named vector
#' (names should correspond to the levels of factors). Advisable to supply here
#' color list returned by \code{sample_annotation_to_colors}
#' @param fill_the_missing numeric value that the missing values are
#'   replaced with, or \code{NULL} if features with missing
#'   values are to be excluded.
#' @param color_for_missing special color to mark missing values.
#' Usually black or white, depending on \code{heatmap_color}
#' @param heatmap_color vector of colors used in heatmap (typically a gradient)
#' @param ... other parameters of \code{link[pheatmap]{pheatmap}}
#' @param data_matrix Input object: matrix-like data or a
#'   `ProBatchFeatures` object.
#' @param pbf_name Assay name(s) used when `data_matrix`
#'   is a `ProBatchFeatures`.
#' @param return_gridExtra Logical; for multiple assays, return an invisible
#'   list with `grob`, the arranged plot, and `plots`, the named per-assay
#'   results.
#' @param plot_ncol Number of columns when arranging multiple assay plots.
#'
#' @name plot_heatmap_generic
#'
#' @return For matrix input or one selected `ProBatchFeatures` assay, a
#'   `pheatmap` object. For multiple assays, an arranged plot is returned
#'   invisibly; with `return_gridExtra = TRUE`, an invisible list containing
#'   `grob` and the named per-assay `plots` is returned.
#' @export
#'
#' @examples
#' data(
#'     list = c("example_proteome_matrix", "example_sample_annotation"),
#'     package = "proBatch"
#' )
#' p <- plot_heatmap_generic(log_transform_dm(example_proteome_matrix),
#'     column_annotation_df = example_sample_annotation,
#'     columns_for_cols = c("MS_batch", "digestion_batch", "Diet", "DateTime"),
#'     plot_title = "test_heatmap",
#'     show_rownames = FALSE, show_colnames = FALSE
#' )
#'
plot_heatmap_generic.default <- function(
    data_matrix,
    column_annotation_df = NULL,
    row_annotation_df = NULL,
    col_ann_id_col = NULL,
    row_ann_id_col = NULL,
    columns_for_cols = c(
        "MS_batch",
        "Diet",
        "DateTime",
        "order"
    ),
    columns_for_rows = c(
        "KEGG_pathway",
        "WGCNA_module",
        "evolutionary_distance"
    ),
    cluster_rows = FALSE,
    cluster_cols = TRUE,
    annotation_color_cols = NULL,
    annotation_color_rows = NULL,
    fill_the_missing = -1,
    color_for_missing = "black",
    heatmap_color = colorRampPalette(
        rev(brewer.pal(
            n = 7,
            name = "RdYlBu"
        ))
    )(100),
    filename = NULL,
    width = 7,
    height = 7,
    units = c("cm", "in", "mm"),
    plot_title = NULL,
    ...
) {
    # deal with the missing values
    warning_message <-
        "Heatmap cannot operate with missing values in the matrix"
    data_matrix <- .pb_handle_missing_wrapper(
        data_matrix = data_matrix,
        warning_message = warning_message,
        fill_the_missing = fill_the_missing
    )
    if (
        is.null(fill_the_missing) &
            any(is.na(data_matrix)) &
            (!cluster_rows | !cluster_cols)
    ) {
        message(
            "With NAs removed, clustering of heatmap will work,
              specify: cluster_rows = T, cluster_cols = T"
        )
    }

    if (!is.null(fill_the_missing)) {
        heatmap_color <- c(color_for_missing, heatmap_color)
    }

    if (is.null(col_ann_id_col)) {
        col_ann_id_col <- "FullRunName"
        message(
            sprintf(
                "Column %s is not in the data, using default",
                col_ann_id_col
            )
        )
    }
    if (is.null(row_ann_id_col)) {
        row_ann_id_col <- "peptide_group_label"
        message(
            sprintf(
                "Column %s is not in the data, using default",
                row_ann_id_col
            )
        )
    }

    if (is.null(columns_for_rows)) {
        message("columns_for_rows is NULL, adding default columns if present")
    }

    ann_info <- .pb_prepare_pheatmap_annotations(
        data_matrix = data_matrix,
        column_annotation_df = column_annotation_df,
        row_annotation_df = row_annotation_df,
        col_ann_id_col = col_ann_id_col,
        row_ann_id_col = row_ann_id_col,
        columns_for_cols = columns_for_cols,
        columns_for_rows = columns_for_rows,
        annotation_color_cols = annotation_color_cols,
        annotation_color_rows = annotation_color_rows
    )
    annotation_col <- ann_info$annotation_col
    annotation_row <- ann_info$annotation_row
    annotation_color_list <- ann_info$annotation_color_list

    if (is.null(annotation_col) || is.null(annotation_row)) {
        warning(
            "annotation_row and / or annotation_col are not specified for heatmap
            (annotation of rows/cols such as sample annotation will not be plotted)"
        )
    }

    if (is.null(plot_title)) {
        plot_title <- NA
    }
    if (is.null(filename)) {
        filename <- NA
    }
    units_adjusted <- adjust_units(units, width, height)
    units <- units_adjusted$unit
    width <- units_adjusted$width
    height <- units_adjusted$height

    extra_args <- list(...)
    if (!("breaks" %in% names(extra_args))) {
        finite_vals <- data_matrix[is.finite(data_matrix)]
        if (length(finite_vals)) {
            rng <- range(finite_vals)
            if (isTRUE(rng[1] == rng[2])) {
                center <- rng[1]
                span <- if (isTRUE(center == 0)) 1 else abs(center) * 1e-3
                if (!is.finite(span) || span == 0) {
                    span <- 1
                }
                extra_args$breaks <- seq(
                    center - span,
                    center + span,
                    length.out = length(heatmap_color) + 1
                )
            }
        }
    }

    p <- do.call(
        pheatmap,
        c(
            list(
                mat = data_matrix,
                cluster_rows = cluster_rows,
                cluster_cols = cluster_cols,
                color = heatmap_color,
                annotation_col = annotation_col,
                annotation_row = annotation_row,
                annotation_colors = annotation_color_list,
                filename = filename,
                width = width,
                height = height,
                main = plot_title
            ),
            extra_args
        )
    )
    return(p)
}

#' @rdname plot_heatmap_generic
#' @method plot_heatmap_generic ProBatchFeatures
#' @export
plot_heatmap_generic.ProBatchFeatures <- function(
    data_matrix,
    pbf_name = NULL,
    column_annotation_df = NULL,
    row_annotation_df = NULL,
    col_ann_id_col = NULL,
    row_ann_id_col = NULL,
    plot_title = NULL,
    return_gridExtra = FALSE,
    plot_ncol = NULL,
    ...
) {
    object <- data_matrix
    prep <- .pb_prepare_multi_assay(
        object = object,
        pbf_name = pbf_name,
        dots = list(...),
        plot_title = plot_title,
        default_title_fun = function(x) x,
        set_silent = TRUE
    )
    assays <- prep$assays
    dots <- prep$dots
    filename_list <- prep$filename_list
    split_arg <- prep$split_arg
    titles <- prep$titles
    shared_title <- prep$shared_title

    default_col_ann <- .pb_default_sample_annotation(
        object = object,
        sample_id_col = if (is.null(col_ann_id_col)) {
            "FullRunName"
        } else {
            col_ann_id_col
        }
    )
    col_ann_list <- split_arg(column_annotation_df)
    row_ann_list <- split_arg(row_annotation_df)

    plot_list <- vector("list", length(assays))
    names(plot_list) <- assays

    for (i in seq_along(assays)) {
        assay_nm <- assays[[i]]
        data_matrix <- pb_assay_matrix(object, assay_nm)
        col_ann <- col_ann_list[[i]]
        if (is.null(col_ann)) {
            col_ann <- default_col_ann
        }
        row_ann <- row_ann_list[[i]]

        if (is.null(row_ann)) {
            id_col <-
                if (is.null(row_ann_id_col)) {
                    "peptide_group_label"
                } else {
                    row_ann_id_col
                }
            row_ann <- .pb_default_feature_annotation(
                object = object,
                assay_name = assay_nm,
                feature_annotation = NULL,
                feature_id_col = id_col
            )
        }

        call_args <- .pb_per_assay_dots(dots, filename_list, i)

        call_args <- c(
            list(
                data_matrix = data_matrix,
                column_annotation_df = col_ann,
                row_annotation_df = row_ann,
                col_ann_id_col = col_ann_id_col,
                row_ann_id_col = row_ann_id_col,
                plot_title = titles[i]
            ),
            call_args
        )
        plot_list[[i]] <- do.call(plot_heatmap_generic.default, call_args)
    }

    plot_list <- .pb_attach_shared_title(plot_list, shared_title)

    .pb_arrange_plot_list(
        plot_list,
        convert_fun = function(x) x$gtable,
        plot_ncol = plot_ncol,
        return_gridExtra = return_gridExtra
    )
}

#' @export
plot_heatmap_generic <-
    function(data_matrix, ...) UseMethod("plot_heatmap_generic")

# Fixed PVCA shares use sequential (Type I) sums of squares. One design
# decomposition fits all retained components without rebuilding each model.
.pb_pvca_fixed <- function(
    data_matrix,
    sample_annotation,
    factors,
    pca_threshold,
    interactions,
    term_order
) {
    if (
        !is.numeric(pca_threshold) ||
            length(pca_threshold) != 1L ||
            !is.finite(pca_threshold) ||
            pca_threshold <= 0 ||
            pca_threshold > 1
    ) {
        stop("pca_threshold must be a finite number in (0, 1].")
    }
    if (is.null(term_order)) {
        term_order <- factors
    }
    if (
        !is.character(term_order) ||
            anyNA(term_order) ||
            anyDuplicated(term_order) ||
            !setequal(term_order, factors)
    ) {
        stop("term_order must be a permutation of the retained PVCA factors.")
    }
    design_data <- sample_annotation[term_order]
    if (anyNA(design_data)) {
        stop("Fixed-effects PVCA requires non-missing factor annotations.")
    }
    design_data[] <- lapply(design_data, factor)
    # Internal names keep arbitrary annotation names out of formula parsing.
    names(design_data) <- paste0("f", seq_along(term_order))
    model_terms <- stats::terms(
        if (interactions) ~ .^2 else ~.,
        data = design_data
    )
    design <- stats::model.matrix(model_terms, design_data)
    labels <- vapply(
        strsplit(attr(model_terms, "term.labels"), ":", fixed = TRUE),
        function(x) {
            paste(term_order[match(x, names(design_data))], collapse = ":")
        },
        character(1)
    )

    if (
        !is.matrix(data_matrix) ||
            !is.numeric(data_matrix) ||
            nrow(data_matrix) < 2L ||
            ncol(data_matrix) < 2L ||
            any(!is.finite(data_matrix))
    ) {
        stop(
            "Fixed-effects PVCA requires a finite numeric matrix with at least two features and two samples."
        )
    }
    centered <- data_matrix - rowMeans(data_matrix)
    if (any(matrixStats::colVars(centered) <= 0)) {
        stop(
            "Fixed-effects PVCA requires nonzero variance in every centered sample column."
        )
    }
    eig <- eigen(stats::cor(centered), symmetric = TRUE)
    positive <- eig$values >
        max(eig$values) * ncol(data_matrix) * .Machine$double.eps
    values <- eig$values[positive]
    cumulative <- cumsum(values) / sum(values)
    n_components <- min(
        length(values),
        max(
            3L,
            which(cumulative >= min(pca_threshold, tail(cumulative, 1L)))[1L]
        )
    )
    retained <- seq_len(n_components)
    fit <- stats::lm.fit(design, eig$vectors[, retained, drop = FALSE])
    estimable <- seq_len(fit$rank)
    assignment <- attr(design, "assign")[fit$qr$pivot[estimable]]
    term_effects <- estimable[assignment != 0L]
    term_ss <- rowsum(
        as.matrix(fit$effects)[term_effects, , drop = FALSE]^2,
        assignment[assignment != 0L],
        reorder = FALSE
    )
    sum_squares <- matrix(0, nrow = length(labels) + 1L, ncol = n_components)
    sum_squares[as.integer(rownames(term_ss)), ] <- term_ss
    sum_squares[nrow(sum_squares), ] <- colSums(as.matrix(fit$residuals)^2)
    totals <- colSums(sum_squares)
    if (any(totals <= .Machine$double.eps)) {
        stop(
            "Fixed-effects PVCA cannot partition a retained component with no sample variation."
        )
    }
    shares <- sweep(sum_squares, 2L, totals, "/")
    list(
        dat = as.vector(shares %*% (values[retained] / sum(values[retained]))),
        label = c(labels, "resid")
    )
}

.pb_pvca_random <- function(
    data_matrix,
    sample_annotation,
    factors_for_PVCA,
    pca_threshold
) {
    # pvcaBatchAssess() leaves options(warn = -1) behind.
    withr::local_options(warn = getOption("warn"))
    covrts.annodf <- AnnotatedDataFrame(data = sample_annotation)
    expr_set <- ExpressionSet(
        assayData = data_matrix,
        phenoData = covrts.annodf
    )
    tryCatch(
        pvcaBatchAssess(expr_set, factors_for_PVCA, threshold = pca_threshold),
        error = function(e) {
            msg <- conditionMessage(e)
            if (
                !grepl("minDataPointsPerStratum", msg, fixed = TRUE) &&
                    !grepl(
                        "too small for reliable estimation",
                        msg,
                        fixed = TRUE
                    )
            ) {
                stop(e)
            }
            # Pad rows for tiny matrices to satisfy vsn2's
            # minimum data requirement.
            pad_target <- max(nrow(data_matrix) * 2L, 50L)
            for (i in seq_len(3L)) {
                idx <- rep(seq_len(nrow(data_matrix)), length.out = pad_target)
                padded_matrix <- data_matrix[idx, , drop = FALSE]
                if (!is.null(rownames(padded_matrix))) {
                    rownames(padded_matrix) <-
                        make.unique(rownames(padded_matrix))
                }
                expr_set_pad <- ExpressionSet(
                    assayData = padded_matrix,
                    phenoData = covrts.annodf
                )
                res <- tryCatch(
                    pvcaBatchAssess(
                        expr_set_pad,
                        factors_for_PVCA,
                        threshold = pca_threshold
                    ),
                    error = function(err) err
                )
                if (!inherits(res, "error")) {
                    return(res)
                }
                msg <- conditionMessage(res)
                if (
                    !grepl("minDataPointsPerStratum", msg, fixed = TRUE) &&
                        !grepl(
                            "too small for reliable estimation",
                            msg,
                            fixed = TRUE
                        )
                ) {
                    stop(res)
                }
                pad_target <- pad_target * 2L
            }
            stop(e)
        }
    )
}

#' Calculate the proportion of variance explained by each factor (PVCA)
#' @md
#'
#' @inheritParams proBatch
#' @param factors_for_PVCA vector of factors from \code{sample_annotation}, that
#'   are used in PVCA analysis. Columns with fewer than two observed non-missing
#'   levels are omitted.
#' @param model `"random"` (default) delegates to `pvca::pvcaBatchAssess()`,
#'   preserving its preprocessing and random main effects and all pairwise
#'   interactions. `"fixed"` fits categorical fixed effects to retained
#'   components, with additive main effects by default.
#' @param interactions For `model = "fixed"`, one logical value; `TRUE` adds
#'   all pairwise interactions after the main effects. Defaults to `FALSE`.
#'   This argument does not control the interactions of `pvca`;
#'   requesting `TRUE` with `model = "random"` is an error.
#' @param term_order For `model = "fixed"`, an optional permutation of the
#'   retained factor names specifying sequential (Type I) sums-of-squares
#'   order. `NULL` uses `factors_for_PVCA` order. In unbalanced or confounded
#'   designs, earlier terms receive shared variation; balanced crossed designs
#'   give order-independent proportions for the main effects. Pairwise terms,
#'   when requested, follow main effects in formula order. Not supported for the
#'   random-effects model.
#' @param pca_threshold minimum proportion (0-1) of the variance that the
#'   selected principal components explain together
#' @param variance_threshold minimum proportion (0-1) of the variance that a
#'   factor has to explain to be listed separately (the rest are pooled)
#' @param fill_the_missing numeric value that replaces missing values. If
#' \code{NULL}, features with missing values are excluded.
#' @param pbf_name Assay name(s) used when `data_matrix`
#'   is a `ProBatchFeatures`.
#' @param ... For `ProBatchFeatures` input, additional per-assay arguments
#'   forwarded to `calculate_PVCA.default()`. Unmatched arguments captured by
#'   the default method's own `...` are currently ignored.
#'
#' @details
#' The fixed-effects model uses the supplied measurement scale without
#' additional normalization: it centers each feature, decomposes the sample
#' correlation matrix, and retains leading components reaching `pca_threshold`
#' in `(0, 1]`, with at least three components when that many have positive
#' eigenvalues. All declared annotations are treated as categorical. Each
#' component's term and residual sums of squares are divided by their total and
#' averaged using the retained eigenvalues as weights, so the returned
#' proportions sum to one. Fully aliased terms explain no further variance in
#' the given order. Missing annotations in retained factors, nonfinite
#' measurements after missing-value handling, undefined sample correlations, or
#' retained components without sample variation cause an error. At least two
#' features and two samples are required. The fixed-effects and random-effects
#' models estimate different quantities; versions of `pvca` may also preprocess
#' input differently.
#'
#' @name calculate_PVCA
#' @return For matrix input, a data frame with the proportion of variance
#'   explained by each factor (column `weights`). For `ProBatchFeatures` input,
#'   one selected assay returns that data frame and multiple assays return a
#'   named list of data frames.
#' @export
#'
#' @examples
#' data(
#'     list = c("example_proteome_matrix", "example_sample_annotation"),
#'     package = "proBatch"
#' )
#' matrix_test <- na.omit(example_proteome_matrix)[1:50, ]
#' pvca_df <- calculate_PVCA(matrix_test, example_sample_annotation,
#'     factors_for_PVCA = c(
#'         "MS_batch", "digestion_batch", "Diet", "Sex", "Strain"
#'     ),
#'     pca_threshold = .6, variance_threshold = .01, fill_the_missing = -1
#' )
#' fixed_pvca <- calculate_PVCA(matrix_test, example_sample_annotation,
#'     factors_for_PVCA = c("MS_batch", "Diet"), model = "fixed",
#'     term_order = c("MS_batch", "Diet"), variance_threshold = 0
#' )
calculate_PVCA.default <- function(
    data_matrix,
    sample_annotation,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    factors_for_PVCA = c(
        "MS_batch",
        "digestion_batch",
        "Diet",
        "Sex",
        "Strain"
    ),
    pca_threshold = .6,
    variance_threshold = .01,
    fill_the_missing = -1,
    model = c("random", "fixed"),
    interactions = FALSE,
    term_order = NULL,
    ...
) {
    model <- match.arg(model)
    if (
        !is.logical(interactions) ||
            length(interactions) != 1L ||
            is.na(interactions)
    ) {
        stop("interactions must be one non-missing logical value.")
    }
    if (model == "random" && (interactions || !is.null(term_order))) {
        stop("interactions and term_order configure only model = 'fixed'.")
    }
    alignment <- .pb_align_matrix_and_annotation(
        data_matrix = data_matrix,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        check_args = list(
            batch_col = NULL,
            order_col = NULL,
            facet_col = NULL
        )
    )
    data_matrix <- alignment$data_matrix
    sample_annotation <- alignment$sample_annotation

    # if factors_for_PVCA is NULL, add default columns
    if (is.null(factors_for_PVCA)) {
        factors_for_PVCA <- intersect(
            c("MS_batch", "digestion_batch", "Diet", "Sex", "Strain"),
            names(sample_annotation)
        )
    }

    sample_annotation <- sample_annotation %>%
        select(all_of(c(sample_id_col, factors_for_PVCA))) %>%
        mutate(across(where(is.POSIXct), as.numeric)) %>%
        as.data.frame() %>%
        remove_rownames() %>%
        column_to_rownames(var = sample_id_col)
    if (!is.null(factors_for_PVCA)) {
        factors_for_PVCA <- unique(factors_for_PVCA)
        factors_for_PVCA <-
            factors_for_PVCA[factors_for_PVCA %in% names(sample_annotation)]
        if (length(factors_for_PVCA)) {
            level_counts <- vapply(
                sample_annotation[factors_for_PVCA],
                function(x) {
                    length(unique(x[!is.na(x)]))
                },
                integer(1)
            )
            factors_for_PVCA <- factors_for_PVCA[level_counts > 1L]
        }
        if (!length(factors_for_PVCA)) {
            stop("No PVCA factors with more than one sampled level.")
        }
    }
    data_matrix <- check_feature_id_col_in_dm(
        feature_id_col = feature_id_col,
        data_matrix = data_matrix,
        issue_reported = TRUE
    )

    data_matrix <- .pb_handle_missing_wrapper(
        data_matrix = data_matrix,
        warning_message = "PVCA cannot operate with missing values in the matrix",
        fill_the_missing = fill_the_missing
    )

    # Both backends index samples positionally, so restrict the matrix to the
    # annotated samples that alignment kept, in annotation order.
    data_matrix <- data_matrix[, rownames(sample_annotation), drop = FALSE]

    pvcaAssess <- if (model == "fixed") {
        .pb_pvca_fixed(
            data_matrix,
            sample_annotation,
            factors_for_PVCA,
            pca_threshold,
            interactions,
            term_order
        )
    } else {
        .pb_pvca_random(
            data_matrix,
            sample_annotation,
            factors_for_PVCA,
            pca_threshold
        )
    }
    pvcaAssess_df <- data.frame(
        weights = as.vector(pvcaAssess$dat),
        label = pvcaAssess$label,
        stringsAsFactors = FALSE
    )

    label_of_small <- sprintf("Below %1.0f%%", 100 * variance_threshold)
    if (sum(pvcaAssess_df$weights < variance_threshold) > 1) {
        small_weights <- pvcaAssess_df$weights < variance_threshold
        pvca_res_small <- sum(pvcaAssess_df$weights[small_weights])
        pvca_res <- pvcaAssess_df[pvcaAssess_df$weights >= variance_threshold, ]
        pvca_res_add <- data.frame(
            weights = pvca_res_small,
            label = label_of_small
        )
        pvca_res <- rbind(pvca_res, pvca_res_add)
    } else {
        pvca_res <- pvcaAssess_df
    }
    return(pvca_res)
}

#' @rdname calculate_PVCA
#' @method calculate_PVCA ProBatchFeatures
#' @export
calculate_PVCA.ProBatchFeatures <- function(
    data_matrix,
    pbf_name = NULL,
    sample_annotation = NULL,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    ...
) {
    object <- data_matrix
    prep <- .pb_prepare_multi_assay(
        object = object,
        pbf_name = pbf_name,
        dots = list(...),
        plot_title = NULL,
        default_title_fun = function(x) x
    )
    assays <- prep$assays
    dots <- prep$dots
    split_arg <- prep$split_arg

    default_sample_annotation <- .pb_default_sample_annotation(
        object = object,
        sample_id_col = sample_id_col
    )
    sample_ann_list <- split_arg(sample_annotation)

    pvca_list <- vector("list", length(assays))
    names(pvca_list) <- assays

    for (i in seq_along(assays)) {
        assay_nm <- assays[[i]]
        data_matrix <- pb_assay_matrix(object, assay_nm)
        sample_ann <- sample_ann_list[[i]]
        if (is.null(sample_ann)) {
            sample_ann <- default_sample_annotation
        }

        call_args <- c(
            list(
                data_matrix = data_matrix,
                sample_annotation = sample_ann,
                feature_id_col = feature_id_col,
                sample_id_col = sample_id_col
            ),
            dots
        )

        pvca_list[[i]] <- do.call(calculate_PVCA.default, call_args)
    }

    if (length(pvca_list) == 1L) {
        return(pvca_list[[1L]])
    }

    pvca_list
}

#' @export
calculate_PVCA <- function(data_matrix, ...) UseMethod("calculate_PVCA")

#' Plot the proportion of variance explained by each factor (PVCA)
#' @md
#'
#' @inheritParams proBatch
#' @inheritParams calculate_PVCA
#' @param term_order For `model = "fixed"`, an optional permutation of retained
#'   factor names controlling sequential sums of squares. `NULL` uses
#'   `technical_factors` followed by `biological_factors`. See `calculate_PVCA()`.
#' @param technical_factors vector \code{sample_annotation} column names that
#' are technical factors
#' @param biological_factors vector \code{sample_annotation} column names, that
#'   are biologically meaningful factors
#' @param colors_for_bars four-item color vector, specifying colors for the
#'   following categories: c('residual', 'biological',
#'   'biol:techn', 'technical')
#' @param pca_threshold minimum proportion (0-1) of the variance that the
#'   selected principal components explain together
#' @param variance_threshold minimum proportion (0-1) of the variance that a
#'   factor has to explain to be listed separately (the rest are pooled)
#' @param fill_the_missing numeric value that replaces missing values. If
#' \code{NULL}, features with missing values are excluded.
#' @param data_matrix Input object: matrix-like data or a
#'   `ProBatchFeatures` object.
#' @param pbf_name Assay name(s) used when `data_matrix`
#'   is a `ProBatchFeatures`.
#' @param return_gridExtra Logical; for multiple assays, return an invisible
#'   list with `grob`, the arranged plot, and `plots`, the named per-assay
#'   results.
#' @param plot_ncol Number of columns when arranging multiple assay plots.
#' @param stacked_bar logical; when `TRUE` and multiple `pbf_name` values are
#'   provided, combines all assays in a single stacked bar chart (supported for
#'   `ProBatchFeatures` inputs only).
#' @param stacked_plot_title optional character vector
#'   that annotates the stacked PVCA plot when `stacked_bar = TRUE`; elements
#'   are joined with newlines.
#' @param sort_stacked optional factor name used to order stacked bars when
#'   `stacked_bar = TRUE`; assays are ordered by the proportion of variance that
#'   this factor explains, in descending order.
#' @param category_order optional character vector specifying the category order
#'   in a stacked PVCA plot.
#' @param path_to_save_results optional directory where aggregated PVCA results
#'   are written as CSV.
#' @param ... For `ProBatchFeatures`, arguments forwarded to each assay's
#'   default method. The default method accepts `add_values = TRUE` to annotate
#'   bars with rounded proportions; other unmatched arguments are ignored.
#' @param base_size base size of the text in the plot
#'
#' @name plot_PVCA
#' @return For matrix/data-frame input or one selected assay, a `ggplot` object.
#'   For multiple `ProBatchFeatures` assays, `stacked_bar = TRUE` returns one
#'   stacked `ggplot`; otherwise an arranged plot is returned invisibly. With
#'   `return_gridExtra = TRUE`, an invisible list containing `grob` and the
#'   named per-assay `plots` is returned.
#' @export
#'
#' @examples
#' data(
#'     list = c("example_proteome_matrix", "example_sample_annotation"),
#'     package = "proBatch"
#' )
#' matrix_test <- na.omit(example_proteome_matrix)[1:50, ]
#'
#' pvca_file <- tempfile("pvca", fileext = ".png")
#' pvca_plot <- plot_PVCA(
#'     matrix_test,
#'     example_sample_annotation,
#'     technical_factors = c("MS_batch", "digestion_batch"),
#'     biological_factors = c("Diet", "Sex", "Strain"),
#'     filename = pvca_file, # save to file, can be NULL
#'     width = 12, height = 8, units = "cm"
#' )
#' unlink(pvca_file)
#'
#' @seealso \code{\link{sample_annotation_to_colors}},
#' \code{\link[ggplot2]{ggplot}}
plot_PVCA.default <- function(
    data_matrix,
    sample_annotation,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    technical_factors = c("MS_batch", "instrument"),
    biological_factors = c("cell_line", "drug_dose"),
    fill_the_missing = -1,
    pca_threshold = .6,
    variance_threshold = .01,
    colors_for_bars = NULL,
    filename = NULL,
    width = NA,
    height = NA,
    units = c("cm", "in", "mm"),
    plot_title = NULL,
    theme = "classic",
    base_size = 15,
    path_to_save_results = NULL,
    model = c("random", "fixed"),
    interactions = FALSE,
    term_order = NULL,
    ...
) {
    dots <- list(...)
    add_values <- FALSE
    if ("add_values" %in% names(dots)) {
        add_values <- isTRUE(dots$add_values)
        dots$add_values <- NULL
    }

    pvca_res <- prepare_PVCA_df(
        data_matrix = data_matrix,
        sample_annotation = sample_annotation,
        feature_id_col = feature_id_col,
        sample_id_col = sample_id_col,
        technical_factors = technical_factors,
        biological_factors = biological_factors,
        fill_the_missing = fill_the_missing,
        pca_threshold = pca_threshold,
        variance_threshold = variance_threshold,
        path_to_save_results = path_to_save_results,
        model = match.arg(model),
        interactions = interactions,
        term_order = term_order
    )

    plot_args <- list(
        data_matrix = pvca_res,
        colors_for_bars = colors_for_bars,
        filename = filename,
        width = width,
        height = height,
        units = units,
        plot_title = plot_title,
        theme = theme,
        base_size = base_size,
        add_values = add_values
    )

    gg <- do.call(plot_PVCA.df, plot_args)
    if (!is.null(gg$data) && "category" %in% names(gg$data)) {
        gg$data$category <- as.character(gg$data$category)
    }
    return(gg)
}

#' @rdname plot_PVCA
#' @method plot_PVCA ProBatchFeatures
#' @export
plot_PVCA.ProBatchFeatures <- function(
    data_matrix,
    pbf_name = NULL,
    sample_annotation = NULL,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    plot_title = NULL,
    return_gridExtra = FALSE,
    plot_ncol = NULL,
    stacked_bar = FALSE,
    stacked_plot_title = "Plot of weighted average proportion variance vs effects in PVCA",
    sort_stacked = NULL,
    category_order = NULL,
    path_to_save_results = NULL,
    ...
) {
    object <- data_matrix
    prep <- .pb_prepare_multi_assay(
        object = object,
        pbf_name = pbf_name,
        dots = list(...),
        plot_title = plot_title,
        default_title_fun = function(x) x
    )
    assays <- prep$assays
    dots <- prep$dots
    filename_list <- prep$filename_list
    split_arg <- prep$split_arg
    titles <- prep$titles
    shared_title <- prep$shared_title

    if (is.null(sample_annotation)) {
        sample_annotation <- .pb_default_sample_annotation(
            object = object,
            sample_id_col = sample_id_col,
            drop_rownames = TRUE
        )
    }
    sample_ann_list <- split_arg(sample_annotation)
    default_sample_annotation <- .pb_default_sample_annotation(
        object = object,
        sample_id_col = sample_id_col,
        drop_rownames = TRUE
    )

    stacked_requested <- isTRUE(stacked_bar)
    use_stacked <- stacked_requested && length(assays) >= 2L

    if (use_stacked) {
        prepare_dots <- dots
        drop_args <- c(
            "colors_for_bars",
            "filename",
            "width",
            "height",
            "units",
            "plot_title",
            "theme",
            "base_size",
            "add_values",
            "stacked_bar",
            "sort_stacked",
            "return_gridExtra",
            "plot_ncol",
            "path_to_save_results"
        )
        for (nm in drop_args) {
            prepare_dots[[nm]] <- NULL
        }

        pvca_df_list <- vector("list", length(assays))
        names(pvca_df_list) <- assays

        for (i in seq_along(assays)) {
            assay_nm <- assays[[i]]
            data_matrix <- pb_assay_matrix(object, assay_nm)
            sample_ann <- sample_ann_list[[i]]
            if (is.null(sample_ann)) {
                sample_ann <- default_sample_annotation
            }
            sample_ann <- as.data.frame(sample_ann, stringsAsFactors = FALSE)

            path_to_save_results_assay <- NULL
            if (!is.null(path_to_save_results)) {
                path_to_save_results_assay <-
                    file.path(path_to_save_results, assay_nm)
            }

            call_args <- c(
                list(
                    data_matrix = data_matrix,
                    sample_annotation = sample_ann,
                    feature_id_col = feature_id_col,
                    sample_id_col = sample_id_col,
                    path_to_save_results = path_to_save_results_assay
                ),
                prepare_dots
            )

            pvca_df_list[[i]] <- do.call(prepare_PVCA_df.default, call_args)
        }

        stacked_filename <- NULL
        if (!is.null(filename_list)) {
            idx <- which(!vapply(filename_list, is.null, logical(1)))
            if (length(idx)) {
                stacked_filename <- filename_list[[idx[1]]]
            }
        }

        width_arg <- if ("width" %in% names(dots)) dots$width else NA
        height_arg <- if ("height" %in% names(dots)) dots$height else NA
        units_arg <-
            if ("units" %in% names(dots)) dots$units else c("cm", "in", "mm")
        theme_arg <- if ("theme" %in% names(dots)) dots$theme else "classic"
        base_size_arg <-
            if ("base_size" %in% names(dots)) dots$base_size else 15
        colors_arg <- dots$colors_for_bars

        stacked_title <- .pb_collapsed_plot_title(stacked_plot_title)
        if (is.null(stacked_title)) {
            stacked_title <- .pb_first_plot_title(plot_title)
            if (is.null(stacked_title)) {
                stacked_title <- shared_title
            }
        }

        gg <- .pb_plot_pvca_stacked_bar(
            pvca_df_list = pvca_df_list,
            assays = assays,
            colors_for_bars = colors_arg,
            plot_title = stacked_title,
            theme = theme_arg,
            base_size = base_size_arg,
            filename = stacked_filename,
            width = width_arg,
            height = height_arg,
            units = units_arg,
            sort_label = sort_stacked,
            category_order = category_order
        )
        return(gg)
    }

    plot_list <- vector("list", length(assays))
    names(plot_list) <- assays

    for (i in seq_along(assays)) {
        assay_nm <- assays[[i]]
        data_matrix <- pb_assay_matrix(object, assay_nm)
        sample_ann <- sample_ann_list[[i]]
        if (is.null(sample_ann)) {
            sample_ann <- default_sample_annotation
        }
        sample_ann <- as.data.frame(sample_ann, stringsAsFactors = FALSE)

        path_to_save_results_assay <- NULL
        if (!is.null(path_to_save_results)) {
            path_to_save_results_assay <-
                file.path(path_to_save_results, assay_nm)
        }

        call_args <- .pb_per_assay_dots(dots, filename_list, i)

        call_args <- c(
            list(
                data_matrix = data_matrix,
                sample_annotation = sample_ann,
                feature_id_col = feature_id_col,
                sample_id_col = sample_id_col,
                plot_title = titles[i],
                path_to_save_results = path_to_save_results_assay
            ),
            call_args
        )

        plot_list[[i]] <- do.call(plot_PVCA.default, call_args)
    }

    plot_list <- .pb_attach_shared_title(plot_list, shared_title)

    .pb_arrange_plot_list(
        plot_list,
        convert_fun = ggplotGrob,
        plot_ncol = plot_ncol,
        return_gridExtra = return_gridExtra
    )
}

#' @export
plot_PVCA <- function(data_matrix, ...) UseMethod("plot_PVCA")

#' prepare the proportions of variance explained (PVCA) for plotting
#' @md
#'
#' @inheritParams proBatch
#' @inheritParams calculate_PVCA
#' @param term_order For `model = "fixed"`, an optional permutation of retained
#'   factor names controlling sequential sums of squares. `NULL` uses
#'   `technical_factors` followed by `biological_factors`. See `calculate_PVCA()`.
#' @param technical_factors vector \code{sample_annotation} column names that
#' are technical factors
#' @param biological_factors vector \code{sample_annotation} column names, that
#'   are biologically meaningful factors
#' @param pca_threshold minimum proportion (0-1) of the variance that the
#'   selected principal components explain together
#' @param variance_threshold minimum proportion (0-1) of the variance that a
#'   factor has to explain to be listed separately (the rest are pooled)
#' @param fill_the_missing numeric value that replaces missing values. If
#' \code{NULL}, features with missing values are excluded.
#' @param pbf_name Assay name(s) used when `data_matrix`
#'   is a `ProBatchFeatures`.
#' @param path_to_save_results optional directory where aggregated PVCA results
#'   are written as `PVCA_results_aggregated.csv`.
#' @param ... Additional arguments forwarded between methods.
#'
#' @return For matrix input, a plotting-ready data frame containing the
#'   proportions of variance explained (column `weights`), labels, and factor
#'   categories. For `ProBatchFeatures` input, one selected assay returns that
#'   data frame and multiple assays return a named list of data frames.
#' @export
#'
#' @examples
#' data(
#'     list = c("example_proteome_matrix", "example_sample_annotation"),
#'     package = "proBatch"
#' )
#' matrix_test <- na.omit(example_proteome_matrix)[1:50, ]
#'
#' pvca_df_res <- prepare_PVCA_df(matrix_test, example_sample_annotation,
#'     technical_factors = c("MS_batch", "digestion_batch"),
#'     biological_factors = c("Diet", "Sex", "Strain"),
#'     pca_threshold = .6, variance_threshold = .01, fill_the_missing = -1
#' )
#' @name prepare_PVCA_df
prepare_PVCA_df.default <- function(
    data_matrix,
    sample_annotation,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    technical_factors = c(
        "MS_batch",
        "instrument"
    ),
    biological_factors = c(
        "cell_line",
        "drug_dose"
    ),
    fill_the_missing = -1,
    pca_threshold = .6,
    variance_threshold = .01,
    path_to_save_results = NULL,
    model = c("random", "fixed"),
    interactions = FALSE,
    term_order = NULL,
    ...
) {
    factors_for_PVCA <- c(technical_factors, biological_factors)

    pvca_res <- calculate_PVCA(
        data_matrix,
        sample_annotation,
        feature_id_col = feature_id_col,
        sample_id_col = sample_id_col,
        factors_for_PVCA = factors_for_PVCA,
        pca_threshold = pca_threshold,
        variance_threshold = variance_threshold,
        fill_the_missing = fill_the_missing,
        model = match.arg(model),
        interactions = interactions,
        term_order = term_order,
        ...
    )

    pvca_res <- pvca_res %>%
        mutate(label = as.character(label))

    tech_interactions <- expand.grid(technical_factors, technical_factors) %>%
        mutate(tech_interactions = paste(Var1, Var2, sep = ":")) %>%
        pull(tech_interactions)
    biol_interactions <- expand.grid(biological_factors, biological_factors) %>%
        mutate(biol_interactions = paste(Var1, Var2, sep = ":")) %>%
        pull(biol_interactions)

    label_of_small <- sprintf("Below %1.0f%%", 100 * variance_threshold)
    technical_factors <- c(technical_factors, tech_interactions)
    biological_factors <- c(biological_factors, biol_interactions)
    residual_labels <- c("Residuals", "Residual", "resid", "residual")
    if (!is.null(label_of_small)) {
        residual_labels <- c(residual_labels, label_of_small)
    }
    residual_labels <- unique(tolower(residual_labels))

    pvca_res <- pvca_res %>%
        mutate(
            category = case_when(
                label %in% technical_factors ~ "technical",
                label %in% biological_factors ~ "biological",
                tolower(label) %in% residual_labels ~ "residual",
                TRUE ~ "biol:techn"
            )
        )

    pvca_res <- pvca_res %>%
        arrange(desc(weights)) %>%
        arrange(label == label_of_small) %>%
        arrange(label == "resid")

    if (!is.null(path_to_save_results)) {
        if (!dir.exists(path_to_save_results)) {
            dir.create(path_to_save_results, recursive = TRUE)
        }
        pvca_res_file <- file.path(
            path_to_save_results,
            "PVCA_results_aggregated.csv"
        )
        utils::write.csv(pvca_res, pvca_res_file, row.names = FALSE)
    }

    return(pvca_res)
}

#' @rdname prepare_PVCA_df
#' @method prepare_PVCA_df ProBatchFeatures
#' @export
prepare_PVCA_df.ProBatchFeatures <- function(
    data_matrix,
    pbf_name = NULL,
    sample_annotation = NULL,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    ...
) {
    object <- data_matrix
    prep <- .pb_prepare_multi_assay(
        object = object,
        pbf_name = pbf_name,
        dots = list(...),
        plot_title = NULL,
        default_title_fun = function(x) x
    )
    assays <- prep$assays
    dots <- prep$dots
    split_arg <- prep$split_arg

    default_sample_annotation <- .pb_default_sample_annotation(
        object = object,
        sample_id_col = sample_id_col
    )
    sample_ann_list <- split_arg(sample_annotation)

    pvca_df_list <- vector("list", length(assays))
    names(pvca_df_list) <- assays

    for (i in seq_along(assays)) {
        assay_nm <- assays[[i]]
        data_matrix <- pb_assay_matrix(object, assay_nm)
        sample_ann <- sample_ann_list[[i]]
        if (is.null(sample_ann)) {
            sample_ann <- default_sample_annotation
        }
        sample_ann <- as.data.frame(sample_ann, stringsAsFactors = FALSE)

        call_args <- c(
            list(
                data_matrix = data_matrix,
                sample_annotation = sample_ann,
                feature_id_col = feature_id_col,
                sample_id_col = sample_id_col
            ),
            dots
        )

        pvca_df_list[[i]] <- do.call(prepare_PVCA_df.default, call_args)
    }

    if (length(pvca_df_list) == 1L) {
        return(pvca_df_list[[1L]])
    }

    pvca_df_list
}

#' @export
prepare_PVCA_df <- function(data_matrix, ...) UseMethod("prepare_PVCA_df")

.plot_PVCA_df_default <- function(
    df,
    colors_for_bars = NULL,
    filename = NULL,
    width = NA,
    height = NA,
    units = c("cm", "in", "mm"),
    plot_title = NULL,
    theme = "classic",
    base_size = 15,
    add_values = FALSE,
    ...
) {
    pvca_res <- df
    pvca_res <- pvca_res %>%
        mutate(label = as.character(label))
    label_levels <- unique(pvca_res$label)
    pvca_res <- pvca_res %>%
        mutate(label = factor(label, levels = label_levels))
    label_category_map <- pvca_res %>%
        distinct(label, category) %>%
        arrange(label)
    category_levels <- unique(label_category_map$category)
    if (!length(category_levels)) {
        category_levels <- unique(pvca_res$category)
    }
    pvca_res <- pvca_res %>%
        mutate(category = factor(category, levels = category_levels))
    max_weight <- max(pvca_res$weights, na.rm = TRUE)
    if (!is.finite(max_weight)) {
        max_weight <- 0
    }

    gg <- ggplot(pvca_res, aes(x = label, y = weights, fill = category)) +
        geom_bar(stat = "identity", color = "black") +
        ylab("Weighted average proportion variance")

    if (max_weight > 0) {
        gg <- gg +
            expand_limits(
                y = if (max_weight * 1.05 <= 1) max_weight * 1.05 else 1.05
            )
    }

    default_cat_names <- c("residual", "biological", "biol:techn", "technical")
    if (is.null(colors_for_bars)) {
        colors_for_bars <- c("grey", wes_palettes$Rushmore[3:5])
        names(colors_for_bars) <- default_cat_names
    } else if (length(colors_for_bars) != 4) {
        color_names <- paste(default_cat_names, collapse = " ")
        warning(sprintf("four colors for: %s were expected", color_names))
    } else {
        color_names <- names(colors_for_bars)
        if (is.null(color_names) || any(!nzchar(color_names))) {
            names(colors_for_bars) <- default_cat_names
        }
    }
    color_breaks <- levels(pvca_res$category)
    gg <- gg +
        scale_fill_manual(
            values = colors_for_bars,
            breaks = color_breaks,
            limits = color_breaks
        )

    if (!is.null(plot_title)) {
        gg <- gg + ggtitle(plot_title)
    }

    # Change the theme
    if (!is.null(theme) && theme == "classic") {
        gg <- gg + theme_classic(base_size = base_size)
    } else {
        message(
            "plotting with default ggplot theme, only theme = 'classic'
            implemented"
        )
    }

    gg <- gg +
        theme(
            axis.title.x = element_blank(),
            axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5),
            plot.title = element_text(size = round(base_size * 1.2, 0))
        ) +
        xlab(NULL) +
        guides(
            fill = guide_legend(override.aes = list(color = NA), title = NULL)
        )

    if (isTRUE(add_values)) {
        gg <- gg +
            geom_text(
                aes(label = sprintf("%.2f", weights)),
                vjust = -0.3,
                size = base_size / 3
            )
    }

    save_ggplot(filename, units, width, height, gg)

    return(gg)
}

.plot_PVCA_df_ProBatchFeatures <- function(
    data_matrix,
    pbf_name = NULL,
    sample_annotation = NULL,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    colors_for_bars = NULL,
    filename = NULL,
    width = NA,
    height = NA,
    units = c("cm", "in", "mm"),
    plot_title = NULL,
    theme = "classic",
    base_size = 20,
    return_gridExtra = FALSE,
    plot_ncol = NULL,
    stacked_bar = FALSE,
    stacked_plot_title = "Plot of weighted average proportion variance vs effects in PVCA",
    sort_stacked = NULL,
    category_order = NULL,
    ...
) {
    object <- data_matrix
    dots <- list(...)
    if (!"filename" %in% names(dots)) {
        dots <- c(list(filename = filename), dots)
    }

    prep <- .pb_prepare_multi_assay(
        object = object,
        pbf_name = pbf_name,
        dots = dots,
        plot_title = plot_title,
        default_title_fun = function(x) x
    )
    assays <- prep$assays
    prepare_dots <- prep$dots
    filename_list <- prep$filename_list
    split_arg <- prep$split_arg
    titles <- prep$titles
    shared_title <- prep$shared_title
    add_values_arg <- NULL
    if ("add_values" %in% names(prepare_dots)) {
        add_values_arg <- prepare_dots$add_values
        prepare_dots$add_values <- NULL
    }
    add_values_list <- split_arg(add_values_arg)

    default_sample_annotation <- .pb_default_sample_annotation(
        object = object,
        sample_id_col = sample_id_col,
        drop_rownames = TRUE
    )

    if (is.null(sample_annotation)) {
        sample_annotation <- default_sample_annotation
    }
    sample_ann_list <- split_arg(sample_annotation)

    if (is.list(colors_for_bars) && !is.data.frame(colors_for_bars)) {
        colors_for_bars_list <- split_arg(colors_for_bars)
    } else {
        colors_for_bars_list <- rep(list(colors_for_bars), length(assays))
    }

    pvca_res_list <- vector("list", length(assays))
    names(pvca_res_list) <- assays

    for (i in seq_along(assays)) {
        assay_nm <- assays[[i]]
        data_matrix <- pb_assay_matrix(object, assay_nm)
        sample_ann <- sample_ann_list[[i]]
        if (is.null(sample_ann)) {
            sample_ann <- default_sample_annotation
        }
        sample_ann <- as.data.frame(sample_ann, stringsAsFactors = FALSE)

        prepare_args <- c(
            list(
                data_matrix = data_matrix,
                sample_annotation = sample_ann,
                feature_id_col = feature_id_col,
                sample_id_col = sample_id_col
            ),
            prepare_dots
        )
        pvca_res <- do.call(prepare_PVCA_df.default, prepare_args)
        pvca_res_list[[i]] <- pvca_res
    }

    stacked_requested <- isTRUE(stacked_bar)
    use_stacked <- stacked_requested && length(assays) >= 2L
    if (use_stacked) {
        stacked_filename <- filename
        if (!is.null(filename_list)) {
            idx <- which(!vapply(filename_list, is.null, logical(1)))
            if (length(idx)) {
                stacked_filename <- filename_list[[idx[1]]]
            }
        }
        stacked_title <- .pb_collapsed_plot_title(stacked_plot_title)
        if (is.null(stacked_title)) {
            stacked_title <- .pb_first_plot_title(plot_title)
            if (is.null(stacked_title)) {
                stacked_title <- shared_title
            }
        }
        stacked_colors <- NULL
        color_idx <- which(!vapply(colors_for_bars_list, is.null, logical(1)))
        if (length(color_idx)) {
            stacked_colors <- colors_for_bars_list[[color_idx[1]]]
        }

        gg <- .pb_plot_pvca_stacked_bar(
            pvca_df_list = pvca_res_list,
            assays = assays,
            colors_for_bars = stacked_colors,
            plot_title = stacked_title,
            theme = theme,
            base_size = base_size,
            filename = stacked_filename,
            width = width,
            height = height,
            units = units,
            sort_label = sort_stacked,
            category_order = category_order
        )
        return(gg)
    }

    plot_list <- vector("list", length(assays))
    names(plot_list) <- assays

    for (i in seq_along(assays)) {
        pvca_res <- pvca_res_list[[i]]
        fn <- filename
        if (!is.null(filename_list)) {
            fn <- filename_list[[i]]
        }

        plot_args <- list(
            df = pvca_res,
            colors_for_bars = colors_for_bars_list[[i]],
            filename = fn,
            width = width,
            height = height,
            units = units,
            plot_title = titles[i],
            theme = theme,
            base_size = base_size
        )
        add_values_val <- add_values_list[[i]]
        if (!is.null(add_values_val)) {
            plot_args$add_values <- isTRUE(add_values_val)
        }

        plot_list[[i]] <- do.call(.plot_PVCA_df_default, plot_args)
    }

    plot_list <- .pb_attach_shared_title(plot_list, shared_title)

    .pb_arrange_plot_list(
        plot_list,
        convert_fun = ggplotGrob,
        plot_ncol = plot_ncol,
        return_gridExtra = return_gridExtra
    )
}

#' plot PVCA, when the analysis is completed
#' @md
#'
#' @param data_matrix Data frame of PVCA results, typically the output of
#'   `prepare_PVCA_df()`, or a `ProBatchFeatures` object.
#' @param sample_annotation data frame with:
#' \enumerate{ \item \code{sample_id_col} (this can be repeated as row names)
#'   \item biological factors
#'   \item technical factors (batches etc) }.
#'   See \code{help("example_sample_annotation")}
#' @param feature_id_col name of the column with feature/gene/peptide/protein
#'   ID used in the long format representation \code{df_long}. In the wide
#'   formatted representation \code{data_matrix} this
#'   corresponds to the row names.
#' @param sample_id_col name of the column in \code{sample_annotation} table,
#'   where the filenames (colnames of the \code{data_matrix}) are found.
#' @param colors_for_bars four-item color vector, specifying colors for the
#'   following categories: c('residual', 'biological',
#'   'biol:techn', 'technical')
#' @param filename path where the results are saved.
#'   If null the object is returned to the active window; otherwise, the object
#'   is save into the file. Currently only pdf and png format is supported
#' @param width option  determining the output image width
#' @param height option  determining the output image height
#' @param units units: 'cm', 'in' or 'mm'
#' @param plot_title title of the plot (e.g., processing step + feature
#'   level (fragments, peptides, proteins) + purpose (meanplot/corrplot etc))
#' @param theme ggplot theme, by default \code{classic}.
#'   Can be easily overridden
#' @param base_size base size of the text in the plot
#' @param pbf_name Assay name(s) used when `data_matrix`
#'   is a `ProBatchFeatures`.
#' @param return_gridExtra Logical; for multiple assays, return an invisible
#'   list with `grob`, the arranged plot, and `plots`, the named per-assay
#'   results.
#' @param plot_ncol Number of columns when arranging multiple assay plots.
#' @param ... Additional arguments. For a `ProBatchFeatures` input,
#'   `stacked_bar`, `stacked_plot_title`, `sort_stacked`, and `category_order`
#'   control multi-assay presentation; remaining computation arguments,
#'   including `path_to_save_results`, are forwarded to `prepare_PVCA_df()`.
#'   For all inputs, `add_values = TRUE` annotates bars with rounded
#'   proportions.
#'
#' @return For data-frame input or one selected assay, a `ggplot` object. For
#'   multiple `ProBatchFeatures` assays, `stacked_bar = TRUE` returns one
#'   stacked `ggplot`; otherwise an arranged plot is returned invisibly. With
#'   `return_gridExtra = TRUE`, an invisible list containing `grob` and the
#'   named per-assay `plots` is returned.
#' @details `plot_PVCA.df()` can be called directly with a prepared PVCA data
#'   frame. It is also registered for the older `"df"` S3 class, so that
#'   existing scripts still run.
#' @method plot_PVCA df
#' @export
#' @rawNamespace export(plot_PVCA.df)
#'
#' @examples
#' data(
#'     list = c("example_proteome_matrix", "example_sample_annotation"),
#'     package = "proBatch"
#' )
#' matrix_test <- na.omit(example_proteome_matrix)[1:50, ]
#' pvca_df_res <- prepare_PVCA_df(matrix_test, example_sample_annotation,
#'     technical_factors = c("MS_batch", "digestion_batch"),
#'     biological_factors = c("Diet", "Sex", "Strain"),
#'     pca_threshold = .6, variance_threshold = .01, fill_the_missing = -1
#' )
#' colors_for_bars <- c("grey", "green", "blue", "red")
#' names(colors_for_bars) <- c(
#'     "residual", "biological", "biol:techn", "technical"
#' )
#'
#' pvca_plot <- plot_PVCA.df(
#'     pvca_df_res,
#'     colors_for_bars = colors_for_bars
#' )
#' @name plot_PVCA.df
plot_PVCA.df <- function(
    data_matrix,
    pbf_name = NULL,
    sample_annotation = NULL,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    colors_for_bars = NULL,
    filename = NULL,
    width = NA,
    height = NA,
    units = c("cm", "in", "mm"),
    plot_title = NULL,
    theme = "classic",
    base_size = 15,
    return_gridExtra = FALSE,
    plot_ncol = NULL,
    ...
) {
    if (is(data_matrix, "ProBatchFeatures")) {
        if (missing(base_size)) {
            base_size <- 20
        }
        return(.plot_PVCA_df_ProBatchFeatures(
            data_matrix = data_matrix,
            pbf_name = pbf_name,
            sample_annotation = sample_annotation,
            feature_id_col = feature_id_col,
            sample_id_col = sample_id_col,
            colors_for_bars = colors_for_bars,
            filename = filename,
            width = width,
            height = height,
            units = units,
            plot_title = plot_title,
            theme = theme,
            base_size = base_size,
            return_gridExtra = return_gridExtra,
            plot_ncol = plot_ncol,
            ...
        ))
    }
    .plot_PVCA_df_default(
        df = data_matrix,
        colors_for_bars = colors_for_bars,
        filename = filename,
        width = width,
        height = height,
        units = units,
        plot_title = plot_title,
        theme = theme,
        base_size = base_size,
        ...
    )
}

.pb_plot_pvca_stacked_bar <- function(
    pvca_df_list,
    assays,
    colors_for_bars = NULL,
    plot_title = NULL,
    theme = "classic",
    base_size = 15,
    filename = NULL,
    width = NA,
    height = NA,
    units = c("cm", "in", "mm"),
    sort_label = NULL,
    category_order = c("biological", "biol:techn", "residual", "technical")
) {
    if (!length(pvca_df_list)) {
        return(invisible(NULL))
    }

    combined_list <- list()
    label_levels <- character()

    for (i in seq_along(pvca_df_list)) {
        df <- pvca_df_list[[i]]
        if (is.null(df) || !nrow(df)) {
            next
        }
        assay_nm <- if (
            !is.null(names(pvca_df_list)) && nzchar(names(pvca_df_list)[i])
        ) {
            names(pvca_df_list)[i]
        } else if (length(assays) >= i) {
            assays[[i]]
        } else {
            paste0("assay_", i)
        }
        df <- df %>%
            mutate(label = as.character(label), assay = assay_nm)

        levs <- levels(df$label)
        if (is.null(levs)) {
            levs <- unique(df$label)
        }
        label_levels <- c(label_levels, levs)
        combined_list[[length(combined_list) + 1L]] <- df
    }

    stacked_df <- bind_rows(combined_list)
    if (!nrow(stacked_df)) {
        return(invisible(NULL))
    }

    if (length(label_levels)) {
        label_levels <- unique(label_levels)
        label_levels <- c(
            label_levels,
            setdiff(unique(stacked_df$label), label_levels)
        )
    } else {
        label_levels <- unique(stacked_df$label)
    }

    stacked_df <- stacked_df %>%
        mutate(label = factor(label, levels = label_levels))

    if (is.null(category_order)) {
        category_order <- unique(stacked_df$category)
        if ("residual" %in% category_order) {
            non_res <- setdiff(category_order, "residual")
            # if there are at least two non-residual
            # categories, perform the rotation,
            # otherwise just put 'residual' at the end
            # (handles length 0 or 1 safely)
            if (length(non_res) >= 2) {
                category_order <- c(non_res[-1], "residual", non_res[1])
            } else {
                category_order <- c(non_res, "residual")
            }
        }
    } else {
        category_order <-
            category_order[category_order %in% unique(stacked_df$category)]
        # if none of the supplied categories match, fall
        # back to observed categories
        if (!length(category_order)) {
            category_order <- unique(stacked_df$category)
            if ("residual" %in% category_order) {
                category_order <- c(
                    setdiff(category_order, "residual"),
                    "residual"
                )
            }
        }
    }
    stacked_df <- stacked_df %>%
        mutate(category = factor(category, levels = rev(category_order)))

    present_assays <- unique(stacked_df$assay)
    assay_levels <- assays[assays %in% present_assays]
    assay_levels <- unique(
        c(assay_levels, setdiff(present_assays, assay_levels))
    )

    if (!is.null(sort_label)) {
        sort_label_chr <- as.character(sort_label)[1]
        sort_weights <- stacked_df %>%
            filter(label == sort_label_chr) %>%
            group_by(assay) %>%
            summarise(weight = sum(weights, na.rm = TRUE), .groups = "drop") %>%
            arrange(desc(weight))
        if (nrow(sort_weights)) {
            assay_levels <- c(
                sort_weights$assay,
                setdiff(assay_levels, sort_weights$assay)
            )
        }
    }

    display_levels <- rev(assay_levels)
    stacked_df <- stacked_df %>%
        mutate(assay = factor(assay, levels = display_levels))

    colors_vec <- colors_for_bars
    if (is.list(colors_vec) && !is.data.frame(colors_vec)) {
        colors_vec <- colors_vec[[1]]
    }
    if (is.null(colors_vec)) {
        colors_vec <- c("grey", wes_palettes$Rushmore[3:5])
        names(colors_vec) <- c(
            "residual",
            "biological",
            "biol:techn",
            "technical"
        )
    } else if (length(colors_vec) != 4) {
        color_names <- paste(
            c(
                "residual",
                "biological",
                "biol:techn",
                "technical"
            ),
            collapse = " "
        )
        warning(sprintf("four colors for: %s were expected", color_names))
    }

    totals <- stacked_df %>%
        group_by(assay) %>%
        summarise(total = sum(weights, na.rm = TRUE), .groups = "drop")
    max_weight <- max(totals$total, na.rm = TRUE)
    if (!is.finite(max_weight)) {
        max_weight <- 0
    }

    gg <- ggplot(stacked_df, aes(x = weights, y = assay, fill = category)) +
        geom_col(color = "black") +
        xlab("Weighted average proportion variance") +
        ylab(NULL)

    if (max_weight > 0) {
        gg <- gg +
            expand_limits(
                x = if (max_weight * 1.05 <= 1) max_weight * 1.05 else 1.05
            )
    }

    gg <- gg +
        scale_fill_manual(
            values = colors_vec,
            breaks = category_order,
            limits = category_order
        )

    if (!is.null(plot_title)) {
        gg <- gg + ggtitle(plot_title)
    }

    if (!is.null(theme) && theme == "classic") {
        gg <- gg + theme_classic(base_size = base_size)
    } else {
        message(
            "plotting with default ggplot theme, only theme = 'classic'
            implemented"
        )
    }

    gg <- gg +
        theme(
            axis.title.y = element_blank(),
            axis.text.y = element_text(hjust = 1),
            plot.title = element_text(size = round(base_size * 1.2, 0))
        ) +
        guides(
            fill = guide_legend(override.aes = list(color = NA), title = NULL)
        )

    save_ggplot(filename, units, width, height, gg)

    gg
}

#' Plot stacked PVCA results from saved CSV files
#'
#' When PVCA analysis has been run previously and the aggregated results were
#' written to disk (one `PVCA_results_aggregated.csv` per assay), this helper
#' rebuilds the stacked bar summary without rerunning the analysis.
#'
#' @param pvca_dir Directory that contains per-assay
#'   `PVCA_results_aggregated.csv` files (the function searches recursively).
#' @param sort_stacked Optional factor label used to order the rows of the
#'   stacked plot (matching `sort_stacked` in [plot_PVCA.ProBatchFeatures]).
#' @param colors_for_bars Character vector of four colors (residual, biological,
#'   biol:techn, technical) passed to the stacked bar helper.
#' @param plot_title Fallback plot title used when
#'   `stacked_plot_title = NULL`.
#' @param stacked_plot_title Optional character vector used as the stacked plot
#'   title; elements are joined with newline characters. Its non-`NULL` default
#'   takes precedence over `plot_title`.
#' @param theme Plot theme; only `"classic"` is currently implemented.
#' @param base_size Base font size passed to `theme_classic()`.
#' @param filename Optional path to save the stacked plot.
#' @param width Plot width forwarded to [ggplot2::ggsave()].
#' @param height Plot height forwarded to [ggplot2::ggsave()].
#' @param units Plot units forwarded to [ggplot2::ggsave()].
#' @param category_order Optional character vector specifying the order of
#'   categories in the stacked plot.
#'
#' @return A `ggplot` object showing the stacked proportions of variance
#'   explained.
#'
#' @examples
#' pvca_dir <- tempfile("saved_pvca_")
#' pvca_plot <- tryCatch({
#'     assay_dir <- file.path(pvca_dir, "assay_1")
#'     dir.create(assay_dir, recursive = TRUE)
#'     saved_pvca <- data.frame(
#'         label = c("Diet", "resid"),
#'         weights = c(0.7, 0.3),
#'         category = c("biological", "residual")
#'     )
#'     utils::write.csv(
#'         saved_pvca,
#'         file.path(assay_dir, "PVCA_results_aggregated.csv"),
#'         row.names = FALSE
#'     )
#'     plot_PVCA_stacked_from_saved(pvca_dir)
#' }, finally = {
#'     unlink(pvca_dir, recursive = TRUE)
#' })
#' @export
#' @md
plot_PVCA_stacked_from_saved <- function(
    pvca_dir,
    sort_stacked = NULL,
    colors_for_bars = NULL,
    plot_title = NULL,
    stacked_plot_title = "Plot of weighted average proportion variance vs effects in PVCA",
    theme = "classic",
    base_size = 15,
    filename = NULL,
    width = NA,
    height = NA,
    units = c("cm", "in", "mm"),
    category_order = NULL
) {
    if (missing(pvca_dir) || is.null(pvca_dir) || !nzchar(pvca_dir)) {
        stop("`pvca_dir` must point to a directory with saved PVCA results.")
    }
    if (!dir.exists(pvca_dir)) {
        stop(sprintf("PVCA directory '%s' does not exist.", pvca_dir))
    }

    csv_paths <- dir(
        path = pvca_dir,
        pattern = "^PVCA_results_aggregated\\.csv$",
        recursive = TRUE,
        full.names = TRUE
    )
    if (!length(csv_paths)) {
        stop(
            sprintf(
                "No PVCA_results_aggregated.csv files found under '%s'.",
                pvca_dir
            )
        )
    }

    pvca_dfs <- lapply(csv_paths, function(path) {
        utils::read.csv(path, stringsAsFactors = FALSE)
    })
    has_rows <- vapply(
        pvca_dfs,
        function(df) {
            is.data.frame(df) && nrow(df) > 0
        },
        logical(1)
    )
    if (!any(has_rows)) {
        stop("Found PVCA files, but none contain any rows of data.")
    }

    csv_paths <- csv_paths[has_rows]
    pvca_dfs <- pvca_dfs[has_rows]
    assay_names <- basename(dirname(csv_paths))
    assay_names <- make.unique(assay_names, sep = "_")
    names(pvca_dfs) <- assay_names

    stacked_title <- .pb_collapsed_plot_title(stacked_plot_title)
    if (is.null(stacked_title)) {
        stacked_title <- .pb_collapsed_plot_title(plot_title)
    }
    units <- match.arg(units)
    gg <- .pb_plot_pvca_stacked_bar(
        pvca_df_list = pvca_dfs,
        assays = assay_names,
        colors_for_bars = colors_for_bars,
        plot_title = stacked_title,
        theme = theme,
        base_size = base_size,
        filename = filename,
        width = width,
        height = height,
        units = units,
        sort_label = sort_stacked,
        category_order = category_order
    )

    gg
}

#' plot PCA plot
#' @md
#'
#' @inheritParams proBatch
#' @param data_matrix Numeric feature-by-sample matrix or a
#'   `ProBatchFeatures` object.
#' @param color_by Column name in \code{sample_annotation} to color by.
#'   Factor-like and numeric columns are supported.
#' @param PC_to_plot Integer vector of length 2 giving the PC
#'   indices for x and y axes.
#' @param x_nPC Optional integer PC index for the x axis.
#'   Use together with `y_nPC` to override `PC_to_plot`.
#' @param y_nPC Optional integer PC index for the y axis.
#'   Use together with `x_nPC` to override `PC_to_plot`.
#' @param fill_the_missing Missing-value handling shared by PCA, t-SNE, and
#'   UMAP. A finite numeric scalar replaces missing values and defaults to
#'   \code{-1}; \code{NULL} or \code{FALSE} removes features with missing
#'   values. The function warns in both cases.
#' @param base_size base size of the text in the plot
#' @param theme_name Plot theme name. Only \code{"classic"} is currently
#'   implemented; use \code{NULL} for the default ggplot theme.
#' @param shape_by Optional factor-like annotation column used for point
#'   shapes.
#' @param point_size Point size supplied to `ggplot2::geom_point()`.
#' @param point_alpha Alpha transparency for plotted points.
#' @param marginal_density Logical or a single column name. If `TRUE`, add
#'   marginal density plots grouped by `color_by`. If a column name is
#'   provided, densities are grouped by that column. For numeric-like grouping
#'   columns, one density of all samples is drawn.
#' @param pbf_name Assay name(s) used when `data_matrix` is a
#'   `ProBatchFeatures`.
#' @param return_gridExtra Logical; for multiple assays, return an invisible
#'   list containing the arranged `grob` and named ordered `plots`.
#' @param plot_ncol Number of columns when arranging multiple assay plots.
#' @param ... For `ProBatchFeatures` input, additional arguments forwarded to
#'   `plot_PCA.default()`. The default method rejects unused arguments.
#'
#' @return A `ggplot` PCA scatterplot colored by the column specified in
#'   `color_by`. Factor-like values, including numeric values matched by a
#'   named palette, use a discrete scale; other numeric values use a continuous
#'   gradient. When `marginal_density = TRUE`, returns a `ggplot` object if
#'   `ggplotify` or `cowplot` is available; otherwise returns a grid grob. For
#'   one selected `ProBatchFeatures` assay, returns that plot. For multiple
#'   assays, returns an invisible arranged plot; with
#'   `return_gridExtra = TRUE`, returns an invisible list containing the
#'   arranged `grob` and named ordered `plots`.
#' @name plot_PCA
#' @export
#'
#' @examples
#' data(
#'     list = c("example_proteome_matrix", "example_sample_annotation"),
#'     package = "proBatch"
#' )
#' matrix_test <- na.omit(example_proteome_matrix)[1:50, ]
#' pca_plot <- plot_PCA(matrix_test, example_sample_annotation,
#'     color_by = "MS_batch", plot_title = "PCA colored by MS batch"
#' )
#' pca_plot <- plot_PCA(matrix_test, example_sample_annotation,
#'     color_by = "DateTime", plot_title = "PCA colored by DateTime"
#' )
#' pca_plot <- plot_PCA(matrix_test, example_sample_annotation,
#'     color_by = "MS_batch", marginal_density = TRUE
#' )
#' pca_plot <- plot_PCA(matrix_test, example_sample_annotation,
#'     color_by = "MS_batch", marginal_density = "digestion_batch"
#' )
#'
#' color_list <- sample_annotation_to_colors(example_sample_annotation,
#'     factor_columns = c("MS_batch", "digestion_batch"),
#'     numeric_columns = c("DateTime", "order")
#' )
#' pca_plot <- plot_PCA(matrix_test, example_sample_annotation,
#'     color_by = "DateTime", color_scheme = color_list[["DateTime"]]
#' )
#'
#' pca_plot <- plot_PCA(matrix_test, example_sample_annotation,
#'     color_by = "MS_batch", x_nPC = 2, y_nPC = 3,
#'     plot_title = "PCA (PC2 vs PC3)"
#' )
#'
#' pca_file <- tempfile("pca_plot", fileext = ".png")
#' pca_plot <- plot_PCA(matrix_test, example_sample_annotation,
#'     color_by = "DateTime", plot_title = "PCA colored by DateTime",
#'     filename = pca_file, width = 14, height = 9, units = "cm"
#' )
#' unlink(pca_file)
#'
#' @seealso \code{\link[ggfortify]{autoplot.pca_common}},
#' \code{\link[ggplot2]{ggplot}}
plot_PCA.default <- function(
    data_matrix,
    sample_annotation,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    color_by = "MS_batch",
    shape_by = NULL,
    PC_to_plot = c(1, 2),
    fill_the_missing = -1,
    color_scheme = "brewer",
    filename = NULL,
    width = NA,
    height = NA,
    units = c("cm", "in", "mm"),
    plot_title = NULL,
    theme_name = "classic",
    base_size = 10,
    point_size = 3,
    point_alpha = 0.8,
    marginal_density = FALSE,
    x_nPC = NULL,
    y_nPC = NULL,
    ...
) {
    rlang::check_dots_empty()
    fill_the_missing <- .pb_validate_embedding_missing(fill_the_missing)
    prep <- .pb_prepare_embedding_inputs(
        data_matrix = data_matrix,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        feature_id_col = feature_id_col,
        color_by = color_by,
        fill_the_missing = fill_the_missing,
        warning_message = "PCA cannot operate with missing values in the matrix",
        allow_partial_annotation = FALSE,
        check_args = list(batch_col = color_by),
        drop_on_false = TRUE
    )
    data_matrix <- prep$data_matrix
    sample_annotation <- prep$sample_annotation
    sample_ids <- prep$sample_ids

    shape_info <- .pb_prepare_shape_column(shape_by, sample_annotation)
    shape_by <- shape_info$shape_by
    sample_annotation <- shape_info$sample_annotation

    # Color: if multiple columns requested, keep the first (same behavior)
    if (length(color_by) > 1) {
        warning("Coloring by the first column specified")
        color_by <- color_by[1]
    }
    if (!is.null(x_nPC) || !is.null(y_nPC)) {
        if (is.null(x_nPC) || is.null(y_nPC)) {
            stop("Both x_nPC and y_nPC must be supplied together.")
        }
        if (!missing(PC_to_plot)) {
            warning(
                "Both PC_to_plot and x_nPC/y_nPC supplied; using x_nPC/y_nPC."
            )
        }
        if (length(x_nPC) != 1L || length(y_nPC) != 1L) {
            stop("x_nPC and y_nPC must be length 1.")
        }
        PC_to_plot <- c(x_nPC, y_nPC)
    }
    if (
        !is.numeric(PC_to_plot) || length(PC_to_plot) != 2L || anyNA(PC_to_plot)
    ) {
        stop("PC_to_plot must be a numeric vector of length 2.")
    }
    if (any(PC_to_plot %% 1 != 0)) {
        stop("PC_to_plot must contain integer component numbers.")
    }
    PC_to_plot <- as.integer(PC_to_plot)

    # Compute PCA on samples (rows = samples); prcomp keeps rows order
    # NOTE: center/scale left at defaults to match previous behavior
    pr_comp_res <- prcomp(t(data_matrix))
    # variance explained per PC
    var_expl <- (pr_comp_res$sdev^2)
    var_expl <- var_expl / sum(var_expl)

    # Validate requested PCs
    if (any(PC_to_plot < 1L) || max(PC_to_plot) > ncol(pr_comp_res$x)) {
        stop(sprintf(
            "Requested PCs %s are out of range; available PCs = 1..%d",
            paste(PC_to_plot, collapse = ", "),
            ncol(pr_comp_res$x)
        ))
    }

    # Build embedding matrix [n_samples x 2] in the same sample order
    embedding_matrix <- as.matrix(pr_comp_res$x[, PC_to_plot, drop = FALSE])

    # Axis labels and title (consistent with helpers)
    axis_labels <- list(
        title = "PCA",
        x = sprintf(
            "PC%d (%.2f%%)",
            PC_to_plot[1],
            100 * var_expl[PC_to_plot[1]]
        ),
        y = sprintf(
            "PC%d (%.2f%%)",
            PC_to_plot[2],
            100 * var_expl[PC_to_plot[2]]
        )
    )

    gg <- .pb_create_embedding_ggplot(
        embedding_matrix = embedding_matrix,
        sample_ids = sample_ids,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        color_by = color_by,
        shape_by = shape_by,
        color_scheme = color_scheme,
        point_size = point_size,
        point_alpha = point_alpha,
        plot_title = plot_title,
        axis_labels = axis_labels,
        theme_name = theme_name,
        base_size = base_size
    )

    # Add the title
    if (!is.null(plot_title)) {
        gg <- gg +
            ggtitle(plot_title) +
            theme(plot.title = element_text(face = "bold", hjust = .5))
    }

    marginal_density_by <- NULL
    if (isTRUE(marginal_density)) {
        marginal_density_by <- color_by
    } else if (isFALSE(marginal_density)) {
        marginal_density_by <- NULL
    } else if (
        is.character(marginal_density) &&
            length(marginal_density) == 1L &&
            nzchar(marginal_density)
    ) {
        marginal_density_by <- marginal_density
    } else {
        stop("marginal_density must be TRUE, FALSE, or a single column name.")
    }

    if (!is.null(marginal_density_by)) {
        gg <- .pb_add_marginal_density(
            base_plot = gg,
            embedding_matrix = embedding_matrix,
            sample_annotation = sample_annotation,
            sample_ids = sample_ids,
            sample_id_col = sample_id_col,
            color_by = color_by,
            shape_by = shape_by,
            density_by = marginal_density_by,
            color_scheme = color_scheme,
            base_size = base_size,
            theme_name = theme_name
        )
    }
    if (!is.null(filename)) {
        message(sprintf("Saving PCA plot to %s", filename))
        save_ggplot(filename, units, width, height, gg)
    }

    return(gg)
}

#' @rdname plot_PCA
#' @method plot_PCA ProBatchFeatures
#' @export
plot_PCA.ProBatchFeatures <- function(
    data_matrix,
    pbf_name = NULL,
    sample_annotation = NULL,
    sample_id_col = "FullRunName",
    plot_title = NULL,
    return_gridExtra = FALSE,
    plot_ncol = NULL,
    ...
) {
    object <- data_matrix
    prep <- .pb_prepare_multi_assay(
        object = object,
        pbf_name = pbf_name,
        dots = list(...),
        plot_title = plot_title
    )
    assays <- prep$assays
    dots <- prep$dots
    filename_list <- prep$filename_list
    split_arg <- prep$split_arg
    titles <- prep$titles
    shared_title <- prep$shared_title

    default_sample_annotation <- .pb_default_sample_annotation(
        object = object,
        sample_id_col = sample_id_col
    )
    sample_ann_list <- split_arg(sample_annotation)

    plot_list <- vector("list", length(assays))
    names(plot_list) <- assays

    for (i in seq_along(assays)) {
        assay_nm <- assays[[i]]
        data_matrix <- pb_assay_matrix(object, assay_nm)
        sample_ann <- sample_ann_list[[i]]
        if (is.null(sample_ann)) {
            sample_ann <- default_sample_annotation
        }

        call_args <- .pb_per_assay_dots(dots, filename_list, i)
        call_args <- c(
            list(
                data_matrix = data_matrix,
                sample_annotation = sample_ann,
                sample_id_col = sample_id_col,
                plot_title = titles[i]
            ),
            call_args
        )

        plot_list[[i]] <- do.call(plot_PCA.default, call_args)
    }

    plot_list <- .pb_attach_shared_title(plot_list, shared_title)

    .pb_arrange_plot_list(
        plot_list,
        convert_fun = ggplotGrob,
        plot_ncol = plot_ncol,
        return_gridExtra = return_gridExtra
    )
}

#' @export
plot_PCA <- function(data_matrix, ...) UseMethod("plot_PCA")

#' Plot a t-SNE embedding of samples
#'
#' Compute t-SNE with samples as observations (matrix columns) and return a
#' static `ggplot` by default. Interactive Plotly rendering is optional.
#'
#' @inheritParams plot_PCA
#' @param tsne_dims Integer number of embedding dimensions, at least two. The
#'   first two dimensions are plotted.
#' @param perplexity Positive t-SNE perplexity. Values above
#'   `max(1, floor((n_samples - 1) / 3))` are reduced with a warning.
#' @param initial_dims Positive integer number of input dimensions retained by
#'   the initial PCA step of `Rtsne::Rtsne()`.
#' @param max_iter Positive integer number of t-SNE iterations.
#' @param random_seed Optional integer seed for reproducible t-SNE coordinates.
#'   A supplied seed is used only for the `Rtsne::Rtsne()` call and leaves the
#'   random-number state of your session unchanged. When `NULL`, that state is
#'   used.
#' @param use_plotlyrender Logical; return a `plotly` object instead of a
#'   `ggplot`.
#' @param plotly_param Named list of optional arguments such as `width` and
#'   `height` passed to `plotly::plot_ly()`.
#' @param assay_args `ProBatchFeatures` method only. A list with entries named
#'   by assay, each a named list that overrides shared default-method arguments
#'   for that assay.
#' @param return_subplots Logical; combine multiple interactive assay plots with
#'   `plotly::subplot()`.
#' @param subplot_ncol Optional positive integer number of subplot columns.
#' @param share_axes One logical value shared by both axes, or two logical
#'   values for the x and y axes.
#' @param ... Named arguments forwarded to `Rtsne::Rtsne()` by the
#'   default method. In the `ProBatchFeatures` method these are shared
#'   default-method arguments.
#'
#' @return For matrix input, a `ggplot` or, when requested, a `plotly` object.
#'   Plot data follow the sample order in the input matrix columns. For one
#'   selected `ProBatchFeatures` assay, the corresponding single plot. For
#'   multiple assays, an arranged static result, a named ordered list of
#'   interactive plots, or an explicitly requested Plotly subplot.
#' @details Each input assay must contain at least four samples.
#' @name plot_TSNE
#'
#' @examples
#' sample_ids <- paste0("sample_", seq_len(8))
#' feature_ids <- paste0("feature_", seq_len(12))
#' embedding_matrix <- matrix(
#'     seq_len(96) + sin(seq_len(96)),
#'     nrow = 12,
#'     dimnames = list(feature_ids, sample_ids)
#' )
#' embedding_annotation <- data.frame(
#'     FullRunName = sample_ids,
#'     MS_batch = rep(c("batch_1", "batch_2"), each = 4)
#' )
#' if (requireNamespace("Rtsne", quietly = TRUE)) {
#'     tsne_plot <- plot_TSNE(
#'         embedding_matrix,
#'         embedding_annotation,
#'         perplexity = 2,
#'         max_iter = 250,
#'         random_seed = 7
#'     )
#' }
#' @method plot_TSNE default
#' @export
#' @md
plot_TSNE.default <- function(
    data_matrix,
    sample_annotation,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    color_by = "MS_batch",
    shape_by = NULL,
    tsne_dims = 2,
    perplexity = 30,
    initial_dims = 50,
    max_iter = 1000,
    fill_the_missing = -1,
    color_scheme = "brewer",
    plot_title = NULL,
    point_size = 3,
    point_alpha = 0.85,
    random_seed = NULL,
    use_plotlyrender = FALSE,
    theme_name = "classic",
    base_size = 10,
    plotly_param = list(width = 800, height = 600),
    ...
) {
    if (!requireNamespace("Rtsne", quietly = TRUE)) {
        stop(
            "Package 'Rtsne' is required for plot_TSNE(); install it with ",
            "install.packages('Rtsne').",
            call. = FALSE
        )
    }

    data_matrix <- .pb_validate_embedding_matrix(data_matrix)
    sample_annotation <- .pb_validate_embedding_annotation(
        sample_annotation,
        sample_id_col
    )
    color_by <- .pb_validate_embedding_column(color_by, "color_by", "Coloring")
    fill_the_missing <- .pb_validate_embedding_missing(fill_the_missing)
    tsne_dims <- .pb_validate_embedding_number(
        tsne_dims,
        "tsne_dims",
        lower = 2,
        integer = TRUE
    )
    perplexity <- .pb_validate_embedding_number(
        perplexity,
        "perplexity",
        lower = 0,
        inclusive = FALSE
    )
    initial_dims <- .pb_validate_embedding_number(
        initial_dims,
        "initial_dims",
        lower = 1,
        integer = TRUE
    )
    max_iter <- .pb_validate_embedding_number(
        max_iter,
        "max_iter",
        lower = 1,
        integer = TRUE
    )
    point_size <- .pb_validate_embedding_number(
        point_size,
        "point_size",
        lower = 0,
        inclusive = FALSE
    )
    point_alpha <- .pb_validate_embedding_number(
        point_alpha,
        "point_alpha",
        lower = 0,
        upper = 1
    )
    base_size <- .pb_validate_embedding_number(
        base_size,
        "base_size",
        lower = 0,
        inclusive = FALSE
    )
    random_seed <- .pb_validate_embedding_seed(random_seed, "random_seed")
    use_plotlyrender <- .pb_validate_embedding_flag(
        use_plotlyrender,
        "use_plotlyrender"
    )
    plotly_param <- .pb_validate_embedding_plotly_param(plotly_param)

    prep <- .pb_prepare_embedding_inputs(
        data_matrix = data_matrix,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        feature_id_col = feature_id_col,
        color_by = color_by,
        fill_the_missing = fill_the_missing,
        warning_message = "t-SNE cannot operate with missing values in the matrix",
        allow_partial_annotation = FALSE,
        check_args = list(batch_col = color_by),
        drop_on_false = TRUE
    )
    data_matrix <- prep$data_matrix
    sample_annotation <- prep$sample_annotation
    sample_ids <- prep$sample_ids

    .pb_validate_embedding_annotation_columns(
        sample_annotation,
        color_by,
        shape_by
    )
    shape_info <- .pb_prepare_shape_column(shape_by, sample_annotation)
    shape_by <- shape_info$shape_by
    sample_annotation <- shape_info$sample_annotation

    n_samples <- length(sample_ids)
    if (n_samples < 4L) {
        stop(
            "At least four samples are required to compute t-SNE.",
            call. = FALSE
        )
    }
    max_perplexity <- max(1, floor((n_samples - 1) / 3))
    if (perplexity > max_perplexity) {
        warning(
            sprintf(
                "`perplexity` %.2f exceeds the maximum %.2f for %d samples; ",
                perplexity,
                max_perplexity,
                n_samples
            ),
            sprintf("adjusting to %.2f.", max_perplexity)
        )
        perplexity <- max_perplexity
    }

    dots <- list(...)
    .pb_validate_embedding_backend_args(
        dots,
        forbidden = c("X", "dims", "initial_dims", "perplexity", "max_iter"),
        backend = "Rtsne::Rtsne"
    )
    tsne_args <- c(
        list(
            X = t(data_matrix),
            dims = tsne_dims,
            initial_dims = initial_dims,
            perplexity = perplexity,
            max_iter = max_iter
        ),
        dots
    )
    tsne_result <- if (is.null(random_seed)) {
        do.call(Rtsne::Rtsne, tsne_args)
    } else {
        withr::with_seed(
            random_seed,
            do.call(Rtsne::Rtsne, tsne_args)
        )
    }
    embedding_matrix <- .pb_validate_embedding_result(
        tsne_result$Y,
        sample_ids,
        "Rtsne::Rtsne"
    )

    .pb_render_embedding(
        embedding_matrix = embedding_matrix,
        sample_ids = sample_ids,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        color_by = color_by,
        shape_by = shape_by,
        color_scheme = color_scheme,
        point_size = point_size,
        point_alpha = point_alpha,
        plot_title = plot_title,
        axis_labels = list(
            title = "t-SNE embedding",
            x = "t-SNE 1",
            y = "t-SNE 2"
        ),
        use_plotlyrender = use_plotlyrender,
        theme_name = theme_name,
        base_size = base_size,
        plotly_param = plotly_param
    )
}

#' @rdname plot_TSNE
#' @method plot_TSNE ProBatchFeatures
#' @export
plot_TSNE.ProBatchFeatures <- function(
    data_matrix,
    pbf_name = NULL,
    sample_annotation = NULL,
    sample_id_col = "FullRunName",
    plot_title = NULL,
    use_plotlyrender = FALSE,
    assay_args = NULL,
    return_gridExtra = FALSE,
    plot_ncol = NULL,
    return_subplots = FALSE,
    subplot_ncol = NULL,
    share_axes = TRUE,
    ...
) {
    .pb_plot_embedding_pbf(
        object = data_matrix,
        pbf_name = pbf_name,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        plot_title = plot_title,
        use_plotlyrender = use_plotlyrender,
        assay_args = assay_args,
        return_gridExtra = return_gridExtra,
        plot_ncol = plot_ncol,
        return_subplots = return_subplots,
        subplot_ncol = subplot_ncol,
        share_axes = share_axes,
        dots = list(...),
        default_fun = plot_TSNE.default
    )
}

#' @rdname plot_TSNE
#' @export
plot_TSNE <- function(data_matrix, ...) UseMethod("plot_TSNE")

#' Plot a UMAP embedding of samples
#'
#' Compute UMAP with samples as observations (matrix columns) and return a
#' static `ggplot` by default. Interactive Plotly rendering is optional.
#'
#' @inheritParams plot_TSNE
#' @param n_neighbors Integer number of neighbours used to construct the local
#'   UMAP graph; must be at least two and, for inputs with three or more
#'   samples, smaller than the sample count.
#' @param min_dist Non-negative minimum distance between embedded points.
#' @param metric Single distance-metric name understood by `umap::umap()`.
#' @param n_components Integer embedding dimensionality of at least two. The
#'   first two dimensions are plotted.
#' @param random_state Optional integer placed in the UMAP configuration for
#'   reproducible coordinates. When `NULL`, the random-number state of your
#'   session is used.
#' @param spread Optional positive numeric UMAP spread.
#' @param learning_rate Optional positive numeric UMAP learning rate, forwarded
#'   as the `alpha` value of the `umap` configuration.
#' @param ... Named arguments forwarded to `umap::umap()` by the
#'   default method. In the `ProBatchFeatures` method these are shared
#'   default-method arguments.
#'
#' @return For matrix input, a `ggplot` or, when requested, a `plotly` object.
#'   Multi-assay return behavior matches [plot_TSNE()].
#' @details Each input assay must contain at least two samples.
#' @name plot_UMAP
#'
#' @examples
#' sample_ids <- paste0("sample_", seq_len(8))
#' feature_ids <- paste0("feature_", seq_len(12))
#' embedding_matrix <- matrix(
#'     cos(seq_len(96)) + seq_len(96) / 100,
#'     nrow = 12,
#'     dimnames = list(feature_ids, sample_ids)
#' )
#' embedding_annotation <- data.frame(
#'     FullRunName = sample_ids,
#'     MS_batch = rep(c("batch_1", "batch_2"), each = 4)
#' )
#' if (requireNamespace("umap", quietly = TRUE)) {
#'     umap_plot <- plot_UMAP(
#'         embedding_matrix,
#'         embedding_annotation,
#'         n_neighbors = 3,
#'         random_state = 7
#'     )
#' }
#' @method plot_UMAP default
#' @export
#' @md
plot_UMAP.default <- function(
    data_matrix,
    sample_annotation,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    color_by = "MS_batch",
    shape_by = NULL,
    n_neighbors = 15,
    min_dist = 0.1,
    metric = "euclidean",
    n_components = 2,
    fill_the_missing = -1,
    color_scheme = "brewer",
    plot_title = NULL,
    point_size = 3,
    point_alpha = 0.85,
    random_state = NULL,
    spread = NULL,
    learning_rate = NULL,
    use_plotlyrender = FALSE,
    theme_name = "classic",
    base_size = 10,
    plotly_param = list(width = 800, height = 600),
    ...
) {
    if (!requireNamespace("umap", quietly = TRUE)) {
        stop(
            "Package 'umap' is required for plot_UMAP(); install it with ",
            "install.packages('umap').",
            call. = FALSE
        )
    }

    data_matrix <- .pb_validate_embedding_matrix(data_matrix)
    sample_annotation <- .pb_validate_embedding_annotation(
        sample_annotation,
        sample_id_col
    )
    color_by <- .pb_validate_embedding_column(color_by, "color_by", "Coloring")
    fill_the_missing <- .pb_validate_embedding_missing(fill_the_missing)
    n_neighbors <- .pb_validate_embedding_number(
        n_neighbors,
        "n_neighbors",
        lower = 2,
        integer = TRUE
    )
    min_dist <- .pb_validate_embedding_number(
        min_dist,
        "min_dist",
        lower = 0
    )
    n_components <- .pb_validate_embedding_number(
        n_components,
        "n_components",
        lower = 2,
        integer = TRUE
    )
    if (
        !is.character(metric) ||
            length(metric) != 1L ||
            is.na(metric) ||
            !nzchar(metric)
    ) {
        stop("`metric` must be one non-empty character value.", call. = FALSE)
    }
    if (!is.null(spread)) {
        spread <- .pb_validate_embedding_number(
            spread,
            "spread",
            lower = 0,
            inclusive = FALSE
        )
    }
    if (!is.null(learning_rate)) {
        learning_rate <- .pb_validate_embedding_number(
            learning_rate,
            "learning_rate",
            lower = 0,
            inclusive = FALSE
        )
    }
    point_size <- .pb_validate_embedding_number(
        point_size,
        "point_size",
        lower = 0,
        inclusive = FALSE
    )
    point_alpha <- .pb_validate_embedding_number(
        point_alpha,
        "point_alpha",
        lower = 0,
        upper = 1
    )
    base_size <- .pb_validate_embedding_number(
        base_size,
        "base_size",
        lower = 0,
        inclusive = FALSE
    )
    random_state <- .pb_validate_embedding_seed(random_state, "random_state")
    use_plotlyrender <- .pb_validate_embedding_flag(
        use_plotlyrender,
        "use_plotlyrender"
    )
    plotly_param <- .pb_validate_embedding_plotly_param(plotly_param)

    prep <- .pb_prepare_embedding_inputs(
        data_matrix = data_matrix,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        feature_id_col = feature_id_col,
        color_by = color_by,
        fill_the_missing = fill_the_missing,
        warning_message = "UMAP cannot operate with missing values in the matrix",
        allow_partial_annotation = FALSE,
        check_args = list(batch_col = color_by),
        drop_on_false = TRUE
    )
    data_matrix <- prep$data_matrix
    sample_annotation <- prep$sample_annotation
    sample_ids <- prep$sample_ids

    n_samples <- length(sample_ids)
    if (n_samples < 2L) {
        stop(
            "At least two samples are required to compute UMAP.",
            call. = FALSE
        )
    }
    if (n_samples > 2L && n_neighbors >= n_samples) {
        stop(
            "`n_neighbors` must be smaller than the number of samples for ",
            "UMAP inputs with three or more samples; got ",
            n_neighbors,
            " neighbours for ",
            n_samples,
            " samples.",
            call. = FALSE
        )
    }
    .pb_validate_embedding_annotation_columns(
        sample_annotation,
        color_by,
        shape_by
    )
    shape_info <- .pb_prepare_shape_column(shape_by, sample_annotation)
    shape_by <- shape_info$shape_by
    sample_annotation <- shape_info$sample_annotation

    config <- umap::umap.defaults
    config$n_neighbors <- n_neighbors
    config$min_dist <- min_dist
    config$metric <- metric
    config$n_components <- n_components
    if (!is.null(random_state)) {
        config$random_state <- random_state
    }
    if (!is.null(spread)) {
        config$spread <- spread
    }
    if (!is.null(learning_rate)) {
        config$alpha <- learning_rate
    }

    dots <- list(...)
    .pb_validate_embedding_backend_args(
        dots,
        forbidden = c("d", "config"),
        backend = "umap::umap"
    )
    umap_result <- do.call(
        umap::umap,
        c(list(d = t(data_matrix), config = config), dots)
    )
    embedding_matrix <- .pb_validate_embedding_result(
        umap_result$layout,
        sample_ids,
        "umap::umap"
    )

    .pb_render_embedding(
        embedding_matrix = embedding_matrix,
        sample_ids = sample_ids,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        color_by = color_by,
        shape_by = shape_by,
        color_scheme = color_scheme,
        point_size = point_size,
        point_alpha = point_alpha,
        plot_title = plot_title,
        axis_labels = list(
            title = "UMAP embedding",
            x = "UMAP 1",
            y = "UMAP 2"
        ),
        use_plotlyrender = use_plotlyrender,
        theme_name = theme_name,
        base_size = base_size,
        plotly_param = plotly_param
    )
}

#' @rdname plot_UMAP
#' @method plot_UMAP ProBatchFeatures
#' @export
plot_UMAP.ProBatchFeatures <- function(
    data_matrix,
    pbf_name = NULL,
    sample_annotation = NULL,
    sample_id_col = "FullRunName",
    plot_title = NULL,
    use_plotlyrender = FALSE,
    assay_args = NULL,
    return_gridExtra = FALSE,
    plot_ncol = NULL,
    return_subplots = FALSE,
    subplot_ncol = NULL,
    share_axes = TRUE,
    ...
) {
    .pb_plot_embedding_pbf(
        object = data_matrix,
        pbf_name = pbf_name,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        plot_title = plot_title,
        use_plotlyrender = use_plotlyrender,
        assay_args = assay_args,
        return_gridExtra = return_gridExtra,
        plot_ncol = plot_ncol,
        return_subplots = return_subplots,
        subplot_ncol = subplot_ncol,
        share_axes = share_axes,
        dots = list(...),
        default_fun = plot_UMAP.default
    )
}

#' @rdname plot_UMAP
#' @export
plot_UMAP <- function(data_matrix, ...) UseMethod("plot_UMAP")

.pb_plot_embedding_pbf <- function(
    object,
    pbf_name,
    sample_annotation,
    sample_id_col,
    plot_title,
    use_plotlyrender,
    assay_args,
    return_gridExtra,
    plot_ncol,
    return_subplots,
    subplot_ncol,
    share_axes,
    dots,
    default_fun
) {
    use_plotlyrender <- .pb_validate_embedding_flag(
        use_plotlyrender,
        "use_plotlyrender"
    )
    .pb_validate_embedding_collection_options(
        use_plotlyrender = use_plotlyrender,
        return_gridExtra = return_gridExtra,
        plot_ncol = plot_ncol,
        return_subplots = return_subplots,
        subplot_ncol = subplot_ncol,
        share_axes = share_axes
    )
    fixed_names <- c(
        "data_matrix",
        "sample_annotation",
        "sample_id_col",
        "plot_title",
        "use_plotlyrender"
    )
    collisions <- intersect(names(dots), fixed_names)
    if (length(collisions)) {
        stop(
            "Shared arguments cannot override reserved argument(s): ",
            paste(collisions, collapse = ", "),
            ".",
            call. = FALSE
        )
    }

    prep <- .pb_prepare_multi_assay(
        object = object,
        pbf_name = pbf_name,
        dots = dots,
        plot_title = plot_title
    )
    assays <- prep$assays
    dots <- prep$dots
    if (!is.null(prep$filename_list)) {
        stop(
            "`filename` is not supported by t-SNE or UMAP diagnostics.",
            call. = FALSE
        )
    }
    per_assay_args <- .pb_prepare_embedding_assay_args(assay_args, assays)
    sample_ann_list <- prep$split_arg(sample_annotation)
    default_sample_annotation <- .pb_default_sample_annotation(
        object = object,
        sample_id_col = sample_id_col
    )

    plot_list <- setNames(vector("list", length(assays)), assays)
    for (i in seq_along(assays)) {
        assay <- assays[[i]]
        annotation <- sample_ann_list[[i]]
        if (is.null(annotation)) {
            annotation <- default_sample_annotation
        }
        call_args <- utils::modifyList(
            dots,
            per_assay_args[[assay]],
            keep.null = TRUE
        )
        plot_list[[i]] <- do.call(
            default_fun,
            c(
                list(
                    data_matrix = pb_assay_matrix(object, assay),
                    sample_annotation = annotation,
                    sample_id_col = sample_id_col,
                    plot_title = prep$titles[[i]],
                    use_plotlyrender = use_plotlyrender
                ),
                call_args
            )
        )
    }

    plot_list <- .pb_attach_shared_title(plot_list, prep$shared_title)
    .pb_finalize_embedding_collection(
        plot_list = plot_list,
        use_plotlyrender = use_plotlyrender,
        return_gridExtra = return_gridExtra,
        plot_ncol = plot_ncol,
        return_subplots = return_subplots,
        subplot_ncol = subplot_ncol,
        share_axes = share_axes
    )
}

.pb_validate_embedding_matrix <- function(data_matrix) {
    if (!is.matrix(data_matrix) || !is.numeric(data_matrix)) {
        stop(
            "`data_matrix` must be a numeric matrix with features in rows and samples in columns.",
            call. = FALSE
        )
    }
    if (!nrow(data_matrix) || !ncol(data_matrix)) {
        stop(
            "`data_matrix` must contain at least one feature and one sample.",
            call. = FALSE
        )
    }
    rownames(data_matrix) <- .pb_validate_identifiers(
        rownames(data_matrix),
        "`data_matrix` rows"
    )
    colnames(data_matrix) <- .pb_validate_identifiers(
        colnames(data_matrix),
        "`data_matrix` columns"
    )
    data_matrix
}

.pb_validate_embedding_annotation <-
    function(sample_annotation, sample_id_col) {
        if (
            !is.character(sample_id_col) ||
                length(sample_id_col) != 1L ||
                is.na(sample_id_col) ||
                !nzchar(sample_id_col)
        ) {
            stop(
                "`sample_id_col` must be one non-empty column name.",
                call. = FALSE
            )
        }
        if (is.null(sample_annotation)) {
            stop("`sample_annotation` must be supplied.", call. = FALSE)
        }
        sample_annotation <- as.data.frame(sample_annotation)
        if (!sample_id_col %in% names(sample_annotation)) {
            stop(
                "Sample ID column '",
                sample_id_col,
                "' not found in `sample_annotation`.",
                call. = FALSE
            )
        }
        .pb_validate_identifiers(
            sample_annotation[[sample_id_col]],
            "`sample_annotation` sample identifiers"
        )
        sample_annotation
    }

.pb_validate_embedding_column <- function(value, argument, action) {
    if (
        !is.character(value) ||
            !length(value) ||
            anyNA(value) ||
            any(!nzchar(value))
    ) {
        stop(
            "`",
            argument,
            "` must contain a non-empty annotation column name.",
            call. = FALSE
        )
    }
    if (length(value) > 1L) {
        warning(action, " by the first column specified.")
    }
    value[[1L]]
}

.pb_validate_embedding_annotation_columns <- function(
    sample_annotation,
    color_by,
    shape_by
) {
    if (!color_by %in% names(sample_annotation)) {
        stop(
            "Coloring column '",
            color_by,
            "' not found in `sample_annotation`.",
            call. = FALSE
        )
    }
    if (
        !is.null(shape_by) &&
            (!is.character(shape_by) ||
                !length(shape_by) ||
                anyNA(shape_by) ||
                any(!nzchar(shape_by)))
    ) {
        stop(
            "`shape_by` must contain a non-empty annotation column name.",
            call. = FALSE
        )
    }
    invisible(TRUE)
}

.pb_validate_embedding_missing <- function(fill_the_missing) {
    if (is.null(fill_the_missing) || identical(fill_the_missing, FALSE)) {
        return(fill_the_missing)
    }
    if (
        !is.numeric(fill_the_missing) ||
            length(fill_the_missing) != 1L ||
            is.na(fill_the_missing) ||
            !is.finite(fill_the_missing)
    ) {
        stop(
            "`fill_the_missing` must be a finite numeric scalar, NULL, or FALSE.",
            call. = FALSE
        )
    }
    fill_the_missing
}

.pb_validate_embedding_number <- function(
    value,
    argument,
    lower = -Inf,
    upper = Inf,
    inclusive = TRUE,
    integer = FALSE
) {
    invalid <- !is.numeric(value) ||
        length(value) != 1L ||
        is.na(value) ||
        !is.finite(value)
    if (!invalid) {
        invalid <- if (inclusive) {
            value < lower || value > upper
        } else {
            value <= lower || value >= upper
        }
    }
    if (!invalid && integer) {
        invalid <- value %% 1 != 0 ||
            value < -.Machine$integer.max ||
            value > .Machine$integer.max
    }
    if (invalid) {
        qualifier <- if (integer) "integer" else "numeric value"
        bounds <- character()
        if (is.finite(lower)) {
            bounds <- c(
                bounds,
                paste0(if (inclusive) "at least " else "greater than ", lower)
            )
        }
        if (is.finite(upper)) {
            bounds <- c(
                bounds,
                paste0(if (inclusive) "at most " else "less than ", upper)
            )
        }
        stop(
            "`",
            argument,
            "` must be one valid ",
            qualifier,
            if (length(bounds)) {
                paste0(
                    " (",
                    paste(bounds, collapse = ", "),
                    ")"
                )
            } else {
                ""
            },
            ".",
            call. = FALSE
        )
    }
    as.numeric(value)
}

.pb_validate_embedding_seed <- function(value, argument) {
    if (is.null(value)) {
        return(NULL)
    }
    value <- .pb_validate_embedding_number(value, argument, integer = TRUE)
    as.integer(value)
}

.pb_validate_embedding_flag <- function(value, argument) {
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
        stop("`", argument, "` must be TRUE or FALSE.", call. = FALSE)
    }
    value
}

.pb_validate_embedding_plotly_param <- function(plotly_param) {
    if (is.null(plotly_param)) {
        return(list())
    }
    if (!is.list(plotly_param) || is.data.frame(plotly_param)) {
        stop("`plotly_param` must be a named list or NULL.", call. = FALSE)
    }
    if (
        length(plotly_param) &&
            (is.null(names(plotly_param)) ||
                anyNA(names(plotly_param)) ||
                any(!nzchar(names(plotly_param))) ||
                anyDuplicated(names(plotly_param)))
    ) {
        stop(
            "`plotly_param` must contain uniquely named arguments.",
            call. = FALSE
        )
    }
    forbidden <- intersect(
        names(plotly_param),
        c(
            "data",
            "x",
            "y",
            "type",
            "mode",
            "text",
            "hoverinfo",
            "color",
            "colors",
            "symbol",
            "symbols",
            "marker"
        )
    )
    if (length(forbidden)) {
        stop(
            "`plotly_param` cannot override plotting argument(s): ",
            paste(forbidden, collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    plotly_param
}

.pb_validate_embedding_backend_args <- function(dots, forbidden, backend) {
    if (!length(dots)) {
        return(invisible(TRUE))
    }
    dot_names <- names(dots)
    if (
        is.null(dot_names) ||
            anyNA(dot_names) ||
            any(!nzchar(dot_names)) ||
            anyDuplicated(dot_names)
    ) {
        stop(
            "Arguments forwarded to `",
            backend,
            "()` must have unique names.",
            call. = FALSE
        )
    }
    collisions <- intersect(dot_names, forbidden)
    if (length(collisions)) {
        stop(
            "Cannot override `",
            backend,
            "()` argument(s) that proBatch sets: ",
            paste(collisions, collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    invisible(TRUE)
}

.pb_validate_embedding_result <- function(value, sample_ids, backend) {
    value <- as.matrix(value)
    if (
        !is.numeric(value) ||
            nrow(value) != length(sample_ids) ||
            ncol(value) < 2L
    ) {
        stop(
            "`",
            backend,
            "()` returned an invalid embedding; expected one row per sample ",
            "and at least two numeric dimensions.",
            call. = FALSE
        )
    }
    rownames(value) <- sample_ids
    value
}

.pb_render_embedding <- function(
    embedding_matrix,
    sample_ids,
    sample_annotation,
    sample_id_col,
    color_by,
    shape_by,
    color_scheme,
    point_size,
    point_alpha,
    plot_title,
    axis_labels,
    use_plotlyrender,
    theme_name,
    base_size,
    plotly_param
) {
    if (use_plotlyrender) {
        if (!requireNamespace("plotly", quietly = TRUE)) {
            stop(
                "Package 'plotly' is required when `use_plotlyrender = TRUE`; ",
                "install it with install.packages('plotly').",
                call. = FALSE
            )
        }
        return(.pb_create_embedding_plotly(
            embedding_matrix = embedding_matrix,
            sample_ids = sample_ids,
            sample_annotation = sample_annotation,
            sample_id_col = sample_id_col,
            color_by = color_by,
            shape_by = shape_by,
            color_scheme = color_scheme,
            point_size = point_size,
            point_alpha = point_alpha,
            plot_title = plot_title,
            axis_labels = axis_labels,
            plotly_param = plotly_param
        ))
    }

    .pb_create_embedding_ggplot(
        embedding_matrix = embedding_matrix,
        sample_ids = sample_ids,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        color_by = color_by,
        shape_by = shape_by,
        color_scheme = color_scheme,
        point_size = point_size,
        point_alpha = point_alpha,
        plot_title = plot_title,
        axis_labels = axis_labels,
        theme_name = theme_name,
        base_size = base_size
    )
}

.pb_embedding_plot_data <- function(
    embedding_matrix,
    sample_ids,
    sample_annotation
) {
    sample_annotation <- as.data.frame(
        sample_annotation,
        stringsAsFactors = FALSE
    )
    internal_names <- tail(
        make.unique(
            c(
                names(sample_annotation),
                "sample_id",
                "Dim1",
                "Dim2"
            ),
            sep = "__pb_"
        ),
        3L
    )
    coordinates <- as.data.frame(
        stats::setNames(
            list(
                sample_ids,
                embedding_matrix[, 1L],
                embedding_matrix[, 2L]
            ),
            internal_names
        ),
        check.names = FALSE,
        stringsAsFactors = FALSE
    )

    list(
        data = cbind(coordinates, sample_annotation),
        sample_id = internal_names[[1L]],
        dim1 = internal_names[[2L]],
        dim2 = internal_names[[3L]]
    )
}

.pb_create_embedding_ggplot <- function(
    embedding_matrix,
    sample_ids,
    sample_annotation,
    sample_id_col,
    color_by,
    shape_by,
    color_scheme,
    point_size,
    point_alpha,
    plot_title,
    axis_labels,
    theme_name,
    base_size
) {
    plot_data <- .pb_embedding_plot_data(
        embedding_matrix,
        sample_ids,
        sample_annotation
    )
    plot_df <- plot_data$data

    if (!is.null(shape_by)) {
        shape_column <- plot_df[[shape_by]]
        if (!is.factor(shape_column) && !is.character(shape_column)) {
            shape_column <- as.factor(shape_column)
        } else {
            shape_column <- as.factor(shape_column)
        }
        if (anyNA(shape_column)) {
            shape_chr <- as.character(shape_column)
            shape_chr[is.na(shape_chr)] <- "Missing"
            shape_column <- factor(shape_chr)
        }
        plot_df[[shape_by]] <- shape_column
    }

    point_aes <- aes(color = !!sym(color_by))
    if (!is.null(shape_by)) {
        point_aes <- aes(color = !!sym(color_by), shape = !!sym(shape_by))
    }

    gg <- ggplot(
        plot_df,
        aes(x = !!sym(plot_data$dim1), y = !!sym(plot_data$dim2))
    ) +
        point_aes +
        geom_point(size = point_size, alpha = point_alpha) +
        labs(x = axis_labels$x, y = axis_labels$y, color = color_by)

    if (!is.null(shape_by)) {
        gg <- gg + labs(shape = shape_by)
        shape_levels <- levels(plot_df[[shape_by]])
        shape_palette <- c(
            16,
            17,
            15,
            18,
            3,
            4,
            7,
            8,
            0,
            1,
            2,
            6,
            9,
            10,
            11,
            12,
            13,
            14,
            5,
            23,
            24
        )
        if (length(shape_levels) > length(shape_palette)) {
            warning("Not enough unique ggplot shapes; shapes will be recycled.")
        }
        gg <- gg +
            scale_shape_manual(
                values = rep(shape_palette, length.out = length(shape_levels))
            )
    }

    scheme_to_use <- color_scheme
    if (
        is.list(scheme_to_use) &&
            !is.null(names(scheme_to_use)) &&
            color_by %in%
                names(scheme_to_use)
    ) {
        scheme_to_use <- scheme_to_use[[color_by]]
    }

    gg <- color_by_factor(
        color_by_batch = TRUE,
        batch_col = color_by,
        gg = gg,
        color_scheme = scheme_to_use,
        sample_annotation = sample_annotation,
        fill_or_color = "color"
    )

    if (!is.null(theme_name) && theme_name == "classic") {
        gg <- gg + theme_classic(base_size = base_size)
    } else {
        message(
            "plotting with default ggplot theme, only theme = 'classic'
            implemented"
        )
    }

    # A complete theme replaces earlier theme settings, so the title is last.
    title_to_use <- if (is.null(plot_title)) axis_labels$title else plot_title
    if (!is.null(title_to_use) && nzchar(title_to_use)) {
        gg <- gg +
            ggtitle(title_to_use) +
            theme(plot.title = element_text(face = "bold", hjust = 0.5))
    }

    gg
}

.pb_add_marginal_density <- function(
    base_plot,
    embedding_matrix,
    sample_annotation = NULL,
    sample_ids = NULL,
    sample_id_col = NULL,
    color_by = NULL,
    shape_by = NULL,
    density_by = NULL,
    color_scheme = "brewer",
    base_size,
    theme_name,
    density_fill = "grey85",
    density_color = "grey40",
    density_alpha = 0.35
) {
    if (!requireNamespace("gridExtra", quietly = TRUE)) {
        stop(
            "Install the `gridExtra` package to arrange marginal densities: install.packages(\"gridExtra\")."
        )
    }

    if (ncol(embedding_matrix) < 2L) {
        warning(
            "Embedding matrix has fewer than two dimensions; returning the PCA scatter plot."
        )
        return(base_plot)
    }

    dim1 <- embedding_matrix[, 1]
    dim2 <- embedding_matrix[, 2]

    if (!any(is.finite(dim1)) || !any(is.finite(dim2))) {
        warning(
            "Embedding coordinates are not finite; returning the PCA scatter plot."
        )
        return(base_plot)
    }

    range_dim1 <- range(dim1, finite = TRUE)
    range_dim2 <- range(dim2, finite = TRUE)
    range_dim1 <- scales::expand_range(range_dim1, mul = 0.05)
    range_dim2 <- scales::expand_range(range_dim2, mul = 0.05)

    finite_idx <- is.finite(dim1) & is.finite(dim2)
    if (!any(finite_idx)) {
        warning(
            "Embedding coordinates are not finite; returning the PCA scatter plot."
        )
        return(base_plot)
    }

    density_ann <- NULL
    if (
        !is.null(sample_annotation) &&
            is.data.frame(sample_annotation) &&
            nrow(sample_annotation)
    ) {
        density_ann <- sample_annotation
        if (
            !is.null(sample_ids) &&
                !is.null(sample_id_col) &&
                sample_id_col %in% colnames(sample_annotation)
        ) {
            ann_idx <- match(
                sample_ids,
                as.character(sample_annotation[[sample_id_col]])
            )
            density_ann <- sample_annotation[ann_idx, , drop = FALSE]
        } else if (nrow(sample_annotation) != length(dim1)) {
            density_ann <- NULL
        }

        if (!is.null(density_ann)) {
            density_ann <- density_ann[finite_idx, , drop = FALSE]
        }
    }

    density_coordinate_names <- tail(
        make.unique(
            c(
                if (is.null(density_ann)) character() else names(density_ann),
                "Dim1",
                "Dim2"
            ),
            sep = "__pb_"
        ),
        2L
    )
    density_dim1 <- density_coordinate_names[[1L]]
    density_dim2 <- density_coordinate_names[[2L]]
    density_df <- as.data.frame(
        stats::setNames(
            list(dim1[finite_idx], dim2[finite_idx]),
            density_coordinate_names
        ),
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
    if (!is.null(density_ann) && ncol(density_ann)) {
        density_df <- cbind(density_df, density_ann)
    }

    density_group_col <- NULL
    density_colors <- NULL
    density_group_label <- NULL
    if (!is.null(density_by)) {
        if (length(density_by) > 1L) {
            warning(
                "Using the first marginal density grouping column specified."
            )
            density_by <- density_by[1]
        }
        if (density_by %in% colnames(density_df)) {
            density_scheme <- color_scheme
            if (is.list(density_scheme)) {
                if (
                    !is.null(names(density_scheme)) &&
                        density_by %in%
                            names(density_scheme)
                ) {
                    density_scheme <- density_scheme[[density_by]]
                } else {
                    density_scheme <- "brewer"
                }
            }

            density_info <- tryCatch(
                .pb_resolve_plotly_color_mapping(
                    plot_df = density_df,
                    color_by = density_by,
                    color_scheme = density_scheme
                ),
                error = function(e) {
                    warning(sprintf(
                        "Cannot group marginal densities by '%s': %s. Plotting one density of all samples.",
                        density_by,
                        e$message
                    ))
                    NULL
                }
            )

            if (
                !is.null(density_info) &&
                    identical(density_info$type, "discrete")
            ) {
                density_group_col <- tail(
                    make.unique(
                        c(names(density_df), ".pb_density_group"),
                        sep = "__pb_"
                    ),
                    1L
                )
                density_df[[density_group_col]] <- density_info$aes_column
                density_colors <- density_info$palette
                density_group_label <- density_by
            } else if (
                !is.null(density_info) &&
                    identical(density_info$type, "numeric")
            ) {
                warning(sprintf(
                    "marginal_density grouping column '%s' is numeric-like; plotting one density of all samples.",
                    density_by
                ))
            }
        } else {
            warning(sprintf(
                "marginal_density grouping column '%s' not found; plotting one density of all samples.",
                density_by
            ))
        }
    }

    density_theme <- if (!is.null(theme_name) && theme_name == "classic") {
        theme_classic(base_size = base_size)
    } else {
        theme_grey(base_size = base_size)
    }

    density_theme <- density_theme +
        theme(
            axis.title = element_blank(),
            axis.text = element_blank(),
            axis.ticks = element_blank(),
            axis.line = element_blank(),
            legend.position = "none",
            plot.margin = margin(0, 0, 0, 0)
        )

    if (!is.null(density_group_col) && !is.null(density_colors)) {
        density_group_sym <- sym(density_group_col)
        top_density <- ggplot(density_df, aes(x = !!sym(density_dim1))) +
            geom_density(
                aes(fill = !!density_group_sym, color = !!density_group_sym),
                alpha = density_alpha,
                na.rm = TRUE
            ) +
            scale_fill_manual(values = density_colors, drop = FALSE) +
            scale_color_manual(values = density_colors, drop = FALSE) +
            labs(fill = density_group_label, color = density_group_label) +
            scale_x_continuous(
                limits = range_dim1,
                expand = ggplot2::expansion(mult = 0)
            ) +
            density_theme

        right_density <- ggplot(density_df, aes(x = !!sym(density_dim2))) +
            geom_density(
                aes(fill = !!density_group_sym, color = !!density_group_sym),
                alpha = density_alpha,
                na.rm = TRUE
            ) +
            scale_fill_manual(values = density_colors, drop = FALSE) +
            scale_color_manual(values = density_colors, drop = FALSE) +
            labs(fill = density_group_label, color = density_group_label) +
            scale_x_continuous(
                limits = range_dim2,
                expand = ggplot2::expansion(mult = 0)
            ) +
            coord_flip() +
            density_theme
    } else {
        top_density <- ggplot(density_df, aes(x = !!sym(density_dim1))) +
            geom_density(
                fill = density_fill,
                color = density_color,
                alpha = density_alpha,
                na.rm = TRUE
            ) +
            scale_x_continuous(
                limits = range_dim1,
                expand = ggplot2::expansion(mult = 0)
            ) +
            density_theme

        right_density <- ggplot(density_df, aes(x = !!sym(density_dim2))) +
            geom_density(
                fill = density_fill,
                color = density_color,
                alpha = density_alpha,
                na.rm = TRUE
            ) +
            scale_x_continuous(
                limits = range_dim2,
                expand = ggplot2::expansion(mult = 0)
            ) +
            coord_flip() +
            density_theme
    }

    base_plot <- base_plot +
        scale_x_continuous(
            limits = range_dim1,
            expand = ggplot2::expansion(mult = 0)
        ) +
        scale_y_continuous(
            limits = range_dim2,
            expand = ggplot2::expansion(mult = 0)
        ) +
        theme(legend.position = "bottom")

    use_two_row_color_legend <- FALSE
    if (
        !is.null(sample_annotation) &&
            is.data.frame(sample_annotation) &&
            !is.null(color_by) &&
            color_by %in% colnames(sample_annotation)
    ) {
        color_scheme_for_legend <- color_scheme
        if (is.list(color_scheme_for_legend)) {
            if (
                !is.null(names(color_scheme_for_legend)) &&
                    color_by %in% names(color_scheme_for_legend)
            ) {
                color_scheme_for_legend <- color_scheme_for_legend[[color_by]]
            } else {
                color_scheme_for_legend <- "brewer"
            }
        }

        color_values <- sample_annotation[[color_by]]
        if (is_batch_factor(color_values, color_scheme_for_legend)) {
            labels <- unique(as.character(color_values))
            labels <- labels[!is.na(labels)]
            use_two_row_color_legend <- length(labels) > 2L
        }
    }
    if (isTRUE(use_two_row_color_legend)) {
        base_plot <- base_plot +
            guides(color = guide_legend(nrow = 2L, byrow = TRUE))
    }
    if (!is.null(shape_by) && shape_by %in% colnames(base_plot$data)) {
        shape_levels <- unique(as.character(base_plot$data[[shape_by]]))
        shape_levels <- shape_levels[!is.na(shape_levels)]
        if (length(shape_levels) > 2L) {
            base_plot <- base_plot +
                guides(shape = guide_legend(nrow = 2L, byrow = TRUE))
        }
    }

    top_density_grob <- ggplotGrob(top_density)
    right_density_grob <- ggplotGrob(right_density)
    base_plot_grob <- ggplotGrob(base_plot)

    if (length(top_density_grob$widths) == length(base_plot_grob$widths)) {
        shared_widths <- grid::unit.pmax(
            top_density_grob$widths,
            base_plot_grob$widths
        )
        top_density_grob$widths <- shared_widths
        base_plot_grob$widths <- shared_widths
    }
    if (length(right_density_grob$heights) == length(base_plot_grob$heights)) {
        shared_heights <- grid::unit.pmax(
            right_density_grob$heights,
            base_plot_grob$heights
        )
        right_density_grob$heights <- shared_heights
        base_plot_grob$heights <- shared_heights
    }

    arranged <- gridExtra::arrangeGrob(
        top_density_grob,
        grid::nullGrob(),
        base_plot_grob,
        right_density_grob,
        nrow = 2,
        ncol = 2,
        widths = c(4, 1),
        heights = c(1, 4)
    )

    .pb_convert_arranged_grob(arranged)
}

.pb_create_embedding_plotly <- function(
    embedding_matrix,
    sample_ids,
    sample_annotation,
    sample_id_col,
    color_by,
    shape_by,
    color_scheme,
    point_size,
    point_alpha,
    plot_title,
    axis_labels,
    plotly_param
) {
    plot_data <- .pb_embedding_plot_data(
        embedding_matrix,
        sample_ids,
        sample_annotation
    )
    plot_df <- plot_data$data

    color_info <- .pb_resolve_plotly_color_mapping(
        plot_df,
        color_by,
        color_scheme
    )
    internal_names <- tail(
        make.unique(
            c(
                names(plot_df),
                ".color_value",
                ".shape_value",
                ".hover_text"
            ),
            sep = "__pb_"
        ),
        3L
    )
    color_value_col <- internal_names[[1L]]
    shape_value_col <- internal_names[[2L]]
    hover_text_col <- internal_names[[3L]]
    plot_df[[color_value_col]] <- color_info$aes_column

    shape_info <- .pb_resolve_plotly_symbol_mapping(plot_df, shape_by)
    if (!is.null(shape_info)) {
        plot_df[[shape_value_col]] <- shape_info$aes_column
    }

    hover_columns <- unique(c(sample_id_col, color_by, shape_by))
    plot_df[[hover_text_col]] <- .pb_build_embedding_hover_text(
        plot_df,
        hover_columns
    )

    marker <- list(size = point_size, opacity = point_alpha)
    if (identical(color_info$type, "numeric")) {
        marker$colorbar <- list(title = color_info$legend_title)
    }
    plot_args <- list(
        data = plot_df,
        x = plot_df[[plot_data$dim1]],
        y = plot_df[[plot_data$dim2]],
        type = "scatter",
        mode = "markers",
        text = stats::reformulate(hover_text_col),
        hoverinfo = "text",
        color = stats::reformulate(color_value_col),
        colors = color_info$palette,
        marker = marker
    )
    if (!is.null(shape_info)) {
        plot_args$symbol <- stats::reformulate(shape_value_col)
        plot_args$symbols <- shape_info$symbols
    }
    plot_args <- utils::modifyList(
        plot_args,
        plotly_param,
        keep.null = TRUE
    )
    plot <- do.call(plotly::plot_ly, plot_args)

    layout_args <- list(
        p = plot,
        title = list(
            text = if (is.null(plot_title)) axis_labels$title else plot_title
        ),
        xaxis = list(title = axis_labels$x),
        yaxis = list(title = axis_labels$y)
    )
    if (identical(color_info$type, "discrete")) {
        layout_args$legend <- list(
            title = list(text = color_info$legend_title)
        )
    }
    do.call(plotly::layout, layout_args)
}

.pb_resolve_plotly_color_mapping <- function(plot_df, color_by, color_scheme) {
    if (is.null(color_by)) {
        stop("Coloring column not defined, please define the color column!")
    }
    if (length(color_by) > 1) {
        warning("Coloring by the first column specified")
        color_by <- color_by[1]
    }
    if (!color_by %in% names(plot_df)) {
        stop(
            sprintf(
                "Coloring column '%s' not found in the data used for plotting.",
                color_by
            )
        )
    }

    column <- plot_df[[color_by]]

    palette <- color_scheme
    if (
        is.list(color_scheme) &&
            !is.null(names(color_scheme)) &&
            color_by %in%
                names(color_scheme)
    ) {
        palette <- color_scheme[[color_by]]
    }

    is_factor_col <- is_batch_factor(column, palette)
    is_numeric_col <- (!is_factor_col) &&
        (is.numeric(column) ||
            inherits(column, "POSIXct") ||
            inherits(column, "POSIXt") ||
            inherits(column, "Date"))

    if (is_numeric_col) {
        numeric_values <- as.numeric(column)
        if (length(palette) == 1 && identical(palette, "brewer")) {
            palette <- RColorBrewer::brewer.pal(11, "PiYG")
        }
        if (is.null(palette)) {
            palette <- RColorBrewer::brewer.pal(11, "PiYG")
        }
        if (length(palette) < 2) {
            palette <- grDevices::hcl.colors(11, "Inferno")
        }
        return(list(
            aes_column = numeric_values,
            palette = palette,
            legend_title = color_by,
            type = "numeric"
        ))
    }

    factor_values <- as.factor(column)
    n_levels <- length(levels(factor_values))
    if (n_levels == 0) {
        stop(
            sprintf(
                "Coloring column '%s' has no values after factoring.",
                color_by
            )
        )
    }

    if (length(palette) == 1 && identical(palette, "brewer")) {
        if (n_levels <= 9) {
            palette <-
                RColorBrewer::brewer.pal(
                    max(3, n_levels),
                    "Set1"
                )[seq_len(n_levels)]
        } else if (n_levels <= 12) {
            palette <-
                RColorBrewer::brewer.pal(n_levels, "Set3")[seq_len(n_levels)]
        } else {
            warning(
                "brewer palettes have maximally 12 colors, generating palette with grDevices::hcl.colors"
            )
            palette <- grDevices::hcl.colors(n_levels, "Set 3")
        }
    } else if (is.null(palette)) {
        palette <- grDevices::hcl.colors(n_levels, "Set 3")
    }

    if (!is.null(names(palette))) {
        palette <- palette[levels(factor_values)]
    }
    if (any(is.na(palette))) {
        fallback <- grDevices::hcl.colors(n_levels, "Set 3")
        palette[is.na(palette)] <- fallback[is.na(palette)]
    }
    if (length(palette) < n_levels) {
        warning(
            "Color scheme has fewer entries than factor levels; colors will be recycled."
        )
        palette <- rep(palette, length.out = n_levels)
    }

    names(palette) <- levels(factor_values)

    list(
        aes_column = factor_values,
        palette = palette,
        legend_title = color_by,
        type = "discrete"
    )
}

.pb_resolve_plotly_symbol_mapping <- function(plot_df, shape_by) {
    if (is.null(shape_by)) {
        return(NULL)
    }
    if (length(shape_by) > 1L) {
        warning("Shaping by the first column specified.")
        shape_by <- shape_by[[1L]]
    }
    if (!shape_by %in% names(plot_df)) {
        stop(
            "Shaping column '",
            shape_by,
            "' not found in the data used for plotting.",
            call. = FALSE
        )
    }

    shape_values <- as.factor(plot_df[[shape_by]])
    if (anyNA(shape_values)) {
        values <- as.character(shape_values)
        values[is.na(values)] <- "Missing"
        shape_values <- factor(values)
    }
    symbol_pool <- c(
        "circle",
        "square",
        "diamond",
        "cross",
        "x",
        "triangle-up",
        "triangle-down",
        "triangle-left",
        "triangle-right",
        "star",
        "hexagon",
        "hexagon2",
        "hourglass"
    )
    n_levels <- nlevels(shape_values)
    if (n_levels > length(symbol_pool)) {
        warning(
            "Not enough unique Plotly symbols; symbols will be recycled."
        )
    }
    symbols <- rep(symbol_pool, length.out = n_levels)
    names(symbols) <- levels(shape_values)

    list(aes_column = shape_values, symbols = symbols)
}

.pb_build_embedding_hover_text <- function(plot_df, columns) {
    columns <- unique(columns)
    columns <- columns[
        !is.na(columns) &
            nzchar(columns) &
            columns %in% names(plot_df)
    ]
    if (!length(columns)) {
        return(rep("", nrow(plot_df)))
    }
    apply(plot_df[, columns, drop = FALSE], 1L, function(row) {
        paste(
            sprintf("%s: %s", columns, as.character(row)),
            collapse = "<br>"
        )
    })
}
