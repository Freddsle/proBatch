# Helper: compute CV (%) over arbitrary groups
compute_cv <- function(data, measure_col, group_vars, cv_name) {
    data %>%
        group_by(across(all_of(group_vars))) %>%
        mutate(
            !!sym(cv_name) := {
                mu <- mean(.data[[measure_col]], na.rm = TRUE)
                sdv <- sd(.data[[measure_col]], na.rm = TRUE)
                ifelse(
                    is.finite(mu) & abs(mu) > .Machine$double.eps,
                    100 * sdv / mu,
                    NA_real_
                )
            }
        ) %>%
        ungroup()
}

#' Calculate the CV of each feature across replicates
#'
#' @inheritParams proBatch
#' @inheritParams transform_raw_data
#' @param df_long data frame where each row is a single feature in a single
#'   sample, or a `ProBatchFeatures` object.
#' @param sample_annotation data frame with sample-level metadata. For data
#'   frame input, this is optional when the requested batch and biospecimen
#'   columns are already present in `df_long`; otherwise it supplies those
#'   columns. For `ProBatchFeatures` input, omitted annotation defaults to
#'   `as.data.frame(colData(df_long))`.
#' @param pbf_name Assay name used when `df_long` is a `ProBatchFeatures`
#'   object. If `NULL`, [pb_current_assay()] is used.
#' @param biospecimen_id_col column in \code{sample_annotation}
#' with the ID of the biological sample; its technical replicates
#' share this ID.
#'  Tip: if such ID is absent, but can be defined from several columns, create
#'  new \code{biospecimen_id} column
#' @param unlog (logical) whether to back-transform log intensities to the
#'   original scale
#'
#' @return data frame with one CV per feature and biological sample:
#'   \itemize{
#'   \item \code{CV_total}: per \code{feature_id_col} and
#'   \code{biospecimen_id_col} (and per \code{Step}, if present),
#'   \item \code{CV_perBatch}: additionally stratified by \code{batch_col}
#'   when provided.
#'   }
#' @export
#'
#' @examples
#' data(
#'     list = c("example_sample_annotation", "example_proteome"),
#'     package = "proBatch"
#' )
#' CV_df <- calculate_feature_CV(example_proteome,
#'     sample_annotation = example_sample_annotation,
#'     measure_col = "Intensity",
#'     batch_col = "MS_batch",
#'     biospecimen_id_col = "EarTag"
#' )
calculate_feature_CV <- function(
    df_long,
    sample_annotation = NULL,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    measure_col = "Intensity",
    batch_col = NULL,
    biospecimen_id_col = NULL,
    unlog = TRUE,
    log_base = 2,
    offset = 0,
    pbf_name = NULL
) {
    if (is(df_long, "ProBatchFeatures")) {
        if (is.null(sample_id_col)) {
            message(
                "sample_id_col is not specified, using FullRunName as default"
            )
            sample_id_col <- "FullRunName"
        }
        prep <- .pb_prepare_long_inputs(
            df_long = df_long,
            sample_annotation = sample_annotation,
            sample_id_col = sample_id_col,
            feature_id_col = feature_id_col,
            measure_col = measure_col,
            pbf_name = pbf_name
        )
        df_long <- prep$df_long
        sample_annotation <- prep$sample_annotation
    }

    # Handle sample_annotation and check for sample_id_col
    if (!is.null(sample_annotation) && is.null(sample_id_col)) {
        message("sample_id_col is not specified, using FullRunName as default")
        sample_id_col <- "FullRunName"
    }
    if (!is.null(sample_annotation)) {
        df_long <- check_sample_consistency(
            sample_annotation,
            sample_id_col,
            df_long
        )
    }
    # Biospecimen ID fallback
    if (is.null(biospecimen_id_col)) {
        warning("considering all samples as replicates!")
        biospecimen_id_col <- "biospecimen_id"
        df_long[[biospecimen_id_col]] <- "replication"
    } else {
        if (!(biospecimen_id_col %in% names(df_long))) {
            stop(
                "biospecimen ID, indicating replicates, is not in the data (df_long or sample_annotation)"
            )
        }
    }

    # Optional unlog
    if (unlog) {
        message("back-transforming log intensities for CV calculation!")
        df_long <- unlog_df(
            df_long,
            log_base = log_base,
            offset = offset,
            measure_col = measure_col
        )
    }

    # Filter out features with <= 2 total measurements
    if (!is.null(batch_col)) {
        df_long <- df_long %>%
            group_by(
                !!sym(feature_id_col),
                !!sym(batch_col),
                !!sym(biospecimen_id_col)
            ) %>%
            mutate(n_total = sum(!is.na(!!sym(measure_col)))) %>%
            ungroup()
    } else {
        df_long <- df_long %>%
            group_by(!!sym(feature_id_col), !!sym(biospecimen_id_col)) %>%
            mutate(n_total = sum(!is.na(!!sym(measure_col)))) %>%
            ungroup()
    }
    if (any(df_long$n_total <= 2)) {
        # how many features have 2 or less measurements? unique peptides
        n_peptides <- df_long %>%
            filter(.data$n_total <= 2) %>%
            distinct(!!sym(feature_id_col)) %>%
            nrow()
        message(sprintf(
            "Cannot calculate CV for %d peptides with 2 or less measurements, removing those peptides",
            n_peptides
        ))
        df_long <- df_long %>%
            filter(.data$n_total > 2)
    }
    df_long$n_total <- NULL

    # Compute CV
    # Detect presence of Step and build grouping vectors
    has_step <- "Step" %in% names(df_long)
    base_group <- feature_id_col
    step_group <- if (has_step) "Step" else NULL

    # Estimate CV across technical replicates of each biospecimen, and
    # optionally stratify by batch for per-batch diagnostics.
    total_groups <- c(base_group, biospecimen_id_col, step_group) %>% compact()
    perbatch_groups <- c(
        base_group,
        biospecimen_id_col,
        batch_col,
        step_group
    ) %>%
        compact()

    # Compute per-batch CV (if batch_col given)
    if (!is.null(batch_col)) {
        df_long <- compute_cv(
            df_long,
            measure_col,
            perbatch_groups,
            "CV_perBatch"
        )
    } else {
        warning(
            "`batch_col` not specified - skipping per-batch CV, only total CV will be calculated."
        )
    }
    # Compute total CV
    df_long <- compute_cv(df_long, measure_col, total_groups, "CV_total")

    # Final select + distinct
    select_cols <- c(
        feature_id_col,
        biospecimen_id_col,
        if (!is.null(batch_col)) batch_col,
        if (has_step) "Step",
        "CV_total",
        if (!is.null(batch_col)) "CV_perBatch"
    )
    CV_df <- df_long %>%
        select(all_of(select_cols)) %>%
        distinct()

    return(CV_df)
}

#' Plot the distribution (boxplots) of per-batch per-step CV of features
#'
#' @inheritParams proBatch
#'
#' @param CV_df data frame with \code{CV_total} for each feature &
#'   (optionally) \code{CV_perBatch}
#' @param log_y_scale (logical) whether to display the CV on log-scale
#' @param batch_col optional batch column in \code{CV_df}; used when plotting
#'   \code{CV_perBatch}.
#' @param value_col which CV column to plot: \code{"auto"} (default),
#'   \code{"CV_total"}, or \code{"CV_perBatch"}.
#'
#' @return ggplot object
#' @examples
#' cv_example <- data.frame(
#'     Step = c("raw", "raw", "raw"),
#'     CV_total = c(10, 15, 12)
#' )
#' plot_CV_distr.df(cv_example, log_y_scale = FALSE)
#' @export
plot_CV_distr.df <- function(
    CV_df,
    plot_title = NULL,
    filename = NULL,
    theme = "classic",
    log_y_scale = TRUE,
    batch_col = NULL,
    value_col = c("auto", "CV_total", "CV_perBatch")
) {
    hide_single_x <- FALSE
    value_col <- match.arg(value_col)
    if (identical(value_col, "auto")) {
        if (!is.null(batch_col) && "CV_perBatch" %in% names(CV_df)) {
            value_col <- "CV_perBatch"
        } else {
            value_col <- "CV_total"
        }
    }
    if (!value_col %in% names(CV_df)) {
        stop(
            "Selected `value_col` ('",
            value_col,
            "') is not available in `CV_df`."
        )
    }

    if (identical(value_col, "CV_perBatch")) {
        if (is.null(batch_col) || !nzchar(batch_col)) {
            stop("Provide `batch_col` to plot per-batch CV.")
        }
        if (!batch_col %in% names(CV_df)) {
            stop("Batch column '", batch_col, "' was not found in `CV_df`.")
        }
        gg <- ggplot(CV_df, aes(x = !!sym(batch_col), y = !!sym(value_col))) +
            geom_boxplot()
        if ("Step" %in% names(CV_df)) {
            gg <- gg + facet_wrap(~Step, scales = "free_y")
        }
    } else if ("Step" %in% names(CV_df)) {
        gg <- ggplot(CV_df, aes(x = !!sym("Step"), y = !!sym(value_col))) +
            geom_boxplot()
    } else {
        gg <- ggplot(CV_df, aes(x = factor("all"), y = !!sym(value_col))) +
            geom_boxplot() +
            xlab(NULL)
        hide_single_x <- TRUE
    }
    if (!is.null(plot_title)) {
        gg <- gg + ggtitle(plot_title)
    }
    if (theme == "classic") {
        gg <- gg + theme_classic()
    }
    if (hide_single_x) {
        gg <- gg +
            theme(
                axis.text.x = element_blank(),
                axis.ticks.x = element_blank()
            )
    }
    if (log_y_scale) {
        gg <- gg + scale_y_log10()
    }
    if (!is.null(filename)) {
        ggsave(filename = filename, plot = gg)
    }
    return(gg)
}

#' Plot CV distribution to compare various steps of the analysis
#'
#' @inheritParams proBatch
#' @inheritParams transform_raw_data
#' @param df_long as in \code{df_long} for the rest of the package, but, when it
#' has entries for intensity, represented in \code{measure_col} for several
#' steps, e.g. raw, normalized, batch corrected data, as seen in column
#' \code{Step}, then multi-step CV comparison can be carried out.
#' @param biospecimen_id_col column in \code{sample_annotation}
#' with the ID of the biological sample; its technical replicates
#' share this ID.
#'  Tip: if such ID is absent, but can be defined from several columns, create
#'  new \code{biospecimen_id} column
#' @param unlog (logical) whether to back-transform log intensities to the
#'   original scale
#' @details
#' If `batch_col` is supplied and per-batch CV is available, `plot_CV_distr()`
#' plots `CV_perBatch` across batches. Otherwise it plots `CV_total`.
#'
#' @return \code{ggplot} object with the boxplot of CVs on one or several steps
#' @export
#'
#' @examples
#' data(
#'     list = c("example_sample_annotation", "example_proteome"),
#'     package = "proBatch"
#' )
#' CV_plot <- plot_CV_distr(example_proteome,
#'     sample_annotation = example_sample_annotation,
#'     measure_col = "Intensity", batch_col = "MS_batch",
#'     plot_title = NULL, filename = NULL, theme = "classic"
#' )
plot_CV_distr <- function(
    df_long,
    sample_annotation = NULL,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    measure_col = "Intensity",
    biospecimen_id_col = "EarTag",
    batch_col = NULL,
    unlog = TRUE,
    log_base = 2,
    offset = 1,
    plot_title = NULL,
    filename = NULL,
    theme = "classic",
    pbf_name = NULL
) {
    CV_df <- calculate_feature_CV(
        df_long = df_long,
        sample_annotation = sample_annotation,
        feature_id_col = feature_id_col,
        sample_id_col = sample_id_col,
        measure_col = measure_col,
        batch_col = batch_col,
        biospecimen_id_col = biospecimen_id_col,
        unlog = unlog,
        log_base = log_base,
        offset = offset,
        pbf_name = pbf_name
    )
    value_col_plot <- if (
        !is.null(batch_col) && "CV_perBatch" %in% names(CV_df)
    ) {
        "CV_perBatch"
    } else {
        "CV_total"
    }

    # keep only finite CV values - check, message, and filter
    if (any(!is.finite(CV_df[[value_col_plot]]))) {
        message(
            "Some CV values are not finite in ",
            value_col_plot,
            ", filtering them out - number of such rows: ",
            sum(!is.finite(CV_df[[value_col_plot]]))
        )
        CV_df <- CV_df %>%
            filter(is.finite(.data[[value_col_plot]]))
    }
    # Check if CV_df is empty
    if (nrow(CV_df) == 0) {
        stop("No features with sufficient measurements to calculate CV.")
    }

    gg <- plot_CV_distr.df(
        CV_df,
        plot_title = plot_title,
        filename = filename,
        theme = theme,
        batch_col = batch_col,
        value_col = value_col_plot
    )
    return(gg)
}
