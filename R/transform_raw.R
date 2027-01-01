#' Functions to log transform data before normalization and batch correction
#'
#' @inheritParams proBatch
#' @param log_base base of the logarithm for transformation
#' @param offset small positive number to prevent 0 conversion to \code{-Inf}
#' @param x Input object supplied to the generics (long data frame,
#'   matrix, or `ProBatchFeatures`).
#' @param pbf_name Assay name to transform when `x` is a `ProBatchFeatures`.
#' @param final_name Optional name for the stored assay
#'   produced by the S3 methods.
#' @param ... For `log_transform_dm.ProBatchFeatures()`, additional arguments
#'   forwarded to [pb_transform()]. The default matrix methods and
#'   `unlog_dm.ProBatchFeatures()` currently ignore additional arguments.
#'
#' @return `log_transform_df()` returns a data frame with `measure_col`
#'   log-transformed and the original values stored in
#'   `beforeLog_<measure_col>`. `unlog_df()` returns a data frame with
#'   `measure_col` restored to its pre-log scale and the prior values stored in
#'   `beforeUnLog_<measure_col>`. When `log_base = NULL`, these functions return
#'   the input unchanged. The default matrix methods return the transformed
#'   matrix. The `ProBatchFeatures` methods return the transformed
#'   `ProBatchFeatures` result produced by [pb_transform()].
#'
#' @examples
#' data(
#'     list = c("example_proteome", "example_proteome_matrix"),
#'     package = "proBatch"
#' )
#'
#' log_transformed_df <- log_transform_df(example_proteome)
#'
#' log_transformed_matrix <- log_transform_dm(example_proteome_matrix,
#'     log_base = 10, offset = 1
#' )
#' @name transform_raw_data
NULL

#' Log transformation of the data long format.
#' @rdname transform_raw_data
#' @export
log_transform_df <- function(
    df_long,
    log_base = 2,
    offset = 1,
    measure_col = "Intensity"
) {
    if (!is.null(log_base)) {
        df_long <- df_long %>%
            mutate(
                !!(paste("beforeLog", measure_col, sep = "_")) := !!(sym(
                    measure_col
                ))
            ) %>%
            mutate(
                !!(sym(measure_col)) := log(
                    !!(sym(measure_col)) + offset,
                    base = log_base
                )
            )
    } else {
        warning("Log base is NULL, returning the original data frame")
    }
    return(df_long)
}


#' Back-transformation of log intensities to the original scale (for
#' quantification tools that log-transform the data themselves)
#'
#' @export
#' @rdname transform_raw_data
#'
unlog_df <- function(
    df_long,
    log_base = 2,
    offset = 1,
    measure_col = "Intensity"
) {
    if (!is.null(log_base)) {
        df_long <- df_long %>%
            mutate(
                !!(paste("beforeUnLog", measure_col, sep = "_")) := !!(sym(
                    measure_col
                ))
            ) %>%
            mutate(
                !!(sym(measure_col)) := log_base^(!!sym(measure_col)) - offset
            )
    } else {
        warning("Log base is NULL, returning the original data frame")
    }
    return(df_long)
}

#' @export
#' @rdname transform_raw_data
#'
log_transform_dm <- function(x, ...) UseMethod("log_transform_dm")

#' Log transformation of the data matrix format.
#' @method log_transform_dm default
#' @export
#' @rdname transform_raw_data
log_transform_dm.default <- function(x, log_base = 2, offset = 1, ...) {
    data_matrix <- x
    if (!is.null(log_base)) {
        # Validate numeric data_matrix
        if (!is.numeric(data_matrix)) {
            stop("data_matrix must be numeric")
        }
        data_matrix_log <- log(data_matrix + offset, base = log_base)
    } else {
        warning("Log base is NULL, returning the original data matrix")
        data_matrix_log <- data_matrix
    }
    return(data_matrix_log)
}

.pb_run_single_step_transform <- function(
    object,
    pbf_name,
    step,
    fun,
    params,
    final_name = NULL,
    dots = list()
) {
    assay_name <- .pb_resolve_assay_for_input(
        object = object,
        pbf_name = pbf_name,
        inform_if_default = TRUE
    )

    call_args <- c(
        list(
            object = object,
            from = assay_name,
            steps = step,
            funs = list(fun),
            params_list = list(params),
            final_name = final_name
        ),
        dots
    )

    do.call(pb_transform, call_args)
}

#' @rdname transform_raw_data
#' @method log_transform_dm ProBatchFeatures
#' @export
log_transform_dm.ProBatchFeatures <- function(
    x,
    log_base = 2,
    offset = 1,
    pbf_name = NULL,
    final_name = NULL,
    ...
) {
    step <- if (!is.null(log_base) && log_base == 2 && offset == 1) {
        "log2"
    } else {
        "log"
    }
    .pb_run_single_step_transform(
        object = x,
        pbf_name = pbf_name,
        step = step,
        fun = log_transform_dm.default,
        params = list(log_base = log_base, offset = offset),
        final_name = final_name,
        dots = list(...)
    )
}

#' @export
#' @rdname transform_raw_data
#'
unlog_dm <- function(x, ...) UseMethod("unlog_dm")

#' @rdname transform_raw_data
#' @method unlog_dm default
#' @export
unlog_dm.default <- function(x, log_base = 2, offset = 1, ...) {
    data_matrix <- x
    if (!is.null(log_base)) {
        data_matrix_unlog <- log_base^(data_matrix) - offset
    } else {
        warning("Log base is NULL, returning the original data matrix")
        data_matrix_unlog <- data_matrix
    }
    return(data_matrix_unlog)
}

#' @rdname transform_raw_data
#' @method unlog_dm ProBatchFeatures
#' @export
unlog_dm.ProBatchFeatures <- function(
    x,
    log_base = 2,
    offset = 1,
    pbf_name = NULL,
    final_name = NULL,
    ...
) {
    .pb_run_single_step_transform(
        object = x,
        pbf_name = pbf_name,
        step = "unlog",
        fun = unlog_dm.default,
        params = list(log_base = log_base, offset = offset),
        final_name = final_name
    )
}
