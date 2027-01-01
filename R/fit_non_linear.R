#' Fit a non-linear trend (currently only LOESS)
#'
#' @inheritParams proBatch
#' @param df_feature_batch data frame containing the response variable,
#' e.g. intensity, and the explanatory variable, e.g. run order, for a specific
#' feature (peptide) in a specific batch
#' @param feature_id the name of the feature, required for warnings
#' @param batch_id  the name of the batch, required for warnings
#' @param fit_func method name used for the fit. Currently only
#'   \code{"loess_regression"} is accepted.
#' @param optimize_span logical, whether to specify span or optimize it
#' (specific entirely for LOESS regression)
#' @param no_fit_imputed logical; when \code{TRUE}, exclude values identified
#'   by \code{qual_col == qual_value} from fitting. A matching quality column
#'   is then required.
#' @param min_measurements minimum number of consecutive samples without
#'   missing values required to fit a curve. Shorter stretches return an
#'   all-\code{NA} fit.
#'
#' @param ... additional parameters to be passed to the fitting function
#'
#' @return vector of fitted response values
#'
#' @examples
#' # Load necessary datasets
#' data(
#'     list = c("example_proteome", "example_sample_annotation"),
#'     package = "proBatch"
#' )
#'
#' test_peptide <- example_proteome$peptide_group_label[1]
#' selected_peptide <- example_proteome$peptide_group_label == test_peptide
#' df_selected <- example_proteome[selected_peptide, ]
#' selected_batch <- example_sample_annotation$MS_batch == "Batch_1"
#' batch_selected_df <- example_sample_annotation[selected_batch, ]
#' df_for_test <- merge(df_selected, batch_selected_df, by = "FullRunName")
#' fit_values <- fit_nonlinear(df_for_test)
#'
#' # no curve is fit if too many values are imputed (requantified)
#' test_peptide <- "10822_RPVGEEYASK_2"
#' selected_peptide <- example_proteome$peptide_group_label == test_peptide
#' df_selected <- example_proteome[selected_peptide, ]
#' selected_batch <- example_sample_annotation$MS_batch == "Batch_3"
#' batch_selected_df <- example_sample_annotation[selected_batch, ]
#' df_for_test <- merge(df_selected, batch_selected_df, by = "FullRunName")
#' fit_values <- fit_nonlinear(df_for_test, qual_value = TRUE)
#' all(is.na(fit_values))
#'
#' @export
#'
fit_nonlinear <- function(
    df_feature_batch,
    measure_col = "Intensity",
    order_col = "order",
    feature_id = NULL,
    batch_id = NULL,
    fit_func = "loess_regression",
    optimize_span = FALSE,
    no_fit_imputed = TRUE,
    qual_col = "m_score",
    qual_value = 2,
    min_measurements = 8,
    ...
) {
    df_feature_batch <- as.data.frame(df_feature_batch)

    x_all <- df_feature_batch[[order_col]]

    # Keep full-length response for consistent output length
    y_all <- df_feature_batch[[measure_col]]

    if (no_fit_imputed) {
        if (!is.null(qual_col) && (qual_col %in% names(df_feature_batch))) {
            warning(
                "Imputed-value column present; fitting only to measured (non-imputed) values."
            )
            imputed_values <- df_feature_batch[[qual_col]] == qual_value
            df_feature_batch[[measure_col]][imputed_values] <- NA
        } else {
            stop(
                "Imputed values should not be used, but no flag column specified."
            )
        }
    } else {
        if (!is.null(qual_col) && (qual_col %in% names(df_feature_batch))) {
            warning(
                "Imputed-value column present; fitting non-linear curve to imputed values as well. Are you sure?"
            )
        }
    }

    # Filter for fitting
    y_to_consider <- df_feature_batch[[measure_col]]
    missing_vals <- is.na(y_to_consider)
    x_to_fit <- x_all[!missing_vals]
    y_to_fit <- y_to_consider[!missing_vals]

    max_consec_meas <- rle_func(
        df_feature_batch,
        measure_col = measure_col,
        order_col = order_col
    )
    if (max_consec_meas >= min_measurements) {
        # fitting the curve
        # TODO: re-write in the functional programming
        # paradigm (e.g. arguments -
        #       function, x_all, y, x_to_fit)
        if (fit_func == "loess_regression") {
            if (!optimize_span) {
                fit_res <- loess_regression(
                    x_to_fit,
                    y_to_fit,
                    x_all,
                    y_all,
                    feature_id = feature_id,
                    batch_id = batch_id,
                    ...
                )
            } else {
                fit_res <- loess_regression_opt(
                    x_to_fit,
                    y_to_fit,
                    x_all,
                    y_all,
                    feature_id = feature_id,
                    batch_id = batch_id,
                    ...
                )
            }
        } else {
            stop(
                "Only loess regression fitting is available for current version"
            )
        }
    } else {
        warning(sprintf(
            "Curve fitting didn't have enough points to fit for feature %s in batch %s; returning NA values.",
            feature_id,
            batch_id
        ))
        fit_res <- rep(NA, length(y_all))
    }

    return(fit_res)
}

#' @importFrom stats predict loess
loess_regression <- function(
    x_to_fit,
    y,
    x_all,
    y_all,
    feature_id = NULL,
    batch_id = NULL,
    ...
) {
    loess_warning <- new.env(parent = emptyenv())
    fallback_fit <- rep(NA_real_, length(y_all))
    fit_range <- if (length(x_to_fit)) {
        range(x_to_fit, na.rm = TRUE)
    } else {
        c(NA_real_, NA_real_)
    }
    out <- tryCatch(
        withCallingHandlers(
            {
                fit <- loess(y ~ x_to_fit, surface = "direct", ...)
                pred <- predict(fit, newdata = data.frame(x_to_fit = x_all))
                if (all(is.finite(fit_range))) {
                    out_of_range <- !is.na(x_all) &
                        (x_all < fit_range[1L] | x_all > fit_range[2L])
                    pred[out_of_range] <- NA_real_
                }
                pred
            },
            warning = function(cond) {
                loess_warning$msg <- conditionMessage(cond)
                invokeRestart("muffleWarning")
            }
        ),
        error = function(cond) {
            message(sprintf(
                "Feature %s in batch %s could not be fit with LOESS:",
                feature_id,
                batch_id
            ))
            message(conditionMessage(cond))
            fallback_fit
        }
    )
    if (!is.null(loess_warning$msg)) {
        message(sprintf(
            "Feature %s in batch %s could not be fit with LOESS:",
            feature_id,
            batch_id
        ))
        message(loess_warning$msg)
        return(fallback_fit)
    }
    return(out)
}

# Curves of features that share their observed runs, one for each table (feature
# and batch) in `tables`, or NULL where fit_nonlinear() has to fit the curve.
# With only `span` and `degree` set, LOESS is linear in the intensities: one
# loess_regression() for each observed run, with 1 for that run and 0 for the
# others, gives the weights of the intensities in the curve of every feature.
.shared_loess_fits <- function(
    tables,
    measure_col,
    order_col,
    fit_func,
    qual_col,
    min_measurements,
    ...
) {
    fits <- vector("list", length(tables))
    linear <- identical(fit_func, "loess_regression") &&
        is.null(qual_col) &&
        sum(...names() %in% c("span", "degree")) == ...length()
    if (!linear || length(tables) < 2L) {
        return(fits)
    }
    # Plain numbers only: unlist() drops classes such as integer64
    plain <- vapply(tables[[1L]], is.vector, logical(1), mode = "numeric")
    if (sum(c(order_col, measure_col) %in% names(which(plain))) < 2L) {
        return(fits)
    }

    x <- unlist(lapply(tables, `[[`, order_col))
    y <- unlist(lapply(tables, `[[`, measure_col))
    size <- vapply(tables, nrow, integer(1))
    group <- rep(seq_along(tables), size)
    # Rows of each table in run order; tied runs keep the order of the rows
    rows <- split(order(group, x), group)
    runs <- lapply(rows, function(i) {
        c(x[i], is.na(y[i]) + 2 * is.infinite(y[i]))
    })
    fit <- stats::setNames(rep(NA_real_, length(y)), sequence(size))
    shared <- logical(length(tables))
    for (members in group_rows(group_by(tibble(runs = runs), runs))) {
        first <- members[[1L]]
        x_all <- x[rows[[first]]]
        y_all <- y[rows[[first]]]
        observed <- !is.na(y_all)
        x_to_fit <- x_all[observed]
        if (
            length(x_to_fit) < 2L ||
                length(members) <= length(x_to_fit) ||
                !all(is.finite(c(x_all, y_all[observed]))) ||
                !isTRUE(
                    rle_func(tables[[first]], measure_col, order_col) >=
                        min_measurements
                )
        ) {
            next
        }
        inside <- x_all >= min(x_to_fit) & x_all <= max(x_to_fit)
        smoother <- matrix(NA_real_, length(x_all), length(x_to_fit))
        for (run in seq_along(x_to_fit)) {
            unit <- as.numeric(seq_along(x_to_fit) == run)
            smoother[, run] <- suppressMessages(
                loess_regression(x_to_fit, unit, x_all, y_all, ...)
            )
            if (anyNA(smoother[inside, run])) {
                break
            }
        }
        # If the curve runs through all points, or is one polynomial for all
        # runs, the smoother applied twice changes nothing. Then rounding, and
        # with it the order of the rows, decides whether loess() warns.
        hat <- smoother[observed, ]
        if (anyNA(smoother[inside, ]) || isTRUE(all.equal(hat %*% hat, hat))) {
            next
        }
        at <- matrix(unlist(rows[members]), length(x_all))
        fit[at[inside, ]] <- smoother[inside, ] %*%
            matrix(y[at[observed, ]], length(x_to_fit))
        shared[members] <- TRUE
    }
    fits[shared] <- split(fit, group)[shared]
    fits
}

loess_regression_opt <- function(
    x_to_fit,
    y,
    x_all,
    y_all,
    feature_id = NULL,
    batch_id = NULL,
    kernel = "normal",
    bws = c(0.01, 0.5, 1, 1.5, 2, 5, 10),
    ...
) {
    loess_warning <- new.env(parent = emptyenv())
    fallback_fit <- rep(NA_real_, length(y_all))
    fit_range <- if (length(x_to_fit)) {
        range(x_to_fit, na.rm = TRUE)
    } else {
        c(NA_real_, NA_real_)
    }
    out <- tryCatch(
        withCallingHandlers(
            {
                bw <- optimise_bw(x_to_fit, y, kernel = kernel, bws = bws)
                degr_freedom <- optimise_df(x_to_fit, bw)
                fit <- loess(
                    y ~ x_to_fit,
                    enp.target = degr_freedom,
                    surface = "direct",
                    ...
                )
                pred <- predict(fit, newdata = data.frame(x_to_fit = x_all))
                if (all(is.finite(fit_range))) {
                    out_of_range <- !is.na(x_all) &
                        (x_all < fit_range[1L] | x_all > fit_range[2L])
                    pred[out_of_range] <- NA_real_
                }
                return(pred)
            },
            warning = function(cond) {
                loess_warning$msg <- conditionMessage(cond)
                invokeRestart("muffleWarning")
            }
        ),
        error = function(cond) {
            message(sprintf(
                "Feature %s in batch %s could not be fit with optimised LOESS:",
                feature_id,
                batch_id
            ))
            message(conditionMessage(cond))
            fallback_fit
        }
    )
    if (!is.null(loess_warning$msg)) {
        message(sprintf(
            "Feature %s in batch %s could not be fit with optimised LOESS:",
            feature_id,
            batch_id
        ))
        message(loess_warning$msg)
        return(fallback_fit)
    }
    return(out)
}

# Leave-one-out MSE for Nadaraya-Watson
loocv.nw <- function(x, y, bw = 1.5, kernel = "normal") {
    ## Help function to calculate leave-one-out regression values
    loo.reg.value.bw <- function(i, x, y, bw, kernel = kernel) {
        return(
            ksmooth(
                x[-i],
                y[-i],
                x.points = x[i],
                kernel = kernel,
                bandwidth = bw
            )$y
        )
    }
    ## Calculate LOO regression values using the help function above
    n <- max(length(x), length(y))
    loo.values.bw <- vapply(
        seq_len(n),
        FUN = loo.reg.value.bw,
        FUN.VALUE = numeric(1),
        x,
        y,
        bw,
        kernel
    )
    ## Calculate and return MSE
    return(mean((y - loo.values.bw)^2))
}

optimise_bw <- function(
    x,
    y,
    kernel = "normal",
    bws = c(0.01, 0.5, 1, 1.5, 2, 5, 10)
) {
    cv.nw_mult <- vapply(
        bws,
        FUN = function(bw) loocv.nw(x, y, bw, kernel),
        FUN.VALUE = numeric(1)
    )
    bw_best <- bws[which.min(cv.nw_mult)]
    return(bw_best)
}

reg.fcn.nw <- function(reg.x, reg.y, x, bw = 1.5) {
    ksmooth(reg.x, reg.y, x.points = x, kernel = "normal", bandwidth = bw)$y
}

optimise_df <- function(x, bw) {
    # find the best bandwidth
    n <- length(x)
    Id <- diag(n)
    S.nw <- matrix(0, n, n)
    for (j in seq_len(n)) {
        S.nw[, j] <- reg.fcn.nw(x, Id[, j], x, bw = bw)
    }
    df.nw <- sum(diag(S.nw))
    return(df.nw)
}

rle_func <- function(df, measure_col = "Intensity", order_col = "order") {
    ordered_measure <- df[[measure_col]][order(df[[order_col]])]
    rle_res <- rle(is.na(ordered_measure))
    non_na_lengths <- rle_res$lengths[!rle_res$values]
    if (length(non_na_lengths) == 0) {
        max_measured <- 0
    } else {
        max_measured <- max(non_na_lengths)
    }
    return(max_measured)
}
