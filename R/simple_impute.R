# Single-value imputation primitives --------------------------------------

.pb_impute_methods <- c("constant", "minimum")
.pb_impute_scopes <- c("feature", "sample", "global")
.pb_impute_cap_scopes <- c("sample", "global")

#' Impute missing values with one deterministic single-value rule
#'
#' Replaces `NA` with a constant or a fraction of an observed minimum,
#' optionally capped at an observed quantile. The registered proBatch steps
#' `"imputeConstant"` and `"imputeMinimum"` use this implementation without
#' random noise or fallback rules.
#'
#' @section Scale convention:
#' With `log_base = NULL`, the fill is `fraction * minimum`; a non-positive
#' minimum is an error. With `log_base = b`, the fill is
#' `minimum + log(fraction, base = b)`, so `log_base = 2` and
#' `fraction = 0.5` give `minimum - 1`. Quantile caps use the supplied scale.
#' Log bases must be greater than 1 so that a fraction below 1 lowers the
#' fill below the observed minimum on the supplied scale.
#'
#' @section Cap:
#' The effective fill is the smaller of the rule value and the
#' `cap_quantile`-quantile of observed values, computed per sample or
#' globally according to `cap_scope`. A cap requires `scope = "feature"`,
#' or `scope = "sample"` with `cap_scope = "global"`.
#'
#' @section Missing values:
#' Only `NA` is missing. `NaN` and infinite values cause errors reporting
#' their count and the first affected `feature/sample` pairs. A feature or
#' sample without observed values causes an error when its minimum or cap
#' is needed. The registered steps keep missing input and do not accept
#' `fill_the_missing`. Use `missing = "keep"` with [pb_apply_matrix_method()].
#'
#' @section Returned details:
#' With `details = TRUE`, a [pb_step_result()] contains the imputed matrix
#' in `data` and these additional results in `artifacts`, in order:
#' - `fill_values`: the uncapped rule values, named by feature for
#'   `scope = "feature"`, by sample for `scope = "sample"`, and one unnamed
#'   value for `scope = "global"` or `method = "constant"`;
#' - `caps`: named per sample for `cap_scope = "sample"`, one value for
#'   `cap_scope = "global"`, `NULL` without a cap;
#' - `imputed`: a logical matrix with the input dimensions and dimnames,
#'   `TRUE` where a value was filled;
#' - `n_imputed`: the number of imputed values;
#' - `settings`: the `method`, `value`, `scope`, `fraction`, `log_base`,
#'   `cap_quantile`, `cap_scope`, and `quantile_type`. Minimum-only settings
#'   are `NULL` for the constant rule; `value` is `NULL` for the minimum rule.
#'
#' Registered steps always return these details. [pb_transform()]
#' records the parameters and the processing history; [pb_step_artifacts()]
#' retrieves the details of a stored assay.
#'
#' @param data_matrix Numeric feature-by-sample matrix satisfying
#'   [pb_validate_matrix()]. `NA` is missing; `NaN` and infinite values are
#'   errors.
#' @param method `"constant"` or `"minimum"`. Partial names are rejected.
#' @param value One finite numeric value for `method = "constant"`;
#'   `NULL` for `method = "minimum"`.
#' @param scope Required for `method = "minimum"`, with no default:
#'   `"feature"` uses each feature's observed minimum, `"sample"` each
#'   sample's, and `"global"` the minimum of the whole matrix. Must be `NULL`
#'   for `method = "constant"`.
#' @param fraction Fraction of the minimum in `(0, 1]`; `0.5` gives the
#'   half-minimum and `1` the plain minimum. Ignored for
#'   `method = "constant"`.
#' @param log_base `NULL` for values on the original (not log) scale, or one
#'   finite log base greater than 1 for already log-transformed values. Only
#'   used with `method = "minimum"`.
#' @param cap_quantile Optional cap probability in `(0, 1)`, supplied together
#'   with `cap_scope`. Only used with `method = "minimum"`.
#' @param cap_scope `"sample"` or `"global"`, supplied together with
#'   `cap_quantile`.
#' @param quantile_type One integer in `1:9` passed to [stats::quantile()]
#'   for the cap. The default is R's type 7. Ignored for
#'   `method = "constant"`.
#' @param details One logical value. `FALSE` returns the imputed matrix;
#'   `TRUE` returns a [pb_step_result()] with the details described above.
#'
#' @return The imputed numeric matrix with unchanged observed values, dimnames,
#'   and order, or a [pb_step_result()] carrying it when `details = TRUE`.
#'   Complete input is returned with unchanged data. Integer inputs retain
#'   integer storage for integer fill values; other fill values can promote the
#'   result to double.
#' @references Noszka et al. (2023), doi:10.1038/s41467-023-42364-6, use
#'   feature half-minima with a sample 20% quantile cap. Hemmati et al. (2024),
#'   doi:10.1021/acs.jproteome.3c00771, use a whole-matrix quantile cap.
#' @seealso [pb_validate_missing_policy()], [handle_missing_values()],
#'   [pb_transform()], [pb_step_artifacts()]
#' @export
#' @md
#' @examples
#' raw <- matrix(
#'     c(4, NA, 10, 8, 2, NA, NA, 6, 20),
#'     nrow = 3,
#'     dimnames = list(c("f1", "f2", "f3"), c("s1", "s2", "s3"))
#' )
#' simple_impute_dm(raw, value = 0)
#' simple_impute_dm(raw, method = "minimum", scope = "feature")
#' simple_impute_dm(
#'     log2(raw),
#'     method = "minimum",
#'     scope = "feature",
#'     fraction = 0.5,
#'     log_base = 2,
#'     cap_quantile = 0.2,
#'     cap_scope = "sample"
#' )
#' result <- simple_impute_dm(
#'     raw,
#'     method = "minimum",
#'     scope = "sample",
#'     fraction = 1,
#'     details = TRUE
#' )
#' result$artifacts$fill_values
#'
#' pbf <- ProBatchFeatures(raw, name = "raw")
#' imputed <- pb_transform(
#'     pbf,
#'     from = "feature::raw",
#'     steps = "imputeMinimum",
#'     params_list = list(list(scope = "feature", fraction = 0.5))
#' )
#' pb_step_artifacts(imputed, "feature::imputeMinimum_on_raw")$fill_values
simple_impute_dm <- function(
    data_matrix,
    method = "constant",
    value = NULL,
    scope = NULL,
    fraction = 0.5,
    log_base = NULL,
    cap_quantile = NULL,
    cap_scope = NULL,
    quantile_type = 7,
    details = FALSE
) {
    method <- .pb_impute_choice(method, .pb_impute_methods, "method")
    if (!is.logical(details) || length(details) != 1L || is.na(details)) {
        stop("`details` must be one non-missing logical value.", call. = FALSE)
    }

    settings <- if (identical(method, "constant")) {
        .pb_impute_constant_settings(
            value = value,
            scope = scope,
            log_base = log_base,
            cap_quantile = cap_quantile,
            cap_scope = cap_scope
        )
    } else {
        .pb_impute_minimum_settings(
            value = value,
            scope = scope,
            fraction = fraction,
            log_base = log_base,
            cap_quantile = cap_quantile,
            cap_scope = cap_scope,
            quantile_type = quantile_type
        )
    }

    .pb_validate_matrix(data_matrix, "`data_matrix`")
    .pb_impute_reject_nonfinite(data_matrix)
    missing_mask <- is.na(data_matrix)

    rule <- if (identical(method, "constant")) {
        list(fill_values = settings$value, caps = NULL)
    } else {
        .pb_impute_minimum_rule(data_matrix, missing_mask, settings)
    }

    result <- data_matrix
    if (any(missing_mask)) {
        cells <- which(missing_mask, arr.ind = TRUE, useNames = FALSE)
        result[cells] <- .pb_impute_cell_fills(rule, settings, cells)
    }

    if (!details) {
        return(result)
    }
    pb_step_result(
        result,
        artifacts = list(
            fill_values = rule$fill_values,
            caps = rule$caps,
            imputed = missing_mask,
            n_imputed = sum(missing_mask),
            settings = settings
        )
    )
}

.pb_impute_choice <- function(value, choices, argument) {
    if (
        !is.character(value) ||
            !is.null(attributes(value)) ||
            length(value) != 1L ||
            is.na(value) ||
            !(value %in% choices)
    ) {
        stop(
            "`",
            argument,
            "` must be one of ",
            paste(sprintf('"%s"', choices), collapse = ", "),
            "; supply one character value without attributes.",
            call. = FALSE
        )
    }
    value
}

.pb_impute_number <- function(value, argument, requirement) {
    if (
        !is.numeric(value) ||
            length(value) != 1L ||
            is.na(value) ||
            !is.finite(value)
    ) {
        stop(
            "`",
            argument,
            "` must be one finite numeric value ",
            requirement,
            ".",
            call. = FALSE
        )
    }
    as.vector(value)
}

.pb_impute_only_minimum <- function(argument) {
    stop(
        "`",
        argument,
        "` is only valid when `method = \"minimum\"`.",
        call. = FALSE
    )
}

.pb_impute_constant_settings <- function(
    value,
    scope,
    log_base,
    cap_quantile,
    cap_scope
) {
    if (!is.null(scope)) {
        .pb_impute_only_minimum("scope")
    }
    if (!is.null(log_base)) {
        .pb_impute_only_minimum("log_base")
    }
    if (!is.null(cap_quantile) || !is.null(cap_scope)) {
        stop(
            "`cap_quantile` and `cap_scope` are only valid when ",
            "`method = \"minimum\"`.",
            call. = FALSE
        )
    }

    validated <- tryCatch(
        .pb_validate_missing_policy("fill", fill_value = value),
        error = function(condition) {
            stop(
                "`value` must be one finite, non-missing numeric value when ",
                "`method = \"constant\"`.",
                call. = FALSE
            )
        }
    )

    list(
        method = "constant",
        value = as.vector(validated$fill_value),
        scope = NULL,
        fraction = NULL,
        log_base = NULL,
        cap_quantile = NULL,
        cap_scope = NULL,
        quantile_type = NULL
    )
}

.pb_impute_minimum_settings <- function(
    value,
    scope,
    fraction,
    log_base,
    cap_quantile,
    cap_scope,
    quantile_type
) {
    if (!is.null(value)) {
        stop(
            "`value` is only valid when `method = \"constant\"`.",
            call. = FALSE
        )
    }
    if (is.null(scope)) {
        stop(
            "`scope` is required when `method = \"minimum\"`; use ",
            paste(sprintf('"%s"', .pb_impute_scopes), collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    scope <- .pb_impute_choice(scope, .pb_impute_scopes, "scope")

    fraction <- .pb_impute_number(fraction, "fraction", "in (0, 1]")
    if (fraction <= 0 || fraction > 1) {
        stop(
            "`fraction` must be one finite numeric value in (0, 1].",
            call. = FALSE
        )
    }

    if (!is.null(log_base)) {
        log_base <- .pb_impute_number(
            log_base,
            "log_base",
            "greater than 1, or NULL for values that are not log-transformed"
        )
        if (log_base <= 1) {
            stop(
                "`log_base` must be one finite numeric value greater than 1, ",
                "or NULL for values that are not log-transformed.",
                call. = FALSE
            )
        }
    }

    if (xor(is.null(cap_quantile), is.null(cap_scope))) {
        stop(
            "`cap_quantile` and `cap_scope` must be supplied together or ",
            "both left NULL.",
            call. = FALSE
        )
    }
    if (!is.null(cap_quantile)) {
        cap_quantile <- .pb_impute_number(
            cap_quantile,
            "cap_quantile",
            "in (0, 1)"
        )
        if (cap_quantile <= 0 || cap_quantile >= 1) {
            stop(
                "`cap_quantile` must be one finite numeric value in (0, 1).",
                call. = FALSE
            )
        }
        cap_scope <- .pb_impute_choice(
            cap_scope,
            .pb_impute_cap_scopes,
            "cap_scope"
        )
        if (
            identical(scope, "global") ||
                (identical(scope, "sample") && identical(cap_scope, "sample"))
        ) {
            stop(
                "A cap cannot bind for `scope = \"",
                scope,
                "\"` with `cap_scope = \"",
                cap_scope,
                "\"`: that minimum is never above the cap quantile. Use ",
                "`scope = \"feature\"`, or `scope = \"sample\"` with ",
                "`cap_scope = \"global\"`, or drop the cap.",
                call. = FALSE
            )
        }
    }

    if (
        !is.numeric(quantile_type) ||
            length(quantile_type) != 1L ||
            is.na(quantile_type) ||
            !is.finite(quantile_type) ||
            quantile_type != trunc(quantile_type) ||
            quantile_type < 1 ||
            quantile_type > 9
    ) {
        stop(
            "`quantile_type` must be one integer from 1 to 9.",
            call. = FALSE
        )
    }

    list(
        method = "minimum",
        value = NULL,
        scope = scope,
        fraction = fraction,
        log_base = log_base,
        cap_quantile = cap_quantile,
        cap_scope = cap_scope,
        quantile_type = as.integer(quantile_type)
    )
}

.pb_impute_cell_labels <- function(mask, data_matrix, limit = 5L) {
    cells <- utils::head(which(mask, arr.ind = TRUE, useNames = FALSE), limit)
    paste0(
        rownames(data_matrix)[cells[, 1L]],
        "/",
        colnames(data_matrix)[cells[, 2L]],
        collapse = ", "
    )
}

.pb_impute_reject_nonfinite <- function(data_matrix) {
    nan_mask <- is.nan(data_matrix)
    if (any(nan_mask)) {
        stop(
            "`data_matrix` contains ",
            sum(nan_mask),
            " NaN value(s); NaN is not treated as missing. First ",
            "feature/sample pair(s): ",
            .pb_impute_cell_labels(nan_mask, data_matrix),
            ".",
            call. = FALSE
        )
    }
    infinite_mask <- is.infinite(data_matrix)
    if (any(infinite_mask)) {
        stop(
            "`data_matrix` contains ",
            sum(infinite_mask),
            " infinite value(s). First feature/sample pair(s): ",
            .pb_impute_cell_labels(infinite_mask, data_matrix),
            ".",
            call. = FALSE
        )
    }
    invisible(data_matrix)
}

.pb_impute_require_observed <- function(counts, ids, axis) {
    empty <- counts == 0L
    if (any(empty)) {
        stop(
            sum(empty),
            " ",
            axis,
            "(s) have no observed value (first: ",
            paste(utils::head(ids[empty], 5L), collapse = ", "),
            "); the ",
            axis,
            " minimum or cap cannot be computed. Filter or drop them first.",
            call. = FALSE
        )
    }
    invisible(TRUE)
}

.pb_impute_minimum_rule <- function(data_matrix, missing_mask, settings) {
    observed <- !missing_mask
    feature_ids <- rownames(data_matrix)
    sample_ids <- colnames(data_matrix)

    if (identical(settings$scope, "feature")) {
        .pb_impute_require_observed(rowSums(observed), feature_ids, "feature")
    }
    if (
        identical(settings$scope, "sample") ||
            identical(settings$cap_scope, "sample")
    ) {
        .pb_impute_require_observed(colSums(observed), sample_ids, "sample")
    }
    if (!any(observed)) {
        stop(
            "`data_matrix` contains no observed values; no minimum can be ",
            "derived.",
            call. = FALSE
        )
    }

    minima <- switch(
        settings$scope,
        feature = stats::setNames(
            as.vector(matrixStats::rowMins(data_matrix, na.rm = TRUE)),
            feature_ids
        ),
        sample = stats::setNames(
            as.vector(matrixStats::colMins(data_matrix, na.rm = TRUE)),
            sample_ids
        ),
        global = min(data_matrix, na.rm = TRUE)
    )

    if (is.null(settings$log_base)) {
        nonpositive <- minima <= 0
        if (any(nonpositive)) {
            location <- if (identical(settings$scope, "global")) {
                paste0("the global minimum is ", format(minima))
            } else {
                paste0(
                    sum(nonpositive),
                    " ",
                    settings$scope,
                    "(s) have a non-positive minimum (first: ",
                    paste(
                        utils::head(names(minima)[nonpositive], 5L),
                        collapse = ", "
                    ),
                    ")"
                )
            }
            stop(
                "Minima on the original scale must be positive, but ",
                location,
                ". Set `log_base` for log-transformed values or check the ",
                "input.",
                call. = FALSE
            )
        }
        fill_values <- settings$fraction * minima
    } else {
        fill_values <- minima + log(settings$fraction, base = settings$log_base)
    }

    caps <- NULL
    if (identical(settings$cap_scope, "sample")) {
        caps <- vapply(
            seq_len(ncol(data_matrix)),
            function(column) {
                stats::quantile(
                    data_matrix[, column],
                    probs = settings$cap_quantile,
                    type = settings$quantile_type,
                    na.rm = TRUE,
                    names = FALSE
                )
            },
            numeric(1)
        )
        caps <- stats::setNames(caps, sample_ids)
    } else if (identical(settings$cap_scope, "global")) {
        caps <- stats::quantile(
            data_matrix,
            probs = settings$cap_quantile,
            type = settings$quantile_type,
            na.rm = TRUE,
            names = FALSE
        )
    }

    list(fill_values = fill_values, caps = caps)
}

.pb_impute_cell_fills <- function(rule, settings, cells) {
    fills <- if (identical(settings$method, "constant")) {
        rule$fill_values
    } else {
        switch(
            settings$scope,
            feature = unname(rule$fill_values)[cells[, 1L]],
            sample = unname(rule$fill_values)[cells[, 2L]],
            global = rule$fill_values
        )
    }
    if (identical(settings$cap_scope, "sample")) {
        fills <- pmin(fills, unname(rule$caps)[cells[, 2L]])
    } else if (identical(settings$cap_scope, "global")) {
        fills <- pmin(fills, rule$caps)
    }
    fills
}

# Registered Core steps -----------------------------------------------------

.pb_builtin_impute_constant_step <- function(m, value = NULL) {
    simple_impute_dm(
        m,
        method = "constant",
        value = value,
        details = TRUE
    )
}

.pb_builtin_impute_minimum_step <- function(
    m,
    scope = NULL,
    fraction = 0.5,
    log_base = NULL,
    cap_quantile = NULL,
    cap_scope = NULL,
    quantile_type = 7
) {
    simple_impute_dm(
        m,
        method = "minimum",
        scope = scope,
        fraction = fraction,
        log_base = log_base,
        cap_quantile = cap_quantile,
        cap_scope = cap_scope,
        quantile_type = quantile_type,
        details = TRUE
    )
}
