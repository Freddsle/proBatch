#' Check which contrasts of a design can be estimated for each feature
#'
#' Reports rank and estimability from the observed values, without fitting a
#' response or changing the supplied model. A design that is not of full rank
#' can still allow some contrasts to be estimated. The result concerns the
#' supplied fixed design, not uncertainty, successful correction, or
#' identifiability of a latent model.
#'
#' @param design Finite sample-by-coefficient numeric matrix with unique IDs.
#'   Rows are aligned to the sample columns of `observed` by identifier.
#' @param observed Logical feature-by-sample matrix with unique IDs and no
#'   missing values. `TRUE` means an observed measurement with positive fitting
#'   weight. You have to build this matrix for your model.
#' @param contrasts `NULL`, or a named list of finite numeric coefficient
#'   vectors. Each vector is named by design columns; omitted weights are zero.
#' @return A list containing `policy`, `tolerance`, `design_columns`, `global`
#'   (`n_samples`, `n_columns`, `rank`, `full_rank`), and `features` (a data frame
#'   with `feature_id`, `n_observed`, `rank`, `full_rank`). `contrasts` is `NULL`
#'   or a list of `global` named logical values and a `features` logical matrix
#'   with features in rows and requested contrasts in columns.
#' @details Rank and estimability are tested with a relative tolerance of
#'   `1e-7`, after centering and scaling the design of all samples and that of
#'   each feature separately; `policy` names this version of the test.
#'   Centering requires a nonzero constant column, such as an intercept.
#'   `global` uses all samples, `features` only the samples with an observed
#'   value. Without observations, rank is zero and only zero contrasts are
#'   estimable. Results describe `observed` as supplied, for example before
#'   imputation. Values close to the tolerance, rounding, cancellation,
#'   underflow, and overflow can change the result when the design is rescaled,
#'   and a contrast outside the numerical range causes an error. A fitting
#'   function such as limma can determine a different rank.
#' @export
#' @md
#' @examples
#' # Two C/D/E batches; C is the reference condition.
#' design <- cbind(intercept = 1, D = rep(c(0, 1, 0), 2),
#'     E = rep(c(0, 0, 1), 2), batch2 = rep(c(0, 1), each = 3))
#' rownames(design) <- paste0("s", 1:6)
#' observed <- matrix(TRUE, 3, 6,
#'     dimnames = list(c("complete", "no_E", "no_C"), rownames(design)))
#' observed["no_E", c(3, 6)] <- FALSE
#' observed["no_C", c(1, 4)] <- FALSE
#' support <- pb_design_support(design, observed, list(D_C = c(D = 1)))
#' support$features # Both features with missing values have deficient rank.
#' support$contrasts$features # D-C remains estimable for no_E, but not no_C.
pb_design_support <- function(design, observed, contrasts = NULL) {
    if (!is.matrix(observed) || !is.logical(observed) ||
            any(dim(observed) == 0L) || anyNA(observed)) {
        stop("`observed` must be a nonempty logical matrix without NA.",
            call. = FALSE)
    }
    .pb_validate_identifiers(rownames(observed), "`observed` features")
    design <- pb_validate_design(design, colnames(observed))
    tolerance <- 1e-7
    contrast_matrix <- NULL
    if (!is.null(contrasts)) {
        if (!is.list(contrasts) || !length(contrasts)) {
            stop("`contrasts` must be NULL or a nonempty named list.",
                call. = FALSE)
        }
        .pb_validate_identifiers(names(contrasts), "`contrasts`")
        contrast_matrix <- matrix(0, ncol(design), length(contrasts),
            dimnames = list(colnames(design), names(contrasts)))
        for (i in seq_along(contrasts)) {
            value <- contrasts[[i]]
            if (!is.numeric(value) || !is.null(dim(value)) ||
                    any(!is.finite(value))) {
                stop("Each contrast must be a finite named numeric vector.",
                    call. = FALSE)
            }
            positions <- pb_match_identifiers(names(value), colnames(design),
                extras = "ignore")
            contrast_matrix[positions, i] <- value
        }
    }

    global <- .pb_design_support_pattern(design, contrast_matrix, tolerance)
    feature_rank <- integer(nrow(observed))
    estimable <- if (is.null(contrasts)) NULL else matrix(FALSE,
        nrow(observed), length(contrasts),
        dimnames = list(rownames(observed), names(contrasts)))
    patterns <- apply(observed, 1L, function(mask) {
        paste0(as.integer(mask), collapse = "")
    })
    for (rows in split(seq_len(nrow(observed)), patterns)) {
        mask <- observed[rows[[1L]], ]
        support <- if (all(mask)) global else .pb_design_support_pattern(
            design[mask, , drop = FALSE], contrast_matrix, tolerance)
        feature_rank[rows] <- support$rank
        if (!is.null(estimable)) {
            estimable[rows, ] <- rep(support$estimable, each = length(rows))
        }
    }
    list(
        policy = "observed-design-qr-v2",
        tolerance = tolerance,
        design_columns = colnames(design),
        global = list(n_samples = nrow(design), n_columns = ncol(design),
            rank = global$rank, full_rank = global$rank == ncol(design)),
        features = data.frame(feature_id = rownames(observed),
            n_observed = as.integer(rowSums(observed)), rank = feature_rank,
            full_rank = feature_rank == ncol(design), stringsAsFactors = FALSE),
        contrasts = if (is.null(contrasts)) NULL else list(
            global = stats::setNames(global$estimable, names(contrasts)),
            features = estimable)
    )
}

.pb_design_support_pattern <- function(design, contrasts, tolerance) {
    if (!nrow(design)) {
        return(list(rank = 0L, estimable = if (is.null(contrasts)) NULL else
            colSums(contrasts != 0) == 0L))
    }

    lower <- apply(design, 2L, min)
    upper <- apply(design, 2L, max)
    constant <- lower == upper
    anchor <- which(constant & lower != 0)[1L]
    center <- numeric(ncol(design))
    if (!is.na(anchor)) {
        # Subtract before scaling so large offsets do not hide small variation.
        # Halving the endpoints avoids overflow when their sum is too large.
        center <- lower / 2 + upper / 2
        center[constant] <- lower[constant]
        center[anchor] <- 0
    }
    centered <- sweep(design, 2L, center, "-")
    scale <- apply(abs(centered), 2L, max)
    scale[scale == 0] <- 1
    standardized <- sweep(centered, 2L, scale, "/")
    decomposition <- base::qr(standardized, tol = tolerance, LAPACK = FALSE)
    rank <- decomposition$rank
    estimable <- NULL
    if (!is.null(contrasts)) {
        if (rank == ncol(design)) {
            estimable <- rep(TRUE, ncol(contrasts))
        } else if (rank == 0L) {
            estimable <- colSums(contrasts != 0) == 0L
        } else {
            for (i in seq_len(ncol(contrasts))) {
                contrasts[, i] <- .pb_design_support_contrast(contrasts[, i],
                    center, scale, anchor, lower)
            }
            # Pivoted X = [X1, X1 A]. Its null space is spanned by [-A; I].
            R <- base::qr.R(decomposition)
            independent <- seq_len(rank)
            dependent <- seq.int(rank + 1L, ncol(design))
            A <- backsolve(R[independent, independent, drop = FALSE],
                R[independent, dependent, drop = FALSE])
            null_basis <- base::qr.Q(base::qr(
                rbind(-A, diag(length(dependent))), LAPACK = TRUE))
            pivoted <- contrasts[decomposition$pivot, , drop = FALSE]
            residual <- crossprod(null_basis, pivoted)
            estimable <- sqrt(colSums(residual^2)) <=
                tolerance * sqrt(colSums(pivoted^2))
        }
    }
    list(rank = rank, estimable = estimable)
}

.pb_design_support_contrast <- function(value, center, scale, anchor, lower) {
    if (!any(value != 0)) return(value)
    centered <- value
    shifted <- which(center != 0)
    if (length(shifted)) {
        centered[shifted] <- value[shifted] -
            center[shifted] * (value[anchor] / lower[anchor])
        if (any(!is.finite(centered))) {
            # Retry with a common scale to leave room for centering factors.
            # Keep direct arithmetic first so exact row-function contrasts
            # share the design's cancellation.
            value <- value / max(abs(value)) / max(1, abs(center))
            centered <- value
            centered[shifted] <- value[shifted] -
                center[shifted] * (value[anchor] / lower[anchor])
        }
    }
    if (any(!is.finite(centered)) || !any(centered != 0)) {
        stop("Contrast reparameterization exceeds numerical range.", call. = FALSE)
    }
    transformed <- centered / scale
    if (any(!is.finite(transformed)) ||
            any(centered != 0 & transformed == 0)) {
        # Only ratios matter. Log magnitudes avoid overflow/underflow before
        # the common normalization when column units span a very wide range.
        nonzero <- centered != 0
        magnitude <- log(abs(centered[nonzero])) - log(scale[nonzero])
        transformed <- numeric(length(value))
        transformed[nonzero] <- sign(centered[nonzero]) *
            exp(magnitude - max(magnitude))
    }
    transformed / max(abs(transformed))
}

#' Validate batch/design annotations
#'
#' @inheritParams proBatch
#' @param condition_col optional column in \code{sample_annotation} indicating
#'   the primary biological condition.
#' @param covariates optional character vector of additional covariate columns.
#' @param strict logical; when \code{TRUE}, stop on validation errors.
#'
#' @return A list with \code{errors}, \code{warnings}, and \code{summary}. The
#'   object has class \code{"pb_design_check"}.
#' @export
#'
#' @examples
#' data("example_ecoli_data", package = "proBatch")
#' meta <- example_ecoli_data$all_metadata
#' validate_batch_design(
#'     meta,
#'     batch_col = "Lab",
#'     condition_col = "Condition",
#'     sample_id_col = "Run",
#'     strict = FALSE
#' )
validate_batch_design <- function(
    sample_annotation,
    batch_col,
    condition_col = NULL,
    covariates = NULL,
    sample_id_col = NULL,
    strict = TRUE
) {
    if (!is.data.frame(sample_annotation)) {
        stop("sample_annotation must be a data.frame.")
    }
    if (is.null(batch_col) || !nzchar(batch_col)) {
        stop("`batch_col` must be provided.")
    }

    sample_annotation <- as.data.frame(sample_annotation)

    errors <- character()
    warnings <- character()

    design_cols <- .pb_design_collect_cols(
        batch_col = batch_col,
        condition_col = condition_col,
        covariates = covariates
    )

    missing_cols <- setdiff(design_cols, names(sample_annotation))
    if (length(missing_cols)) {
        errors <- c(
            errors,
            sprintf(
                "Missing columns in sample_annotation: %s",
                paste(missing_cols, collapse = ", ")
            )
        )
    }

    id_source <- NULL
    if (!is.null(sample_id_col)) {
        if (!(sample_id_col %in% names(sample_annotation))) {
            errors <- c(
                errors,
                sprintf(
                    "Sample ID column '%s' not found in sample_annotation.",
                    sample_id_col
                )
            )
        } else {
            id_source <- sample_id_col
            ids <- sample_annotation[[sample_id_col]]
            if (anyNA(ids) || any(!nzchar(as.character(ids)))) {
                errors <- c(
                    errors,
                    "Sample ID column contains NA/empty values."
                )
            }
            if (any(duplicated(ids))) {
                errors <- c(
                    errors,
                    "Duplicated sample IDs detected in sample_id_col."
                )
            }
        }
    } else if (!is.null(rownames(sample_annotation))) {
        if (.pb_has_default_rownames(sample_annotation)) {
            warnings <- c(
                warnings,
                "Sample annotation rownames look like defaults (1..n); provide sample_id_col for ID checks."
            )
        } else {
            ids <- rownames(sample_annotation)
            if (anyNA(ids) || any(!nzchar(as.character(ids)))) {
                errors <- c(
                    errors,
                    "Sample annotation rownames contain NA/empty values."
                )
            }
            if (any(duplicated(ids))) {
                errors <- c(
                    errors,
                    "Duplicated sample IDs detected in sample_annotation rownames."
                )
            }
            id_source <- "rownames"
        }
    } else {
        warnings <- c(
            warnings,
            "No sample_id_col or rownames provided; skipping sample ID duplication checks."
        )
    }

    present_cols <- intersect(design_cols, names(sample_annotation))
    for (col in present_cols) {
        values <- sample_annotation[[col]]
        if (anyNA(values)) {
            errors <- c(
                errors,
                sprintf("Column '%s' contains missing values.", col)
            )
        }

        if (is.character(values)) {
            warnings <- c(
                warnings,
                sprintf(
                    "Column '%s' is character; consider converting to factor for consistent coding.",
                    col
                )
            )
        }

        if (is.numeric(values)) {
            n_unique <- length(unique(values[!is.na(values)]))
            if (n_unique <= 10 || n_unique < 0.1 * nrow(sample_annotation)) {
                warnings <- c(
                    warnings,
                    sprintf(
                        "%s column has very few values, but is numeric-like; should it be treated as factor?",
                        col
                    )
                )
            }
        }

        if (is.factor(values)) {
            level_counts <- table(values, useNA = "no")
            empty_levels <- names(level_counts)[level_counts == 0]
            if (length(empty_levels)) {
                warnings <- c(
                    warnings,
                    sprintf(
                        "Column '%s' has unused/empty factor levels: %s",
                        col,
                        paste(empty_levels, collapse = ", ")
                    )
                )
            }
            trimmed <- trimws(levels(values))
            if (any(trimmed != levels(values))) {
                warnings <- c(
                    warnings,
                    sprintf(
                        "Column '%s' has factor levels with leading/trailing spaces.",
                        col
                    )
                )
            }
        } else if (is.character(values)) {
            trimmed_vals <- trimws(values)
            if (any(trimmed_vals != values, na.rm = TRUE)) {
                warnings <- c(
                    warnings,
                    sprintf(
                        "Column '%s' has values with leading/trailing spaces.",
                        col
                    )
                )
            }
        }
    }

    if (batch_col %in% names(sample_annotation)) {
        batch_values <- sample_annotation[[batch_col]]
        batch_counts <- table(batch_values, useNA = "no")
        singletons <- names(batch_counts)[batch_counts == 1]
        if (length(singletons)) {
            warnings <- c(
                warnings,
                sprintf(
                    "Single-sample batches detected in '%s': %s",
                    batch_col,
                    paste(singletons, collapse = ", ")
                )
            )
        }

        if (
            !is.null(condition_col) &&
                condition_col %in%
                    names(sample_annotation)
        ) {
            idx <- !is.na(batch_values) &
                !is.na(sample_annotation[[condition_col]])
            if (any(idx)) {
                condition_values <- sample_annotation[[condition_col]][idx]
                batch_values_idx <- batch_values[idx]

                nested <- .pb_is_nested(
                    child = batch_values_idx,
                    parent = condition_values
                )
                if (nested) {
                    warnings <- c(
                        warnings,
                        sprintf(
                            "Batches appear nested within condition '%s'.",
                            condition_col
                        )
                    )
                }

                tab <- table(batch_values_idx, condition_values, useNA = "no")
                batch_conditions <- rowSums(tab > 0)
                condition_batches <- colSums(tab > 0)

                if (any(condition_batches <= 1)) {
                    warnings <- c(
                        warnings,
                        sprintf(
                            "Some condition levels occur in only one batch (possible confounding of '%s' with '%s').",
                            condition_col,
                            batch_col
                        )
                    )
                }
                if (any(batch_conditions <= 1)) {
                    warnings <- c(
                        warnings,
                        sprintf(
                            "Some batches contain only one condition level (possible nesting of '%s' within '%s').",
                            batch_col,
                            condition_col
                        )
                    )
                }
                if (all(condition_batches == 1) && all(batch_conditions == 1)) {
                    errors <- c(
                        errors,
                        sprintf(
                            "Condition '%s' and batch '%s' are completely confounded (one-to-one mapping).",
                            condition_col,
                            batch_col
                        )
                    )
                }
            }
        }
    }

    summary <- list(
        n_samples = nrow(sample_annotation),
        batch_col = batch_col,
        condition_col = condition_col,
        covariates = covariates,
        n_batches = if (batch_col %in% names(sample_annotation)) {
            length(
                unique(
                    sample_annotation[[batch_col]][
                        !is.na(sample_annotation[[batch_col]])
                    ]
                )
            )
        } else {
            NA_integer_
        },
        n_conditions = if (
            !is.null(condition_col) &&
                condition_col %in%
                    names(sample_annotation)
        ) {
            length(
                unique(
                    sample_annotation[[condition_col]][
                        !is.na(sample_annotation[[condition_col]])
                    ]
                )
            )
        } else {
            NA_integer_
        },
        sample_id_source = id_source,
        missing_columns = missing_cols
    )

    out <- list(
        errors = unique(errors),
        warnings = unique(warnings),
        summary = summary
    )
    class(out) <- "pb_design_check"

    if (isTRUE(strict) && length(out$errors)) {
        msg <- paste(
            "Design validation failed with the following errors:",
            paste(sprintf("- %s", out$errors), collapse = "\n"),
            sep = "\n"
        )
        stop(msg, call. = FALSE)
    }

    out
}

#' Summarise design matrix structure
#'
#' @inheritParams proBatch
#' @param condition_col optional column in \code{sample_annotation} indicating
#'   the primary biological condition.
#' @param covariates optional character vector of additional covariate columns.
#' @param add_intercept logical; include intercept in the design matrix.
#'
#' @return A list with design diagnostics: \code{design_matrix_dim},
#'   \code{rank}, \code{deficiency} (number of coefficients that cannot be
#'   estimated), \code{kappa} (condition number), \code{aliased_terms},
#'   \code{flagged_covariates}, and \code{notes}. The object has class
#'   \code{"pb_design_summary"}.
#' @export
#'
#' @examples
#' data("example_ecoli_data", package = "proBatch")
#' meta <- example_ecoli_data$all_metadata
#' summarize_design(
#'     meta,
#'     batch_col = "Lab",
#'     condition_col = "Condition",
#'     add_intercept = TRUE
#' )
summarize_design <- function(
    sample_annotation,
    batch_col,
    condition_col = NULL,
    covariates = NULL,
    add_intercept = TRUE
) {
    if (!is.data.frame(sample_annotation)) {
        stop("sample_annotation must be a data.frame.")
    }
    if (is.null(batch_col) || !nzchar(batch_col)) {
        stop("`batch_col` must be provided.")
    }

    sample_annotation <- as.data.frame(sample_annotation)
    design_cols <- .pb_design_collect_cols(
        batch_col = batch_col,
        condition_col = condition_col,
        covariates = covariates
    )

    missing_cols <- setdiff(design_cols, names(sample_annotation))
    if (length(missing_cols)) {
        stop(sprintf(
            "Missing columns in sample_annotation: %s",
            paste(missing_cols, collapse = ", ")
        ))
    }

    design_df <- sample_annotation[, design_cols, drop = FALSE]
    complete_idx <- stats::complete.cases(design_df)
    notes <- character()
    if (any(!complete_idx)) {
        notes <- c(
            notes,
            sprintf(
                "Dropped %d samples with missing values in design variables.",
                sum(!complete_idx)
            )
        )
        design_df <- design_df[complete_idx, , drop = FALSE]
    }
    if (!nrow(design_df)) {
        stop(
            "No samples remain after removing missing values from design variables."
        )
    }

    # Drop non-informative terms (single observed level/value), which would
    # otherwise trigger model.matrix contrast errors for factors.
    n_observed_levels <- vapply(
        design_df,
        function(x) {
            x <- x[!is.na(x)]
            if (!length(x)) {
                return(0L)
            }
            if (is.factor(x)) {
                x <- droplevels(x)
            }
            length(unique(x))
        },
        integer(1)
    )

    dropped_terms <- names(n_observed_levels)[n_observed_levels < 2L]
    if (length(dropped_terms)) {
        notes <- c(
            notes,
            sprintf(
                "Dropped non-informative design terms (<2 observed levels/values): %s.",
                paste(dropped_terms, collapse = ", ")
            )
        )
        design_df <-
            design_df[, setdiff(names(design_df), dropped_terms), drop = FALSE]
    }

    if (!ncol(design_df)) {
        if (!isTRUE(add_intercept)) {
            stop(
                "No informative design terms remain after filtering (<2 observed levels/values) and add_intercept = FALSE."
            )
        }
        design_formula <- stats::as.formula("~ 1")
    } else {
        design_formula <- stats::reformulate(
            termlabels = names(design_df),
            response = NULL,
            intercept = isTRUE(add_intercept)
        )
    }
    design_matrix <- stats::model.matrix(design_formula, data = design_df)

    qr_obj <- base::qr(design_matrix)
    rank <- qr_obj$rank
    deficiency <- ncol(design_matrix) - rank
    aliased_terms <- character()
    if (deficiency > 0) {
        aliased_idx <- qr_obj$pivot[(rank + 1):ncol(design_matrix)]
        aliased_terms <- colnames(design_matrix)[aliased_idx]
        notes <- c(notes, "Rank deficiency detected; aliased terms reported.")
    }

    kappa_value <- tryCatch(
        base::kappa(design_matrix),
        error = function(e) NA_real_
    )
    if (!is.na(kappa_value) && is.finite(kappa_value) && kappa_value > 30) {
        notes <- c(
            notes,
            "High condition number indicates potential collinearity."
        )
    }

    flagged_covariates <- list()

    numeric_cols <- names(design_df)[vapply(design_df, is.numeric, logical(1))]
    high_corr_pairs <- data.frame()
    if (length(numeric_cols) >= 2) {
        cor_mat <- stats::cor(
            design_df[, numeric_cols, drop = FALSE],
            use = "pairwise.complete.obs"
        )
        cor_mat[lower.tri(cor_mat, diag = TRUE)] <- NA_real_
        idx <- which(abs(cor_mat) >= 0.9, arr.ind = TRUE)
        if (nrow(idx)) {
            high_corr_pairs <- data.frame(
                var1 = rownames(cor_mat)[idx[, 1]],
                var2 = colnames(cor_mat)[idx[, 2]],
                correlation = cor_mat[idx],
                stringsAsFactors = FALSE
            )
        }
    }

    factor_cols <- names(design_df)[vapply(
        design_df,
        function(x) {
            is.factor(x) || is.character(x)
        },
        logical(1)
    )]

    rare_levels <- data.frame()
    for (col in factor_cols) {
        f <- as.factor(design_df[[col]])
        counts <- table(f, useNA = "no")
        rare <- counts[counts <= 1]
        if (length(rare)) {
            rare_levels <- rbind(
                rare_levels,
                data.frame(
                    variable = col,
                    level = names(rare),
                    n = as.integer(rare),
                    stringsAsFactors = FALSE
                )
            )
        }
    }

    sparse_cells <- data.frame()
    near_separation <- data.frame()
    if (length(factor_cols) >= 2) {
        pairs <- utils::combn(factor_cols, 2, simplify = FALSE)
        for (pair in pairs) {
            f1 <- as.factor(design_df[[pair[1]]])
            f2 <- as.factor(design_df[[pair[2]]])
            tab <- table(f1, f2, useNA = "no")
            zero_cells <- sum(tab == 0)
            if (zero_cells > 0) {
                sparse_cells <- rbind(
                    sparse_cells,
                    data.frame(
                        var1 = pair[1],
                        var2 = pair[2],
                        zero_cells = zero_cells,
                        total_cells = length(tab),
                        zero_fraction = zero_cells / length(tab),
                        stringsAsFactors = FALSE
                    )
                )
            }
            row_nonzero <- rowSums(tab > 0)
            col_nonzero <- colSums(tab > 0)
            if (any(row_nonzero <= 1) || any(col_nonzero <= 1)) {
                near_separation <- rbind(
                    near_separation,
                    data.frame(
                        var1 = pair[1],
                        var2 = pair[2],
                        stringsAsFactors = FALSE
                    )
                )
            }
        }
    }

    flagged_covariates$high_correlations <- high_corr_pairs
    flagged_covariates$rare_levels <- rare_levels
    flagged_covariates$sparse_cells <- sparse_cells
    flagged_covariates$near_separation <- near_separation

    out <- list(
        design_matrix_dim = c(
            n_samples = nrow(design_matrix),
            n_terms = ncol(design_matrix)
        ),
        rank = rank,
        deficiency = deficiency,
        kappa = kappa_value,
        aliased_terms = aliased_terms,
        flagged_covariates = flagged_covariates,
        notes = unique(notes)
    )
    class(out) <- "pb_design_summary"
    out
}

#' Detect nested batch variables
#'
#' @param sample_annotation data frame with sample annotations.
#' @param batch_cols character vector with two or more batch variables.
#'
#' @return A list with \code{adjacency}, a matrix that marks which batch
#'   variable (column) is nested in which (row); \code{edges}, the same pairs as
#'   a table; \code{equivalent}, variables that define identical groups;
#'   \code{ordering}, all variables, each after those it is nested in
#'   (\code{NULL} if there is no such order); and \code{suggestion}. The object
#'   has class \code{"pb_nested_batches"}.
#' @export
#'
#' @examples
#' data("example_ecoli_data", package = "proBatch")
#' meta <- example_ecoli_data$all_metadata
#' detect_nested_batches(meta, batch_cols = c("Lab", "Condition"))
detect_nested_batches <- function(sample_annotation, batch_cols) {
    if (!is.data.frame(sample_annotation)) {
        stop("sample_annotation must be a data.frame.")
    }
    if (is.null(batch_cols) || length(batch_cols) < 2) {
        stop("`batch_cols` must contain at least two column names.")
    }

    sample_annotation <- as.data.frame(sample_annotation)
    missing_cols <- setdiff(batch_cols, names(sample_annotation))
    if (length(missing_cols)) {
        stop(sprintf(
            "Missing columns in sample_annotation: %s",
            paste(missing_cols, collapse = ", ")
        ))
    }

    batch_cols <- unique(batch_cols)
    n <- length(batch_cols)
    adjacency <- matrix(
        FALSE,
        nrow = n,
        ncol = n,
        dimnames = list(batch_cols, batch_cols)
    )

    edges <- data.frame(
        parent = character(),
        child = character(),
        stringsAsFactors = FALSE
    )
    equivalent <- list()

    for (i in seq_len(n - 1)) {
        for (j in (i + 1):n) {
            col_a <- batch_cols[i]
            col_b <- batch_cols[j]
            idx <- !is.na(sample_annotation[[col_a]]) &
                !is.na(sample_annotation[[col_b]])
            if (!any(idx)) {
                next
            }

            a_in_b <- .pb_is_nested(
                child = sample_annotation[[col_a]][idx],
                parent = sample_annotation[[col_b]][idx]
            )
            b_in_a <- .pb_is_nested(
                child = sample_annotation[[col_b]][idx],
                parent = sample_annotation[[col_a]][idx]
            )

            if (a_in_b && b_in_a) {
                equivalent[[length(equivalent) + 1]] <- c(col_a, col_b)
                next
            }

            if (a_in_b) {
                adjacency[col_b, col_a] <- TRUE
                edges <- rbind(
                    edges,
                    data.frame(
                        parent = col_b,
                        child = col_a,
                        stringsAsFactors = FALSE
                    )
                )
            }
            if (b_in_a) {
                adjacency[col_a, col_b] <- TRUE
                edges <- rbind(
                    edges,
                    data.frame(
                        parent = col_a,
                        child = col_b,
                        stringsAsFactors = FALSE
                    )
                )
            }
        }
    }

    ordering <- .pb_toposort(adjacency)
    suggestion <- .pb_nested_suggestion(adjacency, equivalent = equivalent)

    out <- list(
        adjacency = adjacency,
        edges = edges,
        equivalent = equivalent,
        ordering = ordering,
        suggestion = suggestion
    )
    class(out) <- "pb_nested_batches"
    out
}

#' Detect outlier samples in PCA space
#'
#' @inheritParams proBatch
#' @param sample_annotation optional sample annotation data frame.
#' @param pbf_name Assay name used when `data_matrix` is a `ProBatchFeatures`
#'   object. If `NULL`, [pb_current_assay()] is used.
#' @param batch_col optional batch column to report per-batch summaries.
#' @param n_pcs number of principal components to use.
#' @param center logical; center variables before PCA.
#' @param scale. logical; scale variables before PCA.
#' @param robust logical; use robust covariance via \code{MASS::cov.rob}. If
#'   robust estimation flags multiple batches as complete outliers, the
#'   function falls back to classical covariance.
#' @param cutoff probability for the chi-square cutoff used to flag outliers.
#'
#' @return A data frame with \code{sample_id}, \code{batch} (if provided),
#'   \code{mdist}, and \code{is_outlier}. Attributes include \code{cutoff},
#'   \code{df}, \code{mdist_cutoff}, and \code{outlier_mode}. The object has
#'   class \code{"pb_outliers"}. When \code{batch_col} is supplied, the
#'   \code{batch_summary} attribute contains per-batch outlier counts and
#'   percentages.
#' @export
#'
#' @examples
#' data("example_ecoli_data", package = "proBatch")
#' meta <- example_ecoli_data$all_metadata
#' dm <- as.matrix(example_ecoli_data$all_protein_groups)[1:100, ]
#' outliers <- detect_outlier_samples(
#'     dm,
#'     sample_annotation = meta,
#'     batch_col = "Lab",
#'     n_pcs = 5
#' )
detect_outlier_samples <- function(
    data_matrix,
    sample_annotation = NULL,
    batch_col = NULL,
    n_pcs = 10,
    center = TRUE,
    scale. = TRUE,
    robust = TRUE,
    cutoff = 0.99,
    pbf_name = NULL
) {
    if (is(data_matrix, "ProBatchFeatures")) {
        resolved <- .pb_resolve_sample_input(
            data_matrix = data_matrix,
            sample_annotation = sample_annotation,
            sample_id_col = "FullRunName",
            pbf_name = pbf_name
        )
        data_matrix <- resolved$data_matrix
        sample_annotation <- resolved$sample_annotation
    }

    if (is.null(data_matrix)) {
        stop("data_matrix must be provided.")
    }
    data_matrix <- .pb_matrix_for_pca(data_matrix)

    sample_ids <- colnames(data_matrix)
    if (is.null(sample_ids)) {
        stop("data_matrix must have column names for sample IDs.")
    }

    if (!is.numeric(n_pcs) || length(n_pcs) != 1 || n_pcs < 1) {
        stop("`n_pcs` must be a positive integer.")
    }
    if (
        !is.numeric(cutoff) || length(cutoff) != 1 || cutoff <= 0 || cutoff >= 1
    ) {
        stop("`cutoff` must be between 0 and 1.")
    }

    scores_info <- .pb_pca_scores(
        data_matrix = data_matrix,
        n_pcs = n_pcs,
        center = center,
        scale. = scale.
    )
    scores <- scores_info$scores
    n_pcs <- scores_info$n_pcs

    fit <- .pb_outlier_fit(
        scores = scores,
        n_pcs = n_pcs,
        robust = robust,
        cutoff = cutoff
    )
    mdist <- fit$mdist
    is_outlier <- fit$is_outlier
    mdist_cutoff <- fit$mdist_cutoff
    outlier_mode <- if (isTRUE(fit$used_robust)) "robust" else "classical"

    out <- data.frame(
        sample_id = sample_ids,
        mdist = mdist,
        is_outlier = is_outlier,
        stringsAsFactors = FALSE
    )

    if (!is.null(batch_col) && !is.null(sample_annotation)) {
        annotation <- .pb_align_annotation_to_matrix(
            sample_annotation = sample_annotation,
            sample_ids = sample_ids
        )
        if (!(batch_col %in% names(annotation))) {
            stop(
                sprintf(
                    "batch_col '%s' not found in sample_annotation.",
                    batch_col
                )
            )
        }
        out$batch <- annotation[[batch_col]]
        out <-
            out[, c("sample_id", "batch", "mdist", "is_outlier"), drop = FALSE]
        batch_summary <- .pb_outlier_batch_summary(out)
        if (
            isTRUE(fit$used_robust) &&
                .pb_has_pathological_outlier_batches(batch_summary)
        ) {
            fit <- .pb_outlier_fit(
                scores = scores,
                n_pcs = n_pcs,
                robust = FALSE,
                cutoff = cutoff
            )
            out$mdist <- fit$mdist
            out$is_outlier <- fit$is_outlier
            mdist_cutoff <- fit$mdist_cutoff
            batch_summary <- .pb_outlier_batch_summary(out)
            outlier_mode <- "classical_fallback"
            warning(
                "Robust covariance flagged multiple batches as complete outliers; ",
                "falling back to classical covariance (robust = FALSE)."
            )
        }
        attr(out, "batch_summary") <- batch_summary
    }

    attr(out, "cutoff") <- cutoff
    attr(out, "df") <- n_pcs
    attr(out, "mdist_cutoff") <- mdist_cutoff
    attr(out, "outlier_mode") <- outlier_mode
    class(out) <- c("pb_outliers", "data.frame")
    out
}

#' Detect sub-batches within batches
#'
#' @inheritParams proBatch
#' @param n_pcs number of principal components to use.
#' @param method clustering method; \code{"hclust"} or \code{"kmeans"}.
#' @param k_max maximum number of clusters to evaluate per batch.
#' @param pbf_name Assay name used when `data_matrix` is a `ProBatchFeatures`
#'   object. If `NULL`, [pb_current_assay()] is used.
#'
#' @return A list with per-sample assignments, per-batch summaries, and
#'   suggestions. The object has class \code{"pb_subbatches"}.
#' @details The function does not adjust for biological covariates, so groups
#'   such as the Glu and Pyr conditions in [`example_ecoli_data`] can appear as
#'   sub-batches. Check sub-batches against the biological annotation, or run
#'   the function separately for each biological group.
#' @export
#' @md
#'
#' @examples
#' data("example_ecoli_data", package = "proBatch")
#' meta <- example_ecoli_data$all_metadata
#' dm <- as.matrix(example_ecoli_data$all_protein_groups)[1:200, ]
#' subbatches <- subbatch_detection(
#'     dm,
#'     sample_annotation = meta,
#'     batch_col = "Lab",
#'     n_pcs = 5,
#'     method = "kmeans",
#'     k_max = 4
#' )
subbatch_detection <- function(
    data_matrix,
    sample_annotation,
    batch_col,
    n_pcs = 10,
    method = c("hclust", "kmeans"),
    k_max = 6,
    pbf_name = NULL
) {
    sample_annotation_missing <- missing(sample_annotation)

    if (is(data_matrix, "ProBatchFeatures")) {
        object <- data_matrix
        assay_name <- .pb_resolve_assay_for_input(
            object = object,
            pbf_name = pbf_name
        )
        data_matrix <- pb_assay_matrix(object, assay = assay_name)
        if (sample_annotation_missing || is.null(sample_annotation)) {
            sample_annotation <- .pb_default_sample_annotation(
                object = object,
                sample_annotation = NULL,
                sample_id_col = "FullRunName",
                sample_ids = colnames(data_matrix)
            )
        }
    } else if (sample_annotation_missing) {
        stop("sample_annotation must be a data.frame.")
    }

    if (!is.data.frame(sample_annotation)) {
        stop("sample_annotation must be a data.frame.")
    }
    if (is.null(batch_col) || !nzchar(batch_col)) {
        stop("`batch_col` must be provided.")
    }
    if (!is.numeric(k_max) || length(k_max) != 1 || k_max < 2) {
        stop("`k_max` must be an integer >= 2.")
    }
    method <- match.arg(method)

    data_matrix <- .pb_matrix_for_pca(data_matrix)
    sample_ids <- colnames(data_matrix)
    if (is.null(sample_ids)) {
        stop("data_matrix must have column names for sample IDs.")
    }

    annotation <- .pb_align_annotation_to_matrix(
        sample_annotation = sample_annotation,
        sample_ids = sample_ids
    )
    if (!(batch_col %in% names(annotation))) {
        stop(
            sprintf(
                "batch_col '%s' not found in sample_annotation.",
                batch_col
            )
        )
    }
    batch_values <- annotation[[batch_col]]

    keep <- !is.na(batch_values)
    if (!all(keep)) {
        warning(
            "Samples with NA batch labels are removed before subbatch detection."
        )
        data_matrix <- data_matrix[, keep, drop = FALSE]
        sample_ids <- sample_ids[keep]
        batch_values <- batch_values[keep]
    }

    scores_info <- .pb_pca_scores(
        data_matrix = data_matrix,
        n_pcs = n_pcs,
        center = TRUE,
        scale. = TRUE
    )
    scores <- scores_info$scores

    assignments <- data.frame(
        sample_id = sample_ids,
        batch = batch_values,
        subbatch = NA_character_,
        stringsAsFactors = FALSE
    )

    summary_rows <- list()
    suggestions <- character()

    batches <- unique(batch_values)
    for (batch in batches) {
        idx <- which(batch_values == batch)
        n_batch <- length(idx)
        batch_scores <- scores[idx, , drop = FALSE]

        chosen_k <- 1
        cluster <- rep(1L, n_batch)
        within_disp <- 0

        if (n_batch >= 3) {
            max_k <- min(k_max, n_batch - 1)
            ch_scores <- rep(NA_real_, max_k)
            clusters <- vector("list", max_k)
            if (method == "hclust") {
                hc <- stats::hclust(stats::dist(batch_scores), method = "ward.D2")
            }

            for (k in 2:max_k) {
                if (method == "kmeans") {
                    cluster_k <- stats::kmeans(
                        batch_scores, centers = k, nstart = 10
                    )$cluster
                } else {
                    cluster_k <- stats::cutree(hc, k = k)
                }
                clusters[[k]] <- cluster_k
                ch_scores[k] <- .pb_ch_index(batch_scores, cluster_k)
            }

            valid_idx <- which(is.finite(ch_scores))
            if (length(valid_idx)) {
                chosen_k <- valid_idx[which.max(ch_scores[valid_idx])]
                cluster <- clusters[[chosen_k]]
                within_disp <- .pb_within_dispersion(batch_scores, cluster)
            }
        }

        sizes <- table(cluster)
        subbatch_labels <- paste0(batch, "_sub", as.integer(cluster))

        assignments$subbatch[idx] <- subbatch_labels

        summary_rows[[length(summary_rows) + 1]] <- data.frame(
            batch = batch,
            n_samples = n_batch,
            k = chosen_k,
            cluster_sizes = paste(
                names(sizes),
                as.integer(sizes),
                sep = ":",
                collapse = ", "
            ),
            within_dispersion = within_disp,
            stringsAsFactors = FALSE
        )

        if (chosen_k > 1 && min(as.integer(sizes)) >= 2) {
            suggestions <- c(
                suggestions,
                sprintf(
                    "Consider splitting batch %s into %d sub-batches.",
                    batch,
                    chosen_k
                )
            )
        }
    }

    summary_df <- if (length(summary_rows)) {
        do.call(rbind, summary_rows)
    } else {
        data.frame(
            batch = character(),
            n_samples = integer(),
            k = integer(),
            cluster_sizes = character(),
            within_dispersion = numeric(),
            stringsAsFactors = FALSE
        )
    }

    if (!length(suggestions)) {
        suggestions <- "No strong sub-batch structure detected."
    }

    out <- list(
        assignments = assignments,
        summary = summary_df,
        suggestions = suggestions
    )
    class(out) <- "pb_subbatches"
    out
}

.pb_design_collect_cols <- function(batch_col, condition_col, covariates) {
    cols <- c(batch_col, condition_col, covariates)
    cols <- cols[!is.na(cols) & nzchar(cols)]
    unique(cols)
}

.pb_has_default_rownames <- function(df) {
    rn <- attr(df, "row.names")
    n <- nrow(df)
    is.integer(rn) && length(rn) == 2L && is.na(rn[1L]) && identical(rn[2L], -n)
}

.pb_is_nested <- function(child, parent) {
    pairs <- split(parent, child)
    all(vapply(pairs, function(x) length(unique(x)) == 1, logical(1)))
}

.pb_align_annotation_to_matrix <- function(sample_annotation, sample_ids) {
    sample_annotation <- as.data.frame(sample_annotation)

    candidate_cols <- c("sample_id", "FullRunName", "Run")
    id_col <- NULL

    if (
        !is.null(rownames(sample_annotation)) &&
            !anyNA(rownames(sample_annotation)) &&
            setequal(sample_ids, rownames(sample_annotation))
    ) {
        id_col <- NULL
    } else {
        matches <-
            names(sample_annotation)[vapply(
                sample_annotation,
                function(x) {
                    vals <- as.character(x)
                    !anyNA(vals) &&
                        length(unique(vals)) == length(vals) &&
                        setequal(sample_ids, vals)
                },
                logical(1)
            )]

        if (length(matches)) {
            preferred <- intersect(candidate_cols, matches)
            if (length(preferred)) {
                id_col <- preferred[1]
            } else {
                id_col <- matches[1]
            }
            if (length(matches) > 1) {
                warning(sprintf(
                    "Multiple columns match sample IDs; using '%s'.",
                    id_col
                ))
            }
        } else if (
            !is.null(rownames(sample_annotation)) &&
                !anyNA(rownames(sample_annotation)) &&
                all(sample_ids %in% rownames(sample_annotation))
        ) {
            id_col <- NULL
        } else {
            stop(
                "Unable to align sample_annotation to data_matrix; provide rownames or a sample ID column matching data_matrix colnames."
            )
        }
    }

    .align_sample_annotation(
        sample_annotation,
        sample_ids,
        sample_id_col = id_col
    )
}

.pb_matrix_for_pca <- function(data_matrix) {
    mat <- as.matrix(data_matrix)
    if (!is.numeric(mat)) {
        stop("data_matrix must be numeric.")
    }
    if (anyNA(mat)) {
        mat <- mat[stats::complete.cases(mat), , drop = FALSE]
    }
    if (!nrow(mat) || !ncol(mat)) {
        stop("data_matrix has no complete features remaining for PCA.")
    }
    mat
}

.pb_pca_scores <- function(data_matrix, n_pcs, center, scale.) {
    max_pcs <- min(ncol(data_matrix) - 1, nrow(data_matrix))
    if (max_pcs < 1) {
        stop("Not enough samples/features for PCA.")
    }
    if (n_pcs > max_pcs) {
        warning(sprintf("Reducing n_pcs to %d to fit available data.", max_pcs))
        n_pcs <- max_pcs
    }
    pca <- stats::prcomp(t(data_matrix), center = center, scale. = scale.)
    scores <- pca$x
    scores <- scores[, seq_len(n_pcs), drop = FALSE]
    list(scores = scores, n_pcs = n_pcs)
}

.pb_safe_mahalanobis <- function(scores, center, cov_matrix) {
    mdist <- tryCatch(
        stats::mahalanobis(scores, center, cov_matrix),
        error = function(e) NA_real_
    )
    if (anyNA(mdist)) {
        if (requireNamespace("MASS", quietly = TRUE)) {
            inv_cov <- MASS::ginv(cov_matrix)
            mdist <- stats::mahalanobis(
                scores,
                center,
                inv_cov,
                inverted = TRUE
            )
        } else {
            stop(
                "Mahalanobis distance failed; install MASS or provide a full-rank covariance matrix."
            )
        }
    }
    mdist
}

.pb_outlier_fit <- function(scores, n_pcs, robust, cutoff) {
    cov_center <- colMeans(scores)
    cov_matrix <- stats::cov(scores)
    used_robust <- FALSE

    if (isTRUE(robust)) {
        if (requireNamespace("MASS", quietly = TRUE)) {
            cov_fit <- tryCatch(
                MASS::cov.rob(scores),
                error = function(e) NULL
            )
            if (!is.null(cov_fit)) {
                cov_center <- cov_fit$center
                cov_matrix <- cov_fit$cov
                used_robust <- TRUE
            } else {
                warning(
                    "Robust covariance estimation failed; falling back to cov()."
                )
            }
        } else {
            warning("Package 'MASS' not available; falling back to cov().")
        }
    }

    mdist <- .pb_safe_mahalanobis(scores, cov_center, cov_matrix)
    mdist_cutoff <- stats::qchisq(cutoff, df = n_pcs)

    list(
        mdist = mdist,
        is_outlier = mdist > mdist_cutoff,
        mdist_cutoff = mdist_cutoff,
        used_robust = used_robust
    )
}

.pb_has_pathological_outlier_batches <- function(batch_summary) {
    pct <- batch_summary$pct_outliers
    n_complete <- sum(pct == 100, na.rm = TRUE)
    n_incomplete <- sum(pct < 100, na.rm = TRUE)

    n_complete >= 2 && n_incomplete >= 1
}

.pb_outlier_batch_summary <- function(outlier_df) {
    batches <- unique(outlier_df$batch)
    summary <- lapply(batches, function(batch_value) {
        idx <- if (is.na(batch_value)) {
            is.na(outlier_df$batch)
        } else {
            outlier_df$batch == batch_value
        }
        idx[is.na(idx)] <- FALSE
        data.frame(
            batch = as.character(batch_value),
            n_samples = sum(idx),
            n_outliers = sum(outlier_df$is_outlier[idx], na.rm = TRUE),
            pct_outliers = 100 * mean(outlier_df$is_outlier[idx], na.rm = TRUE),
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, summary)
}

.pb_ch_index <- function(scores, cluster) {
    k <- length(unique(cluster))
    n <- nrow(scores)
    if (k <= 1 || k >= n) {
        return(NA_real_)
    }
    overall <- colMeans(scores)
    within <- 0
    between <- 0
    for (cl in unique(cluster)) {
        idx <- cluster == cl
        center <- colMeans(scores[idx, , drop = FALSE])
        diff <- scores[idx, , drop = FALSE] -
            matrix(center, nrow = sum(idx), ncol = ncol(scores), byrow = TRUE)
        within <- within + sum(diff^2)
        between <- between + sum(idx) * sum((center - overall)^2)
    }
    if (within == 0) {
        return(NA_real_)
    }
    (between / (k - 1)) / (within / (n - k))
}

.pb_within_dispersion <- function(scores, cluster) {
    within <- 0
    for (cl in unique(cluster)) {
        idx <- cluster == cl
        center <- colMeans(scores[idx, , drop = FALSE])
        diff <- scores[idx, , drop = FALSE] -
            matrix(center, nrow = sum(idx), ncol = ncol(scores), byrow = TRUE)
        within <- within + sum(diff^2)
    }
    within
}

.pb_toposort <- function(adjacency) {
    if (is.null(adjacency) || !nrow(adjacency)) {
        return(NULL)
    }
    adjacency <- adjacency != 0
    nodes <- rownames(adjacency)
    incoming <- colSums(adjacency)
    order <- character()

    while (length(nodes)) {
        roots <- nodes[incoming[nodes] == 0]
        if (!length(roots)) {
            return(NULL)
        }
        order <- c(order, roots)
        for (node in roots) {
            children <- names(which(adjacency[node, ]))
            incoming[children] <- incoming[children] - 1
        }
        nodes <- setdiff(nodes, roots)
    }
    order
}

.pb_nested_suggestion <- function(adjacency, equivalent = NULL) {
    suggestions <- character()
    if (!is.null(adjacency) && nrow(adjacency)) {
        incoming <- colSums(adjacency)
        outgoing <- rowSums(adjacency)
        groups <- list(
            "Higher-level candidates (often random effects): %s" =
                names(which(outgoing > 0 & incoming == 0)),
            "Lower-level candidates (often fixed/technical): %s" =
                names(which(incoming > 0 & outgoing == 0)),
            "Intermediate nesting levels: %s" =
                names(which(incoming > 0 & outgoing > 0)),
            "No nesting detected for: %s" =
                names(which(incoming == 0 & outgoing == 0))
        )
        for (template in names(groups)) {
            members <- groups[[template]]
            if (length(members)) {
                suggestions <- c(suggestions,
                    sprintf(template, paste(members, collapse = ", ")))
            }
        }
    }
    if (length(equivalent)) {
        eq_text <- vapply(
            equivalent,
            function(x) paste(x, collapse = " <-> "),
            character(1)
        )
        suggestions <- c(
            suggestions,
            sprintf(
                "Equivalent partitions detected: %s",
                paste(eq_text, collapse = "; ")
            )
        )
    }
    if (!length(suggestions)) {
        suggestions <- "No nesting relations detected."
    }
    suggestions
}
