#' Match required identifiers exactly once
#'
#' Return positions for bringing annotation rows, or a column such as batch,
#' into the required order without converting them.
#'
#' @param required Character vector or factor of identifiers in the desired
#'   order. Factors are matched by their labels.
#' @param supplied Character vector or factor of available identifiers.
#' @param extras Exactly `"error"` (default) to reject supplied identifiers absent
#'   from `required`, or `"ignore"` to allow them.
#'
#' @details
#' Both vectors must have unique, non-missing, non-empty identifiers, including
#' ignored extras. `NULL`, dimensioned inputs, and other types are rejected.
#' Empty vectors are allowed: empty `required` returns `integer(0)` when
#' `supplied` is empty or extras are ignored. Unmatched required IDs cause errors.
#'
#' Whitespace, including whitespace-only identifiers, is literal. No trimming,
#' sorting, renaming, or positional fallback occurs; vector names are ignored.
#' Convert annotation and apply fallbacks or stricter checks yourself if needed.
#'
#' @return Unnamed [base::match()] positions in `supplied`, in `required` order.
#'   Invalid inputs or disallowed extras cause errors. No warnings are emitted.
#' @export
#' @md
#' @examples
#' required <- c("s2", "s1")
#' pb_match_identifiers(required, c("s1", "s2"))
#' batch <- c(s1 = 1L, extra = 9L, s2 = 2L)
#' batch[pb_match_identifiers(required, names(batch), extras = "ignore")]
pb_match_identifiers <- function(
    required,
    supplied,
    extras = c("error", "ignore")
) {
    if (missing(extras)) {
        extras <- "error"
    }
    if (
        !is.character(extras) ||
            length(extras) != 1L ||
            is.na(extras) ||
            !(extras %in% c("error", "ignore"))
    ) {
        stop("`extras` must be one of \"error\" or \"ignore\".", call. = FALSE)
    }
    inputs <- list(required = required, supplied = supplied)
    for (argument in names(inputs)) {
        value <- inputs[[argument]]
        if (
            !(is.character(value) || is.factor(value)) ||
                !is.null(dim(value))
        ) {
            stop(
                "`",
                argument,
                "` must be a character vector or factor, not NULL.",
                call. = FALSE
            )
        }
    }
    required <- .pb_validate_identifiers(required, "`required`")
    supplied <- .pb_validate_identifiers(supplied, "`supplied`")
    positions <- match(required, supplied)
    if (anyNA(positions)) {
        stop(
            "`supplied` is missing required identifiers: ",
            paste(required[is.na(positions)], collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    if (extras == "error" && length(supplied) != length(required)) {
        stop(
            "`supplied` contains extra identifiers: ",
            paste(setdiff(supplied, required), collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    positions
}

.pb_validate_identifiers <- function(
    identifiers,
    context,
    require_unique = TRUE
) {
    if (is.null(identifiers)) {
        stop(context, " must be named.", call. = FALSE)
    }

    identifiers <- as.character(identifiers)
    if (anyNA(identifiers) || any(!nzchar(identifiers))) {
        stop(
            context,
            " must not contain NA or empty identifiers.",
            call. = FALSE
        )
    }

    if (require_unique) {
        duplicates <- unique(identifiers[duplicated(identifiers)])
        if (length(duplicates)) {
            stop(
                context,
                " must not contain duplicate identifiers: ",
                paste(utils::head(duplicates, 10L), collapse = ", "),
                ".",
                call. = FALSE
            )
        }
    }

    identifiers
}

.pb_validate_long_keys <- function(
    value,
    feature_id_col,
    sample_id_col,
    context = "Long input"
) {
    if (!is.data.frame(value)) {
        stop(context, " must be a data frame.", call. = FALSE)
    }
    if (anyDuplicated(names(value))) {
        stop(context, " must have unique column names.", call. = FALSE)
    }

    required <- c(feature_id_col, sample_id_col)
    missing_columns <- setdiff(required, names(value))
    if (length(missing_columns)) {
        stop(
            context,
            " is missing identifier column(s): ",
            paste(missing_columns, collapse = ", "),
            ".",
            call. = FALSE
        )
    }

    feature_ids <- .pb_validate_identifiers(
        value[[feature_id_col]],
        paste0(context, " feature identifiers"),
        require_unique = FALSE
    )
    sample_ids <- .pb_validate_identifiers(
        value[[sample_id_col]],
        paste0(context, " sample identifiers"),
        require_unique = FALSE
    )
    keys <- .pb_long_key_cells(feature_ids, sample_ids)
    duplicates <- unique(keys$cell[duplicated(keys$cell)])
    if (length(duplicates)) {
        examples <- match(utils::head(duplicates, 10L), keys$cell)
        stop(
            context,
            " contains duplicate feature/sample keys: ",
            paste(
                paste0(feature_ids[examples], "/", sample_ids[examples]),
                collapse = ", "
            ),
            ". Supply one value per feature/sample pair.",
            call. = FALSE
        )
    }

    invisible(keys)
}

# Features and samples in order of first appearance, and the cell of each row
# in their matrix. Rows with the same feature/sample key share a cell.
.pb_long_key_cells <- function(feature_ids, sample_ids) {
    features <- unique(feature_ids)
    samples <- unique(sample_ids)
    list(
        features = features,
        samples = samples,
        cell = (match(sample_ids, samples) - 1) *
            length(features) +
            match(feature_ids, features)
    )
}
