#' Validate and align a supplied numeric design
#'
#' Requires a finite, nonempty numeric matrix with unique, non-missing,
#' nonempty row and column identifiers. Whitespace is literal, as in
#' [pb_match_identifiers()]; check for whitespace-only names yourself if needed.
#'
#' @param design Numeric matrix whose rows identify observations.
#' @param required Character vector or factor of required row IDs, in order.
#' @return The matrix with rows aligned to `required`, retaining numeric storage
#'   and column names/order. Missing or extra rows cause an error. No conversion,
#'   column renaming, rank check, coding of factors as numbers, or `NULL`
#'   handling occurs.
#' @export
#' @md
#' @examples
#' design <- matrix(1:2, ncol = 1, dimnames = list(c("s1", "s2"), "covariate"))
#' pb_validate_design(design, c("s2", "s1"))
pb_validate_design <- function(design, required) {
    .pb_validate_matrix(design, "`design`", allow_blank_identifiers = TRUE)
    if (any(!is.finite(design))) {
        stop("`design` must contain only finite values.", call. = FALSE)
    }
    rows <- pb_match_identifiers(required, rownames(design))
    design[rows, , drop = FALSE]
}

#' Validate the row and column names of an output matrix against its input
#'
#' Applies [pb_validate_matrix()] to `result`, then compares its row and column
#' names and their order with `input_matrix` and checks for `NA`, `NaN`, and
#' infinite values. Never reorders or repairs output. Only the row and column
#' names of `input_matrix` are read; its contents and storage are untouched.
#'
#' @param result Numeric feature-by-sample output matrix.
#' @param input_matrix Matrix with feature row names and sample column names,
#'   including a delayed matrix. It is not coerced, and its contents are not
#'   checked.
#' @param features,samples Exactly `"exact"` to require all names of the input,
#'   or `"subset"` to permit an output subset. Unknown names in the output
#'   always cause an error.
#' @param preserve_order One logical value; require the order of the input.
#' @param allow_na,allow_nan,allow_infinite One logical value each, permitting
#'   ordinary `NA`, `NaN`, or either infinity independently in output.
#' @return `result` invisibly and unchanged. Invalid output or settings cause an
#'   error. This checks neither observed-value preservation nor missingness
#'   changes.
#' @export
#' @md
#' @examples
#' input <- matrix(1:4, 2, dimnames = list(c("f1", "f2"), c("s1", "s2")))
#' pb_validate_matrix_output(input[1, , drop = FALSE], input, features = "subset")
pb_validate_matrix_output <- function(
    result,
    input_matrix,
    features = "exact",
    samples = "exact",
    preserve_order = TRUE,
    allow_na = FALSE,
    allow_nan = FALSE,
    allow_infinite = FALSE
) {
    .pb_validate_matrix_output(
        result,
        input_matrix,
        features,
        samples,
        preserve_order,
        allow_na,
        allow_nan,
        allow_infinite
    )
    invisible(result)
}

.pb_validate_matrix_output <- function(
    result,
    input_matrix,
    features = "subset",
    samples = "subset",
    preserve_order = TRUE,
    allow_na = TRUE,
    allow_nan = TRUE,
    allow_infinite = TRUE,
    allow_blank_identifiers = FALSE
) {
    policies <- list(features = features, samples = samples)
    for (argument in names(policies)) {
        value <- policies[[argument]]
        if (
            !is.character(value) ||
                length(value) != 1L ||
                is.na(value) ||
                !value %in% c("exact", "subset")
        ) {
            stop(
                "`",
                argument,
                "` must be \"exact\" or \"subset\".",
                call. = FALSE
            )
        }
    }
    flags <- list(
        preserve_order = preserve_order,
        allow_na = allow_na,
        allow_nan = allow_nan,
        allow_infinite = allow_infinite
    )
    for (argument in names(flags)) {
        value <- flags[[argument]]
        if (!is.logical(value) || length(value) != 1L || is.na(value)) {
            stop("`", argument, "` must be one logical value.", call. = FALSE)
        }
    }
    .pb_validate_matrix(
        result,
        "Method output",
        allow_blank_identifiers = allow_blank_identifiers
    )
    output_axes <- dimnames(result)
    input_axes <- list(rownames(input_matrix), colnames(input_matrix))
    unexpected <- Map(setdiff, output_axes, input_axes)
    if (any(lengths(unexpected))) {
        stop(
            "Method output introduced unknown identifier(s). Features: ",
            paste(unexpected[[1L]], collapse = ", "),
            "; samples: ",
            paste(unexpected[[2L]], collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    for (axis in seq_len(2L)) {
        expected <- input_axes[[axis]][
            input_axes[[axis]] %in% output_axes[[axis]]
        ]
        if (preserve_order && !identical(output_axes[[axis]], expected)) {
            stop(
                "Method output must preserve input feature and sample order; ",
                "ordered subsetting is allowed.",
                call. = FALSE
            )
        }
        if (
            policies[[axis]] == "exact" &&
                !setequal(output_axes[[axis]], input_axes[[axis]])
        ) {
            stop(
                "Method output must preserve every input ",
                if (axis == 1L) "feature" else "sample",
                if (preserve_order) " in order" else "",
                ".",
                call. = FALSE
            )
        }
    }
    if (
        (!allow_na && any(is.na(result) & !is.nan(result))) ||
            (!allow_nan && any(is.nan(result)))
    ) {
        stop(
            "Method output contains missing values (NA or NaN).",
            call. = FALSE
        )
    }
    if (!allow_infinite && any(is.infinite(result))) {
        stop("Method output contains infinite values.", call. = FALSE)
    }
    result
}
