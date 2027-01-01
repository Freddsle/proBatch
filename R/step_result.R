#' Return transformed data with additional results
#'
#' Functions used as processing steps can return this result type to pass on
#' transformed data together with additional results such as model fits, latent
#' factors, or diagnostics. proBatch checks the \code{data} component
#' independently of the additional results.
#'
#' @param data Transformed data produced by a method.
#' @param artifacts A list of additional results that belong to \code{data}.
#'
#' @return An object of class \code{pb_step_result} with \code{data} and
#'   \code{artifacts} components.
#' @export
#' @examples
#' result <- pb_step_result(
#'     matrix(1:4, nrow = 2),
#'     artifacts = list(converged = TRUE)
#' )
#' result$data
#' result$artifacts
pb_step_result <- function(data, artifacts = list()) {
    if (!is.list(artifacts)) {
        stop("`artifacts` must be a list.", call. = FALSE)
    }

    structure(
        list(data = data, artifacts = artifacts),
        class = "pb_step_result"
    )
}

#' Validate the structure of a step result
#'
#' Requires a list inheriting from `pb_step_result` (including subclasses),
#' named exactly `c("data", "artifacts")` in that order, with list-valued
#' `artifacts`. The type and values of `data` and the content of `artifacts`
#' are not checked.
#'
#' @param value An existing [pb_step_result()].
#' @return `value` invisibly, unchanged, including all attributes. An invalid
#'   structure causes an error.
#' @export
#' @md
#' @examples
#' result <- pb_step_result(data.frame(value = 1), list(converged = TRUE))
#' pb_validate_step_result(result)
#' result$data
pb_validate_step_result <- function(value) {
    if (!inherits(value, "pb_step_result")) {
        stop("`value` must inherit from pb_step_result.", call. = FALSE)
    }
    if (
        !is.list(value) ||
            !identical(names(value), c("data", "artifacts")) ||
            !is.list(value$artifacts)
    ) {
        stop(
            "Invalid `pb_step_result`: expected one `data` component and ",
            "one list-valued `artifacts` component.",
            call. = FALSE
        )
    }
    invisible(value)
}

.pb_step_artifacts_key <- "pb_step_artifacts"

.pb_step_result_parts <- function(value) {
    if (!inherits(value, "pb_step_result")) {
        return(list(
            data = value,
            artifacts = list(),
            structured = FALSE
        ))
    }
    pb_validate_step_result(value)

    list(
        data = value$data,
        artifacts = value$artifacts,
        structured = TRUE
    )
}

.pb_step_result_matrix_parts <- function(value, context) {
    result <- .pb_step_result_parts(value)
    valid_matrix <- is.matrix(result$data) && is.numeric(result$data)
    if (!valid_matrix) {
        if (result$structured) {
            stop(
                context,
                " must contain a numeric matrix in `data`.",
                call. = FALSE
            )
        }
        stop(context, " must be a numeric matrix.", call. = FALSE)
    }
    result
}

.pb_attach_step_artifacts <- function(assay, artifacts) {
    if (!is.list(artifacts)) {
        stop("`artifacts` must be a list.", call. = FALSE)
    }
    assay_metadata <- S4Vectors::metadata(assay)
    assay_metadata[[.pb_step_artifacts_key]] <- artifacts
    S4Vectors::metadata(assay) <- assay_metadata
    assay
}

.pb_read_step_artifact_metadata <- function(assay, context) {
    assay_metadata <- S4Vectors::metadata(assay)
    present <- .pb_step_artifacts_key %in% names(assay_metadata)
    if (!present) {
        return(list(present = FALSE, artifacts = list()))
    }

    artifacts <- assay_metadata[[.pb_step_artifacts_key]]
    if (!is.list(artifacts)) {
        stop(
            context,
            " has additional results that are not a list.",
            call. = FALSE
        )
    }
    list(present = TRUE, artifacts = artifacts)
}

.pb_assert_step_artifacts_match <- function(assay, expected, target) {
    stored <- .pb_read_step_artifact_metadata(
        assay,
        paste0("Assay '", target, "'")
    )
    if (!stored$present || !identical(stored$artifacts, expected)) {
        stop(
            "Assay '",
            target,
            "' already exists with different additional results.",
            call. = FALSE
        )
    }
    invisible(TRUE)
}

#' Get the additional results stored with an assay
#'
#' Returns the additional results, such as a fitted model, that were stored with
#' an assay because its step returned a [pb_step_result()]. They are returned
#' unchanged. The selected assay must be stored; this function never recomputes
#' an unstored assay. Assays without additional results return an empty list.
#' Unknown and unstored assays, and stored results that are not a list, cause an
#' error.
#'
#' @param object A `ProBatchFeatures` object.
#' @param assay Name of a stored assay. `NULL` selects the current assay.
#'
#' @return The stored list, unchanged, or `list()` when the stored assay has no
#'   additional results.
#' @export
#' @md
#' @examples
#' input <- matrix(
#'     1:4,
#'     nrow = 2,
#'     dimnames = list(c("f1", "f2"), c("s1", "s2"))
#' )
#' pbf <- ProBatchFeatures(input, name = "raw")
#' pb_step_artifacts(pbf)
pb_step_artifacts <- function(object, assay = NULL) {
    if (!methods::is(object, "ProBatchFeatures")) {
        stop("`object` must be a ProBatchFeatures object.", call. = FALSE)
    }
    if (is.null(assay)) {
        assay <- pb_current_assay(object)
        if (length(assay) != 1L || is.na(assay) || !nzchar(assay)) {
            stop(
                "`object` has no current stored assay.",
                call. = FALSE
            )
        }
    } else if (
        !is.character(assay) ||
            length(assay) != 1L ||
            is.na(assay) ||
            !nzchar(assay)
    ) {
        stop(
            "`assay` must be NULL or one non-missing, non-empty character value.",
            call. = FALSE
        )
    }

    if (!(assay %in% names(object))) {
        operation_log <- get_operation_log(object)
        virtual <- nrow(operation_log) &&
            any(as.character(operation_log$to) == assay)
        if (virtual) {
            stop(
                "Assay '",
                assay,
                "' is not stored; only stored assays have additional results.",
                call. = FALSE
            )
        }
        stop("Assay '", assay, "' is not stored in the object.", call. = FALSE)
    }

    stored <- .pb_read_step_artifact_metadata(
        object[[assay]],
        paste0("Stored assay '", assay, "'")
    )
    stored$artifacts
}
