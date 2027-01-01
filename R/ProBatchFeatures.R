#' ProBatchFeatures: QFeatures subclass with operation log,
#' levels/pipelines, and results computed when needed
#'
#' Assay naming convention:
#'   "<level>::<pipeline>"  e.g., "peptide::raw", "protein::median_on_log"
#' Pipelines are strings produced by get_chain(as_string=TRUE), e.g.,
#' "combat_on_medianNorm_on_log".
#'
#' "Fast" steps are computed but not stored by default
#' (store_fast_steps = FALSE). Use pb_eval() to compute and return data after a
#' step/pipeline without storing. Use pb_transform() to build pipelines and
#' optionally store the final assay.
#'
#' @slot chain character() ordered list of steps (e.g.,
#'   c("log","medianNorm","combat")).
#' @slot oplog S4Vectors::DataFrame with columns:
#' - step (character), fun (character), from (character), to (character),
#' params (list), timestamp (POSIXct), pkg (character)
#'
#' @example inst/examples/ProBatchFeatures-basic.R
#'
#' @return No return value; defines the \code{ProBatchFeatures} S4 class.
#'
#' @import QFeatures
#' @import SummarizedExperiment
#' @import methods
#' @importClassesFrom S4Vectors DataFrame
#' @exportClass ProBatchFeatures
setClass(
    "ProBatchFeatures",
    contains = "QFeatures",
    slots = list(
        chain = "character", # ordered processing steps (last is most recent)
        oplog = "DataFrame" # structured operation log
    )
)

setValidity("ProBatchFeatures", function(object) {
    # Required columns in oplog
    req <- c("step", "fun", "from", "to", "params", "timestamp", "pkg")
    if (!inherits(object@oplog, "DataFrame")) {
        return("oplog must be an S4Vectors::DataFrame")
    }
    if (!all(req %in% colnames(object@oplog))) {
        return("oplog lacks required columns")
    }
    # Light sanity checks
    if (nrow(object@oplog)) {
        if (!is.list(object@oplog$params)) {
            return("oplog$params must be a list column")
        }
        if (!inherits(object@oplog$timestamp, "POSIXct")) {
            return("oplog$timestamp must be POSIXct")
        }
    }
    if (!is.character(object@chain)) {
        return("chain must be character()")
    }
    TRUE
})

# ---------------------------
# Small utilities
# ---------------------------

.pb_now <- function() as.POSIXct(Sys.time(), tz = "UTC")

.pb_make_pipeline_name <- function(steps) {
    if (!length(steps)) {
        return("raw")
    }
    paste(rev(steps), collapse = "_on_")
}

.pb_assay_name <- function(level, pipeline) {
    level <- if (is.null(level) || !nzchar(level)) "feature" else level
    pipeline <- if (is.null(pipeline) || !nzchar(pipeline)) "raw" else pipeline
    paste0(level, "::", pipeline)
}

.pb_assay_parts <- function(name, strict = FALSE) {
    if (
        !is.character(name) ||
            length(name) != 1L ||
            is.na(name) ||
            !nzchar(name)
    ) {
        stop("Assay name must be a non-empty character scalar.", call. = FALSE)
    }
    separator_positions <- gregexpr("::", name, fixed = TRUE)[[1L]]
    separator_count <- if (separator_positions[[1L]] < 0L) {
        0L
    } else {
        length(separator_positions)
    }
    if (separator_count == 0L && !strict) {
        return(list(level = "feature", pipeline = name))
    }
    if (separator_count != 1L) {
        stop(
            "Assay name '",
            name,
            "' must use the '<level>::<pipeline>' form.",
            call. = FALSE
        )
    }
    parts <- strsplit(name, "::", fixed = TRUE)[[1L]]
    if (length(parts) != 2L || any(!nzchar(parts))) {
        stop(
            "Assay name '",
            name,
            "' must use the '<level>::<pipeline>' form.",
            call. = FALSE
        )
    }
    list(level = parts[[1L]], pipeline = parts[[2L]])
}

.pb_is_fast_step <- function(step, fast_steps) {
    isTRUE(step %in% fast_steps)
}

.pb_step_target_name <- function(
    from,
    step,
    new_level = NULL,
    to_override = NULL
) {
    from_parts <- strsplit(from, "::", fixed = TRUE)[[1L]]
    base_level <- if (length(from_parts) >= 1L) {
        from_parts[[1L]]
    } else {
        "feature"
    }
    new_level <- new_level %||% base_level
    from_pipeline <- if (length(from_parts) >= 2L) {
        from_parts[[2L]]
    } else {
        "raw"
    }
    previous_tokens <- if (identical(from_pipeline, "raw")) {
        "raw"
    } else {
        rev(strsplit(from_pipeline, "_on_", fixed = TRUE)[[1L]])
    }
    new_pipeline <- .pb_make_pipeline_name(c(previous_tokens, step))
    to_override %||% .pb_assay_name(new_level, new_pipeline)
}

#' Calculate the name of the assay that one step produces
#'
#' Uses the same one-step pipeline naming convention as [pb_transform()] and
#' [pb_materialize_step_result()] when no explicit final name is supplied.
#' The step is placed before the pipeline of the source assay, including the
#' `raw` suffix for an unprocessed source. Aliases are used as supplied and
#' are not replaced by the main step name.
#'
#' This function only calculates a name. It does not require an object or a
#' registered step, and it does not reserve the name. Whether the name is
#' already in use is checked when the result is stored.
#'
#' @param from One non-missing, non-empty source assay name in
#'   `<level>::<pipeline>` form, with both components non-empty.
#' @param step One non-missing, non-empty step name.
#' @param new_level Optional non-missing, non-empty character level label.
#'   `NULL` retains the source level. This corresponds to `level` in
#'   [pb_transform()]. To use it with [pb_materialize_step_result()], pass the
#'   calculated name as `final_name`.
#'
#' @return One character string with the name of the resulting assay.
#' @export
#' @md
#' @examples
#' pb_step_target_name("peptide::raw", "log2")
#' pb_step_target_name("peptide::medianNorm_on_log2_on_raw", "combat")
#' pb_step_target_name("peptide::raw", "aggregate", new_level = "protein")
pb_step_target_name <- function(from, step, new_level = NULL) {
    .pb_assay_parts(from, strict = TRUE)
    step <- .pb_registry_character_scalar(step, "step")
    if (!is.null(new_level)) {
        new_level <- .pb_registry_character_scalar(new_level, "new_level")
    }
    .pb_step_target_name(from = from, step = step, new_level = new_level)
}

# Choose materialization backend
.pb_materialize_matrix <- function(
    m,
    backend = c("auto", "memory", "hdf5"),
    hdf5_path = NULL
) {
    backend <- match.arg(backend)
    if (backend == "memory") {
        return(m)
    }
    if (backend == "hdf5" || backend == "auto") {
        if (!requireNamespace("HDF5Array", quietly = TRUE)) {
            # fallback to memory if HDF5Array not present
            return(m)
        }
        # heuristic: if auto, write to HDF5 for large matrices
        use_hdf5 <- (backend == "hdf5") ||
            (backend == "auto" && (prod(dim(m)) > 5e7L)) # ~50M cells heuristic
        if (!use_hdf5) {
            return(m)
        }
        # writeHDF5Array returns a DelayedMatrix backed by HDF5
        if (is.null(hdf5_path)) {
            return(HDF5Array::writeHDF5Array(m))
        } else {
            return(HDF5Array::writeHDF5Array(m, filepath = hdf5_path))
        }
    }
    m
}

# Harmonize/validate colData before addAssay
.pb_harmonize_colData <- function(object, se, from_assay) {
    obj_cd <- DataFrame(colData(object))
    se_cd <- DataFrame(colData(se))

    samp_obj <- rownames(obj_cd)
    samp_se <- rownames(se_cd)

    if (!setequal(samp_obj, samp_se)) {
        stop(
            "Sample sets differ between object and incoming assay. ",
            "Missing in object: ",
            paste(setdiff(samp_se, samp_obj), collapse = ", "),
            "; missing in assay: ",
            paste(setdiff(samp_obj, samp_se), collapse = ", ")
        )
    }

    # Align order
    obj_cd <- obj_cd[samp_se, , drop = FALSE]

    # Compare overlapping columns value-wise
    common_cols <- intersect(colnames(obj_cd), colnames(se_cd))

    # helper equality on vectors (handles POSIXct / factor vs character /
    # factor-with-integer-like-levels vs numeric)
    .vec_equal <- function(a, b) {
        if (inherits(a, "POSIXct") && inherits(b, "POSIXct")) {
            return(identical(
                as.numeric(a),
                as.numeric(b)
            )) # ignore tz/attr differences
        }
        .factor_numeric_equal <- function(factor_value, numeric_value) {
            factor_missing <- is.na(factor_value)
            if (all(factor_missing)) {
                factor_numeric <- rep(NA_real_, length(factor_value))
            } else {
                factor_numeric <- utils::type.convert(
                    as.character(factor_value),
                    as.is = TRUE
                )
                if (!is.numeric(factor_numeric)) {
                    return(FALSE)
                }
                factor_numeric <- as.numeric(factor_numeric)
            }

            if (
                !identical(is.na(factor_numeric), factor_missing) ||
                    !identical(factor_missing, is.na(numeric_value))
            ) {
                return(FALSE)
            }

            observed <- factor_numeric[!factor_missing]
            if (any(!is.finite(observed) | observed != trunc(observed))) {
                return(FALSE)
            }

            isTRUE(all.equal(
                factor_numeric,
                as.numeric(numeric_value),
                check.attributes = FALSE
            ))
        }
        if (is.factor(a) && is.numeric(b)) {
            return(.factor_numeric_equal(a, b))
        }
        if (is.numeric(a) && is.factor(b)) {
            return(.factor_numeric_equal(b, a))
        }
        if (is.factor(a)) {
            a <- as.character(a)
        }
        if (is.factor(b)) {
            b <- as.character(b)
        }
        # exact value equality including NAs; avoid attributes noise
        return(isTRUE(all.equal(a, b, check.attributes = FALSE)))
    }

    bad <- vapply(
        common_cols,
        function(cc) !.vec_equal(obj_cd[[cc]], se_cd[[cc]]),
        logical(1)
    )
    if (any(bad)) {
        type_in_object <- vapply(
            obj_cd[common_cols[bad]],
            function(x) paste(class(x), collapse = "/"),
            character(1)
        )
        type_in_assay <- vapply(
            se_cd[common_cols[bad]],
            function(x) paste(class(x), collapse = "/"),
            character(1)
        )
        stop(
            "Conflicting colData values in columns: ",
            paste(common_cols[bad], collapse = ", "),
            " (assay '",
            from_assay,
            "' vs incoming). ",
            "\nType in object: ",
            paste(type_in_object, collapse = ", "),
            "\nType in assay: ",
            paste(type_in_assay, collapse = ", "),
            "\nCommon colData columns overlap: ",
            paste(common_cols, collapse = ", "),
            "\nEnsure identical values or rename/remove conflicting columns."
        )
    }

    # Merge: keep object columns + append any NEW columns from se
    new_cols <- setdiff(colnames(se_cd), colnames(obj_cd))
    merged_cd <-
        if (length(new_cols)) {
            cbind(
                obj_cd,
                se_cd[, new_cols, drop = FALSE]
            )
        } else {
            obj_cd
        }

    colData(se) <- merged_cd
    se
}

# ---------------------------
# Constructors
# ---------------------------

#' Construct a ProBatchFeatures object from a wide matrix + sample annotation.
#' @md
#' @param data_matrix numeric matrix (features x samples)
#' @param sample_annotation Optional data frame with sample metadata (rows =
#'   samples). When `NULL`, the object uses empty sample metadata.
#' @param sample_id_col Character scalar naming the column in
#'   `sample_annotation` that matches `colnames(data_matrix)`. Set it to `NULL`
#'   or `""` to use row names instead.
#' @param level character label like "peptide"/"protein" (default "feature").
#' @param name Optional non-missing, non-empty character scalar. A pipeline
#'   shorthand is combined with `level`; a full name must use
#'   `<level>::<pipeline>`. If missing, the name is `<level>::raw`.
#' @return A `ProBatchFeatures` object.
#'
#' @example inst/examples/ProBatchFeatures-basic.R
#' @export
ProBatchFeatures <- function(
    data_matrix,
    sample_annotation = NULL,
    sample_id_col = "FullRunName",
    name = NULL,
    level = "feature"
    # TODO: add feature chain_sep - currently always "on" -
    # and support it everywhere
) {
    stopifnot(is.matrix(data_matrix) || is.data.frame(data_matrix))
    data_matrix <- as.matrix(data_matrix)
    if (is.null(colnames(data_matrix))) {
        stop("data_matrix must have column names (sample IDs).")
    }
    colnames(data_matrix) <- .pb_validate_identifiers(
        colnames(data_matrix),
        "`data_matrix` columns"
    )
    if (!is.null(rownames(data_matrix))) {
        rownames(data_matrix) <- .pb_validate_identifiers(
            rownames(data_matrix),
            "`data_matrix` rows"
        )
    }

    # colData alignment
    if (!is.null(sample_annotation)) {
        sa <- as.data.frame(sample_annotation, stringsAsFactors = FALSE)
        if (!is.null(sample_id_col) && nzchar(sample_id_col)) {
            if (!sample_id_col %in% colnames(sa)) {
                stop(
                    "sample_id_col '",
                    sample_id_col,
                    "' not found in sample_annotation."
                )
            }
            rn <- .pb_validate_identifiers(
                sa[[sample_id_col]],
                "sample_id_col"
            )
            rownames(sa) <- rn
        } else if (is.null(rownames(sa))) {
            stop(
                "Provide rownames(sample_annotation) or a valid sample_id_col."
            )
        } else {
            rownames(sa) <- .pb_validate_identifiers(
                rownames(sa),
                "`sample_annotation` row names"
            )
        }
        if (!all(colnames(data_matrix) %in% rownames(sa))) {
            miss <- setdiff(colnames(data_matrix), rownames(sa))
            stop(
                "Sample annotation missing for: ",
                paste(miss, collapse = ", ")
            )
        }
        sa <- sa[colnames(data_matrix), , drop = FALSE]
        cd <- DataFrame(sa)
    } else {
        message("No sample_annotation provided; using empty colData.")
        cd <- DataFrame(row.names = colnames(data_matrix))
    }
    message(
        "Sample annotation has ",
        ncol(cd),
        " columns and ",
        nrow(cd),
        " samples."
    )

    # Create SummarizedExperiment
    se <- SummarizedExperiment(
        assays = list(intensity = data_matrix),
        colData = cd
    )
    # normalize name and always ensure "<level>::<pipeline>"
    if (is.null(name)) {
        name <- .pb_assay_name(level, "raw")
    } else {
        .pb_assay_parts(name)
        if (!grepl("::", name, fixed = TRUE)) {
            name <- .pb_assay_name(level, name)
        }
    }
    .pb_assay_parts(name, strict = TRUE)
    # Use QFeatures constructor to make a QFeatures, then
    # wrap as ProBatchFeatures
    qf <- QFeatures(setNames(list(se), name), colData = cd)

    # start with empty structured oplog
    empty_log <- DataFrame(
        step = character(),
        fun = character(),
        from = character(),
        to = character(),
        params = I(vector("list", 0L)),
        timestamp = as.POSIXct(character()),
        pkg = character()
    )
    new(
        "ProBatchFeatures",
        qf,
        chain = character(),
        oplog = empty_log
    )
}

#' Construct from LONG df via proBatch::long_to_matrix
#' @md
#' @param df_long Data frame in long format with feature/sample/value columns.
#' @param sample_annotation Optional sample metadata aligned to the samples.
#' @param feature_id_col Column containing feature identifiers in `df_long`.
#' @param sample_id_col Column containing sample identifiers in `df_long`.
#' @param measure_col Column with the measured intensity values.
#' @param level Character label for the feature level of the assay, such as
#'   precursor, peptide, or protein.
#' @param name Optional non-missing, non-empty pipeline or full assay name;
#'   defaults to `<level>::raw` when missing.
#' @return A `ProBatchFeatures` object constructed from the long-format input.
#' @example inst/examples/ProBatchFeatures-basic.R
#' @export
ProBatchFeatures_from_long <- function(
    df_long,
    sample_annotation = NULL,
    feature_id_col = "peptide_group_label",
    sample_id_col = "FullRunName",
    measure_col = "Intensity",
    level = "feature",
    name = NULL
) {
    stopifnot(is.data.frame(df_long))
    # 1) long -> wide using existing proBatch utility
    data_matrix <- long_to_matrix(
        df_long,
        feature_id_col = feature_id_col,
        sample_id_col = sample_id_col,
        measure_col = measure_col
    )
    # 2) delegate naming and construction to the wide constructor
    ProBatchFeatures(
        data_matrix = data_matrix,
        sample_annotation = sample_annotation,
        sample_id_col = sample_id_col,
        level = level,
        name = name
    )
}

#' Coerce a QFeatures object into ProBatchFeatures
#'
#' Wraps an existing \code{QFeatures} object into the \code{ProBatchFeatures}
#' subclass, initializing the operation log and optional assay renaming when a
#' single assay is present.
#'
#' @param object A \code{QFeatures} object to wrap.
#' @param level Character scalar used as the default level when
#'   renaming a single assay.
#' @param pipeline Character scalar used as the default pipeline when
#'   renaming a single assay.
#' @param sample_id_name Optional character scalar indicating the sample
#'   ID column name in colData.
#'
#' @return A \code{ProBatchFeatures} object containing the same
#'   assays as \code{object}.
#'
#' @examples
#' if (requireNamespace("QFeatures", quietly = TRUE)) {
#'     data(example_proteome_matrix, package = "proBatch")
#'     data(example_sample_annotation, package = "proBatch")
#'     sample_order <- match(
#'         colnames(example_proteome_matrix),
#'         example_sample_annotation$FullRunName
#'     )
#'     cd <- S4Vectors::DataFrame(
#'         example_sample_annotation[sample_order, , drop = FALSE]
#'     )
#'     rownames(cd) <- colnames(example_proteome_matrix)
#'     se <- SummarizedExperiment::SummarizedExperiment(
#'         assays = list(intensity = example_proteome_matrix),
#'         colData = cd
#'     )
#'     qf <- QFeatures::QFeatures(
#'         experiments = list(peptideRaw = se),
#'         colData = cd
#'     )
#'     as_ProBatchFeatures(qf, level = "peptide")
#' }
#'
#' @export
as_ProBatchFeatures <- function(
    object,
    level = "feature",
    pipeline = "raw",
    sample_id_name = NULL
) {
    if (!is(object, "QFeatures")) {
        stop("`object` must be a QFeatures object.", call. = FALSE)
    }

    qf <- object
    if (length(qf) == 0L) {
        stop("Cannot coerce a QFeatures object with no assays.", call. = FALSE)
    }

    nm <- names(qf)

    # Normalize 'level' and 'pipeline' (avoid %||%)
    level <- if (is.null(level) || is.na(level) || !nzchar(level)) {
        "feature"
    } else {
        as.character(level)
    }
    pipeline <- if (is.null(pipeline) || is.na(pipeline) || !nzchar(pipeline)) {
        "raw"
    } else {
        as.character(pipeline)
    }

    if (length(qf) == 1L) {
        current_name <- if (length(nm)) nm[[1L]] else ""
        if (!nzchar(current_name) || !grepl("::", current_name, fixed = TRUE)) {
            names(qf) <- .pb_assay_name(level, pipeline)
        }
    } else if (length(nm) && any(!grepl("::", nm, fixed = TRUE))) {
        warning(
            "Some assay names do not follow the '<level>::<pipeline>' convention; consider renaming manually."
        )
    }

    empty_log <- DataFrame(
        step = character(),
        fun = character(),
        from = character(),
        to = character(),
        params = I(vector("list", 0L)),
        timestamp = as.POSIXct(character(), tz = "UTC"),
        pkg = character()
    )

    cd <- DataFrame(SummarizedExperiment::colData(qf))

    # Ensure colData rownames exist and are consistent with first assay
    if (
        (is.null(rownames(cd)) ||
            anyNA(rownames(cd)) ||
            any(!nzchar(rownames(cd)))) &&
            length(qf)
    ) {
        first_se <- qf[[1L]]
        if (is(first_se, "SummarizedExperiment")) {
            cn <- colnames(first_se)
            if (length(cn) != nrow(cd)) {
                stop(
                    "colData had invalid/missing rownames and its number of rows (",
                    nrow(cd),
                    ") does not match the number of samples in the first assay (",
                    length(cn),
                    ").",
                    call. = FALSE
                )
            }
            rownames(cd) <- cn
        }
    }

    # Sample ID column handling
    final_sample_id <- NULL
    if (!is.null(sample_id_name) && nzchar(sample_id_name)) {
        final_sample_id <- as.character(sample_id_name)
        if (!final_sample_id %in% colnames(cd)) {
            warning(
                "sample_id_name '",
                final_sample_id,
                "' not found in colData; initializing with rownames."
            )
            if (is.null(rownames(cd))) {
                stop(
                    "Cannot initialise sample_id_name without colData rownames.",
                    call. = FALSE
                )
            }
            cd[[final_sample_id]] <- rownames(cd)
        }
    } else if ("sample_id" %in% colnames(cd)) {
        final_sample_id <- "sample_id"
    } else if (!is.null(rownames(cd))) {
        final_sample_id <- "sample_id"
        message(
            "sample_id_name not provided; creating 'sample_id' column from colData rownames."
        )
        cd[[final_sample_id]] <- rownames(cd)
    }

    if (!is.null(final_sample_id)) {
        cd[[final_sample_id]] <- as.character(cd[[final_sample_id]])
    }

    colData(qf) <- cd

    nm <- names(qf)
    for (idx in seq_along(qf)) {
        se <- qf[[idx]]
        if (!is(se, "SummarizedExperiment")) {
            next
        }

        assay_name <- if (length(nm) >= idx) nm[[idx]] else paste0("assay", idx)
        se <- .pb_harmonize_colData(qf, se, from_assay = assay_name)

        if (length(assays(se)) == 1L) {
            cur <- assayNames(se)
            if (!length(cur) || is.na(cur) || !nzchar(cur)) {
                assayNames(se) <- "intensity"
            }
        }
        qf[[idx]] <- se
    }

    out <- S4Vectors::new2(
        "ProBatchFeatures",
        qf,
        chain = character(),
        oplog = empty_log,
        check = TRUE
    )
    methods::validObject(out)
    out
}


`%||%` <- function(a, b) if (!is.null(a)) a else b

# ---------------------------
# Accessors
# ---------------------------

#' Access the operation log (structured)
#' @md
#' @param object A `ProBatchFeatures` object.
#' @return S4Vectors::DataFrame
#' @example inst/examples/ProBatchFeatures-basic.R
#' @export
get_operation_log <- function(object) {
    stopifnot(is(object, "ProBatchFeatures"))
    object@oplog
}

.pb_log_edge_equal <- function(log, left, right) {
    stable_fields <- c("from", "to", "step", "fun", "pkg")
    same_fields <- vapply(
        stable_fields,
        function(field) {
            identical(
                as.character(log[[field]][[left]]),
                as.character(log[[field]][[right]])
            )
        },
        logical(1)
    )
    all(same_fields) &&
        identical(log$params[[left]], log$params[[right]])
}

.pb_log_edge_matches <- function(
    log,
    index,
    from,
    to,
    step,
    fun,
    pkg,
    params
) {
    identical(as.character(log$from[[index]]), as.character(from)) &&
        identical(as.character(log$to[[index]]), as.character(to)) &&
        identical(as.character(log$step[[index]]), as.character(step)) &&
        identical(as.character(log$fun[[index]]), as.character(fun)) &&
        identical(as.character(log$pkg[[index]]), as.character(pkg)) &&
        identical(log$params[[index]], params)
}

# For a single assay, a subset can repeat an earlier order after another
# selection. Only the most recent selection on that axis can be a duplicate.
.pb_edge_candidates <- function(log, rows, step) {
    if (step %in% .pb_subset_steps) {
        return(tail(rows[as.character(log$step[rows]) == step], 1L))
    }
    rows
}

.pb_unique_log_edges <- function(log, indices) {
    keep <- integer()
    for (index in indices) {
        candidates <- .pb_edge_candidates(log, keep, log$step[[index]])
        duplicate <- length(candidates) &&
            any(vapply(
                candidates,
                function(previous) {
                    .pb_log_edge_equal(
                        log,
                        previous,
                        index
                    )
                },
                logical(1)
            ))
        if (!duplicate) {
            keep <- c(keep, index)
        }
    }
    keep
}

.pb_lineage_parent_edge <- function(log, assay) {
    matches <- which(
        as.character(log$to) == assay &
            as.character(log$from) != assay
    )
    if (!length(matches)) {
        return(integer())
    }

    origins <- .pb_unique_log_edges(log, matches)
    if (length(origins) > 1L) {
        stop(
            "Contradictory processing history: different origins are ",
            "recorded for assay '",
            assay,
            "'.",
            call. = FALSE
        )
    }

    # Identical rows record one derivation; the first row is when it happened.
    matches[[1L]]
}

.pb_assay_data_identical <- function(left, right) {
    identical(as.matrix(left), as.matrix(right))
}

.pb_target_retry_status <- function(
    object,
    to,
    from,
    data,
    step,
    fun,
    params = list(),
    pkg = "proBatch",
    name = "intensity",
    artifacts = NULL,
    validate_virtual_data = TRUE
) {
    stopifnot(is(object, "ProBatchFeatures"))
    log <- get_operation_log(object)
    stored <- to %in% names(object)
    target_rows <- if (nrow(log)) {
        which(as.character(log$to) == to)
    } else {
        integer()
    }

    if (!stored && !length(target_rows)) {
        return("available")
    }

    .pb_lineage_parent_edge(log, to)
    exact_rows <- target_rows[vapply(
        target_rows,
        function(index) {
            .pb_log_edge_matches(
                log = log,
                index = index,
                from = from,
                to = to,
                step = step,
                fun = fun,
                pkg = pkg,
                params = params
            )
        },
        logical(1)
    )]
    if (!length(exact_rows)) {
        stop(
            "Assay '",
            to,
            "' already exists (stored or unstored) with a different source ",
            "assay, step, or parameters.",
            call. = FALSE
        )
    }

    .pb_lineage_from_log(object, to)
    if (!stored && !isTRUE(validate_virtual_data)) {
        .pb_assert_replay_source_current(object, to)
        self_rows <- target_rows[
            as.character(log$from[target_rows]) == to
        ]
        if (length(self_rows)) {
            stop(
                "Unstored assay '",
                to,
                "' includes additional in-place operations, so the result of ",
                "a single step cannot be stored under its name.",
                call. = FALSE
            )
        }
        return("virtual_idempotent")
    }
    payload <- .pb_assay_payload(object, assay_name = to, name = name)
    if (is.null(payload)) {
        stop(
            "Assay '",
            to,
            "' is recorded, but its data cannot be recomputed.",
            call. = FALSE
        )
    }
    if (!.pb_assay_data_identical(payload$matrix, data)) {
        stop(
            "Assay '",
            to,
            "' already exists (stored or unstored) with different data.",
            call. = FALSE
        )
    }
    if (stored && !is.null(artifacts)) {
        .pb_assert_step_artifacts_match(
            object[[to]],
            expected = artifacts,
            target = to
        )
    }

    if (stored) "stored_idempotent" else "virtual_idempotent"
}

# Subsetting the rows or columns of stored assays is logged as self edges with
# these reserved steps. Lineage views skip them; replay applies them.
.pb_subset_steps <- c(features = "subset_features", samples = "subset_samples")

.pb_is_subset_event <- function(log, rows) {
    reserved <- as.character(log$step[rows]) %in% .pb_subset_steps
    reserved &
        as.character(log$fun[rows]) == "[" &
        as.character(log$pkg[rows]) == "proBatch" &
        as.character(log$from[rows]) == as.character(log$to[rows])
}

.pb_lineage_from_log <- function(object, assay) {
    log <- get_operation_log(object)
    node <- as.character(assay)
    visited <- character()
    reverse_steps <- character()
    reverse_edges <- integer()
    lineage_nodes <- node
    # An ancestor's in-place operations count only when they ran before the
    # next lineage node was derived from it.
    derived_at <- Inf

    while (nrow(log)) {
        if (node %in% visited) {
            stop(
                "Contradictory processing history: following the source ",
                "assays leads back to assay '",
                node,
                "'.",
                call. = FALSE
            )
        }
        visited <- c(visited, node)
        matches <- which(as.character(log$to) == node)
        if (!length(matches)) {
            break
        }

        self_matches <- matches[as.character(log$from[matches]) == node]
        self_matches <- .pb_unique_log_edges(log, self_matches)
        self_matches <- self_matches[
            self_matches < derived_at & !.pb_is_subset_event(log, self_matches)
        ]
        if (length(self_matches)) {
            reverse_steps <- c(
                reverse_steps,
                rev(as.character(log$step[self_matches]))
            )
            reverse_edges <- c(reverse_edges, rev(self_matches))
        }

        parent <- .pb_lineage_parent_edge(log, node)
        if (!length(parent)) {
            break
        }
        reverse_steps <- c(reverse_steps, as.character(log$step[[parent]]))
        reverse_edges <- c(reverse_edges, parent)
        derived_at <- parent
        node <- as.character(log$from[[parent]])
        lineage_nodes <- c(lineage_nodes, node)
    }

    list(
        steps = rev(reverse_steps),
        root = node,
        nodes = lineage_nodes,
        edges = rev(reverse_edges)
    )
}

# Replay of a virtual assay starts from its nearest stored ancestor as stored
# now. Reject it when that ancestor was changed in place after the next lineage
# node was derived from it: its data no longer match the recorded lineage.
.pb_assert_replay_source_current <- function(object, assay) {
    log <- get_operation_log(object)
    nodes <- .pb_lineage_from_log(object, assay)$nodes
    stored <- which(nodes %in% names(object))
    if (!length(stored) || stored[[1L]] == 1L) {
        return(invisible(NULL))
    }
    source <- nodes[[stored[[1L]]]]
    derived <- nodes[[stored[[1L]] - 1L]]
    derived_at <- .pb_lineage_parent_edge(log, derived)
    self_rows <- which(
        as.character(log$from) == source & as.character(log$to) == source
    )
    later <- .pb_unique_log_edges(log, self_rows)
    later <- later[later > derived_at]
    if (length(later)) {
        stop(
            "Unstored assay '",
            assay,
            "' no longer matches its processing history: stored assay '",
            source,
            "' was changed in place by '",
            as.character(log$step[[later[[1L]]]]),
            "' after '",
            derived,
            "' was derived from it. Derive it again under a new name, or ",
            "apply in-place operations before deriving assays.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

# The stored assay that `assay` is read or replayed from, or NA.
.pb_replay_source <- function(object, assay) {
    if (assay %in% names(object)) {
        return(assay)
    }
    nodes <- .pb_lineage_from_log(object, assay)$nodes
    nodes[nodes %in% names(object)][1L]
}

# Virtual targets replayed from `assays` (`replayed`), and these with every
# assay derived from them (`removed`), in log order.
.pb_inplace_dependents <- function(object, assays) {
    log <- get_operation_log(object)
    targets <- unique(as.character(log$to))
    replayed <- Filter(
        function(target) .pb_replay_source(object, target) %in% assays,
        setdiff(targets, names(object))
    )
    removed <- replayed
    repeat {
        derived <- as.character(log$to[as.character(log$from) %in% removed])
        derived <- setdiff(derived, removed)
        if (!length(derived)) {
            break
        }
        removed <- c(removed, derived)
    }
    list(replayed = replayed, removed = intersect(targets, removed))
}

#' Retrieve the processing history of one assay
#'
#' Returns the recorded operations that led to the selected assay, in order from
#' the first assay of its history, including operations that change the feature
#' level, such as [pb_add_level()] and [pb_aggregate_level()]. [get_chain()]
#' follows the same rules. In-place operations are listed after the operation
#' that created their assay, in the order in which they were recorded; identical
#' records are listed only once. An in-place operation on a source assay is
#' included only if it was recorded before the next assay was derived from that
#' source; later ones never reached the selected assay's data. Subset records
#' ([ProBatchFeatures-subset]) are omitted. A contradictory history, with
#' different origins recorded for one assay or assays derived from each other,
#' causes an error.
#'
#' This function reads only the recorded history. It does not recompute assays,
#' need the packages that supplied the steps, or modify `object`. The first
#' assay need not still be stored in the object.
#'
#' @param object A `ProBatchFeatures` object.
#' @param assay One non-missing, non-empty assay name. `NULL` selects the
#'   current stored assay. Explicit names may refer to stored assays, unstored
#'   assays, or source assays in the operation log. Unknown names and a missing
#'   current assay cause an error.
#'
#' @return A list with `root`, the name of the first assay, and `operations`, an
#'   `S4Vectors::DataFrame` with columns `step`, `fun`, `from`, `to`, `params`,
#'   and `pkg`. Names and parameter lists are returned as recorded;
#'   timestamps and row names are omitted. An assay with no recorded operations
#'   returns itself as `root` and a zero-row `operations` with the same columns.
#' @export
#' @md
#' @examples
#' input <- matrix(
#'     1:4,
#'     nrow = 2,
#'     dimnames = list(c("f1", "f2"), c("s1", "s2"))
#' )
#' pbf <- ProBatchFeatures(input, name = "raw")
#' pb_assay_lineage(pbf)
#' transformed <- pb_transform(
#'     pbf,
#'     from = "feature::raw",
#'     steps = "log2",
#'     store_fast_steps = TRUE
#' )
#' pb_assay_lineage(transformed)
pb_assay_lineage <- function(object, assay = NULL) {
    if (!methods::is(object, "ProBatchFeatures")) {
        stop("`object` must be a ProBatchFeatures object.", call. = FALSE)
    }
    if (is.null(assay)) {
        assay <- pb_current_assay(object)
        if (!length(assay)) {
            stop("`object` has no current stored assay.", call. = FALSE)
        }
    }
    if (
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
    log <- get_operation_log(object)
    known <- assay %in%
        names(object) ||
        assay %in% as.character(log$to) ||
        assay %in% as.character(log$from)
    if (!known) {
        stop(
            "Assay '",
            assay,
            "' not found in object or operation log.",
            call. = FALSE
        )
    }
    lineage <- .pb_lineage_from_log(object, assay)
    fields <- c("step", "fun", "from", "to", "params", "pkg")
    operations <- log[lineage$edges, fields, drop = FALSE]
    rownames(operations) <- NULL
    list(root = lineage$root, operations = operations)
}

# A pipeline name covers the selected assay's level: its base is the target of
# the last level-changing lineage edge (or the root), followed by later steps.
.pb_pipeline_tokens <- function(object, assay) {
    lineage <- .pb_lineage_from_log(object, assay)
    log <- get_operation_log(object)
    level <- function(name) {
        if (grepl("::", name, fixed = TRUE)) sub("::.*$", "", name) else "feature"
    }
    base <- lineage$root
    steps <- lineage$steps
    for (index in rev(seq_along(lineage$edges))) {
        edge <- lineage$edges[[index]]
        to <- as.character(log$to[[edge]])
        if (!identical(level(as.character(log$from[[edge]])), level(to))) {
            base <- to
            steps <- steps[-seq_len(index)]
            break
        }
    }
    base_tokens <- rev(strsplit(
        .pb_assay_parts(base)$pipeline,
        "_on_",
        fixed = TRUE
    )[[1L]])
    c(base_tokens, steps)
}

#' Retrieve the processing steps as vector or single string
#' "combat_on_mediannorm_on_log"
#' @md
#' @param object A `ProBatchFeatures` object.
#' @param as_string logical(1). if `TRUE` returns the steps as a single string
#'   of the form `"combat_on_mediannorm_on_log"`.
#' @param assay Optional assay name. When supplied, return the steps of that
#'   assay's processing history, as [pb_assay_lineage()] does. When `NULL`,
#'   return the steps recorded for all assays together (the `chain` slot).
#' @return Character vector or string with the processing steps.
#' @details The recorded history is checked before the steps are returned. A
#'   contradictory history causes an error, including when `assay = NULL`.
#'
#'   The steps of an assay cover its complete history across levels, including
#'   steps that change the feature level, such as `add_level(protein)_byVar`
#'   from [pb_add_level()] or `aggregate_ProteinID` from [pb_aggregate_level()].
#'   They include the assay's own in-place operations, but not subset records
#'   ([ProBatchFeatures-subset]). In-place operations on a source assay are
#'   included only if they were recorded before the next assay was derived from
#'   that source, because later ones did not change the assay's data.
#' @example inst/examples/ProBatchFeatures-basic.R
#' @export
get_chain <- function(object, as_string = FALSE, assay = NULL) {
    stopifnot(is(object, "ProBatchFeatures"))
    ch <- if (is.null(assay)) {
        if (nrow(object@oplog)) {
            logged_targets <- unique(as.character(object@oplog$to))
            for (target in logged_targets) {
                .pb_lineage_from_log(object, target)
            }
        }
        object@chain
    } else {
        assay <- as.character(assay)
        if (length(assay) != 1L || is.na(assay) || !nzchar(assay)) {
            stop("`assay` must be one non-empty assay name.", call. = FALSE)
        }
        known <- assay %in%
            names(object) ||
            any(as.character(object@oplog$to) == assay) ||
            any(as.character(object@oplog$from) == assay)
        if (!known) {
            stop(
                "Assay '",
                assay,
                "' not found in object or operation log.",
                call. = FALSE
            )
        }
        .pb_lineage_from_log(object, assay)$steps
    }
    if (!as_string) {
        return(ch)
    }
    if (!length(ch)) {
        return("")
    }
    paste(rev(ch), collapse = "_on_")
}

#' Pipeline name of an assay
#' @md
#' @param object ProBatchFeatures
#' @param assay character(1) assay name; defaults to current assay
#' @return character(1) pipeline string like
#'   `"combat_on_medianNorm_on_log2_on_raw"` or `"raw"`
#' @details The name covers the selected assay's level. It starts from the
#'   pipeline of the assay created by the last operation that changed the
#'   feature level, such as [pb_add_level()] or [pb_aggregate_level()], or of
#'   the first assay when none did. Later steps follow, most recent first,
#'   joined by `_on_`. In-place operations count as in [get_chain()]. For
#'   example, protein-level data added to precursor data as `protein::raw`,
#'   filtered in place, then log-transformed, normalized, and corrected are
#'   named `"combat_on_medianNorm_on_log2_on_filterNA_on_raw"`. Use
#'   [get_chain()] or [pb_assay_lineage()] for the complete history across
#'   levels.
#'
#'   A contradictory history causes an error.
#' @example inst/examples/ProBatchFeatures-basic.R
#' @export
pb_pipeline_name <- function(object, assay = pb_current_assay(object)) {
    stopifnot(is(object, "ProBatchFeatures"))
    nm <- if (length(assay) == 1) assay else pb_current_assay(object)
    .pb_make_pipeline_name(.pb_pipeline_tokens(object, nm))
}

#' Current (latest) assay name
#' @md
#' @param object A `ProBatchFeatures` object.
#' @return character(1) name of the most recently stored assay
#' @example inst/examples/ProBatchFeatures-basic.R
#' @export
pb_current_assay <- function(object) {
    stopifnot(is(object, "ProBatchFeatures"))
    tail(names(object), 1)
}

.pb_apply_logged_step <- function(
    base_matrix,
    step,
    fun_name,
    params,
    pkg = "proBatch",
    sample_annotation = NULL
) {
    step <- as.character(step)
    fun_name <- as.character(fun_name)
    pkg <- as.character(pkg)
    params <- params %||% list()

    if (
        identical(pkg, "proBatch") &&
            identical(step, "filterNA") &&
            identical(fun_name, "filterNA")
    ) {
        replay_params <- params
        replay_params$inplace <- NULL
        return(do.call(
            .pb_filterNA_matrix,
            c(list(data_matrix = base_matrix), replay_params)
        ))
    }
    if (
        identical(pkg, "proBatch") &&
            identical(step, "groupfilterNA") &&
            identical(fun_name, "pb_groupfilterNA")
    ) {
        replay_params <- params
        replay_params$inplace <- NULL
        return(do.call(
            .pb_groupfilterNA_matrix,
            c(
                list(
                    data_matrix = base_matrix,
                    sample_annotation = sample_annotation
                ),
                replay_params
            )
        ))
    }

    registered_token <- NULL
    if (
        length(fun_name) == 1L &&
            !is.na(fun_name) &&
            nzchar(fun_name) &&
            pb_has_step(fun_name)
    ) {
        record <- .pb_lookup_step_record(fun_name)
        if (identical(record$package, pkg)) {
            registered_token <- fun_name
        }
    }

    if (!is.null(registered_token)) {
        resolution <- .pb_resolve_step(
            registered_token,
            package = pkg,
            require_available = TRUE
        )
        fun_candidate <- resolution$fun
    } else if (!identical(pkg, "proBatch")) {
        .pb_resolve_step(
            fun_name,
            package = pkg,
            require_available = TRUE
        )
    } else {
        fun_candidate <- NULL
        if (
            length(step) == 1L &&
                !is.na(step) &&
                nzchar(step) &&
                pb_has_step(step)
        ) {
            step_record <- .pb_lookup_step_record(step)
            if (identical(step_record$package, pkg)) {
                resolution <- .pb_resolve_step(
                    step,
                    package = pkg,
                    require_available = TRUE
                )
                fun_candidate <- resolution$fun
            }
        }

        if (is.null(fun_candidate) && step %in% c("log", "log2")) {
            log_base <- if (identical(step, "log2")) {
                params$log_base %||% 2
            } else {
                params$log_base %||% params$base %||% exp(1)
            }
            offset <- params$offset %||% params$pseudo %||% 1
            raw_result <- log_transform_dm.default(
                x = base_matrix,
                log_base = log_base,
                offset = offset
            )
            return(
                .pb_step_result_matrix_parts(
                    raw_result,
                    paste0("Result of recomputed step '", step, "'")
                )$data
            )
        }
        if (is.null(fun_candidate) && identical(step, "unlog")) {
            log_base <- params$log_base %||% params$base %||% 2
            offset <- params$offset %||% 1
            raw_result <- unlog_dm.default(
                x = base_matrix,
                log_base = log_base,
                offset = offset
            )
            return(
                .pb_step_result_matrix_parts(
                    raw_result,
                    paste0("Result of recomputed step '", step, "'")
                )$data
            )
        }

        if (
            is.null(fun_candidate) &&
                length(fun_name) == 1L &&
                !is.na(fun_name) &&
                nzchar(fun_name)
        ) {
            fun_candidate <- tryCatch(
                .pb_get_step_fun(fun_name, use_registry = FALSE),
                error = function(error) NULL
            )
        }
        if (
            is.null(fun_candidate) &&
                length(step) == 1L &&
                !is.na(step) &&
                nzchar(step)
        ) {
            fun_candidate <- tryCatch(
                .pb_get_step_fun(step, use_registry = FALSE),
                error = function(error) NULL
            )
        }
        if (is.null(fun_candidate)) {
            stop(
                "Unable to reconstruct fast step '",
                step,
                "' (function '",
                fun_name,
                "' not found)."
            )
        }
    }

    call_params <- .pb_enrich_step_params(
        fun = fun_candidate,
        params = params,
        sample_annotation = sample_annotation,
        sample_ids = colnames(base_matrix)
    )
    raw_result <- do.call(fun_candidate, c(list(base_matrix), call_params))
    .pb_step_result_matrix_parts(
        raw_result,
        paste0("Result of recomputed step '", step, "'")
    )$data
}

.pb_resolve_assay_from_log <- function(
    object,
    assay,
    name = "intensity",
    visited = character(),
    derived_at = Inf
) {
    if (!length(visited)) {
        .pb_assert_replay_source_current(object, assay)
    }

    if (assay %in% visited) {
        stop(
            "Contradictory processing history: following the source assays ",
            "leads back to assay '",
            assay,
            "'."
        )
    }

    if (assay %in% names(object)) {
        se <- object[[assay]]
        return(list(
            matrix = assay(se, i = name),
            colData = colData(se)
        ))
    }

    log <- get_operation_log(object)
    if (!nrow(log)) {
        return(NULL)
    }

    matches <- which(as.character(log$to) == assay)
    if (!length(matches)) {
        return(NULL)
    }

    idx <- .pb_lineage_parent_edge(log, assay)
    if (!length(idx)) {
        stop(
            "Unstored assay '",
            assay,
            "' cannot be recomputed: no source assay is recorded for it.",
            call. = FALSE
        )
    }
    entry <- log[idx, , drop = FALSE]
    from_assay <- as.character(entry$from[[1]])
    params <- entry$params[[1]] %||% list()
    step <- entry$step[[1]]
    fun_name <- entry$fun[[1]]
    pkg <- entry$pkg[[1]]

    base <- .pb_resolve_assay_from_log(
        object,
        from_assay,
        name,
        c(visited, assay),
        derived_at = idx
    )
    if (is.null(base)) {
        stop(
            "Unable to resolve base assay '",
            from_assay,
            "' for '",
            assay,
            "'."
        )
    }

    matrix <- .pb_apply_logged_step(
        base$matrix,
        step,
        fun_name,
        params,
        pkg = pkg,
        sample_annotation = base$colData
    )
    self_matches <- matches[as.character(log$from[matches]) == assay]
    self_matches <- .pb_unique_log_edges(log, self_matches)
    self_matches <- self_matches[self_matches < derived_at]
    col_data <- base$colData
    for (self_index in self_matches) {
        self_entry <- log[self_index, , drop = FALSE]
        if (.pb_is_subset_event(log, self_index)) {
            selected <- .pb_replay_subset(matrix, col_data, self_entry, assay)
            matrix <- selected$matrix
            col_data <- selected$colData
            next
        }
        matrix <- .pb_apply_logged_step(
            matrix,
            self_entry$step[[1]],
            self_entry$fun[[1]],
            self_entry$params[[1]] %||% list(),
            pkg = self_entry$pkg[[1]],
            sample_annotation = col_data
        )
    }
    list(matrix = matrix, colData = col_data)
}

# Apply a recorded subset event of `assay` to its replayed data and samples.
.pb_replay_subset <- function(matrix, col_data, entry, assay) {
    retained <- entry$params[[1L]]$retained
    samples <- entry$step[[1L]] == .pb_subset_steps[["samples"]]
    available <- if (samples) colnames(matrix) else rownames(matrix)
    if (!all(retained %in% available)) {
        stop(
            "The recorded subset of '",
            assay,
            "' does not match its recomputed data.",
            call. = FALSE
        )
    }
    if (samples) {
        return(list(
            matrix = matrix[, retained, drop = FALSE],
            colData = col_data[retained, , drop = FALSE]
        ))
    }
    list(matrix = matrix[retained, , drop = FALSE], colData = col_data)
}

.pb_assay_payload <- function(object, assay_name, name = "intensity") {
    if (assay_name %in% names(object)) {
        se <- object[[assay_name]]
        return(list(
            matrix = assay(se, i = name),
            colData = colData(se),
            stored = TRUE
        ))
    }

    resolved <- .pb_resolve_assay_from_log(object, assay_name, name = name)
    if (is.null(resolved)) {
        return(NULL)
    }

    list(
        matrix = resolved$matrix,
        colData = resolved$colData,
        stored = FALSE
    )
}

.pb_coldata_for_assay <- function(object, assay) {
    if (assay %in% names(object)) {
        se <- object[[assay]]
        return(colData(se))
    }

    payload <- .pb_assay_payload(object, assay_name = assay, name = "intensity")
    if (is.null(payload)) {
        stop("Unable to retrieve colData for assay '", assay, "'.")
    }
    payload$colData
}

# rowData of the stored assay that `assay` is read or replayed from, selected
# by identifier for `features`, which are a subset of that assay's features.
.pb_rowdata_for_assay <- function(object, assay, features) {
    source <- .pb_replay_source(object, assay)
    if (is.null(features) || is.na(source)) {
        return(NULL)
    }
    rowData(object[[source]])[features, , drop = FALSE]
}

.pb_enrich_step_params <- function(
    object = NULL,
    assay = NULL,
    fun,
    params,
    sample_annotation = NULL,
    sample_ids = NULL
) {
    if (is.null(params)) {
        params <- list()
    } else if (!is.list(params)) {
        params <- list(params)
    }
    fun_formals <- tryCatch(
        names(formals(fun)),
        error = function(...) character()
    )
    needs_sa <- "sample_annotation" %in% fun_formals
    has_sa <- !is.null(params) &&
        length(params) &&
        "sample_annotation" %in% names(params) &&
        !is.null(params[["sample_annotation"]])

    if (needs_sa || has_sa) {
        cd <- if (has_sa) params[["sample_annotation"]] else sample_annotation
        if (is.null(cd) && needs_sa) {
            if (!is.null(object) && !is.null(assay)) {
                cd <- .pb_coldata_for_assay(object, assay)
            } else {
                stop(
                    "Sample annotation is required to run this step.",
                    call. = FALSE
                )
            }
        }

        if (!is.null(cd) && !is.null(sample_ids)) {
            cd <- as.data.frame(cd)
            sample_id_col <- params[["sample_id_col"]]
            if (is.null(sample_id_col)) {
                formal_id_col <- tryCatch(
                    formals(fun)[["sample_id_col"]],
                    error = function(...) NULL
                )
                if (
                    is.character(formal_id_col) &&
                        length(formal_id_col) == 1L &&
                        !is.na(formal_id_col) &&
                        nzchar(formal_id_col)
                ) {
                    sample_id_col <- formal_id_col
                }
            }
            cd <- .align_sample_annotation(
                cd,
                sample_ids = sample_ids,
                sample_id_col = sample_id_col
            )
            rownames(cd) <- sample_ids
        }
        if (!is.null(cd)) {
            params$sample_annotation <- as.data.frame(cd)
        }
    }

    params
}

.pb_step_invocation <- function(fun_or_name, step) {
    if (
        is.character(fun_or_name) &&
            length(fun_or_name) == 1L &&
            !is.na(fun_or_name) &&
            nzchar(fun_or_name) &&
            pb_has_step(fun_or_name)
    ) {
        return(.pb_resolve_step(fun_or_name, require_available = TRUE))
    }

    fun <- .pb_get_step_fun(fun_or_name)
    logged_name <- if (
        is.character(fun_or_name) &&
            length(fun_or_name) == 1L &&
            !is.na(fun_or_name) &&
            nzchar(fun_or_name)
    ) {
        fun_or_name
    } else {
        as.character(step)
    }
    list(
        input_name = logged_name,
        name = logged_name,
        fun = fun,
        package = "proBatch",
        available = TRUE,
        registered = FALSE
    )
}


#' Extract the matrix of a stored or unstored assay
#'
#' Stored assays are read directly. An unstored assay is recomputed with its
#' recorded steps; this fails with guidance if a step is no longer registered or
#' available. It also fails if the stored assay from which the unstored assay
#' was derived was later changed in place or subset, because the stored data no
#' longer match the recorded history. A contradictory history also causes an
#' error.
#' @md
#' @param object A `ProBatchFeatures` object.
#' @param assay Assay name; defaults to the current assay.
#' @param name Name of the matrix to read from the underlying
#'   `SummarizedExperiment`.
#' @param strict Logical; if `TRUE`, apply [pb_validate_matrix()] to the
#'   extracted or recomputed matrix without coercion. The default preserves
#'   matrix-like storage and assays with unnamed features.
#' @return Assay data with features in rows and samples in columns. In-memory
#'   assays return a matrix; HDF5-backed assays may return a `DelayedMatrix`.
#'   With `strict = TRUE`, returns a numeric matrix with nonempty dimensions
#'   and unique row and column names that are not missing, empty, or only
#'   whitespace. `NA` and nonfinite values are allowed; a `DelayedMatrix` fails
#'   strict validation.
#' @example inst/examples/ProBatchFeatures-basic.R
#' @export
pb_assay_matrix <- function(
    object,
    assay = NULL,
    name = "intensity",
    strict = FALSE
) {
    if (!is.logical(strict) || length(strict) != 1L || is.na(strict)) {
        stop("`strict` must be TRUE or FALSE.", call. = FALSE)
    }
    if (is.null(assay)) {
        assay <- pb_current_assay(object)
        message("`assay` not provided, using the most recent assay: ", assay)
    } else {
        message("Using assay: ", assay)
    }
    payload <- .pb_assay_payload(object, assay_name = assay, name = name)
    if (is.null(payload)) {
        stop("Assay '", assay, "' not found in object or operation log.")
    }
    if (!isTRUE(payload$stored)) {
        message("Assay '", assay, "' not stored; computed from operation log.")
    }
    if (strict) {
        .pb_validate_matrix(payload$matrix, paste0("Assay '", assay, "'"))
    }
    payload$matrix
}

#' Get current assay as LONG (via proBatch::matrix_to_long)
#' @md
#' @param object A `ProBatchFeatures` object.
#' @param feature_id_col Column name used for feature
#'   identifiers in the long table.
#' @param sample_id_col Column name used for sample
#'   identifiers in the long table.
#' @param measure_col Column name containing measured values in the long table.
#' @param pbf_name Assay name whose intensities should be returned in long form.
#' @return tibble/data.frame containing one row per feature-sample combination
#' @example inst/examples/ProBatchFeatures-basic.R
#' @export
pb_as_long <- function(
    object,
    feature_id_col = "feature_label",
    sample_id_col = "FullRunName",
    measure_col = "Intensity",
    pbf_name = pb_current_assay(object)
) {
    payload <- .pb_assay_payload(
        object,
        assay_name = pbf_name,
        name = "intensity"
    )
    if (is.null(payload)) {
        stop("Assay '", pbf_name, "' not found in object or operation log.")
    }

    if (isTRUE(payload$stored)) {
        message("Using stored assay '", pbf_name, "'.")
    }

    matrix_to_long(
        data_matrix = payload$matrix,
        sample_annotation = as.data.frame(payload$colData),
        feature_id_col = feature_id_col,
        measure_col = measure_col,
        sample_id_col = sample_id_col
    )
}

#' Get an assay matrix (wide)
#' @md
#' @param object A `ProBatchFeatures` object.
#' @param assay Assay name; defaults to the current assay.
#' @param name Name of the matrix inside the `SummarizedExperiment` to return.
#' @return Numeric matrix-like data corresponding to the requested assay.
#'   HDF5-backed assays may return a `DelayedMatrix` without coercion.
#' @example inst/examples/ProBatchFeatures-basic.R
#' @export
pb_as_wide <- function(
    object,
    assay = pb_current_assay(object),
    name = "intensity"
) {
    stopifnot(is(object, "ProBatchFeatures"))
    pb_assay_matrix(object, assay = assay, name = name)
}

# ---------------------------
# Internal core: add assay + link + log (atomic)
# ---------------------------

.pb_add_log_entry <- function(
    object,
    step,
    fun,
    from,
    to,
    params,
    pkg = "proBatch"
) {
    fun_name <- if (is.character(fun)) fun else deparse(substitute(fun))
    from <- as.character(from)
    to <- as.character(to)
    pkg <- as.character(pkg)
    self_edge <- identical(from, to)
    if (self_edge) {
        target_has_origin <- to %in%
            names(object) ||
            (nrow(object@oplog) &&
                any(
                    as.character(object@oplog$to) == to &
                        as.character(object@oplog$from) != to
                ))
        if (!target_has_origin) {
            stop(
                "An in-place operation can be recorded only for a stored or ",
                "unstored assay; '",
                to,
                "' does not exist.",
                call. = FALSE
            )
        }
    }

    if (nrow(object@oplog)) {
        target_rows <- which(as.character(object@oplog$to) == to)
        if (self_edge) {
            target_rows <- .pb_edge_candidates(object@oplog, target_rows, step)
        }
        exact_rows <- target_rows[vapply(
            target_rows,
            function(index) {
                .pb_log_edge_matches(
                    log = object@oplog,
                    index = index,
                    from = from,
                    to = to,
                    step = step,
                    fun = fun_name,
                    pkg = pkg,
                    params = params
                )
            },
            logical(1)
        )]

        if (!self_edge) {
            parent_rows <- target_rows[
                as.character(object@oplog$from[target_rows]) != to
            ]
            if (length(parent_rows)) {
                all_same <- all(vapply(
                    parent_rows,
                    function(index) {
                        .pb_log_edge_matches(
                            log = object@oplog,
                            index = index,
                            from = from,
                            to = to,
                            step = step,
                            fun = fun_name,
                            pkg = pkg,
                            params = params
                        )
                    },
                    logical(1)
                ))
                if (all_same) {
                    return(object)
                }
                stop(
                    "Assay '",
                    to,
                    "' is already recorded with a different source assay, ",
                    "step, or parameters.",
                    call. = FALSE
                )
            }
        } else {
            if (length(exact_rows)) {
                return(object)
            }
        }
    }

    if (!self_edge) {
        ancestry <- .pb_lineage_from_log(object, from)$nodes
        if (to %in% ancestry) {
            stop(
                "Assay '",
                to,
                "' cannot be derived from '",
                from,
                "', which was itself derived from '",
                to,
                "'.",
                call. = FALSE
            )
        }
    }

    entry <- DataFrame(
        step = step,
        fun = fun_name,
        from = from,
        to = to,
        params = I(list(params)),
        timestamp = .pb_now(),
        pkg = pkg
    )
    object@oplog <- rbind(object@oplog, entry)
    if (!.pb_is_subset_event(entry, 1L)) {
        object@chain <- c(object@chain, step)
    }
    object
}

.pb_add_assay_with_link <- function(
    object,
    se,
    to,
    from,
    step = NULL,
    fun = NULL,
    params = list(),
    pkg = "proBatch",
    lineage_from = from,
    retry_status = NULL,
    source_resolved = FALSE,
    record_link_status = TRUE
) {
    original_names <- names(object)
    stopifnot(
        is.character(to),
        length(to) == 1L,
        is.character(from),
        length(from) == 1L
    )

    has_from <- from %in% names(object)
    if (!has_from && !isTRUE(source_resolved)) {
        resolved <- .pb_resolve_assay_from_log(object, from, name = "intensity")
        if (is.null(resolved)) {
            stop(
                "Assay '",
                from,
                "' not found in object or operation log; cannot link."
            )
        }
    }

    target_exists <- to %in%
        names(object) ||
        (nrow(object@oplog) &&
            any(as.character(object@oplog$to) == to))
    if (is.null(retry_status)) {
        retry_status <- "available"
    }
    if (target_exists && identical(retry_status, "available")) {
        if (is.null(step) || is.null(fun)) {
            stop(
                "Assay '",
                to,
                "' already exists (stored or unstored); its step and function ",
                "are required to check for a repeated call.",
                call. = FALSE
            )
        }
        retry_status <- .pb_target_retry_status(
            object = object,
            to = to,
            from = lineage_from,
            data = assay(se, "intensity"),
            step = step,
            fun = fun,
            params = params,
            pkg = pkg
        )
        if (identical(retry_status, "stored_idempotent")) {
            return(object)
        }
    }

    # Harmonize colData (throws if incompatible)
    se <- .pb_harmonize_colData(object, se, from_assay = from)

    # Add assay
    object <- addAssay(object, se, name = to)

    # Best-effort 1:1 link only for unique feature rownames.
    # Duplicate rownames can trigger addAssayLinkOneToOne() failures.
    ok_link <- FALSE
    if (has_from) {
        r_to <- rownames(assay(object[[to]], "intensity"))
        r_from <- rownames(assay(object[[from]], "intensity"))
        can_link_1to1 <- !is.null(r_to) &&
            !is.null(r_from) &&
            !anyDuplicated(r_to) &&
            !anyDuplicated(r_from) &&
            setequal(r_to, r_from)
        if (can_link_1to1) {
            object <- addAssayLinkOneToOne(object, from = from, to = to)
            ok_link <- TRUE
        }
    }
    if (isTRUE(record_link_status)) {
        metadata(object)$linked_last <- ok_link
    }

    if (!(from %in% original_names) && from %in% names(object)) {
        object <- object[names(object) != from]
    }

    object
}

# ---------------------------
# Shared step-result finalization and one-step application
# ---------------------------

.pb_finalize_step_result <- function(
    object,
    from,
    step,
    fun_name,
    fun_package,
    params,
    result_parts,
    source_matrix,
    from_data = from,
    source_col_data = NULL,
    store = TRUE,
    new_level = NULL,
    to_override = NULL,
    backend = c("auto", "memory", "hdf5"),
    hdf5_path = NULL,
    allow_unnamed_features = TRUE,
    allow_blank_identifiers = TRUE,
    validate_virtual_data = TRUE,
    record_link_status = TRUE
) {
    backend <- match.arg(backend)
    to <- .pb_step_target_name(
        from = from,
        step = step,
        new_level = new_level,
        to_override = to_override
    )
    result_matrix <- .pb_adapter_validate_output(
        result_parts$data,
        input_matrix = source_matrix,
        missing = "keep",
        samples = "exact",
        allow_unnamed_features = allow_unnamed_features,
        allow_blank_identifiers = allow_blank_identifiers
    )

    retry_artifacts <- if (isTRUE(result_parts$structured)) {
        result_parts$artifacts
    } else {
        NULL
    }
    retry_status <- .pb_target_retry_status(
        object = object,
        to = to,
        from = from,
        data = result_matrix,
        step = step,
        fun = fun_name,
        params = params,
        pkg = fun_package,
        artifacts = retry_artifacts,
        validate_virtual_data = validate_virtual_data
    )

    saved_assay <- NULL
    if (store) {
        if (identical(retry_status, "stored_idempotent")) {
            saved_assay <- to
        } else {
            materialized <- .pb_materialize_matrix(
                result_matrix,
                backend = backend,
                hdf5_path = hdf5_path
            )
            if (is.null(source_col_data)) {
                source_col_data <- .pb_coldata_for_assay(object, from_data)
            }
            se <- SummarizedExperiment(
                assays = list(intensity = materialized),
                rowData = .pb_rowdata_for_assay(
                    object,
                    from_data,
                    rownames(result_matrix)
                ),
                colData = source_col_data
            )
            if (isTRUE(result_parts$structured)) {
                se <- .pb_attach_step_artifacts(se, result_parts$artifacts)
            }
            object <- .pb_add_assay_with_link(
                object,
                se,
                to = to,
                from = from_data,
                step = step,
                fun = fun_name,
                params = params,
                pkg = fun_package,
                lineage_from = from,
                retry_status = retry_status,
                source_resolved = !(from_data %in% names(object)),
                record_link_status = record_link_status
            )
            saved_assay <- to
        }
    }

    object <- .pb_add_log_entry(
        object,
        step = step,
        fun = fun_name,
        from = from,
        to = to,
        params = params,
        pkg = fun_package
    )

    list(
        object = object,
        assay = saved_assay,
        matrix = result_matrix,
        to = to
    )
}

#' Apply a single step to an assay, optionally store result, always log
#' @param object ProBatchFeatures
#' @param from assay name (e.g., "peptide::raw")
#' @param step character step id (e.g., "log2", "medianNorm", "combat")
#' @param fun function or name in registry
#' @param params list of parameters for fun
#' @param store logical: store result as new assay?
#' @param new_level optional level label for the new assay (defaults to
#'   level parsed from 'from')
#' @param to_override optional assay name override for the stored result
#' @param backend "memory","hdf5","auto"
#' @param hdf5_path optional filepath for HDF5Array
#' @return list(object=updated, assay=assay_name_or_NULL,
#'   matrix=the_result_matrix)
#'
#' Note: This is an internal function; users should typically use
#' pb_transform() or pb_eval(). Do not export.
#' @noRd
.pb_apply_step <- function(
    object,
    from,
    step,
    fun,
    params = list(),
    store = TRUE,
    new_level = NULL,
    to_override = NULL,
    backend = c("auto", "memory", "hdf5"),
    hdf5_path = NULL,
    .base_m = NULL,
    from_data = from
) {
    backend <- match.arg(backend)
    stopifnot(is(object, "ProBatchFeatures"))

    invocation <- .pb_step_invocation(fun, step = step)
    fun_name <- invocation$name
    fun_package <- invocation$package
    base_m <- if (!is.null(.base_m)) {
        .base_m
    } else {
        suppressMessages(
            pb_assay_matrix(object, assay = from_data)
        )
    }
    .pb_validate_matrix(base_m, paste0("Step '", step, "' input"))

    logged_params <- if (is.null(params)) {
        list()
    } else if (is.list(params)) {
        params
    } else {
        list(params)
    }
    call_params <- .pb_enrich_step_params(
        object = object,
        assay = from_data,
        fun = invocation$fun,
        params = logged_params,
        sample_ids = colnames(base_m)
    )
    raw_result <- do.call(invocation$fun, c(list(base_m), call_params))
    result_parts <- .pb_step_result_matrix_parts(
        raw_result,
        paste0("Step '", step, "' result")
    )
    .pb_finalize_step_result(
        object = object,
        from = from,
        step = step,
        fun_name = fun_name,
        fun_package = fun_package,
        params = logged_params,
        result_parts = result_parts,
        source_matrix = base_m,
        from_data = from_data,
        store = store,
        new_level = new_level,
        to_override = to_override,
        backend = backend,
        hdf5_path = hdf5_path
    )
}

# ---------------------------
# Sequences / Pipelines
# ---------------------------

#' Compute a pipeline and optionally store only the final result
#' @md
#' @param object A `ProBatchFeatures` object.
#' @param from Assay name to start the pipeline from.
#' @param steps character vector, e.g. c("log2","medianNorm","combat").
#'   Use [pb_list_steps()] to list registered steps, including
#'   `"imputeConstant"` and `"imputeMinimum"` (see [simple_impute_dm()]).
#' @param funs Optional same-length vector or list of functions, or of main
#'   names or aliases of registered steps (default: `steps`). Registered
#'   aliases are recorded under the main name.
#' @param params_list list of parameter lists (same length as steps)
#' @param level Optional level label to assign to the generated assay(s).
#' @param store_fast_steps Logical; if `FALSE`, intermediate steps listed in
#'   `fast_steps` are computed but not stored. A final `log` or `log2` step is
#'   not stored either, unless `final_name` is supplied. Setting
#'   `store_fast_steps = TRUE` stores it; other final steps are
#'   always stored.
#' @param fast_steps Steps treated as fast (default:
#'   `c("log", "log2", "medianNorm")`).
#' @param store_intermediate logical; if TRUE store every step
#'   (overrides fast behavior)
#' @param final_name Optional name of the final assay in
#'   `<level>::<pipeline>` form. It must differ from `from`. A name that a
#'   stored or unstored assay already uses causes an error, unless the call
#'   repeats the one that created that assay. Supplying a name stores the final
#'   result even for a log step.
#' @param backend "memory","hdf5","auto"
#' @param hdf5_path Optional file path used when `backend = "hdf5"`.
#' @return ProBatchFeatures with the requested steps recorded and, if stored,
#'   the resulting assay added
#' @details Registered steps are recorded with their main name and package. When
#'   a step returns [pb_step_result()] and its assay is stored, the additional
#'   results are available through [pb_step_artifacts()]. Step results must
#'   retain all samples in input order; an input-ordered feature subset is
#'   allowed. A stored result keeps the `rowData` of the stored assay its input
#'   is read or recomputed from, for the retained features. Before each step is
#'   run, its input must satisfy [pb_validate_matrix()], including matrices
#'   passed from earlier steps. Missing, empty, or whitespace-only row or column
#'   names and matrix-like inputs such as `DelayedMatrix` now cause an error
#'   before the method runs. How missing and nonfinite values are handled
#'   depends on the method.
#'
#'   An unstored assay cannot be created again or used as `from` once the
#'   stored assay it is recomputed from was changed in place or subset after
#'   the unstored assay was derived; derive it again under a new name, for
#'   example from an assay filtered with `inplace = FALSE`.
#'
#' @example inst/examples/ProBatchFeatures-basic.R
#'
#' @export
pb_transform <- function(
    object,
    from,
    steps,
    funs = NULL,
    params_list = NULL,
    level = NULL,
    store_fast_steps = FALSE,
    fast_steps = c("log", "log2", "medianNorm"),
    store_intermediate = FALSE,
    final_name = NULL,
    backend = c("auto", "memory", "hdf5"),
    hdf5_path = NULL
) {
    backend <- match.arg(backend)
    stopifnot(is(object, "ProBatchFeatures"))
    if (is.null(funs)) {
        funs <- steps
    }
    if (is.null(params_list)) {
        params_list <-
            replicate(length(steps), list(), simplify = FALSE)
    }
    stopifnot(
        length(steps) == length(funs),
        length(steps) == length(params_list)
    )
    if (!is.null(final_name)) {
        .pb_assay_parts(final_name, strict = TRUE)
        if (identical(final_name, from)) {
            stop(
                "`final_name` conflicts with the source assay '",
                from,
                "'.",
                call. = FALSE
            )
        }
    }

    cur_from <- from
    cur_from_data <- from
    base_m <- NULL

    for (k in seq_along(steps)) {
        step <- steps[[k]]
        fun <- funs[[k]]
        par <- params_list[[k]]

        step_label <- step
        is_fast <- .pb_is_fast_step(step_label, fast_steps)
        is_final <- k == length(steps)
        # Only "log"/"log2" are treated as ephemeral fast steps by default.
        is_ephemeral_fast <- is_fast && step_label %in% c("log", "log2")
        store_this <- if (store_intermediate) {
            TRUE
        } else if (is_ephemeral_fast) {
            if (is_final && !is.null(final_name)) TRUE else store_fast_steps
        } else if (is_final) {
            TRUE
        } else if (is_fast) {
            store_fast_steps
        } else {
            TRUE
        }

        use_final_name <- k == length(steps) && !is.null(final_name)
        out <- .pb_apply_step(
            object = object,
            from = cur_from,
            step = step_label,
            fun = fun,
            params = par,
            store = store_this,
            new_level = level,
            to_override = if (use_final_name) final_name else NULL,
            backend = backend,
            hdf5_path = hdf5_path,
            .base_m = base_m,
            from_data = cur_from_data
        )
        object <- out$object
        base_m <- out$matrix
        cur_from <- out$to %||% cur_from
        if (store_this) {
            cur_from_data <- out$assay %||% cur_from_data
        }
    }
    object
}

#' Store a step result that was computed outside proBatch
#'
#' Validates and stores a precomputed, matrix-valued [pb_step_result()] under
#' the same rules for feature and sample names, storage, assay names, and
#' processing history as [pb_transform()]. The registered step is used only for
#' its name and package; its function is never run.
#'
#' proBatch checks the structure of the result, the step, the name of the new
#' assay, and the feature and sample names against the source assay. You are
#' responsible for making sure that `result` was actually computed by `step`
#' with `params`. The additional results are stored without checks.
#'
#' The result is always stored. An unstored assay that was derived by the same
#' single step may become stored without being recomputed; an unstored assay
#' with additional in-place operations is rejected, as is one whose stored
#' source was changed in place or subset after it was derived. Repeating the
#' call returns the object unchanged if the source assay, the matrix, the step
#' and its package, the parameters, and the additional results are all
#' identical. Any difference under the same assay name causes an error.
#'
#' The stored assay keeps the `rowData` of the stored assay that `from` is
#' read or recomputed from, for the retained features.
#'
#' @param object A `ProBatchFeatures` object.
#' @param from Name of a stored or unstored source assay.
#' @param step The main name or an alias of one registered step. The operation
#'   log keeps the supplied name and also records the main name and the package.
#' @param result A [pb_step_result()] containing a numeric feature-by-sample
#'   matrix and a list of additional results. It must retain every source sample
#'   in source order and may retain an input-ordered feature subset. The matrix
#'   must satisfy [pb_validate_matrix()]; `NA` and nonfinite values are allowed
#'   without filling, dropping, or otherwise repairing the supplied data.
#' @param params A list recorded exactly as supplied in the operation log.
#' @param final_name Optional name of the new assay in `<level>::<pipeline>`
#'   form. `NULL` uses the one-step naming convention of [pb_transform()].
#' @param backend Storage backend: `"auto"`, `"memory"`, or `"hdf5"`.
#' @param hdf5_path Optional file path used with the HDF5 backend. Without the
#'   HDF5Array package, the data are kept in memory.
#'
#' @return The updated `ProBatchFeatures` object with the result stored.
#' @export
#' @md
#' @examples
#' local({
#'     input <- matrix(
#'         1:4,
#'         nrow = 2,
#'         dimnames = list(c("f1", "f2"), c("s1", "s2"))
#'     )
#'     pbf <- ProBatchFeatures(input, name = "raw")
#'     example_package <- "proBatchExamplePackage"
#'     example_step <- function(m, multiplier = 1) m * multiplier
#'     on.exit(pb_unregister_steps(example_package), add = TRUE)
#'     pb_register_step(
#'         "example_precomputed",
#'         example_step,
#'         package = example_package
#'     )
#'     computed <- example_step(input, multiplier = 2)
#'     result <- pb_step_result(computed, list(converged = TRUE))
#'     updated <- pb_materialize_step_result(
#'         pbf,
#'         from = "feature::raw",
#'         step = "example_precomputed",
#'         result = result,
#'         params = list(multiplier = 2),
#'         final_name = "feature::example_result",
#'         backend = "memory"
#'     )
#'     pb_step_artifacts(updated, "feature::example_result")
#' })
pb_materialize_step_result <- function(
    object,
    from,
    step,
    result,
    params = list(),
    final_name = NULL,
    backend = c("auto", "memory", "hdf5"),
    hdf5_path = NULL
) {
    if (!is(object, "ProBatchFeatures")) {
        stop("`object` must be a ProBatchFeatures object.", call. = FALSE)
    }
    backend <- match.arg(backend)
    from <- .pb_registry_character_scalar(from, "from")
    step <- .pb_registry_character_scalar(step, "step")
    if (!inherits(result, "pb_step_result")) {
        stop("`result` must be a pb_step_result.", call. = FALSE)
    }
    result_parts <- .pb_step_result_matrix_parts(
        result,
        "`result`"
    )
    if (!is.list(params)) {
        stop("`params` must be a list.", call. = FALSE)
    }
    if (!is.null(final_name)) {
        .pb_assay_parts(final_name, strict = TRUE)
        if (identical(final_name, from)) {
            stop(
                "`final_name` conflicts with the source assay '",
                from,
                "'.",
                call. = FALSE
            )
        }
    }

    resolution <- .pb_resolve_step(step, require_available = FALSE)
    source <- .pb_assay_payload(object, assay_name = from, name = "intensity")
    if (is.null(source)) {
        stop("Assay '", from, "' not found in object or operation log.")
    }

    finalized <- .pb_finalize_step_result(
        object = object,
        from = from,
        step = step,
        fun_name = resolution$name,
        fun_package = resolution$package,
        params = params,
        result_parts = result_parts,
        source_matrix = source$matrix,
        from_data = from,
        source_col_data = source$colData,
        store = TRUE,
        to_override = final_name,
        backend = backend,
        hdf5_path = hdf5_path,
        allow_unnamed_features = FALSE,
        allow_blank_identifiers = FALSE,
        validate_virtual_data = FALSE,
        record_link_status = FALSE
    )
    finalized$object
}

#' Evaluate a pipeline and return the matrix, without storing
#' @md
#' @param object ProBatchFeatures
#' @param from assay name (e.g., "peptide::raw")
#' @param steps character vector, e.g. c("log2","medianNorm","combat")
#' @param funs Optional same-length vector or list of functions, or of main
#'   names or aliases of registered steps (default: `steps`).
#' @param params_list list of parameter lists (same length as steps)
#' @return Numeric matrix (features x samples). If a step returns a
#'   [pb_step_result()], only its validated `data` component is returned; the
#'   additional results are not stored. Every step must retain all samples in
#'   input order and may return an input-ordered feature subset.
#' @details Before each step is run, its input must satisfy
#'   [pb_validate_matrix()], including matrices returned by earlier steps.
#'   Missing, empty, or whitespace-only row or column names and matrix-like
#'   inputs such as `DelayedMatrix` now cause an error before the method runs.
#'   How missing and nonfinite values are handled depends on the method.
#' @example inst/examples/ProBatchFeatures-basic.R
#'
#' @export
pb_eval <- function(
    object,
    from,
    steps,
    funs = NULL,
    params_list = NULL
) {
    stopifnot(is(object, "ProBatchFeatures"))
    if (is.null(funs)) {
        funs <- steps
    }
    if (is.null(params_list)) {
        params_list <-
            replicate(length(steps), list(), simplify = FALSE)
    }
    stopifnot(
        length(steps) == length(funs),
        length(steps) == length(params_list)
    )

    m <- pb_assay_matrix(object, from)
    for (k in seq_along(steps)) {
        invocation <- .pb_step_invocation(funs[[k]], step = steps[[k]])
        .pb_validate_matrix(m, paste0("Step '", steps[[k]], "' input"))
        logged_params <- if (is.null(params_list[[k]])) {
            list()
        } else if (is.list(params_list[[k]])) {
            params_list[[k]]
        } else {
            list(params_list[[k]])
        }
        call_params <- .pb_enrich_step_params(
            object = object,
            assay = from,
            fun = invocation$fun,
            params = logged_params,
            sample_ids = colnames(m)
        )
        raw_result <- do.call(invocation$fun, c(list(m), call_params))
        result_parts <- .pb_step_result_matrix_parts(
            raw_result,
            paste0("Step '", steps[[k]], "' result")
        )
        next_m <- .pb_adapter_validate_output(
            result_parts$data,
            input_matrix = m,
            missing = "keep",
            samples = "exact",
            allow_unnamed_features = TRUE,
            allow_blank_identifiers = TRUE
        )
        m <- next_m
    }
    m
}

# ---------------------------
# Linking across levels (use aggregateFeatures for many-to-one)
# ---------------------------

#' Aggregate features (e.g., peptide -> protein) and store as new level
#'
#' Summarizes a stored assay with [QFeatures::aggregateFeatures()] and links
#' the new assay to its source. The summarized values are stored in the
#' `intensity` entry that proBatch functions read; the QFeatures count of
#' aggregated non-missing features per sample is kept in the `aggcounts`
#' entry.
#'
#' Repeating a call with identical data and settings returns `object`
#' unchanged. If another stored or unstored assay already uses the name
#' `<new_level>::<new_pipeline>`, the call stops with an error, so choose a
#' different `new_level` or `new_pipeline`.
#'
#' @param object ProBatchFeatures
#' @param from Name of a stored assay (e.g., "peptide::raw").
#' @param feature_var name of a column in rowData(from) holding group
#'   labels (e.g. protein IDs). Assays stored by [pb_transform()] or
#'   [pb_materialize_step_result()] keep the rowData of their source assay.
#' @param fun summarization function (e.g., matrixStats::colMedians), or name
#' @param new_level new level label (e.g., "protein")
#' @param new_pipeline optional pipeline name (default carries over from 'from')
#' @return ProBatchFeatures with an additional aggregated assay appended, or
#'   `object` unchanged for a repeated call.
#' @example inst/examples/ProBatchFeatures-basic.R
#' @md
#' @export
pb_aggregate_level <- function(
    object,
    from,
    feature_var,
    fun = colMedians,
    new_level = "protein",
    new_pipeline = NULL
) {
    stopifnot(is(object, "ProBatchFeatures"))
    if (!(from %in% names(object))) {
        stop("Assay '", from, "' is not stored in the object.", call. = FALSE)
    }
    from_parts <- strsplit(from, "::", fixed = TRUE)[[1]]
    from_pipeline <- if (length(from_parts) >= 2) from_parts[2] else "raw"
    pipeline <- new_pipeline %||% from_pipeline
    to <- .pb_assay_name(new_level, pipeline)
    .pb_assay_parts(to, strict = TRUE)
    step <- paste0("aggregate_", feature_var)
    fun_name <- if (is.character(fun)) fun else "aggregate"
    params <- list(fcol = feature_var)

    # QFeatures names the summarized values "assay"; proBatch reads "intensity".
    aggregated <- aggregateFeatures(
        object[[from]],
        fcol = feature_var,
        fun = fun
    )
    assayNames(aggregated)[[1L]] <- "intensity"

    retry_status <- tryCatch(
        .pb_target_retry_status(
            object = object,
            to = to,
            from = from,
            data = assay(aggregated, "intensity"),
            step = step,
            fun = fun_name,
            params = params
        ),
        error = function(error) {
            stop(
                conditionMessage(error),
                " Use a different `new_level` or `new_pipeline`.",
                call. = FALSE
            )
        }
    )
    if (identical(retry_status, "stored_idempotent")) {
        return(object)
    }
    object <- addAssay(object, aggregated, name = to)
    object <- addAssayLink(
        object,
        from = from,
        to = to,
        varFrom = feature_var,
        varTo = feature_var
    )
    .pb_add_log_entry(
        object,
        step = step,
        fun = fun_name,
        from = from,
        to = to,
        params = params
    )
}

#' Add a new level from an external matrix and link to an existing assay
#' @md
#' @param object ProBatchFeatures
#' @param from assay name (e.g., "peptide::raw")
#' @param new_matrix numeric matrix (features x samples)
#' @param mapping_df Data frame mapping `from` IDs to `to` IDs. Required only
#'   when the feature IDs of the two levels are not identical one-to-one.
#' @param from_id Column in `mapping_df` with the IDs of the existing level (for
#'   example, `"Precursor.Id"`); required with `mapping_df`.
#' @param to_id Column in `mapping_df` with the IDs of the new level (for
#'   example, `"Protein.Ids"`); required with `mapping_df`.
#' @param map_strategy how to resolve multiple to-ids per from-id:
#'   `"as_is"` (error if not one-to-one), `"first"` (take the first exact
#'   match), or `"longest"` (prefer the exact match with the most
#'   semicolon-separated identifiers, then the longest string,
#'   then its first occurrence).
#' @param link_var rowData variable name to use for linking (e.g., "ProteinID")
#' @param to_level e.g. "protein"
#' @param to_pipeline Pipeline name of the new assay. Defaults to the pipeline
#'   of `from`, with a message if that is not `"raw"`.
#' @param name Optional name of the new assay in `<level>::<pipeline>` form. A
#'   name that a stored assay already uses is accepted only if the call repeats
#'   the one that created that assay, with identical data, source assay, and
#'   mapping. The name of an unstored assay causes an error.
#' @param backend "memory","hdf5","auto"
#' @param hdf5_path optional filepath for HDF5Array
#' @return ProBatchFeatures with new assay and link added
#' @example inst/examples/ProBatchFeatures-basic.R
#' @export
pb_add_level <- function(
    object,
    from, # e.g. "peptide::raw"
    new_matrix, # numeric matrix (features x samples)
    to_level, # e.g. "protein"
    to_pipeline = NULL, # default = carry pipeline from 'from'
    name = NULL, # override final assay name if desired
    mapping_df = NULL, # data.frame with mapping
    from_id = NULL, # column in mapping_df for 'from' IDs (e.g., "Precursor.Id")
    to_id = NULL, # column in mapping_df for 'to' IDs   (e.g., "Protein.Ids")
    map_strategy = c(
        "as_is",
        "first",
        "longest"
    ), # how to resolve multiple to-ids per from-id
    link_var = "ProteinID", # rowData variable name to use for linking
    backend = c("auto", "memory", "hdf5"),
    hdf5_path = NULL
) {
    stopifnot(is(object, "ProBatchFeatures"))
    backend <- match.arg(backend)
    map_strategy <- match.arg(map_strategy)
    .pb_assay_parts(from, strict = TRUE)

    # ----- Determine target assay name -----
    from_parts <- strsplit(from, "::", fixed = TRUE)[[1]]
    from_pipeline <- if (length(from_parts) >= 2) from_parts[2] else "raw"
    pipeline <- to_pipeline %||% from_pipeline
    if (!is.null(name)) {
        .pb_assay_parts(name, strict = TRUE)
    }
    to <- if (!is.null(name)) name else .pb_assay_name(to_level, pipeline)
    .pb_assay_parts(to, strict = TRUE)

    # ----- Build SE for new_matrix and align samples to 'from' assay -----
    if (!(from %in% names(object))) {
        stop("Assay '", from, "' is not stored in the object.")
    }
    m <- as.matrix(new_matrix)
    if (!is.numeric(m)) {
        stop("`new_matrix` must be a numeric matrix.", call. = FALSE)
    }
    if (!nrow(m) || !ncol(m)) {
        stop(
            "`new_matrix` must contain at least one feature and one sample.",
            call. = FALSE
        )
    }
    rownames(m) <- .pb_validate_identifiers(
        rownames(m),
        "`new_matrix` rows"
    )
    colnames(m) <- .pb_validate_identifiers(
        colnames(m),
        "`new_matrix` columns"
    )
    r_from <- .pb_validate_identifiers(
        rownames(assay(object[[from]], "intensity")),
        paste0("Source assay '", from, "' rows")
    )
    r_to <- rownames(m)
    one_to_one <- identical(r_from, r_to)
    virtual_target <- !(to %in% names(object)) &&
        nrow(object@oplog) &&
        any(as.character(object@oplog$to) == to)
    if (virtual_target) {
        stop(
            "Assay name '",
            to,
            "' is already used by an unstored assay and cannot be used for ",
            "an added level.",
            call. = FALSE
        )
    }

    parent_ids <- NULL
    parent_keys <- NULL
    if (!one_to_one) {
        if (is.null(mapping_df) || is.null(from_id) || is.null(to_id)) {
            stop(
                "Provide mapping_df, from_id and to_id to establish ",
                "cross-level links."
            )
        }
        mapping_df <- as.data.frame(mapping_df, stringsAsFactors = FALSE)
        if (anyDuplicated(names(mapping_df))) {
            stop("`mapping_df` must have unique column names.", call. = FALSE)
        }
        mapping_id_args <- list(from_id = from_id, to_id = to_id)
        invalid_id_arg <- vapply(
            mapping_id_args,
            function(value) {
                !is.character(value) ||
                    length(value) != 1L ||
                    is.na(value) ||
                    !nzchar(value)
            },
            logical(1)
        )
        if (any(invalid_id_arg)) {
            stop(
                "`",
                names(mapping_id_args)[which(invalid_id_arg)[1L]],
                "` must be one non-empty mapping column name.",
                call. = FALSE
            )
        }
        missing_mapping_columns <- setdiff(
            unlist(mapping_id_args, use.names = FALSE),
            names(mapping_df)
        )
        if (length(missing_mapping_columns)) {
            stop(
                "`mapping_df` is missing column(s): ",
                paste(missing_mapping_columns, collapse = ", "),
                ".",
                call. = FALSE
            )
        }
        mapping_from <- .pb_validate_identifiers(
            mapping_df[[from_id]],
            paste0("`mapping_df$", from_id, "`"),
            require_unique = FALSE
        )
        mapping_to <- .pb_validate_identifiers(
            mapping_df[[to_id]],
            paste0("`mapping_df$", to_id, "`"),
            require_unique = FALSE
        )

        r_from_set <- unique(r_from)
        r_to_set <- unique(r_to)
        miss_from <- setdiff(
            r_from_set,
            mapping_from
        )
        if (length(miss_from)) {
            stop(
                "Mapping incomplete: ",
                length(miss_from),
                " feature IDs from '",
                from,
                "' have no mapping. Examples: ",
                paste(head(miss_from, 10), collapse = ", ")
            )
        }
        keep_mapping <- mapping_from %in% r_from_set & mapping_to %in% r_to_set
        mapping <- data.frame(
            from_key = mapping_from[keep_mapping],
            to_key = mapping_to[keep_mapping],
            stringsAsFactors = FALSE
        )
        by_parent <- split(mapping$to_key, mapping$from_key)
        by_parent <- lapply(by_parent, unique)
        picked <- vapply(
            by_parent,
            .choose_target,
            character(1),
            r_to = r_to,
            map_strategy = map_strategy
        )

        parent_ids <- rownames(object[[from]])
        parent_keys <- unname(picked[parent_ids])
        if (anyNA(parent_keys)) {
            bad <- parent_ids[is.na(parent_keys)]
            stop(
                "Linking failed: ",
                length(bad),
                " feature IDs from '",
                from,
                "' have no exact match under map_strategy='",
                map_strategy,
                "'. Examples: ",
                paste(head(bad, 10), collapse = ", ")
            )
        }
    }

    origin <- if (one_to_one) {
        list(
            step = sprintf("add_level(%s)_1to1", to_level),
            fun = "addAssayLinkOneToOne",
            params = list()
        )
    } else {
        list(
            step = sprintf("add_level(%s)_byVar", to_level),
            fun = "addAssayLink",
            params = list(
                varFrom = link_var,
                varTo = link_var,
                map_strategy = map_strategy,
                from_id = from_id,
                to_id = to_id,
                mapping = stats::setNames(parent_keys, parent_ids)
            )
        )
    }
    retry_status <- .pb_target_retry_status(
        object = object,
        to = to,
        from = from,
        data = m,
        step = origin$step,
        fun = origin$fun,
        params = origin$params,
        pkg = "proBatch"
    )
    if (identical(retry_status, "stored_idempotent")) {
        message(
            "Assay '",
            to,
            "' already exists with identical data and settings; ",
            "nothing was added."
        )
        return(object)
    }

    from_cd <- colData(object[[from]])
    if (!setequal(rownames(from_cd), colnames(m))) {
        stop("Samples of new_matrix don't match samples in '", from, "'.")
    }
    from_cd <- from_cd[colnames(m), , drop = FALSE]
    se_new <- SummarizedExperiment(
        assays = list(
            intensity = .pb_materialize_matrix(m, backend, hdf5_path)
        ),
        colData = from_cd
    )

    se_new <- .pb_harmonize_colData(object, se_new, from_assay = from)

    if (is.null(to_pipeline) && is.null(name) && from_pipeline != "raw") {
        message(
            "Assay '",
            to,
            "' reuses the pipeline of '",
            from,
            "'; supply `to_pipeline` or `name` if `new_matrix` was ",
            "processed differently."
        )
    }

    # ----- Add assay -----
    object <- addAssay(object, se_new, name = to)

    # ----- Linking logic -----
    # Case A: identical rownames -> 1:1 link
    if (one_to_one) {
        object <- addAssayLinkOneToOne(object, from = from, to = to)
        object <- .pb_add_log_entry(
            object,
            step = origin$step,
            fun = origin$fun,
            from = from,
            to = to,
            params = origin$params
        )
        return(object)
    }

    # Case B: many-to-one (typical peptide->protein) using addAssayLink()
    # We need a variable present in rowData(from) and rowData(to) to match on.
    # Write linking variables:
    rowData(object[[to]])[[link_var]] <- r_to
    rowData(object[[from]])[[link_var]] <- parent_keys

    # Add the link by variable
    object <- addAssayLink(
        object,
        from = from,
        to = to,
        varFrom = link_var,
        varTo = link_var
    )

    # ----- Log -----
    # Log
    object <- .pb_add_log_entry(
        object,
        step = origin$step,
        fun = origin$fun,
        from = from,
        to = to,
        params = origin$params
    )
    object
}

# Choose for each parent, following your 3-case policy
.choose_target <- function(cands_raw, r_to, map_strategy) {
    # Helper: exact presence among child rows
    .has_child <- function(x) x %in% r_to

    # Keep only exact candidates that exist as child rows,
    # preserving original order
    exact <- unique(cands_raw[.has_child(cands_raw)])

    if (map_strategy == "as_is") {
        # exactly one, and it must exist as a child row
        uniq <- unique(cands_raw)
        if (length(uniq) != 1L || !.has_child(uniq)) {
            stop(
                "map_strategy='as_is' requires exactly one match per feature; ",
                "a feature has none or several."
            )
        }
        return(uniq[[1]])
    }

    if (map_strategy == "first") {
        # strictly first exact candidate; no splitting fallback
        if (length(exact)) {
            return(exact[1])
        }
        return(NA_character_)
    }

    if (map_strategy == "longest") {
        # choose among exact groups only:
        # 1) max number of proteins (# of ';' + 1)
        # 2) tie-break by longer string
        # 3) tie-break by first occurrence in original order
        if (length(exact)) {
            nprot <- vapply(
                exact,
                function(s) {
                    length(strsplit(s, ";", fixed = TRUE)[[1]])
                },
                integer(1)
            )
            ord <- order(-nprot, -nchar(exact), seq_along(exact))
            return(exact[ord][1])
        }
        return(NA_character_)
    }

    stop("Unknown map_strategy: ", map_strategy)
}

# ---------------------------
# Preserve subclass on subsetting
# ---------------------------

# Re-wrap QFeatures results into ProBatchFeatures so slots survive
.as_ProBatchFeatures <- function(out, from) {
    if (is(out, "ProBatchFeatures")) {
        return(out)
    }
    new("ProBatchFeatures", out, chain = from@chain, oplog = from@oplog)
}

# Subsets made inside an operation that logs its own step are not recorded.
.pb_subset_recording <- new.env(parent = emptyenv())
.pb_subset_recording$enabled <- TRUE

.pb_without_subset_records <- function(expr) {
    enabled <- .pb_subset_recording$enabled
    .pb_subset_recording$enabled <- FALSE
    on.exit(.pb_subset_recording$enabled <- enabled, add = TRUE)
    expr
}

# Return `after` as a ProBatchFeatures object that records, for each stored
# assay of `before`, the identifiers kept on every axis the subset changed.
.pb_record_subsets <- function(before, after) {
    after <- .as_ProBatchFeatures(after, from = before)
    if (!.pb_subset_recording$enabled) {
        return(after)
    }
    for (assay in intersect(names(after), names(before))) {
        kept <- dimnames(after[[assay]])
        changed <- !mapply(identical, kept, dimnames(before[[assay]]))
        for (axis in which(changed)) {
            after <- .pb_add_log_entry(
                after,
                step = .pb_subset_steps[[axis]],
                fun = "[",
                from = assay,
                to = assay,
                params = list(retained = kept[[axis]])
            )
        }
    }
    after
}

# Shared method bodies: subset with the inherited method, then record.
.pb_subset_brackets <- function(x, i, j, k, ..., drop = TRUE) {
    out <- callNextMethod(x = x, i = i, j = j, k = k, ..., drop = drop)
    .pb_record_subsets(x, out)
}

.pb_subset_by <- function(x, y) {
    out <- callNextMethod()
    .pb_record_subsets(x, out)
}

.pb_subset_by_with_dots <- function(x, y, ...) {
    out <- callNextMethod()
    .pb_record_subsets(x, out)
}

#' Subset `ProBatchFeatures` objects and record the change
#'
#' Subsetting keeps the `ProBatchFeatures` class, operation log, and chain,
#' also with feature names, [QFeatures::subsetByFeature()], and the
#' MultiAssayExperiment `subsetByColData()`, `subsetByColumn()`, and
#' `subsetByRow()`.
#'
#' Each change to the features or samples of a stored assay is recorded as
#' `"subset_features"` or `"subset_samples"` with the kept identifiers
#' in `params$retained`; selecting assays with `k` is not recorded. These
#' records are omitted by [get_chain()], [pb_pipeline_name()], and
#' [pb_assay_lineage()]. Unstored assays derived before a subset can
#' no longer be recomputed, so subset before transforming or store them first;
#' [pb_subset_samples()] checks for them.
#'
#' @param x A `ProBatchFeatures` object.
#' @param i Feature indices or names passed to the underlying `QFeatures`
#'   subset.
#' @param j Sample indices passed to the underlying `QFeatures` subset.
#' @param k Assay indices passed to the underlying `QFeatures` subset.
#' @param y Feature or sample selection passed to the inherited method.
#' @param ... Additional arguments forwarded to the next method.
#' @param drop Logical flag controlling dimension dropping; defaults to `TRUE`.
#'
#' @return A `ProBatchFeatures` object containing the requested subset.
#' @rdname ProBatchFeatures-subset
#' @aliases ProBatchFeatures-subset [,ProBatchFeatures,ANY,ANY,ANY-method
#' @importFrom MultiAssayExperiment subsetByColData subsetByColumn subsetByRow
#' @importClassesFrom S4Vectors List
#' @export
#' @md
setMethod(
    "[",
    c("ProBatchFeatures", "ANY", "ANY", "ANY"),
    .pb_subset_brackets
)

#' @rdname ProBatchFeatures-subset
#' @export
setMethod(
    "[",
    c("ProBatchFeatures", "character", "ANY", "ANY"),
    .pb_subset_brackets
)

#' @rdname ProBatchFeatures-subset
#' @export
setMethod(
    "subsetByFeature",
    c("ProBatchFeatures", "character"),
    .pb_subset_by_with_dots
)

#' @rdname ProBatchFeatures-subset
#' @export
setMethod("subsetByColData", c("ProBatchFeatures", "ANY"), .pb_subset_by)

#' @rdname ProBatchFeatures-subset
#' @export
setMethod(
    "subsetByColData",
    c("ProBatchFeatures", "character"),
    .pb_subset_by
)

#' @rdname ProBatchFeatures-subset
#' @export
setMethod("subsetByColumn", c("ProBatchFeatures", "ANY"), .pb_subset_by)

#' @rdname ProBatchFeatures-subset
#' @export
setMethod(
    "subsetByRow",
    c("ProBatchFeatures", "ANY"),
    .pb_subset_by_with_dots
)

#' @rdname ProBatchFeatures-subset
#' @export
setMethod(
    "subsetByRow",
    c("ProBatchFeatures", "list"),
    .pb_subset_by_with_dots
)

#' @rdname ProBatchFeatures-subset
#' @export
setMethod(
    "subsetByRow",
    c("ProBatchFeatures", "List"),
    .pb_subset_by_with_dots
)

#' Subset samples using `ProBatchFeatures` metadata.
#'
#' Keeps the samples that have the given values in one column of
#' `colData(object)`, in every assay.
#'
#' @param object A `ProBatchFeatures` object.
#' @param sample_id_col Character scalar naming the sample identifier column in
#'   `colData(object)`. When the column is absent, row names are used.
#' @param subset_by Character scalar naming the metadata column used for
#'   filtering. Defaults to `sample_id_col`.
#' @param subset_values Values to retain from `subset_by`.
#' @param force If `TRUE`, remove the unstored assays the subset would
#'   invalidate, and the assays derived from them, instead of failing; see
#'   [pb_filterNA()]. Default: `FALSE`.
#'
#' @details The samples kept in each changed assay are recorded in the
#'   operation log; see [ProBatchFeatures-subset].
#'
#' @return A `ProBatchFeatures` object restricted to the selected samples.
#' @examples
#' data(example_proteome_matrix, package = "proBatch")
#' data(example_sample_annotation, package = "proBatch")
#' sample_annotation <- example_sample_annotation
#' sample_annotation$Group <- rep(
#'     c("Pool", "Study"),
#'     length.out = nrow(sample_annotation)
#' )
#' pbf <- ProBatchFeatures(
#'     data_matrix = example_proteome_matrix,
#'     sample_annotation = sample_annotation,
#'     sample_id_col = "FullRunName"
#' )
#' pb_subset_samples(
#'     pbf,
#'     sample_id_col = "FullRunName",
#'     subset_by = "Group",
#'     subset_values = "Pool"
#' )
#' @export
#' @md
pb_subset_samples <- function(
    object,
    sample_id_col = "FullRunName",
    subset_by = sample_id_col,
    subset_values,
    force = FALSE
) {
    if (!is(object, "ProBatchFeatures")) {
        stop("`object` must be a `ProBatchFeatures` object.", call. = FALSE)
    }
    if (
        !is.character(sample_id_col) ||
            length(sample_id_col) != 1L ||
            is.na(sample_id_col) ||
            !nzchar(sample_id_col)
    ) {
        stop(
            "`sample_id_col` must be a non-empty character scalar.",
            call. = FALSE
        )
    }
    if (
        !is.character(subset_by) ||
            length(subset_by) != 1L ||
            is.na(subset_by) ||
            !nzchar(subset_by)
    ) {
        stop(
            "`subset_by` must be a non-empty character scalar.",
            call. = FALSE
        )
    }
    if (missing(subset_values)) {
        stop("`subset_values` must be provided.", call. = FALSE)
    }

    sample_annotation <- .pb_default_sample_annotation(
        object = object,
        sample_id_col = sample_id_col
    )
    if (!subset_by %in% colnames(sample_annotation)) {
        stop(
            "Column '",
            subset_by,
            "' not found in `colData(object)`.",
            call. = FALSE
        )
    }

    keep <- sample_annotation[[subset_by]] %in% subset_values
    kept <- rownames(colData(object))[keep]
    selected <- object[, kept, , drop = FALSE]
    changed <- Filter(
        function(assay) {
            !identical(colnames(selected[[assay]]), colnames(object[[assay]]))
        },
        names(object)
    )
    guarded <- .pb_guard_inplace(object, changed, force, "pb_subset_samples")
    if (!length(guarded$removed)) {
        return(selected)
    }
    guarded$object[, kept, , drop = FALSE]
}

# ---------------------------
# Show
# ---------------------------
setMethod("show", "ProBatchFeatures", function(object) {
    callNextMethod()
    log <- get_operation_log(object)
    if (!nrow(log)) {
        cat("  Processing chain: unprocessed data (raw)\n")
        return(invisible(NULL))
    }
    cat("  Processing chain per stored assay:\n")
    for (assay in names(object)) {
        steps <- get_chain(object, assay = assay)
        if (!length(steps)) {
            steps <- "unprocessed"
        }
        cat("   ", assay, ": ", paste(steps, collapse = " -> "), "\n", sep = "")
    }
    virtual <- setdiff(as.character(log$to), names(object))
    if (length(virtual)) {
        cat("  Unstored assays: ", toString(virtual), "\n", sep = "")
    }
    cat("  Steps logged: ", nrow(log), " (see get_operation_log())\n", sep = "")
})
