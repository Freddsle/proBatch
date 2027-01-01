.onLoad <- function(libname, pkgname) {
    register_core_step <- function(
        name,
        fun,
        label,
        aliases = character(),
        kind = "transform"
    ) {
        pb_register_step(
            name = name,
            fun = fun,
            package = pkgname,
            kind = kind,
            aliases = aliases,
            label = label
        )
    }

    register_core_step(
        "log2",
        .pb_builtin_log2_step,
        label = "Log2 transformation"
    )
    register_core_step(
        "log",
        .pb_builtin_log_step,
        label = "Log transformation"
    )
    register_core_step(
        "medianNorm",
        .pb_builtin_median_norm_step,
        label = "Median normalization"
    )
    register_core_step(
        "centerFeatureMedians",
        .center_matrix_step("medians"),
        label = "Per-batch median centering"
    )
    register_core_step(
        "centerFeatureMeans",
        .center_matrix_step("means"),
        label = "Per-batch mean centering"
    )
    register_core_step(
        "combat",
        .combat_matrix_step,
        label = "ComBat batch correction"
    )
    register_core_step(
        "limmaRBE",
        .removeBatchEffect_matrix_step,
        label = "limma removeBatchEffect correction"
    )
    register_core_step(
        "loessLimmaRBE",
        .loess_limmaRBE_matrix_step,
        aliases = "loesslimmarbe",
        label = "LOESS drift and limma removeBatchEffect correction"
    )
    register_core_step(
        "imputeConstant",
        .pb_builtin_impute_constant_step,
        label = "Constant-value imputation",
        kind = "imputation"
    )
    register_core_step(
        "imputeMinimum",
        .pb_builtin_impute_minimum_step,
        label = "Fraction-of-minimum imputation",
        kind = "imputation"
    )
    invisible()
}
