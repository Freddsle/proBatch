test_that("the historical loesslimmarbe alias resolves to loessLimmaRBE", {
    expect_true(pb_has_step("loesslimmarbe"))
    expect_identical(pb_list_steps("^loesslimmarbe$"), "loessLimmaRBE")
    expect_false("loesslimmarbe" %in% pb_list_steps())
})

test_that("canonical registration and aliases are collision-safe", {
    provider <- "stats"
    on.exit(pb_unregister_steps(provider), add = TRUE)

    step_fun <- function(m) m
    expect_true(isTRUE(pb_register_step(
        "registry_alpha",
        step_fun,
        package = provider,
        kind = "normalization",
        requires = "utils",
        aliases = c("registry_a", "registry_shared"),
        label = "Registry alpha"
    )))
    before <- pb_list_steps(details = TRUE)

    expect_true(isTRUE(pb_register_step(
        "registry_alpha",
        step_fun,
        package = provider,
        kind = "normalization",
        requires = "utils",
        aliases = c("registry_a", "registry_shared"),
        label = "Registry alpha"
    )))
    expect_identical(pb_list_steps(details = TRUE), before)

    expect_error(
        pb_register_step(
            "registry_alpha",
            function(m) m + 1,
            package = provider,
            kind = "normalization",
            requires = "utils",
            aliases = c("registry_a", "registry_shared"),
            label = "Registry alpha"
        ),
        "already registered with different"
    )
    expect_error(
        pb_register_step(
            "registry_shared",
            step_fun,
            package = "utils"
        ),
        "already an alias of step"
    )
    expect_error(
        pb_register_step(
            "registry_beta",
            step_fun,
            package = "utils",
            aliases = "registry_alpha"
        ),
        "already the name of a registered step"
    )

    expect_false(pb_has_step("registry_beta"))
    expect_identical(
        pb_list_steps("^registry_shared$"),
        "registry_alpha"
    )
    expect_identical(
        pb_list_steps("^Registry alpha$"),
        "registry_alpha"
    )
})

test_that("registry details retain legacy and provider metadata", {
    provider <- "stats"
    on.exit(pb_unregister_steps(provider), add = TRUE)

    step_fun <- function(m, sample_annotation = NULL) m
    pb_register_step(
        "registry_detail",
        step_fun,
        package = provider,
        kind = "correction",
        requires = "utils",
        aliases = c("registry_d1", "registry_d2"),
        label = "Registry detail label"
    )

    details <- pb_list_steps("^registry_d1$", details = TRUE)
    expect_s4_class(details, "DataFrame")
    expect_true("env" %in% colnames(details))
    expect_identical(as.character(details$step), "registry_detail")
    expect_identical(as.character(details$name), "registry_detail")
    expect_identical(as.character(details$pkg), provider)
    expect_identical(as.character(details$package), provider)
    expect_identical(as.character(details$kind), "correction")
    expect_identical(as.character(details$label), "Registry detail label")
    expect_identical(details$requires[[1L]], "utils")
    expect_identical(
        details$aliases[[1L]],
        c("registry_d1", "registry_d2")
    )
    expect_true(details$available[[1L]])
    expect_identical(details$n_formals[[1L]], 2L)

    expect_identical(
        pb_list_steps("^registry_d1$", available = TRUE),
        "registry_detail"
    )
    expect_identical(
        pb_list_steps("^registry_d1$", available = FALSE),
        character()
    )
})

test_that("aliases resolve canonically with provider identity", {
    provider <- "stats"
    on.exit(pb_unregister_steps(provider), add = TRUE)

    step_fun <- function(m) m
    pb_register_step(
        "registry_resolve",
        step_fun,
        package = provider,
        aliases = "registry_alias"
    )

    expect_true(pb_has_step("registry_alias"))
    expect_true(pb_has_step("registry_alias", available = TRUE))

    expect_error(
        .pb_resolve_step(
            "registry_alias",
            package = NA_character_,
            require_available = FALSE
        ),
        "was recorded from outside a package"
    )
})

test_that("availability reports unloaded providers and requirements", {
    unavailable_provider <- "proBatchRegistryProviderThatDoesNotExist"
    missing_requirement <- "proBatchRegistryRequirementThatDoesNotExist"
    on.exit(pb_unregister_steps(unavailable_provider), add = TRUE)
    on.exit(pb_unregister_steps("stats"), add = TRUE)

    never_run <- function(m) stop("provider function must not run")
    expect_silent(pb_register_step(
        "registry_unloaded_provider",
        never_run,
        package = unavailable_provider
    ))
    expect_true(pb_has_step("registry_unloaded_provider"))
    expect_false(pb_has_step(
        "registry_unloaded_provider",
        available = TRUE
    ))
    expect_identical(
        pb_list_steps(
            "^registry_unloaded_provider$",
            available = FALSE
        ),
        "registry_unloaded_provider"
    )
    expect_error(
        .pb_resolve_step("registry_unloaded_provider"),
        "package .* is not loaded"
    )

    expect_silent(pb_register_step(
        "registry_missing_requirement",
        never_run,
        package = "stats",
        requires = missing_requirement
    ))
    expect_false(pb_has_step(
        "registry_missing_requirement",
        available = TRUE
    ))
    expect_error(
        .pb_resolve_step("registry_missing_requirement"),
        "requires unavailable package"
    )

    expect_error(
        .pb_resolve_step(
            "registry_ordinary_replay",
            package = NA_character_
        ),
        "recorded without a package, is not registered",
        fixed = TRUE
    )
})

test_that("availability inspection does not load requirement namespaces", {
    candidate <- setdiff(
        rownames(utils::installed.packages()),
        loadedNamespaces()
    )
    skip_if(!length(candidate), "No installed unloaded namespace is available")
    candidate <- candidate[[1L]]
    provider <- "stats"
    on.exit(pb_unregister_steps(provider), add = TRUE)

    pb_register_step(
        "registry_nonloading_availability",
        identity,
        package = provider,
        requires = candidate
    )
    expect_false(candidate %in% loadedNamespaces())
    expect_true(pb_has_step(
        "registry_nonloading_availability",
        available = TRUE
    ))
    expect_identical(
        pb_list_steps(
            "^registry_nonloading_availability$",
            available = TRUE
        ),
        "registry_nonloading_availability"
    )
    expect_false(candidate %in% loadedNamespaces())
})

test_that("provider unregister removes canonical names and aliases", {
    provider <- "proBatchExampleProvider"
    on.exit(pb_unregister_steps(provider), add = TRUE)

    pb_register_step(
        "registry_remove_two",
        identity,
        package = provider
    )
    pb_register_step(
        "registry_remove_one",
        identity,
        package = provider,
        aliases = "registry_remove_alias"
    )

    removed <- withVisible(pb_unregister_steps(provider))
    expect_identical(
        removed$value,
        c("registry_remove_one", "registry_remove_two")
    )
    expect_false(removed$visible)
    expect_false(pb_has_step("registry_remove_one"))
    expect_false(pb_has_step("registry_remove_alias"))
    expect_false(pb_has_step("registry_remove_two"))
    expect_identical(
        withVisible(pb_unregister_steps(provider)),
        list(value = character(), visible = FALSE)
    )
})

test_that("selective unregister removes only selected steps and aliases", {
    provider <- "proBatchExampleProvider"
    on.exit(pb_unregister_steps(provider), add = TRUE)
    register <- function(name, label) {
        pb_register_step(
            name,
            identity,
            package = provider,
            aliases = paste0(name, "_alias"),
            label = label
        )
    }
    for (name in c("registry_a", "registry_b", "registry_keep")) {
        register(name, "Original label")
    }

    expect_identical(
        withVisible(pb_unregister_steps(
            provider,
            steps = c("registry_b", "registry_absent", "registry_a")
        )),
        list(value = c("registry_a", "registry_b"), visible = FALSE)
    )
    for (removed in c("registry_a", "registry_b")) {
        expect_false(pb_has_step(removed))
        expect_false(pb_has_step(paste0(removed, "_alias")))
    }
    expect_true(pb_has_step("registry_keep_alias"))

    before <- pb_list_steps(details = TRUE)
    for (steps in list(character(), "registry_absent", "registry_a")) {
        expect_identical(
            withVisible(pb_unregister_steps(provider, steps = steps)),
            list(value = character(), visible = FALSE)
        )
    }
    expect_error(
        register("registry_keep", "New label"),
        "already registered with different"
    )
    expect_identical(pb_list_steps(details = TRUE), before)

    register("registry_a", "New label")
    expect_identical(
        as.character(pb_list_steps("^registry_a$", details = TRUE)$label),
        "New label"
    )
})
test_that("selective unregister rejects invalid selections without mutation", {
    provider <- "proBatchExampleProvider"
    other_provider <- "proBatchOtherExampleProvider"
    on.exit(pb_unregister_steps(provider), add = TRUE)
    on.exit(pb_unregister_steps(other_provider), add = TRUE)
    pb_register_step(
        "registry_owned",
        identity,
        package = provider,
        aliases = "registry_owned_alias"
    )
    pb_register_step("registry_foreign", identity, package = other_provider)
    before <- pb_list_steps(details = TRUE)

    invalid <- list(
        "not registered by package" = c("registry_owned", "registry_foreign"),
        "not aliases" = c("registry_owned", "registry_owned_alias"),
        "`steps`" = c("registry_owned", "registry_owned"),
        "`steps`" = c("registry_owned", NA_character_),
        "`steps`" = 1,
        "`steps`" = c("registry_owned", "")
    )
    for (i in seq_along(invalid)) {
        expect_error(
            pb_unregister_steps(provider, steps = invalid[[i]]),
            names(invalid)[[i]]
        )
        expect_identical(pb_list_steps(details = TRUE), before)
    }
})

test_that("two-argument registration remains supported", {
    on.exit(pb_unregister_steps("base"), add = TRUE)

    expect_true(isTRUE(pb_register_step("registry_legacy", identity)))
    expect_true(pb_has_step("registry_legacy"))
    expect_true(pb_has_step("registry_legacy", available = TRUE))

    details <- pb_list_steps("^registry_legacy$", details = TRUE)
    expect_identical(as.character(details$package), "base")
})

test_that("registry rejects malformed metadata without mutation", {
    before <- pb_list_steps()

    expect_error(pb_register_step("", identity), "`name`")
    expect_error(pb_register_step("registry_bad", 1), "`fun`")
    expect_error(
        pb_register_step(
            "registry_bad",
            identity,
            aliases = "registry_bad"
        ),
        "must not contain"
    )
    expect_error(
        pb_register_step(
            "registry_bad",
            identity,
            aliases = c("duplicate", "duplicate")
        ),
        "must not contain duplicates"
    )
    expect_error(
        pb_register_step(
            "registry_bad",
            identity,
            requires = NA_character_
        ),
        "`requires`"
    )

    expect_identical(pb_list_steps(), before)
})

test_that("registry rejects the reserved subset step names", {
    provider <- "stats"
    on.exit(pb_unregister_steps(provider), add = TRUE)
    step_fun <- function(m) m
    before <- pb_list_steps(details = TRUE)

    for (reserved in c("subset_features", "subset_samples")) {
        expect_error(
            pb_register_step(reserved, step_fun, package = provider),
            "are reserved for subset records",
            fixed = TRUE
        )
        expect_error(
            pb_register_step(
                "registry_reserved",
                step_fun,
                package = provider,
                aliases = reserved
            ),
            "are reserved for subset records",
            fixed = TRUE
        )
    }
    expect_identical(pb_list_steps(details = TRUE), before)
})
