# beta_mask (c x a) and gamma_mask (g x c x a) mark the coefficients to estimate. The candidate with every entry FALSE is
# the reference.

data_with_names <- function(seed = 1, At = 1L) {
    sim <- simulate_election(
        num_ballots = 60, num_candidates = 3, num_groups = 2, ballot_voters = 80,
        num_covariates = 2, num_group_covariates = At, seed = seed
    )
    X <- sim$X
    W <- sim$W
    V <- sim$V
    T <- sim[["T"]]
    colnames(X) <- c("left", "centre", "right")
    colnames(W) <- c("young", "old")
    colnames(V) <- c("income", "age")
    dimnames(T) <- list(NULL, NULL, c("rural", "density")[seq_len(At)])
    list(X = X, W = W, V = V, T = T)
}

# Tolerance under which two ways of writing the same model agree
strict <- function(...) {
    run_em(..., param_threshold = 1e-9, adjust_prob_cond_method = "")
}

test_that("eim() shows the default masks, with the last candidate as reference", {
    data <- data_with_names()
    model <- eim(data$X, data$W, data$V, T = data$T)
    expect_equal(model$beta_mask, matrix(
        c(TRUE, TRUE, FALSE), 3, 2,
        dimnames = list(c("left", "centre", "right"), c("income", "age"))
    ))
    expect_equal(dim(model$gamma_mask), c(2L, 3L, 1L))
    expect_equal(dimnames(model$gamma_mask), list(c("young", "old"), c("left", "centre", "right"), "rural"))
    expect_equal(which(!model$gamma_mask), 5:6)

    unnamed <- eim(unname(data$X), unname(data$W), T = unname(data$T))
    expect_equal(dimnames(unnamed$gamma_mask), list(c("g1", "g2"), c("c1", "c2", "c3"), "t1"))
    expect_null(unnamed$beta_mask)
    expect_null(eim(data$X, data$W)$beta_mask)
    expect_false(any(grepl("Estimated", capture.output(print(model)))))
    expect_null(summary(model)$beta)

    # The default masks follow the data when it changes by hand
    model$V <- NULL
    colnames(model$X) <- c("a", "b", "c")
    fit <- run_em(model, maxiter = 2)
    expect_null(fit$beta_mask)
    expect_equal(dimnames(fit$gamma_mask)[[2]], c("a", "b", "c"))
})

test_that("a fixed coefficient is exactly zero and the others maximize the expected log-likelihood", {
    data <- data_with_names(seed = 2)
    model <- eim(data$X, data$W, data$V, T = data$T)
    model$gamma_mask["old", "left", "rural"] <- FALSE
    model$gamma_mask["young", "centre", "rural"] <- FALSE
    model$beta_mask["centre", "income"] <- FALSE
    fit <- strict(model)

    expect_identical(fit$gamma["old", "left", "rural"], 0)
    expect_identical(fit$gamma["young", "centre", "rural"], 0)
    expect_identical(fit$beta["centre", "income"], 0)
    expect_equal(sum(fit$gamma != 0) + sum(fit$beta != 0), 5)

    q <- aperm(fit$cond_prob, c(3, 1, 2))
    expected_ll <- function(theta) {
        parts <- fastei:::.unpack_theta(theta, 2L, 3L, 2L, 1L)
        p <- fastei:::.impact_softmax(fastei:::.impact_eta(parts, data$V, data$T))
        sum(sweep(q * log(p), c(1, 2), data$W, "*"))
    }
    theta <- fastei:::.pack_theta(fit$alpha, fit$beta, fit$gamma)
    score <- vapply(seq_along(theta), function(j) {
        step <- replace(numeric(length(theta)), j, 1e-4)
        (expected_ll(theta + step) - expected_ll(theta - step)) / 2e-4
    }, numeric(1))
    expect_lt(max(abs(score[theta != 0])), 1e-3)
    # The restrictions bind
    expect_gt(min(abs(score[theta == 0])), 0.1)
})

test_that("fixing the effect in a group is the same as a covariate that is zero there", {
    data <- data_with_names(seed = 3)
    mask <- eim(data$X, data$W, T = data$T)$gamma_mask
    mask["old", , ] <- FALSE
    fit <- strict(X = data$X, W = data$W, T = data$T, gamma_mask = mask)
    zero <- data$T
    zero[, 2, ] <- 0
    expected <- suppressWarnings(strict(X = data$X, W = data$W, T = zero))

    expect_equal(fit$prob, expected$prob, tolerance = 1e-12)
    expect_equal(unname(fit$gamma["old", , ]), c(0, 0))

    se <- standard_errors(fit)
    se_expected <- suppressWarnings(standard_errors(expected))
    expect_equal(se$gamma, se_expected$gamma)
    expect_true(all(is.na(se$gamma["old", , ])))
    expect_equal(se$p, se_expected$p)
    expect_equal(rownames(vcov(fit)), names(se$theta))
    expect_false(any(grepl("gamma\\[old", names(se$theta))))
})

test_that("the mask changes the reference candidate without changing the model", {
    data <- data_with_names(seed = 4)
    model <- eim(data$X, data$W, data$V, T = data$T)
    fit <- strict(model)

    model$gamma_mask[, "centre", ] <- FALSE
    model$gamma_mask[, "right", ] <- TRUE
    model$beta_mask["centre", ] <- FALSE
    model$beta_mask["right", ] <- TRUE
    changed <- strict(model)

    expect_equal(colnames(changed$alpha), c("left", "right"))
    expect_equal(rownames(changed$beta), c("left", "right"))
    expect_equal(dimnames(changed$gamma)[[2]], c("left", "right"))
    for (name in c("prob", "cond_prob", "expected_outcome")) {
        expect_equal(changed[[name]], fit[[name]], tolerance = 1e-5)
    }
    expect_equal(changed$logLik, fit$logLik)
    expect_equal(changed$alpha[, "left"], fit$alpha[, "left"] - fit$alpha[, "centre"], tolerance = 1e-5)
    expect_equal(changed$beta["right", ], -fit$beta["centre", ], tolerance = 1e-5)
    expect_equal(changed$gamma[, "right", 1], -fit$gamma[, "centre", 1], tolerance = 1e-5)
    expect_output(print(changed), "Reference candidate: centre")
    expect_false(any(grepl("Reference candidate", capture.output(print(fit)))))

    # What does not depend on the reference stays the same, and in the original order
    se <- standard_errors(fit, local = TRUE)
    se_changed <- standard_errors(changed, local = TRUE)
    for (name in c("p", "p_bar", "q", "z")) {
        expect_equal(se_changed[[name]], se[[name]], tolerance = 1e-4)
    }
    expect_equal(se_changed$beta["right", ], se$beta["centre", ], tolerance = 1e-4)
    impact <- covariate_impact(fit)
    impact_changed <- covariate_impact(changed)
    for (name in c("impact", "se", "by_candidate", "importance", "tests")) {
        expect_equal(impact_changed[[name]], impact[[name]], tolerance = 1e-4)
    }
    expect_equal(
        unname(linear_hypothesis(changed, "beta[right,income]")$statistic),
        unname(linear_hypothesis(fit, "beta[centre,income]")$statistic),
        tolerance = 1e-4
    )
})

test_that("without names, the coefficients say which candidates they belong to when the reference changes", {
    data <- lapply(data_with_names(seed = 5), unname)
    mask <- matrix(c(TRUE, FALSE, TRUE), 3, 2)
    fit <- run_em(X = data$X, W = data$W, V = data$V, beta_mask = mask, maxiter = 5)
    expect_equal(colnames(fit$alpha), c("c1", "c3"))
    expect_equal(rownames(fit$beta), c("c1", "c3"))
    expect_true("beta[c3,v1]" %in% rownames(suppressWarnings(vcov(fit))))
    expect_null(colnames(run_em(X = data$X, W = data$W, V = data$V, maxiter = 5)$alpha))
})

test_that("a mask given as an argument is matched by name, and the other one takes its reference", {
    data <- data_with_names(seed = 6, At = 2L)
    model <- eim(data$X, data$W, data$V, T = data$T)
    by_candidate <- matrix(
        c(0, 1, 1, 0, 1, 0), 3, 2,
        dimnames = list(c("centre", "right", "left"), c("density", "rural"))
    )
    fit <- run_em(model, gamma_mask = by_candidate, maxiter = 10)
    for (group in c("young", "old")) {
        expect_equal(fit$gamma_mask[group, , ], by_candidate[c("left", "centre", "right"), c("rural", "density")] == 1)
    }
    expect_equal(rownames(fit$beta), c("left", "right"))
    expect_equal(fit$beta_mask[, "income"], c(left = TRUE, centre = FALSE, right = TRUE))
    expect_true(all(fit$gamma[, "left", "rural"] == 0) && all(fit$gamma[, "right", "rural"] != 0))
    expect_identical(eim(data$X, data$W, data$V, T = data$T, gamma_mask = by_candidate)$beta_mask, fit$beta_mask)
    expect_identical(model$gamma_mask["young", "right", "rural"], FALSE)

    # Several candidates can be fixed. The last one is the reference and the others keep their alpha.
    only_left <- model$beta_mask
    only_left["centre", ] <- FALSE
    fixed <- run_em(X = data$X, W = data$W, V = data$V, beta_mask = only_left, maxiter = 10)
    expect_equal(colnames(fixed$alpha), c("left", "centre"))
    expect_true(all(fixed$beta["centre", ] == 0) && all(fixed$alpha != 0))
})

test_that("the masks go with the covariates in V_by_group, group_agg, PCA and JSON", {
    data <- data_with_names(seed = 7)
    model <- eim(data$X, data$W, data$V, T = data$T)
    model$beta_mask["centre", "income"] <- FALSE

    moved <- run_em(model, V_by_group = "income", maxiter = 3)
    expect_equal(moved$beta_mask, model$beta_mask[, "age", drop = FALSE])
    expect_equal(dimnames(moved$gamma_mask)[[3]], c("rural", "income"))
    expect_equal(moved$gamma_mask["old", , "income"], model$beta_mask[, "income"])
    expect_equal(unname(moved$gamma[, "centre", "income"]), c(0, 0))
    all_moved <- run_em(model, V_by_group = TRUE, maxiter = 3)
    expect_null(all_moved$beta_mask)
    expect_equal(all_moved$gamma_mask["young", "centre", ], c(rural = TRUE, income = FALSE, age = TRUE))

    groups <- cbind(data$W[, 1] %/% 2, data$W[, 1] - data$W[, 1] %/% 2, data$W[, 2])
    by_age <- array(data$T[, c(1, 1, 2), ], c(60, 3, 1))
    mask <- eim(data$X, groups, T = by_age)$gamma_mask
    mask[3, 1, 1] <- FALSE
    merged <- run_em(X = data$X, W = groups, T = by_age, gamma_mask = mask, group_agg = c(2, 3), maxiter = 3)
    expect_equal(unname(merged$gamma[, , 1] != 0), matrix(c(TRUE, FALSE, TRUE, TRUE), 2))
    mask[1, 1, 1] <- FALSE
    expect_error(
        run_em(X = data$X, W = groups, T = by_age, gamma_mask = mask, group_agg = c(2, 3)),
        "must be the same for the groups that 'group_agg' merges"
    )

    expect_warning(reduced <- PCA(model, components = 1), "It is reset")
    expect_equal(unname(reduced$beta_mask), matrix(c(TRUE, TRUE, FALSE)))
    centre <- matrix(c(TRUE, FALSE, TRUE), 3, 2)
    reduced <- PCA(eim(data$X, data$W, data$V, beta_mask = centre), components = 1)
    expect_equal(rownames(run_em(reduced, maxiter = 3)$beta), c("left", "right"))

    file <- tempfile(fileext = ".json")
    on.exit(unlink(file))
    suppressMessages(save_eim(run_em(model, maxiter = 3), file))
    restored <- eim(json_path = file)
    expect_equal(unname(restored$beta_mask), unname(model$beta_mask))
    expect_equal(unname(restored$gamma_mask), unname(model$gamma_mask))
})

test_that("the bootstrap keeps the fixed coefficients and the reference", {
    data <- data_with_names(seed = 8)
    mask <- eim(data$X, data$W, T = data$T)$gamma_mask
    mask[, "centre", ] <- FALSE
    mask["young", "right", ] <- TRUE
    boot <- bootstrap(X = data$X, W = data$W, T = data$T, gamma_mask = mask, nboot = 3, seed = 815, maxiter = 5)
    expect_equal(dimnames(boot$sd_gamma)[[2]], c("left", "right"))
    expect_equal(unname(which(is.na(boot$sd_gamma))), 4L)

    # Same draws as the bootstrap
    set.seed(815)
    rows <- matrix(floor(runif(60 * 3) * 60) + 1, 60, 3)
    draws <- apply(rows, 2, function(i) {
        run_em(X = data$X[i, ], W = data$W[i, ], T = data$T[i, , , drop = FALSE], gamma_mask = mask, maxiter = 5)$gamma
    })
    expect_equal(as.vector(boot$sd_gamma)[1:3], apply(draws, 1, sd)[1:3], tolerance = 1e-8)
})

test_that("a common effect and the difference of one group is the same model as one effect per group", {
    data <- data_with_names(seed = 9)
    income <- data$V[, "income", drop = FALSE]
    per_group <- strict(X = data$X, W = data$W, V = income, V_by_group = TRUE)
    repeated <- array(income, c(60, 2, 1))
    expect_error(run_em(X = data$X, W = data$W, V = income, T = repeated), "same covariate")

    mask <- array(c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE), c(2, 3, 1))
    expect_silent(difference <- strict(X = data$X, W = data$W, V = income, T = repeated, gamma_mask = mask))
    expect_equal(difference$prob, per_group$prob, tolerance = 1e-5)
    expect_equal(
        unname(difference$beta[, 1] + difference$gamma["young", , 1]), unname(per_group$gamma["young", , 1]),
        tolerance = 1e-5
    )
})

test_that("the rank conditions use the estimated coefficients of each candidate", {
    data <- data_with_names(seed = 10)
    V <- cbind(a = data$V[, 1], b = 2 * data$V[, 1])
    expect_warning(run_em(X = data$X, W = data$W, V = V, maxiter = 2), "collinear.*4 coefficients per candidate")
    apart <- matrix(c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE), 3, 2)
    expect_silent(run_em(X = data$X, W = data$W, V = V, beta_mask = apart, maxiter = 2))
    apart[2, 1] <- TRUE
    expect_warning(
        run_em(X = data$X, W = data$W, V = V, beta_mask = apart, maxiter = 2),
        "4 coefficients of candidate centre"
    )

    # A group without a varying covariate only matters if its effect is estimated
    constant <- replace(data$T, cbind(1:60, 2, 1), 3)
    young <- array(c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE), c(2, 3, 1))
    expect_silent(fit <- run_em(X = data$X, W = data$W, T = constant, gamma_mask = young, maxiter = 2))
    expect_equal(unname(fit$gamma["old", , 1]), c(0, 0))
})

test_that("covariate_impact() only tests the estimated coefficients", {
    data <- data_with_names(seed = 11)
    mask <- eim(data$X, data$W, data$V, T = data$T)$gamma_mask
    mask["old", "left", ] <- FALSE
    beta_mask <- matrix(c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE), 3, 2)
    fit <- strict(X = data$X, W = data$W, V = data$V, T = data$T, beta_mask = beta_mask, gamma_mask = mask)
    impact <- covariate_impact(fit)
    expect_equal(impact$tests$matters_df, c(2L, 0L, 3L))
    # In "left" the effects are equal only if the one of the young is zero
    expect_equal(impact$tests$differs_df, c(NA, NA, 2L))
    differs <- rbind(
        c("gamma[young,left,rural]" = 1, "gamma[young,centre,rural]" = 0, "gamma[old,centre,rural]" = 0),
        c(0, 1, -1)
    )
    expect_equal(impact$tests$differs_statistic[3], unname(linear_hypothesis(fit, differs)$statistic))
    expect_equal(unname(impact$impact[, , "age"]), matrix(0, 2, 3))
    expect_true(is.na(impact$tests$matters_p_value[2]))
})

test_that("the masks are validated", {
    data <- data_with_names(seed = 12)
    model <- eim(data$X, data$W, data$V, T = data$T)
    beta_mask <- model$beta_mask
    fit_with <- function(...) run_em(model, ...)

    expect_error(fit_with(beta_mask = beta_mask | TRUE), "'beta_mask' needs a reference candidate")
    expect_error(fit_with(beta_mask = beta_mask[1:2, ]), "(c x a), with every candidate", fixed = TRUE)
    expect_error(fit_with(gamma_mask = model$gamma_mask[, 1:2, , drop = FALSE]), "2 x 3 x 1")
    expect_error(fit_with(beta_mask = replace(beta_mask, 1, NA)), "TRUE (estimated) or FALSE", fixed = TRUE)
    expect_error(fit_with(beta_mask = 2 * beta_mask), "TRUE (estimated) or FALSE", fixed = TRUE)
    wrong <- beta_mask
    colnames(wrong)[1] <- "wage"
    expect_error(fit_with(beta_mask = wrong), "names of dimension 2 of 'beta_mask' (wage, age) must be", fixed = TRUE)
    expect_error(eim(data$X, data$W, beta_mask = beta_mask), "'beta_mask' requires 'V'")
    expect_error(run_em(X = data$X, W = data$W, V = data$V, gamma_mask = model$gamma_mask), "'gamma_mask' requires 'T'")

    # Changed by hand in only one of them
    conflict <- model
    conflict$gamma_mask[, "centre", ] <- FALSE
    conflict$gamma_mask[, "right", ] <- TRUE
    expect_error(run_em(conflict), "It is right in 'beta_mask' and centre in 'gamma_mask'")
    expect_error(bootstrap(conflict, nboot = 2), "bootstrap: 'beta_mask' and 'gamma_mask' must have the same reference")

    restricted <- replace(beta_mask, 1, FALSE)
    for (method in c("joint", "average")) {
        expect_error(
            fit_with(beta_mask = restricted, symmetric = TRUE, symmetric_weight_method = method),
            "a symmetric fit estimates every coefficient"
        )
    }
    expect_error(bootstrap(model, nboot = 2, beta_mask = restricted, symmetric = TRUE), "a symmetric fit estimates")

    start <- matrix(0.1, 2, 2)
    expect_error(fit_with(beta_mask = restricted, beta_init = start), "must be zero for the coefficients")
    expect_error(fit_with(beta_mask = restricted, beta_init = replace(start, 1, 0), maxiter = 2), NA)

    fit <- fit_with(beta_mask = restricted, maxiter = 20)
    fit$beta_mask[1, 1] <- TRUE
    expect_error(standard_errors(fit), "'beta_mask' changed after the fit")
    expect_error(covariate_impact(fit), "'beta_mask' changed after the fit")
    expect_error(run_em(fit, maxiter = 2), NA)
})
