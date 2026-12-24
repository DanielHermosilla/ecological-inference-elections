# T holds the covariates t_bga of each group in each ballot box, with one coefficient gamma_gca per group

simulate_with_T <- function(B = 40L, G = 3L, C = 3L, At = 1L, seed = 1) {
    sim <- simulate_election(
        num_ballots = B, num_candidates = C, num_groups = G, ballot_voters = 60,
        num_covariates = 1, num_group_covariates = At, seed = seed
    )
    dimnames(sim$T) <- list(NULL, NULL, paste0("t", seq_len(At)))
    sim
}

softmax <- function(eta) {
    exp(eta) / sum(exp(eta))
}

test_that("the probabilities follow the model with V and T", {
    data <- simulate_with_T(At = 2L)
    fit <- run_em(X = data$X, W = data$W, V = data$V, T = data$T, symmetric = FALSE, maxnewton = 3)

    expect_equal(dim(fit$gamma), c(3L, 2L, 2L))
    expect_equal(dimnames(fit$gamma)[[3]], c("t1", "t2"))
    for (b in c(1L, 23L)) {
        for (g in 1:3) {
            eta <- fit$alpha[g, ] + fit$beta %*% data$V[b, ] + fit$gamma[g, , ] %*% data$T[b, g, ]
            expect_equal(unname(fit$prob[g, , b]), softmax(c(eta, 0)), tolerance = 1e-9)
        }
    }
})

test_that("the reverse direction uses the covariate of each group in its column", {
    data <- simulate_with_T(seed = 2)
    fit <- run_em(
        X = data$X, W = data$W, V = data$V, T = data$T,
        symmetric = TRUE, symmetric_weight_method = "average", maxnewton = 3
    )

    expect_equal(dim(fit$alpha_inv), c(3L, 2L))
    expect_equal(dim(fit$beta_inv), c(2L, 1L))
    expect_equal(dim(fit$gamma_inv), c(3L, 2L, 1L))
    for (b in c(1L, 23L)) {
        for (c in 1:3) {
            eta <- fit$alpha_inv[c, ] + fit$beta_inv %*% data$V[b, ] + fit$gamma_inv[c, , 1] * data$T[b, 1:2, 1]
            expect_equal(unname(fit$prob_inv[c, , b]), softmax(c(eta, 0)), tolerance = 1e-9)
        }
    }
})

test_that("the M-step agrees with a logistic regression on the conditional probabilities", {
    data <- simulate_with_T(G = 2L, C = 2L, seed = 3)
    weights <- as.vector(data$W)
    group <- factor(rep(1:2, each = 40))
    t <- as.vector(data$T[, , 1])
    v <- rep(data$V[, 1], 2)

    fit <- run_em(
        X = data$X, W = data$W, V = data$V, T = data$T, param_threshold = 1e-8, maxiter = 5000, maxnewton = 20,
        adjust_prob_cond_method = ""
    )
    forward <- suppressWarnings(stats::glm(
        as.vector(t(fit$cond_prob[, 1, ])) ~ 0 + group + v + group:t,
        family = stats::binomial(), weights = weights
    ))
    expected <- c(fit$alpha[, 1], fit$beta[1, 1], fit$gamma[, 1, 1])
    expect_equal(unname(stats::coef(forward)), unname(expected), tolerance = 1e-2)
})

test_that("T works without V", {
    data <- simulate_with_T(seed = 4)
    for (symmetric in c(FALSE, TRUE)) {
        fit <- run_em(X = data$X, W = data$W, T = data$T, symmetric = symmetric)
        expect_null(fit$beta)
        expect_true(all(is.finite(fit$gamma)))
        expect_equal(unname(apply(fit$prob, c(1, 3), sum)), matrix(1, 3, 40))
    }
    expect_output(print(fit), "Attributes per group (T) [b x g x a]: 40 x 3 x 1", fixed = TRUE)
    expect_output(print(fit), "gamma")
    expect_equal(summary(fit)$group_attributes, 1L)
})

test_that("an effect with opposite signs across groups is recovered by T and not by V", {
    set.seed(61)
    v <- as.numeric(scale(rnorm(60)))
    W <- cbind(rbinom(60, 200, rbeta(60, 2, 2)), 0)
    W[, 2] <- 200 - W[, 1]
    votes <- rbinom(60, W[, 1], plogis(0.2 + v)) + rbinom(60, W[, 2], plogis(-0.2 - v))
    X <- cbind(votes, 200 - votes)

    by_group <- run_em(X = X, W = W, T = array(v, c(60, 2, 1)))
    expect_gt(by_group$gamma[1, 1, 1], 0.5)
    expect_lt(by_group$gamma[2, 1, 1], -0.5)

    common <- run_em(X = X, W = W, V = matrix(v))
    expect_lt(abs(common$beta[1, 1]), 0.3)
})

test_that("starting values are used and validated", {
    data <- simulate_with_T(seed = 5)
    model <- eim(X = data$X, W = data$W, V = data$V, T = data$T)
    start <- array(0.3, c(3, 2, 1))
    default <- run_em(model, maxiter = 1)
    expect_gt(max(abs(run_em(model, gamma_init = start, maxiter = 1)$gamma - default$gamma)), 1e-3)
    expect_equal(run_em(model, gamma_init = 0 * start, maxiter = 1)$gamma, default$gamma)

    expect_error(run_em(model, gamma_init = matrix(0, 3, 2)), "'gamma_init' must be an array")
    expect_error(run_em(X = data$X, W = data$W, V = data$V, gamma_init = start), "'gamma_init' requires 'T'")
    expect_error(bootstrap(model, nboot = 2, gamma_init = matrix(0, 3, 2)), "'gamma_init' must be an array")
})

test_that("T is validated", {
    data <- simulate_with_T(seed = 6)
    expect_error(eim(data$X, data$W, T = data$T[, , 1]), "three dimensions")
    expect_error(eim(data$X, data$W, T = data$T[, 1:2, , drop = FALSE]), "dimensions (b x g x a)", fixed = TRUE)
    expect_error(run_em(eim(data$X, data$W), T = data$T[1:3, , , drop = FALSE]), "dimensions (b x g x a)", fixed = TRUE)
    expect_error(eim(data$X, data$W, T = replace(data$T, 1, NA)), "missing")
    expect_error(eim(T = data$T), "must also provide")
    expect_error(get_agg_proxy(eim(data$X, data$W, T = data$T), sd_threshold = 0.1), "not supported")
})

test_that("group aggregation weights T by the voters of each group", {
    W <- matrix(c(2, 3, 5, 0, 0, 4, 4, 1, 5, 1, 3, 6), 4, 3, byrow = TRUE)
    X <- cbind(rowSums(W) %/% 2, rowSums(W) - rowSums(W) %/% 2)
    T <- array(c(1, 7, 2, 8, 3, 9, 4, 10, 5, 11, 6, 12), c(4, 3, 1))
    for (method in c("joint", "average")) {
        fit <- suppressWarnings(run_em(
            X = X, W = W, T = T, group_agg = c(2, 3), symmetric = TRUE, symmetric_weight_method = method, maxiter = 2
        ))
        expect_equal(unname(fit$T_agg[, 1, 1]), c((2 * 1 + 3 * 3) / 5, 0, (4 * 2 + 1 * 4) / 5, (1 * 8 + 3 * 10) / 4))
        expect_equal(unname(fit$T_agg[, 2, 1]), T[, 3, 1])
        expect_equal(dim(fit$gamma), c(2L, 1L, 1L))
        expect_equal(dim(fit$prob), c(2L, 2L, 4L))
    }
})

test_that("the bootstrap resamples T with its ballot box", {
    data <- simulate_with_T(B = 20L, seed = 7)
    boot <- bootstrap(X = data$X, W = data$W, V = data$V, T = data$T, nboot = 3, seed = 815, maxiter = 5)
    expect_equal(dim(boot$sd_gamma), c(3L, 2L, 1L))
    expect_null(boot$sd_gamma_inv)

    # Same draws as the bootstrap
    set.seed(815)
    rows <- matrix(floor(runif(20 * 3) * 20) + 1, 20, 3)
    draws <- apply(rows, 2, function(i) {
        fit <- run_em(
            X = data$X[i, ], W = data$W[i, ], V = data$V[i, , drop = FALSE], T = data$T[i, , , drop = FALSE], maxiter = 5
        )
        c(fit$alpha, fit$beta, fit$gamma)
    })
    expect_equal(c(boot$sd_alpha, boot$sd_beta, boot$sd_gamma), apply(draws, 1, sd), tolerance = 1e-8)

    both <- bootstrap(
        X = data$X, W = data$W, T = data$T, nboot = 2, seed = 1, maxiter = 3,
        symmetric = TRUE, symmetric_weight_method = "average"
    )
    expect_equal(dim(both$sd_gamma_inv), c(3L, 2L, 1L))
    expect_null(both$sd_beta)
})

test_that("a covariate of T that is constant for a group is not estimated there", {
    data <- simulate_with_T(G = 2L, C = 2L, seed = 8)
    data$T[, 2, 1] <- 3
    args <- list(X = data$X, W = data$W, T = data$T, symmetric = TRUE, symmetric_weight_method = "average")
    expect_warning(fit <- do.call(run_em, args), "does not vary across ballot boxes for group 2, covariate 1")
    expect_true(is.na(fit$gamma[2, 1, 1]))
    expect_true(is.finite(fit$gamma[1, 1, 1]))
    expect_true(all(is.finite(fit$prob)))
})

test_that("T is read back from a JSON file", {
    data <- simulate_with_T(At = 2L, seed = 10)
    fit <- run_em(X = data$X, W = data$W, T = data$T, maxiter = 2)
    file <- tempfile(fileext = ".json")
    on.exit(unlink(file))
    suppressMessages(save_eim(fit, file))
    expect_equal(eim(json_path = file)[["T"]], fit[["T"]], tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("the same covariate cannot be in V and T", {
    data <- simulate_with_T(G = 2L, C = 2L, seed = 9)
    same <- array(data$V[, 1], c(40, 2, 1))
    expect_error(run_em(X = data$X, W = data$W, V = data$V, T = 3 * same + 2), "same covariate")
})

test_that("the identification check computes both rank conditions", {
    W <- rbind(c(5, 5), c(4, 6), c(6, 4), c(3, 7))
    X <- cbind(c(4, 5, 5, 4), c(6, 5, 5, 6))
    V <- matrix(1:4, 4, 1)

    ok <- fastei:::.check_identification(eim(X = X, W = W, V = V))
    expect_equal(ok[c("columns", "pairs", "distinguishable_pairs", "rank_M", "rank_M_L")], list(
        columns = 3L, pairs = 8L, distinguishable_pairs = 6L, rank_M = 3L, rank_M_L = 3L
    ))
    expect_true(ok$concave && ok$identified)

    # A constant covariate is collinear with the group effects
    constant <- eim(X = X, W = W, V = matrix(1, 4, 1))
    expect_false(fastei:::.check_identification(constant)$concave)
    expect_warning(run_em(constant, maxiter = 2), "collinear")

    # Groups of the same size in every ballot box are not distinguishable
    ties <- eim(X = X, W = matrix(5, 4, 2), V = V)
    expect_true(fastei:::.check_identification(ties)$concave)
    expect_false(fastei:::.check_identification(ties)$identified)
    expect_warning(run_em(ties, maxiter = 2), "groups of the same size")

    expect_error(fastei:::.check_identification(eim(X = X, W = W)), "'V' or 'T'")
})

test_that("theta stores the coefficients of each candidate together", {
    alpha <- matrix(1:6, 3, 2)
    beta <- matrix(7:8, 2, 1)
    gamma <- array(9:20, c(3, 2, 2))
    theta <- fastei:::.pack_theta(alpha, beta, gamma)
    expect_equal(theta[1:10], c(1, 2, 3, 7, 9, 15, 10, 16, 11, 17))
    expect_equal(fastei:::.unpack_theta(theta, 3L, 3L, 1L, 2L), list(alpha = alpha, beta = beta, gamma = gamma))
})

test_that("V_by_group is the same fit as T with the covariate repeated over the groups", {
    data <- simulate_election(
        num_ballots = 40, num_candidates = 3, num_groups = 3, ballot_voters = 60, num_covariates = 3, seed = 11
    )
    V <- data$V
    colnames(V) <- c("income", "age", "rural")
    repeated <- array(0, c(40, 3, 2), dimnames = list(NULL, NULL, c("income", "rural")))
    for (g in 1:3) {
        repeated[, g, ] <- V[, c("income", "rural")]
    }
    expected <- run_em(X = data$X, W = data$W, V = V[, "age", drop = FALSE], T = repeated)

    selections <- list(c("income", "rural"), c("rural", "income"), c(1, 3), c(TRUE, FALSE, TRUE))
    for (selection in selections) {
        fit <- run_em(X = data$X, W = data$W, V = V, V_by_group = selection)
        expect_identical(fit$gamma, expected$gamma)
        expect_identical(fit$beta, expected$beta)
        expect_identical(fit$prob, expected$prob)
    }

    # The same through eim() and through an object, which is not modified
    model <- eim(X = data$X, W = data$W, V = V)
    from_model <- run_em(model, V_by_group = c("income", "rural"))
    from_eim <- run_em(eim(X = data$X, W = data$W, V = V, V_by_group = c("income", "rural")))
    expect_identical(from_model$gamma, expected$gamma)
    expect_identical(from_eim$gamma, expected$gamma)
    expect_identical(model$V, V)

    args <- list(nboot = 3, seed = 1, maxiter = 5)
    boot <- do.call(bootstrap, c(list(model, V_by_group = c("income", "rural")), args))
    boot_expected <- do.call(
        bootstrap, c(list(X = data$X, W = data$W, V = V[, "age", drop = FALSE], T = repeated), args)
    )
    expect_identical(boot$sd_gamma, boot_expected$sd_gamma)
})

test_that("V_by_group works for all the columns, without names, and together with T", {
    data <- simulate_with_T(At = 1L, seed = 12)
    V <- cbind(data$V, rnorm(40), rnorm(40))

    # The names follow the original columns
    one <- eim(X = data$X, W = data$W, V = V, V_by_group = 2)
    expect_equal(colnames(one$V), c("v1", "v3"))
    expect_equal(dimnames(one[["T"]])[[3]], "v2")
    for (g in 1:3) {
        expect_equal(unname(one[["T"]][, g, 1]), V[, 2])
    }

    all <- eim(X = data$X, W = data$W, V = V, V_by_group = TRUE)
    expect_null(all[["V"]])
    expect_equal(dim(all[["T"]]), c(40L, 3L, 3L))
    expect_null(run_em(all, maxiter = 2)$beta)

    both <- eim(X = data$X, W = data$W, V = V, T = data$T, V_by_group = 1)
    expect_equal(dimnames(both[["T"]])[[3]], c("t1", "v1"))
    expect_equal(unname(both[["T"]][, , 1]), unname(data$T[, , 1]))
    unnamed <- eim(X = data$X, W = data$W, V = V, T = unname(data$T), V_by_group = 1)
    expect_equal(dimnames(unnamed[["T"]])[[3]], c("t1", "v1"))

    for (none in list(NULL, FALSE, character(0))) {
        untouched <- eim(X = data$X, W = data$W, V = V, V_by_group = none)
        expect_identical(untouched[["V"]], V)
        expect_null(untouched[["T"]])
    }
})

test_that("V_by_group is an effect per group for the aggregated groups, the tests and the errors", {
    data <- simulate_with_T(seed = 13)
    V <- cbind(income = data$V[, 1], age = rnorm(40))
    fit <- run_em(
        X = data$X, W = data$W, V = V, V_by_group = "income", group_agg = c(2, 3),
        param_threshold = 1e-6, adjust_prob_cond_method = ""
    )
    expect_equal(unname(fit$T_agg[, 1, 1]), unname(V[, "income"]))
    expect_equal(dim(fit$gamma), c(2L, 2L, 1L))

    impact <- covariate_impact(fit)
    expect_equal(impact$tests$covariate, c("age", "income"))
    expect_equal(impact$tests$case, c(1L, 3L))
    expect_true(any(grepl("^gamma\\[.*,income\\]$", rownames(vcov(fit)))))
})

test_that("V_by_group is validated", {
    data <- simulate_with_T(seed = 14)
    V <- cbind(income = data$V[, 1], age = rnorm(40))
    model <- eim(X = data$X, W = data$W, V = V)

    expect_error(run_em(model, V_by_group = "wage"), "not in 'V': wage", fixed = TRUE)
    expect_error(run_em(eim(data$X, data$W, V = unname(V)), V_by_group = "income"), "Use their numbers")
    expect_error(eim(data$X, data$W, V_by_group = "income"), "requires 'V'")
    for (wrong in list(3, 0, -1, 1.5, NA, NA_real_, c(TRUE, FALSE, TRUE), list("income"))) {
        expect_error(bootstrap(model, nboot = 2, V_by_group = wrong), "must select columns of 'V'")
    }

    moved <- eim(X = data$X, W = data$W, V = V, V_by_group = "income")
    expect_error(run_em(moved, V_by_group = "income"), "already have an effect per group")
    expect_error(
        run_em(eim(data$X, data$W, V = cbind(V, copy = V[, "income"])), V_by_group = "income"),
        "column 2 (copy) of 'V' and slice 1 (income) of 'T' contain the same covariate",
        fixed = TRUE
    )
})
