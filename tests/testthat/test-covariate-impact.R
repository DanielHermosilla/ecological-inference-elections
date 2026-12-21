# covariate_impact(): the steps cited are those of its help page.

simulate_with_T <- function(seed, B = 80L, G = 2L, C = 3L, I_b = 150L, slopes = NULL) {
    set.seed(seed)
    W <- t(sapply(seq_len(B), function(b) rmultinom(1, I_b, rgamma(G, 2) + 0.05)))
    s <- matrix(rnorm(B * G), B, G)
    alpha <- matrix(rnorm(G * (C - 1), 0, 0.5), G, C - 1)
    gamma <- if (is.null(slopes)) array(rnorm(G * (C - 1), 0, 0.5), c(G, C - 1, 1)) else slopes
    X <- matrix(0L, B, C)
    for (b in seq_len(B)) for (g in seq_len(G)) {
        eta <- c(alpha[g, ] + gamma[g, , 1] * s[b, g], 0)
        X[b, ] <- X[b, ] + as.vector(rmultinom(1, W[b, g], exp(eta) / sum(exp(eta))))
    }
    list(X = X, W = W, T = array(s, c(B, G, 1L), dimnames = list(NULL, NULL, "s")))
}

fit_T <- function(data, ...) {
    suppressWarnings(run_em(X = data$X, W = data$W, T = data$T, method = "mult", param_threshold = 1e-6, ...))
}

parts_from <- function(alpha, beta = NULL, gamma = NULL) {
    G <- nrow(alpha)
    Cm1 <- ncol(alpha)
    list(
        alpha = alpha,
        beta = if (is.null(beta)) matrix(0, Cm1, 0L) else beta,
        gamma = if (is.null(gamma)) array(0, c(G, Cm1, 0L)) else gamma
    )
}

test_that("impact is zero over the candidates for every group and covariate", {
    impact <- suppressWarnings(covariate_impact(fit_T(simulate_with_T(71))))
    expect_equal(unname(apply(impact$impact, c(1, 3), sum)), matrix(0, 2, 1), tolerance = 1e-10)
    expect_equal(unname(colSums(impact$by_candidate$impact)), 0, tolerance = 1e-10)
})

test_that("Steps 1 to 3 match a hand computation with C = 2", {
    W <- rbind(c(10, 30), c(25, 15))
    v <- c(-1, 2)
    V <- matrix(v, 2, 1)
    alpha <- matrix(c(0.5, -0.5), 2, 1)
    beta <- matrix(0.8, 1, 1)
    spec <- list(source = "V", index = 1L, s = matrix(v, 2, 2), s0 = matrix(v, 2, 2), s1 = matrix(v + 0.5, 2, 2))
    effects <- fastei:::.impact_effects(parts_from(alpha, beta), W, V, NULL, spec)

    p0 <- plogis(outer(c(0.5, -0.5), 0.8 * v, "+"))
    p1 <- plogis(outer(c(0.5, -0.5), 0.8 * (v + 0.5), "+"))
    expected <- rowSums(t(W) * (p1 - p0)) / colSums(W)
    expect_equal(effects$impact[, 1], expected, tolerance = 1e-12)
    expect_equal(effects$impact[, 2], -expected, tolerance = 1e-12)

    # With C = 2 the derivative is nu_ga p_bg1 (1 - p_bg1)
    p <- fastei:::.impact_softmax(fastei:::.impact_eta(parts_from(alpha, beta), V, NULL))
    local <- fastei:::.impact_local_effect(p, effects$nu)
    expect_equal(local[1, 2, 1], 0.8 * p[1, 2, 1] * (1 - p[1, 2, 1]), tolerance = 1e-12)
})

test_that("Delta / delta approximates the weighted mean of the local effect", {
    fit <- fit_T(simulate_with_T(72))
    input <- fastei:::.impact_inputs(fit)
    s <- fastei:::.impact_s("T", 1L, input)
    small <- 1e-5
    spec <- list(source = "T", index = 1L, s = s, s0 = s, s1 = s + small)
    effects <- fastei:::.impact_effects(input$parts, input$W, input$V, input$T, spec)
    local <- fastei:::.impact_local_effect(effects$p, effects$nu)
    expect_equal(effects$impact / small, fastei:::.impact_group_mean(local, input$W), tolerance = 1e-4)
})

test_that("cases 1 and 3 coincide when gamma_gca = beta_ca for every group", {
    set.seed(73)
    B <- 12L
    W <- t(sapply(seq_len(B), function(b) rmultinom(1, 40, c(1, 2))))
    v <- rnorm(B)
    alpha <- matrix(c(0.2, -0.3, 0.6, 0.1), 2, 2)
    beta <- matrix(c(0.7, -0.4), 2, 1)
    gamma <- array(rep(beta, each = 2L), c(2L, 2L, 1L))
    s <- matrix(v, B, 2L)
    spec_v <- list(source = "V", index = 1L, s = s, s0 = s, s1 = s + 1)
    spec_t <- list(source = "T", index = 1L, s = s, s0 = s, s1 = s + 1)

    case1 <- fastei:::.impact_effects(parts_from(alpha, beta), W, matrix(v, B, 1L), NULL, spec_v)
    case3 <- fastei:::.impact_effects(parts_from(alpha, NULL, gamma), W, matrix(0, B, 0L), array(v, c(B, 2L, 1L)), spec_t)
    expect_equal(case1$impact, case3$impact, tolerance = 1e-12)
    expect_equal(case1$importance, case3$importance, tolerance = 1e-12)
})

test_that("the analytic gradient matches finite differences of Delta_gca and Delta_ca", {
    fit <- fit_T(simulate_with_T(74, B = 40L, G = 2L, C = 3L))
    input <- fastei:::.impact_inputs(fit)
    s <- fastei:::.impact_s("T", 1L, input)
    spec <- list(source = "T", index = 1L, s = s, s0 = s, s1 = s + 0.5)
    effects <- fastei:::.impact_effects(input$parts, input$W, input$V, input$T, spec)
    gradient <- fastei:::.impact_gradient(effects, input$W, input$V, input$T, spec)

    impact_at <- function(theta) {
        parts <- fastei:::.unpack_theta(theta, input$G, input$C, input$Av, input$At)
        fastei:::.impact_effects(parts, input$W, input$V, input$T, spec)$impact
    }
    h <- 1e-6
    numeric_gradient <- sapply(seq_along(input$theta), function(j) {
        step <- numeric(length(input$theta))
        step[j] <- h
        as.vector(impact_at(input$theta + step) - impact_at(input$theta - step)) / (2 * h)
    })
    expect_equal(unname(gradient), numeric_gradient, tolerance = 1e-5)

    weights <- colSums(input$W) / sum(input$W)
    combined <- crossprod(weights, gradient[1:2, , drop = FALSE])
    by_candidate_at <- function(theta) fastei:::.impact_by_candidate(impact_at(theta), input$W)[1]
    numeric_combined <- sapply(seq_along(input$theta), function(j) {
        step <- numeric(length(input$theta))
        step[j] <- h
        (by_candidate_at(input$theta + step) - by_candidate_at(input$theta - step)) / (2 * h)
    })
    expect_equal(as.vector(combined), numeric_combined, tolerance = 1e-5)
})

test_that("a 0/1 covariate is contrasted from 0 to 1", {
    data <- simulate_with_T(75)
    data$T[, , 1] <- as.numeric(data$T[, , 1] > 0)
    impact <- suppressWarnings(covariate_impact(fit_T(data)))
    expect_equal(impact$covariates$contrast, "binary")
    expect_equal(impact$covariates$delta, 1)
    expect_warning(covariate_impact(fit_T(data), delta = c(s = 0.5)), "ignored")
})

test_that("a covariate in [0, 1] that leaves the range is reported, not truncated", {
    data <- simulate_with_T(76)
    data$T[, , 1] <- pnorm(data$T[, , 1])
    fit <- fit_T(data)
    expect_warning(impact <- covariate_impact(fit, delta = c(s = 0.4)), "outside")
    expect_equal(impact$covariates$delta, 0.4)
})

test_that("Delta recovers slopes of opposite sign", {
    slopes <- array(c(1, -1), c(2L, 1L, 1L))
    data <- simulate_with_T(77, B = 60L, G = 2L, C = 2L, I_b = 200L, slopes = slopes)
    impact <- suppressWarnings(covariate_impact(fit_T(data)))
    expect_gt(impact$impact[1, 1, 1], 0.05)
    expect_lt(impact$impact[2, 1, 1], -0.05)
    expect_true(all(impact$lower[1, 1, 1] > 0, impact$upper[2, 1, 1] < 0))
})

test_that("reordering the candidates permutes Delta and leaves W unchanged", {
    data <- simulate_with_T(78)
    fit <- fit_T(data)
    order <- c(3L, 1L, 2L)
    permuted <- data
    permuted$X <- data$X[, order]
    fit_permuted <- fit_T(permuted)

    impact <- suppressWarnings(covariate_impact(fit))
    impact_permuted <- suppressWarnings(covariate_impact(fit_permuted))
    expect_equal(unname(impact_permuted$impact[, , 1]), unname(impact$impact[, order, 1]), tolerance = 2e-4)
    expect_equal(impact_permuted$tests$matters_statistic, impact$tests$matters_statistic, tolerance = 2e-3)
    expect_equal(impact_permuted$tests$differs_statistic, impact$tests$differs_statistic, tolerance = 2e-3)
})

test_that("the cases are detected and reported", {
    data <- simulate_with_T(79)
    v <- matrix(rnorm(nrow(data$X) * 2L), ncol = 2L, dimnames = list(NULL, c("x1", "x2")))
    T_case3 <- array(v[, 2], c(nrow(v), 2L, 1L), dimnames = list(NULL, NULL, "x2"))
    fit <- suppressWarnings(run_em(X = data$X, W = data$W, V = v[, 1, drop = FALSE], T = T_case3, method = "mult"))
    impact <- suppressWarnings(covariate_impact(fit))
    expect_equal(impact$covariates$covariate, c("x1", "x2"))
    expect_equal(impact$covariates$case, c(1L, 3L))
    expect_true(is.na(impact$tests$differs_statistic[1]))
    expect_equal(impact$tests$matters_df, c(2L, 4L))
    expect_equal(impact$tests$differs_df[2], 2L)
    expect_match(impact$tests$differs_compares[2], "case 1")

    t_case2 <- fit_T(data)
    expect_equal(suppressWarnings(covariate_impact(t_case2))$covariates$case, 2L)
    expect_match(suppressWarnings(covariate_impact(t_case2))$tests$differs_compares, "t_bga")
})

test_that("delta, level and the choice of covariates are honoured", {
    data <- simulate_with_T(80)
    fit <- fit_T(data)
    wide <- suppressWarnings(covariate_impact(fit, level = 0.99))
    narrow <- suppressWarnings(covariate_impact(fit, level = 0.5))
    expect_true(all(wide$upper - wide$lower > narrow$upper - narrow$lower))

    doubled <- suppressWarnings(covariate_impact(fit, delta = c(s = 2)))
    expect_equal(doubled$covariates$delta, 2)
    expect_error(covariate_impact(fit, covariates = "nope"), "unknown")
    expect_error(covariate_impact(fit, delta = 0.5), "named")
    expect_error(covariate_impact(fit, level = 2), "level")
})

test_that("the importance is computed from the within-group mean", {
    W <- rbind(c(10, 30), c(20, 20))
    V <- matrix(c(1, 3), 2, 1)
    parts <- parts_from(matrix(c(0, 0), 2, 1), matrix(1, 1, 1))
    s <- matrix(c(1, 3), 2, 2)
    spec <- list(source = "V", index = 1L, s = s, s0 = s, s1 = s + 1)
    effects <- fastei:::.impact_effects(parts, W, V, NULL, spec)
    s_bar <- colSums(s * W) / colSums(W)
    p <- plogis(c(1, 3))
    p_star <- matrix(plogis(s_bar), 2, 2, byrow = TRUE)
    distance <- abs(cbind(p, p) - p_star)
    expect_equal(effects$importance, 50 * 2 * sum(W * distance) / sum(W), tolerance = 1e-12)
})

test_that("symmetric fits return point estimates and NA, unless vcov is given", {
    sim <- simulate_election(
        num_ballots = 40, num_candidates = 3, num_groups = 2, ballot_voters = 60,
        num_covariates = 1, num_districts = 8, seed = 81
    )
    joint <- suppressWarnings(run_em(sim, symmetric = TRUE, maxiter = 30))
    small <- c(v1 = 1e-3)
    expect_warning(point <- covariate_impact(joint, delta = small), "does not cover")
    expect_true(all(is.finite(point$impact)))
    expect_true(all(is.na(point$se)))
    expect_true(is.na(point$tests$matters_statistic))

    d <- length(unlist(joint[c("alpha", "beta")]))
    with_vcov <- covariate_impact(joint, delta = small, vcov = diag(0.01, d))
    expect_true(all(is.finite(with_vcov$se)))
})

test_that("invalid fits and groups without voters are handled", {
    sim <- simulate_election(num_ballots = 30, num_candidates = 2, num_groups = 2, seed = 82)
    expect_error(covariate_impact(run_em(sim)), "parametric")
    expect_error(covariate_impact(sim), "parametric")

    data <- simulate_with_T(83, G = 3L)
    data$W[, 2] <- data$W[, 1] + data$W[, 2]
    data$W[, 1] <- 0L
    fit <- fit_T(data)
    impact <- suppressWarnings(covariate_impact(fit))
    expect_true(all(is.na(impact$impact[1, , ])))
    expect_true(all(is.finite(impact$impact[2:3, , ])))
    expect_true(all(is.finite(impact$by_candidate$impact)))
})

test_that("the S3 methods give the long format and the summaries", {
    impact <- suppressWarnings(covariate_impact(fit_T(simulate_with_T(84))))
    long <- as.data.frame(impact)
    expect_named(long, c("covariate", "group", "candidate", "estimate", "se", "lower", "upper"))
    expect_equal(nrow(long), 2L * 3L * 1L)
    expect_equal(long$estimate[2], unname(impact$impact[2, 1, 1]))
    expect_equal(nrow(as.data.frame(impact, by = "candidate")), 3L)
    expect_output(print(impact), "Wald tests")
    expect_output(print(summary(impact)), "Importance")
})
