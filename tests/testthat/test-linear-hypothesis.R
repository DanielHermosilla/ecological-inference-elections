# linear_hypothesis(): Wald tests of R theta = r.

fit_V <- function(seed, B = 60L, C = 3L) {
    sim <- simulate_election(
        num_ballots = B, num_candidates = C, num_groups = 2, ballot_voters = 150,
        num_covariates = 1, num_districts = 12, seed = seed
    )
    run_em(X = sim$X, W = sim$W, V = scale(sim$V), method = "mult", param_threshold = 1e-8)
}

test_that("one coefficient gives the square of its z statistic", {
    fit <- fit_V(91)
    V_hat <- vcov(fit)
    theta <- fastei:::.se_inputs(fit, "test")$theta
    test <- linear_hypothesis(fit, "beta[c1,v1]")
    j <- match("beta[c1,v1]", rownames(V_hat))
    expect_s3_class(test, "htest")
    expect_equal(unname(test$statistic), theta[j]^2 / V_hat[j, j], tolerance = 1e-10)
    expect_equal(unname(test$parameter), 1L)
    expect_equal(test$p.value, pchisq(unname(test$statistic), 1, lower.tail = FALSE))
    expect_equal(unname(test$estimate), theta[j])
})

test_that("the forms of R agree and match the formula", {
    fit <- fit_V(92)
    V_hat <- unname(vcov(fit, "sandwich"))
    theta <- fastei:::.se_inputs(fit, "test")$theta
    names_theta <- rownames(vcov(fit))

    R <- matrix(0, 1, length(theta))
    R[1, match(c("beta[c1,v1]", "beta[c2,v1]"), names_theta)] <- c(1, -1)
    r <- 0.1
    expected <- drop((R %*% theta - r)^2 / (R %*% V_hat %*% t(R)))

    by_matrix <- linear_hypothesis(fit, R, r = r, estimator = "sandwich")
    by_names <- linear_hypothesis(fit, c("beta[c1,v1]" = 1, "beta[c2,v1]" = -1), r = r, estimator = "sandwich")
    expect_equal(unname(by_matrix$statistic), expected, tolerance = 1e-10)
    expect_equal(unname(by_names$statistic), expected, tolerance = 1e-10)
    expect_match(by_matrix$method, "sandwich")
    expect_output(print(by_names), "Wald test")
    expect_equal(names(by_names$estimate), "beta[c1,v1] - beta[c2,v1]")
    expect_equal(fastei:::.restriction_label(c(a = -2, b = 0, c = 1)), "-2*a + c")
})

test_that("it reproduces the test of covariate_impact that a covariate matters", {
    fit <- fit_V(93)
    impact <- suppressWarnings(covariate_impact(fit))
    test <- linear_hypothesis(fit, c("beta[c1,v1]", "beta[c2,v1]"))
    expect_equal(unname(test$statistic), impact$tests$matters_statistic, tolerance = 1e-10)
    expect_equal(unname(test$parameter), impact$tests$matters_df)
})

test_that("invalid restrictions are rejected", {
    fit <- fit_V(94, C = 2L)
    expect_error(linear_hypothesis(fit, "beta[c9,v1]"), "unknown")
    expect_error(linear_hypothesis(fit, matrix(1, 1, 7)), "one column per estimated coefficient")
    expect_error(linear_hypothesis(fit, rbind(c(1, 0, 0), c(2, 0, 0))), "linearly dependent")
    expect_error(linear_hypothesis(fit, "beta[c1,v1]", r = c(1, 2)), "'r'")
})

test_that("symmetric fits need a given variance", {
    sim <- simulate_election(
        num_ballots = 40, num_candidates = 2, num_groups = 2, ballot_voters = 60,
        num_covariates = 1, num_districts = 8, seed = 95
    )
    joint <- suppressWarnings(run_em(sim, symmetric = TRUE, maxiter = 30))
    expect_error(linear_hypothesis(joint, "beta[c1,v1]"), "symmetric")
    test <- linear_hypothesis(joint, "beta[c1,v1]", vcov = diag(0.04, 3))
    expect_equal(unname(test$statistic), unname(joint$beta[1, 1])^2 / 0.04, tolerance = 1e-10)
    expect_match(test$method, "given")
})
