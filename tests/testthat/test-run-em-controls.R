test_that("run_em respects iteration controls", {
    sim <- simulate_election(
        num_ballots = 6,
        num_candidates = 3,
        num_groups = 2,
        ballot_voters = rep(30, 6),
        lambda = 0.4,
        seed = 120
    )

    fit <- run_em(
        X = sim$X,
        W = sim$W,
        method = "mult",
        maxiter = 3,
        miniter = 2,
        maxtime = 2,
        compute_ll = FALSE
    )

    expect_true(fit$iterations >= 2)
    expect_true(fit$iterations <= 3)
})

test_that("run_em rejects mismatched totals when disabled", {
    sim <- simulate_election(
        num_ballots = 4,
        num_candidates = 3,
        num_groups = 2,
        ballot_voters = rep(25, 4),
        seed = 121
    )

    sim$X[1, 1] <- sim$X[1, 1] + 1

    expect_error(
        run_em(X = sim$X, W = sim$W, allow_mismatch = FALSE),
        "Row-wise mismatch"
    )
})

test_that("run_em counts completed iterations from one", {
    X <- matrix(c(5, 3, 2), nrow = 1)
    W <- matrix(c(6, 4), nrow = 1)

    fit <- run_em(
        X = X, W = W, method = "mvn_pdf", maxiter = 1,
        param_threshold = 0, compute_ll = FALSE
    )

    expect_equal(fit$iterations, 1)
    expect_equal(fit$status, 2L)

    joint_fit <- run_em(
        X = X, W = W, method = "mult", symmetric = TRUE,
        symmetric_weight_method = "joint", adjust_prob_cond_method = "lp",
        maxiter = 1, param_threshold = 0, compute_ll = FALSE
    )
    expect_equal(joint_fit$iterations, 1)
    expect_equal(joint_fit$status, 2L)
})

test_that("non-finite likelihood cannot be reported as convergence", {
    X <- matrix(c(29, 21, 0), nrow = 1)
    W <- matrix(c(30, 20), nrow = 1)
    initial <- rbind(c(1, 0, 0), c(0, 1, 0))

    fit <- run_em(
        X = X, W = W, method = "mvn_pdf", initial_prob = initial,
        maxiter = 5, adjust_prob_cond_method = ""
    )

    expect_equal(fit$status, 3L)
    expect_match(fit$message, "Non-finite log-likelihood")
    expect_equal(fit$iterations, 0)
    expect_identical(fit$logLik, -Inf)
})

test_that("reported likelihood describes the returned probabilities", {
    sim <- simulate_election(
        num_ballots = 6, num_candidates = 3, num_groups = 2,
        ballot_voters = rep(30, 6), seed = 122
    )

    fit <- run_em(
        X = sim$X, W = sim$W, method = "mvn_pdf",
        maxiter = 2, param_threshold = 0
    )

    expect_true(is.finite(fit$logLik))
    expect_equal(
        fit$logLik,
        as.numeric(logLik(fit, prob = fit$prob, method = "mvn_pdf")),
        tolerance = 1e-8
    )
})
