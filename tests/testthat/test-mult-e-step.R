# Both models share the E-step of `mult`, computed one ballot box at a time

mult_instance <- function(first_ballot_voters) {
    sim <- simulate_election(
        num_ballots = 40, num_candidates = 3, num_groups = 2,
        ballot_voters = rep(100, 40), seed = 1
    )
    sim$X[1, ] <- c(first_ballot_voters, 0, 0)
    sim$W[1, ] <- c(first_ballot_voters, 0)
    list(X = sim$X, W = sim$W, V = matrix(sin(1:40), 40, 1))
}

test_that("a ballot box with zero or one voter does not break the mult E-step", {
    for (voters in 0:1) {
        data <- mult_instance(voters)
        fits <- list(
            run_em(X = data$X, W = data$W, method = "mult"),
            run_em(X = data$X, W = data$W, V = data$V, method = "mult")
        )
        for (fit in fits) {
            expect_true(all(is.finite(fit$prob)))
            expect_true(all(is.finite(fit$cond_prob)))
            expect_true(is.finite(fit$logLik))
            expect_equal(fit$status, 0)
        }
    }
})

test_that("the mult E-step matches its formula with and without covariates", {
    data <- mult_instance(80)
    q_mult <- function(p, w, x) {
        r <- sweep(-p, 2, colSums(w * p), "+")
        q <- sweep(p, 2, x, "*") / r
        q / rowSums(q)
    }
    settings <- list(method = "mult", adjust_prob_cond_method = "", maxiter = 2, param_threshold = 1e-300)

    fit <- do.call(run_em, c(list(X = data$X, W = data$W), settings))
    expected <- vapply(1:40, function(b) q_mult(fit$prob, data$W[b, ], data$X[b, ]), matrix(0, 2, 3))
    # Without an adjustment, the returned p was used in the last E-step
    expect_equal(unname(fit$cond_prob), unname(expected), tolerance = 1e-10)

    fit <- do.call(run_em, c(list(X = data$X, W = data$W, V = data$V), settings))
    expected <- vapply(1:40, function(b) q_mult(fit$prob[, , b], data$W[b, ], data$X[b, ]), matrix(0, 2, 3))
    expect_equal(unname(fit$cond_prob), unname(expected), tolerance = 1e-10)
})
