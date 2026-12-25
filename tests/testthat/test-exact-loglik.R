# Log-likelihood of the exact method, with every way of splitting the votes of a ballot box between two groups
enumerate_loglik <- function(prob, X, W) {
    sum(vapply(seq_len(nrow(X)), function(b) {
        x <- X[b, ]
        w <- W[b, ]
        p <- if (length(dim(prob)) == 3L) prob[, , b] else prob
        total <- 0
        for (i in 0:min(w[1], x[1])) {
            for (j in 0:min(w[1] - i, x[2])) {
                z <- c(i, j, w[1] - i - j)
                if (z[3] > x[3]) next
                total <- total + dmultinom(z, prob = p[1, ]) * dmultinom(x - z, prob = p[2, ])
            }
        }
        log(total)
    }, numeric(1)))
}

test_that("the exact log-likelihood is the one of the enumeration, for any order of the candidates", {
    sim <- simulate_election(num_ballots = 30, num_candidates = 3, num_groups = 2, ballot_voters = 20, seed = 3)
    for (order in list(1:3, c(1, 3, 2), 3:1)) {
        X <- sim$X[, order]
        fit <- run_em(X = X, W = sim$W, method = "exact")
        expect_equal(as.numeric(fit$logLik), enumerate_loglik(fit$prob, X, sim$W), tolerance = 1e-8)
    }
})

test_that("the exact log-likelihood allows ballot boxes where a group has no voters", {
    sim <- simulate_election(num_ballots = 20, num_candidates = 3, num_groups = 2, ballot_voters = 20, seed = 5)
    X <- rbind(sim$X, c(5, 3, 2), c(1, 4, 5))
    W <- rbind(sim$W, c(0, 10), c(10, 0))
    fit <- run_em(X = X, W = W, method = "exact")
    expect_equal(as.numeric(fit$logLik), enumerate_loglik(fit$prob, X, W), tolerance = 1e-8)
})

test_that("the exact fit does not depend on the order of the candidates", {
    sim <- simulate_election(num_ballots = 40, num_candidates = 3, num_groups = 2, ballot_voters = 20, seed = 3)
    order <- c(1, 3, 2)
    a <- run_em(X = sim$X, W = sim$W, method = "exact", param_threshold = 1e-8)
    b <- run_em(X = sim$X[, order], W = sim$W, method = "exact", param_threshold = 1e-8)
    expect_equal(unname(a$prob[, order]), unname(b$prob), tolerance = 1e-6)
    expect_equal(a$logLik, b$logLik, tolerance = 1e-8)
})

test_that("the parametric exact log-likelihood is the one of the enumeration", {
    sim <- simulate_election(
        num_ballots = 30, num_candidates = 3, num_groups = 2, ballot_voters = 20, num_covariates = 1, seed = 3
    )
    fit <- run_em(X = sim$X, W = sim$W, V = sim$V, method = "exact", param_threshold = 1e-8, adjust_prob_cond_method = "")
    expect_equal(as.numeric(fit$logLik), enumerate_loglik(fit$prob, sim$X, sim$W), tolerance = 1e-6)
})
