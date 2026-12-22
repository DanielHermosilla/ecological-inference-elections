# simulate_election() with covariates: V for the ballot boxes and T for the groups in each ballot box.

simulate <- function(Av = 2, At = 1, B = 10, G = 2, C = 3, ...) {
    simulate_election(
        num_ballots = B, num_candidates = C, num_groups = G,
        num_covariates = Av, num_group_covariates = At, ...
    )
}

test_that("simulate_election creates consistent parametric data", {
    voters <- c(50, 20, 80, 50, 50, 50, 50, 35, 50, 10)
    sim <- simulate(ballot_voters = voters, seed = 202)

    expect_s3_class(sim, "eim")
    expect_equal(dim(sim$X), c(10, 3))
    expect_equal(dim(sim$W), c(10, 2))
    expect_equal(dim(sim$V), c(10, 2))
    expect_equal(dim(sim[["T"]]), c(10, 2, 1))
    expect_equal(dim(sim$real_alpha), c(2, 2))
    expect_equal(dim(sim$real_beta), c(2, 2))
    expect_equal(dim(sim$real_gamma), c(2, 2, 1))
    expect_equal(dim(sim$real_prob), c(2, 3, 10))
    expect_prob_array(sim$real_prob)

    expect_equal(rowSums(sim$W), voters)
    expect_equal(rowSums(sim$X), voters)
    expect_equal(apply(sim$outcome, c(1, 3), sum), t(sim$W), ignore_attr = TRUE)
    expect_equal(apply(sim$outcome, c(2, 3), sum), t(sim$X), ignore_attr = TRUE)
    expect_equal(rowSums(simulate(ballot_voters = 30, seed = 1)$X), rep(30, 10))
})

test_that("only the requested covariates are returned", {
    only_V <- simulate(At = 0, seed = 203)
    expect_equal(dim(only_V$V), c(10, 2))
    expect_false(any(c("T", "real_gamma") %in% names(only_V)))

    only_T <- simulate(Av = 0, At = 2, seed = 203)
    expect_equal(dim(only_T[["T"]]), c(10, 2, 2))
    expect_false(any(c("V", "real_beta") %in% names(only_T)))

    none <- simulate(Av = 0, At = 0, seed = 203)
    expect_equal(dim(none$real_prob), c(2, 3))
    expect_false(any(c("V", "T", "real_alpha", "real_beta", "real_gamma") %in% names(none)))
})

test_that("the probabilities follow the model of run_em", {
    sim <- simulate(Av = 2, At = 2, G = 3, C = 4, seed = 204)
    for (b in c(1, 7)) {
        for (g in 1:3) {
            eta <- sim$real_alpha[g, ] + sim$real_beta %*% sim$V[b, ] + sim$real_gamma[g, , ] %*% sim[["T"]][b, g, ]
            expect_equal(sim$real_prob[g, , b], exp(c(eta, 0)) / sum(exp(c(eta, 0))), tolerance = 1e-12)
        }
    }
})

test_that("kappa is the strength of the covariates", {
    weak <- simulate(kappa = 0.5, seed = 205)
    strong <- simulate(kappa = 2, seed = 205)
    expect_equal(strong$real_alpha, weak$real_alpha)
    expect_equal(strong$real_beta, 4 * weak$real_beta)
    expect_equal(strong$real_gamma, 4 * weak$real_gamma)

    # The coefficients do not depend on the ballot boxes
    larger <- simulate(kappa = 0.5, seed = 205, B = 40, ballot_voters = 20, lambda = 0.1)
    expect_equal(larger[c("real_alpha", "real_beta", "real_gamma")], weak[c("real_alpha", "real_beta", "real_gamma")])

    none <- simulate(kappa = 0, seed = 205)
    expect_equal(none$real_prob[, , 1], none$real_prob[, , 10])

    # beta and gamma have variance kappa^2 / (Av + At), and alpha has variance one
    many <- simulate(Av = 3, At = 5, B = 2, G = 20, C = 101, kappa = 2, seed = 206)
    expect_equal(sd(many$real_beta), 2 / sqrt(8), tolerance = 0.1)
    expect_equal(sd(many$real_gamma), 2 / sqrt(8), tolerance = 0.05)
    expect_equal(sd(many$real_alpha), 1, tolerance = 0.05)
})

test_that("run_em recovers the coefficients of V and T", {
    sim <- simulate(Av = 1, At = 1, B = 300, kappa = 1, lambda = 0.3, seed = 207)
    fit <- run_em(sim)
    expect_lt(max(abs(fit$alpha - sim$real_alpha)), 0.15)
    expect_lt(max(abs(fit$beta - sim$real_beta)), 0.15)
    expect_lt(max(abs(fit$gamma - sim$real_gamma)), 0.15)
})

test_that("the arguments of the covariates are validated", {
    expect_error(simulate(Av = 1.5), "non-negative integers")
    expect_error(simulate(At = -1), "non-negative integers")
    expect_error(simulate(kappa = -1), "`kappa`")
    expect_error(simulate(ballot_voters = c(10, 20)), "`ballot_voters`")
    expect_warning(simulate(prob = matrix(1 / 3, 2, 3)), "'prob' is ignored")
})
