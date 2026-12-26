test_that("a symmetric fit with group_agg is the one of the aggregated groups", {
    sim <- simulate_election(
        num_ballots = 30, num_candidates = 3, num_groups = 4, ballot_voters = rep(60, 30), seed = 41
    )
    aggregated <- cbind(rowSums(sim$W[, 1:2]), rowSums(sim$W[, 3:4]))
    prob <- rbind(c(0.1, 0.2, 0.7), c(0.6, 0.3, 0.1))
    fields <- c("prob", "cond_prob", "expected_outcome", "prob_inv", "symmetric_weights", "logLik")
    covariate <- matrix(seq(-1, 1, length.out = 30))
    for (weights in c("joint", "average", "delta_ll", "mae_inverse")) {
        for (V in list(NULL, covariate)) {
            for (initial in list("group_proportional", prob)) {
                fit <- function(...) {
                    run_em(
                        X = sim$X, V = V, method = "mult", maxiter = 20, initial_prob = initial, symmetric = TRUE,
                        symmetric_weight_method = weights, ...
                    )
                }
                grouped <- fit(W = sim$W, group_agg = c(2, 4))
                expect_equal(dim(grouped$prob)[1:2], c(2, 3))
                expect_equal(
                    lapply(grouped[fields], unname), lapply(fit(W = aggregated)[fields], unname),
                    tolerance = 1e-10
                )
            }
        }
    }

    # An object that is already aggregated
    object <- run_em(X = sim$X, W = sim$W, group_agg = c(2, 4), maxiter = 5)
    again <- run_em(object, symmetric = TRUE, symmetric_weight_method = "average", maxiter = 20)
    expect_equal(
        unname(again$prob),
        unname(run_em(
            X = sim$X, W = aggregated, symmetric = TRUE, symmetric_weight_method = "average", maxiter = 20
        )$prob),
        tolerance = 1e-10
    )
})
