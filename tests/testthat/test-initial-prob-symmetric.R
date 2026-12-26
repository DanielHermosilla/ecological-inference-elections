test_that("the reverse probabilities of a matrix follow Bayes' rule", {
    # 900 persons of the first group and 100 of the second one. The first candidate gets 450 + 80 votes.
    W <- rbind(c(500, 40), c(400, 60))
    prob <- rbind(c(0.5, 0.5, 0), c(0.8, 0.2, 0))
    reverse <- .reverse_probabilities(prob, W)
    expect_equal(reverse[1, ], c(450, 80) / 530)
    expect_equal(reverse[2, ], c(450, 20) / 470)
    # No group votes for the third one
    expect_equal(reverse[3, ], c(0.5, 0.5))
})

test_that("a symmetric fit starts at the same probabilities with a matrix and with its option", {
    sim <- simulate_election(
        num_ballots = 30, num_candidates = 3, num_groups = 4, ballot_voters = rep(60, 30),
        group_proportions = c(0.6, 0.2, 0.15, 0.05), seed = 41
    )
    # Bayes' rule turns the group-proportional probabilities into the ones of the reverse direction
    group_proportional <- function(X, W) unname(crossprod(W, X / rowSums(X)) / colSums(W))
    prob <- group_proportional(sim$X, sim$W)
    expect_equal(.reverse_probabilities(prob, sim$W), group_proportional(sim$W, sim$X))

    covariate <- matrix(seq(-1, 1, length.out = 30))
    for (weights in c("joint", "average")) {
        for (V in list(NULL, covariate)) {
            fit <- function(initial) {
                run_em(
                    X = sim$X, W = sim$W, V = V, method = "mult", maxiter = 1, symmetric = TRUE,
                    symmetric_weight_method = weights, initial_prob = initial
                )$cond_prob
            }
            expect_equal(fit(prob), fit("group_proportional"), tolerance = 1e-10)
        }
    }
})
