# The first E-step uses the starting probabilities, so `maxiter = 1` with `param_threshold` at zero depends on them
simulated <- simulate_election(
    num_ballots = 30, num_candidates = 3, num_groups = 4, ballot_voters = rep(60, 30), num_covariates = 2, seed = 41
)

first_step <- function(...) {
    run_em(X = simulated$X, W = simulated$W, V = simulated$V, method = "mult", maxiter = 1, ...)[c("alpha", "beta")]
}

# Alpha of the probabilities `prob`
log_ratio <- function(prob) unname(log(prob[, -ncol(prob)] / prob[, ncol(prob)]))

group_proportional <- function(X, W) crossprod(W, X / rowSums(X)) / colSums(W)

test_that("the model with covariates starts at the group-proportional probabilities by default", {
    X <- simulated$X
    W <- simulated$W
    alpha <- .initial_alpha("group_proportional", X, W, "test")
    expect_equal(alpha, log_ratio(group_proportional(X, W)))

    expect_identical(first_step(), first_step(initial_prob = "group_proportional"))
    expect_equal(first_step(), first_step(alpha_init = alpha))
    expect_equal(first_step(), first_step(initial_prob = group_proportional(X, W)))
    expect_gt(max(abs(first_step()$alpha - first_step(initial_prob = "uniform")$alpha)), 1e-6)
})

test_that("every option of initial_prob sets the starting alpha", {
    X <- simulated$X
    W <- simulated$W
    expect_identical(first_step(initial_prob = "uniform"), first_step(alpha_init = matrix(0, 4, 2)))

    proportional <- matrix(colSums(X) / sum(X), 4, 3, byrow = TRUE)
    expect_equal(first_step(initial_prob = "proportional"), first_step(alpha_init = log_ratio(proportional)))

    expect_identical(first_step(initial_prob = "random", seed = 5), first_step(initial_prob = "random", seed = 5))
    expect_false(identical(
        first_step(initial_prob = "random", seed = 5), first_step(initial_prob = "random", seed = 6)
    ))

    # `alpha_init` goes first
    alpha <- matrix(0.3, 4, 2)
    expect_identical(first_step(alpha_init = alpha), first_step(alpha_init = alpha, initial_prob = "uniform"))
})

test_that("the starting probabilities are finite with empty categories and groups", {
    X <- cbind(c(5, 5, 0), c(5, 5, 0), 0)
    W <- cbind(c(10, 4, 0), c(0, 6, 0), 0)
    alpha <- .initial_alpha("group_proportional", X, W, "test")
    expect_true(all(is.finite(alpha)))
    expect_equal(alpha[, 1], alpha[, 2])
    expect_equal(alpha[3, ], c(0, 0))
})

test_that("the starting probabilities follow the aggregated groups and the reference candidate", {
    groups <- c(2, 4)
    aggregated <- cbind(rowSums(simulated$W[, 1:2]), rowSums(simulated$W[, 3:4]))
    expect_equal(
        first_step(group_agg = groups),
        first_step(group_agg = groups, alpha_init = log_ratio(group_proportional(simulated$X, aggregated)))
    )

    # The first candidate is the reference
    mask <- matrix(TRUE, 3, 2)
    mask[1, ] <- FALSE
    prob <- group_proportional(simulated$X, simulated$W)
    expect_equal(first_step(beta_mask = mask), first_step(beta_mask = mask, initial_prob = prob))
    expect_equal(
        first_step(beta_mask = mask),
        first_step(beta_mask = mask, alpha_init = unname(log(prob[, 2:3] / prob[, 1])))
    )
})

test_that("both directions of a symmetric fit start at initial_prob", {
    X <- simulated$X
    W <- simulated$W
    fit <- function(weights, ...) {
        run_em(
            X = X, W = W, V = simulated$V, method = "mult", maxiter = 1, symmetric = TRUE,
            symmetric_weight_method = weights, ...
        )
    }
    reverse <- run_em(X = W, W = X, V = simulated$V, method = "mult", maxiter = 1)
    expect_equal(unname(fit("average")$alpha_inv), unname(reverse$alpha))

    alpha <- log_ratio(group_proportional(X, W))
    zero <- fit("joint", alpha_init = alpha, initial_prob = "uniform")
    both <- fit("joint")
    expect_gt(max(abs(both$cond_prob - zero$cond_prob)), 1e-6)

    # A matrix is turned into the probabilities of the groups given the candidates
    prob <- matrix(c(0.2, 0.3, 0.5), 4, 3, byrow = TRUE)
    design <- list(X = X, W = W, original_order = 1:3, Av = 0L, At = 0L)
    shares <- matrix(colSums(W) / sum(W), 3, 4, byrow = TRUE)
    expect_equal(.initial_theta_inv(prob, design, "test"), as.vector(log_ratio(shares)), tolerance = 1e-8)

    boot <- function(weights) {
        bootstrap(
            X = X, W = W, V = simulated$V, nboot = 3, method = "mult", maxiter = 5, seed = 3, symmetric = TRUE,
            symmetric_weight_method = weights
        )
    }
    expect_true(all(is.finite(boot("average")$sd_alpha_inv)))
    expect_true(all(is.finite(boot("joint")$sd_alpha)))
})

test_that("each bootstrap replicate starts at the probabilities of its own sample", {
    settings <- list(method = "mult", maxiter = 2, symmetric = TRUE)
    for (weights in c("joint", "average")) {
        settings$symmetric_weight_method <- weights
        boot <- do.call(bootstrap, c(
            list(X = simulated$X, W = simulated$W, V = simulated$V, nboot = 4, seed = 12), settings
        ))
        # Same draws as the bootstrap
        set.seed(12)
        rows <- matrix(floor(runif(30 * 4) * 30) + 1, 30, 4)
        draws <- apply(rows, 2, function(i) {
            fit <- do.call(run_em, c(
                list(X = simulated$X[i, ], W = simulated$W[i, ], V = simulated$V[i, ]), settings
            ))
            c(fit$alpha, fit$alpha_inv)
        })
        expect_equal(c(boot$sd_alpha, boot$sd_alpha_inv), apply(draws, 1, sd), tolerance = 1e-8)
    }
})

test_that("initial_prob explains its errors with covariates", {
    expect_error(first_step(initial_prob = "mult"), "with covariates, 'initial_prob' must be")
    expect_error(first_step(initial_prob = matrix(0.5, 2, 2)), "dimensions \\(g x c\\)")
    expect_error(first_step(initial_prob = matrix(2, 4, 3)), "add up to one")
    expect_error(first_step(initial_prob = matrix(c(-1, 1, 1), 4, 3, byrow = TRUE)), "add up to one")
})
