parametric_sim <- function() {
    simulate_election(
        num_ballots = 40, num_candidates = 3, num_groups = 2, ballot_voters = 60,
        num_covariates = 1, num_districts = 8, seed = 301
    )
}

global_prob <- function(fit) {
    apply(fit$prob, 2, function(p_c) rowSums(p_c * t(fit$W))) / colSums(fit$W)
}

test_that("the parametric EM stops at param_threshold on the global probabilities", {
    sim <- parametric_sim()
    fit_at <- function(maxiter) {
        run_em(
            X = sim$X, W = sim$W, V = sim$V, method = "mvn_pdf",
            adjust_prob_cond_method = "", maxiter = maxiter
        )
    }
    fit <- fit_at(1000)
    last <- fit$iterations
    change <- function(k) sqrt(sum((global_prob(fit_at(k)) - global_prob(fit_at(k - 1)))^2))

    expect_gt(last, 2)
    expect_lt(last, 1000)
    expect_lt(change(last), 0.001)
    expect_gte(change(last - 1), 0.001)
    expect_equal(fit$param_threshold, 0.001)
    expect_equal(fit$parametric_convergence, "global_probability")
})

test_that("parametric_convergence selects the stopping rule", {
    sim <- parametric_sim()
    fit <- function(...) run_em(X = sim$X, W = sim$W, V = sim$V, method = "mult", ...)

    # The norm over every ballot box is at least that of their average, so it cannot stop earlier
    expect_gte(fit(parametric_convergence = "probability")$iterations, fit()$iterations)
    expect_equal(
        fit(parametric_convergence = "log_likelihood", param_threshold = 0.5)$iterations,
        fit(parametric_convergence = "log_likelihood")$iterations
    )
    expect_lte(fit(param_threshold = 0.1)$iterations, fit()$iterations)

    expect_error(fit(parametric_convergence = "other"), "Invalid 'parametric_convergence'")
    expect_error(fit(parametric_convergence = c("probability", "log_likelihood")), "Invalid 'parametric_convergence'")
})

test_that("the returned q meets the margins and prob belongs to the returned coefficients", {
    sim <- parametric_sim()
    for (method in c("mult", "mvn_pdf")) {
        for (adjustment in c("project_lp", "kl", "lp")) {
            fit <- run_em(
                X = sim$X, W = sim$W, V = sim$V, method = method, adjust_prob_cond_method = adjustment
            )
            label <- paste(method, adjustment)
            expect_equal(
                unname(expected_votes_from_q(sim$W, fit$cond_prob)), unname(sim$X),
                tolerance = 1e-6, info = label
            )

            b <- 5
            eta <- cbind(sweep(fit$alpha, 2, drop(fit$beta %*% sim$V[b, ]), "+"), 0)
            expect_equal(unname(fit$prob[, , b]), unname(exp(eta) / rowSums(exp(eta))), info = label)
        }
    }
})

test_that("adjusting with lp at every iteration changes the parametric fit", {
    sim <- parametric_sim()
    fit <- function(every) {
        run_em(
            X = sim$X, W = sim$W, V = sim$V, method = "mvn_pdf", maxiter = 5,
            adjust_prob_cond_method = "lp", adjust_prob_cond_every = every
        )
    }
    expect_gt(max(abs(fit(TRUE)$alpha - fit(FALSE)$alpha)), 1e-6)
})

test_that("joint EM and bootstrap use the same stopping rule", {
    sim <- parametric_sim()
    joint <- function(...) run_em(X = sim$X, W = sim$W, V = sim$V, method = "mult", symmetric = TRUE, ...)
    expect_lt(joint()$iterations, 1000)
    expect_lte(joint(param_threshold = 0.1)$iterations, joint()$iterations)

    boot <- function(...) {
        bootstrap(X = sim$X, W = sim$W, V = sim$V, method = "mult", nboot = 5, seed = 1, ...)$sd_alpha
    }
    expect_equal(boot(), boot(param_threshold = 0.001, parametric_convergence = "global_probability"))
    expect_false(isTRUE(all.equal(boot(), boot(param_threshold = 0.2))))
})

test_that("logLik is evaluated at the returned coefficients", {
    sim <- parametric_sim()
    X <- sim$X
    W <- sim$W
    G <- ncol(W)
    C <- ncol(X)

    ll_mult <- function(prob) {
        sum(vapply(seq_len(nrow(X)), function(b) {
            dmultinom(X[b, ], prob = drop(W[b, ] %*% prob[, , b]), log = TRUE)
        }, numeric(1)))
    }
    ll_mvn <- function(prob) {
        sum(vapply(seq_len(nrow(X)), function(b) {
            p <- matrix(prob[, -C, b], G)
            sigma <- diag(drop(W[b, ] %*% p), C - 1) - crossprod(p * sqrt(W[b, ]))
            d <- X[b, -C] - drop(W[b, ] %*% p)
            -0.5 * ((C - 1) * log(2 * pi) + log(det(sigma)) + sum(d * solve(sigma, d)))
        }, numeric(1)))
    }

    for (adjustment in c("", "project_lp", "kl", "lp")) {
        fit <- function(method) {
            run_em(X = X, W = W, V = sim$V, method = method, adjust_prob_cond_method = adjustment)
        }
        mult <- fit("mult")
        expect_equal(mult$logLik, ll_mult(mult$prob), tolerance = 1e-8, info = adjustment)
        mvn <- fit("mvn_pdf")
        expect_equal(mvn$logLik, ll_mvn(mvn$prob), tolerance = 1e-8, info = adjustment)
    }
})
