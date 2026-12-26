parametric_sim <- function() {
    simulate_election(
        num_ballots = 40, num_candidates = 3, num_groups = 2, ballot_voters = 60,
        num_covariates = 1, seed = 301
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
    expect_gt(last, 3)
    expect_lt(last, 1000)
    expect_equal(fit$status, 0L)
    expect_equal(fit$message, "Converged")

    # Without convergence the iterates are returned as they are. Once the EM converges, the final M-step moves them.
    change <- function(k) sqrt(sum((global_prob(fit_at(k)) - global_prob(fit_at(k - 1)))^2))
    expect_equal(fit_at(last - 1)$status, 2L)
    expect_gte(change(last - 1), 0.001)
    expect_equal(fit$param_threshold, 0.001)
    expect_equal(fit$parametric_convergence, "global_probability")
})

test_that("the final M-step maximizes the expected log-likelihood of the returned q", {
    sim <- simulate_election(
        num_ballots = 40, num_candidates = 2, num_groups = 2, ballot_voters = 60,
        num_covariates = 1, seed = 302
    )
    fit <- run_em(X = sim$X, W = sim$W, V = sim$V, adjust_prob_cond_method = "")
    expect_equal(fit$status, 0L)

    group <- factor(rep(1:2, each = 40))
    v <- rep(sim$V[, 1], 2)
    regression <- suppressWarnings(stats::glm(
        as.vector(t(fit$cond_prob[, 1, ])) ~ 0 + group + v,
        family = stats::binomial(), weights = as.vector(sim$W),
        control = stats::glm.control(epsilon = 1e-14, maxit = 100)
    ))
    expect_equal(unname(stats::coef(regression)), c(fit$alpha[, 1], fit$beta[1, 1]), tolerance = 1e-6)
})

test_that("a strict param_threshold reaches the fixed point of the EM", {
    sim <- parametric_sim()
    strict <- function(fit = NULL) {
        run_em(
            X = sim$X, W = sim$W, V = sim$V, method = "mvn_pdf", adjust_prob_cond_method = "",
            param_threshold = 1e-10, maxiter = 10000,
            alpha_init = fit$alpha, beta_init = fit$beta
        )
    }
    fit <- strict()
    again <- strict(fit)
    expect_equal(fit$status, 0L)
    # The log-likelihood stops increasing at this precision of the coefficients
    expect_lt(max(abs(c(again$alpha - fit$alpha, again$beta - fit$beta))), 1e-5)
    expect_equal(again$prob, fit$prob, tolerance = 1e-7)
})

test_that("the parametric EM reports why it stopped", {
    sim <- parametric_sim()
    for (symmetric in c("no", "joint", "average")) {
        args <- list(X = sim$X, W = sim$W, V = sim$V)
        if (symmetric != "no") {
            args <- c(args, list(symmetric = TRUE, symmetric_weight_method = symmetric))
        }
        iterations <- do.call(run_em, c(args, list(maxiter = 2)))
        expect_equal(iterations$status, 2L, info = symmetric)
        expect_equal(iterations$message, "Maximum iterations reached", info = symmetric)

        time <- do.call(run_em, c(args, list(maxtime = 0)))
        expect_equal(time$status, 1L, info = symmetric)
        expect_equal(time$message, "Maximum time reached", info = symmetric)
        expect_equal(time$iterations, if (symmetric == "average") 2 else 1, info = symmetric)

        expect_equal(do.call(run_em, args)$status, 0L, info = symmetric)
    }

    # A two-run fit converges only if the reverse run does
    forward <- run_em(X = sim$X, W = sim$W, V = sim$V)
    expect_gt(run_em(X = sim$W, W = sim$X, V = sim$V)$iterations, forward$iterations)
    both <- run_em(
        X = sim$X, W = sim$W, V = sim$V, symmetric = TRUE, symmetric_weight_method = "average",
        maxiter = forward$iterations
    )
    expect_equal(both$status, 2L)
    expect_equal(both$message, "Maximum iterations reached (reverse direction)")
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
