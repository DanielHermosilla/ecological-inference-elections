# Standard errors from Oakes' identity and the delta method.

simulate_V <- function(seed, B = 80L, G = 2L, C = 3L, I_b = 120L) {
    simulate_election(
        num_ballots = B, num_candidates = C, num_groups = G, ballot_voters = I_b,
        num_covariates = 1, num_districts = 12, seed = seed
    )
}

# Exact incomplete log-likelihood for G = C = 2, by convolution of two binomials
ll_exact_2x2 <- function(theta, X, W, V) {
    sum(vapply(seq_len(nrow(X)), function(b) {
        p <- plogis(theta[1:2] + theta[3] * V[b, 1])
        k <- 0:W[b, 1]
        log(sum(dbinom(k, W[b, 1], p[1]) * dbinom(X[b, 1] - k, W[b, 2], p[2])))
    }, numeric(1)))
}

numeric_hessian <- function(f, x, h = 1e-3) {
    n <- length(x)
    H <- matrix(0, n, n)
    for (i in seq_len(n)) {
        for (j in seq_len(i)) {
            e_i <- e_j <- numeric(n)
            e_i[i] <- h
            e_j[j] <- h
            H[i, j] <- H[j, i] <- (f(x + e_i + e_j) - f(x + e_i - e_j) - f(x - e_i + e_j) + f(x - e_i - e_j)) / (4 * h^2)
        }
    }
    H
}

test_that("with an exact E-step A is the observed information", {
    set.seed(11)
    B <- 20L
    I_b <- 15L
    v <- as.numeric(scale(rnorm(B)))
    W <- cbind(rbinom(B, I_b, 0.45), 0L)
    W[, 2] <- I_b - W[, 1]
    X1 <- rbinom(B, W[, 1], plogis(0.4 + 0.5 * v)) + rbinom(B, W[, 2], plogis(-0.5 + 0.5 * v))
    X <- cbind(X1, I_b - X1)
    V <- matrix(v, B, 1L)

    fit <- suppressWarnings(run_em(
        X = X, W = W, V = V, method = "exact", maxiter = 5000, param_threshold = 1e-9,
        adjust_prob_cond_method = ""
    ))
    se <- standard_errors(fit)
    observed <- -numeric_hessian(function(theta) ll_exact_2x2(theta, X, W, V), se$theta)

    expect_lt(max(abs(unname(se$A) - observed)) / max(abs(observed)), 1e-5)
    expect_lt(se$diagnostics$asymmetry, 1e-8)
    expect_lt(se$diagnostics$score_norm, 0.1)
    expect_equal(unname(se$vcov), solve(unname(se$A)), tolerance = 1e-10)
})

test_that("the sandwich uses A^-T and the model estimator A^-1", {
    fit <- run_em(simulate_V(21), method = "mult", param_threshold = 1e-6)
    model <- standard_errors(fit, "model")
    sandwich <- standard_errors(fit, "sandwich")

    input <- fastei:::.se_inputs(fit, "test")
    terms <- fastei:::OakesTermsParametric(
        input$X, input$W, input$V, input$T, input$theta, unname(model$h), input$method,
        input$monte_method, input$monte_error, input$monte_iter, input$adjust
    )
    A_inv <- solve(unname(model$A))
    expect_gt(model$diagnostics$asymmetry, 1e-6)
    expect_equal(unname(sandwich$vcov), A_inv %*% crossprod(terms$U_b) %*% t(A_inv), tolerance = 1e-10)
    expect_equal(unname(model$vcov), A_inv, tolerance = 1e-10)
})

test_that("the unit scores add up to U, which is zero at a converged fit", {
    fit <- run_em(simulate_V(29, B = 30L), method = "mult", param_threshold = 1e-8, adjust_prob_cond_method = "")
    input <- fastei:::.se_inputs(fit, "test")
    terms <- fastei:::OakesTermsParametric(
        input$X, input$W, input$V, input$T, input$theta, rep(1e-4, length(input$theta)), input$method,
        input$monte_method, input$monte_error, input$monte_iter, input$adjust
    )
    e_step <- fastei:::.e_step_at(input, input$theta)
    expect_equal(e_step$q, unname(fit$cond_prob), tolerance = 1e-10)

    # U_b,c = sum_g w_bg (q_bgc - p_bgc) m_bg, here with m_bg = (e_g, v_b)
    residual <- sweep(e_step$q - e_step$p, c(1, 3), t(input$W), "*")
    U <- unlist(lapply(seq_len(input$C - 1L), function(c) {
        r <- residual[, c, ]
        c(rowSums(r), sum(r %*% input$V))
    }))
    expect_equal(as.vector(colSums(terms$U_b)), U, tolerance = 1e-8)
    # The fit converged with a strict threshold, so its theta is a root of U
    expect_lt(max(abs(U)) / sum(input$W), 1e-6)
})

test_that("delta-method derivatives match finite differences of p and pbar", {
    fit <- suppressWarnings(run_em(
        simulate_V(22, B = 30L, G = 2L, C = 3L), method = "mult", adjust_prob_cond_method = ""
    ))
    input <- fastei:::.se_inputs(fit, "test")
    theta <- input$theta
    d <- length(theta)
    w_total <- colSums(input$W)
    h <- 1e-6

    p_at <- function(th) fastei:::.e_step_at(input, th)$p
    p_bar <- function(p) {
        vapply(seq_len(input$C), function(c) {
            vapply(seq_len(input$G), function(g) sum(input$W[, g] * p[g, c, ]) / w_total[g], numeric(1))
        }, numeric(input$G))
    }

    for (j in seq_len(d)) {
        step <- numeric(d)
        step[j] <- h
        plus <- p_at(theta + step)
        minus <- p_at(theta - step)
        derivative <- (plus - minus) / (2 * h)
        derivative_bar <- (p_bar(plus) - p_bar(minus)) / (2 * h)

        # With Var = e_j e_j', the variance of a functional is its squared derivative in coordinate j
        vcov_j <- matrix(0, d, d)
        vcov_j[j, j] <- 1
        delta <- fastei:::DeltaMethodParametric(input$W, input$V, input$T, theta, input$C, vcov_j)

        expect_equal(as.vector(delta$var_p), as.vector(derivative^2), tolerance = 1e-5, info = paste("p, j =", j))
        expect_equal(as.vector(delta$var_p_bar), as.vector(derivative_bar^2), tolerance = 1e-5, info = paste("pbar, j =", j))
        expect_equal(delta$grad_p_bar[, j], as.vector(derivative_bar), tolerance = 1e-5, info = paste("grad, j =", j))
    }
})

test_that("standard errors do not depend on h without an active adjustment", {
    fit <- run_em(simulate_V(23), method = "mult", adjust_prob_cond_method = "", param_threshold = 1e-6)
    se <- sapply(c(1e-3, 1e-4, 1e-5), function(h) sqrt(diag(standard_errors(fit, h = h)$vcov)))
    expect_lt(max(apply(se, 1, function(x) (max(x) - min(x)) / min(x))), 0.01)
})

test_that("local standard errors follow the Jacobian of the adjusted q", {
    fit <- run_em(simulate_V(24, B = 20L, I_b = 60L), method = "mult")
    se <- suppressWarnings(standard_errors(fit, local = TRUE))
    input <- fastei:::.se_inputs(fit, "test")
    theta <- input$theta
    d <- length(theta)
    h_j <- 1e-4 * pmax(1, abs(theta))

    jacobian <- sapply(seq_len(d), function(j) {
        step <- numeric(d)
        step[j] <- h_j[j]
        as.vector(fastei:::.e_step_at(input, theta + step)$q - fastei:::.e_step_at(input, theta - step)$q) / (2 * h_j[j])
    })
    expected <- rowSums((jacobian %*% unname(se$vcov)) * jacobian)

    expect_equal(as.vector(se$q)^2, expected, tolerance = 1e-8)
    expect_equal(dim(se$z), dim(se$q))
    expect_equal(se$z[1, 2, 5], se$q[1, 2, 5] * input$W[5, 1])
})

test_that("standard errors cover T, with NA for the coefficients that are not estimated", {
    sim <- simulate_V(30, B = 60L, G = 2L, C = 2L, I_b = 80L)
    T <- array(rnorm(60 * 2), c(60, 2, 1))
    T[, 2, 1] <- 1
    fit <- suppressWarnings(run_em(X = sim$X, W = sim$W, T = T, method = "mult", param_threshold = 1e-8))
    se <- standard_errors(fit)
    expect_null(se$beta)
    expect_equal(dim(se$gamma), c(2L, 1L, 1L))
    expect_true(is.finite(se$gamma[1, 1, 1]))
    expect_true(is.na(se$gamma[2, 1, 1]))
    expect_equal(nrow(se$vcov), 3L)
    expect_equal(rownames(se$vcov)[3], "gamma[g1,c1,t1]")
})

test_that("standard_errors rejects the fits it does not cover", {
    sim <- simulate_V(25, B = 30L, I_b = 40L)
    nonparametric <- simulate_election(num_ballots = 30, num_candidates = 2, num_groups = 2, seed = 25)
    expect_error(standard_errors(run_em(nonparametric)), "parametric")
    expect_error(standard_errors(run_em(sim, symmetric = TRUE, maxiter = 5)), "symmetric")
    expect_error(standard_errors(sim), "parametric")
})

test_that("a singular A is reported with its condition number", {
    sim <- simulate_V(26, B = 40L, I_b = 40L)
    fit <- suppressWarnings(run_em(X = sim$X, W = sim$W, V = cbind(sim$V, sim$V), maxiter = 20))
    expect_warning(se <- standard_errors(fit), "condition number")
    expect_true(all(is.na(se$alpha)))
})

test_that("vcov has the coordinates of theta", {
    fit <- run_em(simulate_V(27), method = "mult", param_threshold = 1e-6)
    V_hat <- vcov(fit)
    expect_equal(dim(V_hat), c(6L, 6L))
    expect_equal(rownames(V_hat)[c(1, 3, 4)], c("alpha[g1,c1]", "beta[c1,v1]", "alpha[g1,c2]"))
    expect_equal(unname(sqrt(diag(V_hat))[1]), unname(standard_errors(fit)$alpha[1, 1]))
    expect_output(print(standard_errors(fit)), "model estimator")
})

test_that("group_agg and mvn_cdf are handled", {
    sim <- simulate_election(
        num_ballots = 40, num_candidates = 2, num_groups = 3, ballot_voters = 60,
        num_covariates = 1, num_districts = 8, seed = 28
    )
    fit <- suppressWarnings(run_em(sim, group_agg = c(1, 3), method = "mvn_cdf", mvncdf_samples = 500, maxiter = 30))
    se <- suppressWarnings(standard_errors(fit))
    expect_equal(dim(se$alpha), c(2L, 1L))
    expect_true(all(is.finite(se$alpha)))
    expect_equal(dim(se$p), c(2L, 2L, 40L))
})
