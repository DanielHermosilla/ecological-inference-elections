test_that("parametric bootstrap returns alpha and beta deviations", {
    sim <- simulate_election(
        num_ballots = 6,
        num_candidates = 3,
        num_groups = 2,
        ballot_voters = 40,
        num_covariates = 2,
        num_districts = 2,
        seed = 160
    )

    boot <- bootstrap(
        X = sim$X,
        W = sim$W,
        V = sim$V,
        nboot = 3,
        method = "mvn_pdf",
        alpha_init = sim$real_alpha,
        beta_init = sim$real_beta,
        maxiter = 3,
        maxtime = 2,
        maxnewton = 1
    )

    expect_s3_class(boot, "eim")
    expect_equal(dim(boot$sd_alpha), c(2, 2))
    expect_equal(dim(boot$sd_beta), c(2, 2))
    expect_true(all(boot$sd_alpha >= 0))
    expect_true(all(boot$sd_beta >= 0))
    expect_equal(boot$nboot, 3)
    expect_false(boot$bootstrap_symmetric)
    expect_null(boot$bootstrap_symmetric_weight_method)
})

test_that("parametric bootstrap starts every replicate at alpha_init and beta_init", {
    sim <- simulate_election(
        num_ballots = 12,
        num_candidates = 3,
        num_groups = 4,
        ballot_voters = rep(40, 12),
        num_covariates = 2,
        num_districts = 4,
        seed = 162
    )
    deviations <- function(...) {
        boot <- bootstrap(
            X = sim$X, W = sim$W, V = sim$V,
            nboot = 4, method = "mult", maxiter = 1, seed = 900, ...
        )
        boot[c("sd_alpha", "sd_beta")]
    }

    default <- deviations()
    zeros <- deviations(alpha_init = matrix(0, 4, 2), beta_init = matrix(0, 2, 2))
    only_alpha <- deviations(alpha_init = sim$real_alpha)
    only_beta <- deviations(beta_init = sim$real_beta)

    expect_identical(zeros, default)
    expect_gt(max(abs(only_alpha$sd_alpha - default$sd_alpha)), 1e-6)
    expect_gt(max(abs(only_beta$sd_beta - default$sd_beta)), 1e-6)

    expect_error(deviations(alpha_init = matrix(0, 2, 4)), "'alpha_init' must be a matrix")
    expect_error(deviations(beta_init = matrix(0, 3, 2)), "'beta_init' must be a matrix")
})

test_that("parametric bootstrap runs the joint symmetric EM in each replicate", {
    sim <- simulate_election(
        num_ballots = 8,
        num_candidates = 3,
        num_groups = 2,
        ballot_voters = rep(40, 8),
        num_covariates = 2,
        num_districts = 2,
        seed = 161
    )

    args <- list(
        X = sim$X,
        W = sim$W,
        V = sim$V,
        nboot = 4,
        method = "mult",
        maxiter = 4,
        maxtime = 2,
        maxnewton = 1,
        adjust_prob_cond_method = "",
        seed = 900
    )

    regular <- do.call(bootstrap, args)
    symmetric <- do.call(bootstrap, c(args, list(
        symmetric = TRUE,
        symmetric_weight_method = "joint"
    )))

    expect_true(symmetric$bootstrap_symmetric)
    expect_equal(symmetric$bootstrap_symmetric_weight_method, "joint")
    expect_equal(dim(symmetric$sd_alpha), dim(regular$sd_alpha))
    expect_equal(dim(symmetric$sd_beta), dim(regular$sd_beta))
    expect_null(symmetric$sd_alpha_inv)
    expect_null(symmetric$sd_beta_inv)
    expect_false(isTRUE(all.equal(
        c(symmetric$sd_alpha, symmetric$sd_beta),
        c(regular$sd_alpha, regular$sd_beta),
        tolerance = 1e-12
    )))
})

test_that("non-joint parametric bootstrap returns deviations for both directions", {
    sim <- simulate_election(
        num_ballots = 7,
        num_candidates = 3,
        num_groups = 2,
        ballot_voters = rep(40, 7),
        num_covariates = 2,
        num_districts = 2,
        seed = 163
    )

    for (weight_method in c("average", "delta_ll", "mae_inverse")) {
        boot <- bootstrap(
            X = sim$X,
            W = sim$W,
            V = sim$V,
            nboot = 3,
            method = "mult",
            maxiter = 2,
            maxtime = 2,
            maxnewton = 1,
            adjust_prob_cond_method = "",
            symmetric = TRUE,
            symmetric_weight_method = weight_method,
            seed = 903
        )

        expect_true(boot$bootstrap_symmetric, info = weight_method)
        expect_equal(boot$bootstrap_symmetric_weight_method, weight_method)
        expect_equal(dim(boot$sd_alpha), c(2, 2), info = weight_method)
        expect_equal(dim(boot$sd_beta), c(2, 2), info = weight_method)
        expect_equal(dim(boot$sd_alpha_inv), c(3, 1), info = weight_method)
        expect_equal(dim(boot$sd_beta_inv), c(1, 2), info = weight_method)
        expect_true(all(is.finite(boot$sd_alpha_inv)), info = weight_method)
        expect_true(all(is.finite(boot$sd_beta_inv)), info = weight_method)
    }
})

test_that("parametric bootstrap supports the mvn_pdf and mvn_cdf E-steps", {
    sim <- simulate_election(
        num_ballots = 6,
        num_candidates = 3,
        num_groups = 2,
        ballot_voters = 40,
        num_covariates = 2,
        num_districts = 2,
        seed = 160
    )

    for (em_method in c("mvn_pdf", "mvn_cdf")) {
        boot <- bootstrap(
            X = sim$X,
            W = sim$W,
            V = sim$V,
            nboot = 3,
            method = em_method,
            alpha_init = sim$real_alpha,
            beta_init = sim$real_beta,
            maxiter = 3,
            maxtime = 2,
            maxnewton = 1
        )

        expect_s3_class(boot, "eim")
        expect_equal(dim(boot$sd_alpha), c(2, 2), info = em_method)
        expect_equal(dim(boot$sd_beta), c(2, 2), info = em_method)
        expect_true(all(is.finite(boot$sd_alpha)), info = em_method)
        expect_true(all(is.finite(boot$sd_beta)), info = em_method)
    }
})

test_that("non-joint parametric bootstrap with mvn E-steps returns deviations for both directions", {
    sim <- simulate_election(
        num_ballots = 7,
        num_candidates = 3,
        num_groups = 2,
        ballot_voters = rep(40, 7),
        num_covariates = 2,
        num_districts = 2,
        seed = 163
    )

    for (em_method in c("mvn_pdf", "mvn_cdf")) {
        for (weight_method in c("average", "delta_ll", "mae_inverse")) {
            boot <- bootstrap(
                X = sim$X,
                W = sim$W,
                V = sim$V,
                nboot = 3,
                method = em_method,
                maxiter = 2,
                maxtime = 2,
                maxnewton = 1,
                adjust_prob_cond_method = "",
                symmetric = TRUE,
                symmetric_weight_method = weight_method,
                seed = 903
            )

            info <- paste(em_method, weight_method)
            expect_true(boot$bootstrap_symmetric, info = info)
            expect_equal(boot$bootstrap_symmetric_weight_method, weight_method, info = info)
            expect_equal(dim(boot$sd_alpha), c(2, 2), info = info)
            expect_equal(dim(boot$sd_beta), c(2, 2), info = info)
            expect_equal(dim(boot$sd_alpha_inv), c(3, 1), info = info)
            expect_equal(dim(boot$sd_beta_inv), c(1, 2), info = info)
            expect_true(all(is.finite(boot$sd_alpha_inv)), info = info)
            expect_true(all(is.finite(boot$sd_beta_inv)), info = info)
        }
    }
})

test_that("parametric symmetric bootstrap supports the exact E-step", {
    sim <- simulate_election(
        num_ballots = 4,
        num_candidates = 2,
        num_groups = 2,
        ballot_voters = rep(8, 4),
        num_covariates = 1,
        num_districts = 2,
        seed = 162
    )

    boot <- bootstrap(
        X = sim$X,
        W = sim$W,
        V = sim$V,
        nboot = 2,
        method = "exact",
        maxiter = 1,
        maxtime = 5,
        maxnewton = 1,
        adjust_prob_cond_method = "",
        symmetric = TRUE,
        symmetric_weight_method = "joint",
        seed = 902
    )

    expect_true(boot$bootstrap_symmetric)
    expect_equal(boot$bootstrap_symmetric_weight_method, "joint")
    expect_true(all(is.finite(boot$sd_alpha)))
    expect_true(all(is.finite(boot$sd_beta)))
})
