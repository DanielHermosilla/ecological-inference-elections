# Ballot box 1 has 10 votes and 11 voters
dhondt_X <- matrix(c(6, 4, 3, 7, 5, 5, 2, 8), ncol = 2, byrow = TRUE)
dhondt_W <- matrix(c(5, 6, 4, 6, 6, 4, 3, 7), ncol = 2, byrow = TRUE)
dhondt_W_fixed <- fastei:::.dhondt_correction(dhondt_W, dhondt_X)

test_that("the D'Hondt correction matches the votes of each ballot box", {
    expect_equal(rowSums(dhondt_W_fixed), rowSums(dhondt_X))
})

test_that("run_em applies the D'Hondt correction with the exact method", {
    expect_message(
        fit <- run_em(X = dhondt_X, W = dhondt_W, method = "exact"),
        "D'Hondt"
    )
    expect_equal(fit$W, dhondt_W_fixed, ignore_attr = TRUE)
    ref <- run_em(X = dhondt_X, W = dhondt_W_fixed, method = "exact")
    expect_equal(fit$prob, ref$prob)
})

test_that("bootstrap applies the D'Hondt correction with the exact method", {
    expect_message(
        boot <- bootstrap(X = dhondt_X, W = dhondt_W, nboot = 5, method = "exact", seed = 1),
        "D'Hondt"
    )
    ref <- bootstrap(X = dhondt_X, W = dhondt_W_fixed, nboot = 5, method = "exact", seed = 1)
    expect_equal(boot$sd, ref$sd)
    expect_equal(boot$avg_prob, ref$avg_prob)
})

test_that("the D'Hondt message only appears when a correction is applied", {
    expect_no_message(bootstrap(X = dhondt_X, W = dhondt_W, nboot = 2, method = "mult", seed = 1))
    expect_no_message(run_em(X = dhondt_X, W = dhondt_W, method = "mult"))
    expect_no_message(
        bootstrap(X = dhondt_X, W = dhondt_W_fixed, nboot = 2, method = "exact", seed = 1)
    )
    expect_no_message(run_em(X = dhondt_X, W = dhondt_W_fixed, method = "exact"))
})
