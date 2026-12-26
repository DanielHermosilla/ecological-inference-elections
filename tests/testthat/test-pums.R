test_that("the margins and the cross counts agree for every pair of families", {
    persons <- pums_2024$persons
    for (i in c(1, 12, 20, 24, 38)) {
        group <- pums_variables$variable[i]
        others <- pums_variables$variable[pums_variables$family != pums_variables$family[i]]
        for (outcome in others) {
            cross <- .pums_cross(group, outcome, .pums_crosses, pums_2024, pums_variables)
            expect_true(all(cross >= 0L))
            expect_equal(unname(rowSums(cross)), persons)
            for (g in dimnames(cross)[[2]]) {
                margin <- .pums_margin(paste0(group, "_", g), pums_2024, pums_variables)
                expect_equal(unname(rowSums(cross[, g, ])), margin)
            }
        }
    }
})

test_that("get_eim_pums returns an instance with its true cross counts", {
    pums <- get_eim_pums("education", "health_insurance", list("age", sex = "female"))
    expect_s3_class(pums, "eim")
    expect_equal(dim(pums$X), c(2462, 4))
    expect_equal(dim(pums$W), c(2462, 5))
    expect_equal(colnames(pums$V), c("age", "sex_female"))
    expect_equal(unname(t(apply(pums$outcome, c(1, 3), sum))), unname(pums$W))
    expect_equal(unname(t(apply(pums$outcome, c(2, 3), sum))), unname(pums$X))
    expect_equal(sum(pums$X), 12371774)

    # The outcome and the groups can be exchanged
    reverse <- get_eim_pums("health_insurance", "education")
    expect_equal(aperm(reverse$outcome, c(2, 1, 3)), pums$outcome)
    expect_null(reverse$V)
})

test_that("the national totals are the ones of the 5-year file", {
    # Shares of Table H2 of the paper, in percentage
    race <- colSums(get_eim_pums("race", "sex")$W)
    expect_equal(unname(round(100 * race / sum(race), 1)), c(69.3, 8.2, 6.3, 16.3))
    income <- colSums(get_eim_pums("sex", "wage_income")$X)
    expect_equal(unname(round(100 * income / sum(income), 1)), c(40.0, 10.2, 24.9, 24.9))
})

test_that("the covariates are shares and means of the PUMA", {
    pums <- get_eim_pums(
        "sex", "race",
        list("wage_income", "tenure", employment = "unemployed", education = c("less_than_high_school", "high_school"))
    )
    expect_equal(colnames(pums$V), c(
        "log_wage_income", "tenure_owned_free", "tenure_rented", "employment_unemployed",
        "education_less_than_high_school_or_high_school"
    ))
    expect_equal(unname(pums$V[, 1]), log(pums_2024$wage_income_total / pums_2024$persons))
    expect_equal(
        unname(pums$V[, 5]),
        (pums_2024$education_less_than_high_school + pums_2024$education_high_school) / pums_2024$persons
    )
    scaled <- get_eim_pums("sex", "race", c("age", building = "house"), standardize = TRUE)$V
    expect_equal(unname(colMeans(scaled)), c(0, 0))
    expect_equal(unname(apply(scaled, 2, sd)), c(1, 1))
})

test_that("the states select their PUMAs", {
    pums <- get_eim_pums("sex", "snap", "age", state = c("DE", "RI"))
    expected <- pums_2024$state %in% c("DE", "RI")
    expect_equal(rownames(pums$X), pums_2024$puma[expected])
    expect_equal(unname(pums$V[, 1]), (pums_2024$age_total / pums_2024$persons)[expected])
    expect_equal(dim(pums$outcome)[3], sum(expected))
})

test_that("a fit of the paper is reproduced", {
    # Error (EI_z) of an instance of the paper with three covariates and without them
    pums <- get_eim_pums(
        "english_ability", "household_income",
        list(sex = "female", heating_fuel = "utility_gas", "wage_income"),
        standardize = TRUE
    )
    error <- function(...) {
        fit <- run_em(pums,
            method = "mvn_pdf", maxiter = 1000, maxnewton = 1, parametric_convergence = "global_probability",
            param_threshold = 0.001, ...
        )
        estimated <- fit$cond_prob * aperm(array(fit$W, c(dim(fit$W), ncol(fit$X))), c(2, 3, 1))
        100 * sum(abs(estimated - pums$outcome)) / (2 * sum(pums$W))
    }
    expect_equal(error(), 3.6765804, tolerance = 1e-6)
    expect_equal(error(beta_mask = matrix(FALSE, ncol(pums$X), 3)), 5.5280097, tolerance = 1e-6)
})

test_that("get_eim_pums explains its errors", {
    expect_error(get_eim_pums("sexo", "race"), "unknown variable 'sexo'")
    expect_error(get_eim_pums(c("sex", "age"), "race"), "must be the name of a variable")
    expect_error(get_eim_pums("citizenship", "birth_region"), "same family \\(origin\\)")
    expect_error(get_eim_pums("sex", "race", state = "California"), "unknown state")
    expect_error(get_eim_pums("sex", "race", list(education = "phd")), "has no category 'phd'")
    expect_error(get_eim_pums("sex", "race", list(age = "17_to_35")), "is continuous")
    expect_error(get_eim_pums("sex", "race", list(c("age", "snap"))), "each covariate must be")
    expect_error(get_eim_pums("sex", "race", c("age", "age")), "repeated covariate: age")
})
