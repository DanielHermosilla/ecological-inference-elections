# Impact of a covariate on the vote probabilities, by group and candidate. The steps cited below are those of the
# help page of covariate_impact(). The generic covariate is s_bga, with coefficient nu_gca (nu_gCa = 0).

#' Fitted forward model: coefficients, design and the coordinates of theta that were estimated.
#' @noRd
.impact_inputs <- function(object) {
    if (!inherits(object, "eim")) {
        stop("covariate_impact: The object must be initialized with the eim() function.")
    }
    if (!.is_parametric(object) || is.null(object$alpha)) {
        stop("covariate_impact: it needs a parametric fit, computed with run_em() using 'V' or 'T'.")
    }
    .check_fitted_masks(object, "covariate_impact")
    design <- .parametric_design(object, "covariate_impact")
    G <- ncol(design$W)
    C <- ncol(object$X)
    gamma <- if (is.null(object[["gamma"]])) array(0, c(G, C - 1L, 0L)) else object[["gamma"]]
    if (design$Av + design$At == 0L) {
        stop("covariate_impact: the fit has no covariates.")
    }
    theta <- .pack_theta(object$alpha, object[["beta"]], gamma)
    theta[!design$free] <- 0

    # As in the design, the reference candidate goes last. `original_order` undoes it in the output.
    list(
        W = as.matrix(design$W),
        V = as.matrix(design$V),
        T = design$T,
        raw_T = if (is.null(object$W_agg)) object[["T"]] else object[["T_agg"]],
        constant = design$constant,
        parts = .unpack_theta(theta, G, C, design$Av, design$At),
        theta = theta,
        free = design$free,
        G = G, C = C, Av = design$Av, At = design$At,
        dim_phi = G + design$Av + G * design$At,
        groups = .dim_labels(colnames(design$W), G, "g"),
        candidates = design$candidates,
        original_order = design$original_order,
        covered = is.null(object$prob_inv) && is.null(object$symmetric_weight_method)
    )
}

#' Names, source and index of every covariate of the fit.
#' @noRd
.impact_covariates <- function(input) {
    v_names <- .dim_labels(colnames(input$V), input$Av, "v")
    t_names <- .dim_labels(dimnames(input$raw_T)[[3]], input$At, "t")
    data.frame(
        name = make.unique(c(v_names, t_names)),
        source = c(rep("V", input$Av), rep("T", input$At)),
        index = c(seq_len(input$Av), seq_len(input$At)),
        stringsAsFactors = FALSE
    )
}

#' Case of a covariate. Slices of T that take one value per unit, across its groups with voters, are unit-level.
#' @noRd
.impact_case <- function(source, index, input) {
    if (source == "V") {
        return(1L)
    }
    slice <- matrix(input$raw_T[, , index], nrow(input$W), input$G)
    slice[input$W <= 0] <- NA
    spread <- apply(slice, 1L, function(values) {
        if (all(is.na(values))) 0 else diff(range(values, na.rm = TRUE))
    })
    if (all(spread <= 1e-12 * pmax(1, apply(abs(slice), 1L, max, na.rm = TRUE)))) 3L else 2L
}

#' The covariate as a B x G matrix s_bga, in the scale of the fit.
#' @noRd
.impact_s <- function(source, index, input) {
    B <- nrow(input$W)
    if (source == "V") {
        return(matrix(input$V[, index], B, input$G))
    }
    matrix(input$raw_T[, , index], B, input$G)
}

#' Step 2: the initial and final value of every pair (b, g).
#'
#' A 0/1 covariate is switched from 0 to 1 for every pair. Otherwise the final value adds delta_a, by default one
#' standard deviation over the pairs with w_bg > 0. It is common to the groups because a standard deviation per group
#' would mix the effect with the scale of the covariate in each group.
#' @noRd
.impact_contrast <- function(s, W, name, delta) {
    observed <- s[W > 0]
    if (all(observed %in% c(0, 1)) && length(unique(observed)) == 2L) {
        if (!is.null(delta)) {
            warning("covariate_impact: covariate '", name, "' takes only the values 0 and 1, so 'delta' is ignored.",
                call. = FALSE
            )
        }
        return(list(type = "binary", delta = 1, s0 = matrix(0, nrow(s), ncol(s)), s1 = matrix(1, nrow(s), ncol(s))))
    }
    delta_a <- if (is.null(delta)) stats::sd(observed) else delta
    s1 <- s + delta_a
    if (all(observed >= 0 & observed <= 1)) {
        outside <- mean(s1[W > 0] < 0 | s1[W > 0] > 1)
        if (outside > 0) {
            warning(sprintf(
                "covariate_impact: covariate '%s' lies in [0, 1], but adding delta = %.3g leaves %.1f%% of the pairs (b, g) outside it. They are not truncated.",
                name, delta_a, 100 * outside
            ), call. = FALSE)
        }
    }
    list(type = "shift", delta = delta_a, s0 = s, s1 = s1)
}

#' Coefficients nu_gca as a G x C matrix, with zeros for the reference candidate and the columns not estimated.
#' @noRd
.impact_nu <- function(parts, source, index) {
    G <- nrow(parts$alpha)
    C <- ncol(parts$alpha) + 1L
    if (source == "V") {
        return(matrix(c(parts$beta[, index], 0), G, C, byrow = TRUE))
    }
    cbind(matrix(parts$gamma[, , index], G, C - 1L), 0)
}

#' Linear predictors eta_bgc for c < C, as a B x G x (C-1) array (eq. logit).
#' @noRd
.impact_eta <- function(parts, V, T) {
    B <- nrow(V)
    G <- nrow(parts$alpha)
    Cm1 <- ncol(parts$alpha)
    At <- dim(parts$gamma)[3]
    eta <- array(0, c(B, G, Cm1))
    for (c in seq_len(Cm1)) {
        eta_c <- matrix(parts$alpha[, c], B, G, byrow = TRUE)
        if (ncol(V) > 0L) {
            eta_c <- eta_c + drop(V %*% parts$beta[c, ])
        }
        for (a in seq_len(At)) {
            eta_c <- eta_c + sweep(matrix(T[, , a], B, G), 2L, parts$gamma[, c, a], "*")
        }
        eta[, , c] <- eta_c
    }
    eta
}

#' Softmax of eta with the reference candidate appended, as a B x G x C array.
#' @noRd
.impact_softmax <- function(eta) {
    dims <- dim(eta)
    full <- array(0, c(dims[1:2], dims[3] + 1L))
    full[, , seq_len(dims[3])] <- eta
    shifted <- exp(sweep(full, c(1L, 2L), apply(full, c(1L, 2L), max), "-"))
    sweep(shifted, c(1L, 2L), apply(shifted, c(1L, 2L), sum), "/")
}

#' Probabilities after moving the covariate from s to s_new: adds nu_gka (s_new - s) to each eta_bgk (step 2).
#' @noRd
.impact_p_at <- function(eta, nu, s, s_new) {
    change <- s_new - s
    for (c in seq_len(dim(eta)[3])) {
        eta[, , c] <- eta[, , c] + sweep(change, 2L, nu[, c], "*")
    }
    .impact_softmax(eta)
}

#' Step 1: dp_bgc / ds_bga = p_bgc (nu_gca - sum_k p_bgk nu_gka), as a B x G x C array.
#' @noRd
.impact_local_effect <- function(p, nu) {
    C <- dim(p)[3]
    mean_nu <- matrix(0, dim(p)[1], dim(p)[2])
    for (k in seq_len(C)) {
        mean_nu <- mean_nu + sweep(matrix(p[, , k], dim(p)[1], dim(p)[2]), 2L, nu[, k], "*")
    }
    effect <- p
    for (c in seq_len(C)) {
        effect[, , c] <- p[, , c] * sweep(-mean_nu, 2L, nu[, c], "+")
    }
    effect
}

#' Weighted mean over units of each entry of a B x G x C array, as a G x C matrix; NA for groups without voters.
#' @noRd
.impact_group_mean <- function(array_bgc, W) {
    dims <- dim(array_bgc)
    w_plus <- colSums(W)
    result <- matrix(NA_real_, dims[2], dims[3])
    for (c in seq_len(dims[3])) {
        result[, c] <- colSums(matrix(array_bgc[, , c], dims[1], dims[2]) * W) / w_plus
    }
    result[w_plus <= 0, ] <- NA_real_
    result
}

#' Steps 3 and 4 at given coefficients, for one covariate described by `spec`.
#'
#' `spec` has source, index, s, s0 and s1. Everything depends on theta only through `parts`, so this function is also
#' what the numerical tests differentiate.
#' @noRd
.impact_effects <- function(parts, W, V, T, spec) {
    eta <- .impact_eta(parts, V, T)
    nu <- .impact_nu(parts, spec$source, spec$index)
    p <- .impact_softmax(eta)
    p0 <- .impact_p_at(eta, nu, spec$s, spec$s0)
    p1 <- .impact_p_at(eta, nu, spec$s, spec$s1)

    w_plus <- colSums(W)
    s_bar <- colSums(spec$s * W) / ifelse(w_plus > 0, w_plus, 1)
    p_star <- .impact_p_at(eta, nu, spec$s, matrix(s_bar, nrow(W), ncol(W), byrow = TRUE))
    importance <- 50 * sum(sweep(abs(p - p_star), c(1L, 2L), W, "*")) / sum(W)

    list(
        impact = .impact_group_mean(p1 - p0, W),
        p = p, p0 = p0, p1 = p1, nu = nu,
        importance = importance
    )
}

#' Weights of Step 4: Delta_ca = sum_g w_+g Delta_gca / N.
#' @noRd
.impact_by_candidate <- function(impact, W) {
    w_plus <- colSums(W)
    drop(crossprod(w_plus[w_plus > 0], impact[w_plus > 0, , drop = FALSE])) / sum(w_plus)
}

#' Step 5: gradient of Delta_gca with respect to theta, as a (G C) x d matrix with cell g + G (c - 1).
#'
#' dDelta_gca / dphi_k = (1 / w_+g) sum_b w_bg (p1_bgc (1{c=k} - p1_bgk) m1_bg - p0_bgc (1{c=k} - p0_bgk) m0_bg), where
#' m0_bg and m1_bg are m_bg with the covariate replaced by s0 and s1.
#' @noRd
.impact_gradient <- function(effects, W, V, T, spec) {
    B <- nrow(W)
    G <- ncol(W)
    C <- dim(effects$p)[3]
    Av <- ncol(V)
    At <- if (is.null(T)) 0L else dim(T)[3]
    dim_phi <- G + Av + G * At
    w_plus <- colSums(W)
    grad <- matrix(0, G * C, dim_phi * (C - 1L))

    for (g in seq_len(G)) {
        if (w_plus[g] <= 0) next
        M <- matrix(0, B, dim_phi)
        M[, g] <- 1
        if (Av > 0L) {
            M[, G + seq_len(Av)] <- V
        }
        if (At > 0L) {
            M[, G + Av + (g - 1L) * At + seq_len(At)] <- matrix(T[, g, ], B, At)
        }
        position <- if (spec$source == "V") G + spec$index else G + Av + (g - 1L) * At + spec$index
        M0 <- M1 <- M
        M0[, position] <- spec$s0[, g]
        M1[, position] <- spec$s1[, g]

        p0 <- matrix(effects$p0[, g, ], B, C)
        p1 <- matrix(effects$p1[, g, ], B, C)
        for (c in seq_len(C)) {
            for (k in seq_len(C - 1L)) {
                indicator <- as.numeric(c == k)
                a1 <- W[, g] * p1[, c] * (indicator - p1[, k])
                a0 <- W[, g] * p0[, c] * (indicator - p0[, k])
                block <- (k - 1L) * dim_phi + seq_len(dim_phi)
                grad[g + G * (c - 1L), block] <- (crossprod(a1, M1) - crossprod(a0, M0)) / w_plus[g]
            }
        }
    }
    grad
}

#' Var(theta_hat) on all d coordinates, zero on those not estimated. NULL when no variance is available.
#' @noRd
.impact_vcov <- function(object, input, vcov, estimator) {
    d <- length(input$theta)
    n_free <- sum(input$free)
    if (!is.null(vcov)) {
        if (!is.matrix(vcov) || !is.numeric(vcov) || !(nrow(vcov) %in% c(n_free, d)) || nrow(vcov) != ncol(vcov)) {
            stop("covariate_impact: 'vcov' must be a square numeric matrix with one row per estimated coefficient.")
        }
        if (nrow(vcov) == d) {
            return(unname(vcov))
        }
        full <- matrix(0, d, d)
        full[input$free, input$free] <- unname(vcov)
        return(full)
    }
    if (!input$covered) {
        warning(
            "covariate_impact: standard_errors() does not cover symmetric fits. ",
            "Only point estimates of the forward direction are returned; pass 'vcov' to get the rest.",
            call. = FALSE
        )
        return(NULL)
    }
    variance <- standard_errors(object, estimator)$vcov
    if (any(is.na(variance))) {
        return(NULL)
    }
    full <- matrix(0, d, d)
    full[input$free, input$free] <- unname(variance)
    full
}

#' Step 6: Wald statistic of R theta = 0, NA (with a warning) when R Var R' is numerically singular.
#' @noRd
.impact_wald <- function(R, theta, variance, label) {
    if (nrow(R) == 0L || is.null(variance)) {
        return(list(statistic = NA_real_, df = nrow(R), p_value = NA_real_))
    }
    .wald_statistic(R, theta, variance, numeric(nrow(R)), "covariate_impact", sprintf(" for the test '%s'", label))
}

#' Restriction matrices of Step 6 for one covariate: `matters` (all its coefficients are zero) and `differs` (they are
#' equal across groups). A coefficient that was not estimated gives no restriction by itself. If a mask fixes the effect on
#' a candidate at zero in some group, the effects are equal across groups only when the estimated ones are zero as well.
#' @noRd
.impact_restrictions <- function(input, source, index) {
    d <- length(input$theta)
    Cm1 <- input$C - 1L
    restriction <- function(positions, signs) {
        row <- numeric(d)
        row[positions] <- signs
        row
    }
    to_matrix <- function(rows) {
        if (length(rows) == 0L) matrix(0, 0L, d) else do.call(rbind, rows)
    }
    if (source == "V") {
        positions <- (seq_len(Cm1) - 1L) * input$dim_phi + input$G + index
        positions <- positions[input$free[positions]]
        return(list(matters = to_matrix(lapply(positions, restriction, signs = 1)), differs = NULL))
    }

    gamma_position <- function(g, c) {
        (c - 1L) * input$dim_phi + input$G + input$Av + (g - 1L) * input$At + index
    }
    varies <- which(!input$constant[, index])
    matters <- list()
    differs <- list()
    for (c in seq_len(Cm1)) {
        estimated <- varies[input$free[gamma_position(varies, c)]]
        if (length(estimated) > 0L && length(estimated) < length(varies)) {
            differs[[length(differs) + 1L]] <- restriction(gamma_position(estimated[1L], c), 1)
        }
        for (g in estimated) {
            matters[[length(matters) + 1L]] <- restriction(gamma_position(g, c), 1)
        }
        for (g in estimated[-1L]) {
            differs[[length(differs) + 1L]] <- restriction(
                c(gamma_position(g, c), gamma_position(estimated[1L], c)), c(1, -1)
            )
        }
    }
    list(matters = to_matrix(matters), differs = to_matrix(differs))
}

#' Impact of a covariate on the vote probabilities
#'
#' Measures how much the voting probability \eqn{p_{bgc}} changes when a covariate moves, for every group and candidate,
#' with standard errors from the delta method and Wald tests on its coefficients.
#'
#' @details
#' The covariate is called \eqn{s_{bga}}, since \eqn{x_{bc}} are the votes, and its coefficient \eqn{\nu_{gca}}, with
#' \eqn{\nu_{gCa} = 0}. A covariate falls in one of three cases, which the output reports:
#'
#' | Case | Enters through | \eqn{s_{bga}} | \eqn{\nu_{gca}} |
#' |---|---|---|---|
#' | 1 | `V` | \eqn{v_{ba}} | \eqn{\beta_{ca}} |
#' | 2 | `T`, varying across groups | \eqn{t_{bga}} | \eqn{\gamma_{gca}} |
#' | 3 | `V_by_group`, or `T` with \eqn{t_{bga} = v_{ba}} for every \eqn{g} | \eqn{v_{ba}} | \eqn{\gamma_{gca}} |
#'
#' The function uses \eqn{\hat\theta} in the forward direction and \eqn{p_{bgc}}, never \eqn{q_{bgc}}. Since
#' \eqn{\sum_g w_{bg} q_{bgc} = x_{bc}}, \eqn{q} is tied to the observed votes and does not respond to a counterfactual.
#'
#' Coefficients are not a measure of impact. They depend on the reference candidate, and with \eqn{C > 2} the effect on
#' a candidate can have the opposite sign of \eqn{\nu_{gca}}, as Step 1 shows.
#'
#' **Step 1: local effect.** The derivative that serves as a reference is
#' \deqn{\frac{\partial p_{bgc}}{\partial s_{bga}} = p_{bgc}\left(\nu_{gca} - \sum_k p_{bgk}\nu_{gka}\right).}{dp_bgc/ds_bga = p_bgc (nu_gca - sum_k p_bgk nu_gka).}
#' A candidate gains when its coefficient is above the average coefficient of the group in that unit.
#'
#' **Step 2: contrast.** Each pair \eqn{(b,g)} has an initial value \eqn{s^0_{bga}} and a final value \eqn{s^1_{bga}}. By
#' default \eqn{s^0_{bga} = s_{bga}} and \eqn{s^1_{bga} = s_{bga} + \delta_a}. A covariate that only takes the values 0
#' and 1 goes from 0 to 1 for every pair instead. The probabilities \eqn{p^0_{bgc}} and \eqn{p^1_{bgc}} follow from
#' adding \eqn{\nu_{gka}(s^1_{bga} - s_{bga})} to each \eqn{\eta_{bgk}}, or the same with \eqn{s^0}, and applying the
#' softmax again.
#'
#' \eqn{\delta_a} sets the size of the change. By default it is one standard deviation, common to all groups, over the
#' pairs with \eqn{w_{bg} > 0} and in the scale in which the covariate entered the fit. A standard deviation per group
#' would mix the effect with the scale of the covariate in each group. If a covariate contained in \eqn{[0,1]} leaves
#' that range after adding \eqn{\delta_a}, it is not truncated and a warning gives the fraction of pairs that do.
#'
#' **Step 3: impact by group and candidate,** the main result:
#' \deqn{\Delta_{gca} = \frac{\sum_b w_{bg}(p^1_{bgc} - p^0_{bgc})}{\sum_b w_{bg}}.}{Delta_gca = sum_b w_bg (p1_bgc - p0_bgc) / sum_b w_bg.}
#' It is the change in the share of group \eqn{g} that votes for \eqn{c}, and it adds up to zero over the candidates.
#'
#' **Step 4: summaries.** With \eqn{w_{+g} = \sum_b w_{bg}} and \eqn{N = \sum_g w_{+g}}, the effect by candidate is
#' \eqn{\Delta_{ca} = \sum_g w_{+g}\Delta_{gca} / N}. The importance of a covariate is
#' \deqn{\mathrm{Imp}_a = \frac{100}{2}\,\frac{\sum_{b,g,c} w_{bg}\,|p_{bgc} - p^*_{bgc}|}{\sum_b I_b},}{Imp_a = (100/2) sum_bgc w_bg |p_bgc - p*_bgc| / sum_b I_b,}
#' where \eqn{p^*_{bgc}} is the probability with \eqn{s_{bga}} replaced by its \eqn{w_{bg}}-weighted mean within group
#' \eqn{g}. It is a percentage of the voters, like the error index used to evaluate ecological inference, and using the
#' mean within each group removes only the variation across units, which is the one that identifies
#' \eqn{\gamma_{gca}}. Only its point estimate is reported: \eqn{|\cdot|}
#' is not differentiable at zero and \eqn{\mathrm{Imp}_a \ge 0}, so the delta method does not apply.
#'
#' **Step 5: uncertainty.** For \eqn{k < C},
#' \deqn{\frac{\partial\Delta_{gca}}{\partial\phi_k} = \frac{1}{w_{+g}}\sum_b w_{bg}\left[p^1_{bgc}(1_{\{c=k\}} - p^1_{bgk})\,m^1_{bg} - p^0_{bgc}(1_{\{c=k\}} - p^0_{bgk})\,m^0_{bg}\right],}{dDelta_gca/dphi_k = (1/w_+g) sum_b w_bg [p1_bgc (1{c=k} - p1_bgk) m1_bg - p0_bgc (1{c=k} - p0_bgk) m0_bg],}
#' where \eqn{m^0_{bg}} and \eqn{m^1_{bg}} are \eqn{m_{bg}} with the covariate replaced, and
#' \eqn{\mathrm{Var}(\Delta_{gca}) = \nabla^\top \mathrm{Var}(\hat\theta)\,\nabla}. No additional E-step is needed.
#' For \eqn{\Delta_{ca}} the gradients are combined with the weights \eqn{w_{+g}/N} before applying the variance, because
#' the groups share \eqn{\hat\theta}. Intervals are Wald intervals at `level`.
#'
#' **Step 6: Wald tests.** For each covariate, \eqn{W = (R\hat\theta)^\top (R\,\mathrm{Var}\,R^\top)^{-1} (R\hat\theta)}
#' is compared with a chi-squared distribution with \eqn{\mathrm{rank}(R)} degrees of freedom. [linear_hypothesis]
#' tests any other linear restriction. *Does it matter?* In cases 2 and 3, \eqn{H_0: \gamma_{gca} = 0} for every
#' \eqn{g} and \eqn{c}, with \eqn{G(C-1)} degrees of freedom; in case 1, \eqn{H_0: \beta_{ca} = 0}, with \eqn{C-1}.
#' *Does it differ across groups?* In cases 2 and 3, \eqn{H_0: \gamma_{gca} = \gamma_{1ca}}, with \eqn{(G-1)(C-1)}
#' degrees of freedom; in case 1 it is `NA`, since the model imposes equality. In case 3 the test compares with case 1,
#' and in case 2 with a common coefficient on \eqn{t_{bga}}; `tests$differs_compares` says which. The coefficients fixed at
#' zero by the masks of [run_em] are not tested, which reduces the degrees of freedom. If a mask fixes the effect in some
#' groups only, the effects are equal across groups when the estimated ones are zero as well.
#'
#' A symmetric fit returns the point estimates of the forward direction with a warning, and `NA` in whatever depends
#' on the variance unless `vcov` is given. The function uses the `W`, `V` and `T` of the fit,
#' including `group_agg`. If `V` comes from [PCA], the impact refers to the components, not to the original variables.
#' Groups without voters give `NA`. A column of `T` that was not estimated for a group gives `NA` for that group.
#'
#' Moving one dummy of a categorical covariate leaves the other dummies fixed, so a contrast between categories is not
#' available.
#'
#' @param object An `eim` object fitted by [run_em] with `V` or `T`.
#' @param covariates Names of the covariates to report, among the columns of `V` and the slices of `T`. `NULL` uses all.
#'   Unnamed columns are called `v1, v2, ...` and slices `t1, t2, ...`.
#' @param delta Named numeric vector with the changes \eqn{\delta_a}. Covariates left out use their default, and it is
#'   ignored, with a warning, for a covariate that only takes the values 0 and 1.
#' @param estimator `"model"` or `"sandwich"`, passed to [standard_errors].
#' @param vcov Optional matrix \eqn{\mathrm{Var}(\hat\theta)}, in the order of [vcov.eim], used instead of
#'   [standard_errors].
#' @param level Confidence level of the intervals.
#'
#' @return An object of class `eim_impact`, a list with `impact`, `se`, `lower` and `upper` (arrays `G x C x A` with
#'   \eqn{\Delta_{gca}}), `by_candidate` (a list with the same four elements as `C x A` matrices), `importance`,
#'   `covariates` (a data frame with `covariate`, `source`, `case`, `contrast` and `delta`), `tests` (a data frame with
#'   the statistic, degrees of freedom and p-value of each test), `estimator` and `level`. It has `print`, `summary` and
#'   `as.data.frame` methods; `as.data.frame(x, by = "candidate")` gives the effects by candidate.
#'
#' @seealso [standard_errors] for the variance of the coefficients and [linear_hypothesis] for other Wald tests.
#'
#' @examples
#' sim <- simulate_election(
#'     num_ballots = 60, num_candidates = 3, num_groups = 2,
#'     num_covariates = 1, seed = 1
#' )
#' fit <- run_em(X = sim$X, W = sim$W, V = scale(sim$V), method = "mult", param_threshold = 1e-6)
#' impact <- covariate_impact(fit)
#' impact
#' head(as.data.frame(impact))
#' @export
covariate_impact <- function(object, covariates = NULL, delta = NULL, estimator = c("model", "sandwich"),
                             vcov = NULL, level = 0.95) {
    estimator <- match.arg(estimator)
    input <- .impact_inputs(object)
    if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) {
        stop("covariate_impact: 'level' must be a number between 0 and 1.")
    }

    table <- .impact_covariates(input)
    if (!is.null(covariates)) {
        unknown <- setdiff(covariates, table$name)
        if (length(unknown) > 0L) {
            stop("covariate_impact: unknown covariates: ", paste(unknown, collapse = ", "), ".")
        }
        table <- table[match(covariates, table$name), , drop = FALSE]
    }
    if (!is.null(delta) && (!is.numeric(delta) || is.null(names(delta)) || any(!is.finite(delta)) ||
        any(!(names(delta) %in% table$name)))) {
        stop("covariate_impact: 'delta' must be a finite numeric vector named after the covariates.")
    }

    variance <- .impact_vcov(object, input, vcov, estimator)
    A <- nrow(table)
    z <- stats::qnorm(1 - (1 - level) / 2)
    dim_labels <- list(input$groups, input$candidates, table$name)
    impact <- array(NA_real_, c(input$G, input$C, A), dim_labels)
    se <- impact
    by_candidate <- matrix(NA_real_, input$C, A, dimnames = dim_labels[2:3])
    se_by_candidate <- by_candidate
    importance <- stats::setNames(numeric(A), table$name)
    table$case <- integer(A)
    table$contrast <- character(A)
    table$delta <- numeric(A)
    tests <- vector("list", A)

    w_plus <- colSums(input$W)
    N <- sum(w_plus)
    for (i in seq_len(A)) {
        name <- table$name[i]
        source <- table$source[i]
        index <- table$index[i]
        s <- .impact_s(source, index, input)
        delta_a <- if (name %in% names(delta)) delta[[name]] else NULL
        contrast <- .impact_contrast(s, input$W, name, delta_a)
        spec <- list(source = source, index = index, s = s, s0 = contrast$s0, s1 = contrast$s1)
        case <- .impact_case(source, index, input)

        effects <- .impact_effects(input$parts, input$W, input$V, input$T, spec)
        missing_group <- w_plus <= 0 | if (source == "T") input$constant[, index] else FALSE
        estimate <- effects$impact
        estimate[missing_group, ] <- NA_real_
        impact[, , i] <- estimate
        by_candidate[, i] <- if (any(missing_group & w_plus > 0)) {
            NA_real_
        } else {
            .impact_by_candidate(estimate, input$W)
        }
        importance[i] <- effects$importance
        table$case[i] <- case
        table$contrast[i] <- contrast$type
        table$delta[i] <- contrast$delta

        if (!is.null(variance)) {
            gradient <- .impact_gradient(effects, input$W, input$V, input$T, spec)
            se[, , i] <- sqrt(rowSums((gradient %*% variance) * gradient))
            se[, , i][missing_group, ] <- NA_real_
            if (!any(missing_group & w_plus > 0)) {
                keep <- w_plus > 0
                for (c in seq_len(input$C)) {
                    cells <- which(keep) + input$G * (c - 1L)
                    combined <- crossprod(w_plus[keep] / N, gradient[cells, , drop = FALSE])
                    se_by_candidate[c, i] <- sqrt(drop(combined %*% variance %*% t(combined)))
                }
            }
        }

        restrictions <- .impact_restrictions(input, source, index)
        matters <- .impact_wald(restrictions$matters, input$theta, variance, paste(name, "matters"))
        differs <- if (is.null(restrictions$differs)) {
            list(statistic = NA_real_, df = NA_integer_, p_value = NA_real_)
        } else {
            .impact_wald(restrictions$differs, input$theta, variance, paste(name, "differs across groups"))
        }
        tests[[i]] <- data.frame(
            covariate = name,
            case = case,
            matters_statistic = matters$statistic,
            matters_df = matters$df,
            matters_p_value = matters$p_value,
            differs_statistic = differs$statistic,
            differs_df = differs$df,
            differs_p_value = differs$p_value,
            differs_compares = switch(as.character(case),
                "1" = NA_character_,
                "2" = "common coefficient on t_bga",
                "3" = "common effect of v_ba (case 1)"
            ),
            stringsAsFactors = FALSE
        )
    }

    impact <- impact[, input$original_order, , drop = FALSE]
    se <- se[, input$original_order, , drop = FALSE]
    by_candidate <- by_candidate[input$original_order, , drop = FALSE]
    se_by_candidate <- se_by_candidate[input$original_order, , drop = FALSE]

    names(table)[names(table) == "name"] <- "covariate"
    table$index <- NULL
    rownames(table) <- NULL
    structure(list(
        impact = impact,
        se = se,
        lower = impact - z * se,
        upper = impact + z * se,
        by_candidate = list(
            impact = by_candidate,
            se = se_by_candidate,
            lower = by_candidate - z * se_by_candidate,
            upper = by_candidate + z * se_by_candidate
        ),
        importance = importance,
        covariates = table,
        tests = do.call(rbind, tests),
        estimator = estimator,
        level = level
    ), class = "eim_impact")
}

#' @noRd
#' @export
as.data.frame.eim_impact <- function(x, row.names = NULL, optional = FALSE, ..., by = c("group", "candidate")) {
    by <- match.arg(by)
    if (by == "group") {
        labels <- dimnames(x$impact)
        grid <- expand.grid(
            group = labels[[1]], candidate = labels[[2]], covariate = labels[[3]],
            stringsAsFactors = FALSE
        )
        out <- data.frame(
            covariate = grid$covariate, group = grid$group, candidate = grid$candidate,
            estimate = as.vector(x$impact), se = as.vector(x$se),
            lower = as.vector(x$lower), upper = as.vector(x$upper),
            stringsAsFactors = FALSE
        )
    } else {
        labels <- dimnames(x$by_candidate$impact)
        grid <- expand.grid(candidate = labels[[1]], covariate = labels[[2]], stringsAsFactors = FALSE)
        out <- data.frame(
            covariate = grid$covariate, candidate = grid$candidate,
            estimate = as.vector(x$by_candidate$impact), se = as.vector(x$by_candidate$se),
            lower = as.vector(x$by_candidate$lower), upper = as.vector(x$by_candidate$upper),
            stringsAsFactors = FALSE
        )
    }
    if (!is.null(row.names)) {
        rownames(out) <- row.names
    }
    out
}

#' @noRd
#' @export
print.eim_impact <- function(x, digits = 3, ...) {
    cat(sprintf("Impact of the covariates on the vote probabilities (%s variance, %g%% intervals)\n",
        x$estimator, 100 * x$level
    ))
    for (i in seq_len(nrow(x$covariates))) {
        info <- x$covariates[i, ]
        change <- if (info$contrast == "binary") "from 0 to 1" else sprintf("adding %.4g", info$delta)
        cat(sprintf("\n%s (case %d, %s): importance %.3f\n", info$covariate, info$case, change, x$importance[i]))
        print(round(x$impact[, , i, drop = TRUE], digits))
    }
    cat("\nWald tests:\n")
    print(format(x$tests, digits = digits), row.names = FALSE)
    invisible(x)
}

#' @noRd
#' @export
summary.eim_impact <- function(object, ...) {
    importance <- data.frame(
        object$covariates,
        importance = unname(object$importance),
        stringsAsFactors = FALSE
    )
    structure(list(
        importance = importance[order(-importance$importance), , drop = FALSE],
        by_candidate = as.data.frame(object, by = "candidate"),
        tests = object$tests
    ), class = "summary.eim_impact")
}

#' @noRd
#' @export
print.summary.eim_impact <- function(x, digits = 3, ...) {
    cat("Importance of each covariate, in percent of the voters:\n")
    print(format(x$importance, digits = digits), row.names = FALSE)
    cat("\nImpact by candidate:\n")
    print(format(x$by_candidate, digits = digits), row.names = FALSE)
    cat("\nWald tests:\n")
    print(format(x$tests, digits = digits), row.names = FALSE)
    invisible(x)
}
