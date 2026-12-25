# Standard errors of the parametric model, from Oakes' identity and the delta method.

#' Inputs of the standard errors: theta_hat, the design and the E-step configuration of the fit.
#' @noRd
.se_inputs <- function(object, caller, allow_symmetric = FALSE) {
    if (!inherits(object, "eim")) {
        stop(caller, ": The object must be initialized with the eim() function.")
    }
    if (!.is_parametric(object) || is.null(object$alpha) || is.null(object$prob) || length(dim(object$prob)) != 3L) {
        stop(caller, ": it needs a parametric fit, computed with run_em() using 'V' or 'T'.")
    }
    if (!allow_symmetric && (!is.null(object$prob_inv) || !is.null(object$symmetric_weight_method))) {
        stop(caller, ": standard errors are not available for symmetric fits.")
    }

    .check_fitted_masks(object, caller)
    design <- .parametric_design(object, caller)
    G <- ncol(design$W)
    C <- ncol(object$X)
    gamma <- if (is.null(object[["gamma"]])) array(0, c(G, C - 1L, 0L)) else object[["gamma"]]
    theta <- .pack_theta(object$alpha, object[["beta"]], gamma)
    theta[!design$free] <- 0

    # As in the design, the reference candidate is the last column of X
    list(
        X = as.matrix(design$X),
        W = as.matrix(design$W),
        V = as.matrix(design$V),
        T = if (is.null(design$T)) numeric(0) else design$T,
        theta = theta,
        free = design$free,
        G = G, C = C,
        design = design,
        method = object$method,
        adjust = if (is.null(object$adjust_prob_cond_method)) "" else object$adjust_prob_cond_method,
        monte_method = if (is.null(object$mvncdf_method)) "genz" else object$mvncdf_method,
        monte_error = as.numeric(if (is.null(object$mvncdf_error)) 1e-3 else object$mvncdf_error),
        monte_iter = as.integer(if (is.null(object$mvncdf_samples)) 5000L else object$mvncdf_samples)
    )
}

#' Names of the estimated coordinates of theta, as in vcov().
#' @noRd
.se_theta_names <- function(input) {
    design <- input$design
    .theta_names(
        .dim_labels(colnames(input$W), input$G, "g"),
        design$candidates[-input$C],
        .dim_labels(colnames(input$V), design$Av, "v"),
        .dim_labels(dimnames(design$T)[[3]], design$At, "t")
    )[input$free]
}

#' Steps of the central differences. A scalar is scaled as `h * max(1, |theta_j|)`.
#' @noRd
.se_steps <- function(h, input, caller) {
    h <- if (is.null(h)) 1e-4 else h
    if (!is.numeric(h) || any(!is.finite(h)) || any(h <= 0) || !(length(h) %in% c(1L, length(input$theta)))) {
        stop(caller, ": 'h' must be one positive number or a positive vector of length d.")
    }
    steps <- if (length(h) == 1L) h * pmax(1, abs(input$theta)) else h
    steps[!input$free] <- 0
    steps
}

#' E-step of the fitted method at theta: `p_bgc`, the raw `q_bgc` and `q_bgc` after the adjustment of the fit.
#' @noRd
.e_step_at <- function(input, theta) {
    EStepParametric(
        input$X, input$W, input$V, input$T, theta, input$method,
        input$monte_method, input$monte_error, input$monte_iter, input$adjust
    )
}

#' Inverts `A`, warning with its condition number instead of returning NaN without explanation.
#' @noRd
.invert_A <- function(A, caller) {
    failed <- matrix(NA_real_, nrow(A), ncol(A), dimnames = dimnames(A))
    if (any(!is.finite(A))) {
        warning(caller, ": A has non-finite entries, so the standard errors are NA.", call. = FALSE)
        return(list(inverse = failed, condition_number = NA_real_))
    }
    condition_number <- 1 / rcond(A)
    if (!is.finite(condition_number) || condition_number > 1 / .Machine$double.eps) {
        warning(sprintf(
            "%s: A is numerically singular (condition number %.3g), so the standard errors are NA. %s",
            caller, condition_number, "The covariates may not identify the coefficients."
        ), call. = FALSE)
        return(list(inverse = failed, condition_number = condition_number))
    }
    if (condition_number > 1e10) {
        warning(sprintf(
            "%s: A is ill-conditioned (condition number %.3g); the standard errors may be unreliable.",
            caller, condition_number
        ), call. = FALSE)
    }
    list(inverse = solve(A), condition_number = condition_number)
}

#' Variance of theta_hat (Oakes' identity) and delta-method standard errors.
#' @noRd
.standard_errors_core <- function(object, estimator, h, local, caller = "standard_errors") {
    input <- .se_inputs(object, caller)
    steps <- .se_steps(h, input, caller)
    free <- input$free
    design <- input$design

    terms <- OakesTermsParametric(
        input$X, input$W, input$V, input$T, input$theta, steps, input$method,
        input$monte_method, input$monte_error, input$monte_iter, input$adjust
    )

    theta_names <- .se_theta_names(input)
    # A = -(d2Q/dtheta dtheta' + d2Q/dtheta dtheta'')
    A <- -(terms$H_Q + terms$D)[free, free, drop = FALSE]
    dimnames(A) <- list(theta_names, theta_names)
    U_b <- terms$U_b[, free, drop = FALSE]
    U <- colSums(U_b)

    inverted <- .invert_A(A, caller)
    A_inv <- inverted$inverse
    # With an approximate E-step D need not be symmetric, so neither is A. The sandwich of an estimating equation is
    # A^-1 B A^-T; writing A^-1 B A^-1 would be wrong as soon as A is not symmetric.
    vcov_free <- if (estimator == "model") A_inv else A_inv %*% crossprod(U_b) %*% t(A_inv)
    dimnames(vcov_free) <- dimnames(A)

    variances <- diag(vcov_free)
    if (any(variances < 0, na.rm = TRUE)) {
        warning(sprintf(
            "%s: %d variances are negative, so their standard errors are NA. A is not positive definite at theta_hat.",
            caller, sum(variances < 0, na.rm = TRUE)
        ), call. = FALSE)
        variances[variances < 0] <- NA_real_
    }
    se_theta <- rep(NA_real_, length(free))
    se_theta[free] <- sqrt(variances)

    # Parameters not estimated enter with zero variance
    vcov_full <- matrix(0, length(free), length(free))
    vcov_full[free, free] <- vcov_free
    coefficients <- .named_coefficients(se_theta, design)

    delta <- DeltaMethodParametric(input$W, input$V, input$T, input$theta, input$C, vcov_full)
    dim_gcb <- list(colnames(input$W), colnames(input$X), rownames(input$X))
    candidates <- design$original_order
    se_p <- array(sqrt(pmax(delta$var_p, 0)), dim(delta$var_p), dim_gcb)[, candidates, , drop = FALSE]
    se_p_bar <- matrix(sqrt(pmax(delta$var_p_bar, 0)), input$G, input$C, dimnames = dim_gcb[1:2])
    se_p_bar <- se_p_bar[, candidates, drop = FALSE]

    se_q <- NULL
    se_z <- NULL
    if (local) {
        # Only the variances of q are computed, unit by unit: its full covariance would have (B G C)^2 entries
        var_q <- LocalVarianceParametric(
            input$X, input$W, input$V, input$T, input$theta, steps, input$method,
            input$monte_method, input$monte_error, input$monte_iter, input$adjust, vcov_full
        )
        se_q <- array(sqrt(pmax(var_q, 0)), dim(var_q), dim_gcb)[, candidates, , drop = FALSE]
        se_z <- se_q
        for (b in seq_len(nrow(input$W))) {
            se_z[, , b] <- se_z[, , b] * input$W[b, ]
        }
    }

    # How far theta_hat is from the root of U, in standard errors: the Newton step A^-1 U
    newton_step <- if (any(is.na(A_inv))) NA_real_ else drop(A_inv %*% U)
    list_out <- list(
        estimator = estimator,
        alpha = coefficients$alpha,
        beta = coefficients$beta,
        gamma = coefficients$gamma,
        p = se_p,
        p_bar = se_p_bar,
        q = se_q,
        z = se_z,
        vcov = vcov_free,
        A = A,
        theta = stats::setNames(input$theta[free], theta_names),
        h = stats::setNames(steps[free], theta_names),
        diagnostics = list(
            score_norm = sqrt(sum(U^2)),
            score_max_per_voter = max(abs(U)) / sum(input$W),
            root_distance = max(abs(newton_step) / sqrt(abs(diag(vcov_free)))),
            asymmetry = norm(A - t(A), "F") / norm(A, "F"),
            condition_number = inverted$condition_number,
            adjustment = input$adjust,
            units = c(
                total = nrow(input$W), projected = terms$units_projected,
                lp = terms$units_lp, kl = terms$units_kl
            ),
            units_changed = terms$units_changed,
            regime_changes = stats::setNames(terms$regime_changes[free], theta_names)
        )
    )
    if (is.finite(list_out$diagnostics$root_distance) && list_out$diagnostics$root_distance > 1) {
        warning(sprintf(
            "%s: theta_hat is %.2f standard errors from the root of U. Lower 'param_threshold' or fit with adjust_prob_cond_every = TRUE.",
            caller, list_out$diagnostics$root_distance
        ), call. = FALSE)
    }
    structure(list_out, class = "eim_se")
}

#' Standard errors of the parametric model
#'
#' Computes the variance of the coefficients \eqn{\hat\theta} of a fit with covariates from Oakes' identity, and
#' delta-method standard errors for the probabilities. Besides the fit it needs \eqn{2d} additional E-steps, with
#' \eqn{d = (G + A^v + G A^t)(C-1)} the number of coefficients, and no M-step.
#'
#' Let \eqn{Q(\theta;\theta')} be the expected log-likelihood of the M-step, with the E-step computed at
#' \eqn{\theta'}, and \eqn{U(\theta) = \partial Q(\theta;\theta')/\partial\theta} at \eqn{\theta' = \theta}. Oakes'
#' identity gives the information as
#' \deqn{A(\theta) = -\frac{\partial U(\theta)}{\partial\theta^\top}
#' = -\left[\frac{\partial^2 Q}{\partial\theta\,\partial\theta^\top}
#' + \frac{\partial^2 Q}{\partial\theta\,\partial\theta'^\top}\right]_{\theta'=\theta}.}{A = -(H_Q + D).}
#' The first term is the Hessian of the M-step. The second, whose column \eqn{j} is
#' \eqn{\sum_{b,g} w_{bg} m_{bg}\,\partial q_{bgc}/\partial\theta_j}, comes from central differences of the E-step, so
#' it works with every E-step method. The estimators are \eqn{\mathrm{Var}_M = A^{-1}} and the sandwich
#' \eqn{\mathrm{Var}_S = A^{-1} [\sum_b U_b U_b^\top] A^{-\top}}, where \eqn{U_b} is the contribution of ballot box
#' \eqn{b} to \eqn{U}. With an approximate E-step \eqn{A} need not be symmetric, which is why the second factor is
#' \eqn{A^{-\top}}. The model-based estimator suits a moderate number of ballot boxes and the sandwich a large one.
#'
#' The standard errors assume that \eqn{\hat\theta} is a root of \eqn{U}. A fit that stops at the default
#' `param_threshold` may still be away from it: `diagnostics$root_distance` reports that distance in standard errors,
#' and a value above one raises a warning. A lower `param_threshold` brings \eqn{\hat\theta} closer.
#'
#' **Which \eqn{q} is differentiated.** The fit closes with an E-step, one adjustment of \eqn{q} to the margins
#' (`adjust_prob_cond_method`) and a last M-step, so \eqn{q(\theta)} here is the E-step followed by that adjustment, in
#' the scores and in \eqn{D}. Unless the fit used `adjust_prob_cond_every = TRUE`, its iterations did not adjust
#' \eqn{q}, so \eqn{\hat\theta} is one M-step away from a fixed point. Fitting with `adjust_prob_cond_method = ""`
#' avoids the adjustment altogether.
#'
#' **Regimes of the adjustment.** `"project_lp"` is an affine projection until it leaves \eqn{[0,1]} and an LP from then
#' on, and the L1 solution of the LP changes its active cells as its input moves. The adjustment is continuous across
#' those switches, so a central difference that straddles one mixes two slopes. `diagnostics$units_changed` counts the
#' ballot boxes in which that happens for at least one coordinate.
#'
#' With `method = "mvn_cdf"` all the Monte Carlo points are used and they are shared by the \eqn{2d} E-steps, because
#' the early stop of the integrator would make \eqn{q(\theta)} discontinuous.
#'
#' @param object An `eim` object fitted by [run_em] with `V` or `T`. Symmetric fits are not supported.
#' @param estimator `"model"` for \eqn{\mathrm{Var}_M} or `"sandwich"` for \eqn{\mathrm{Var}_S}.
#' @param h Step of the central differences. `NULL` uses \eqn{h_j = 10^{-4}\max(1,|\theta_j|)}; one number replaces
#'   \eqn{10^{-4}}, and a vector of length \eqn{d} gives every \eqn{h_j}.
#' @param local If `TRUE`, also computes the standard errors of \eqn{q_{bgc}} and of the cross-counts
#'   \eqn{\hat z_{bgc} = w_{bg} q_{bgc}}. It repeats the \eqn{2d} E-steps, one ballot box at a time, so that only the
#'   variances are kept in memory. For the cross-counts they reflect the estimation of \eqn{\theta} only, not the
#'   conditional variability of \eqn{z_b} given \eqn{x_b}.
#'
#' @return A list of class `eim_se` with the standard errors `alpha` `(G x (C-1))`, `beta` `((C-1) x A^v)`, `gamma`
#'   `(G x (C-1) x A^t)`, `p` `(G x C x B)`, `p_bar` `(G x C)` and, with `local = TRUE`, `q` and `z` `(G x C x B)`.
#'   `beta` is `NULL` without `V` and `gamma` is `NULL` without `T`, as in the fit. They are `NA` for the coefficients that
#'   were not estimated, such as the ones fixed at zero by the masks of [run_em]. `p_bar` is the standard error of
#'   \eqn{\bar p_{gc} = \sum_b w_{bg} p_{bgc} / \sum_b w_{bg}}. The list also has `vcov`, `A`, `theta`, the steps `h`,
#'   and `diagnostics`: `score_norm` is \eqn{\lVert U(\hat\theta)\rVert}, `root_distance` the largest entry of
#'   \eqn{|A^{-1}U|} in standard errors, `asymmetry` is \eqn{\lVert A - A^\top\rVert / \lVert A\rVert}, `units` counts
#'   the ballot boxes adjusted by each regime, and `units_changed` and `regime_changes` count the changes of regime
#'   between \eqn{\hat\theta \pm h e_j}.
#'
#' @references
#' Oakes, D. (1999). Direct calculation of the information matrix via the EM algorithm. *Journal of the Royal
#' Statistical Society: Series B*, 61(2), 479–482.
#'
#' @seealso [run_em], [bootstrap] for standard errors by resampling.
#'
#' @examples
#' sim <- simulate_election(
#'     num_ballots = 60, num_candidates = 3, num_groups = 2,
#'     num_covariates = 1, seed = 1
#' )
#' fit <- run_em(sim, method = "mult", param_threshold = 1e-6)
#' se <- standard_errors(fit)
#' se$alpha
#' se$p_bar
#' @export
standard_errors <- function(object, estimator = c("model", "sandwich"), h = NULL, local = FALSE) {
    estimator <- match.arg(estimator)
    if (!is.logical(local) || length(local) != 1L || is.na(local)) {
        stop("standard_errors: 'local' must be TRUE or FALSE.")
    }
    .standard_errors_core(object, estimator, h, local)
}

#' Variance matrix of the parametric coefficients
#'
#' @param object A parametric `eim` object fitted by [run_em].
#' @param estimator,h As in [standard_errors].
#' @param ... Ignored.
#' @return The matrix \eqn{\mathrm{Var}(\hat\theta)}, in the order of \eqn{\theta = (\phi_1, \dots, \phi_{C-1})}, where
#'   \eqn{\phi_c} holds the `alpha`, `beta` and `gamma` of candidate \eqn{c}. Coefficients that are not estimated are
#'   left out. With the model-based estimator and an approximate E-step it may be slightly asymmetric.
#' @export
vcov.eim <- function(object, estimator = c("model", "sandwich"), h = NULL, ...) {
    estimator <- match.arg(estimator)
    .standard_errors_core(object, estimator, h, local = FALSE, caller = "vcov")$vcov
}

#' @noRd
#' @export
print.eim_se <- function(x, ...) {
    cat("Standard errors of the parametric model (", x$estimator, " estimator)\n\n", sep = "")
    cat("alpha [G x (C-1)]:\n")
    print(round(x$alpha, 4))
    if (!is.null(x$beta)) {
        cat("\nbeta [(C-1) x A^v]:\n")
        print(round(x$beta, 4))
    }
    if (!is.null(x$gamma)) {
        cat("\ngamma [G x (C-1) x A^t]:\n")
        print(round(x$gamma, 4))
    }
    cat("\nDiagnostics: ||U|| = ", format(x$diagnostics$score_norm, digits = 3),
        " (", format(x$diagnostics$root_distance, digits = 3), " standard errors from the root)",
        ", ||A - A'|| / ||A|| = ", format(x$diagnostics$asymmetry, digits = 3),
        ", condition number = ", format(x$diagnostics$condition_number, digits = 3), "\n",
        sep = ""
    )
    invisible(x)
}
