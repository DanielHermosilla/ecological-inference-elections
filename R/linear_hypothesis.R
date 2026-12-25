# Wald tests of linear restrictions on the coefficients of the parametric model.

#' Wald statistic of R theta = r, with a warning based on the condition number of R Var R'.
#'
#' `context` is appended to the warning, to say which test it is. Returns NA when R Var R' is numerically singular.
#' @noRd
.wald_statistic <- function(R, theta, variance, r, caller, context = "") {
    middle <- R %*% variance %*% t(R)
    empty <- list(statistic = NA_real_, df = nrow(R), p_value = NA_real_)
    if (any(!is.finite(middle))) {
        warning(caller, ": the variance has non-finite entries", context, ", so the test is NA.", call. = FALSE)
        return(empty)
    }
    condition_number <- 1 / rcond(middle)
    if (!is.finite(condition_number) || condition_number > 1 / .Machine$double.eps) {
        warning(sprintf(
            "%s: R Var R' is numerically singular%s (condition number %.3g), so the test is NA.",
            caller, context, condition_number
        ), call. = FALSE)
        return(empty)
    }
    if (condition_number > 1e10) {
        warning(sprintf(
            "%s: R Var R' is ill-conditioned%s (condition number %.3g).",
            caller, context, condition_number
        ), call. = FALSE)
    }
    difference <- R %*% theta - r
    statistic <- drop(t(difference) %*% solve(middle, difference))
    list(
        statistic = statistic, df = nrow(R),
        p_value = stats::pchisq(statistic, df = nrow(R), lower.tail = FALSE)
    )
}

#' Restriction matrix with one column per estimated coefficient, from the forms accepted by linear_hypothesis().
#' @noRd
.restriction_matrix <- function(R, coefficient_names) {
    d <- length(coefficient_names)
    if (is.character(R)) {
        unknown <- setdiff(R, coefficient_names)
        if (length(unknown) > 0L || anyDuplicated(R)) {
            stop(
                "linear_hypothesis: 'R' names unknown or repeated coefficients: ",
                paste(unique(c(unknown, R[duplicated(R)])), collapse = ", "), ". See rownames(vcov(object))."
            )
        }
        out <- matrix(0, length(R), d, dimnames = list(R, coefficient_names))
        out[cbind(seq_along(R), match(R, coefficient_names))] <- 1
        return(out)
    }
    if (is.numeric(R) && is.null(dim(R))) {
        R <- matrix(R, nrow = 1L, dimnames = list(NULL, names(R)))
    }
    if (!is.matrix(R) || !is.numeric(R) || nrow(R) == 0L || any(!is.finite(R))) {
        stop("linear_hypothesis: 'R' must be a finite numeric matrix, a numeric vector or coefficient names.")
    }
    if (!is.null(colnames(R))) {
        unknown <- setdiff(colnames(R), coefficient_names)
        if (length(unknown) > 0L || anyDuplicated(colnames(R))) {
            stop(
                "linear_hypothesis: the columns of 'R' name unknown or repeated coefficients: ",
                paste(unique(c(unknown, colnames(R)[duplicated(colnames(R))])), collapse = ", "), "."
            )
        }
        out <- matrix(0, nrow(R), d, dimnames = list(rownames(R), coefficient_names))
        out[, colnames(R)] <- R
        return(out)
    }
    if (ncol(R) != d) {
        stop(sprintf(
            "linear_hypothesis: 'R' must have one column per estimated coefficient (%d), or column names.", d
        ))
    }
    dimnames(R) <- list(rownames(R), coefficient_names)
    R
}

#' A row of R written as a linear combination of the coefficient names, such as `b1 - 2*b2`.
#' @noRd
.restriction_label <- function(row) {
    used <- which(row != 0)
    terms <- vapply(used, function(j) {
        size <- abs(row[[j]])
        paste0(if (size == 1) "" else paste0(format(size), "*"), names(row)[j])
    }, character(1))
    signs <- ifelse(row[used] < 0, "-", "+")
    paste0(if (signs[1] == "-") "-" else "", terms[1], paste0(" ", signs[-1], " ", terms[-1], collapse = ""))
}

#' Wald test of linear restrictions on the coefficients
#'
#' Tests \eqn{H_0: R\theta = r} on a fit with covariates, with the variance of [standard_errors]. The statistic
#' \deqn{W = (R\hat\theta - r)^\top \left(R\,\widehat{\mathrm{Var}}(\hat\theta)\,R^\top\right)^{-1} (R\hat\theta - r)}
#' is compared with a chi-squared distribution with \eqn{\mathrm{rank}(R)} degrees of freedom. Each row of \eqn{R}
#' is one restriction: a linear combination of the coefficients that should equal the matching entry of \eqn{r}.
#'
#' [covariate_impact] already reports, for every covariate, whether it matters and whether its effect differs across
#' groups. This function is for any other restriction, such as the equality of two coefficients.
#'
#' @section Coefficient names:
#' `rownames(vcov(object))` lists the coefficients that can enter a restriction:
#' \itemize{
#'   \item `alpha[g,c]`, the intercept of group `g` for candidate `c`;
#'   \item `beta[c,a]`, the effect of column `a` of `V` on candidate `c`;
#'   \item `gamma[g,c,a]`, the effect of covariate `a` of `T` on candidate `c` in group `g`.
#' }
#' The labels are the column names of `W` (groups), `X` (candidates), `V` and the third dimension of `T`. Without
#' names they are `g1, g2, ...`, `c1, c2, ...`, `v1, ...` and `t1, ...`. The reference candidate, the last one unless the
#' masks of [run_em] change it, has no coefficients. The coefficients that were not estimated are not listed: the ones
#' fixed at zero by a mask and the `NA` in `object$gamma`.
#'
#' @section Writing R:
#' The same hypothesis can be written in several ways. As an example, we will use the `left` and `centre` candidates
#' with the attribute `income`, then, the variable will be referred as `beta[left,income]` and
#' `beta[centre,income]`:
#' \describe{
#'   \item{Coefficient names.}{`R = c("beta[left,income]", "beta[centre,income]")` tests jointly that every named
#'     coefficient equals `r`, here zero, with one degree of freedom per name.}
#'   \item{A named vector, for one restriction.}{The names are coefficients and the values their weights; the other
#'     coefficients have weight zero. `R = c("beta[left,income]" = 1, "beta[centre,income]" = -1)` tests
#'     \eqn{\beta_{\mathrm{left,income}} - \beta_{\mathrm{centre,income}} = r}, that is, that the covariate has the
#'     same effect on both candidates.}
#'   \item{A matrix with column names, for several restrictions.}{Each row is one restriction, as in the named vector,
#'     and the columns are the coefficients that appear in some restriction. Row names, if given, label the
#'     restrictions in the output.}
#'   \item{A full matrix without column names.}{One column per coefficient, in the order of
#'     `rownames(vcov(object))`.}
#' }
#' The rows of `R` must be linearly independent: a restriction implied by the others must be removed.
#'
#' @param object An `eim` object fitted by [run_em] with `V` or `T`.
#' @param R The restrictions: a character vector of coefficient names, a named numeric vector, or a numeric matrix
#'   with one row per restriction. See the section "Writing R".
#' @param r The right-hand side: one number used for every restriction, or one per restriction. Default `0`.
#' @param estimator `"model"` or `"sandwich"`, passed to [standard_errors].
#' @param vcov Optional matrix \eqn{\mathrm{Var}(\hat\theta)}, in the order of [vcov.eim], used instead of
#'   [standard_errors]. It allows symmetric fits, whose variance [standard_errors] does not compute.
#'
#' @return An object of class `htest` with the statistic `W`, its degrees of freedom, the p-value, the value of each
#'   restriction at the estimate, \eqn{R\hat\theta}, as `estimate`, and \eqn{r} as `null.value`.
#'
#' @seealso [standard_errors], [covariate_impact]
#'
#' @examples
#' sim <- simulate_election(
#'     num_ballots = 60, num_candidates = 3, num_groups = 2,
#'     num_covariates = 1, seed = 1
#' )
#' X <- sim$X
#' colnames(X) <- c("left", "centre", "right")
#' W <- sim$W
#' colnames(W) <- c("young", "old")
#' V <- scale(sim$V)
#' colnames(V) <- "income"
#' fit <- run_em(X = X, W = W, V = V)
#'
#' # The coefficients, named after the columns of X, W and V. "right" is the reference.
#' rownames(vcov(fit))
#'
#' # Coefficient names: does income matter for the vote? (beta[left,income] = beta[centre,income] = 0)
#' linear_hypothesis(fit, c("beta[left,income]", "beta[centre,income]"))
#'
#' # One name and a value: is beta[left,income] equal to -0.2?
#' linear_hypothesis(fit, "beta[left,income]", r = -0.2)
#'
#' # A named vector: does income have the same effect on left and centre?
#' linear_hypothesis(fit, c("beta[left,income]" = 1, "beta[centre,income]" = -1))
#'
#' # A matrix with column names: do the two groups have the same intercepts?
#' R <- matrix(0, nrow = 2, ncol = 4, dimnames = list(
#'     c("left", "centre"),
#'     c("alpha[young,left]", "alpha[old,left]", "alpha[young,centre]", "alpha[old,centre]")
#' ))
#' R["left", c("alpha[young,left]", "alpha[old,left]")] <- c(1, -1)
#' R["centre", c("alpha[young,centre]", "alpha[old,centre]")] <- c(1, -1)
#' R
#' linear_hypothesis(fit, R)
#'
#' # A full matrix, with the sandwich variance: the same test as the named vector above.
#' R_full <- matrix(0, nrow = 1, ncol = nrow(vcov(fit)))
#' R_full[1, match(c("beta[left,income]", "beta[centre,income]"), rownames(vcov(fit)))] <- c(1, -1)
#' linear_hypothesis(fit, R_full, estimator = "sandwich")
#' @export
linear_hypothesis <- function(object, R, r = 0, estimator = c("model", "sandwich"), vcov = NULL) {
    estimator <- match.arg(estimator)
    caller <- "linear_hypothesis"
    input <- .se_inputs(object, caller, allow_symmetric = !is.null(vcov))
    coefficient_names <- .se_theta_names(input)
    theta <- stats::setNames(input$theta[input$free], coefficient_names)

    if (is.null(vcov)) {
        variance <- .standard_errors_core(object, estimator, NULL, FALSE, caller)$vcov
    } else {
        d <- length(theta)
        if (!is.matrix(vcov) || !is.numeric(vcov) || nrow(vcov) != d || ncol(vcov) != d) {
            stop(sprintf("%s: 'vcov' must be a %d x %d numeric matrix, in the order of vcov().", caller, d, d))
        }
        variance <- unname(vcov)
    }

    R <- .restriction_matrix(R, coefficient_names)
    if (qr(R)$rank < nrow(R)) {
        stop(caller, ": the rows of 'R' are linearly dependent; remove the redundant restrictions.")
    }
    if (!is.numeric(r) || any(!is.finite(r)) || !(length(r) %in% c(1L, nrow(R)))) {
        stop(caller, ": 'r' must be one number or one per row of 'R'.")
    }
    r <- rep_len(as.numeric(r), nrow(R))

    test <- if (any(is.na(variance))) {
        warning(caller, ": the variance is not available, so the test is NA.", call. = FALSE)
        list(statistic = NA_real_, df = nrow(R), p_value = NA_real_)
    } else {
        .wald_statistic(unname(R), unname(theta), variance, r, caller)
    }

    labels <- rownames(R)
    if (is.null(labels)) {
        labels <- apply(R, 1L, .restriction_label)
    }
    # R's internal class for hypothesis tests
    structure(list(
        statistic = c(W = test$statistic),
        parameter = c(df = test$df),
        p.value = test$p_value,
        estimate = stats::setNames(drop(R %*% theta), labels),
        null.value = stats::setNames(r, labels),
        alternative = "two.sided",
        method = sprintf("Wald test of R theta = r (%s variance)", if (is.null(vcov)) estimator else "given"),
        data.name = deparse1(substitute(object))
    ), class = "htest")
}
