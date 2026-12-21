# Helpers of the parametric model, where
#
#   p_bgc = exp(eta_bgc) / sum_k exp(eta_bgk),
#   eta_bgc = alpha_gc + sum_a beta_ca v_ba + sum_a gamma_gca t_bga,
#
# with the last candidate as reference. The C code works on one vector theta = (phi_1, ..., phi_{C-1}), where
# phi_c = (alpha_1c..alpha_Gc, beta_c1..beta_cAv, gamma_1c1..gamma_1cAt, ..., gamma_Gc1..gamma_GcAt), so that
# eta_bgc = m_bg' phi_c with m_bg = (e_g, v_b, e_g (x) t_bg).

#' Whether an object has covariates. 
#' Note: We use `[[` to avoid the partial match of `object$T` with `T_agg`.
#' @noRd
.is_parametric <- function(object) {
    !is.null(object$V) || !is.null(object[["T"]])
}

#' Packs alpha `(g x (c-1))`, beta `((c-1) x a)` and gamma `(g x (c-1) x a)` into theta.
#' This is used so we can pass the values to C as a big flat array.
#'
#' The reverse direction uses the same layout with the roles of groups and candidates swapped.
#' @noRd
.pack_theta <- function(alpha, beta, gamma) {
    G <- nrow(alpha)
    At <- dim(gamma)[3]
    unlist(lapply(seq_len(ncol(alpha)), function(c) {
        c(alpha[, c], beta[c, ], if (At > 0L) as.vector(t(matrix(gamma[, c, ], G, At))))
    }), use.names = FALSE)
}

#' Inverse of `.pack_theta()`.
#' @noRd
.unpack_theta <- function(theta, G, C, Av, At) {
    Cm1 <- C - 1L
    phi <- matrix(theta, nrow = G + Av + G * At, ncol = Cm1)
    gamma <- array(0, c(G, Cm1, At))
    if (At > 0L) {
        for (c in seq_len(Cm1)) {
            gamma[, c, ] <- t(matrix(phi[G + Av + seq_len(G * At), c], At, G))
        }
    }
    list(
        alpha = phi[seq_len(G), , drop = FALSE],
        beta = t(phi[G + seq_len(Av), , drop = FALSE]),
        gamma = gamma
    )
}

#' Names of the entries of theta, in the order of `.pack_theta()`.
#' @noRd
.theta_names <- function(groups, candidates, v_names, t_names) {
    unlist(lapply(candidates, function(c) {
        c(
            sprintf("alpha[%s,%s]", groups, c),
            if (length(v_names) > 0L) sprintf("beta[%s,%s]", c, v_names),
            if (length(t_names) > 0L) {
                sprintf(
                    "gamma[%s,%s,%s]", rep(groups, each = length(t_names)), c,
                    rep(t_names, times = length(groups))
                )
            }
        )
    }), use.names = FALSE)
}

#' Labels of a dimension: its names or, without them, a prefix followed by the index.
#' @noRd
.dim_labels <- function(names, n, prefix) {
    if (n == 0L) character(0) else if (is.null(names)) paste0(prefix, seq_len(n)) else names
}

#' Checks the starting values given by the user and returns the initial theta. Missing ones start at zero.
#' @noRd
.initial_theta <- function(alpha_init, beta_init, gamma_init, design, num_candidates, caller) {
    G <- ncol(design$W)
    Cm1 <- as.integer(num_candidates) - 1L
    if (design$At == 0L && !is.null(gamma_init)) {
        stop(caller, ": 'gamma_init' requires 'T'.")
    }
    alpha <- if (is.null(alpha_init)) matrix(0, G, Cm1) else alpha_init
    beta <- if (is.null(beta_init)) matrix(0, Cm1, design$Av) else beta_init
    gamma <- if (is.null(gamma_init)) array(0, c(G, Cm1, design$At)) else gamma_init

    if (!is.matrix(alpha) || !identical(dim(alpha), c(G, Cm1))) {
        stop(caller, ": 'alpha_init' must be a matrix with dimensions (g x (c-1)).")
    }
    if (!is.matrix(beta) || !identical(dim(beta), c(Cm1, design$Av))) {
        stop(caller, ": 'beta_init' must be a matrix with dimensions ((c-1) x a).")
    }
    if (!is.array(gamma) || !identical(dim(gamma), c(G, Cm1, design$At))) {
        stop(caller, ": 'gamma_init' must be an array with dimensions (g x (c-1) x a).")
    }
    theta <- .pack_theta(alpha, beta, gamma)
    if (!is.numeric(theta) || any(!is.finite(theta))) {
        stop(caller, ": the starting values must be finite numbers.")
    }
    as.double(theta)
}

#' Aggregates `T` over macro-groups, weighting each group by its voters in the ballot box.
#'
#' A macro-group without voters in a ballot box gets zero and it does not enter the likelihood.
#'
#' Note: this is only used if `run_em` or `bootstrap` is called with a `group_agg` argument.
#' @noRd
.aggregate_group_covariates <- function(T, W, group_agg) {
    if (is.null(T) || is.null(group_agg)) {
        return(T)
    }
    sizes <- diff(c(0, group_agg))
    groups <- split(seq_len(ncol(W)), rep(seq_along(sizes), sizes))
    aggregated <- array(
        0, c(nrow(W), length(groups), dim(T)[3]),
        dimnames = list(rownames(W), NULL, dimnames(T)[[3]])
    )
    for (j in seq_along(groups)) {
        cols <- groups[[j]]
        voters <- W[, cols, drop = FALSE]
        totals <- rowSums(voters)
        for (a in seq_len(dim(T)[3])) {
            weighted <- rowSums(voters * matrix(T[, cols, a], nrow(W), length(cols)))
            aggregated[, j, a] <- ifelse(totals > 0, weighted / totals, 0)
        }
    }
    aggregated
}

#' Finds the `(g, a)` for which `t_bga` is the same in every ballot box with voters of group `g`.
#'
#' Such a column is collinear with the intercept of the group. Returns a `g x a` logical matrix.
#' @noRd
.constant_t_columns <- function(T, W) {
    if (is.null(T)) {
        return(matrix(FALSE, ncol(W), 0L))
    }
    constant <- matrix(FALSE, ncol(W), dim(T)[3])
    for (a in seq_len(ncol(constant))) {
        for (g in seq_len(nrow(constant))) {
            values <- T[W[, g] > 0, g, a]
            constant[g, a] <- length(values) == 0L ||
                diff(range(values)) <= 1e-12 * max(1, abs(values))
        }
    }
    constant
}

#' The `W`, `V` and `T` the EM works with, for a fitted or to-be-fitted object.
#'
#' Columns of `T` that do not vary within a group are set to zero. Their gradient and their row of the Hessian are then
#' zero, so the damped Newton step leaves `gamma_gca` at its starting value  (it is reported as `NA`).
#'
#' TODO: Evaluate if we should add a warning regarding a constant t column. This is really straightforward. 
#' @noRd
.parametric_design <- function(object) {
    is_aggregated <- !is.null(object$W_agg)
    W <- if (is_aggregated) object$W_agg else object$W
    T <- if (is_aggregated) object[["T_agg"]] else object[["T"]]
    V <- if (is.null(object$V)) matrix(0, nrow(object$X), 0L) else object$V
    constant <- .constant_t_columns(T, W)
    for (a in seq_len(ncol(constant))) {
        T[, constant[, a], a] <- 0
    }
    # Paper notation:
    # Av: Number of ballot-box level covariates
    # At: Number of group-level covariates
    list(W = W, V = V, T = T, constant = constant, Av = ncol(V), At = ncol(constant))
}

#' Stops when a column of `V` and a slice of `T` are the same covariate up to location and scale.
#'
#' Its common effect in `V` would also be reproduced by the effects per group of `T`.
#' @noRd
.check_repeated_covariates <- function(design, caller) {
    if (design$At == 0L || design$Av == 0L) {
        return(invisible(NULL))
    }
    pairs <- which(design$W > 0, arr.ind = TRUE)
    for (a in seq_len(design$At)) {
        t_a <- design$T[cbind(pairs[, 1], pairs[, 2], a)]
        if (stats::sd(t_a) == 0) next
        for (j in seq_len(design$Av)) {
            v_j <- design$V[pairs[, 1], j]
            if (stats::sd(v_j) > 0 && abs(stats::cor(t_a, v_j)) > 1 - 1e-10) {
                stop(
                    caller, ": column ", j, " of 'V' and slice ", a, " of 'T' contain the same covariate. ",
                    "Include it only in 'V' (one effect for all groups) or only in 'T' (one effect per group)."
                )
            }
        }
    }
    invisible(NULL)
}

#' Matrix with rows `m_bg'` for the given `(b, g)` pairs, without the columns of `T` that are not estimated.
#' Recall that the `m_bg` matrix is a matrix with all of the coefficients from the logit.
#' @noRd
.design_matrix <- function(design, pairs) {
    n <- nrow(pairs)
    G <- ncol(design$W)
    At <- design$At
    e_g <- matrix(0, n, G)
    e_g[cbind(seq_len(n), pairs[, 2])] <- 1
    t_block <- matrix(0, n, G * At)
    for (a in seq_len(At)) {
        t_block[cbind(seq_len(n), (pairs[, 2] - 1L) * At + a)] <- design$T[cbind(pairs[, 1], pairs[, 2], a)]
    }
    M <- cbind(e_g, design$V[pairs[, 1], , drop = FALSE], t_block)
    M[, c(rep(TRUE, G + design$Av), !as.vector(t(design$constant))), drop = FALSE]
}

#' Pairs `(b, g)` with `w_bg > 0` and a group size different from the other groups of the ballot box.
#'
#' Two groups of the same size in a ballot box can swap their probabilities there without changing the likelihood.
#' @noRd
.distinguishable_pairs <- function(W) {
    keep <- t(apply(W, 1, function(w) w > 0 & !(w %in% w[duplicated(w)])))
    which(matrix(keep, nrow(W), ncol(W)), arr.ind = TRUE)
}

#' Ranks of the design matrix over every pair with voters and over the distinguishable ones.
#' @noRd
.design_ranks <- function(design) {
    M <- .design_matrix(design, which(unname(design$W) > 0, arr.ind = TRUE))
    M_L <- .design_matrix(design, .distinguishable_pairs(unname(design$W)))
    list(
        columns = ncol(M),
        pairs = nrow(M),
        distinguishable_pairs = nrow(M_L),
        rank_M = qr(M)$rank,
        rank_M_L = if (nrow(M_L) > 0L) qr(M_L)$rank else 0L
    )
}

#' Checks the covariates before the estimation and warns when the parameters may not be identified.
#' @noRd
.validate_design <- function(design, caller) {
    .check_repeated_covariates(design, caller)
    if (any(design$constant)) {
        where <- which(design$constant, arr.ind = TRUE, useNames = FALSE)
        warning(
            caller, ": 'T' does not vary across ballot boxes for ",
            paste(sprintf("group %d, covariate %d", where[, 1], where[, 2]), collapse = "; "),
            ". Its effect cannot be separated from 'alpha', so it is not estimated and 'gamma' is NA there.",
            call. = FALSE
        )
    }
    ranks <- .design_ranks(design)
    if (ranks$rank_M < ranks$columns) {
        warning(
            caller, ": the covariates are collinear (rank ", ranks$rank_M, " for ", ranks$columns,
            " coefficients per candidate), so the coefficients are not unique. See ?check_identification.",
            call. = FALSE
        )
    } else if (ranks$rank_M_L < ranks$columns) {
        warning(
            caller, ": the coefficients may not be identified, because too many ballot boxes have groups of the same ",
            "size (rank ", ranks$rank_M_L, " for ", ranks$columns,
            " coefficients per candidate). See ?check_identification.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

#' Splits theta into `alpha`, `beta` and `gamma`, with names.
#'
#' `beta` is NULL without `V` and `gamma` is NULL without `T`. The entries of `gamma` that are not estimated are NA. With
#' `reverse`, the rows are the candidates and the last group is the reference.
#' @noRd
.named_coefficients <- function(theta, design, X, reverse = FALSE) {
    labels <- list(colnames(design$W), colnames(X))
    sizes <- c(ncol(design$W), ncol(X))
    if (reverse) {
        labels <- rev(labels)
        sizes <- rev(sizes)
    }
    kept <- labels[[2]][-sizes[2]]
    parts <- .unpack_theta(theta, sizes[1], sizes[2], design$Av, design$At)

    dimnames(parts$alpha) <- list(labels[[1]], kept)
    if (design$Av > 0L) {
        dimnames(parts$beta) <- list(kept, colnames(design$V))
    } else {
        parts["beta"] <- list(NULL)
    }
    if (design$At > 0L) {
        for (a in seq_len(design$At)) {
            if (reverse) {
                parts$gamma[, design$constant[-sizes[2], a], a] <- NA_real_
            } else {
                parts$gamma[design$constant[, a], , a] <- NA_real_
            }
        }
        dimnames(parts$gamma) <- list(labels[[1]], kept, dimnames(design$T)[[3]])
    } else {
        parts["gamma"] <- list(NULL)
    }
    parts
}

#' Checks if the parameters of a parametric model are identified
#'
#' The logit of candidate `c` for group `g` in ballot box `b` is linear in the coefficients `alpha`, `beta` and `gamma`.
#' This function computes the rank of the matrix of that linear model, which has one row per ballot box and group with
#' voters and one column per coefficient of a candidate. [run_em] and [bootstrap] run the same check and warn when it
#' fails.
#'
#' @param object An [eim] object with `V` or `T`.
#'
#' @details
#' If the matrix does not have full column rank, the covariates are collinear, either among themselves or with the group
#' effects, and different coefficients give the same probabilities.
#'
#' Two groups with the same number of voters in a ballot box can swap their probabilities there without changing the
#' likelihood. The second check therefore uses only the rows of the groups whose size differs from that of every other
#' group in the ballot box. If that matrix has full column rank, the likelihood identifies the coefficients.
#'
#' The covariates in `T` that do not vary across ballot boxes for a group are left out, since their effect cannot be
#' separated from `alpha`.
#'
#' @return A list with
#' \describe{
#'   \item{columns}{The number of coefficients per candidate.}
#'   \item{pairs}{The number of pairs of ballot box and group with voters.}
#'   \item{distinguishable_pairs}{The number of those pairs whose group size is not repeated in the ballot box.}
#'   \item{rank_M}{The rank over every pair with voters.}
#'   \item{rank_M_L}{The rank over the distinguishable pairs.}
#'   \item{concave}{`TRUE` if `rank_M` equals `columns`: the M-step has a single solution.}
#'   \item{identified}{`TRUE` if `rank_M_L` equals `columns`.}
#' }
#'
#' @seealso [run_em]
#'
#' @examples
#' sim <- simulate_election(
#'     num_ballots = 30, num_candidates = 2, num_groups = 2,
#'     num_covariates = 1, num_districts = 3, seed = 1
#' )
#' check_identification(sim)$identified
#' @export
check_identification <- function(object) {
    if (!inherits(object, "eim")) {
        stop("check_identification: The object must be initialized with the eim() function.")
    }
    if (!.is_parametric(object)) {
        stop("check_identification: This function requires an object with 'V' or 'T'.")
    }
    ranks <- .design_ranks(.parametric_design(object))
    ranks$concave <- ranks$rank_M == ranks$columns
    ranks$identified <- ranks$rank_M_L == ranks$columns
    ranks
}
