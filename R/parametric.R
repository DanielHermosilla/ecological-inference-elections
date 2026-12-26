# Helpers of the parametric model, where
#
#   p_bgc = exp(eta_bgc) / sum_k exp(eta_bgk),
#   eta_bgc = alpha_gc + sum_a beta_ca v_ba + sum_a gamma_gca t_bga,
#
# with the last candidate as reference. The C code works on one vector theta = (phi_1, ..., phi_{C-1}), where
# phi_c = (alpha_1c..alpha_Gc, beta_c1..beta_cAv, gamma_1c1..gamma_1cAt, ..., gamma_Gc1..gamma_GcAt), so that
# eta_bgc = m_bg' phi_c with m_bg = (e_g, v_b, e_g (x) t_bg). If the masks choose another reference (see masks.R),
# `.parametric_design()` moves that candidate to the end of X and the results return to the original order.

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

#' Positions followed by their names, if there are any, for the messages.
#' @noRd
.numbered_name <- function(index, names) {
    if (is.null(names)) index else sprintf("%d (%s)", index, names[index])
}

#' Starting `alpha`, `(g x (c-1))`, whose probabilities are the ones of `initial_prob` when `beta` and `gamma` are zero.
#' @noRd
.initial_alpha <- function(initial_prob, X, W, caller) {
    if (is.matrix(initial_prob)) {
        if (!identical(dim(initial_prob), c(ncol(W), ncol(X)))) {
            stop(caller, ": 'initial_prob' must be a matrix with dimensions (g x c).")
        }
        if (!is.numeric(initial_prob) || any(!is.finite(initial_prob)) || any(initial_prob < 0) ||
            any(abs(rowSums(initial_prob) - 1) > 0.01)) {
            stop(caller, ": the rows of 'initial_prob' must be probabilities that add up to one.")
        }
        # A probability of zero has no finite logarithm
        prob <- pmax(initial_prob, 1e-10)
        return(unname(log(prob[, -ncol(prob), drop = FALSE] / prob[, ncol(prob)])))
    }
    options <- c("group_proportional", "proportional", "uniform", "random")
    if (!is.character(initial_prob) || length(initial_prob) != 1L || !initial_prob %in% options) {
        stop(
            caller, ": with covariates, 'initial_prob' must be a (g x c) matrix or one of: ",
            paste(options, collapse = ", "), "."
        )
    }
    initialAlpha(as.matrix(X), as.matrix(W), initial_prob)
}

#' Checks the starting values given by the user and returns the initial theta. Without `alpha_init`, `alpha` comes from
#' `initial_prob`. Without `beta_init` or `gamma_init`, they are zero.
#' @noRd
.initial_theta <- function(alpha_init, beta_init, gamma_init, initial_prob, design, caller) {
    G <- ncol(design$W)
    Cm1 <- ncol(design$X) - 1L
    if (design$At == 0L && !is.null(gamma_init)) {
        stop(caller, ": 'gamma_init' requires 'T'.")
    }
    alpha <- if (!is.null(alpha_init)) {
        alpha_init
    } else {
        # The columns of `design$X` have the reference candidate last
        if (is.matrix(initial_prob) && ncol(initial_prob) == Cm1 + 1L) {
            initial_prob <- initial_prob[, order(design$original_order), drop = FALSE]
        }
        .initial_alpha(initial_prob, design$X, design$W, caller)
    }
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
    if (any(beta[!design$beta_mask] != 0) || any(gamma[!design$gamma_mask] != 0)) {
        stop(caller, ": the starting values must be zero for the coefficients that the masks fix at zero.")
    }
    as.double(theta)
}

#' Initial theta of the reverse direction, where the candidates are the rows and the last group is the reference.
#'
#' A matrix in `initial_prob` is turned into the probabilities of the groups given the candidates.
#' @noRd
.initial_theta_inv <- function(initial_prob, design, caller) {
    if (is.matrix(initial_prob)) {
        voters <- initial_prob[, order(design$original_order), drop = FALSE] * colSums(design$W)
        # The floor is for the candidates that no group votes for
        initial_prob <- t(voters + 1e-10) / colSums(voters + 1e-10)
    }
    alpha <- .initial_alpha(initial_prob, design$W, design$X, caller)
    C <- nrow(alpha)
    Gm1 <- ncol(alpha)
    .pack_theta(alpha, matrix(0, Gm1, design$Av), array(0, c(C, Gm1, design$At)))
}

#' Moves the columns of `V` selected by `V_by_group` to `T`, repeating each one over the groups.
#'
#' The model has one effect per group for them, instead of a common one: they are covariates of the groups with
#' `t_bga = v_ba` for every `g`. The moved covariates go after the ones already in `T`. All of them get names, so that
#' the covariates without one keep the number of their original column (`v2` in `gamma` is the second column of `V`).
#' @noRd
.move_to_groups <- function(object, V_by_group, caller) {
    if (length(V_by_group) == 0L) {
        return(object)
    }
    V <- object[["V"]]
    if (is.null(V)) {
        stop(caller, ": 'V_by_group' requires 'V'.")
    }
    .validate_eim(object$X, object$W, V)
    moved <- .select_covariates(V_by_group, V, dimnames(object[["T"]])[[3]], caller)
    if (length(moved) == 0L) {
        return(object)
    }

    B <- nrow(V)
    G <- ncol(object$W)
    colnames(V) <- .dim_labels(colnames(V), ncol(V), "v")
    previous <- object[["T"]]
    At <- if (is.null(previous)) 0L else dim(previous)[3]
    # Each column is repeated G times in a row, since the array is filled by ballot box, then group, then covariate
    values <- c(previous, V[, rep(moved, each = G)])
    names <- c(.dim_labels(dimnames(previous)[[3]], At, "t"), colnames(V)[moved])
    # The masks of the object go with the covariates. In gamma_mask, (g x c x a) is filled in the same way.
    if (!is.null(object[["beta_mask"]]) || !is.null(object[["gamma_mask"]])) {
        object <- .complete_masks(object, caller)
        mask <- unname(object[["beta_mask"]])
        object[["gamma_mask"]] <- array(
            c(object[["gamma_mask"]], mask[rep(seq_len(nrow(mask)), each = G), moved]),
            c(G, nrow(mask), At + length(moved))
        )
        object[["beta_mask"]] <- if (length(moved) < ncol(V)) mask[, -moved, drop = FALSE]
    }
    object[["T"]] <- array(
        values, c(B, G, At + length(moved)),
        dimnames = list(rownames(object$W), colnames(object$W), make.unique(names))
    )
    object["V"] <- if (length(moved) < ncol(V)) list(V[, -moved, drop = FALSE]) else NULL
    object
}

#' Positions of the columns of `V` selected by name, by number or with a logical vector.
#' @noRd
.select_covariates <- function(selection, V, t_names, caller) {
    available <- seq_len(ncol(V))
    if (is.character(selection)) {
        if (is.null(colnames(V))) {
            stop(caller, ": 'V_by_group' has names, but the columns of 'V' do not. Use their numbers instead.")
        }
        unknown <- setdiff(selection, colnames(V))
        if (length(unknown) > 0L) {
            stop(
                caller, ": 'V_by_group' names columns that are not in 'V': ", paste(unknown, collapse = ", "), ".",
                if (any(unknown %in% t_names)) " The ones in 'T' already have an effect per group."
            )
        }
        return(which(colnames(V) %in% selection))
    }
    if (is.logical(selection) && length(selection) %in% c(1L, ncol(V)) && !anyNA(selection)) {
        return(available[selection])
    }
    if (is.numeric(selection) && all(selection %in% available)) {
        return(sort(unique(as.integer(selection))))
    }
    stop(
        caller, ": 'V_by_group' must select columns of 'V' by name, by number (from 1 to ", ncol(V),
        ") or with TRUE for all of them."
    )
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
#' The candidates of `X`, `candidates`, `beta_mask`, `gamma_mask` and `free` have the reference at the end.
#' `original_order` undoes it.
#'
#' TODO: Evaluate if we should add a warning regarding a constant t column. This is really straightforward. 
#' @noRd
.parametric_design <- function(object, caller = "run_em") {
    object <- .complete_masks(object, caller)
    is_aggregated <- !is.null(object$W_agg)
    W <- if (is_aggregated) object$W_agg else object$W
    T <- if (is_aggregated) object[["T_agg"]] else object[["T"]]
    V <- if (is.null(object$V)) matrix(0, nrow(object$X), 0L) else object$V
    constant <- .constant_t_columns(T, W)
    for (a in seq_len(ncol(constant))) {
        T[, constant[, a], a] <- 0
    }

    # The reference candidate goes last. Without a mask that changes it, the order does not change.
    G <- ncol(W)
    C <- ncol(object$X)
    reference <- .reference_candidate(object)
    order <- c(seq_len(C)[-reference], reference)
    estimated <- order[-C]
    beta_mask <- object[["beta_mask"]]
    beta_mask <- if (is.null(beta_mask)) matrix(TRUE, C - 1L, 0L) else beta_mask[estimated, , drop = FALSE]
    gamma_mask <- object[["gamma_mask"]]
    if (is.null(gamma_mask)) {
        gamma_mask <- array(TRUE, c(G, C - 1L, 0L))
    } else {
        if (is_aggregated) gamma_mask <- .aggregate_gamma_mask(gamma_mask, object$group_agg, caller)
        gamma_mask <- gamma_mask[, estimated, , drop = FALSE]
    }
    varies <- aperm(array(!constant, c(G, ncol(constant), C - 1L)), c(1L, 3L, 2L))

    # Paper notation:
    # Av: Number of ballot-box level covariates
    # At: Number of group-level covariates
    list(
        X = object$X[, order, drop = FALSE], W = W, V = V, T = T, constant = constant, Av = ncol(V), At = ncol(constant),
        reference = reference,
        original_order = order(order),
        candidates = .dim_labels(colnames(object$X), C, "c")[order],
        beta_mask = beta_mask,
        gamma_mask = gamma_mask,
        # In the order of theta
        free = as.logical(.pack_theta(matrix(TRUE, G, C - 1L), beta_mask, gamma_mask & varies)),
        default_masks = reference == C && all(beta_mask) && all(gamma_mask)
    )
}

#' Stops when a column of `V` and a slice of `T` are the same covariate up to location and scale.
#'
#' Its common effect in `V` would also be reproduced by the effects per group of `T`. That does not happen if, for every
#' candidate, the masks fix the common effect or the one of some group.
#' @noRd
.check_repeated_covariates <- function(design, caller) {
    if (design$At == 0L || design$Av == 0L) {
        return(invisible(NULL))
    }
    pairs <- which(design$W > 0, arr.ind = TRUE)
    for (a in seq_len(design$At)) {
        t_a <- design$T[cbind(pairs[, 1], pairs[, 2], a)]
        if (stats::sd(t_a) == 0) next
        in_every_group <- apply(design$gamma_mask[, , a, drop = FALSE] | design$constant[, a], 2L, all)
        for (j in seq_len(design$Av)) {
            if (!any(in_every_group & design$beta_mask[, j])) next
            v_j <- design$V[pairs[, 1], j]
            if (stats::sd(v_j) > 0 && abs(stats::cor(t_a, v_j)) > 1 - 1e-10) {
                stop(
                    caller, ": column ", .numbered_name(j, colnames(design$V)), " of 'V' and slice ",
                    .numbered_name(a, dimnames(design$T)[[3]]), " of 'T' contain the same covariate. Include it only ",
                    "in 'V' (one effect for all groups) or only in 'T' or 'V_by_group' (one effect per group)."
                )
            }
        }
    }
    invisible(NULL)
}

#' Matrix with rows `m_bg'` for the given `(b, g)` pairs.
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
    cbind(e_g, design$V[pairs[, 1], , drop = FALSE], t_block)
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
#'
#' Only the columns of the estimated coefficients count. The masks can make them different for each candidate, and then
#' the result is the one of the candidate with the worst condition.
#' @noRd
.design_ranks <- function(design) {
    M <- .design_matrix(design, which(unname(design$W) > 0, arr.ind = TRUE))
    M_L <- .design_matrix(design, .distinguishable_pairs(unname(design$W)))
    free <- matrix(design$free, ncol = length(design$candidates) - 1L)
    ranks <- lapply(which(!duplicated(t(free))), function(c) {
        keep <- free[, c]
        list(
            candidate = design$candidates[c],
            columns = sum(keep),
            pairs = nrow(M),
            distinguishable_pairs = nrow(M_L),
            rank_M = qr(M[, keep, drop = FALSE])$rank,
            rank_M_L = if (nrow(M_L) > 0L) qr(M_L[, keep, drop = FALSE])$rank else 0L
        )
    })
    severity <- vapply(ranks, function(r) (r$rank_M < r$columns) * 2 + (r$rank_M_L < r$columns), numeric(1))
    ranks[[which.max(severity)]]
}

#' Checks the covariates before the estimation and warns when the parameters may not be identified.
#' @noRd
.validate_design <- function(design, caller) {
    .check_repeated_covariates(design, caller)
    not_estimated <- design$constant & apply(design$gamma_mask, c(1L, 3L), any)
    if (any(not_estimated)) {
        where <- which(unname(not_estimated), arr.ind = TRUE, useNames = FALSE)
        warning(
            caller, ": 'T' does not vary across ballot boxes for ",
            paste(sprintf(
                "group %s, covariate %s", .numbered_name(where[, 1], colnames(design$W)),
                .numbered_name(where[, 2], dimnames(design$T)[[3]])
            ), collapse = "; "),
            ". Its effect cannot be separated from 'alpha', so it is not estimated and 'gamma' is NA there.",
            call. = FALSE
        )
    }
    ranks <- .design_ranks(design)
    of_whom <- if (design$default_masks) "coefficients per candidate" else paste("coefficients of candidate", ranks$candidate)
    if (ranks$rank_M < ranks$columns) {
        warning(
            caller, ": the covariates are collinear, among themselves or with the group effects (rank ", ranks$rank_M,
            " for ", ranks$columns, " ", of_whom, "). Different coefficients give the same probabilities, ",
            "so the probabilities can be used but the coefficients should not be interpreted.",
            call. = FALSE
        )
    } else if (ranks$rank_M_L < ranks$columns) {
        warning(
            caller, ": the coefficients may not be identified, because too many ballot boxes have groups of the same ",
            "size, which can swap their probabilities without changing the likelihood (rank ", ranks$rank_M_L,
            " for ", ranks$columns, " ", of_whom, " over the groups whose size is not repeated).",
            call. = FALSE
        )
    }
    invisible(NULL)
}

#' Splits theta into `alpha`, `beta` and `gamma`, with names.
#'
#' `beta` is NULL without `V` and `gamma` is NULL without `T`. The entries of `gamma` whose covariate does not vary are
#' NA. With `reverse`, the rows are the candidates and the last group is the reference. If the reference is not the last
#' candidate, the others get names even when `X` has none.
#' @noRd
.named_coefficients <- function(theta, design, reverse = FALSE) {
    candidates <- colnames(design$X)
    if (is.null(candidates) && design$reference < ncol(design$X)) {
        candidates <- design$candidates
    }
    labels <- list(colnames(design$W), candidates)
    sizes <- c(ncol(design$W), ncol(design$X))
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
                parts$gamma[, , a][design$constant[, a] & design$gamma_mask[, , a]] <- NA_real_
            }
        }
        dimnames(parts$gamma) <- list(labels[[1]], kept, dimnames(design$T)[[3]])
    } else {
        parts["gamma"] <- list(NULL)
    }
    parts
}

#' Rank conditions of the covariates, for the tests and for diagnosing a fit.
#'
#' The logit is linear in the coefficients, with design matrix `M`: one row `m_bg'` per pair `(b, g)` with voters and
#' one column per coefficient of a candidate. If `M` does not have full column rank, the covariates are collinear, among
#' themselves or with the group effects, and the M-step has no unique solution (`concave` is FALSE). Two groups with the
#' same number of voters in a ballot box can swap their probabilities there without changing the likelihood, so the
#' second rank uses only the rows of groups whose size is not repeated in the ballot box (`M_L`). If it is full, the
#' likelihood identifies the coefficients (`identified`). Columns of `T` that do not vary within a group are left out.
#' `.validate_design()` turns both conditions into warnings.
#' @noRd
.check_identification <- function(object) {
    if (!inherits(object, "eim")) {
        stop("The object must be initialized with the eim() function.")
    }
    if (!.is_parametric(object)) {
        stop("The identification check requires an object with 'V' or 'T'.")
    }
    ranks <- .design_ranks(.parametric_design(object))
    ranks$concave <- ranks$rank_M == ranks$columns
    ranks$identified <- ranks$rank_M_L == ranks$columns
    ranks
}
