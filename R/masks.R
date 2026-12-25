# Masks of the parametric model: which coefficients are estimated and which candidate is the reference.
#
# `beta_mask` (c x a) and `gamma_mask` (g x c x a) have the shape of `beta` and `gamma`, but with every candidate. TRUE is
# an estimated coefficient and FALSE one fixed at zero. The reference is the candidate with every entry FALSE. In both
# masks, the candidates are the dimension before the last one.

#' Labels of the dimensions of each mask, NULL for the ones that do not apply.
#' @noRd
.mask_labels <- function(object) {
    V <- object[["V"]]
    T <- object[["T"]]
    candidates <- .dim_labels(colnames(object$X), ncol(object$X), "c")
    list(
        beta_mask = if (!is.null(V)) list(candidates, .dim_labels(colnames(V), ncol(V), "v")),
        gamma_mask = if (!is.null(T)) {
            list(
                .dim_labels(colnames(object$W), ncol(object$W), "g"), candidates,
                .dim_labels(dimnames(T)[[3]], dim(T)[3], "t")
            )
        }
    )
}

#' Mask that estimates every coefficient, with the last candidate as reference unless told otherwise.
#' @noRd
.default_mask <- function(labels, reference = NULL) {
    mask <- array(TRUE, lengths(labels), labels)
    candidate <- slice.index(mask, length(labels) - 1L)
    mask[candidate == (if (is.null(reference)) max(candidate) else reference)] <- FALSE
    mask
}

#' Reference of a mask that only chooses it: one candidate is FALSE in every entry and the others are TRUE. Zero if the
#' mask fixes any other coefficient.
#' @noRd
.unrestricted_reference <- function(mask) {
    if (!is.logical(mask) || !(length(dim(mask)) %in% 2:3) || anyNA(mask)) {
        return(0L)
    }
    some <- unname(apply(mask, length(dim(mask)) - 1L, any))
    every <- unname(apply(mask, length(dim(mask)) - 1L, all))
    if (sum(!some) == 1L && identical(some, every)) which(!some) else 0L
}

#' Whether a mask estimates every coefficient with the last candidate as reference, whatever its names.
#' @noRd
.is_default_mask <- function(mask) {
    reference <- .unrestricted_reference(mask)
    reference > 0L && reference == dim(mask)[length(dim(mask)) - 1L]
}

#' Checks a mask given by the user and returns it with all its dimensions, in the order of `labels`.
#'
#' A `(c x a)` matrix is also accepted as `gamma_mask`, and then it is the same for every group. The dimensions with
#' names are matched by name and the others by position.
#' @noRd
.normalize_mask <- function(mask, labels, name, caller) {
    if (is.numeric(mask) && all(mask %in% c(0, 1))) {
        storage.mode(mask) <- "logical"
    }
    if (!is.logical(mask) || anyNA(mask)) {
        stop(caller, ": '", name, "' must have only TRUE (estimated) or FALSE (fixed at zero).")
    }
    sizes <- unname(lengths(labels))
    if (length(sizes) == 3L && identical(dim(mask), sizes[-1L])) {
        names_ca <- if (is.null(dimnames(mask))) list(NULL, NULL) else unname(dimnames(mask))
        mask <- aperm(array(mask, c(sizes[-1L], sizes[1L]), c(names_ca, list(NULL))), c(3L, 1L, 2L))
    }
    if (!identical(dim(mask), sizes)) {
        stop(
            caller, ": '", name, "' must have dimensions ",
            if (length(sizes) == 3L) "(g x c x a) or (c x a)" else "(c x a)",
            ", with every candidate, including the reference: ", paste(sizes, collapse = " x "), "."
        )
    }
    positions <- lapply(seq_along(labels), function(k) {
        given <- dimnames(mask)[[k]]
        if (is.null(given) || identical(given, labels[[k]])) {
            return(seq_len(sizes[k]))
        }
        if (anyDuplicated(given) || !setequal(given, labels[[k]])) {
            stop(
                caller, ": the names of dimension ", k, " of '", name, "' (", paste(given, collapse = ", "),
                ") must be ", paste(labels[[k]], collapse = ", "), "."
            )
        }
        match(labels[[k]], given)
    })
    array(do.call(`[`, c(list(mask), positions, drop = FALSE)), sizes, labels)
}

#' Candidates with every entry FALSE in a mask, which can be the reference.
#' @noRd
.mask_references <- function(mask, name, caller) {
    references <- which(!apply(mask, length(dim(mask)) - 1L, any))
    if (length(references) == 0L) {
        stop(
            caller, ": '", name, "' needs a reference candidate, with every entry FALSE. Only the differences with a ",
            "reference are identified."
        )
    }
    references
}

#' Stores in the object the masks given as arguments and completes them.
#'
#' If only one is given and the other has no restrictions, the other takes its reference, since a mask without
#' restrictions gives the same model with any reference.
#' @noRd
.set_masks <- function(object, beta_mask, gamma_mask, caller) {
    given <- Filter(Negate(is.null), list(beta_mask = beta_mask, gamma_mask = gamma_mask))
    labels <- .mask_labels(object)
    for (name in names(given)) {
        if (is.null(labels[[name]])) {
            stop(caller, ": '", name, "' requires '", if (name == "beta_mask") "V" else "T", "'.")
        }
        object[[name]] <- .normalize_mask(given[[name]], labels[[name]], name, caller)
    }
    other <- setdiff(names(labels), names(given))
    if (length(other) == 1L && .unrestricted_reference(object[[other]]) > 0L) {
        object[[other]] <- NULL
    }
    .complete_masks(object, caller)
}

#' Leaves in the object one mask per kind of covariate, both with the same reference candidate.
#'
#' A default mask is built again, since the names or the number of candidates and covariates may have changed. A mask that
#' is missing takes the reference of the other.
#' @noRd
.complete_masks <- function(object, caller) {
    labels <- .mask_labels(object)
    references <- list()
    for (name in names(labels)) {
        mask <- object[[name]]
        if (is.null(labels[[name]])) {
            if (!is.null(mask) && !.is_default_mask(mask)) {
                stop(caller, ": '", name, "' requires '", if (name == "beta_mask") "V" else "T", "'.")
            }
            object[[name]] <- NULL
        } else if (!is.null(mask)) {
            object[[name]] <- if (.is_default_mask(mask)) {
                .default_mask(labels[[name]])
            } else {
                .normalize_mask(mask, labels[[name]], name, caller)
            }
            references[[name]] <- .mask_references(object[[name]], name, caller)
        }
    }

    for (name in names(labels)) {
        if (!is.null(labels[[name]]) && is.null(object[[name]])) {
            reference <- if (length(references) > 0L) max(unlist(references)) else NULL
            object[[name]] <- .default_mask(labels[[name]], reference)
        }
    }

    if (length(references) == 2L && length(intersect(references[[1]], references[[2]])) == 0L) {
        candidates <- labels$beta_mask[[1]]
        stop(
            caller, ": 'beta_mask' and 'gamma_mask' must have the same reference candidate, with every entry FALSE. It is ",
            paste(candidates[references$beta_mask], collapse = " or "), " in 'beta_mask' and ",
            paste(candidates[references$gamma_mask], collapse = " or "), " in 'gamma_mask'."
        )
    }
    object
}

#' Position of the reference candidate of an object with its masks completed.
#'
#' If several candidates have every entry FALSE, the last one is the reference and the others keep only their `alpha`.
#' Choosing another of them gives the same model.
#' @noRd
.reference_candidate <- function(object) {
    masks <- Filter(Negate(is.null), unclass(object)[c("beta_mask", "gamma_mask")])
    max(Reduce(intersect, lapply(masks, .mask_references)))
}

#' Mask of the macro-groups. The groups that are merged must have the same one.
#' @noRd
.aggregate_gamma_mask <- function(mask, group_agg, caller) {
    first <- c(1L, group_agg[-length(group_agg)] + 1L)
    macro_group <- rep(seq_along(group_agg), diff(c(0, group_agg)))
    aggregated <- mask[first, , , drop = FALSE]
    if (any(mask[seq_along(macro_group), , ] != aggregated[macro_group, , ])) {
        stop(caller, ": 'gamma_mask' must be the same for the groups that 'group_agg' merges.")
    }
    dimnames(aggregated)[1] <- list(NULL)
    aggregated
}

#' Stops when the masks changed after the fit, since they no longer describe its coefficients.
#' @noRd
.check_fitted_masks <- function(object, caller) {
    current <- unclass(.complete_masks(object, caller))
    for (name in names(object[["fitted_masks"]])) {
        if (!identical(unname(object[["fitted_masks"]][[name]]), unname(current[[name]]))) {
            stop(caller, ": '", name, "' changed after the fit. Run run_em() again.")
        }
    }
    invisible(NULL)
}

#' The symmetric fits only support the default masks: in their reverse direction the groups are the ones with a reference.
#' @noRd
.check_symmetric_masks <- function(design, symmetric, caller) {
    if (isTRUE(symmetric) && !design$default_masks) {
        stop(
            caller, ": a symmetric fit estimates every coefficient, with the last candidate as reference. Use ",
            "symmetric = FALSE with 'beta_mask' or 'gamma_mask'."
        )
    }
}
