#' Simulate an Election
#'
#' @description
#' This function simulates an election by creating matrices representing candidate votes `(X)` and voters' demographic group `(W)` across a specified number of ballot-boxes. It either (i) receives as input or (ii) generates a probability matrix `(prob)`, indicating how likely each demographic group is to vote for each candidate.
#'
#' It can also simulate an election with covariates, where the probabilities change across ballot boxes: set `num_covariates` to generate the covariates of each ballot box `(V)`, `num_group_covariates` to generate the covariates of each group in each ballot box `(T)`, or both. See **Simulating covariates**.
#'
#' By default, the number of voters per ballot box `(ballot_voters)` is set to a vector of 100 with
#' length `num_ballots`. You can optionally override this by providing a custom vector.
#'
#' Optional parameters are available to control the distribution of votes:
#' \itemize{
#'   \item \strong{`group_proportions`}: A vector of length `num_groups` specifying
#'         the overall proportion of each demographic group. Entries must sum to one and be non-negative.
#'   \item \strong{`prob`}: A user-supplied probability matrix of dimension
#'         (`num_groups` \eqn{\times} `num_candidates`). If provided, this matrix is used directly. Otherwise, voting probabilities for each group are drawn from a Dirichlet distribution.
#' }
#'
#' @param num_ballots
#'   Number of ballot boxes (`b`).
#'
#' @param num_candidates
#'   Number of candidates (`c`).
#'
#' @param num_groups
#'   Number of demographic groups (`g`).
#'
#' @param ballot_voters
#'   A vector of length `num_ballots` representing the number of voters per ballot
#'   box, or one number if it is the same for all. Defaults to `rep(100, num_ballots)`.
#'
#' @param lambda
#' A numeric value between 0 and 1 that represents the fraction of voters that are randomly assigned to ballot-boxes. The remaining voters are assigned sequentially according to their demographic group.
#'   - `lambda = 0`: The assignment of voters to ballot-boxes is fully sequential in terms of their demographic group. This leads to a **high heterogeneity** of the voters' groups across ballot-boxes.
#'   - `lambda = 1`: The assignment of voters to ballot-boxes is fully random. This leads to a **low heterogeneity** of the voters' group across ballot-boxes.
#'
#'  Default value is set to `0.5`. See **Shuffling Mechanism** for more details.
#'
#' @param seed
#'   If provided, overrides the current global seed. Defaults to `NULL`.
#'
#' @param group_proportions
#'   Optional. A vector of length `num_groups` that indicates the fraction of voters that belong to each group. Default is that all groups are of the same size.
#'
#' @param prob
#'   Optional. A user-supplied probability matrix of dimension `(g x c)`.
#'   If provided, this matrix is used as the underlying voting probability distribution. If not supplied, each row is sampled from a Dirichlet distribution with each parameter set to one. It cannot be used with covariates, whose probabilities come from the coefficients.
#'
#' @param num_covariates
#'   Optional. Number of covariates of each ballot box, the columns of `V`. Each one has the same effect on all the groups. Defaults to `0`.
#'
#' @param num_group_covariates
#'   Optional. Number of covariates of each group in each ballot box, the third dimension of `T`. Each one has a different effect for each group. Defaults to `0`.
#'
#' @param kappa
#'   A non-negative number with the strength of the covariates: the standard deviation that all of them together add to the linear predictor. With `kappa = 0` they have no effect. Only used with covariates. Defaults to `0.5`.
#'
#' @section Shuffling Mechanism:
#' Without loss of generality, consider an order relation of groups and ballot-boxes. The shuffling step is controlled by the `lambda` parameter and operates as follows:
#'
#' 1. **Initial Assignment**: Voters are assigned to each ballot-box sequentially according to their demographic
#' group. More specifically, the first ballot-boxes receive voters from the first group. Then, the next ballot-boxes receive voters from the second group. This continues until all voters have been assigned. Note that most ballot-boxes will contain voters from a single group (as long as the number of ballot-boxes exceeds the number of groups).
#'
#' 2. **Shuffling**: A fraction `lambda` of voters who have already been assigned is selected at random. Then, the ballot-box assignment of this sample is shuffled. Hence, different `lambda` values are interpreted as follows:
#'
#' 	- `lambda = 0` means no one is shuffled (the initial assignment remains).
#' 	- `lambda = 1` means all individuals are shuffled.
#' 	- Intermediate values like `lambda = 0.5` shuffle half the voters.
#'
#' Using a high level of `lambda` (greater than 0.7) is not recommended, as this could make identification of the voting probabilities difficult. This is because higher values of lambda induce similar ballot-boxes in terms of voters' group.
#'
#' @section Simulating covariates:
#' With covariates, the votes follow the model of [run_em]. The probability that a voter of group \eqn{g} in ballot box \eqn{b} votes for candidate \eqn{c} is proportional to \eqn{\exp(\eta_{bgc})}, with
#' \deqn{\eta_{bgc}=\alpha_{gc}+\sum_{a}\beta_{ca}v_{ba}+\sum_{a}\gamma_{gca}t_{bga}}
#' and \eqn{\eta_{bgC}=0} for the last candidate. Each part is drawn independently:
#'
#' - The covariates \eqn{v_{ba}} and \eqn{t_{bga}} are standard normal, with one value per ballot box and per group in each ballot box, respectively.
#' - The intercepts \eqn{\alpha_{gc}} are standard normal.
#' - The effects \eqn{\beta_{ca}} and \eqn{\gamma_{gca}} are normal with mean zero and variance \eqn{\kappa^2/A}, where \eqn{A} is `num_covariates + num_group_covariates`. The covariates then add a variance close to \eqn{\kappa^2} to \eqn{\eta_{bgc}} whatever their number, so `kappa` measures how strong they are and \eqn{A} how many share that strength.
#'
#' The coefficients are drawn first. With the same `seed` and number of groups, candidates and covariates, changing `kappa` rescales the same effects, and changing the ballot boxes keeps the coefficients.
#'
#' @return An eim object. Without covariates it contains:
#' \describe{
#'   \item{\code{X}}{A \code{(b x c)} matrix with candidates' votes for each ballot box.}
#'   \item{\code{W}}{A \code{(b x g)} matrix with voters' groups for each ballot-box.}
#'   \item{\code{real_prob}}{A \code{(g x c)} matrix with the probability that a voter from each group votes for each candidate. If prob is provided, it would equal such probability.}
#'   \item{\code{outcome}}{A \code{(g x c x b)} array with the number of votes for each candidate in each ballot box, broken down by group.}
#' }
#'
#' With covariates, `real_prob` is instead a \code{(g x c x b)} array with the probabilities of each ballot box, and the object also contains:
#' \describe{
#'   \item{\code{V}}{A \code{(b x a)} matrix with the covariates of each ballot box, if `num_covariates` is not zero.}
#'   \item{\code{T}}{A \code{(b x g x a)} array with the covariates of each group in each ballot box, if `num_group_covariates` is not zero.}
#'   \item{\code{real_alpha}}{A \code{(g x (c-1))} matrix with the true intercepts.}
#'   \item{\code{real_beta}}{A \code{((c-1) x a)} matrix with the true effects of `V`, if it was generated.}
#'   \item{\code{real_gamma}}{A \code{(g x (c-1) x a)} array with the true effects of `T`, if it was generated.}
#'   \item{\code{beta_mask}, \code{gamma_mask}}{The default masks of [eim] for `V` and `T`, if they were generated.}
#' }
#'
#' @references
#' The algorithm is fully explained in [Ubilla Pavez, P., Hermosilla, D. and Thraves, C. (2026): *"An accurate, fast, and scalable ecological inference algorithm for the R×C case"*. Statistics and Computing, 36, Article 195.](https://link.springer.com/article/10.1007/s11222-026-10946-1).
#'
#' @examples
#' # Example 1: Default usage with 200 ballot boxes, each having 100 voters
#' result1 <- simulate_election(
#'     num_ballots = 200,
#'     num_candidates = 3,
#'     num_groups = 5
#' )
#'
#' # Example 2: Using a custom ballot_voters vector
#' result2 <- simulate_election(
#'     num_ballots = 340,
#'     num_candidates = 3,
#'     num_groups = 7,
#'     ballot_voters = rep(200, 340)
#' )
#'
#' # Example 3: Supplying group_proportions
#' result3 <- simulate_election(
#'     num_ballots = 93,
#'     num_candidates = 3,
#'     num_groups = 4,
#'     group_proportions = c(0.3, 0.5, 0.1, 0.1)
#' )
#'
#' # Example 4: Providing a user-defined prob matrix
#' custom_prob <- matrix(c(
#'     0.9,  0.1,
#'     0.4,  0.6,
#'     0.25, 0.75,
#'     0.32, 0.68,
#'     0.2,  0.8
#' ), nrow = 5, byrow = TRUE)
#'
#' result4 <- simulate_election(
#'     num_ballots = 200,
#'     num_candidates = 2,
#'     num_groups = 5,
#'     lambda = 0.3,
#'     prob = custom_prob
#' )
#'
#' result4$real_prob == custom_prob
#' # The attribute of the output real_prob matches the input custom_prob.
#'
#' # Example 5: Two covariates of the ballot boxes and one of the groups in each ballot box
#' result5 <- simulate_election(
#'     num_ballots = 200,
#'     num_candidates = 3,
#'     num_groups = 2,
#'     num_covariates = 2,
#'     num_group_covariates = 1,
#'     kappa = 1,
#'     seed = 42
#' )
#' dim(result5$V)
#' dim(result5$T)
#' result5$real_gamma
#' fit <- run_em(result5) # Uses V and T
#' fit$gamma
#' @export
simulate_election <- function(num_ballots,
                              num_candidates,
                              num_groups,
                              ballot_voters = rep(100, num_ballots),
                              lambda = 0.5,
                              seed = NULL,
                              group_proportions = rep(1 / num_groups, num_groups),
                              prob = NULL,
                              num_covariates = 0,
                              num_group_covariates = 0,
                              kappa = 0.5) {
    # If user provides a seed, override the current global seed
    if (!is.null(seed)) {
        set.seed(seed)
    }

    if (!(length(ballot_voters) %in% c(1L, num_ballots))) {
        stop("`ballot_voters` must be one number or a vector of length `num_ballots`.")
    }
    ballot_voters <- rep_len(ballot_voters, num_ballots)

    # Validate group proportions
    if (length(group_proportions) != num_groups) {
        stop("group_proportions must have length equal to num_groups.")
    }
    tol <- .Machine$double.eps^0.5
    if (abs(sum(group_proportions) - 1) > tol) {
        stop("group_proportions must sum to 1.")
    }
    if (lambda < 0 || lambda > 1) {
        stop("Lambda must be a decimal between 0 and 1.")
    }

    for (count in list(num_covariates, num_group_covariates)) {
        if (!is.numeric(count) || length(count) != 1L || !is.finite(count) || count < 0 || count != round(count)) {
            stop("`num_covariates` and `num_group_covariates` must be non-negative integers.")
        }
    }
    has_covariates <- num_covariates + num_group_covariates > 0
    if (has_covariates) {
        if (!is.numeric(kappa) || length(kappa) != 1L || !is.finite(kappa) || kappa < 0) {
            stop("`kappa` must be a non-negative number.")
        }
        if (!is.null(prob)) {
            warning("simulate_election: 'prob' is ignored when there are covariates.")
        }
        # Drawn before anything else, so the coefficients do not depend on the ballot boxes
        coefficients <- .simulate_coefficients(num_groups, num_candidates, num_covariates, num_group_covariates, kappa)
    }

    W <- .simulate_groups(ballot_voters, group_proportions, lambda)

    if (has_covariates) {
        V <- matrix(rnorm(num_ballots * num_covariates), num_ballots, num_covariates)
        T <- array(
            rnorm(num_ballots * num_groups * num_group_covariates),
            c(num_ballots, num_groups, num_group_covariates)
        )
        # From (b x g x c) to (g x c x b)
        p <- aperm(.impact_softmax(.impact_eta(coefficients, V, T)), c(2L, 3L, 1L))
    } else if (!is.null(prob)) {
        # Validate dimension
        if (!all(dim(prob) == c(num_groups, num_candidates))) {
            stop("`prob` must be a matrix with dimensions (num_groups x num_candidates).")
        }
        p <- prob
    } else {
        # Sample each row from Dirichlet(alpha=1)
        p <- matrix(0, nrow = num_groups, ncol = num_candidates)
        for (g_idx in seq_len(num_groups)) {
            x <- rgamma(num_candidates, shape = 1)
            p[g_idx, ] <- x / sum(x)
        }
    }

    # Build X (b x c) by aggregating multinomial draws per group
    z_bgc <- array(
        0L,
        dim = c(num_groups, num_candidates, num_ballots),
        dimnames = list(
            group = seq_len(num_groups),
            candidate = seq_len(num_candidates),
            `ballot box` = seq_len(num_ballots)
        )
    )
    X <- matrix(0, nrow = num_ballots, ncol = num_candidates)
    for (b_idx in seq_len(num_ballots)) {
        for (g_idx in seq_len(num_groups)) {
            w_bg <- W[b_idx, g_idx]
            if (w_bg > 0) {
                p_bg <- if (has_covariates) p[g_idx, , b_idx] else p[g_idx, ]
                z_draw <- rmultinom(1, size = w_bg, prob = p_bg)
                z_bgc[g_idx, , b_idx] <- as.integer(z_draw)
                # Acumulate in X
                X[b_idx, ] <- X[b_idx, ] + z_draw
            }
        }
    }

    toReturn <- list(
        W = W,
        X = X,
        real_prob = p,
        outcome = z_bgc
    )
    if (has_covariates) {
        toReturn$real_alpha <- coefficients$alpha
    }
    if (num_covariates > 0) {
        toReturn$V <- V
        toReturn$real_beta <- coefficients$beta
    }
    if (num_group_covariates > 0) {
        toReturn[["T"]] <- T
        toReturn$real_gamma <- coefficients$gamma
    }

    # Return it as an eim object
    toReturn <- .complete_masks(toReturn, "simulate_election")
    class(toReturn) <- "eim"

    return(toReturn)
}

#' Coefficients of a simulated election with covariates: alpha (g x (c-1)), beta ((c-1) x a) and gamma (g x (c-1) x a).
#' @noRd
.simulate_coefficients <- function(num_groups, num_candidates, num_covariates, num_group_covariates, kappa) {
    Cm1 <- num_candidates - 1
    alpha <- matrix(rnorm(num_groups * Cm1), num_groups, Cm1)
    # The covariates add a variance of kappa^2 to the linear predictor, whatever their number
    scale <- kappa / sqrt(num_covariates + num_group_covariates)
    list(
        alpha = alpha,
        beta = scale * matrix(rnorm(Cm1 * num_covariates), Cm1, num_covariates),
        gamma = scale * array(
            rnorm(num_groups * Cm1 * num_group_covariates),
            c(num_groups, Cm1, num_group_covariates)
        )
    )
}

#' Voters of each group in each ballot box, W (b x g). See the shuffling mechanism of simulate_election().
#' @noRd
.simulate_groups <- function(ballot_voters, group_proportions, lambda) {
    num_ballots <- length(ballot_voters)
    num_groups <- length(group_proportions)
    W <- matrix(0, nrow = num_ballots, ncol = num_groups)

    # Get the total amount of voters
    n <- sum(ballot_voters)

    # Group assignment according group proportions
    counts <- floor(n * group_proportions)
    # Case when it's not an exact distribution
    remainder <- n - sum(counts)
    if (remainder > 0) {
        # Arbitrarily distribute the "fractional" person to the highest fractional parts
        fractional_parts <- n * group_proportions - counts
        indices <- order(fractional_parts, decreasing = TRUE)
        counts[indices[seq_len(remainder)]] <- counts[indices[seq_len(remainder)]] + 1
    }
    # Assign each of the n people to a group (uniformly) in a vector 'omega0'
    omega0 <- rep(seq_len(num_groups), times = counts)
    # omega0 <- ceiling(seq_len(n) * num_groups / n)
    # Copy for shuffling
    omega <- omega0

    # Shuffle lambda * n individuals among groups
    size_shuffle <- floor(lambda * n)
    if (size_shuffle > 0) {
        v <- sample.int(n, size_shuffle, replace = FALSE)
        v_sorted <- sort(v)
        for (k in seq_len(size_shuffle)) {
            # Shuffle individuals
            omega[v[k]] <- omega0[v_sorted[k]]
        }
    }

    # Get the cumulative sum for later creating the partition between ballot boxes
    # This will allow defining a range of voters between values of a[]. For
    # example: a[2] - a[1] = voters of ballot box 1.
    a <- c(0, cumsum(ballot_voters))

    # Fill in W by counting how many from each group are in each box
    for (b_idx in seq_len(num_ballots)) {
        start_idx <- a[b_idx] + 1
        end_idx <- a[b_idx + 1]
        sub_omega <- omega[start_idx:end_idx]
        counts_bg <- tabulate(sub_omega, nbins = num_groups)
        W[b_idx, ] <- counts_bg
    }
    W
}
