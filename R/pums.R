#' Ecological inference instances from the American Community Survey
#'
#' Builds an ecological inference problem from the 2020--2024 American Community Survey (ACS), where the true cross counts
#' are known. The units are the 2462 Public Use Microdata Areas (PUMAs) of the 50 states and the District of Columbia. One
#' variable defines the groups, another one the outcome, and the others can be covariates of each PUMA. The data is
#' included in the package.
#'
#' @param group,outcome Names of the variables that define the groups (`W`) and the outcome (`X`). See [pums_variables].
#'   They must be of different families, since the variables of a family nearly determine one another.
#'
#' @param covariates Optional covariates of each PUMA, as a list or a character vector. Each element is one of the
#'   following:
#'   \itemize{
#'     \item The name of a continuous variable, such as `"age"`: its mean, or the logarithm of its mean for the incomes.
#'     \item The name of a categorical variable, such as `"race"`: the share of each category, except the first one.
#'     \item A categorical variable with some of its categories, such as `sex = "female"`: their share. With several
#'       categories, as in `education = c("less_than_high_school", "high_school")`, it is a single covariate with the
#'       share of all of them.
#'   }
#'
#' @param state Optional abbreviations of the states to include, such as `"CA"` or `c("NY", "NJ")`. By default, all the
#'   PUMAs are used.
#'
#' @param standardize Whether to subtract the mean of each covariate and divide it by its standard deviation, across the
#'   PUMAs that are included. The default value is `FALSE`.
#'
#' @details
#' The counts are the persons of the sample aged 17 or older who live in households, without weights. When a variable
#' defines the groups or the outcome, its categories with less than one twentieth of the persons are merged, and the continuous
#' variables are divided by their quartiles. The covariates use the original categories. [pums_variables] has both.
#'
#' In the paper, the covariates are also of a different family than the groups and the outcome.
#'
#' @return An [eim] object with the following elements, where the PUMAs are the rows and `b` of them are included:
#' \describe{
#'   \item{\code{X}}{A `(b x c)` matrix with the persons in each category of `outcome`.}
#'   \item{\code{W}}{A `(b x g)` matrix with the persons in each category of `group`.}
#'   \item{\code{V}}{A `(b x a)` matrix with the covariates, if there are any.}
#'   \item{\code{outcome}}{A `(g x c x b)` array with the true cross counts, as in [simulate_election]. [run_em] does not
#'     use them.}
#' }
#'
#' @references
#' U.S. Census Bureau (2026). American Community Survey 2020--2024 5-year Public Use Microdata Sample (PUMS).
#'
#' @seealso [pums_variables], [pums_2024]
#'
#' @examples
#' # Health insurance by education in California, with two covariates
#' pums <- get_eim_pums(
#'     group = "education", outcome = "health_insurance",
#'     covariates = list("age", sex = "female"), state = "CA"
#' )
#' fit <- run_em(pums, method = "mvn_pdf")
#'
#' # Obtain the EI_z: percentage of persons in a wrong cell
#' 100 * sum(abs(fit$expected_outcome - fit$outcome)) / (2 * sum(fit$W))
#'
#' @export
get_eim_pums <- function(group, outcome, covariates = NULL, state = NULL, standardize = FALSE) {
    counts <- fastei::pums_2024
    variables <- fastei::pums_variables

    # ---- Validation ---- #
    for (x in list(group, outcome)) {
        if (!is.character(x) || length(x) != 1L || is.na(x)) {
            stop("get_eim_pums: 'group' and 'outcome' must be the name of a variable. See pums_variables.")
        }
        .check_pums_variable(x, variables)
    }
    families <- variables$family[match(c(group, outcome), variables$variable)]
    if (families[1] == families[2]) {
        stop(
            "get_eim_pums: '", group, "' and '", outcome, "' are of the same family (", families[1],
            "). Choose variables of different families. See pums_variables."
        )
    }

    # PUMAs of the chosen states, or all of them
    keep <- rep(TRUE, nrow(counts))
    if (!is.null(state)) {
        unknown <- setdiff(state, counts$state)
        if (length(unknown) > 0L) {
            stop("get_eim_pums: unknown state: ", paste(unknown, collapse = ", "), ". Use abbreviations, such as \"CA\".")
        }
        keep <- counts$state %in% state
    }

    # ---- Instance ---- #
    cross <- .pums_cross(group, outcome, .pums_crosses, counts, variables)[keep, , , drop = FALSE]
    V <- .pums_covariates(covariates, counts[keep, ], variables)
    if (standardize && !is.null(V)) {
        V <- scale(V)
        # scale() stores the means and the standard deviations as attributes, which are not needed
        attr(V, "scaled:center") <- attr(V, "scaled:scale") <- NULL
        if (anyNA(V)) {
            stop("get_eim_pums: a constant covariate cannot be standardized.")
        }
    }

    # X and W are the margins of the true cross counts (b x g x c), which are returned as (g x c x b)
    result <- eim(X = .drop_group(cross, 2L), W = .drop_group(cross, 3L), V = V)
    result$outcome <- aperm(cross, c(2, 3, 1))
    result
}

#' Sums an array `(b x g x c)` over its groups (`2`) or its categories (`3`).
#'
#' @noRd
.drop_group <- function(x, margin) {
    result <- apply(x, setdiff(1:3, margin), sum)
    storage.mode(result) <- "double"
    result
}

#' Stops if a variable does not exist.
#'
#' @noRd
.check_pums_variable <- function(name, variables) {
    if (!name %in% variables$variable) {
        stop("get_eim_pums: unknown variable '", name, "'. See pums_variables$variable.", call. = FALSE)
    }
}

#' True cross counts of two variables of different families, `(b x g x c)`
#'
#' `crosses` only has the cross counts that are not a sum or a difference of others (see data-raw/pums_2024.R). The rows of
#' `crosses$combine` write each category as a sum or difference of the stored ones and of the total of persons. Hence, the
#' cross count of two categories is the same combination of the stored cross counts.
#'
#' For example, only the category male of `sex` is stored, since female = persons - male. Then, for any category c of the
#' outcome, n(female, c) = n(persons, c) - n(male, c), where n(persons, c) is a margin.
#'
#' The elements of `crosses` are:
#' - `variable`, `category`: the variable and the name of each category, one per row of `combine`.
#' - `combine`: matrix with -1, 0 or 1. Its columns are the total of persons and the stored categories.
#' - `first`, `second`: the two columns of `combine` that each stored cross count refers to, with first < second.
#' - `low`, `high`: the stored cross counts, with a PUMA per row and a cross count per column. Each count is smaller than
#'   65536 and it is split in two bytes, so that count = low + 256 * high.
#'
#' @noRd
.pums_cross <- function(group, outcome, crosses, counts, variables) {
    combine <- crosses$combine
    # Rows of `combine` with the categories of the groups, `rows[[1]]`, and of the outcome, `rows[[2]]`
    rows <- list(which(crosses$variable == group), which(crosses$variable == outcome))
    result <- array(0L, c(nrow(counts), lengths(rows)), dimnames = list(
        counts$puma, crosses$category[rows[[1]]], crosses$category[rows[[2]]]
    ))

    # Persons of each PUMA in both `k` and `l`, which are columns of `combine`. The first column is everyone, so a cross
    # with it is just the margin of the other category.
    stored <- function(k, l) {
        if (k == 1L || l == 1L) {
            return(.pums_margin(colnames(combine)[max(k, l)], counts, variables))
        }
        # Each pair is stored once, with the smallest index first
        column <- which(crosses$first == min(k, l) & crosses$second == max(k, l))
        as.integer(crosses$low[, column]) + 256L * as.integer(crosses$high[, column])
    }

    # Columns of `combine` that at least one category of the groups, `used[[1]]`, or of the outcome, `used[[2]]`, needs
    used <- lapply(rows, function(r) which(colSums(combine[r, , drop = FALSE] != 0L) > 0L))

    # If group g = sum_k a_gk (stored k) and category c = sum_l a_cl (stored l), then
    #   n(g, c) = sum_k sum_l a_gk a_cl n(k, l).
    # The outer loops read each n(k, l) once, and the inner ones add it to every cell (g, c) where it appears.
    for (k in used[[1]]) {
        for (l in used[[2]]) {
            persons <- stored(k, l)
            for (g in seq_along(rows[[1]])) {
                for (c in seq_along(rows[[2]])) {
                    # a_gk * a_cl: 1 adds the count, -1 subtracts it and 0 means that this cell does not use it
                    sign <- combine[rows[[1]][g], k] * combine[rows[[2]][c], l]
                    if (sign != 0L) result[, g, c] <- result[, g, c] + sign * persons
                }
            }
        }
    }
    result
}

#' Persons of each PUMA in a category used for the groups and the outcome, such as "race_white", or in total ("persons").
#'
#' @noRd
.pums_margin <- function(label, counts, variables) {
    if (label %in% names(counts)) {
        return(counts[[label]])
    }
    # `counts` only has the original categories. A merged one, such as "military_service_veteran_or_active", is the sum of
    # the original categories that have it as their name in `cross_categories`. The loop looks for its variable.
    for (v in seq_len(nrow(variables))) {
        original <- variables$categories[[v]][paste0(variables$variable[v], "_", variables$cross_categories[[v]]) == label]
        if (length(original) > 0L) {
            return(as.integer(rowSums(counts[paste0(variables$variable[v], "_", original)])))
        }
    }
    stop("Unknown category: ", label)
}

#' Matrix `(b x a)` of covariates of get_eim_pums(), or NULL without them.
#'
#' @noRd
.pums_covariates <- function(covariates, counts, variables) {
    if (length(covariates) == 0L) {
        return(NULL)
    }
    # An element with a name, such as sex = "female", is a variable with some of its categories. Without a name, such as
    # "age", the element is the variable itself.
    labels <- names(covariates)
    if (is.null(labels)) labels <- rep("", length(covariates))

    # Each element of the list gives one or more columns of V
    columns <- lapply(seq_along(covariates), function(i) {
        value <- covariates[[i]]
        named <- labels[i] != ""
        if (!is.character(value) || length(value) == 0L || anyNA(value) || (!named && length(value) != 1L)) {
            stop(
                "get_eim_pums: each covariate must be the name of a variable or its categories, such as ",
                "list(\"age\", sex = \"female\").",
                call. = FALSE
            )
        }
        name <- if (named) labels[i] else value
        .check_pums_variable(name, variables)
        v <- match(name, variables$variable)
        categories <- variables$categories[[v]]

        # Continuous: the mean of the PUMA, in logarithm for the incomes
        if (variables$type[v] == "continuous") {
            if (named) {
                stop("get_eim_pums: '", name, "' is continuous and has no categories as a covariate.", call. = FALSE)
            }
            mean <- counts[[paste0(name, "_total")]] / counts$persons
            is_income <- grepl("_income$", name)
            return(stats::setNames(data.frame(if (is_income) log(mean) else mean), paste0(if (is_income) "log_", name)))
        }

        # Categorical: the share of the persons of the PUMA in some categories
        unknown <- if (named) setdiff(value, categories)
        if (length(unknown) > 0L) {
            stop(
                "get_eim_pums: '", name, "' has no category ", paste0("'", unknown, "'", collapse = ", "), ". It has: ",
                paste(categories, collapse = ", "), ".",
                call. = FALSE
            )
        }
        # Each element of `chosen` is a column of V. The categories given by the user are added up in a single column. By
        # default, there is one per category except the first, since all the shares add up to one.
        chosen <- if (named) list(unique(value)) else as.list(categories[-1L])
        shares <- lapply(chosen, function(x) rowSums(counts[paste0(name, "_", x)]) / counts$persons)
        names(shares) <- vapply(chosen, function(x) paste0(name, "_", paste(x, collapse = "_or_")), character(1))
        as.data.frame(shares, optional = TRUE)
    })
    V <- as.matrix(do.call(cbind, columns))
    if (anyDuplicated(colnames(V))) {
        stop("get_eim_pums: repeated covariate: ", colnames(V)[anyDuplicated(colnames(V))], ".", call. = FALSE)
    }
    rownames(V) <- counts$puma
    V
}
