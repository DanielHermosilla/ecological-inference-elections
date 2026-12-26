# Builds data/pums_2024.rda, data/pums_variables.rda and R/sysdata.rda.
#
# Usage, from the root of the package:
#   Rscript data-raw/pums_2024.R <persons.rds>
#
# - persons.rds: the person records of the 2020-2024 ACS PUMS, merged with their housing records and with the codes
#   already grouped into categories, as in Table H2 of the paper.
#
# The universe is the one of the paper: the persons aged 17 or older who live in households, which are the ones with a
# value in the 40 variables. Nothing is weighted.
#
# Steps:
#   1. Define the 40 variables, with their categories.
#   2. Keep the persons of the universe and identify their PUMA.
#   3. Count the persons of each PUMA in each category (pums_2024).
#   4. Count the persons of each PUMA in each pair of categories of different variables (the cross counts).
#   5. Drop the cross counts that can be computed from others, and store the rest in two bytes each (R/sysdata.rda).
#   6. Check that every cross count is recovered exactly, and save.
#
# What is stored:
#   1. For each PUMA, the number of persons in each category of each variable and the sum of the continuous variables.
#   2. For each PUMA, the cross counts between the variables of different families, without the ones that are a sum or a
#      difference of others. If a variable has G categories, G - 1 of them and the margins give the last one. Some
#      categories are also a sum of categories of another variable of the same family (e.g., the persons without a
#      disability are the same ones in `disability` and `disability_type`).
#   The cross counts are smaller than 65536, so each one is stored as two bytes, and the low and the high bytes are kept
#   in different matrices. xz compresses them better than integers.

args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
source("R/pums.R") # .pums_cross(), to check at the end that the package recovers the cross counts

# ---- Variables ---- #
# For each variable, the original categories (names) and the ones used when it defines the groups or the outcome
# (values), where the categories with less than 5% of the persons are merged. A continuous variable has instead its
# intervals between quartiles.
#
# For example, in `military_service` the categories veteran and active_or_reserves are both "veteran_or_active" when
# the variable defines the groups or the outcome, but they are different ones as covariates.
#
# The fields are:
# - code: column of persons.rds. It is the name in the PUMS, except for the variables built from several of its columns.
# - name: name in the package.
# - family: closely related variables (e.g., the ones about income), which are never crossed.
# - type: "nominal", "ordinal" or "continuous".
# - categories: in the order of the codes 1, 2, ... of persons.rds, which has them as integers.
# - source: columns of the PUMS that the variable comes from.

# Categories that are not merged, where the original name is also the final one
same <- function(...) {
    x <- c(...)
    stats::setNames(x, x)
}
variable <- function(code, name, family, type, description, categories, source = code) {
    list(
        code = code, name = name, family = family, type = type, description = description,
        categories = categories, source = source
    )
}
variables <- list(
    variable("SEX", "sex", "sex", "nominal", "Sex", same("male", "female")),
    variable(
        "AGEP", "age", "age", "continuous", "Age (years)",
        same("17_to_35", "36_to_52", "53_to_66", "67_or_more")
    ),
    variable("RAC1P", "race", "race", "nominal", "Race", same("white", "black", "asian", "other")),
    variable(
        "HISP", "hispanic_origin", "hispanic_origin", "nominal", "Hispanic origin",
        same("not_hispanic", "mexican", "other_hispanic")
    ),
    variable(
        "MAR", "marital_status", "marital_status", "nominal", "Marital status",
        same("married", "never_married", "previously_married")
    ),
    variable(
        "MIL", "military_service", "military_service", "nominal", "Military service",
        c(never = "never", veteran = "veteran_or_active", active_or_reserves = "veteran_or_active")
    ),
    variable(
        "CIT", "citizenship", "origin", "nominal", "Citizenship",
        same("citizen_by_birth", "naturalized", "not_a_citizen")
    ),
    variable(
        "WAOB", "birth_region", "origin", "nominal", "World area of birth",
        c(
            united_states = "united_states", latin_america = "latin_america", asia = "asia_or_other",
            other = "asia_or_other"
        )
    ),
    variable(
        "NACIMIENTO", "birth_place", "origin", "nominal", "Place of birth with respect to the state of residence",
        same("state_of_residence", "other_state", "abroad"),
        source = "POBP"
    ),
    variable(
        "ENG", "english_ability", "language", "ordinal", "Home language and English ability",
        same("only_english", "very_well", "less_than_very_well"),
        source = "LANX, ENG"
    ),
    variable(
        "IDIOMA", "home_language", "language", "nominal", "Language spoken at home",
        same("english", "spanish", "other"),
        source = "LANX, LANP"
    ),
    variable(
        "SCHL", "education", "education", "ordinal", "Educational attainment",
        same("less_than_high_school", "high_school", "some_college", "bachelor", "graduate")
    ),
    variable(
        "SCH", "school_enrollment", "school_enrollment", "nominal", "School enrollment",
        c(not_enrolled = "not_enrolled", public = "enrolled", private = "enrolled")
    ),
    variable(
        "ESR", "employment", "work", "nominal", "Employment status",
        c(employed = "employed", unemployed = "not_employed", not_in_labor_force = "not_employed")
    ),
    variable(
        "WKL", "last_worked", "work", "ordinal", "When last worked",
        same("last_12_months", "1_to_5_years", "over_5_years_or_never")
    ),
    variable(
        "PINCP", "personal_income", "personal_income", "continuous", "Personal income (USD)",
        same("up_to_12600", "12600_to_34900", "34900_to_67000", "over_67000")
    ),
    variable(
        "WAGP", "wage_income", "personal_income", "continuous", "Wage income (USD)",
        same("none", "up_to_14000", "14000_to_53000", "over_53000")
    ),
    variable(
        "INTP", "investment_income", "personal_income", "nominal", "Any investment income (gains or losses)",
        same("yes", "no")
    ),
    variable(
        "RETIRO", "retirement_income", "personal_income", "nominal", "Social Security or pension income",
        same("none", "social_security_only", "pension"),
        source = "SSP, RETP"
    ),
    variable(
        "POVPIP", "poverty_ratio", "household_income", "continuous", "Income-to-poverty ratio (%, up to 501)",
        same("up_to_209", "210_to_380", "over_380")
    ),
    variable(
        "HINCP", "household_income", "household_income", "continuous", "Household income (USD)",
        same("up_to_48300", "48300_to_89900", "89900_to_150200", "over_150200")
    ),
    variable("FS", "snap", "snap", "nominal", "Household receives SNAP", same("yes", "no")),
    variable("DIS", "disability", "disability", "nominal", "Disability", same("yes", "no")),
    variable(
        "DIS_TIPO", "disability_type", "disability", "nominal", "Type of disability",
        c(
            none = "none", sensory_only = "sensory_or_cognitive", cognitive = "sensory_or_cognitive",
            physical_or_self_care = "physical_or_self_care"
        ),
        source = "DEAR, DEYE, DPHY, DREM, DDRS, DOUT"
    ),
    variable(
        "SEGURO", "health_insurance", "insurance", "nominal", "Health insurance",
        same("private_only", "public_only", "both", "none"),
        source = "PRIVCOV, PUBCOV"
    ),
    variable(
        "MEDICAID", "medicaid", "insurance", "nominal", "Medicaid or means-tested public coverage",
        same("yes", "no"),
        source = "HINS4"
    ),
    variable(
        "RELSHIPP", "relationship", "household", "nominal", "Relationship to the householder",
        c(
            householder = "householder", partner = "partner", child = "child", other_relative = "other",
            non_relative = "other"
        )
    ),
    variable(
        "NP", "household_size", "household", "continuous", "Persons in the household",
        same("up_to_2", "3_to_4", "5_or_more")
    ),
    variable(
        "HHT", "household_type", "household", "nominal", "Household type",
        same("married_couple", "other_family", "lives_alone", "non_family")
    ),
    variable(
        "MULTG", "multigenerational", "household", "nominal", "Multigenerational household",
        same("no", "yes")
    ),
    variable(
        "HUPAOC", "own_children", "household", "nominal", "Own children in the household",
        same("under_6", "only_6_to_17", "none")
    ),
    variable(
        "TEN", "tenure", "tenure", "nominal", "Tenure of the dwelling",
        same("owned_with_mortgage", "owned_free", "rented")
    ),
    variable(
        "CARGA", "cost_burden", "tenure", "nominal", "Housing cost over household income",
        c(
            under_30_percent = "under_30_percent", `30_percent_or_more` = "30_percent_or_more_or_none",
            no_payment_or_income = "30_percent_or_more_or_none"
        ),
        source = "TEN, GRPIP, OCPIP"
    ),
    variable(
        "MV", "time_in_dwelling", "mobility", "ordinal", "Years in the current dwelling",
        same("under_2", "2_to_4", "5_to_9", "10_to_19", "20_or_more")
    ),
    variable(
        "MIG", "residence_last_year", "mobility", "nominal", "Residence one year ago",
        c(same_house = "same_house", other_us_house = "other", abroad = "other")
    ),
    variable(
        "VEH", "vehicles", "vehicles", "ordinal", "Vehicles available in the household",
        same("none", "one", "two", "three_or_more")
    ),
    variable("LAPTOP", "computer", "computer", "nominal", "Computer in the household", same("yes", "no")),
    variable(
        "BLD", "building", "building", "nominal", "Type of building",
        same("house", "2_to_9_apartments", "10_or_more_apartments", "mobile_or_other")
    ),
    variable(
        "YRBLT", "year_built", "year_built", "ordinal", "Year the structure was built",
        same("before_1960", "1960_to_1989", "1990_to_2009", "2010_or_later")
    ),
    variable(
        "HFL", "heating_fuel", "heating_fuel", "nominal", "Heating fuel",
        same("utility_gas", "electricity", "other_or_none")
    )
)
names(variables) <- vapply(variables, `[[`, "", "name")

# Name in the package of each column of persons.rds
code_to_name <- stats::setNames(names(variables), vapply(variables, `[[`, "", "code"))
stopifnot(length(variables) == 40L, !anyDuplicated(names(variables)), !anyDuplicated(names(code_to_name)))

# ---- Universe and codes ---- #
# persons.rds is a list with `personas` (a row per person, with the PUMA in `unidad`, from 1 to B), `unidades` (the
# state and the code of each PUMA) and `variables` (the names of the categories of each variable, in `niveles`).
data <- readRDS(args[1])
persons <- as.data.frame(data$personas)
units <- data$unidades
definitions <- data$variables
rm(data)
invisible(gc())

# Some questions do not apply to everyone, such as the employment of children or the tenure of those who live in group
# quarters. In persons.rds those persons are in an additional category, the last one, with one of these names
# (`menor_16` is under 16). A person is in the universe if they are in none of these categories and have a value in
# the continuous variables. This leaves the persons aged 17 or older who live in households.
blank <- c("menor_17", "menor_5", "menor_16", "menor_15", "group_quarters", "menor_1")
keep <- rep(TRUE, nrow(persons))
for (x in variables) {
    levels <- definitions[[x$code]]$niveles
    keep <- keep & if (x$type == "continuous") {
        !is.na(persons[[x$code]])
    } else {
        !persons[[x$code]] %in% which(levels %in% blank)
    }
}

# The universe of the paper: 12,371,774 persons in 2462 PUMAs. The script stops if the input gives another one.
persons <- persons[keep, c("unidad", names(code_to_name))]
stopifnot(nrow(persons) == 12371774L)
unit <- persons$unidad
B <- max(unit)
stopifnot(B == 2462L, identical(sort(unique(unit)), seq_len(B)))

# Persons of each PUMA (rows) with each code 1, ..., L (columns). Each person is mapped to the position of their cell
# in the matrix, stored by columns, and tabulate() counts the persons in each position. It is much faster than
# table().
count <- function(code, L) matrix(tabulate((code - 1L) * B + unit, B * L), B)

# Stores whole numbers as integers, which take half the space, if they fit
as_int <- function(x) if (all(x == round(x)) && max(abs(x)) < .Machine$integer.max) as.integer(x) else x

# ---- Persons by category (pums_2024) ---- #
# Numeric codes of the states in the Census (FIPS), to replace them by their abbreviations
fips <- c(
    AL = 1, AK = 2, AZ = 4, AR = 5, CA = 6, CO = 8, CT = 9, DE = 10, DC = 11, FL = 12, GA = 13, HI = 15, ID = 16,
    IL = 17, IN = 18, IA = 19, KS = 20, KY = 21, LA = 22, ME = 23, MD = 24, MA = 25, MI = 26, MN = 27, MS = 28,
    MO = 29, MT = 30, NE = 31, NV = 32, NH = 33, NJ = 34, NM = 35, NY = 36, NC = 37, ND = 38, OH = 39, OK = 40,
    OR = 41, PA = 42, RI = 44, SC = 45, SD = 46, TN = 47, TX = 48, UT = 49, VT = 50, VA = 51, WA = 53, WV = 54,
    WI = 55, WY = 56
)

# One row per PUMA. Its identifier has 7 digits: 2 of the state and 5 of the PUMA, which is only unique within a
# state.
pums_2024 <- data.frame(
    state = names(fips)[match(as.integer(units$STATE), fips)],
    puma = paste0(units$STATE, units$PUMA),
    persons = tabulate(unit, B),
    stringsAsFactors = FALSE
)
stopifnot(!anyNA(pums_2024), !anyDuplicated(pums_2024$puma), all(nchar(pums_2024$puma) == 7L))

# The loop adds the columns of each variable to `pums_2024`, with the original categories. It also saves in
# `merged_code` the category of each person when the variable defines the groups or the outcome, which the cross
# counts use.
merged_code <- list()
for (x in variables) {
    values <- persons[[x$code]]
    if (x$type == "continuous") {
        # The categories are the intervals between the national quartiles, closed on the right: (cut 1, cut 2]. There
        # are four, unless two quartiles are the same (household_size) or one is the maximum (poverty_ratio, with a
        # top code of 501), which give three.
        cuts <- unique(stats::quantile(values, c(0.25, 0.5, 0.75), type = 1, names = FALSE))
        cuts <- cuts[cuts < max(values)]
        cat(x$name, "cuts:", cuts, "\n")
        code <- findInterval(values, cuts, left.open = TRUE) + 1L
        stopifnot(length(cuts) + 1L == length(x$categories))
        # The sum of the PUMA, which divided by its persons is the mean that get_eim_pums() uses as a covariate
        pums_2024[[paste0(x$name, "_total")]] <- as_int(as.numeric(rowsum(as.numeric(values), unit)))
        merged_code[[x$name]] <- code
    } else {
        code <- as.integer(values)
        stopifnot(sum(!definitions[[x$code]]$niveles %in% blank) == length(x$categories))
        # From the original code to the merged one. If the categories 1, 2, 3 are merged into "a", "b", "b", match()
        # gives 1, 2, 2, and indexing it by `code` gives the merged code of each person.
        merged_code[[x$name]] <- match(x$categories, unique(x$categories))[code]
    }
    counts <- count(code, length(x$categories))
    colnames(counts) <- paste0(x$name, "_", names(x$categories))
    pums_2024 <- cbind(pums_2024, counts)
}
rm(persons)
invisible(gc())

# ---- Description of the variables (pums_variables) ---- #
# `categories` has the original categories and `cross_categories` the merged one of each of them, in the same order
pums_variables <- data.frame(
    variable = names(variables),
    description = vapply(variables, `[[`, "", "description"),
    family = vapply(variables, `[[`, "", "family"),
    type = vapply(variables, `[[`, "", "type"),
    source = vapply(variables, `[[`, "", "source"),
    row.names = NULL, stringsAsFactors = FALSE
)
pums_variables$categories <- unname(lapply(variables, function(x) names(x$categories)))
pums_variables$cross_categories <- unname(lapply(variables, function(x) unname(x$categories)))

# ---- Cross counts ---- #
# The 40 variables have K = 123 categories in total, after merging. They are numbered from 1 to K, one variable after
# the other: `owner` has the variable of each category, `label` its full name (such as "race_white") and `start` the
# number of categories before the first one of each variable.
levels <- lapply(variables, function(x) unique(unname(x$categories)))
owner <- rep(names(levels), lengths(levels))
label <- paste0(owner, "_", unlist(levels))
K <- length(label)
family <- stats::setNames(pums_variables$family, pums_variables$variable)
start <- stats::setNames(cumsum(lengths(levels)) - lengths(levels), names(levels))

# counts[b, i, j]: persons of the PUMA b in both categories i and j. It is symmetric in i and j, so each pair of
# variables is counted once and copied to the other side. Within a variable, counts[b, i, i] are the persons in the
# category i.
#
# As in count(), each person is mapped to the position of their cell, now in an array (b x categories of a x
# categories of b).
counts <- array(0L, c(B, K, K))
for (a in names(levels)) {
    for (b in names(levels)) {
        if (match(a, names(levels)) > match(b, names(levels))) next
        z <- tabulate(
            ((merged_code[[b]] - 1L) * length(levels[[a]]) + merged_code[[a]] - 1L) * B + unit,
            B * length(levels[[a]]) * length(levels[[b]])
        )
        z <- array(z, c(B, length(levels[[a]]), length(levels[[b]])))
        counts[, start[[a]] + seq_along(levels[[a]]), start[[b]] + seq_along(levels[[b]])] <- z
        counts[, start[[b]] + seq_along(levels[[b]]), start[[a]] + seq_along(levels[[a]])] <- aperm(z, c(1, 3, 2))
    }
}
rm(merged_code)
invisible(gc())

# ---- Categories to keep ---- #
# Many cross counts are redundant. For example, the persons in `sex_female` are all the persons minus the ones in
# `sex_male`, and hence n(female, c) = n(persons, c) - n(male, c) for any category c. It also happens between
# variables of a family: birth_place_abroad = birth_region_latin_america + birth_region_asia_or_other.
#
# To find all of these relations, think of each category as a column with a 1 for each person who is in it and a 0 for
# the others, plus a column of ones for the total. A category is redundant if its column is a linear combination of
# the ones already kept. The columns have 12 million rows, but only their inner products are needed (`gram`), and the
# inner product of two categories is the number of persons in both.
#
# The categories go from the smallest to the largest, so the ones that are dropped are usually the largest of each
# variable. The ones that are stored have smaller counts, which compress better.
national <- apply(counts, 2:3, function(x) sum(as.numeric(x)))
total <- diag(national)
# Inner products of the K + 1 columns, where the first one is the total of persons
gram <- rbind(c(sum(pums_2024$persons), total), cbind(total, national))
kept <- 1L # Positions in `gram`. The total is always kept.
for (k in order(total) + 1L) {
    # Least-squares regression of the column k on the ones that are kept. It is kept too if there is a residual. The
    # sum of squared residuals of a redundant category is zero, up to the rounding error.
    coefs <- solve(gram[kept, kept], gram[kept, k])
    if (gram[k, k] - sum(coefs * gram[kept, k]) > 0.5) kept <- c(kept, k)
}
kept <- c(1L, sort(kept[-1L]))

# Coefficients that write each of the K categories (rows) with the kept ones (columns). In the example, the row of
# `sex_female` has a 1 in `persons`, a -1 in `sex_male` and zeros in the others. All of them are -1, 0 or 1.
combine <- t(solve(gram[kept, kept], gram[kept, -1L]))
stopifnot(max(abs(combine - round(combine))) < 1e-6)
combine <- matrix(as.integer(round(combine)), K, dimnames = list(label, c("persons", label[kept[-1L] - 1L])))
stopifnot(all(abs(combine) <= 1L))

# ---- Cross counts to store ---- #
# From positions in `gram` to categories, without the total. The crosses with the total are already in `pums_2024`.
kept <- kept[-1L] - 1L
# Pairs of kept categories, each one once and only from different families: 2999 of the 7113 cross counts
pairs <- which(upper.tri(diag(length(kept))), arr.ind = TRUE)
pairs <- pairs[family[owner[kept[pairs[, 1]]]] != family[owner[kept[pairs[, 2]]]], ]

# A row per PUMA and a column per pair
values <- vapply(seq_len(nrow(pairs)), function(k) counts[, kept[pairs[k, 1]], kept[pairs[k, 2]]], integer(B))
order_size <- order(colSums(values)) # Similar columns together compress better
pairs <- pairs[order_size, ]
values <- values[, order_size]

# Each count is split in two bytes, count = low + 256 * high, which R stores as raw instead of as an integer of 4
# bytes. About 80% of the high bytes are zero, so xz compresses them well when they are together in their own matrix.
stopifnot(max(values) < 65536L)
as_bytes <- function(x) matrix(as.raw(x), nrow(x))

# See .pums_cross() in R/pums.R, which rebuilds the cross counts from this list
.pums_crosses <- list(
    variable = owner,
    category = unname(unlist(levels)),
    combine = combine,
    first = as.integer(pairs[, 1]) + 1L, # Columns of `combine`, where the first one is the total
    second = as.integer(pairs[, 2]) + 1L,
    low = as_bytes(values %% 256L),
    high = as_bytes(values %/% 256L)
)
cat("categories:", K, " kept:", length(kept), " cross counts stored:", ncol(values), "of", B, "PUMAs\n")

# ---- Check ---- #
# Every cross between families is recovered exactly: .pums_cross() is run for each pair of variables with what is
# going to be stored, and compared with the counts of the persons. The script stops before saving if any of them is
# different.
checked <- 0L
for (a in names(levels)) {
    for (b in names(levels)) {
        if (family[[a]] == family[[b]] || a > b) next
        z <- .pums_cross(a, b, .pums_crosses, pums_2024, pums_variables)
        truth <- counts[, start[[a]] + seq_along(levels[[a]]), start[[b]] + seq_along(levels[[b]])]
        stopifnot(identical(as.integer(z), as.integer(truth)))
        checked <- checked + 1L
    }
}
cat("pairs of variables recovered without error:", checked, "\n")

# ---- Save ---- #
# The highest compression of xz. The version 2 of the format can be read by the versions of R before 3.5.
save(pums_2024, file = "data/pums_2024.rda", compress = "xz", compression_level = -9, version = 2)
save(pums_variables, file = "data/pums_variables.rda", compress = "xz", compression_level = -9, version = 2)
save(.pums_crosses, file = "R/sysdata.rda", compress = "xz", compression_level = -9, version = 2)
files <- c("data/pums_2024.rda", "data/pums_variables.rda", "R/sysdata.rda")
print(stats::setNames(file.size(files), files))
