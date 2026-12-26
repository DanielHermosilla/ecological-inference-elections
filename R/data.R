#' Chilean 2021 First Round Presidential Election
#'
#' This dataset contains the results of the first round of the 2021 Chilean presidential elections. It provides
#' 9 possible voting options (7 candidates, blank, and null). Each ballot-box is identified by its id (`BALLOT.BOX`) and an electoral circumscription
#' (`ELECTORAL.DISTRICT`). Additionally, it provides demographic information on voters' age range for each ballot box.
#'
#' @docType data
#' @usage data("chile_election_2021")
#'
#' @format A data frame with 46,639 rows and 14 variables:
#' \describe{
#'   \item{\code{REGION}}{The region of the \code{ELECTORAL.DISTRICT}}
#'   \item{\code{ELECTORAL.DISTRICT}}{The electoral circumscription of the ballot box.}
#'   \item{\code{BALLOT.BOX}}{An identifier for the ballot box within the \code{ELECTORAL.DISTRICT}.}
#'   \item{\code{C1}}{The number of votes cast for the candidate *Gabriel Boric*.}
#'   \item{\code{C2}}{The number of votes cast for the candidate *José Antonio Kast*.}
#'   \item{\code{C3}}{The number of votes cast for the candidate *Yasna Provoste*.}
#'   \item{\code{C4}}{The number of votes cast for the candidate *Sebastián Sichel*.}
#'   \item{\code{C5}}{The number of votes cast for the candidate *Eduardo Artés*.}
#'   \item{\code{C6}}{The number of votes cast for the candidate *Marco Enríquez-Ominami*.}
#'   \item{\code{C7}}{The number of votes cast for the candidate *Franco Parisi*.}
#'   \item{\code{BLANK.VOTES}}{The number of blank votes.}
#'   \item{\code{NULL.VOTES}}{The number of null votes.}
#'   \item{\code{X18.19}}{Number of voters aged 18--19.}
#'   \item{\code{X20.29}}{Number of voters aged 20--29.}
#'   \item{\code{X30.39}}{Number of voters aged 30--39.}
#'   \item{\code{X40.49}}{Number of voters aged 40--49.}
#'   \item{\code{X50.59}}{Number of voters aged 50--59.}
#'   \item{\code{X60.69}}{Number of voters aged 60--69.}
#'   \item{\code{X70.79}}{Number of voters aged 70--79.}
#'   \item{\code{X80.}}{Number of voters aged 80 and older.}
#'   \item{\code{MISMATCH}}{Boolean that takes value `TRUE` if the ballot-box has a mismatch between the total number of votes and the total number of voters. If this is not the case, its value is `FALSE`.}
#' 	 \item{\code{F}}{Number of female voters in the ballot box.}
#' 	 \item{\code{M}}{Number of male voters in the ballot box.}
#' }
#'
#' @keywords datasets
#' @source [Chilean Electoral Service (SERVEL)](https://www.servel.cl/)
#' @examples
#' data("chile_election_2021")
#' head(chile_election_2021)
#'
"chile_election_2021"

#' American Community Survey 2020--2024 by PUMA
#'
#' Number of persons in each category of 40 variables, for the 2462 Public Use Microdata Areas (PUMAs) of the 50 states and
#' the District of Columbia. A PUMA is an area with at least 100,000 inhabitants. The source is the Public Use Microdata
#' Sample (PUMS), and the counts are the persons of the sample aged 17 or older who live in households, without weights:
#' 12,371,774 persons.
#'
#' [get_eim_pums] uses this table and the true cross counts between the variables, which are stored inside the package, to
#' build ecological inference problems.
#'
#' @docType data
#' @usage data("pums_2024")
#'
#' @format A data frame with 2462 rows and the following columns:
#' \itemize{
#'   \item `state`: The abbreviation of the state.
#'   \item `puma`: The code of the state (two digits) and of the PUMA (five digits), with the 2020 definitions.
#'   \item `persons`: The number of persons.
#'   \item `<variable>_<category>`: The number of persons in the category, such as `sex_female`.
#'   \item `<variable>_total`: The sum of a continuous variable over the persons, such as `age_total`. Its mean is the sum
#'     divided by `persons`.
#' }
#' See [pums_variables] for the variables and their categories.
#'
#' @keywords datasets
#' @source U.S. Census Bureau, [American Community Survey 2020--2024 5-year PUMS](https://www2.census.gov/programs-surveys/acs/data/pums/2024/5-Year/).
#' @seealso [get_eim_pums]
#' @examples
#' data("pums_2024")
#' pums_2024[1:5, c("state", "puma", "persons", "sex_male", "sex_female")]
#'
#' # Mean age in each PUMA
#' summary(pums_2024$age_total / pums_2024$persons)
#'
"pums_2024"

#' Variables of the American Community Survey data
#'
#' The variables that [get_eim_pums] can use for the groups, the outcome and the covariates.
#'
#' @docType data
#' @usage data("pums_variables")
#'
#' @format A data frame with 40 rows and the following columns:
#' \describe{
#'   \item{\code{variable}}{The name of the variable.}
#'   \item{\code{description}}{Its description.}
#'   \item{\code{family}}{Its family. The variables of a family nearly determine one another, so they cannot define the
#'     groups and the outcome at the same time.}
#'   \item{\code{type}}{Either \code{"nominal"}, \code{"ordinal"} or \code{"continuous"}.}
#'   \item{\code{source}}{The variables of the PUMS from which it is built.}
#'   \item{\code{categories}}{A list with its categories. A categorical covariate uses these ones.}
#'   \item{\code{cross_categories}}{A list with the category that replaces each one of \code{categories} when the variable
#'     defines the groups or the outcome. They differ if a category has less than one twentieth of the persons.}
#' }
#'
#' @keywords datasets
#' @seealso [get_eim_pums], [pums_2024]
#' @examples
#' data("pums_variables")
#' pums_variables[, c("variable", "description", "family")]
#'
#' # Categories of a variable
#' i <- which(pums_variables$variable == "employment")
#' pums_variables$categories[[i]]
#' pums_variables$cross_categories[[i]]
#'
"pums_variables"
