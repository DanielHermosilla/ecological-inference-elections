# *Methods for "An accurate, fast, and scalable ecological inference algorithm for the RxC case".*

<!-- badges: start -->

[![R-CMD-check-Windows](https://img.shields.io/github/actions/workflow/status/DanielHermosilla/ecological-inference-elections/R-CMD-check-windows.yaml?branch=main&label=Windows)](https://github.com/DanielHermosilla/ecological-inference-elections/actions)
[![R-CMD-check-macOS](https://img.shields.io/github/actions/workflow/status/DanielHermosilla/ecological-inference-elections/R-CMD-check-macos.yaml?branch=main&label=macOS)](https://github.com/DanielHermosilla/ecological-inference-elections/actions)
[![CRAN_Status_Badge](https://www.r-pkg.org/badges/version/fastei)](https://CRAN.R-project.org/package=fastei)

<!-- badges: end -->

The following library includes a method (`run_em`) to solve the R×C Ecological Inference problem by using the EM algorithm with different approximation methods for the E-Step. It supports two models:

- **Non-parametric**: Estimates a single probability matrix, common to all the ballot boxes. It only requires the votes of each candidate (`X`) and the voters of each group (`W`).

- **Parametric**: Estimates a probability matrix for each ballot box, which depends on covariates through a multinomial logit. The covariates can describe the ballot box, with an effect that is common to all groups (`V`), or each group within the ballot box, with a different effect for each group (`T`). It is used when `V` or `T` is provided.

The standard deviation of the estimated probabilities can be computed using bootstrapping (`bootstrap`). For the parametric model, `standard_errors` computes the standard errors without bootstrapping, `linear_hypothesis` tests hypotheses on the coefficients, and `covariate_impact` measures the effect of a covariate on the probabilities.

It also provides a function that generates synthetic election data (`simulate_election`) and a function that imports real election data (`get_eim_chile`) from the Chilean first-round presidential election of 2021. For problems where the true cross counts are known, `get_eim_pums` builds instances with covariates from the American Community Survey.

The setting in which the documentation presents the Ecological Inference problem is an election context where for a set of ballot-boxes we observe (i) the votes obtained by each candidate and (ii) the number of voters of each demographic group (for example, these can be defined by age ranges or sex). See [Ubilla Pavez, P., Hermosilla, D. and Thraves, C. (2026): "An accurate, fast, and scalable ecological inference algorithm for the R×C case". Statistics and Computing, 36, Article 195.](https://link.springer.com/article/10.1007/s11222-026-10946-1).

The methods to compute the conditional probabilities of the E-Step included in this package are the following. All of them are available for both models, except `mcmc`, which is only for the non-parametric one:

- **Markov Chain Monte Carlo** (`mcmc`): Performs MCMC to sample vote outcomes for each ballot-box consistent with the observed data. This sample is used to estimate the conditional probability of the E-Step.

- **Multivariate Normal PDF** (`mvn_pdf`): Uses the PDF of a Multivariate Normal to approximate the conditional probability.

- **Multivariate Normal CDF** (`mvn_cdf`): Uses the CDF of a Multivariate Normal to approximate the conditional probability.

- **Multinomial** (`mult`): A single Multinomial is used to approximate the sum of Multinomial distributions.

- **Exact** (`exact`): Solves the E-Step exactly using the Total Probability Law, which requires enumerating an exponential number of terms.

On average, the Multinomial method is the most efficient and precise. Its precision matches the Exact method.

The documentation uses the following notation:

- `b`: number of ballot boxes.
- `g`: number of demographic groups.
- `c`: number of candidates.
- `a`: number of aggregated macro-groups, or number of covariates in the parametric model.

To learn more about `fastei`, please consult the available vignettes:

```r
browseVignettes("fastei")
```

Additionally, it is possible to browse the full documentation on the [library website](https://danielhermosilla.github.io/ecological-inference-elections/).

### How the code is organized

The user interface is in `R/` and the algorithms are written in C, in `src/`.

![Structure of the code: the R functions call the EM algorithm in C through wrapper.cpp](man/figures/architecture.svg)

The role of each file and its main functions are described in [CONTRIBUTING.md](https://github.com/DanielHermosilla/ecological-inference-elections/blob/main/CONTRIBUTING.md).

### Installation

It can either be installed from source by running `devtools::install_github("DanielHermosilla/ecological-inference-elections)` or by the CRAN repository `install.packages("fastei")`. Fortran support is required, usually, shipped by R itself. 
