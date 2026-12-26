/*
Copyright (c) 2025 fastei team

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/

#include "wrapper.h"
#include "bootstrap.h"
#include "dynamic_program.h"
#include "exact.h"
#include "main.h"
#include "parametric_main.h"
#include "parametric_se.h"
#include <R.h>
#include <R_ext/Random.h>
#include <Rcpp.h>
#include <Rinternals.h>

#ifndef Calloc
#define Calloc(n, type) ((type *)R_chk_calloc((size_t)(n), sizeof(type)))
#endif

#ifndef Free
#define Free(p) R_chk_free((void *)(p))
#endif

// ---- Helper Function: Convert R matrix to C matrix ---- //
static Matrix convertToMatrix(const Rcpp::NumericMatrix &mat)
{
    int rows = mat.nrow();
    int cols = mat.ncol();
    double *data = Calloc(rows * cols, double);
    if (data == NULL)
    {
        Rcpp::stop("Error: Failed to allocate memory for matrix conversion.");
    }
    std::memcpy(data, mat.begin(), rows * cols * sizeof(double));
    return {data, rows, cols};
}

// ---- Helper Function: Release matrix data ---- //
static void releaseMatrix(Matrix *mat)
{
    if (mat == NULL)
        return;
    if (mat->data != NULL)
    {
        Free(mat->data);
        mat->data = NULL;
    }
    mat->rows = 0;
    mat->cols = 0;
}

// R arrays have column-major layout; T[b, g, a] is row b + B * g of this matrix.
static Matrix convertGroupAttributes(const Rcpp::NumericVector &values, int ballots, int groups)
{
    Matrix result = {NULL, 0, 0};
    if (values.size() == 0)
        return result;
    Rcpp::IntegerVector dims = values.attr("dim");
    if (dims.size() != 3 || dims[0] != ballots || dims[1] != groups || dims[2] < 1)
        Rcpp::stop("T must have dimensions (ballot boxes, groups, covariates).");
    result.rows = ballots * groups;
    result.cols = dims[2];
    result.data = Calloc((size_t)result.rows * result.cols, double);
    std::memcpy(result.data, values.begin(), (size_t)result.rows * result.cols * sizeof(double));
    return result;
}

// ---- Helper Function: Initialize QMethodInput ---- //
QMethodInput initializeQMethodInput(const std::string &EMAlg, int samples, int step_size, int monte_iter,
                                    double monte_error, int miniterations, const std::string &monte_method,
                                    bool compute_ll, const std::string &LP_method, bool project_every, bool symmetric,
                                    const std::string &symmetric_weight_method)
{
    QMethodInput inputParams = {0}; // Default initialization

    if (EMAlg == "mcmc")
    {
        inputParams.S = samples;
        inputParams.M = step_size;
    }
    else if (EMAlg == "mvn_cdf")
    {
        inputParams.monteCarloIter = monte_iter;
        inputParams.errorThreshold = monte_error;
        inputParams.simulationMethod = strdup(monte_method.c_str());
    }
    inputParams.miniter = miniterations;
    inputParams.computeLL = compute_ll;
    inputParams.prob_cond = strdup(LP_method.c_str());
    inputParams.prob_cond_every = project_every; // Weights by default
    inputParams.symmetric = symmetric;
    inputParams.symmetric_weight_method = strdup(symmetric_weight_method.c_str());

    return inputParams;
}

// ---- Set Parameters ---- //
void RsetParameters(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix, Matrix *X, Matrix *W)
{
    if (candidate_matrix.nrow() == 0 || candidate_matrix.ncol() == 0)
        Rcpp::stop("Error: X matrix has zero dimensions!");

    if (group_matrix.nrow() == 0 || group_matrix.ncol() == 0)
        Rcpp::stop("Error: W matrix has zero dimensions!");

    *X = convertToMatrix(candidate_matrix);
    *W = convertToMatrix(group_matrix);
}

// ---- Run EM Algorithm ---- //
// [[Rcpp::export]]
Rcpp::List EMAlgorithmFull(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
                           Rcpp::String em_method, Rcpp::String probability_method,
                           Rcpp::IntegerVector maximum_iterations, Rcpp::NumericVector maximum_seconds,
                           Rcpp::NumericVector stopping_threshold, Rcpp::NumericVector log_stopping_threshold,
                           Rcpp::LogicalVector compute_ll, Rcpp::LogicalVector verbose, Rcpp::IntegerVector step_size,
                           Rcpp::IntegerVector samples, Rcpp::String monte_method, Rcpp::NumericVector monte_error,
                           Rcpp::IntegerVector monte_iter, Rcpp::IntegerVector miniterations, Rcpp::String LP_method,
                           Rcpp::LogicalVector project_every, Rcpp::NumericMatrix initial_probabilities,
                           Rcpp::LogicalVector symmetric, Rcpp::String symmetric_weight_method)
{
    std::string probabilityM = probability_method;
    std::string EMAlg = em_method;

    double timeIter = 0, logLLarr = 0;
    int totalIter = 0, finish = 0;
    Matrix X;
    Matrix W;
    Matrix P = convertToMatrix(initial_probabilities);
    RsetParameters(candidate_matrix, group_matrix, &X, &W);

    QMethodInput inputParams = initializeQMethodInput(
        EMAlg, samples[0], step_size[0], monte_iter[0], monte_error[0], miniterations[0], monte_method, compute_ll[0],
        LP_method, project_every[0], symmetric[0], std::string(symmetric_weight_method));

    EMContext *ctx = EMAlgoritm(&X, &W, probabilityM.c_str(), EMAlg.c_str(), stopping_threshold[0],
                                log_stopping_threshold[0], maximum_iterations[0], maximum_seconds[0], verbose[0],
                                &timeIter, &totalIter, &logLLarr, &finish, &P, &inputParams);

    Matrix *Pnew = &ctx->probabilities;
    double *qvalue = ctx->q;
    double *expected = ctx->predicted_votes;

    if (inputParams.simulationMethod != nullptr)
    {
        free((void *)inputParams.simulationMethod);
    }
    if (inputParams.prob_cond != nullptr)
    {
        free((void *)inputParams.prob_cond);
    }
    if (inputParams.symmetric_weight_method != nullptr)
    {
        free((void *)inputParams.symmetric_weight_method);
    }

    // ---- Create human-readable stopping reason ---- //
    const char *stop_reasons[] = {"Converged", "Maximum time reached", "Maximum iterations reached",
                                  "Non-finite log-likelihood"};
    const char *stopping_reason = (finish >= 0 && finish < 4) ? stop_reasons[finish] : "Unknown";

    Rcpp::NumericMatrix RfinalProbability(Pnew->rows, Pnew->cols, Pnew->data);

    std::size_t N = std::size_t(TOTAL_BALLOTS) * TOTAL_GROUPS * TOTAL_CANDIDATES;
    Rcpp::NumericVector condProb(N);
    for (std::size_t i = 0; i < N; ++i)
    {
        condProb[i] = qvalue[i];
    }
    Rcpp::NumericVector expectedOut(N);
    for (std::size_t i = 0; i < N; ++i)
    {
        expectedOut[i] = expected[i];
    }

    condProb.attr("dim") = Rcpp::IntegerVector::create(TOTAL_GROUPS, TOTAL_CANDIDATES, TOTAL_BALLOTS);
    expectedOut.attr("dim") = Rcpp::IntegerVector::create(TOTAL_GROUPS, TOTAL_CANDIDATES, TOTAL_BALLOTS);

    cleanup(ctx);
    releaseMatrix(&X);
    releaseMatrix(&W);
    releaseMatrix(&P);

    return Rcpp::List::create(Rcpp::_["result"] = RfinalProbability, Rcpp::_["log_likelihood"] = logLLarr,
                              Rcpp::_["total_iterations"] = totalIter, Rcpp::_["total_time"] = timeIter,
                              Rcpp::_["stopping_reason"] = stopping_reason, Rcpp::_["finish_id"] = finish,
                              Rcpp::_["q"] = condProb, Rcpp::_["expected_outcome"] = expectedOut);
}

// [[Rcpp::export]]
double EMLogLikFromProb(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
                        Rcpp::NumericMatrix probability_matrix, Rcpp::String em_method, Rcpp::IntegerVector step_size,
                        Rcpp::IntegerVector samples, Rcpp::String monte_method, Rcpp::NumericVector monte_error,
                        Rcpp::IntegerVector monte_iter, Rcpp::IntegerVector miniterations, Rcpp::String LP_method,
                        Rcpp::LogicalVector project_every)
{
    std::string EMAlg = em_method;
    Matrix X;
    Matrix W;
    Matrix P = convertToMatrix(probability_matrix);
    RsetParameters(candidate_matrix, group_matrix, &X, &W);

    QMethodInput inputParams =
        initializeQMethodInput(EMAlg, samples[0], step_size[0], monte_iter[0], monte_error[0], miniterations[0],
                               monte_method, true, LP_method, project_every[0], false, "average");

    double ll = computeLogLikForProbability(&X, &W, &P, EMAlg.c_str(), &inputParams);

    if (inputParams.simulationMethod != nullptr)
    {
        free((void *)inputParams.simulationMethod);
    }
    if (inputParams.prob_cond != nullptr)
    {
        free((void *)inputParams.prob_cond);
    }
    if (inputParams.symmetric_weight_method != nullptr)
    {
        free((void *)inputParams.symmetric_weight_method);
    }

    releaseMatrix(&X);
    releaseMatrix(&W);
    releaseMatrix(&P);
    return ll;
}

// ---- Run Bootstrapping Algorithm ---- //
// [[Rcpp::export]]
Rcpp::List bootstrapAlg(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
                        Rcpp::IntegerVector nboot, Rcpp::String em_method, Rcpp::String probability_method,
                        Rcpp::IntegerVector maximum_iterations, Rcpp::NumericVector maximum_seconds,
                        Rcpp::NumericVector stopping_threshold, Rcpp::NumericVector log_stopping_threshold,
                        Rcpp::LogicalVector compute_ll, Rcpp::LogicalVector verbose, Rcpp::IntegerVector step_size,
                        Rcpp::IntegerVector samples, Rcpp::String monte_method, Rcpp::NumericVector monte_error,
                        Rcpp::IntegerVector monte_iter, Rcpp::IntegerVector miniterations, Rcpp::String LP_method,
                        Rcpp::LogicalVector project_every, Rcpp::NumericMatrix initial_probabilities,
                        Rcpp::LogicalVector symmetric, Rcpp::String symmetric_weight_method)
{
    if (candidate_matrix.nrow() == 0 || candidate_matrix.ncol() == 0)
        Rcpp::stop("Error: X matrix has zero dimensions!");

    if (group_matrix.nrow() == 0 || group_matrix.ncol() == 0)
        Rcpp::stop("Error: W matrix has zero dimensions!");

    Matrix XR = convertToMatrix(candidate_matrix);
    Matrix WR = convertToMatrix(group_matrix);
    Matrix P = convertToMatrix(initial_probabilities);

    std::string probabilityM = probability_method;
    std::string EMAlg = em_method;
    // cleanGlobals(EMAlg, false); // Cleans leftovers

    QMethodInput inputParams =
        initializeQMethodInput(EMAlg, samples[0], step_size[0], monte_iter[0], monte_error[0], miniterations[0],
                               monte_method, compute_ll[0], LP_method, project_every[0], symmetric[0],
                               std::string(symmetric_weight_method));

    Matrix avgProb = {NULL, 0, 0};
    Matrix sdResult = bootstrapA(&XR, &WR, nboot[0], EMAlg.c_str(), probabilityM.c_str(), stopping_threshold[0],
                                 log_stopping_threshold[0], maximum_iterations[0], maximum_seconds[0], verbose[0], &P,
                                 &inputParams, &avgProb);
    if (inputParams.simulationMethod != nullptr)
    {
        free((void *)inputParams.simulationMethod);
    }
    if (inputParams.prob_cond != nullptr)
    {
        free((void *)inputParams.prob_cond);
    }
    if (inputParams.symmetric_weight_method != nullptr)
    {
        free((void *)inputParams.symmetric_weight_method);
    }

    // Convert to R's matrix
    Rcpp::NumericMatrix output(sdResult.rows, sdResult.cols);

    std::memcpy(output.begin(), // where to copy
                sdResult.data,  // source
                sdResult.rows * sdResult.cols * sizeof(double));

    Rcpp::NumericMatrix avg_output(avgProb.rows, avgProb.cols);

    std::memcpy(avg_output.begin(), // where to copy
                avgProb.data,       // source
                avgProb.rows * avgProb.cols * sizeof(double));

    freeMatrix(&sdResult);
    freeMatrix(&avgProb);
    releaseMatrix(&XR);
    releaseMatrix(&WR);
    releaseMatrix(&P);

    return Rcpp::List::create(Rcpp::_["sd"] = output, Rcpp::_["avg_prob"] = avg_output);
}

// ---- Data shared by the parametric entry points ---- //
struct ParametricData
{
    Matrix X;
    Matrix W;
    Matrix V;
    Matrix T;
    Matrix *T_ptr; // NULL when there are no T covariates
};

// `t_groups` is the number of groups indexing T: the columns of W, or of X in the reverse direction.
static ParametricData convertParametricData(const Rcpp::NumericMatrix &candidate_matrix,
                                            const Rcpp::NumericMatrix &group_matrix,
                                            const Rcpp::NumericMatrix &attribute_matrix,
                                            const Rcpp::NumericVector &group_attributes, int t_groups)
{
    if (candidate_matrix.nrow() == 0 || candidate_matrix.ncol() == 0)
        Rcpp::stop("Error: X matrix has zero dimensions!");

    if (group_matrix.nrow() == 0 || group_matrix.ncol() == 0)
        Rcpp::stop("Error: W matrix has zero dimensions!");

    ParametricData data;
    data.T = convertGroupAttributes(group_attributes, group_matrix.nrow(), t_groups);
    data.X = convertToMatrix(candidate_matrix);
    data.W = convertToMatrix(group_matrix);
    // A model without V has zero columns: createMatrix() and Calloc(0) must not be reached
    data.V = attribute_matrix.ncol() > 0 ? convertToMatrix(attribute_matrix)
                                         : Matrix{NULL, group_matrix.nrow(), 0};
    data.T_ptr = data.T.cols > 0 ? &data.T : NULL;
    return data;
}

static void releaseParametricData(ParametricData *data)
{
    releaseMatrix(&data->X);
    releaseMatrix(&data->W);
    releaseMatrix(&data->V);
    if (data->T.cols > 0)
        releaseMatrix(&data->T);
}

static Matrix convertTheta(const Rcpp::NumericVector &theta)
{
    Matrix result = {NULL, static_cast<int>(theta.size()), 1};
    if (theta.size() == 0)
        return result;
    result.data = Calloc(theta.size(), double);
    std::memcpy(result.data, theta.begin(), theta.size() * sizeof(double));
    return result;
}

static void releaseQMethodStrings(QMethodInput *params)
{
    if (params->simulationMethod != nullptr)
        free((void *)params->simulationMethod);
    if (params->prob_cond != nullptr)
        free((void *)params->prob_cond);
    if (params->symmetric_weight_method != nullptr)
        free((void *)params->symmetric_weight_method);
}

// Copies an array of `units` rows x cols matrices into a rows x cols x units array and releases it. NULL gives zeros.
static Rcpp::NumericVector consumeMatrixArray(Matrix *matrices, int rows, int cols, int units)
{
    Rcpp::NumericVector cube(rows * cols * units);
    cube.attr("dim") = Rcpp::IntegerVector::create(rows, cols, units);
    if (matrices == NULL)
        return cube;
    for (int s = 0; s < units; ++s)
    {
        std::memcpy(cube.begin() + (R_xlen_t)s * rows * cols, matrices[s].data, sizeof(double) * rows * cols);
        freeMatrix(&matrices[s]);
    }
    Free(matrices);
    return cube;
}

static Rcpp::NumericVector consumeTheta(Matrix *theta)
{
    Rcpp::NumericVector result(theta->rows);
    std::memcpy(result.begin(), theta->data, sizeof(double) * theta->rows);
    releaseMatrix(theta);
    return result;
}

// Same messages as the non-parametric EM
static const char *parametricStoppingReason(int finish)
{
    const char *reasons[] = {"Converged", "Maximum time reached", "Maximum iterations reached",
                             "Non-finite log-likelihood"};
    return (finish >= 0 && finish < 4) ? reasons[finish] : "Unknown";
}

// ---- Run Parametric EM Algorithm ---- //
// [[Rcpp::export]]
Rcpp::List EMAlgorithmParametric(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
                                 Rcpp::NumericMatrix attribute_matrix, Rcpp::NumericVector group_attributes,
                                 Rcpp::NumericVector theta, Rcpp::LogicalVector free_theta,
                                 Rcpp::IntegerVector maximum_iterations,
                                 Rcpp::NumericVector maximum_seconds, Rcpp::NumericVector log_stopping_threshold,
                                 Rcpp::NumericVector param_threshold, Rcpp::String parametric_convergence,
                                 Rcpp::IntegerVector maximum_newton, Rcpp::LogicalVector verbose,
                                 Rcpp::String LP_method, Rcpp::LogicalVector project_every, Rcpp::String em_method,
                                 Rcpp::String monte_method, Rcpp::NumericVector monte_error,
                                 Rcpp::IntegerVector monte_iter, Rcpp::LogicalVector reverse)
{
    ParametricData data = convertParametricData(candidate_matrix, group_matrix, attribute_matrix, group_attributes,
                                                reverse[0] ? candidate_matrix.ncol() : group_matrix.ncol());
    Matrix thetaR = convertTheta(theta);
    std::string adjust_prob_cond_method = LP_method;
    std::string EMAlg = em_method;
    std::string parametricConvergence = parametric_convergence;
    std::string monteMethod = monte_method;
    QMethodInput inputParams =
        initializeQMethodInput(EMAlg, 1000, 3000, monte_iter[0], monte_error[0], 0, monteMethod, false,
                               adjust_prob_cond_method, project_every[0], false, "average");

    double elapsed = 0.0;
    int total_iter = 0;
    int finish = 2;
    double logLikelihood = 0.0;
    Matrix *condProbMat = NULL;
    Matrix *expectedMat = NULL;
    Matrix *finalProb = EM_Algorithm(
        &data.X, &data.W, &data.V, data.T_ptr, &thetaR, LOGICAL(free_theta), maximum_iterations[0], maximum_seconds[0],
        log_stopping_threshold[0], param_threshold[0], parametricConvergence.c_str(), maximum_newton[0], verbose[0],
        &elapsed, &total_iter, &finish, &logLikelihood, &condProbMat, &expectedMat, adjust_prob_cond_method.c_str(),
        project_every[0], EMAlg.c_str(), &inputParams, reverse[0]);

    // ---- Build the (g x c x b) arrays ---- //
    const int B = group_matrix.nrow();
    const int G = group_matrix.ncol();
    const int C = candidate_matrix.ncol();
    Rcpp::NumericVector probArr = consumeMatrixArray(finalProb, G, C, B);
    Rcpp::NumericVector condProb = consumeMatrixArray(condProbMat, G, C, B);
    Rcpp::NumericVector expectedOut = consumeMatrixArray(expectedMat, G, C, B);
    Rcpp::NumericVector thetaOut = consumeTheta(&thetaR);

    releaseParametricData(&data);
    releaseQMethodStrings(&inputParams);

    return Rcpp::List::create(Rcpp::_["prob"] = probArr, Rcpp::_["cond_prob"] = condProb,
                              Rcpp::_["expected_outcome"] = expectedOut, Rcpp::_["theta"] = thetaOut,
                              Rcpp::_["time"] = elapsed, Rcpp::_["iter"] = total_iter,
                              Rcpp::_["logLik"] = logLikelihood, Rcpp::_["finish_id"] = finish,
                              Rcpp::_["stopping_reason"] = parametricStoppingReason(finish));
}

// ---- Run Joint Symmetric Parametric EM Algorithm ---- //
// [[Rcpp::export]]
Rcpp::List EMAlgorithmParametricSymmetric(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
                                          Rcpp::NumericMatrix attribute_matrix, Rcpp::NumericVector group_attributes,
                                          Rcpp::NumericVector theta, Rcpp::NumericVector theta_inv,
                                          Rcpp::IntegerVector maximum_iterations,
                                          Rcpp::NumericVector maximum_seconds,
                                          Rcpp::NumericVector log_stopping_threshold,
                                          Rcpp::NumericVector param_threshold, Rcpp::String parametric_convergence,
                                          Rcpp::IntegerVector maximum_newton, Rcpp::LogicalVector verbose,
                                          Rcpp::String LP_method, Rcpp::LogicalVector project_every,
                                          Rcpp::String em_method, Rcpp::String monte_method,
                                          Rcpp::NumericVector monte_error, Rcpp::IntegerVector monte_iter)
{
    ParametricData data = convertParametricData(candidate_matrix, group_matrix, attribute_matrix, group_attributes,
                                                group_matrix.ncol());
    Matrix thetaR = convertTheta(theta);
    Matrix thetaInvR = convertTheta(theta_inv);
    std::string adjust_prob_cond_method = LP_method;
    std::string EMAlg = em_method;
    std::string parametricConvergence = parametric_convergence;
    std::string monteMethod = monte_method;
    QMethodInput inputParams =
        initializeQMethodInput(EMAlg, 1000, 3000, monte_iter[0], monte_error[0], 0, monteMethod, false,
                               adjust_prob_cond_method, project_every[0], true, "joint");

    double elapsed = 0.0;
    int total_iter = 0;
    int finish = 2;
    double logLikelihood = 0.0;
    Matrix *condProbMat = NULL;
    Matrix *expectedMat = NULL;
    Matrix *finalProb = EM_Algorithm_Symmetric(
        &data.X, &data.W, &data.V, data.T_ptr, &thetaR, &thetaInvR, maximum_iterations[0], maximum_seconds[0],
        log_stopping_threshold[0], param_threshold[0], parametricConvergence.c_str(), maximum_newton[0], verbose[0],
        &elapsed, &total_iter, &finish, &logLikelihood, &condProbMat, &expectedMat, adjust_prob_cond_method.c_str(),
        project_every[0], EMAlg.c_str(), &inputParams);

    // ---- Build the (g x c x b) arrays ---- //
    const int B = group_matrix.nrow();
    const int G = group_matrix.ncol();
    const int C = candidate_matrix.ncol();
    Rcpp::NumericVector probArr = consumeMatrixArray(finalProb, G, C, B);
    Rcpp::NumericVector condProb = consumeMatrixArray(condProbMat, G, C, B);
    Rcpp::NumericVector expectedOut = consumeMatrixArray(expectedMat, G, C, B);
    Rcpp::NumericVector thetaOut = consumeTheta(&thetaR);

    releaseMatrix(&thetaInvR);
    releaseParametricData(&data);
    releaseQMethodStrings(&inputParams);

    return Rcpp::List::create(Rcpp::_["prob"] = probArr, Rcpp::_["cond_prob"] = condProb,
                              Rcpp::_["expected_outcome"] = expectedOut, Rcpp::_["theta"] = thetaOut,
                              Rcpp::_["time"] = elapsed, Rcpp::_["iter"] = total_iter,
                              Rcpp::_["logLik"] = logLikelihood, Rcpp::_["finish_id"] = finish,
                              Rcpp::_["stopping_reason"] = parametricStoppingReason(finish));
}

// ---- Starting alpha of the parametric model ---- //
// [[Rcpp::export]]
Rcpp::NumericMatrix initialAlpha(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
                                 Rcpp::String method)
{
    Matrix X = convertToMatrix(candidate_matrix);
    Matrix W = convertToMatrix(group_matrix);
    Rcpp::NumericMatrix alpha(W.cols, X.cols - 1);
    initial_alpha(method.get_cstring(), &X, &W, W.cols, alpha.begin());
    releaseMatrix(&X);
    releaseMatrix(&W);
    return alpha;
}

// ---- Run Parametric Bootstrapping Algorithm ---- //
// [[Rcpp::export]]
Rcpp::List bootstrapParametricAlg(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
                                  Rcpp::NumericMatrix attribute_matrix, Rcpp::NumericVector group_attributes,
                                  Rcpp::NumericVector theta, Rcpp::NumericVector theta_inv,
                                  Rcpp::String initial, Rcpp::String initial_inv, Rcpp::LogicalVector free_theta,
                                  Rcpp::IntegerVector maximum_iterations, Rcpp::IntegerVector nboot, Rcpp::NumericVector maximum_seconds,
                                  Rcpp::NumericVector log_stopping_threshold, Rcpp::NumericVector param_threshold,
                                  Rcpp::String parametric_convergence, Rcpp::IntegerVector maximum_newton,
                                  Rcpp::LogicalVector verbose, Rcpp::String LP_method,
                                  Rcpp::LogicalVector project_every, Rcpp::String em_method,
                                  Rcpp::LogicalVector symmetric, Rcpp::String symmetric_weight_method)
{
    ParametricData data =
        convertParametricData(candidate_matrix, group_matrix, attribute_matrix, group_attributes, group_matrix.ncol());
    Matrix thetaR = convertTheta(theta);
    Matrix thetaInvR = convertTheta(theta_inv);
    std::string adjust_prob_cond_method = LP_method;
    std::string EMAlg = em_method;
    std::string parametricConvergence = parametric_convergence;
    std::string symmetricWeightMethod = symmetric_weight_method;

    Matrix sdTheta = {NULL, 0, 0};
    Matrix sdThetaInv = {NULL, 0, 0};
    bootstrapParametric(&data.X, &data.W, &data.V, data.T_ptr, &thetaR, &thetaInvR, initial.get_cstring(),
                        initial_inv.get_cstring(), LOGICAL(free_theta), nboot[0],
                        maximum_iterations[0], maximum_seconds[0], log_stopping_threshold[0], param_threshold[0],
                        parametricConvergence.c_str(), maximum_newton[0], verbose[0], &sdTheta, &sdThetaInv,
                        adjust_prob_cond_method.c_str(), project_every[0], EMAlg.c_str(), symmetric[0],
                        symmetricWeightMethod.c_str());

    Rcpp::List result = Rcpp::List::create(Rcpp::_["sd_theta"] = consumeTheta(&sdTheta));
    if (sdThetaInv.data != NULL)
        result["sd_theta_inv"] = consumeTheta(&sdThetaInv);

    releaseMatrix(&thetaR);
    releaseMatrix(&thetaInvR);
    releaseParametricData(&data);
    return result;
}

// ---- Standard errors of the parametric model ---- //

static SEInput makeSEInput(ParametricData *data, const std::string &em_method, const QMethodInput &params,
                           const std::string &adjust_method)
{
    SEInput input;
    input.X = &data->X;
    input.W = &data->W;
    input.V = &data->V;
    input.T = data->T_ptr;
    input.q_method = em_method.c_str();
    input.q_params = params;
    input.adjust_method = adjust_method.c_str();
    return input;
}

// [[Rcpp::export]]
Rcpp::List EStepParametric(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
                           Rcpp::NumericMatrix attribute_matrix, Rcpp::NumericVector group_attributes,
                           Rcpp::NumericVector theta, Rcpp::String em_method, Rcpp::String monte_method,
                           Rcpp::NumericVector monte_error, Rcpp::IntegerVector monte_iter, Rcpp::String LP_method)
{
    ParametricData data = convertParametricData(candidate_matrix, group_matrix, attribute_matrix, group_attributes,
                                                group_matrix.ncol());
    std::string method = em_method;
    std::string adjust = LP_method;
    std::string monteMethod = monte_method;
    QMethodInput params = initializeQMethodInput(method, 1000, 3000, monte_iter[0], monte_error[0], 0, monteMethod,
                                                 false, adjust, false, false, "average");
    SEInput input = makeSEInput(&data, method, params, adjust);

    const int B = group_matrix.nrow();
    const int G = group_matrix.ncol();
    const int C = candidate_matrix.ncol();
    Rcpp::NumericVector p(B * G * C), q_raw(B * G * C), q(B * G * C);
    Rcpp::IntegerVector dims = Rcpp::IntegerVector::create(G, C, B);
    p.attr("dim") = dims;
    q_raw.attr("dim") = dims;
    q.attr("dim") = dims;

    se_e_step(&input, theta.begin(), p.begin(), q_raw.begin(), q.begin());

    releaseParametricData(&data);
    releaseQMethodStrings(&params);
    return Rcpp::List::create(Rcpp::_["p"] = p, Rcpp::_["q_raw"] = q_raw, Rcpp::_["q"] = q);
}

// [[Rcpp::export]]
Rcpp::List OakesTermsParametric(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
                                Rcpp::NumericMatrix attribute_matrix, Rcpp::NumericVector group_attributes,
                                Rcpp::NumericVector theta, Rcpp::NumericVector h, Rcpp::String em_method,
                                Rcpp::String monte_method, Rcpp::NumericVector monte_error,
                                Rcpp::IntegerVector monte_iter, Rcpp::String LP_method)
{
    ParametricData data = convertParametricData(candidate_matrix, group_matrix, attribute_matrix, group_attributes,
                                                group_matrix.ncol());
    std::string method = em_method;
    std::string adjust = LP_method;
    std::string monteMethod = monte_method;
    QMethodInput params = initializeQMethodInput(method, 1000, 3000, monte_iter[0], monte_error[0], 0, monteMethod,
                                                 false, adjust, false, false, "average");
    SEInput input = makeSEInput(&data, method, params, adjust);

    const int d = theta.size();
    Rcpp::NumericMatrix H_Q(d, d), D(d, d), U_b(group_matrix.nrow(), d);
    Rcpp::IntegerVector regime_changes(d);
    OakesTerms terms;
    terms.H_Q = H_Q.begin();
    terms.D = D.begin();
    terms.U_b = U_b.begin();
    terms.regime_changes = regime_changes.begin();

    oakes_terms(&input, theta.begin(), h.begin(), &terms);

    releaseParametricData(&data);
    releaseQMethodStrings(&params);
    return Rcpp::List::create(Rcpp::_["H_Q"] = H_Q, Rcpp::_["D"] = D, Rcpp::_["U_b"] = U_b,
                              Rcpp::_["regime_changes"] = regime_changes,
                              Rcpp::_["units_projected"] = terms.units_projected,
                              Rcpp::_["units_lp"] = terms.units_lp, Rcpp::_["units_kl"] = terms.units_kl,
                              Rcpp::_["units_changed"] = terms.units_changed);
}

// [[Rcpp::export]]
Rcpp::NumericVector LocalVarianceParametric(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
                                            Rcpp::NumericMatrix attribute_matrix,
                                            Rcpp::NumericVector group_attributes, Rcpp::NumericVector theta,
                                            Rcpp::NumericVector h, Rcpp::String em_method, Rcpp::String monte_method,
                                            Rcpp::NumericVector monte_error, Rcpp::IntegerVector monte_iter,
                                            Rcpp::String LP_method, Rcpp::NumericMatrix vcov)
{
    ParametricData data = convertParametricData(candidate_matrix, group_matrix, attribute_matrix, group_attributes,
                                                group_matrix.ncol());
    std::string method = em_method;
    std::string adjust = LP_method;
    std::string monteMethod = monte_method;
    QMethodInput params = initializeQMethodInput(method, 1000, 3000, monte_iter[0], monte_error[0], 0, monteMethod,
                                                 false, adjust, false, false, "average");
    SEInput input = makeSEInput(&data, method, params, adjust);

    const int B = group_matrix.nrow();
    const int G = group_matrix.ncol();
    const int C = candidate_matrix.ncol();
    Rcpp::NumericVector var_q(B * G * C);
    var_q.attr("dim") = Rcpp::IntegerVector::create(G, C, B);

    local_variances(&input, theta.begin(), h.begin(), vcov.begin(), var_q.begin());

    releaseParametricData(&data);
    releaseQMethodStrings(&params);
    return var_q;
}

// [[Rcpp::export]]
Rcpp::List DeltaMethodParametric(Rcpp::NumericMatrix group_matrix, Rcpp::NumericMatrix attribute_matrix,
                                 Rcpp::NumericVector group_attributes, Rcpp::NumericVector theta,
                                 Rcpp::IntegerVector candidates, Rcpp::NumericMatrix vcov)
{
    Matrix W = convertToMatrix(group_matrix);
    Matrix V = attribute_matrix.ncol() > 0 ? convertToMatrix(attribute_matrix)
                                           : Matrix{NULL, group_matrix.nrow(), 0};
    Matrix T = convertGroupAttributes(group_attributes, group_matrix.nrow(), group_matrix.ncol());

    const int B = group_matrix.nrow();
    const int G = group_matrix.ncol();
    const int C = candidates[0];
    Rcpp::NumericVector var_p(B * G * C);
    var_p.attr("dim") = Rcpp::IntegerVector::create(G, C, B);
    Rcpp::NumericMatrix var_p_bar(G, C), grad_p_bar(G * C, theta.size());

    delta_method_p(&W, &V, T.cols > 0 ? &T : NULL, theta.begin(), C, vcov.begin(), var_p.begin(), var_p_bar.begin(),
                   grad_p_bar.begin());

    releaseMatrix(&W);
    releaseMatrix(&V);
    if (T.cols > 0)
        releaseMatrix(&T);
    return Rcpp::List::create(Rcpp::_["var_p"] = var_p, Rcpp::_["var_p_bar"] = var_p_bar,
                              Rcpp::_["grad_p_bar"] = grad_p_bar);
}

// ---- Run Group Aggregation Algorithm ---- //
// [[Rcpp::export]]
Rcpp::List groupAgg(Rcpp::String sd_statistic, Rcpp::NumericVector sd_threshold, Rcpp::LogicalVector feasible,
                    Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix, Rcpp::IntegerVector nboot,
                    Rcpp::String em_method, Rcpp::String probability_method, Rcpp::IntegerVector maximum_iterations,
                    Rcpp::NumericVector maximum_seconds, Rcpp::NumericVector stopping_threshold,
                    Rcpp::NumericVector log_stopping_threshold, Rcpp::LogicalVector compute_ll,
                    Rcpp::LogicalVector verbose, Rcpp::IntegerVector step_size, Rcpp::IntegerVector samples,
                    Rcpp::String monte_method, Rcpp::NumericVector monte_error, Rcpp::IntegerVector monte_iter,
                    Rcpp::IntegerVector miniterations, Rcpp::String LP_method, Rcpp::LogicalVector project_every,
                    Rcpp::NumericMatrix initial_probabilities)
{
    if (candidate_matrix.nrow() == 0 || candidate_matrix.ncol() == 0)
        Rcpp::stop("Error: X matrix has zero dimensions!");

    if (group_matrix.nrow() == 0 || group_matrix.ncol() == 0)
        Rcpp::stop("Error: W matrix has zero dimensions!");

    Matrix XR = convertToMatrix(candidate_matrix);
    Matrix WR = convertToMatrix(group_matrix);
    // Matrix P = createMatrix(WR.cols, XR.rows); // Empty initial probabilities
    Matrix P = convertToMatrix(initial_probabilities);

    std::string probabilityM = probability_method;
    std::string EMAlg = em_method;
    std::string aggMet = sd_statistic;
    // cleanGlobals(EMAlg, false); // Cleans leftovers

    QMethodInput inputParams =
        initializeQMethodInput(EMAlg, samples[0], step_size[0], monte_iter[0], monte_error[0], miniterations[0],
                               monte_method, compute_ll[0], LP_method, project_every[0], false, "average");

    // We'll hold the boundary indices here
    int G = WR.cols;
    int *cuttingBuffer = Calloc(G, int);
    int usedCuts = 0; // how many boundaries we actually use
    bool bestResult = false;

    EMContext *ctx = createEMContext(&XR, &WR, EMAlg.c_str(), inputParams);
    Matrix sdResult =
        aggregateGroups(ctx, cuttingBuffer, &usedCuts, &bestResult, sd_threshold[0], aggMet.c_str(), feasible[0],
                        nboot[0], probabilityM.c_str(), EMAlg.c_str(), stopping_threshold[0], log_stopping_threshold[0],
                        maximum_iterations[0], maximum_seconds[0], verbose[0], &P, &inputParams);
    if (inputParams.simulationMethod != nullptr)
    {
        free((void *)inputParams.simulationMethod);
    }
    if (inputParams.prob_cond != nullptr)
    {
        free((void *)inputParams.prob_cond);
    }
    if (inputParams.symmetric_weight_method != nullptr)
    {
        free((void *)inputParams.symmetric_weight_method);
    }
    // Convert to R's matrix
    Rcpp::NumericMatrix output(sdResult.rows, sdResult.cols);

    std::memcpy(output.begin(), // where to copy
                sdResult.data,  // source
                sdResult.rows * sdResult.cols * sizeof(double));
    // Convert to R's integer vector
    Rcpp::IntegerVector result(usedCuts);
    for (int i = 0; i < usedCuts; i++)
    {
        result[i] = cuttingBuffer[i];
    }

    // Free native memory
    freeMatrix(&sdResult);
    Free(cuttingBuffer);
    releaseMatrix(&XR);
    releaseMatrix(&WR);
    releaseMatrix(&P);

    return Rcpp::List::create(Rcpp::_["bootstrap_result"] = output, Rcpp::_["indices"] = result,
                              Rcpp::_["best_result"] = bestResult);
}

// ---- Run Greedy Group Aggregation Algorithm ---- //
// [[Rcpp::export]]
Rcpp::List groupAggGreedy(Rcpp::String sd_statistic, Rcpp::NumericVector sd_threshold,
                          Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
                          Rcpp::IntegerVector nboot, Rcpp::String em_method, Rcpp::String probability_method,
                          Rcpp::IntegerVector maximum_iterations, Rcpp::NumericVector maximum_seconds,
                          Rcpp::NumericVector stopping_threshold, Rcpp::NumericVector log_stopping_threshold,
                          Rcpp::NumericVector compute_ll, Rcpp::LogicalVector verbose, Rcpp::IntegerVector step_size,
                          Rcpp::IntegerVector samples, Rcpp::String monte_method, Rcpp::NumericVector monte_error,
                          Rcpp::IntegerVector monte_iter, Rcpp::IntegerVector miniterations, Rcpp::String LP_method,
                          Rcpp::LogicalVector project_every)
{

    if (candidate_matrix.nrow() == 0 || candidate_matrix.ncol() == 0)
        Rcpp::stop("Error: X matrix has zero dimensions!");

    if (group_matrix.nrow() == 0 || group_matrix.ncol() == 0)
        Rcpp::stop("Error: W matrix has zero dimensions!");

    Matrix XR = convertToMatrix(candidate_matrix);
    Matrix WR = convertToMatrix(group_matrix);
    Matrix P = createMatrix(WR.cols, XR.rows); // Empty initial probabilities

    std::string probabilityM = probability_method;
    std::string EMAlg = em_method;
    std::string set_method = sd_statistic;
    // cleanGlobals(EMAlg, false); // Cleans leftovers

    // Prepare the out-parameters as C++ local variables
    double bestLogLL = 0.0;
    double bestTime = 0.0;
    double *bestQ = NULL;
    double *bestExpected = NULL;
    int finishReason = 0;
    int totalIter = 0;

    // Stores returned partition boundaries. The exhaustive search can return
    // one boundary per original group, so this needs G slots, not G - 1 cuts.
    int G = WR.cols;
    int *boundaries = Calloc(G, int);
    int numCuts = 0;
    Matrix *bestBootstrap = NULL;

    QMethodInput inputParams =
        initializeQMethodInput(EMAlg, samples[0], step_size[0], monte_iter[0], monte_error[0], miniterations[0],
                               monte_method, compute_ll[0], LP_method, project_every[0], false, "average");

    Matrix greedyP =
        aggregateGroupsExhaustive(&XR, &WR, boundaries, &numCuts, set_method.c_str(), nboot[0], sd_threshold[0],
                                  probabilityM.c_str(), EMAlg.c_str(), stopping_threshold[0], log_stopping_threshold[0],
                                  verbose[0], maximum_iterations[0], maximum_seconds[0], &P, &inputParams, &bestLogLL,
                                  &bestQ, &bestExpected, &bestBootstrap, &bestTime, &finishReason, &totalIter);

    if (inputParams.simulationMethod != nullptr)
    {
        free((void *)inputParams.simulationMethod);
    }
    if (inputParams.prob_cond != nullptr)
    {
        free((void *)inputParams.prob_cond);
    }
    if (inputParams.symmetric_weight_method != nullptr)
    {
        free((void *)inputParams.symmetric_weight_method);
    }

    if (numCuts == 0) // Case where there's not any match
    {
        freeMatrix(&greedyP);
        releaseMatrix(&XR);
        releaseMatrix(&WR);
        releaseMatrix(&P);
        Free(boundaries);
        return Rcpp::List::create(Rcpp::_["indices"] = Rcpp::IntegerVector::create(-1));
    }

    // ---- Create human-readable stopping reason ---- //
    const char *stop_reasons[] = {"Converged", "Log-likelihood decrease", "Maximum time reached",
                                  "Maximum iterations reached"};
    const char *stopping_reason = (finishReason >= 0 && finishReason < 4) ? stop_reasons[finishReason] : "Unknown";

    Rcpp::NumericMatrix probabilities(greedyP.rows, greedyP.cols);

    std::memcpy(probabilities.begin(), // where to copy
                greedyP.data,          // source
                greedyP.rows * greedyP.cols * sizeof(double));

    Rcpp::NumericMatrix bootstrapSol(bestBootstrap->rows, bestBootstrap->cols);

    std::memcpy(bootstrapSol.begin(), // where to copy
                bestBootstrap->data,  // source
                bestBootstrap->rows * bestBootstrap->cols * sizeof(double));

    std::size_t N = std::size_t(WR.rows) * greedyP.rows * greedyP.cols;
    Rcpp::NumericVector condProb(N);
    for (std::size_t i = 0; i < N; ++i)
    {
        condProb[i] = bestQ[i];
    }
    Rcpp::NumericVector expectedOut(N);
    for (std::size_t i = 0; i < N; ++i)
    {
        expectedOut[i] = bestExpected[i];
    }
    condProb.attr("dim") = Rcpp::IntegerVector::create(greedyP.rows, greedyP.cols, WR.rows);
    expectedOut.attr("dim") = Rcpp::IntegerVector::create(greedyP.rows, greedyP.cols, WR.rows);

    // condProb.attr("dim") = Rcpp::IntegerVector::create(WR.rows, greedyP.rows, XR.rows); // (b, A, c)
    Free(bestQ);
    Free(bestExpected);
    freeMatrix(&greedyP);
    freeMatrix(bestBootstrap);
    Free(bestBootstrap);
    releaseMatrix(&XR);
    releaseMatrix(&WR);
    releaseMatrix(&P);

    // Convert to R's integer vector
    Rcpp::IntegerVector result(numCuts);
    for (int i = 0; i < numCuts; i++)
    {
        result[i] = boundaries[i];
    }

    Free(boundaries);

    return Rcpp::List::create(Rcpp::_["probabilities"] = probabilities, Rcpp::_["log_likelihood"] = bestLogLL,
                              Rcpp::_["total_iterations"] = totalIter, Rcpp::_["total_time"] = bestTime,
                              Rcpp::_["stopping_reason"] = stopping_reason, Rcpp::_["finish_id"] = finishReason,
                              Rcpp::_["q"] = condProb, Rcpp::_["expected_outcome"] = expectedOut,
                              Rcpp::_["indices"] = result, Rcpp::_["bootstrap_sol"] = bootstrapSol);
}

// ---- Computes the exact log-likelihood ---- //
// Rcpp::NumericVector computeExactLL(Rcpp::NumericMatrix candidate_matrix, Rcpp::NumericMatrix group_matrix,
//                                    Rcpp::NumericMatrix prob_matrix)
// {
//     if (candidate_matrix.nrow() == 0 || candidate_matrix.ncol() == 0)
//         Rcpp::stop("Error: X matrix has zero dimensions!");
//
//     if (group_matrix.nrow() == 0 || group_matrix.ncol() == 0)
//         Rcpp::stop("Error: W matrix has zero dimensions!");
//
//     Matrix XR = convertToMatrix(candidate_matrix);
//     Matrix WR = convertToMatrix(group_matrix);
//     Matrix PR = convertToMatrix(prob_matrix);
//
//     EMContext *ctx = createEMContext(&XR, &WR, "exact", (QMethodInput){0});
//     ctx->probabilities = PR;
//
//     double ll = computeExactLoglikelihood(ctx);
//
//     cleanup(ctx);
//
//     Rcpp::NumericVector result(1);
//     result[0] = ll;
//
//     return result;
// }
