#ifndef BOOTSTRAP_H
#define BOOTSTRAP_H

#ifdef __cplusplus

extern "C"
{
#endif

#include "globals.h"
#include "main.h"
#include "utils_matrix.h"

    /**
     *  Returns an array of col-major matrices with bootstrapped matrices.
     *
     * @param[in] xmat The original X array
     * @param[in] wmat The original W array
     * @param[in] bootiter The amount of iterations for bootstrapping
     * @param[in] p_method The method for obtaining the initial probability
     * @param[in] q_method Pointer to a string that indicates the method or calculating "q". Currently it supports "Hit
     * and Run", "mult", "mvn_cdf", "mvn_pdf" and "exact" methods.
     * @param[in] convergence Threshold value for convergence. Usually it's set to 0.001.
     * @param[in] maxIter Integer with a threshold of maximum iterations. Usually it's set to 100.
     * @param[in] maxSeconds Double with the value of the maximum amount of seconds to use.
     * @param[in] verbose Wether to verbose useful outputs.
     * @param[in, out] time The time that the algorithm took.
     * @param[in, out] iterTotal Total amount of iterations.
     * @param[in, out] logLLarr The loglikelihood array
     * @param[in, out] finishing_reason The reason that the algorithm has been stopped. It can either be 0, 1, 2, 3,
     * representing a normal convergence, log likelihood decrease, maximum time reached and maximum iterations reached,
     * respectively.
     * @param[out] avgProbOut Optional pointer to store the average probability matrix from the bootstrap iterations.
     *
     *
     * @return Matrix with the bootstrap standard deviations for each probability component.
     */
    Matrix bootstrapA(const Matrix *xmat, const Matrix *wmat, int bootiter, const char *q_method, const char *p_method,
                      const double convergence, const double log_convergence, const int maxIter,
                      const double maxSeconds, const bool verbose, Matrix *probMatrix, QMethodInput *inputParams,
                      Matrix *avgProbOut);

    Matrix bootSingleMat(Matrix *xmat, Matrix *wmat, int bootiter, const bool verbose);

    // `theta` and `sdTheta` are column vectors in the order described in parametric_main.c. `sdThetaInv` is only filled
    // when the directions are estimated separately. `free_theta` is the one of EM_Algorithm(), for the forward direction.
    // `theta_inv` has the starting parameters of the reverse direction, and it is only used with `symmetric`.
    // Each replicate obtains its starting alpha from its own sample with the method in `initial` (`initial_inv` for the
    // reverse direction), see initial_alpha(). With "custom", all of them start at the alpha of `theta`.
    void bootstrapParametric(const Matrix *X, const Matrix *W, const Matrix *V, const Matrix *T, const Matrix *theta,
                             const Matrix *theta_inv, const char *initial, const char *initial_inv,
                             const int *free_theta, int bootiter, const int maxiter, const double maxtime, const double ll_threshold,
                             const double param_threshold, const char *parametric_convergence, const int maxnewton,
                             const bool verbose, Matrix *sdTheta, Matrix *sdThetaInv,
                             const char *adjust_prob_cond_method, bool adjust_prob_cond_every, const char *q_method,
                             bool symmetric, const char *symmetric_weight_method);

#ifdef __cplusplus
}
#endif
#endif
