#ifndef PARAMETRIC_MAIN_H_EIM
#define PARAMETRIC_MAIN_H_EIM

#ifdef __cplusplus

extern "C"
{
#endif

#include "globals.h"
#include "utils_matrix.h"

    /*
     * EM algorithm of the parametric model. `theta` is a column vector with the starting parameters, in the order
     * described in parametric_main.c, and it receives the estimates. V may have zero columns. T stores t_bga in row
     * b + B * g and column a, or is NULL. With `reverse`, X and W are already swapped and T is indexed by the columns
     * of X. The coefficients with a zero in `free_theta` stay at their starting value; with NULL, all of them are
     * estimated. `finish_id`, which may be NULL, receives 0 if it converged, 1 if it reached `maxtime`, 2 if it reached
     * `maxiter` and 3 if the log-likelihood is not finite.
     */
    Matrix *EM_Algorithm(Matrix *X, Matrix *W, Matrix *V, Matrix *T, Matrix *theta, const int *free_theta,
                         const int maxiter, const double maxtime, const double ll_threshold, const double param_threshold,
                         const char *parametric_convergence, const int maxnewton, const bool verbose,
                         double *out_elapsed, int *total_iterations, int *finish_id, double *logLikelihood,
                         Matrix **out_q, Matrix **out_expected,
                         const char *adjust_prob_cond_method, bool adjust_prob_cond_every,
                         const char *q_method, QMethodInput *q_params, bool reverse);

    /*
     * Writes in `theta`, of length `dim_phi` * (C - 1), the alpha whose probabilities are the ones of `method` when the
     * other coefficients are zero. The methods are the ones of getInitialP(): "group_proportional", "proportional",
     * "uniform" and "random". It leaves the other coefficients as they are.
     */
    void initial_alpha(const char *method, const Matrix *X, const Matrix *W, int dim_phi, double *theta);

    // Joint EM of both directions. `theta_inv` has the starting parameters of the reverse one, where the candidates are the
    // rows.
    Matrix *EM_Algorithm_Symmetric(Matrix *X, Matrix *W, Matrix *V, Matrix *T, Matrix *theta, const Matrix *theta_inv,
                                   const int maxiter, const double maxtime, const double ll_threshold, const double param_threshold,
                                   const char *parametric_convergence, const int maxnewton, const bool verbose,
                                   double *out_elapsed, int *total_iterations, int *finish_id,
                                   double *logLikelihood, Matrix **out_q, Matrix **out_expected,
                                   const char *adjust_prob_cond_method, bool adjust_prob_cond_every,
                                   const char *q_method, QMethodInput *q_params);
#ifdef __cplusplus
}
#endif
#endif // PARAMETRIC_MAIN_H_EIM
