#ifndef PARAMETRIC_INTERNAL_H_EIM
#define PARAMETRIC_INTERNAL_H_EIM

#ifdef __cplusplus

extern "C"
{
#endif

#include "globals.h"
#include "utils_matrix.h"
#include <stdbool.h>

    /*
     * State of one direction of the parametric EM.
     *
     * The parameters are stored in a single vector theta = (phi_1, ..., phi_{C-1}), with
     *   phi_c = (alpha_1c..alpha_Gc, beta_c1..beta_cAv, gamma_1c1..gamma_1cAt, ..., gamma_Gc1..gamma_GcAt),
     * so that the logit of candidate c is eta_bgc = m_bg' phi_c, where m_bg = (e_g, v_b, e_g (x) t_bg). The last candidate
     * is the reference, with eta = 0.
     *
     * In the reverse direction the rows of prob and q_bgc are the candidates and their columns are the groups. The
     * covariate t_bga still belongs to a group, which is then a column; `reverse` indicates that case.
     */
    typedef struct
    {
        int B, G, C;
        int Av;       // Columns of V, may be zero
        int At;       // Covariates per group in T, may be zero
        int dim_phi;  // Length of phi_c and m_bg: G + Av + G * At
        int D;        // Length of theta: dim_phi * (C - 1)
        int nnz;      // Non-zero entries of m_bg: 1 + Av + At
        bool reverse; // Whether T belongs to the columns
        const Matrix *V; // B x Av, not owned
        const Matrix *T; // (B * groups) x At with t_bga in row b + B * g, not owned. NULL if At = 0
        const int *free_theta; // Length D, zero for the coefficients fixed at their start, not owned. NULL if none is

        double *theta;   // length D
        Matrix *prob;    // length B, each G x C
        Matrix *q_bgc;   // length B, each G x C
        Matrix H;        // D x D, minus the Hessian of the objective
        double *gvec;    // length D, gradient
        double *vvec;    // length D, Newton step
        double *wp;      // length C, sum_g w_bg p_bgc
        double *v_beta;  // length C-1, sum_a beta_ca v_ba
        double *eta;     // length C-1, logits
        int *m_index;    // length nnz, positions of the non-zero entries of m_bg
        double *m_value; // (C-1) x nnz, values of those entries for each column
    } EMBuffers;

    // How the local probabilities q are adjusted to the margins after the E-step
    typedef enum
    {
        ADJUST_NONE,
        ADJUST_PROJECT_LP,
        ADJUST_KL,
        ADJUST_LP
    } AdjustMethod;

    typedef struct
    {
        AdjustMethod method;
        double *scale_factors; // Length B: sum_c x_bc / sum_g w_bg when the margins disagree, one otherwise
        Matrix norm;           // B x G: direction of the affine step of "project_lp"
    } QAdjustment;

    void init_EMBuffers(EMBuffers *buf, int B, int G, int C, const Matrix *V, const Matrix *T, bool reverse);
    void free_EMBuffers(EMBuffers *buf);

    // p_bgc at theta, for unit b or for every unit
    void getProbabilityUnit(EMBuffers *buf, const double *theta, int b);
    void getProbability(EMBuffers *buf, const double *theta);
    void m_bg_entries(const EMBuffers *buf, int b, int g, int c, int *index, double *value);
    // Minus the Hessian of the expected log-likelihood, in buf->H. buf->prob must be up to date.
    void compute_hessian(const Matrix *W, EMBuffers *buf);

    QMethodInput mvn_estep_params(const QMethodInput *q_params, bool use_cdf, bool compute_ll);
    double *allocate_cdf_seeds(int C, QMethodInput params);
    EMContext *create_parametric_exact_context(Matrix *X, Matrix *W, Matrix *X_transposed);
    // E-step of unit b, with buf->prob[b] already computed
    void E_step_unit(Matrix *X, Matrix *W, EMBuffers *buf, const char *q_method, QMethodInput params, double *cdf_seeds,
                     EMContext *exact_ctx, int b);

    QAdjustment init_q_adjustment(const char *method, const Matrix *X, const Matrix *W);
    void free_q_adjustment(QAdjustment *adjustment);
    void project_q_unit(const QAdjustment *adjustment, const Matrix *X, const Matrix *W, Matrix *q_b, int b);
    bool q_within_unit_interval(const Matrix *q_b);

#ifdef __cplusplus
}
#endif
#endif // PARAMETRIC_INTERNAL_H_EIM
