#ifndef PARAMETRIC_SE_H_EIM
#define PARAMETRIC_SE_H_EIM

#ifdef __cplusplus

extern "C"
{
#endif

#include "globals.h"
#include "utils_matrix.h"
#include <stdbool.h>

    // A fitted forward model: the data, the E-step method and the adjustment of q used by the final fit
    typedef struct
    {
        Matrix *X;
        Matrix *W;
        Matrix *V;
        Matrix *T; // NULL when At = 0
        const char *q_method;
        QMethodInput q_params;
        const char *adjust_method;
    } SEInput;

    // Output of oakes_terms(). The caller owns the arrays and sizes them as stated.
    typedef struct
    {
        double *H_Q;         // d x d: d2Q / dtheta dtheta'
        double *D;           // d x d: d2Q / dtheta dtheta'' (eq. oakes_D)
        double *U_b;         // B x d: unit scores at theta_hat
        int *regime_changes; // Length d: units whose adjustment regime differs between theta_hat -/+ h e_j
        int units_projected; // Units whose adjusted q comes from the affine projection alone
        int units_lp;        // Units whose adjusted q comes from the LP
        int units_kl;        // Units whose adjusted q comes from the KL projection
        int units_changed;   // Units with a regime change for at least one coordinate
    } OakesTerms;

    // E-step of the fitted method at `theta`. Each output has dimensions G x C x B; `q_raw` skips the adjustment.
    void se_e_step(const SEInput *input, const double *theta, double *p, double *q_raw, double *q);

    // Terms of Oakes' identity at theta_hat (Appendix "Computation of standard errors"). h[j] = 0 skips coordinate j.
    void oakes_terms(const SEInput *input, const double *theta, const double *h, OakesTerms *out);

    // Variances J_b V J_b' of the adjusted q_bgc, computed one unit at a time. `var_q` is G x C x B.
    void local_variances(const SEInput *input, const double *theta, const double *h, const double *vcov, double *var_q);

    // Delta method for p_bgc (G x C x B) and pbar_gc (G x C); `grad_p_bar` is (G * C) x d, with cell g + G * c.
    void delta_method_p(const Matrix *W, const Matrix *V, const Matrix *T, const double *theta, int C,
                        const double *vcov, double *var_p, double *var_p_bar, double *grad_p_bar);

#ifdef __cplusplus
}
#endif
#endif // PARAMETRIC_SE_H_EIM
