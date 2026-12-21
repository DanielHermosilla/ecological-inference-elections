/*
 * Standard errors of the parametric model (paper, Appendix "Computation of standard errors", Algorithm "Standard
 * errors").
 *
 * U(theta) = sum_bg w_bg (q_bgc(theta) - p_bgc(theta)) m_bg, where q(theta) is the E-step followed by the adjustment the
 * fit applied before its last M-step. That adjusted q is the one differentiated here, in the second term of Oakes'
 * identity and in the unit scores.
 *
 * The adjustment is piecewise affine: "project_lp" is an affine projection until it leaves [0, 1] and an LP from then
 * on, and the L1 solution of the LP changes its active cells as its target moves. It is continuous at those switches,
 * so a central difference that straddles one mixes two slopes instead of dividing a jump by 2h. OakesTerms counts how
 * many units straddle a switch, so that this can be checked on real data.
 *
 * Everything runs one unit at a time. A unit's E-step depends on theta only through its own p_bgc, so 2d unit E-steps
 * per unit cost the same as 2d full E-steps while the Jacobian of q is held for one unit at a time (G C x d values)
 * instead of B G C x d.
 */

#include "parametric_se.h"
#include "KL.h"
#include "LP.h"
#include "exact.h"
#include "parametric_internal.h"
#include <R.h>
#include <R_ext/Memory.h>
#include <R_ext/RS.h>
#include <R_ext/Utils.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef Calloc
#define Calloc(n, type) ((type *)R_chk_calloc((size_t)(n), sizeof(type)))
#endif

#ifndef Free
#define Free(p) R_chk_free((void *)(p))
#endif

#undef I

extern void cleanup(EMContext *ctx);

// Distance under which a cell of the LP solution counts as sitting on its target or on zero
#define LP_PIN_TOLERANCE 1e-9

enum
{
    CELL_FREE = 0,
    CELL_ON_TARGET = 1,
    CELL_ON_ZERO = 2
};

// Which steps of the adjustment produced a unit's q; comparing it at theta_hat -/+ h detects a difference across a switch
typedef struct
{
    bool projected;
    bool lp;
    bool kl;
} AdjustRegime;

typedef struct
{
    const SEInput *input;
    EMBuffers buf;
    EMContext *exact_ctx;
    Matrix X_exact;
    double *cdf_seeds;
    QMethodInput estep_params;
    QAdjustment adjustment;
    int n;              // G * C, the number of cells of a unit
    double *lp_target;  // Length n: input of the last LP
    double *adj_plus;   // Length n
    double *adj_minus;  // Length n
    int *pattern_plus;  // Length n
    int *pattern_minus; // Length n
} SEState;

static void se_state_init(SEState *s, const SEInput *input)
{
    const int B = input->X->rows;
    const int C = input->X->cols;
    const int G = input->W->cols;
    const bool use_cdf = input->q_method != NULL && strcmp(input->q_method, "mvn_cdf") == 0;

    s->input = input;
    init_EMBuffers(&s->buf, B, G, C, input->V, input->T, false);
    s->X_exact = (Matrix){0};
    s->exact_ctx = NULL;
    if (input->q_method != NULL && strcmp(input->q_method, "exact") == 0)
        s->exact_ctx = create_parametric_exact_context(input->X, input->W, &s->X_exact);

    s->estep_params = mvn_estep_params(&input->q_params, use_cdf, false);
    // The Monte Carlo integrator stops early once its error is small enough. That stopping point depends on the
    // integrand, so q(theta) would jump between theta +/- h. With every point used and one set of points shared by all
    // the E-steps of this call, q(theta) is a smooth function of theta.
    if (use_cdf)
        s->estep_params.errorThreshold = DBL_MIN;
    s->cdf_seeds = use_cdf ? allocate_cdf_seeds(C, s->estep_params) : NULL;
    s->adjustment = init_q_adjustment(input->adjust_method, input->X, input->W);

    s->n = G * C;
    s->lp_target = (double *)Calloc(s->n, double);
    s->adj_plus = (double *)Calloc(s->n, double);
    s->adj_minus = (double *)Calloc(s->n, double);
    s->pattern_plus = (int *)Calloc(s->n, int);
    s->pattern_minus = (int *)Calloc(s->n, int);
}

static void se_state_free(SEState *s)
{
    if (s->exact_ctx != NULL)
    {
        freeExactCandidateArrays((uint32_t)s->buf.B);
        cleanup(s->exact_ctx);
    }
    if (s->X_exact.data != NULL)
        freeMatrix(&s->X_exact);
    if (s->cdf_seeds != NULL)
        Free(s->cdf_seeds);
    free_q_adjustment(&s->adjustment);
    free_EMBuffers(&s->buf);
    Free(s->lp_target);
    Free(s->adj_plus);
    Free(s->adj_minus);
    Free(s->pattern_plus);
    Free(s->pattern_minus);
}

// Solves the LP of a unit in place and, if `pattern` is not NULL, records which cells it pinned
static void run_lp(SEState *s, int b, AdjustRegime *regime, int *pattern)
{
    Matrix *q_b = &s->buf.q_bgc[b];
    memcpy(s->lp_target, q_b->data, (size_t)s->n * sizeof(double));
    LPW(s->input->X, s->input->W, s->buf.q_bgc, b);
    regime->lp = true;
    if (pattern == NULL)
        return;
    for (int i = 0; i < s->n; ++i)
    {
        if (q_b->data[i] <= LP_PIN_TOLERANCE)
            pattern[i] = CELL_ON_ZERO;
        else if (fabs(q_b->data[i] - s->lp_target[i]) <= LP_PIN_TOLERANCE)
            pattern[i] = CELL_ON_TARGET;
        else
            pattern[i] = CELL_FREE;
    }
}

// Adjusts buf.q_bgc[b] in place exactly as the closing step of the EM does, and reports which steps were used
static AdjustRegime run_adjustment(SEState *s, int b, int *pattern)
{
    AdjustRegime regime = {false, false, false};
    Matrix *q_b = &s->buf.q_bgc[b];

    switch (s->adjustment.method)
    {
    case ADJUST_PROJECT_LP:
        project_q_unit(&s->adjustment, s->input->X, s->input->W, q_b, b);
        regime.projected = true;
        if (!q_within_unit_interval(q_b))
            run_lp(s, b, &regime, pattern);
        break;
    case ADJUST_KL:
        if (KL_project(s->input->X, s->input->W, s->buf.q_bgc, b) == 0)
            regime.kl = true;
        else
            run_lp(s, b, &regime, pattern);
        break;
    case ADJUST_LP:
        run_lp(s, b, &regime, pattern);
        break;
    case ADJUST_NONE:
        break;
    }
    return regime;
}

// p_bgc and the raw q of unit b at theta; on return buf.q_bgc[b] holds the raw q
static void raw_e_step_unit(SEState *s, const double *theta, int b)
{
    getProbabilityUnit(&s->buf, theta, b);
    E_step_unit(s->input->X, s->input->W, &s->buf, s->input->q_method, s->estep_params, s->cdf_seeds, s->exact_ctx, b);
}

static bool same_regime(const AdjustRegime *a, const AdjustRegime *b, const int *pattern_a, const int *pattern_b, int n)
{
    if (a->projected != b->projected || a->lp != b->lp || a->kl != b->kl)
        return false;
    if (a->lp)
        for (int i = 0; i < n; ++i)
            if (pattern_a[i] != pattern_b[i])
                return false;
    return true;
}

/*
 * Jacobian of the adjusted q of unit b at theta_hat by central differences: column j, of length G * C, is
 * dq_bgc / dtheta_j (Appendix "Computation of standard errors"). `changed[j]`, if given, is set when the regime of the
 * adjustment differs between theta_hat - h e_j and theta_hat + h e_j. A step of zero leaves a zero column.
 */
static void unit_jacobian(SEState *s, double *theta, const double *h, int b, double *J, int *changed)
{
    const size_t n_bytes = (size_t)s->n * sizeof(double);
    Matrix *q_b = &s->buf.q_bgc[b];

    for (int j = 0; j < s->buf.D; ++j)
    {
        double *column = J + (size_t)j * s->n;
        if (changed != NULL)
            changed[j] = 0;
        if (!(h[j] > 0.0))
        {
            memset(column, 0, n_bytes);
            continue;
        }

        const double theta_j = theta[j];

        theta[j] = theta_j + h[j];
        raw_e_step_unit(s, theta, b);
        AdjustRegime regime_plus = run_adjustment(s, b, s->pattern_plus);
        memcpy(s->adj_plus, q_b->data, n_bytes);

        theta[j] = theta_j - h[j];
        raw_e_step_unit(s, theta, b);
        AdjustRegime regime_minus = run_adjustment(s, b, s->pattern_minus);
        memcpy(s->adj_minus, q_b->data, n_bytes);

        theta[j] = theta_j;

        if (changed != NULL && !same_regime(&regime_plus, &regime_minus, s->pattern_plus, s->pattern_minus, s->n))
            changed[j] = 1;

        const double denominator = 2.0 * h[j];
        for (int i = 0; i < s->n; ++i)
            column[i] = (s->adj_plus[i] - s->adj_minus[i]) / denominator;
    }
}

void se_e_step(const SEInput *input, const double *theta, double *p, double *q_raw, double *q)
{
    SEState s;
    se_state_init(&s, input);
    const size_t n_bytes = (size_t)s.n * sizeof(double);
    int *pattern = (int *)Calloc(s.n, int);

    for (int b = 0; b < s.buf.B; ++b)
    {
        raw_e_step_unit(&s, theta, b);
        memcpy(p + (size_t)b * s.n, s.buf.prob[b].data, n_bytes);
        memcpy(q_raw + (size_t)b * s.n, s.buf.q_bgc[b].data, n_bytes);
        run_adjustment(&s, b, pattern);
        memcpy(q + (size_t)b * s.n, s.buf.q_bgc[b].data, n_bytes);
    }

    Free(pattern);
    se_state_free(&s);
}

// Adds the contribution of unit b to column j of D (eq. oakes_D) for every j: sum_g w_bg m_bg dq_bgc / dtheta_j
static void add_unit_to_D(SEState *s, const double *J, int b, double *D)
{
    EMBuffers *buf = &s->buf;
    const int d = buf->D;
    for (int g = 0; g < buf->G; ++g)
    {
        const double w_bg = MATRIX_AT_PTR(s->input->W, b, g);
        if (w_bg == 0.0)
            continue;
        for (int c = 0; c < buf->C - 1; ++c)
        {
            const int cell = g + buf->G * c;
            m_bg_entries(buf, b, g, c, buf->m_index, buf->m_value);
            for (int j = 0; j < d; ++j)
            {
                const double dq = J[cell + (size_t)j * s->n];
                double *column = D + (size_t)j * d;
                for (int k = 0; k < buf->nnz; ++k)
                    column[c * buf->dim_phi + buf->m_index[k]] += w_bg * buf->m_value[k] * dq;
            }
        }
    }
}

// U_b,c = sum_g w_bg (q_bgc - p_bgc) m_bg, with the adjusted q left in buf.q_bgc[b]
static void add_unit_score(SEState *s, int b, double *U_b)
{
    EMBuffers *buf = &s->buf;
    for (int g = 0; g < buf->G; ++g)
    {
        const double w_bg = MATRIX_AT_PTR(s->input->W, b, g);
        for (int c = 0; c < buf->C - 1; ++c)
        {
            const double residual = w_bg * (MATRIX_AT(buf->q_bgc[b], g, c) - MATRIX_AT(buf->prob[b], g, c));
            m_bg_entries(buf, b, g, c, buf->m_index, buf->m_value);
            for (int k = 0; k < buf->nnz; ++k)
                U_b[b + (size_t)buf->B * (c * buf->dim_phi + buf->m_index[k])] += residual * buf->m_value[k];
        }
    }
}

void oakes_terms(const SEInput *input, const double *theta, const double *h, OakesTerms *out)
{
    SEState s;
    se_state_init(&s, input);
    EMBuffers *buf = &s.buf;
    const int B = buf->B;
    const int d = buf->D;

    double *theta_work = (double *)Calloc(d, double);
    double *J = (double *)Calloc((size_t)s.n * d, double);
    int *pattern = (int *)Calloc(s.n, int);
    int *changed = (int *)Calloc(d, int);
    memcpy(theta_work, theta, (size_t)d * sizeof(double));

    // Hessian of Q (Appendix "Gradient and Hessian"); it does not depend on q
    getProbability(buf, theta);
    compute_hessian(input->W, buf);
    for (size_t i = 0; i < (size_t)d * d; ++i)
        out->H_Q[i] = -buf->H.data[i];

    memset(out->D, 0, (size_t)d * d * sizeof(double));
    memset(out->U_b, 0, (size_t)B * d * sizeof(double));
    memset(out->regime_changes, 0, (size_t)d * sizeof(int));
    out->units_projected = out->units_lp = out->units_kl = out->units_changed = 0;

    for (int b = 0; b < B; ++b)
    {
        if (b % 32 == 0)
            R_CheckUserInterrupt();

        raw_e_step_unit(&s, theta, b);
        AdjustRegime regime = run_adjustment(&s, b, pattern);
        out->units_projected += regime.projected && !regime.lp;
        out->units_lp += regime.lp;
        out->units_kl += regime.kl;
        add_unit_score(&s, b, out->U_b);

        unit_jacobian(&s, theta_work, h, b, J, changed);
        add_unit_to_D(&s, J, b, out->D);

        bool unit_changed = false;
        for (int j = 0; j < d; ++j)
        {
            out->regime_changes[j] += changed[j];
            unit_changed = unit_changed || changed[j];
        }
        out->units_changed += unit_changed;
    }

    Free(theta_work);
    Free(J);
    Free(pattern);
    Free(changed);
    se_state_free(&s);
}

void local_variances(const SEInput *input, const double *theta, const double *h, const double *vcov, double *var_q)
{
    SEState s;
    se_state_init(&s, input);
    const int B = s.buf.B;
    const int d = s.buf.D;

    double *theta_work = (double *)Calloc(d, double);
    double *J = (double *)Calloc((size_t)s.n * d, double);
    double *row = (double *)Calloc(d, double);
    memcpy(theta_work, theta, (size_t)d * sizeof(double));

    for (int b = 0; b < B; ++b)
    {
        if (b % 32 == 0)
            R_CheckUserInterrupt();

        unit_jacobian(&s, theta_work, h, b, J, NULL);

        for (int cell = 0; cell < s.n; ++cell)
        {
            for (int j = 0; j < d; ++j)
            {
                double value = 0.0;
                for (int k = 0; k < d; ++k)
                    value += vcov[j + (size_t)k * d] * J[cell + (size_t)k * s.n];
                row[j] = value;
            }
            double variance = 0.0;
            for (int j = 0; j < d; ++j)
                variance += J[cell + (size_t)j * s.n] * row[j];
            var_q[cell + (size_t)b * s.n] = variance;
        }
    }

    Free(theta_work);
    Free(J);
    Free(row);
    se_state_free(&s);
}

void delta_method_p(const Matrix *W, const Matrix *V, const Matrix *T, const double *theta, int C, const double *vcov,
                    double *var_p, double *var_p_bar, double *grad_p_bar)
{
    const int B = W->rows;
    const int G = W->cols;
    const int Cm1 = C - 1;
    const int n = G * C;

    EMBuffers buf;
    init_EMBuffers(&buf, B, G, C, V, T, false);
    const int d = buf.D;
    const int nnz = buf.nnz;
    getProbability(&buf, theta);

    double *Omega = (double *)Calloc((size_t)Cm1 * Cm1, double);
    double *a = (double *)Calloc(Cm1, double);
    double *w_total = (double *)Calloc(G, double);
    memset(grad_p_bar, 0, (size_t)n * d * sizeof(double));

    for (int b = 0; b < B; ++b)
    {
        for (int g = 0; g < G; ++g)
        {
            const double w_bg = MATRIX_AT_PTR(W, b, g);
            w_total[g] += w_bg;
            m_bg_entries(&buf, b, g, 0, buf.m_index, buf.m_value);

            // Omega[k, k'] = m_bg' Var(phi_k, phi_k') m_bg
            for (int k = 0; k < Cm1; ++k)
            {
                for (int k2 = 0; k2 < Cm1; ++k2)
                {
                    double value = 0.0;
                    for (int i = 0; i < nnz; ++i)
                        for (int j = 0; j < nnz; ++j)
                            value += buf.m_value[i] * buf.m_value[j] *
                                     vcov[k * buf.dim_phi + buf.m_index[i] +
                                          (size_t)d * (k2 * buf.dim_phi + buf.m_index[j])];
                    Omega[k + Cm1 * k2] = value;
                }
            }

            for (int c = 0; c < C; ++c)
            {
                const double p_c = MATRIX_AT(buf.prob[b], g, c);
                // dp_bgc / dphi_k = a[k] m_bg, with a[k] = p_bgc (1{c = k} - p_bgk)
                for (int k = 0; k < Cm1; ++k)
                    a[k] = p_c * ((c == k ? 1.0 : 0.0) - MATRIX_AT(buf.prob[b], g, k));

                double variance = 0.0;
                for (int k = 0; k < Cm1; ++k)
                    for (int k2 = 0; k2 < Cm1; ++k2)
                        variance += a[k] * a[k2] * Omega[k + Cm1 * k2];
                var_p[g + (size_t)G * c + (size_t)n * b] = variance;

                for (int k = 0; k < Cm1; ++k)
                    for (int i = 0; i < nnz; ++i)
                        grad_p_bar[g + G * c + (size_t)n * (k * buf.dim_phi + buf.m_index[i])] +=
                            w_bg * a[k] * buf.m_value[i];
            }
        }
    }

    for (int g = 0; g < G; ++g)
    {
        for (int c = 0; c < C; ++c)
        {
            const int cell = g + G * c;
            for (int j = 0; j < d; ++j)
                grad_p_bar[cell + (size_t)n * j] /= w_total[g];

            double variance = 0.0;
            for (int j = 0; j < d; ++j)
                for (int k = 0; k < d; ++k)
                    variance +=
                        grad_p_bar[cell + (size_t)n * j] * vcov[j + (size_t)d * k] * grad_p_bar[cell + (size_t)n * k];
            var_p_bar[cell] = variance;
        }
    }

    Free(Omega);
    Free(a);
    Free(w_total);
    free_EMBuffers(&buf);
}
