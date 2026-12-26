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

#include "parametric_main.h"
#include "parametric_internal.h"
#include "exact.h"
#include "KL.h"
#include "LP.h"
#include "globals.h"
#include "multivariate-cdf.h"
#include "multivariate-pdf.h"
#include "utils_matrix.h"
#include <R.h>
#include <R_ext/Memory.h>
#include <R_ext/RS.h>    /* for R_Calloc/R_Free */
#include <R_ext/Utils.h> // for R_CheckUserInterrupt
#include <Rinternals.h>
#include <dirent.h>
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#ifndef Calloc
#define Calloc(n, type) ((type *)R_chk_calloc((size_t)(n), sizeof(type)))
#endif

#ifndef Free
#define Free(p) R_chk_free((void *)(p))
#endif

#ifndef CLOCK_MONOTONIC_RAW
#define CLOCK_MONOTONIC_RAW 4
#endif
#undef I

// Newton settings. The gradient of each coefficient is divided by its scale, sum_bg w_bg |m_bgj|, so the tolerance does
// not depend on the number of voters. The final M-step, run once the EM converges, also stops on a small step.
// We try to make the last step stricter, since the algorithm already converged.
#define NEWTON_GRAD_TOL 1e-7
#define FINAL_NEWTON_ITERATIONS 50
#define FINAL_NEWTON_STEP_TOL 1e-8
#define FINAL_NEWTON_OBJECTIVE_TOL 1e-10
#define FINAL_NEWTON_HESSIAN_DAMPING 1e-6

// Codes of `finish_id`, the same as in the non-parametric EM
#define FINISH_CONVERGED 0
#define FINISH_MAXTIME 1
#define FINISH_MAXITER 2
#define FINISH_NONFINITE_LL 3

typedef struct
{
    int updates;           // Newton steps taken
    double final_gradient; // Largest normalized |gradient| at the last evaluation
    bool converged;
} NewtonResult;


extern EMContext *createEMContext(Matrix *X, Matrix *W, const char *method, QMethodInput params);
extern void cleanup(EMContext *ctx);

void init_EMBuffers(EMBuffers *buf, int B, int G, int C, const Matrix *V, const Matrix *T, bool reverse)
{
    buf->B = B;
    buf->G = G;
    buf->C = C;
    buf->Av = V->cols;
    buf->At = T == NULL ? 0 : T->cols;
    buf->dim_phi = G + buf->Av + G * buf->At;
    buf->D = buf->dim_phi * (C - 1);
    buf->nnz = 1 + buf->Av + buf->At;
    buf->reverse = reverse;
    buf->V = V;
    buf->T = T;
    buf->free_theta = NULL;

    // Parameters, they start at zero
    buf->theta = (double *)Calloc(buf->D, double);

    // Probability and conditional probability tensors
    buf->prob = (Matrix *)Calloc(B, Matrix);
    buf->q_bgc = (Matrix *)Calloc(B, Matrix);
    for (int b = 0; b < B; ++b)
    {
        buf->prob[b] = createMatrix(G, C);
        buf->q_bgc[b] = createMatrix(G, C);
    }
    buf->S_bc = createMatrix(B, C);

    // Gradient, Hessian and Newton step
    buf->H = createMatrix(buf->D, buf->D);
    buf->gvec = (double *)Calloc(buf->D, double);
    buf->vvec = (double *)Calloc(buf->D, double);

    // Scratch
    buf->v_beta = (double *)Calloc(C - 1, double);
    buf->eta = (double *)Calloc(C - 1, double);
    buf->m_index = (int *)Calloc(buf->nnz, int);
    buf->m_value = (double *)Calloc((size_t)(C - 1) * buf->nnz, double);
}

void free_EMBuffers(EMBuffers *buf)
{
    for (int b = 0; b < buf->B; ++b)
    {
        if (buf->prob != NULL)
            freeMatrix(&buf->prob[b]);
        freeMatrix(&buf->q_bgc[b]);
    }
    if (buf->prob != NULL)
        Free(buf->prob);
    Free(buf->q_bgc);
    freeMatrix(&buf->S_bc);
    freeMatrix(&buf->H);
    Free(buf->theta);
    Free(buf->gvec);
    Free(buf->vvec);
    Free(buf->v_beta);
    Free(buf->eta);
    Free(buf->m_index);
    Free(buf->m_value);
}

// ---- Copy helpers for returning results ----
static Matrix *alloc_matrix_array(int B, int rows, int cols)
{
    Matrix *arr = (Matrix *)Calloc(B, Matrix);
    for (int b = 0; b < B; ++b)
    {
        arr[b] = createMatrix(rows, cols);
    }
    return arr;
}

static void copy_matrix_array(Matrix *dest, const Matrix *src, int B)
{
    for (int b = 0; b < B; ++b)
    {
        size_t n = (size_t)src[b].rows * (size_t)src[b].cols;
        memcpy(dest[b].data, src[b].data, n * sizeof(double));
    }
}

static void free_matrix_array(Matrix *arr, int B)
{
    if (arr == NULL)
        return;
    for (int b = 0; b < B; ++b)
        freeMatrix(&arr[b]);
    Free(arr);
}

/*
 * Stopping rule on the probabilities, with the Frobenius norm of their change.
 *
 * "global_probability" compares the (g x c) matrices sum_b w_bg p_bgc / sum_b w_bg, which is the rule of the
 * non-parametric EM (`convergeMatrix`). "probability" compares the p_bgc of every ballot box.
 */
static bool converge_parametric_probability(const Matrix *old_prob, const Matrix *new_prob, const Matrix *W, int B,
                                            double threshold, const char *method)
{
    if (threshold <= 0.0)
        return false;

    const int G = old_prob[0].rows;
    const int C = old_prob[0].cols;
    double delta_sq = 0.0;

    // sum_b w_bg p_bgc / sum_b w_bg
    if (strcmp(method, "global_probability") == 0)
    {
        for (int g = 0; g < G; ++g)
        {
            double total_weight = 0.0;
            for (int b = 0; b < B; ++b)
                total_weight += MATRIX_AT_PTR(W, b, g);
            if (total_weight <= 0.0)
                continue;

            for (int c = 0; c < C; ++c)
            {
                double delta = 0.0;
                for (int b = 0; b < B; ++b)
                    delta += MATRIX_AT_PTR(W, b, g) * (MATRIX_AT(new_prob[b], g, c) - MATRIX_AT(old_prob[b], g, c));
                delta /= total_weight;
                delta_sq += delta * delta;
            }
        }
    }
    // electoral unit probability
    else
    {
        for (int b = 0; b < B; ++b)
            for (int g = 0; g < G; ++g)
                for (int c = 0; c < C; ++c)
                {
                    const double delta = MATRIX_AT(new_prob[b], g, c) - MATRIX_AT(old_prob[b], g, c);
                    delta_sq += delta * delta;
                }
    }

    return sqrt(delta_sq) < threshold;
}

static Matrix transpose_for_exact_context(const Matrix *X)
{
    Matrix transposed = createMatrix(X->cols, X->rows);
    for (int b = 0; b < X->rows; ++b)
    {
        for (int c = 0; c < X->cols; ++c)
        {
            MATRIX_AT(transposed, c, b) = MATRIX_AT_PTR(X, b, c);
        }
    }
    return transposed;
}

EMContext *create_parametric_exact_context(Matrix *X, Matrix *W, Matrix *X_transposed)
{
    QMethodInput params = {0};
    *X_transposed = transpose_for_exact_context(X);
    return createEMContext(X_transposed, W, "exact", params);
}

static void compute_expected_outcome(const Matrix *W, Matrix *q_bgc, Matrix *expected, int B, int G, int C)
{
    for (int b = 0; b < B; ++b)
    {
        for (int g = 0; g < G; ++g)
        {
            double w = MATRIX_AT_PTR(W, b, g);
            for (int c = 0; c < C; ++c)
            {
                MATRIX_AT(expected[b], g, c) = w * MATRIX_AT(q_bgc[b], g, c);
            }
        }
    }
}

static bool hasMismatch(const Matrix *X, const Matrix *W)
{
    int B = X->rows;
    int C = X->cols;
    int G = W->cols;
    for (int b = 0; b < B; b++)
    {
        double sumW = 0.0;
        double sumX = 0.0;
        for (int g = 0; g < G; g++)
            sumW += MATRIX_AT_PTR(W, b, g);
        for (int c = 0; c < C; c++)
            sumX += MATRIX_AT_PTR(X, b, c);
        if (fabs(sumW - sumX) > 1e-6)
            return true;
    }
    return false;
}

static void precomputeScaleFactors(double *scale_factors, const Matrix *X, const Matrix *W)
{
    int B = X->rows;
    int C = X->cols;
    int G = W->cols;
    for (int b = 0; b < B; b++)
    {
        double sum_x = 0.0;
        double sum_w = 0.0;
        for (int c = 0; c < C; c++)
            sum_x += MATRIX_AT_PTR(X, b, c);
        for (int g = 0; g < G; g++)
            sum_w += MATRIX_AT_PTR(W, b, g);
        scale_factors[b] = sum_w > 0.0 ? sum_x / sum_w : 1.0;
    }
}

static Matrix precomputeNorm(const double *scale_factors, const Matrix *W)
{
    int B = W->rows;
    int G = W->cols;
    Matrix norm = createMatrix(B, G);
    for (int b = 0; b < B; b++)
    {
        double sum = 0.0;
        for (int g = 0; g < G; g++)
        {
            double w = MATRIX_AT_PTR(W, b, g);
            sum += w * w;
        }
        sum *= scale_factors[b];
        if (!(sum > 0.0) || !isfinite(sum))
            continue;
        for (int g = 0; g < G; g++)
            MATRIX_AT(norm, b, g) = MATRIX_AT_PTR(W, b, g) / sum;
    }
    return norm;
}

QAdjustment init_q_adjustment(const char *method, const Matrix *X, const Matrix *W)
{
    QAdjustment adjustment = {.method = ADJUST_NONE, .scale_factors = NULL, .norm = (Matrix){0}};
    if (method == NULL)
        return adjustment;
    if (strcmp(method, "kl") == 0)
        adjustment.method = ADJUST_KL;
    else if (strcmp(method, "lp") == 0)
        adjustment.method = ADJUST_LP;
    else if (strcmp(method, "project_lp") == 0)
    {
        const int B = X->rows;
        adjustment.method = ADJUST_PROJECT_LP;
        adjustment.scale_factors = (double *)Calloc(B, double);
        for (int b = 0; b < B; b++)
            adjustment.scale_factors[b] = 1.0;
        if (hasMismatch(X, W))
            precomputeScaleFactors(adjustment.scale_factors, X, W);
        adjustment.norm = precomputeNorm(adjustment.scale_factors, W);
    }
    return adjustment;
}

void free_q_adjustment(QAdjustment *adjustment)
{
    if (adjustment->scale_factors != NULL)
        Free(adjustment->scale_factors);
    if (adjustment->norm.data != NULL)
        freeMatrix(&adjustment->norm);
}

// Affine step of "project_lp": moves each column of q_b along norm[b, ] until sum_g w_bg s_b q_bgc = x_bc
void project_q_unit(const QAdjustment *adjustment, const Matrix *X, const Matrix *W, Matrix *q_b, int b)
{
    const int G = W->cols;
    const int C = X->cols;
    for (int c = 0; c < C; c++)
    {
        double predicted = 0.0;
        for (int g = 0; g < G; g++)
            predicted += MATRIX_AT_PTR(q_b, g, c) * MATRIX_AT_PTR(W, b, g) * adjustment->scale_factors[b];
        for (int g = 0; g < G; g++)
            MATRIX_AT_PTR(q_b, g, c) -= (predicted - MATRIX_AT_PTR(X, b, c)) * MATRIX_AT(adjustment->norm, b, g);
    }
}

bool q_within_unit_interval(const Matrix *q_b)
{
    for (int g = 0; g < q_b->rows; g++)
        for (int c = 0; c < q_b->cols; c++)
        {
            const double q = MATRIX_AT_PTR(q_b, g, c);
            if (q < 0 || q > 1)
                return false;
        }
    return true;
}

// Adjusts q to the margins with the requested method. ADJUST_NONE leaves q unchanged.
static void adjust_q(const QAdjustment *adjustment, Matrix *X, Matrix *W, EMBuffers *buf)
{
    for (int b = 0; b < buf->B; b++)
    {
        switch (adjustment->method)
        {
        case ADJUST_PROJECT_LP:
            project_q_unit(adjustment, X, W, &buf->q_bgc[b], b);
            if (!q_within_unit_interval(&buf->q_bgc[b]))
                LPW(X, W, buf->q_bgc, b);
            break;
        case ADJUST_KL:
            if (KL_project(X, W, buf->q_bgc, b) != 0)
                LPW(X, W, buf->q_bgc, b);
            break;
        case ADJUST_LP:
            LPW(X, W, buf->q_bgc, b);
            break;
        case ADJUST_NONE:
            break;
        }
    }
}

// Covariate a of the group in entry (g, c): the row in the forward direction, the column in the reverse one
static inline double t_bga(const EMBuffers *buf, int b, int g, int c, int a)
{
    return MATRIX_AT_PTR(buf->T, b + buf->B * (buf->reverse ? c : g), a);
}

// Computes buf->prob[b][g][c] = softmax_c(alpha_gc + sum_a beta_ca v_ba + sum_a gamma_gca t_bga) at `theta` for unit b
void getProbabilityUnit(EMBuffers *buf, const double *theta, int b)
{
    const int G = buf->G;
    const int C = buf->C;
    const int Cminus1 = C - 1;

    // The term of V is common to every group
    for (int c = 0; c < Cminus1; ++c)
    {
        const double *beta_c = theta + c * buf->dim_phi + G;
        double sum = 0.0;
        for (int a = 0; a < buf->Av; ++a)
            sum += beta_c[a] * MATRIX_AT_PTR(buf->V, b, a);
        buf->v_beta[c] = sum;
    }

    for (int g = 0; g < G; ++g)
    {
        double max_eta = 0.0; // include baseline logit = 0
        for (int c = 0; c < Cminus1; ++c)
        {
            const double *phi_c = theta + c * buf->dim_phi;
            const double *gamma_gc = phi_c + G + buf->Av + g * buf->At;
            double eta = phi_c[g] + buf->v_beta[c];
            for (int a = 0; a < buf->At; ++a)
                eta += gamma_gc[a] * t_bga(buf, b, g, c, a);
            buf->eta[c] = eta;
            if (eta > max_eta)
                max_eta = eta;
        }

        // Stabilized softmax, shifted by the largest logit
        double sum = exp(-max_eta); // baseline term
        for (int c = 0; c < Cminus1; ++c)
        {
            const double ex = exp(buf->eta[c] - max_eta);
            MATRIX_AT(buf->prob[b], g, c) = ex;
            sum += ex;
        }
        MATRIX_AT(buf->prob[b], g, Cminus1) = exp(-max_eta);

        // normalize all of C entries
        for (int c = 0; c < C; ++c)
            MATRIX_AT(buf->prob[b], g, c) /= sum;
    }
}

void getProbability(EMBuffers *buf, const double *theta)
{
    for (int b = 0; b < buf->B; ++b)
        getProbabilityUnit(buf, theta, b);
}

// Non-zero entries of m_bg = (e_g, v_b, e_g (x) t_bg): their positions in phi_c and, for column c, their values
// Recall that m_bg is the matrix with all of the parameters
void m_bg_entries(const EMBuffers *buf, int b, int g, int c, int *index, double *value)
{
    int k = 0;
    index[k] = g;
    value[k] = 1.0;
    ++k;
    for (int a = 0; a < buf->Av; ++a, ++k)
    {
        index[k] = buf->G + a;
        value[k] = MATRIX_AT_PTR(buf->V, b, a);
    }
    for (int a = 0; a < buf->At; ++a, ++k)
    {
        index[k] = buf->G + buf->Av + g * buf->At + a;
        value[k] = t_bga(buf, b, g, c, a);
    }
}

QMethodInput mvn_estep_params(const QMethodInput *q_params, bool use_cdf, bool compute_ll)
{
    QMethodInput params = {0};
    if (q_params != NULL)
        params = *q_params;
    params.computeLL = compute_ll;
    if (use_cdf)
    {
        if (params.monteCarloIter <= 0)
            params.monteCarloIter = 5000;
        if (!(params.errorThreshold > 0.0) || !isfinite(params.errorThreshold))
            params.errorThreshold = 1e-3;
        if (params.simulationMethod == NULL)
            params.simulationMethod = "genz";
    }
    return params;
}

// Draws the Monte Carlo points of the MVN CDF method, shared by every unit of an E-step
double *allocate_cdf_seeds(int C, QMethodInput params)
{
    EMContext seed_ctx = {0};
    seed_ctx.C = (uint16_t)C;
    allocateSeed(&seed_ctx, params);
    return seed_ctx.cdf_seeds;
}

// MVN E-step of the units [first, first + count), with p_bgc already computed. It stores their local probabilities in
// q_bgc and, if `log_likelihood` is not NULL, their log-likelihood.
static void E_step_mvn_units(Matrix *X, Matrix *W, EMBuffers *buf, bool use_cdf, QMethodInput params,
                             double *cdf_seeds, int first, int count, double *log_likelihood)
{
    const int G = buf->G;
    const int C = buf->C;

    Matrix X_ctx = createMatrix(C, count);
    for (int b = 0; b < count; ++b)
        for (int c = 0; c < C; ++c)
            MATRIX_AT(X_ctx, c, b) = MATRIX_AT_PTR(X, first + b, c);

    // A subset of units needs its own rows of W
    const bool all_units = first == 0 && count == buf->B;
    Matrix W_units = all_units ? *W : createMatrix(count, G);
    if (!all_units)
        for (int b = 0; b < count; ++b)
            for (int g = 0; g < G; ++g)
                MATRIX_AT(W_units, b, g) = MATRIX_AT_PTR(W, first + b, g);

    double *q_flat = (double *)Calloc((size_t)count * (size_t)G * (size_t)C, double);
    EMContext ctx = {0};
    ctx.X = X_ctx;
    ctx.W = W_units;
    ctx.probabilities = buf->prob[first];
    ctx.q = q_flat;
    ctx.B = (uint32_t)count;
    ctx.G = (uint16_t)G;
    ctx.C = (uint16_t)C;
    ctx.cdf_seeds = cdf_seeds;

    uint32_t old_total_ballots = TOTAL_BALLOTS;
    uint16_t old_total_candidates = TOTAL_CANDIDATES;
    uint16_t old_total_groups = TOTAL_GROUPS;
    TOTAL_BALLOTS = (uint32_t)count;
    TOTAL_CANDIDATES = (uint16_t)C;
    TOTAL_GROUPS = (uint16_t)G;

    double ignored_ll = 0.0;
    double *ll = log_likelihood != NULL ? log_likelihood : &ignored_ll;
    if (use_cdf)
        computeQMultivariateCDFByBallot(&ctx, &buf->prob[first], params, ll);
    else
        computeQMultivariatePDFByBallot(&ctx, &buf->prob[first], params, ll);

    for (int b = 0; b < count; ++b)
        for (int g = 0; g < G; ++g)
            for (int c = 0; c < C; ++c)
                MATRIX_AT(buf->q_bgc[first + b], g, c) = Q_3D(q_flat, b, g, c, G, C);

    TOTAL_BALLOTS = old_total_ballots;
    TOTAL_CANDIDATES = old_total_candidates;
    TOTAL_GROUPS = old_total_groups;
    freeMatrix(&X_ctx);
    if (!all_units)
        freeMatrix(&W_units);
    Free(q_flat);
}

static void E_step_mvn(Matrix *X, Matrix *W, EMBuffers *buf, bool use_cdf, QMethodInput *q_params,
                       double *log_likelihood)
{
    getProbability(buf, buf->theta);

    QMethodInput params = mvn_estep_params(q_params, use_cdf, log_likelihood != NULL);
    double *cdf_seeds = use_cdf ? allocate_cdf_seeds(buf->C, params) : NULL;
    E_step_mvn_units(X, W, buf, use_cdf, params, cdf_seeds, 0, buf->B, log_likelihood);
    if (cdf_seeds != NULL)
        Free(cdf_seeds);
}

// MULT approximation (eq. q_mult) for unit b; the factor I_b - 1 of r_bgc cancels in the ratio
static void E_step_mult_unit(const Matrix *X, const Matrix *W, EMBuffers *buf, int b)
{
    const int G = buf->G;
    const int C = buf->C;

    for (int c = 0; c < C; ++c)
    {
        double acc = 0.0;
        for (int g = 0; g < G; ++g)
            acc += MATRIX_AT_PTR(W, b, g) * MATRIX_AT(buf->prob[b], g, c);
        MATRIX_AT(buf->S_bc, b, c) = acc;
    }

    for (int g = 0; g < G; ++g)
    {
        double denom = 0.0;
        for (int c = 0; c < C; ++c)
        {
            double n = MATRIX_AT(buf->prob[b], g, c) * MATRIX_AT_PTR(X, b, c);
            double d = MATRIX_AT(buf->S_bc, b, c) - MATRIX_AT(buf->prob[b], g, c);
            double v = n / d;
            MATRIX_AT(buf->q_bgc[b], g, c) = v;
            denom += v;
        }
        for (int c = 0; c < C; ++c)
            MATRIX_AT(buf->q_bgc[b], g, c) /= denom;
    }
}

// E-step of a single unit, with its p_bgc already computed. `params` and `cdf_seeds` are only read by the MVN methods.
void E_step_unit(Matrix *X, Matrix *W, EMBuffers *buf, const char *q_method, QMethodInput params, double *cdf_seeds,
                 EMContext *exact_ctx, int b)
{
    if (q_method != NULL && strcmp(q_method, "mvn_pdf") == 0)
        E_step_mvn_units(X, W, buf, false, params, NULL, b, 1, NULL);
    else if (q_method != NULL && strcmp(q_method, "mvn_cdf") == 0)
        E_step_mvn_units(X, W, buf, true, params, cdf_seeds, b, 1, NULL);
    else if (q_method != NULL && strcmp(q_method, "exact") == 0)
        computeQExactBallot(exact_ctx, (uint32_t)b, &buf->prob[b], &buf->q_bgc[b], NULL);
    else
        E_step_mult_unit(X, W, buf, b);
}

static void E_step(Matrix *X, Matrix *W, EMBuffers *buf, const char *q_method, QMethodInput *q_params,
                   EMContext *exact_ctx, double *log_likelihood)
{
    const int B = buf->B;

    if (q_method != NULL && strcmp(q_method, "mvn_pdf") == 0)
    {
        E_step_mvn(X, W, buf, false, q_params, log_likelihood);
        return;
    }
    if (q_method != NULL && strcmp(q_method, "mvn_cdf") == 0)
    {
        E_step_mvn(X, W, buf, true, q_params, log_likelihood);
        return;
    }

    getProbability(buf, buf->theta);

    if (q_method != NULL && strcmp(q_method, "exact") == 0)
    {
        if (exact_ctx == NULL)
            error("E_step: exact method requires an exact EM context.");
        double total_ll = 0.0;
        for (int b = 0; b < B; ++b)
        {
            double ll_b = 0.0;
            computeQExactBallot(exact_ctx, (uint32_t)b, &buf->prob[b], &buf->q_bgc[b],
                                log_likelihood != NULL ? &ll_b : NULL);
            total_ll += ll_b;
        }
        freeExactCandidateArrays((uint32_t)B);
        if (log_likelihood != NULL)
            *log_likelihood = total_ll;
        return;
    }

    for (int b = 0; b < B; ++b)
        E_step_mult_unit(X, W, buf, b);
}

// Minus the expected log-likelihood, up to a constant. buf->prob must be up to date.
static double objective_function(const Matrix *W, const EMBuffers *buf)
{
    double loss = 0.0;
    for (int b = 0; b < buf->B; b++)
    { // --- For each ballot box
        for (int g = 0; g < buf->G; g++)
        { // --- For each group
            double dot = 0.0;
            for (int c = 0; c < buf->C; c++)
                dot += MATRIX_AT(buf->q_bgc[b], g, c) * log(fmax(MATRIX_AT(buf->prob[b], g, c), 1e-12));
            loss -= MATRIX_AT_PTR(W, b, g) * dot;
        }
    }
    return loss;
}

// Gradient of the expected log-likelihood: the block of phi_c is sum_bg w_bg (q_bgc - p_bgc) m_bg. buf->prob must be
// up to date.
static void compute_gradient(const Matrix *W, EMBuffers *buf)
{
    const int Cminus1 = buf->C - 1;
    memset(buf->gvec, 0, (size_t)buf->D * sizeof(double));

    for (int b = 0; b < buf->B; b++)
    {
        for (int g = 0; g < buf->G; g++)
        {
            const double w = MATRIX_AT_PTR(W, b, g);
            for (int c = 0; c < Cminus1; c++)
            {
                const double residual = w * (MATRIX_AT(buf->q_bgc[b], g, c) - MATRIX_AT(buf->prob[b], g, c));
                double *block = buf->gvec + c * buf->dim_phi;
                m_bg_entries(buf, b, g, c, buf->m_index, buf->m_value);
                for (int k = 0; k < buf->nnz; ++k)
                    block[buf->m_index[k]] += residual * buf->m_value[k];
            }
        }
    }
    if (buf->free_theta != NULL)
        for (int j = 0; j < buf->D; ++j)
            if (!buf->free_theta[j])
                buf->gvec[j] = 0.0;
}

// Minus the Hessian: the block (c, c') is sum_bg w_bg p_bgc (1{c = c'} - p_bgc') m_bg m_bg'. buf->prob must be up to
// date. In the reverse direction m_bg differs across columns, so each column keeps its own values. The rows and columns of
// the fixed coefficients are zero, as their gradient, so the damped Newton step does not move them.
void compute_hessian(const Matrix *W, EMBuffers *buf)
{
    const int Cminus1 = buf->C - 1;
    const int nnz = buf->nnz;
    memset(buf->H.data, 0, (size_t)buf->D * buf->D * sizeof(double));

    for (int b = 0; b < buf->B; b++)
    {
        for (int g = 0; g < buf->G; g++)
        {
            const double w = MATRIX_AT_PTR(W, b, g);
            for (int c = 0; c < Cminus1; c++)
                m_bg_entries(buf, b, g, c, buf->m_index, buf->m_value + c * nnz);

            for (int ci = 0; ci < Cminus1; ci++)
            {
                const double p_ci = MATRIX_AT(buf->prob[b], g, ci);
                const double *m_ci = buf->m_value + ci * nnz;
                for (int cj = 0; cj < Cminus1; cj++)
                {
                    const double p_cj = MATRIX_AT(buf->prob[b], g, cj);
                    const double *m_cj = buf->m_value + cj * nnz;
                    const double factor = w * p_ci * ((ci == cj ? 1.0 : 0.0) - p_cj);
                    for (int l = 0; l < nnz; l++)
                    {
                        const int col = cj * buf->dim_phi + buf->m_index[l];
                        for (int k = 0; k < nnz; k++)
                            MATRIX_AT(buf->H, ci * buf->dim_phi + buf->m_index[k], col) += factor * m_ci[k] * m_cj[l];
                    }
                }
            }
        }
    }
    if (buf->free_theta != NULL)
        for (int j = 0; j < buf->D; ++j)
            for (int i = 0; i < buf->D; ++i)
                if (!buf->free_theta[i] || !buf->free_theta[j])
                    MATRIX_AT(buf->H, i, j) = 0.0;
}

// Scale of each coefficient: max(1, sum_bg w_bg |m_bgj|), the size of its gradient when every residual is one
static void gradient_scale(const Matrix *W, EMBuffers *buf, double *scale)
{
    memset(scale, 0, (size_t)buf->D * sizeof(double));
    for (int b = 0; b < buf->B; b++)
    {
        for (int g = 0; g < buf->G; g++)
        {
            const double w = MATRIX_AT_PTR(W, b, g);
            for (int c = 0; c < buf->C - 1; c++)
            {
                m_bg_entries(buf, b, g, c, buf->m_index, buf->m_value);
                for (int k = 0; k < buf->nnz; ++k)
                    scale[c * buf->dim_phi + buf->m_index[k]] += w * fabs(buf->m_value[k]);
            }
        }
    }
    for (int j = 0; j < buf->D; ++j)
        scale[j] = fmax(1.0, scale[j]);
}

static double normalized_gradient(const EMBuffers *buf, const double *scale)
{
    double measure = 0.0;
    for (int j = 0; j < buf->D; ++j)
        measure = fmax(measure, fabs(buf->gvec[j]) / scale[j]);
    return measure;
}

/*
 * Damped Newton method with an Armijo line search. It starts at buf->theta, which receives the result.
 *
 * It stops when the normalized gradient is below NEWTON_GRAD_TOL, after at least one step unless `final`, or after
 * `max_iter` steps. The Hessian is damped as
 * H <- (1 - damping) H + damping * max_diag * I. With `final`, the damping is small and it also stops when both the
 * relative step and the relative change of the objective are negligible.
 */
static NewtonResult Newton_damped(const Matrix *W, EMBuffers *buf, double damping, int max_iter, bool final,
                                  double armijo, double backtracking)
{
    const int D = buf->D;
    double *theta = (double *)Calloc(D, double);
    double *theta_trial = (double *)Calloc(D, double);
    double *scale = (double *)Calloc(D, double);
    memcpy(theta, buf->theta, (size_t)D * sizeof(double));
    gradient_scale(W, buf, scale);
    if (final)
        damping = FINAL_NEWTON_HESSIAN_DAMPING;

    NewtonResult result = {.updates = 0, .final_gradient = INFINITY, .converged = false};
    for (int iter = 0; iter <= max_iter; iter++)
    {
        // ---- Evaluate loss and gradient at the current point
        getProbability(buf, theta);
        const double f0 = objective_function(W, buf);
        compute_gradient(W, buf);

        // Convergence check. Within the EM, the first step is always taken: a skipped M-step would leave the
        // probabilities unchanged and the EM would take it for convergence.
        result.final_gradient = normalized_gradient(buf, scale);
        if (result.final_gradient < NEWTON_GRAD_TOL && (final || iter > 0))
        {
            result.converged = true;
            break;
        }
        // The last pass only evaluates the gradient at the result
        if (iter == max_iter)
            break;

        compute_hessian(W, buf);
        double max_diag = MATRIX_AT(buf->H, 0, 0);
        for (int i = 1; i < D; ++i)
            max_diag = fmax(max_diag, MATRIX_AT(buf->H, i, i));
        for (int j = 0; j < D; ++j)
        {
            for (int i = 0; i < D; ++i)
                MATRIX_AT(buf->H, i, j) *= 1.0 - damping;
            MATRIX_AT(buf->H, j, j) += damping * max_diag;
        }

        // solve_linear_system() solves H v = -g, so the ascent step is -v
        solve_linear_system(D, buf->H.data, buf->gvec, buf->vvec);
        double gv = 0; // grad(loss) * v, gvec stores -grad(loss)
        for (int i = 0; i < D; i++)
        {
            buf->vvec[i] = -buf->vvec[i];
            gv += -buf->gvec[i] * buf->vvec[i];
        }

        // Armijo backtracking line search
        double t = 1.0; // We start with t = 1
        const double t_min = 1e-10;
        double f_trial = f0;
        bool accepted = false;
        while (t >= t_min)
        {
            for (int i = 0; i < D; i++)
                theta_trial[i] = theta[i] + t * buf->vvec[i];
            getProbability(buf, theta_trial);
            f_trial = objective_function(W, buf);
            if (f_trial <= f0 + armijo * t * gv)
            {
                accepted = true;
                break;
            }
            t *= backtracking;
        }
        if (!accepted)
            t = t_min;

        double step = 0.0;
        for (int i = 0; i < D; i++)
        {
            step = fmax(step, fabs(t * buf->vvec[i]) / (1.0 + fabs(theta[i])));
            theta[i] += t * buf->vvec[i];
        }
        result.updates += 1;

        if (final && accepted && step < FINAL_NEWTON_STEP_TOL &&
            fabs(f_trial - f0) / (1.0 + fabs(f0)) < FINAL_NEWTON_OBJECTIVE_TOL)
        {
            result.converged = true;
            break;
        }
    } // --- Newton iteration finishes

    memcpy(buf->theta, theta, (size_t)D * sizeof(double));
    Free(theta);
    Free(theta_trial);
    Free(scale);
    return result;
}

static double compute_ll_multinomial_log(const Matrix *X, // BxC
                                         const Matrix *W, // BxG
                                         EMBuffers *buf)
{
    int B = X->rows;
    int C = X->cols;
    int G = W->cols;

    double total_ll = 0.0;
    const double log_eps = log(1e-12);

    getProbability(buf, buf->theta);

    for (int b = 0; b < B; ++b)
    {
        // compute denominator = sum_g w_bg[b,g]
        double wsum = 0;
        for (int g = 0; g < G; ++g)
            wsum += MATRIX_AT_PTR(W, b, g);
        double denom = wsum + 1e-12;
        double log_denom = log(denom);

        // multinomial factorial term
        double xb = 0;
        for (int c = 0; c < C; ++c)
        {
            double x = MATRIX_AT_PTR(X, b, c);
            double lg = lgamma(x + 1.0);
            total_ll -= lg;
            xb += x;
        }
        total_ll += lgamma(xb + 1.0);

        // data term sum x_bc cdot log(p_bc), computed in log-space
        for (int c = 0; c < C; ++c)
        {
            double max_log = -INFINITY;
            bool any = false;
            for (int g = 0; g < G; ++g)
            {
                double w = MATRIX_AT_PTR(W, b, g);
                double p = MATRIX_AT(buf->prob[b], g, c);
                if (w > 0.0 && p > 0.0)
                {
                    double log_term = log(w) + log(p);
                    if (!any || log_term > max_log)
                        max_log = log_term;
                    any = true;
                }
            }
            double log_marg = -INFINITY;
            if (any)
            {
                double sum_exp = 0.0;
                for (int g = 0; g < G; ++g)
                {
                    double w = MATRIX_AT_PTR(W, b, g);
                    double p = MATRIX_AT(buf->prob[b], g, c);
                    if (w > 0.0 && p > 0.0)
                    {
                        double log_term = log(w) + log(p);
                        sum_exp += exp(log_term - max_log);
                    }
                }
                log_marg = max_log + log(sum_exp);
            }
            double log_pbc = log_marg - log_denom;
            if (!isfinite(log_pbc) || log_pbc < log_eps)
                log_pbc = log_eps;
            total_ll += MATRIX_AT_PTR(X, b, c) * log_pbc;
        }
    }

    return total_ll;
}

static double compute_ll_parametric(const char *q_method, Matrix *X, Matrix *W, EMBuffers *buf, EMContext *exact_ctx,
                                    QMethodInput *q_params)
{
    if (q_method != NULL && strcmp(q_method, "mult") != 0)
    {
        double ll = 0.0;
        E_step(X, W, buf, q_method, q_params, exact_ctx, &ll);
        return ll;
    }
    return compute_ll_multinomial_log(X, W, buf);
}

// Whether the masks fix every coefficient of the covariates at zero
static bool only_alpha_is_free(const EMBuffers *buf)
{
    if (buf->free_theta == NULL)
        return false;
    for (int j = 0; j < buf->D; ++j)
        if (j % buf->dim_phi >= buf->G && buf->free_theta[j])
            return false;
    return true;
}

// `damping` is 1 / (iteration + 1) during the EM. With `final`, Newton runs up to FINAL_NEWTON_ITERATIONS steps.
// Without free effects of the covariates, the Hessian is block diagonal over the groups and it is only damped to avoid a
// singular matrix.
static NewtonResult M_step(const Matrix *W, EMBuffers *buf, const double damping, const int maxnewton, bool final)
{
    const double used_damping = only_alpha_is_free(buf) ? FINAL_NEWTON_HESSIAN_DAMPING : damping;
    return Newton_damped(W, buf, used_damping, final ? FINAL_NEWTON_ITERATIONS : maxnewton, final, 0.5, 0.5);
}

static void average_expected_outcomes_update_q(const Matrix *X, const Matrix *W, EMBuffers *forward, EMBuffers *reverse)
{
    const int B = forward->B;
    const int G = forward->G;
    const int C = forward->C;
    const size_t z_size = (size_t)B * (size_t)G * (size_t)C;
    double *z_avg = (double *)Calloc(z_size, double);

    for (int b = 0; b < B; ++b)
    {
        for (int g = 0; g < G; ++g)
        {
            const double w_bg = MATRIX_AT_PTR(W, b, g);
            for (int c = 0; c < C; ++c)
            {
                const double x_bc = MATRIX_AT_PTR(X, b, c);
                const double z_forward = w_bg * MATRIX_AT(forward->q_bgc[b], g, c);
                const double z_reverse = x_bc * MATRIX_AT(reverse->q_bgc[b], c, g);
                Q_3D(z_avg, b, g, c, G, C) = 0.5 * (z_forward + z_reverse);
            }
        }
    }

    for (int b = 0; b < B; ++b)
    {
        for (int g = 0; g < G; ++g)
        {
            const double den = MATRIX_AT_PTR(W, b, g);
            double sum = 0.0;
            for (int c = 0; c < C; ++c)
            {
                double value = den > 0.0 ? Q_3D(z_avg, b, g, c, G, C) / den : 1.0 / (double)C;
                if (!isfinite(value) || value < 0.0)
                    value = 0.0;
                MATRIX_AT(forward->q_bgc[b], g, c) = value;
                sum += value;
            }
            if (!isfinite(sum) || sum <= 0.0)
            {
                const double uniform = 1.0 / (double)C;
                for (int c = 0; c < C; ++c)
                    MATRIX_AT(forward->q_bgc[b], g, c) = uniform;
            }
            else
            {
                for (int c = 0; c < C; ++c)
                    MATRIX_AT(forward->q_bgc[b], g, c) /= sum;
            }
        }
    }

    for (int b = 0; b < B; ++b)
    {
        for (int c = 0; c < C; ++c)
        {
            const double den = MATRIX_AT_PTR(X, b, c);
            double sum = 0.0;
            for (int g = 0; g < G; ++g)
            {
                double value = den > 0.0 ? Q_3D(z_avg, b, g, c, G, C) / den : 1.0 / (double)G;
                if (!isfinite(value) || value < 0.0)
                    value = 0.0;
                MATRIX_AT(reverse->q_bgc[b], c, g) = value;
                sum += value;
            }
            if (!isfinite(sum) || sum <= 0.0)
            {
                const double uniform = 1.0 / (double)G;
                for (int g = 0; g < G; ++g)
                    MATRIX_AT(reverse->q_bgc[b], c, g) = uniform;
            }
            else
            {
                for (int g = 0; g < G; ++g)
                    MATRIX_AT(reverse->q_bgc[b], c, g) /= sum;
            }
        }
    }

    Free(z_avg);
}

static void apply_joint_or_separate_lp(Matrix *X, Matrix *W, EMBuffers *forward, EMBuffers *reverse)
{
    for (int b = 0; b < forward->B; ++b)
    {
        int status = LPW_joint_symmetric(X, W, forward->q_bgc, reverse->q_bgc, b);
        if (status != 0)
        {
            LPW(X, W, forward->q_bgc, b);
            LPW(W, X, reverse->q_bgc, b);
        }
    }
}

static void apply_joint_kl_or_lp(Matrix *X, Matrix *W, EMBuffers *forward, EMBuffers *reverse)
{
    for (int b = 0; b < forward->B; ++b)
    {
        int status = KL_joint_symmetric(X, W, forward->q_bgc, reverse->q_bgc, b);
        if (status != 0)
            status = LPW_joint_symmetric(X, W, forward->q_bgc, reverse->q_bgc, b);
        if (status != 0)
        {
            LPW(X, W, forward->q_bgc, b);
            LPW(W, X, reverse->q_bgc, b);
        }
    }
}

static double elapsed_seconds(const struct timespec *start)
{
    struct timespec now;
    clock_gettime(CLOCK_MONOTONIC_RAW, &now);
    return (double)(now.tv_sec - start->tv_sec) + (double)(now.tv_nsec - start->tv_nsec) * 1e-9;
}

static void print_final_newton(const char *direction, const NewtonResult *result)
{
    Rprintf("Final M-step%s: %d Newton step%s, normalized gradient = %.3e, converged = %s.\n", direction,
            result->updates, result->updates == 1 ? "" : "s", result->final_gradient, result->converged ? "yes" : "no");
}

void initial_alpha(const char *method, const Matrix *X, const Matrix *W, int dim_phi, double *theta)
{
    const int B = X->rows, C = X->cols, G = W->cols;
    const double min_prob = 1e-10; // A probability of zero has no finite logarithm
    double *prob = Calloc(C, double);

    for (int g = 0; g < G; g++)
    {
        double total = 0.0;
        memset(prob, 0, C * sizeof(double));
        if (strcmp(method, "random") == 0)
        {
            for (int c = 0; c < C; c++)
                prob[c] = unif_rand();
        }
        else if (strcmp(method, "uniform") != 0)
        {
            // Share of each candidate in each ballot box, weighted by the voters of the group, or by all of them
            const bool by_group = strcmp(method, "group_proportional") == 0;
            for (int b = 0; b < B; b++)
            {
                double votes = 0.0;
                for (int c = 0; c < C; c++)
                    votes += MATRIX_AT_PTR(X, b, c);
                if (votes <= 0.0)
                    continue;
                const double weight = by_group ? MATRIX_AT_PTR(W, b, g) / votes : 1.0;
                for (int c = 0; c < C; c++)
                    prob[c] += weight * MATRIX_AT_PTR(X, b, c);
            }
        }
        for (int c = 0; c < C; c++)
            total += prob[c];
        // "uniform", and the groups without voters
        for (int c = 0; c < C; c++)
            prob[c] = total > 0.0 ? fmax(prob[c] / total, min_prob) : 1.0;
        for (int c = 0; c < C - 1; c++)
            theta[c * dim_phi + g] = log(prob[c] / prob[C - 1]);
    }
    Free(prob);
}

Matrix *EM_Algorithm(Matrix *X, Matrix *W, Matrix *V, Matrix *T, Matrix *theta, const int *free_theta,
                     const int maxiter, const double maxtime, const double ll_threshold, const double param_threshold,
                     const char *parametric_convergence, const int maxnewton, const bool verbose,
                     double *out_elapsed, int *total_iterations, int *finish_id, double *logLikelihood, Matrix **out_q,
                     Matrix **out_expected, const char *adjust_prob_cond_method, bool adjust_prob_cond_every,
                     const char *q_method, QMethodInput *q_params, bool reverse)
{
    int B = X->rows;
    int C = X->cols;
    int G = W->cols;

    // Initialize buffers
    EMBuffers buf;
    init_EMBuffers(&buf, B, G, C, V, T, reverse);
    buf.free_theta = free_theta;
    memcpy(buf.theta, theta->data, (size_t)buf.D * sizeof(double));
    Matrix X_exact = (Matrix){0};
    EMContext *exact_ctx = NULL;
    if (q_method != NULL && strcmp(q_method, "exact") == 0)
        exact_ctx = create_parametric_exact_context(X, W, &X_exact);

    const bool use_adjustment = adjust_prob_cond_method != NULL && strcmp(adjust_prob_cond_method, "") != 0;
    QAdjustment adjustment = init_q_adjustment(adjust_prob_cond_method, X, W);

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC_RAW, &t0); // Start timer
    double current_ll = -DBL_MAX;            // log-likelihood
    double new_ll = -DBL_MAX;                // log-likelihood
    double tol = 1.0;
    const bool use_probability_convergence = strcmp(parametric_convergence, "log_likelihood") != 0;
    Matrix *old_prob = use_probability_convergence ? alloc_matrix_array(B, G, buf.C) : NULL;
    int finish = FINISH_MAXITER;
    for (int iter = 0; iter < maxiter; iter++)
    {
        *total_iterations += 1;
        tol = 1.0 / (iter + 1);
        E_step(X, W, &buf, q_method, q_params, exact_ctx, NULL);
        if (use_probability_convergence)
            copy_matrix_array(old_prob, buf.prob, B);
        if (adjust_prob_cond_every)
            adjust_q(&adjustment, X, W, &buf);
        M_step(W, &buf, tol, maxnewton, false);
        new_ll = compute_ll_parametric(q_method, X, W, &buf, exact_ctx, q_params);

        // Check if the user want to interrupt the process
        if (iter % 5 == 0)
            R_CheckUserInterrupt();

        if (verbose)
        {
            Rprintf("Iteration %d: log-likelihood = %.4f\n", iter + 1, new_ll);
        }

        // Check for convergence
        if (!use_probability_convergence && current_ll >= new_ll && verbose)
            Rprintf("Log-likelihood did not increase: %.6f -> %.6f\n", current_ll, new_ll);

        // It converges if:
        // - Iterations are greater than 1 and;
        // - The likelihood decreases more than the threshold (ll_threshold) or;
        // - The probability converges or;
        // - Log-likelihood increases.
        const bool converged =
            use_probability_convergence
                ? iter >= 1 && (fabs(new_ll - current_ll) < ll_threshold ||
                                converge_parametric_probability(old_prob, buf.prob, W, B, param_threshold,
                                                                parametric_convergence))
                : fabs(new_ll - current_ll) <= ll_threshold || current_ll >= new_ll;
        if (converged)
        {
            finish = FINISH_CONVERGED;
            if (verbose)
            {
                Rprintf("Converged after %d iterations.\n", iter + 1);
            }
            break;
        }
        if (!isfinite(new_ll))
        {
            finish = FINISH_NONFINITE_LL;
            break;
        }
        if (elapsed_seconds(&t0) >= maxtime)
        {
            finish = FINISH_MAXTIME;
            if (verbose)
                Rprintf("Time limit reached.\n");
            break;
        }
        current_ll = new_ll;
    }
    if (finish == FINISH_MAXITER && verbose)
        Rprintf("Maximum number of iterations reached without convergence.\n");
    // Closing of the algorithm.
    // Final E-step, one adjustment of q, and the M-step. After convergence, the M-step is solved to high precision, so
    // the returned parameters maximize the expected log-likelihood of the returned q.
    const bool converged = finish == FINISH_CONVERGED;
    E_step(X, W, &buf, q_method, q_params, exact_ctx, NULL);
    if (use_adjustment)
        adjust_q(&adjustment, X, W, &buf);
    if (use_adjustment || converged)
    {
        NewtonResult final_newton = M_step(W, &buf, tol, maxnewton, converged);
        if (verbose && converged)
            print_final_newton("", &final_newton);
    }
    // Newton may leave the probabilities of a trial step in the buffer
    getProbability(&buf, buf.theta);

    if (out_q != NULL)
    {
        Matrix *q_out = alloc_matrix_array(B, G, buf.C);
        copy_matrix_array(q_out, buf.q_bgc, B);
        *out_q = q_out;
    }
    if (out_expected != NULL)
    {
        Matrix *expected_out = alloc_matrix_array(B, G, buf.C);
        compute_expected_outcome(W, buf.q_bgc, expected_out, B, G, buf.C);
        *out_expected = expected_out;
    }

    // The log-likelihood belongs to the returned parameters. It goes after copying q because it may run an E-step,
    // which overwrites it. Without a final M-step, the last iteration already evaluated these parameters.
    if (use_adjustment || converged)
        new_ll = compute_ll_parametric(q_method, X, W, &buf, exact_ctx, q_params);

    clock_gettime(CLOCK_MONOTONIC_RAW, &t1);

    // Compute elapsed seconds
    double sec = (double)(t1.tv_sec - t0.tv_sec);
    double nsec = (double)(t1.tv_nsec - t0.tv_nsec) * 1e-9;
    *out_elapsed = sec + nsec;
    *logLikelihood = new_ll;
    if (finish_id != NULL)
        *finish_id = finish;

    memcpy(theta->data, buf.theta, (size_t)buf.D * sizeof(double));
    Matrix *finalProb = buf.prob;
    // detach buf.prob so we don't free it:
    buf.prob = NULL;
    free_EMBuffers(&buf);
    free_matrix_array(old_prob, B);
    free_q_adjustment(&adjustment);
    if (exact_ctx != NULL)
        cleanup(exact_ctx);
    if (X_exact.data != NULL)
        freeMatrix(&X_exact);

    return finalProb; // Return the final probabilities
}

Matrix *EM_Algorithm_Symmetric(Matrix *X, Matrix *W, Matrix *V, Matrix *T, Matrix *theta, const Matrix *theta_inv,
                               const int maxiter, const double maxtime, const double ll_threshold, const double param_threshold,
                               const char *parametric_convergence, const int maxnewton, const bool verbose,
                               double *out_elapsed, int *total_iterations, int *finish_id, double *logLikelihood, Matrix **out_q,
                               Matrix **out_expected, const char *adjust_prob_cond_method, bool adjust_prob_cond_every,
                               const char *q_method, QMethodInput *q_params)
{
    int B = X->rows;
    int C = X->cols;
    int G = W->cols;

    if (C < 2 || G < 2)
        error("Parametric symmetric EM requires at least two candidates and two groups.");

    EMBuffers forward;
    EMBuffers reverse;
    init_EMBuffers(&forward, B, G, C, V, T, false);
    init_EMBuffers(&reverse, B, C, G, V, T, true);
    memcpy(forward.theta, theta->data, (size_t)forward.D * sizeof(double));
    memcpy(reverse.theta, theta_inv->data, (size_t)reverse.D * sizeof(double));
    Matrix X_exact_forward = (Matrix){0};
    Matrix X_exact_reverse = (Matrix){0};
    EMContext *exact_forward = NULL;
    EMContext *exact_reverse = NULL;
    if (q_method != NULL && strcmp(q_method, "exact") == 0)
    {
        exact_forward = create_parametric_exact_context(X, W, &X_exact_forward);
        exact_reverse = create_parametric_exact_context(W, X, &X_exact_reverse);
    }

    bool use_kl = (adjust_prob_cond_method != NULL && strcmp(adjust_prob_cond_method, "kl") == 0);
    bool use_project_lp = (adjust_prob_cond_method != NULL && strcmp(adjust_prob_cond_method, "project_lp") == 0);
    bool use_lp = (adjust_prob_cond_method != NULL && strcmp(adjust_prob_cond_method, "lp") == 0);

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC_RAW, &t0);
    double old_ll_forward = -DBL_MAX;
    double old_ll_reverse = -DBL_MAX;
    double new_ll_forward = -DBL_MAX;
    double new_ll_reverse = -DBL_MAX;
    double tol = 1.0;
    const bool use_probability_convergence = strcmp(parametric_convergence, "log_likelihood") != 0;
    Matrix *old_prob_forward = use_probability_convergence ? alloc_matrix_array(B, G, C) : NULL;
    Matrix *old_prob_reverse = use_probability_convergence ? alloc_matrix_array(B, C, G) : NULL;
    int finish = FINISH_MAXITER;

    for (int iter = 0; iter < maxiter; ++iter)
    {
        *total_iterations += 1;
        tol = 1.0 / (iter + 1);

        E_step(X, W, &forward, q_method, q_params, exact_forward, NULL);
        E_step(W, X, &reverse, q_method, q_params, exact_reverse, NULL);
        if (use_probability_convergence)
        {
            copy_matrix_array(old_prob_forward, forward.prob, B);
            copy_matrix_array(old_prob_reverse, reverse.prob, B);
        }

        if (adjust_prob_cond_every && (use_kl || use_project_lp))
            apply_joint_kl_or_lp(X, W, &forward, &reverse);
        else if (adjust_prob_cond_every && use_lp)
            apply_joint_or_separate_lp(X, W, &forward, &reverse);

        average_expected_outcomes_update_q(X, W, &forward, &reverse);

        M_step(W, &forward, tol, maxnewton, false);
        M_step(X, &reverse, tol, maxnewton, false);

        new_ll_forward = compute_ll_parametric(q_method, X, W, &forward, exact_forward, q_params);
        new_ll_reverse = compute_ll_parametric(q_method, W, X, &reverse, exact_reverse, q_params);

        if (iter % 5 == 0)
            R_CheckUserInterrupt();

        if (verbose)
        {
            Rprintf("Iteration %d: forward log-likelihood = %.4f, reverse log-likelihood = %.4f\n", iter + 1,
                    new_ll_forward, new_ll_reverse);
        }

        // Both directions must satisfy the rule
        bool converged_forward;
        bool converged_reverse;
        if (use_probability_convergence)
        {
            converged_forward =
                iter >= 1 && (fabs(new_ll_forward - old_ll_forward) < ll_threshold ||
                              converge_parametric_probability(old_prob_forward, forward.prob, W, B, param_threshold,
                                                              parametric_convergence));
            converged_reverse =
                iter >= 1 && (fabs(new_ll_reverse - old_ll_reverse) < ll_threshold ||
                              converge_parametric_probability(old_prob_reverse, reverse.prob, X, B, param_threshold,
                                                              parametric_convergence));
        }
        else
        {
            converged_forward =
                fabs(new_ll_forward - old_ll_forward) <= ll_threshold || old_ll_forward >= new_ll_forward;
            converged_reverse =
                fabs(new_ll_reverse - old_ll_reverse) <= ll_threshold || old_ll_reverse >= new_ll_reverse;
        }
        if (converged_forward && converged_reverse)
        {
            finish = FINISH_CONVERGED;
            if (verbose)
                Rprintf("Parametric symmetric EM converged after %d iterations.\n", iter + 1);
            break;
        }
        if (!isfinite(new_ll_forward) || !isfinite(new_ll_reverse))
        {
            finish = FINISH_NONFINITE_LL;
            break;
        }
        if (elapsed_seconds(&t0) >= maxtime)
        {
            finish = FINISH_MAXTIME;
            if (verbose)
                Rprintf("Time limit reached.\n");
            break;
        }

        old_ll_forward = new_ll_forward;
        old_ll_reverse = new_ll_reverse;
    }

    // Same closing as EM_Algorithm(), with one E-step per direction and one joint adjustment
    E_step(X, W, &forward, q_method, q_params, exact_forward, NULL);
    E_step(W, X, &reverse, q_method, q_params, exact_reverse, NULL);
    if (use_kl || use_project_lp)
        apply_joint_kl_or_lp(X, W, &forward, &reverse);
    average_expected_outcomes_update_q(X, W, &forward, &reverse);
    if (use_lp)
        apply_joint_or_separate_lp(X, W, &forward, &reverse);

    const bool converged = finish == FINISH_CONVERGED;
    NewtonResult final_forward = M_step(W, &forward, tol, maxnewton, converged);
    NewtonResult final_reverse = M_step(X, &reverse, tol, maxnewton, converged);
    if (verbose && converged)
    {
        print_final_newton(" (forward)", &final_forward);
        print_final_newton(" (reverse)", &final_reverse);
    }
    getProbability(&forward, forward.theta);

    if (out_q != NULL)
    {
        Matrix *q_out = alloc_matrix_array(B, G, forward.C);
        copy_matrix_array(q_out, forward.q_bgc, B);
        *out_q = q_out;
    }
    if (out_expected != NULL)
    {
        Matrix *expected_out = alloc_matrix_array(B, G, forward.C);
        compute_expected_outcome(W, forward.q_bgc, expected_out, B, G, forward.C);
        *out_expected = expected_out;
    }

    // As in EM_Algorithm(), evaluated at the returned parameters once q has been copied
    new_ll_forward = compute_ll_parametric(q_method, X, W, &forward, exact_forward, q_params);
    new_ll_reverse = compute_ll_parametric(q_method, W, X, &reverse, exact_reverse, q_params);

    clock_gettime(CLOCK_MONOTONIC_RAW, &t1);

    double sec = (double)(t1.tv_sec - t0.tv_sec);
    double nsec = (double)(t1.tv_nsec - t0.tv_nsec) * 1e-9;
    *out_elapsed = sec + nsec;
    *logLikelihood = 0.5 * (new_ll_forward + new_ll_reverse);
    if (finish_id != NULL)
        *finish_id = finish;

    memcpy(theta->data, forward.theta, (size_t)forward.D * sizeof(double));

    Matrix *finalProb = forward.prob;
    forward.prob = NULL;

    free_EMBuffers(&forward);
    free_EMBuffers(&reverse);
    free_matrix_array(old_prob_forward, B);
    free_matrix_array(old_prob_reverse, B);
    if (exact_forward != NULL)
        cleanup(exact_forward);
    if (exact_reverse != NULL)
        cleanup(exact_reverse);
    if (X_exact_forward.data != NULL)
        freeMatrix(&X_exact_forward);
    if (X_exact_reverse.data != NULL)
        freeMatrix(&X_exact_reverse);

    return finalProb;
}
