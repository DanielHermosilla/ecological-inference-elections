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
#include "exact.h"
#include "KL.h"
#include "LP.h"
#include "globals.h"
#include "multivariate-cdf.h"
#include "multivariate-pdf.h"
#include "utils_matrix.h"
#include <R.h>
#include <R_ext/BLAS.h>
#include <R_ext/Memory.h>
#include <R_ext/RS.h>    /* for R_Calloc/R_Free, F77_CALL */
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
#ifndef BLAS_INT
#define BLAS_INT int
#endif
#undef I

typedef struct
{
    int B, G, C, A, D;
    Matrix *prob;  // length B, each G x C
    Matrix S_bc;   // B x C
    Matrix *q_bgc; // length B, each G x C
    Matrix VxA;    // B x (C-1)
    Matrix alpha;
    Matrix beta;
    Matrix grad_alpha; // (C-1) x A
    Matrix grad_beta;  // G x (C-1)
    Matrix H;          // D x D Hessian
    double *gvec;      // length D
    double *vvec;      // length D
} EMBuffers;

extern EMContext *createEMContext(Matrix *X, Matrix *W, const char *method, QMethodInput params);
extern void cleanup(EMContext *ctx);

void init_EMBuffers(EMBuffers *buf, int B, int G, int Cminus1, int A)
{
    buf->B = B;
    buf->G = G;
    buf->C = Cminus1 + 1;
    buf->A = A;
    buf->D = Cminus1 * A + G * Cminus1;

    // Preallocate probability tensor
    buf->prob = (Matrix *)Calloc(B, Matrix);
    for (int b = 0; b < B; ++b)
    {
        buf->prob[b] = createMatrix(G, buf->C);
    }

    // Preallocate S_bc
    buf->S_bc = createMatrix(B, buf->C);

    // Preallocate q_bgc
    buf->q_bgc = (Matrix *)Calloc(B, Matrix);
    for (int b = 0; b < B; ++b)
    {
        buf->q_bgc[b] = createMatrix(G, buf->C);
    }

    // Preallocate VxA
    buf->VxA = createMatrix(B, Cminus1);

    // Gradients and Hessian

    buf->grad_alpha = createMatrix(Cminus1, A);
    buf->grad_beta = createMatrix(G, Cminus1);
    buf->H = createMatrix(buf->D, buf->D);

    // Vectors
    buf->gvec = (double *)Calloc(buf->D, double);
    buf->vvec = (double *)Calloc(buf->D, double);
}

void free_EMBuffers(EMBuffers *buf)
{
    for (int b = 0; b < buf->B; ++b)
    {
        if (buf->prob != NULL)
            freeMatrix(&buf->prob[b]);
        if (buf->q_bgc != NULL)
            freeMatrix(&buf->q_bgc[b]);
    }
    Free(buf->prob);
    Free(buf->q_bgc);

    freeMatrix(&buf->VxA);
    freeMatrix(&buf->S_bc);

    freeMatrix(&buf->H);
    freeMatrix(&buf->grad_alpha);
    freeMatrix(&buf->grad_beta);
    Free(buf->gvec);
    Free(buf->vvec);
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

static EMContext *create_parametric_exact_context(Matrix *X, Matrix *W, Matrix *X_transposed)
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

static void projectQ(const Matrix *X, const Matrix *W, EMBuffers *buf, const Matrix *norm, const double *scale_factors)
{
    int B = buf->B;
    int G = buf->G;
    int C = buf->C;

    Matrix temp = createMatrix(B, C);
    for (int b = 0; b < B; b++)
    {
        for (int c = 0; c < C; c++)
        {
            double sum = 0.0;
            for (int g = 0; g < G; g++)
            {
                sum += MATRIX_AT(buf->q_bgc[b], g, c) * MATRIX_AT_PTR(W, b, g) * scale_factors[b];
            }
            MATRIX_AT(temp, b, c) = sum;
        }
    }

    for (int b = 0; b < B; b++)
    {
        for (int g = 0; g < G; g++)
        {
            for (int c = 0; c < C; c++)
            {
                double predictedVote = MATRIX_AT(temp, b, c);
                MATRIX_AT(buf->q_bgc[b], g, c) = MATRIX_AT(buf->q_bgc[b], g, c) -
                                                 (predictedVote - MATRIX_AT_PTR(X, b, c)) * MATRIX_AT_PTR(norm, b, g);
            }
        }
    }

    for (int b = 0; b < B; b++)
    {
        for (int g = 0; g < G; g++)
        {
            for (int c = 0; c < C; c++)
            {
                double q = MATRIX_AT(buf->q_bgc[b], g, c);
                if (q < 0 || q > 1)
                {
                    LPW(X, W, buf->q_bgc, b);
                }
            }
        }
    }

    freeMatrix(&temp);
}

// Adjusts q to the margins with the requested method. An empty or NULL method leaves q unchanged.
static void adjust_q(Matrix *X, Matrix *W, EMBuffers *buf, const char *method, const Matrix *norm,
                     const double *scale_factors)
{
    if (method == NULL)
        return;
    if (strcmp(method, "project_lp") == 0)
        projectQ(X, W, buf, norm, scale_factors);
    else if (strcmp(method, "kl") == 0)
    {
        for (int b = 0; b < buf->B; b++)
            if (KL_project(X, W, buf->q_bgc, b) != 0)
                LPW(X, W, buf->q_bgc, b);
    }
    else if (strcmp(method, "lp") == 0)
    {
        for (int b = 0; b < buf->B; b++)
            LPW(X, W, buf->q_bgc, b);
    }
}

// Calculates a B x G X C tensor with the probabilities of each district
/*
void getProbability(EMBuffers *buf, Matrix *V, Matrix *alpha, Matrix *beta)
{
    int B = buf->B, G = buf->G, Cminus1 = alpha->rows, C = buf->C;

    // ---- Generate needed matrices
    Matrix alphaTransposed = transposeMatrix(alpha);

    // ---- Multiply V and alpha transposed
    Matrix VxA = matrixMultiplication(V, &alphaTransposed);

    // ---- Exponentiate
    for (int b = 0; b < B; b++)
    { // --- For each district
        for (int g = 0; g < G; g++)
        { // --- For each group
            double sum = 0.0;
            for (int c = 0; c < Cminus1; c++)
            { // --- For each candidate
                // Obtain the exponential of the linear combination
                double u = MATRIX_AT_PTR(beta, g, c) + MATRIX_AT(VxA, b, c);
                double ex = exp(u);
                MATRIX_AT(buf->prob[b], g, c) = exp(u);
                sum += ex;
            }

            // Base line candidate
            MATRIX_AT(buf->prob[b], g, Cminus1) = 1;
            sum += 1;

            for (int c = 0; c < C; c++)
            { // --- For each candidate
                // Normalize
                MATRIX_AT(buf->prob[b], g, c) /= sum;
            }
        }
    }
    // Free matrices
    freeMatrix(&alphaTransposed);
    freeMatrix(&VxA);
}
*/
// Compute and normalize buf->prob[b][g][c] = softmax_c( beta[g,c] + (V\times \alpha^T)[b,c] )
// buf->C must be \alpha->rows+1
void getProbability(EMBuffers *buf,
                    Matrix *V,           // B×A
                    const Matrix *alpha, // (C-1)×A
                    const Matrix *beta)  // G×(C-1)
{
    int B = buf->B;
    int G = buf->G;
    int Cminus1 = alpha->rows;
    int C = buf->C; // = Cminus1+1

    // 1) compute V × αᵀ into the preallocated buffer
    char transA = 'N';
    char transB = 'T';
    double one = 1.0, zero = 0.0;
    BLAS_INT m = B;
    BLAS_INT n = Cminus1;
    BLAS_INT k = V->cols;
    BLAS_INT lda = V->rows;
    BLAS_INT ldb = alpha->rows;
    BLAS_INT ldc = buf->VxA.rows;

    F77_CALL(dgemm)
    (&transA, &transB, &m, &n, &k, &one, V->data, &lda, alpha->data, &ldb, &zero, buf->VxA.data, &ldc FCONE FCONE);

    // 2) exponentiate & normalize into buf->prob (stabilized softmax)
    for (int b = 0; b < B; ++b)
    {
        for (int g = 0; g < G; ++g)
        {
            double max_u = 0.0; // include baseline logit = 0
            for (int c = 0; c < Cminus1; ++c)
            {
                double u = MATRIX_AT_PTR(beta, g, c) + MATRIX_AT(buf->VxA, b, c);
                if (u > max_u)
                    max_u = u;
            }

            double sum = exp(-max_u); // baseline term
            for (int c = 0; c < Cminus1; ++c)
            {
                double u = MATRIX_AT_PTR(beta, g, c) + MATRIX_AT(buf->VxA, b, c);
                double ex = exp(u - max_u);
                MATRIX_AT(buf->prob[b], g, c) = ex;
                sum += ex;
            }
            MATRIX_AT(buf->prob[b], g, Cminus1) = exp(-max_u);

            // normalize all C entries
            for (int c = 0; c < C; ++c)
            {
                MATRIX_AT(buf->prob[b], g, c) /= sum;
            }
        }
    }
}

static void E_step_mvn(Matrix *X, Matrix *W, Matrix *V, EMBuffers *buf, bool use_cdf,
                       QMethodInput *q_params, double *log_likelihood)
{
    const int B = buf->B;
    const int G = buf->G;
    const int C = buf->C;

    getProbability(buf, V, &buf->alpha, &buf->beta);

    Matrix X_ctx = createMatrix(C, B);
    for (int b = 0; b < B; ++b)
        for (int c = 0; c < C; ++c)
            MATRIX_AT(X_ctx, c, b) = MATRIX_AT_PTR(X, b, c);

    double *q_flat = (double *)Calloc((size_t)B * (size_t)G * (size_t)C, double);
    EMContext ctx = {0};
    ctx.X = X_ctx;
    ctx.W = *W;
    ctx.probabilities = buf->prob[0];
    ctx.q = q_flat;
    ctx.B = (uint32_t)B;
    ctx.G = (uint16_t)G;
    ctx.C = (uint16_t)C;

    uint32_t old_total_ballots = TOTAL_BALLOTS;
    uint16_t old_total_candidates = TOTAL_CANDIDATES;
    uint16_t old_total_groups = TOTAL_GROUPS;
    TOTAL_BALLOTS = (uint32_t)B;
    TOTAL_CANDIDATES = (uint16_t)C;
    TOTAL_GROUPS = (uint16_t)G;

    QMethodInput params = {0};
    if (q_params != NULL)
        params = *q_params;
    params.computeLL = log_likelihood != NULL;
    if (use_cdf)
    {
        if (params.monteCarloIter <= 0)
            params.monteCarloIter = 5000;
        if (!(params.errorThreshold > 0.0) || !isfinite(params.errorThreshold))
            params.errorThreshold = 1e-3;
        if (params.simulationMethod == NULL)
            params.simulationMethod = "genz";
        allocateSeed(&ctx, params);
    }

    double ignored_ll = 0.0;
    double *ll = log_likelihood != NULL ? log_likelihood : &ignored_ll;
    if (use_cdf)
        computeQMultivariateCDFByBallot(&ctx, buf->prob, params, ll);
    else
        computeQMultivariatePDFByBallot(&ctx, buf->prob, params, ll);

    for (int b = 0; b < B; ++b)
        for (int g = 0; g < G; ++g)
            for (int c = 0; c < C; ++c)
                MATRIX_AT(buf->q_bgc[b], g, c) = Q_3D(q_flat, b, g, c, G, C);

    if (ctx.cdf_seeds != NULL)
        Free(ctx.cdf_seeds);
    TOTAL_BALLOTS = old_total_ballots;
    TOTAL_CANDIDATES = old_total_candidates;
    TOTAL_GROUPS = old_total_groups;
    freeMatrix(&X_ctx);
    Free(q_flat);
}

void E_step(Matrix *X, Matrix *W, Matrix *V, EMBuffers *buf, const char *q_method, QMethodInput *q_params,
            EMContext *exact_ctx, double *log_likelihood)
{

    int B = buf->B, G = buf->G, C = buf->C;

    if (q_method != NULL && strcmp(q_method, "mvn_pdf") == 0)
    {
        E_step_mvn(X, W, V, buf, false, q_params, log_likelihood);
        return;
    }
    if (q_method != NULL && strcmp(q_method, "mvn_cdf") == 0)
    {
        E_step_mvn(X, W, V, buf, true, q_params, log_likelihood);
        return;
    }

    // ---- Get the probabilities
    getProbability(buf, V, &buf->alpha, &buf->beta);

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
    {
        for (int c = 0; c < C; ++c)
        {
            double acc = 0.0;
            for (int g = 0; g < G; ++g)
            {
                acc += MATRIX_AT_PTR(W, b, g) * MATRIX_AT(buf->prob[b], g, c);
            }
            MATRIX_AT(buf->S_bc, b, c) = acc;
        }
    }

    // --- Compute q_bgc
    for (int b = 0; b < B; ++b)
    {
        for (int g = 0; g < G; ++g)
        {
            double denom = 0.0;
            // --- first compute numerators into local array
            for (int c = 0; c < C; ++c)
            {
                double n = MATRIX_AT(buf->prob[b], g, c) * MATRIX_AT_PTR(X, b, c);
                double d = MATRIX_AT(buf->S_bc, b, c) - MATRIX_AT(buf->prob[b], g, c);
                double v = n / d;
                MATRIX_AT(buf->q_bgc[b], g, c) = v;
                denom += v;
            }
            // --- normalize
            for (int c = 0; c < C; ++c)
            {
                MATRIX_AT(buf->q_bgc[b], g, c) /= denom;
            }
        }
    }
}

double objective_function(Matrix *W, Matrix *V, EMBuffers *buf, const Matrix *alpha_eval, const Matrix *beta_eval,
                          const bool prob_valid)
{

    int B = buf->B, G = buf->G, C = buf->C;

    double loss = 0.0;

    // --- Get probabilities
    if (!prob_valid)
        getProbability(buf, V, alpha_eval, beta_eval);

    // --- Get the dot product
    for (int b = 0; b < B; b++)
    { // --- For each ballot box
        for (int g = 0; g < G; g++)
        { // --- For each group
            // Must be a continuos pointer, hence, the macro can't be used
            double dot = 0.0;
            for (int c = 0; c < C; c++)
            {
                double q = MATRIX_AT(buf->q_bgc[b], g, c);
                double p = MATRIX_AT(buf->prob[b], g, c);
                dot += q * log(fmax(p, 1e-12));
            }
            loss -= MATRIX_AT_PTR(W, b, g) * dot; // Check if it is to sum or to substract
        }
    }
    return loss;
}

void compute_gradients(const Matrix *W, Matrix *V, EMBuffers *buf, const Matrix *alpha_eval, const Matrix *beta_eval,
                       const bool prob_valid)
{

    int B = buf->B, G = buf->G, Cminus1 = buf->C - 1, A = buf->A;

    // --- Get probabilities
    if (!prob_valid)
        getProbability(buf, V, alpha_eval, beta_eval);

    for (int g = 0; g < G; g++)
    {
        for (int c = 0; c < Cminus1; c++)
        {
            double sum1 = 0;
            double sum2 = 0;
            for (int b = 0; b < B; b++)
            {
                double w = MATRIX_AT_PTR(W, b, g);
                sum1 += w * MATRIX_AT(buf->q_bgc[b], g, c);
                sum2 += w * MATRIX_AT(buf->prob[b], g, c);
            }
            MATRIX_AT(buf->grad_beta, g, c) = sum1 - sum2;
        }
    }

    for (int c = 0; c < Cminus1; c++)
    {
        for (int a = 0; a < A; a++)
        {
            double sum1 = 0;
            double sum2 = 0;
            for (int b = 0; b < B; b++)
            {
                for (int g = 0; g < G; g++)
                {
                    double w = MATRIX_AT_PTR(W, b, g);
                    double q = MATRIX_AT(buf->q_bgc[b], g, c);
                    double v = MATRIX_AT_PTR(V, b, a);
                    double p = MATRIX_AT(buf->prob[b], g, c);
                    sum1 += w * q * v;
                    sum2 += w * p * v;
                }
            }
            MATRIX_AT(buf->grad_alpha, c, a) = sum1 - sum2;
        }
    }
}

void compute_hessian(const Matrix *W, // B \times G
                     Matrix *V,       // B \times A
                     EMBuffers *buf,
                     const Matrix *alpha_eval, // (C-1) \times A
                     const Matrix *beta_eval,  // G \times (C-1)
                     const bool prob_valid)
{

    int B = buf->B, G = buf->G, Cm = buf->C - 1, A = buf->A, D = buf->D;
    int d_alpha = Cm * A;
    int d_beta = G * Cm;
    /* 1) zero out the entire Hessian */
    memset(buf->H.data, 0, D * D * sizeof(double));

    /* 2) compute p_bgc once */
    if (!prob_valid)
        getProbability(buf, V, alpha_eval, beta_eval);

    size_t n_iters = (size_t)B * G * Cm * Cm;
    // #ifdef _OPENMP
    // #pragma omp parallel for collapse(4) if (n_iters > 500) schedule(static)
    // #endif
    for (int b = 0; b < B; b++)
    {
        for (int g = 0; g < G; g++)
        {
            double w = MATRIX_AT_PTR(W, b, g);

            for (int ci = 0; ci < Cm; ci++)
            {
                double p_ci = MATRIX_AT(buf->prob[b], g, ci);

                for (int cj = 0; cj < Cm; cj++)
                {
                    double p_cj = MATRIX_AT(buf->prob[b], g, cj);
                    // negative of second‐derivative of log‑prob
                    double base = p_ci * p_cj + (ci == cj ? -p_ci : 0.0);
                    double factor = -w * base;

                    // alpha–alpha block
                    for (int ai = 0; ai < A; ai++)
                    {
                        double v_ai = MATRIX_AT_PTR(V, b, ai);
                        int row_alpha = ai * Cm + ci;
                        for (int aj = 0; aj < A; aj++)
                        {
                            double v_aj = MATRIX_AT_PTR(V, b, aj);
                            int col_alpha = aj * Cm + cj;
                            MATRIX_AT(buf->H, row_alpha, col_alpha) += v_ai * v_aj * factor;
                        }
                    }

                    // alpha–beta and beta–alpha blocks
                    for (int ai = 0; ai < A; ai++)
                    {
                        double v_ai = MATRIX_AT_PTR(V, b, ai);
                        int row_alpha = ai * Cm + ci;
                        int col_beta = d_alpha + g * Cm + cj;
                        double upd = v_ai * factor;
                        MATRIX_AT(buf->H, row_alpha, col_beta) += upd;
                        MATRIX_AT(buf->H, col_beta, row_alpha) += upd;
                    }

                    // beta–beta block
                    {
                        int row_beta = d_alpha + g * Cm + ci;
                        int col_beta = d_alpha + g * Cm + cj;
                        MATRIX_AT(buf->H, row_beta, col_beta) += factor;
                    }
                }
            }
        }
    }
}

// ----- HELPER FUNCTION ----- //
// Packs grad_alpha (C–1 x A, column‐major) followed by grad_beta (G x C–1, row‐major)
// into the flat vector g[0..D-1] to match the Hessian indexing.
static void pack_gradients(EMBuffers *buf)
{
    int Cminus1 = buf->grad_alpha.rows;
    int A = buf->grad_alpha.cols;
    int G = buf->grad_beta.rows;
    int idx = 0;

    // \alpha block
    for (int a = 0; a < A; a++)
    { // --- For each attribute
        for (int c = 0; c < Cminus1; c++)
        { // --- For each candidate
            buf->gvec[idx++] = MATRIX_AT(buf->grad_alpha, c, a);
        }
    }

    // \beta block (g-major / row-major)
    for (int gi = 0; gi < G; gi++)
    { // --- For each group
        for (int c = 0; c < Cminus1; c++)
        { // --- For each candidate
            buf->gvec[idx++] = MATRIX_AT(buf->grad_beta, gi, c);
        }
    }
}

// Unpacks a flat D‐vector v[] back into two matrices, in the same order.
static void unpack_step(EMBuffers *buf)
{
    int Cminus1 = buf->grad_alpha.rows;
    int A = buf->grad_alpha.cols;
    int G = buf->grad_beta.rows;
    int idx = 0;

    // \alpha block
    for (int a = 0; a < A; ++a)
    { // --- For each attribute
        for (int c = 0; c < Cminus1; ++c)
        { // --- For each candidate
            MATRIX_AT(buf->grad_alpha, c, a) = buf->vvec[idx++];
        }
    }

    // \beta block (g-major / row-major)
    for (int gi = 0; gi < G; ++gi)
    { // --- For each group
        for (int c = 0; c < Cminus1; ++c)
        { // --- For each candidate
            MATRIX_AT(buf->grad_beta, gi, c) = buf->vvec[idx++];
        }
    }
}

int Newton_damped(Matrix *W, // B \times G weights
                  Matrix *V, // B \times A covariates
                  EMBuffers *buf, double tol, int max_iter, double alpha_bs, double beta_bs)
{
    int B = V->rows;
    int A = V->cols;
    int Cminus1 = buf->alpha.rows;
    int C = Cminus1 + 1;
    int G = buf->beta.rows;
    int D = Cminus1 * A + G * Cminus1;

    // ---- Clone initial parameters
    Matrix *alpha = copMatrixPtr(&buf->alpha);
    Matrix *beta = copMatrixPtr(&buf->beta);

    // ---- Allocate temporaries
    // double *gvec = (double *)Calloc(D, double);
    // double *vvec = (double *)Calloc(D, double);
    // Matrix dalpha = createMatrix(Cminus1, A);
    // Matrix dbeta = createMatrix(G, Cminus1);
    // Matrix H = createMatrix(D, D);

    int iter;
    for (iter = 0; iter < max_iter; iter++)
    {
        // ---- Evaluate loss, gradient, Hessian at the current points
        // Loss
        getProbability(buf, V, alpha, beta);
        double f0 = objective_function(W, V, buf, alpha, beta, true);

        // Gradients
        compute_gradients(W, V, buf, alpha, beta, true);
        pack_gradients(buf);

        // Hessian (prezero H)
        compute_hessian(W, V, buf, alpha, beta, true);

        // Hessian damping: H <- (1-eta) H + eta * max_diag * I
        const double eta = tol;
        double max_diag = MATRIX_AT(buf->H, 0, 0);
        for (int i = 1; i < D; ++i)
        {
            max_diag = fmax(max_diag, MATRIX_AT(buf->H, i, i));
        }
        for (int i = 0; i < D; ++i)
        {
            for (int j = 0; j < D; ++j)
            {
                double hij = MATRIX_AT(buf->H, i, j);
                if (i == j)
                {
                    MATRIX_AT(buf->H, i, j) = (1.0 - eta) * hij + eta * max_diag;
                }
                else
                {
                    MATRIX_AT(buf->H, i, j) = (1.0 - eta) * hij;
                }
            }
        }

        // Solve H v = -g, for approximating it with Taylor expansion
        solve_linear_system(D, buf->H.data, buf->gvec, buf->vvec);
        for (int i = 0; i < D; i++)
        {
            buf->vvec[i] = -buf->vvec[i];
        }
        unpack_step(buf);

        // Convergence check
        double g_inf = 0;
        for (int i = 0; i < D; i++)
        {
            g_inf = fmax(g_inf, fabs(buf->gvec[i]));
        }
        if (g_inf < tol)
            break;

        // Armijo backtracking line search
        Matrix *alpha_t = copMatrixPtr(alpha);
        Matrix *beta_t = copMatrixPtr(beta);
        size_t alpha_elems = alpha->rows * alpha->cols;
        size_t beta_elems = beta->rows * beta->cols;
        BLAS_INT inc = 1;
        BLAS_INT alpha_n = (BLAS_INT)alpha_elems;
        BLAS_INT beta_n = (BLAS_INT)beta_elems;
        double t = 1.0; // We start with t = 1
        const double t_min = 1e-10;
        // compute grad(loss) * v (gvec stores -grad(loss))
        double gv = 0;
        for (int i = 0; i < D; i++)
            gv += -buf->gvec[i] * buf->vvec[i];

        while (1)
        {
            // Trial parameters
            F77_CALL(dcopy)(&alpha_n, alpha->data, &inc, alpha_t->data, &inc);
            F77_CALL(daxpy)(&alpha_n, &t, buf->grad_alpha.data, &inc, alpha_t->data, &inc);
            F77_CALL(dcopy)(&beta_n, beta->data, &inc, beta_t->data, &inc);
            F77_CALL(daxpy)(&beta_n, &t, buf->grad_beta.data, &inc, beta_t->data, &inc);

            double f_trial = objective_function(W, V, buf, alpha_t, beta_t, false);
            if (f_trial <= f0 + alpha_bs * t * gv)
            {
                break;
            }
            t *= beta_bs;
            if (t < t_min)
                break;
        }
        if (t < t_min)
            t = t_min;
        freeMatrix(alpha_t);
        freeMatrix(beta_t);

        // Update parameters. i.e, alpha and beta
        for (int i = 0; i < Cminus1; i++)
            for (int j = 0; j < A; j++)
                MATRIX_AT_PTR(alpha, i, j) += t * MATRIX_AT(buf->grad_alpha, i, j);
        for (int i = 0; i < G; i++)
            for (int j = 0; j < Cminus1; j++)
                MATRIX_AT_PTR(beta, i, j) += t * MATRIX_AT(buf->grad_beta, i, j);

    } // --- Newton iteration finishes

    // Copy results out
    size_t alpha_elems = alpha->rows * alpha->cols;
    size_t alpha_bytes = alpha_elems * sizeof(double);
    memcpy(buf->alpha.data, alpha->data, alpha_bytes);

    size_t beta_elems = beta->rows * beta->cols;
    size_t beta_bytes = beta_elems * sizeof(double);
    memcpy(buf->beta.data, beta->data, beta_bytes);

    // Cleanup
    freeMatrix(alpha);
    freeMatrix(beta);

    return iter + 1;
}

static double compute_ll_multinomial_log(const Matrix *X, // BxC
                                         const Matrix *W, // BxG
                                         Matrix *V,       // BxA
                                         EMBuffers *buf)
{
    int B = X->rows;
    int C = X->cols;
    int A = V->cols;
    int G = W->cols;

    double total_ll = 0.0;
    const double log_eps = log(1e-12);

    getProbability(buf, V, &buf->alpha, &buf->beta);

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

        // data term \sum x_bc \cdot log(p_bc), computed in log-space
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

static double compute_ll_parametric(const char *q_method, Matrix *X, Matrix *W, Matrix *V, EMBuffers *buf,
                                    EMContext *exact_ctx, QMethodInput *q_params)
{
    if (q_method != NULL && strcmp(q_method, "mult") != 0)
    {
        double ll = 0.0;
        E_step(X, W, V, buf, q_method, q_params, exact_ctx, &ll);
        return ll;
    }
    return compute_ll_multinomial_log(X, W, V, buf);
}

void M_step(Matrix *X, Matrix *W, Matrix *V, EMBuffers *buf, const double tol, const int maxnewton, const bool verbose)
{
    int newton_iterations = Newton_damped(W, V, buf, tol, maxnewton, 0.5, 0.5);

    // if (verbose)
    // {
    //     Rprintf("The newton algorithm was made in %d iterations\n", newton_iterations - 1);
    // }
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

Matrix *EM_Algorithm(Matrix *X, Matrix *W, Matrix *V, Matrix *beta, Matrix *alpha, const int maxiter,
                     const double maxtime, const double ll_threshold, const double param_threshold,
                     const char *parametric_convergence, const int maxnewton, const bool verbose,
                     double *out_elapsed, int *total_iterations, double *logLikelihood, Matrix **out_q,
                     Matrix **out_expected, const char *adjust_prob_cond_method, bool adjust_prob_cond_every,
                     const char *q_method, QMethodInput *q_params)
{
    int B = V->rows;
    int A = V->cols;
    int Cm = alpha->rows;
    int G = beta->rows;

    // Initialize buffers
    EMBuffers buf;
    init_EMBuffers(&buf, B, G, Cm, A);
    buf.alpha = copMatrix(alpha);
    buf.beta = copMatrix(beta);
    Matrix X_exact = (Matrix){0};
    EMContext *exact_ctx = NULL;
    if (q_method != NULL && strcmp(q_method, "exact") == 0)
        exact_ctx = create_parametric_exact_context(X, W, &X_exact);

    const bool use_adjustment = adjust_prob_cond_method != NULL && strcmp(adjust_prob_cond_method, "") != 0;
    const bool use_project_lp = use_adjustment && strcmp(adjust_prob_cond_method, "project_lp") == 0;
    double *scale_factors = NULL;
    Matrix norm = (Matrix){0};
    if (use_project_lp)
    {
        scale_factors = (double *)Calloc(B, double);
        for (int b = 0; b < B; b++)
            scale_factors[b] = 1.0;
        if (hasMismatch(X, W))
            precomputeScaleFactors(scale_factors, X, W);
        norm = precomputeNorm(scale_factors, W);
    }

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC_RAW, &t0); // Start timer
    double current_ll = -DBL_MAX;            // log-likelihood
    double new_ll = -DBL_MAX;                // log-likelihood
    double tol = 1.0;
    const bool use_probability_convergence = strcmp(parametric_convergence, "log_likelihood") != 0;
    Matrix *old_prob = use_probability_convergence ? alloc_matrix_array(B, G, buf.C) : NULL;
    for (int iter = 0; iter < maxiter; iter++)
    {
        *total_iterations += 1;
        tol = 1.0 / (iter + 1);
        E_step(X, W, V, &buf, q_method, q_params, exact_ctx, NULL);
        if (use_probability_convergence)
            copy_matrix_array(old_prob, buf.prob, B);
        if (adjust_prob_cond_every)
            adjust_q(X, W, &buf, adjust_prob_cond_method, &norm, scale_factors);
        M_step(X, W, V, &buf, tol, maxnewton, verbose);
        new_ll = compute_ll_parametric(q_method, X, W, V, &buf, exact_ctx, q_params);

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
            if (verbose)
            {
                Rprintf("Converged after %d iterations.\n", iter + 1);
            }
            break;
        }
        current_ll = new_ll;
    }
    // Closing of the algorithm.
    // Final E-step, one adjustment of q, and the M-step.
    E_step(X, W, V, &buf, q_method, q_params, exact_ctx, NULL);
    if (use_adjustment)
    {
        adjust_q(X, W, &buf, adjust_prob_cond_method, &norm, scale_factors);
        M_step(X, W, V, &buf, tol, maxnewton, verbose);
    }
    // Newton may leave the probabilities of a trial step in the buffer
    getProbability(&buf, V, &buf.alpha, &buf.beta);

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
    // which overwrites it. Without an adjustment, the last iteration already evaluated these parameters.
    if (use_adjustment)
        new_ll = compute_ll_parametric(q_method, X, W, V, &buf, exact_ctx, q_params);

    clock_gettime(CLOCK_MONOTONIC_RAW, &t1);

    // Compute elapsed seconds
    double sec = (double)(t1.tv_sec - t0.tv_sec);
    double nsec = (double)(t1.tv_nsec - t0.tv_nsec) * 1e-9;
    *out_elapsed = sec + nsec;
    *logLikelihood = new_ll;

    size_t na = buf.alpha.rows * buf.alpha.cols;
    memcpy(alpha->data, buf.alpha.data, na * sizeof(double));
    size_t nb = buf.beta.rows * buf.beta.cols;
    memcpy(beta->data, buf.beta.data, nb * sizeof(double));
    Matrix *finalProb = buf.prob;
    // detach buf.prob so we don't free it:
    buf.prob = NULL;
    free_EMBuffers(&buf);
    free_matrix_array(old_prob, B);
    if (scale_factors != NULL)
        Free(scale_factors);
    if (norm.data != NULL)
        freeMatrix(&norm);
    if (exact_ctx != NULL)
        cleanup(exact_ctx);
    if (X_exact.data != NULL)
        freeMatrix(&X_exact);

    // Matrix *finalProbability = getProbability(V, beta, alpha);
    return finalProb; // Return the final probabilities
}

Matrix *EM_Algorithm_Symmetric(Matrix *X, Matrix *W, Matrix *V, Matrix *beta, Matrix *alpha, const int maxiter,
                               const double maxtime, const double ll_threshold, const double param_threshold,
                               const char *parametric_convergence, const int maxnewton, const bool verbose,
                               double *out_elapsed, int *total_iterations, double *logLikelihood, Matrix **out_q,
                               Matrix **out_expected, const char *adjust_prob_cond_method, bool adjust_prob_cond_every,
                               const char *q_method, QMethodInput *q_params)
{
    int B = V->rows;
    int A = V->cols;
    int C = X->cols;
    int G = W->cols;
    int Cm = C - 1;
    int Gm = G - 1;

    if (C < 2 || G < 2)
        error("Parametric symmetric EM requires at least two candidates and two groups.");

    EMBuffers forward;
    EMBuffers reverse;
    init_EMBuffers(&forward, B, G, Cm, A);
    init_EMBuffers(&reverse, B, C, Gm, A);
    forward.alpha = copMatrix(alpha);
    forward.beta = copMatrix(beta);
    reverse.alpha = createMatrix(Gm, A);
    reverse.beta = createMatrix(C, Gm);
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

    for (int iter = 0; iter < maxiter; ++iter)
    {
        *total_iterations += 1;
        tol = 1.0 / (iter + 1);

        E_step(X, W, V, &forward, q_method, q_params, exact_forward, NULL);
        E_step(W, X, V, &reverse, q_method, q_params, exact_reverse, NULL);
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

        M_step(X, W, V, &forward, tol, maxnewton, verbose);
        M_step(W, X, V, &reverse, tol, maxnewton, verbose);

        new_ll_forward = compute_ll_parametric(q_method, X, W, V, &forward, exact_forward, q_params);
        new_ll_reverse = compute_ll_parametric(q_method, W, X, V, &reverse, exact_reverse, q_params);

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
            if (verbose)
                Rprintf("Parametric symmetric EM converged after %d iterations.\n", iter + 1);
            break;
        }

        old_ll_forward = new_ll_forward;
        old_ll_reverse = new_ll_reverse;
    }

    // Same closing as EM_Algorithm(), with one E-step per direction and one joint adjustment
    E_step(X, W, V, &forward, q_method, q_params, exact_forward, NULL);
    E_step(W, X, V, &reverse, q_method, q_params, exact_reverse, NULL);
    if (use_kl || use_project_lp)
        apply_joint_kl_or_lp(X, W, &forward, &reverse);
    average_expected_outcomes_update_q(X, W, &forward, &reverse);
    if (use_lp)
        apply_joint_or_separate_lp(X, W, &forward, &reverse);

    M_step(X, W, V, &forward, tol, maxnewton, verbose);
    M_step(W, X, V, &reverse, tol, maxnewton, verbose);
    getProbability(&forward, V, &forward.alpha, &forward.beta);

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
    new_ll_forward = compute_ll_parametric(q_method, X, W, V, &forward, exact_forward, q_params);
    new_ll_reverse = compute_ll_parametric(q_method, W, X, V, &reverse, exact_reverse, q_params);

    clock_gettime(CLOCK_MONOTONIC_RAW, &t1);

    double sec = (double)(t1.tv_sec - t0.tv_sec);
    double nsec = (double)(t1.tv_nsec - t0.tv_nsec) * 1e-9;
    *out_elapsed = sec + nsec;
    *logLikelihood = 0.5 * (new_ll_forward + new_ll_reverse);

    size_t na = forward.alpha.rows * forward.alpha.cols;
    memcpy(alpha->data, forward.alpha.data, na * sizeof(double));
    size_t nb = forward.beta.rows * forward.beta.cols;
    memcpy(beta->data, forward.beta.data, nb * sizeof(double));

    Matrix *finalProb = forward.prob;
    forward.prob = NULL;

    freeMatrix(&forward.alpha);
    freeMatrix(&forward.beta);
    freeMatrix(&reverse.alpha);
    freeMatrix(&reverse.beta);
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
