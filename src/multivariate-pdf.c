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

#include "multivariate-pdf.h"
#include <R.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <R_ext/Memory.h>
#include <R_ext/RS.h> /* for R_Calloc/R_Free, F77_CALL */
#include <Rinternals.h>
#include <Rmath.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <unistd.h>

#ifndef Calloc
#define Calloc(n, type) ((type *)R_chk_calloc((size_t)(n), sizeof(type)))
#endif

#ifndef Free
#define Free(p) R_chk_free((void *)(p))
#endif

typedef struct
{
    Matrix muR;      // G x (C-1)
    Matrix **sigma;  // array G de matrices (C-1 x C-1)
    double *feature; // size C
    double *muG;     // size C-1
    double *QC;      // size C
    double *maha;    // size G*C
    // scratch:
    double *diff;      // size C-1
    double *y;         // size C-1
    double *z;         // size C-1
    double *ec;        // size C-1
    double *ll_sd;     // size C-1, scales for the unconditional likelihood
    double *diag_Sinv; // size G*(C-1)
} Arena;

static Arena Arena_init(int G, int C)
{
    Arena A = (Arena){0};
    A.muR = createMatrix(G, C - 1);
    A.sigma = (Matrix **)Calloc(G, Matrix *);
    for (int g = 0; g < G; ++g)
    {
        A.sigma[g] = (Matrix *)Calloc(1, Matrix);
        *(A.sigma[g]) = createMatrix(C - 1, C - 1);
    }
    A.feature = (double *)Calloc(C, double);
    A.muG = (double *)Calloc(C - 1, double);
    A.QC = (double *)Calloc(C, double);
    A.maha = (double *)Calloc((size_t)G * (size_t)C, double);

    A.diff = (double *)Calloc(C - 1, double);
    A.y = (double *)Calloc(C - 1, double);
    A.z = (double *)Calloc(C - 1, double);
    A.ec = (double *)Calloc(C - 1, double);
    A.ll_sd = (double *)Calloc(C - 1, double);
    A.diag_Sinv = (double *)Calloc((size_t)G * (size_t)(C - 1), double); // opcional
    return A;
}
// Frees an Arena
static void Arena_free(Arena *A, int G)
{
    if (!A)
        return;
    for (int g = 0; g < G; ++g)
    {
        if (A->sigma && A->sigma[g])
        {
            freeMatrix(A->sigma[g]);
            Free(A->sigma[g]);
        }
    }
    if (A->sigma)
        Free(A->sigma);
    freeMatrix(&A->muR);
    if (A->feature)
        Free(A->feature);
    if (A->muG)
        Free(A->muG);
    if (A->QC)
        Free(A->QC);
    if (A->maha)
        Free(A->maha);
    if (A->diff)
        Free(A->diff);
    if (A->y)
        Free(A->y);
    if (A->z)
        Free(A->z);
    if (A->ec)
        Free(A->ec);
    if (A->ll_sd)
        Free(A->ll_sd);
    if (A->diag_Sinv)
        Free(A->diag_Sinv);
    memset(A, 0, sizeof(*A));
}

static inline void getColumn_into(const Matrix *M, int col, double *out)
{
    for (int r = 0; r < M->rows; r++)
        out[r] = MATRIX_AT_PTR(M, r, col);
}

static inline void getRow_into(const Matrix *M, int row, double *out)
{
    for (int c = 0; c < M->cols; c++)
        out[c] = MATRIX_AT_PTR(M, row, c);
}

static double logMultivariateNormalDensity(const Matrix *sigma, const double *diff, Arena *A, int n)
{
    Matrix factor = copMatrix(sigma);
    char lower = 'L';
    int info = 0;
    F77_CALL(dpotrf)(&lower, &n, factor.data, &n, &info FCONE);

    if (info < 0)
    {
        freeMatrix(&factor);
        error("Multivariate PDF: invalid argument %d in the Cholesky factorization.", -info);
    }
    if (info == 0)
    {
        double log_determinant = 0.0;
        for (int i = 0; i < n; ++i)
            log_determinant += 2.0 * log(MATRIX_AT(factor, i, i));
        double mahalanobis = getMahanalobisDist2(&factor, diff, A->y, A->z, A->ec, NULL, n,
                                                 /*need_z*/ false, /*need_diag*/ false);
        freeMatrix(&factor);
        return -0.5 * ((double)n * log(2.0 * M_PI) + log_determinant + mahalanobis);
    }
    freeMatrix(&factor);

    // Degenerate Gaussian: evaluate the density on the covariance support.
    Matrix eigenvectors = copMatrix(sigma);
    double *eigenvalues = (double *)Calloc(n, double);
    char vectors = 'V';
    char upper = 'U';
    int lwork = -1;
    double query = 0.0;
    F77_CALL(dsyev)(&vectors, &upper, &n, eigenvectors.data, &n, eigenvalues, &query, &lwork, &info FCONE FCONE);
    if (info != 0)
    {
        freeMatrix(&eigenvectors);
        Free(eigenvalues);
        return R_NegInf;
    }

    lwork = (int)query;
    if (lwork < 1)
        lwork = 1;
    double *work = (double *)Calloc(lwork, double);
    F77_CALL(dsyev)
    (&vectors, &upper, &n, eigenvectors.data, &n, eigenvalues, work, &lwork, &info FCONE FCONE);
    Free(work);
    if (info != 0)
    {
        freeMatrix(&eigenvectors);
        Free(eigenvalues);
        return R_NegInf;
    }

    double max_eigenvalue = 0.0;
    double diff_norm = 0.0;
    for (int i = 0; i < n; ++i)
    {
        max_eigenvalue = fmax(max_eigenvalue, fabs(eigenvalues[i]));
        diff_norm += diff[i] * diff[i];
    }
    const double eigen_tolerance = fmax(1.0, max_eigenvalue) * DBL_EPSILON * 100.0 * (double)n;
    const double support_tolerance = 1e-8 * (1.0 + sqrt(diff_norm));
    double residual = 0.0;
    double log_pseudodeterminant = 0.0;
    double mahalanobis = 0.0;
    int rank = 0;

    for (int k = 0; k < n; ++k)
    {
        double projection = 0.0;
        for (int i = 0; i < n; ++i)
            projection += MATRIX_AT(eigenvectors, i, k) * diff[i];

        if (eigenvalues[k] > eigen_tolerance)
        {
            ++rank;
            log_pseudodeterminant += log(eigenvalues[k]);
            mahalanobis += projection * projection / eigenvalues[k];
        }
        else if (eigenvalues[k] < -eigen_tolerance)
        {
            residual = INFINITY;
            break;
        }
        else
        {
            residual += projection * projection;
        }
    }

    freeMatrix(&eigenvectors);
    Free(eigenvalues);

    if (!isfinite(residual) || sqrt(residual) > support_tolerance)
        return R_NegInf;
    if (rank == 0)
        return 0.0;
    return -0.5 * ((double)rank * log(2.0 * M_PI) + log_pseudodeterminant + mahalanobis);
}

/* The omitted category is arbitrary because the observed counts have a fixed total.
 * Omitting a category with substantial expected mass avoids the nearly singular
 * covariance obtained when the conventional last category has tiny probability.
 * Scaling each coordinate to unit variance also preserves small, positive
 * eigenvalues that would be lost beside large vote counts in an unscaled matrix.
 */
static double logMultivariateNormalDensityForBallot(const EMContext *ctx, int b, const Matrix *probabilities, Arena *A)
{
    const int C = (int)ctx->C;
    const int G = (int)ctx->G;
    const int n = C - 1;
    double total_x = 0.0;
    double total_w = 0.0;
    for (int c = 0; c < C; ++c)
        total_x += MATRIX_AT(ctx->X, c, b);
    for (int g = 0; g < G; ++g)
        total_w += MATRIX_AT(ctx->W, b, g);
    const double scale = total_w > 0.0 ? total_x / total_w : 1.0;

    int omitted = C - 1;
    double largest_mean = -INFINITY;
    for (int c = 0; c < C; ++c)
    {
        double mean = 0.0;
        for (int g = 0; g < G; ++g)
            mean += scale * MATRIX_AT(ctx->W, b, g) * MATRIX_AT_PTR(probabilities, g, c);
        if (mean > largest_mean)
        {
            largest_mean = mean;
            omitted = c;
        }
    }

    Matrix covariance = createMatrix(n, n);
    int categories[n];
    for (int i = 0, c = 0; c < C; ++c)
        if (c != omitted)
            categories[i++] = c;

    bool degenerate = false;
    for (int i = 0; i < n; ++i)
    {
        const int c = categories[i];
        double mean = 0.0;
        double variance = 0.0;
        for (int g = 0; g < G; ++g)
        {
            const double w = scale * MATRIX_AT(ctx->W, b, g);
            const double p = MATRIX_AT_PTR(probabilities, g, c);
            mean += w * p;
            variance += w * p * (1.0 - p);
        }
        A->diff[i] = MATRIX_AT(ctx->X, c, b) - mean;
        A->ll_sd[i] = variance > 0.0 ? sqrt(variance) : 0.0;
        MATRIX_AT(covariance, i, i) = variance;
        if (!(variance > 0.0) || !isfinite(variance))
            degenerate = true;

        for (int j = 0; j < i; ++j)
        {
            const int d = categories[j];
            double value = 0.0;
            for (int g = 0; g < G; ++g)
                value -= scale * MATRIX_AT(ctx->W, b, g) * MATRIX_AT_PTR(probabilities, g, c) *
                         MATRIX_AT_PTR(probabilities, g, d);
            MATRIX_AT(covariance, i, j) = value;
            MATRIX_AT(covariance, j, i) = value;
        }
    }

    if (!degenerate)
    {
        Matrix correlation = createMatrix(n, n);
        for (int i = 0; i < n; ++i)
        {
            MATRIX_AT(correlation, i, i) = 1.0;
            for (int j = 0; j < i; ++j)
            {
                const double value = MATRIX_AT(covariance, i, j) / (A->ll_sd[i] * A->ll_sd[j]);
                MATRIX_AT(correlation, i, j) = value;
                MATRIX_AT(correlation, j, i) = value;
            }
        }

        char lower = 'L';
        int info = 0;
        F77_CALL(dpotrf)(&lower, &n, correlation.data, &n, &info FCONE);
        if (info < 0)
        {
            freeMatrix(&correlation);
            freeMatrix(&covariance);
            error("Multivariate PDF: invalid argument %d in the scaled Cholesky factorization.", -info);
        }
        if (info == 0)
        {
            double log_determinant = 0.0;
            for (int i = 0; i < n; ++i)
            {
                log_determinant += 2.0 * log(A->ll_sd[i]) + 2.0 * log(MATRIX_AT(correlation, i, i));
                A->diff[i] /= A->ll_sd[i];
            }
            const double mahalanobis = getMahanalobisDist2(&correlation, A->diff, A->y, A->z, A->ec, NULL, n,
                                                            /*need_z*/ false, /*need_diag*/ false);
            freeMatrix(&correlation);
            freeMatrix(&covariance);
            return -0.5 * ((double)n * log(2.0 * M_PI) + log_determinant + mahalanobis);
        }
        freeMatrix(&correlation);
    }

    const double result = logMultivariateNormalDensity(&covariance, A->diff, A, n);
    freeMatrix(&covariance);
    return result;
}

/**
 * @brief Computes the `q` values for a given ballot box.
 *
 * Given a ballot box index, probabilities and the reduced version (with C-1 candidates) of the probabilities matrix, it
 * calculates the `q` values in a flattened way
 *
 * @param[in] b The index of the ballot box
 * @param[in] *probabilities A pointer towards the probabilities matrix
 * @param[in] *probabilitiesReduced A pointer towards the reduced probabilities matrix
 * @param[in,out] *ll Log-likelihood accumulator (only used if params.computeLL = true)
 * @param[in] params Method input configuration
 * @param[in,out] *A Arena scratch space
 *
 * @return Writes into ctx->q a (B x G x C) tensor of q values
 */
void computeQforABallot(EMContext *ctx, int b, const Matrix *probabilities, const Matrix *probabilitiesReduced,
                        double *ll, QMethodInput params, Arena *A)
{
    const int G = (int)ctx->G;
    const int C = (int)ctx->C;
    const int n = C - 1;
    Matrix *X = &ctx->X;

    // ---- Fill muR and sigma for this ballot ---- //
    getAverageConditional(ctx, b, probabilitiesReduced, &A->muR, A->sigma);

    // ---- Feature vector (candidate results) ---- //
    getColumn_into(X, b, A->feature);

    // ---- Unconditional MVN log-likelihood ---- //
    if (params.computeLL)
        *ll += logMultivariateNormalDensityForBallot(ctx, b, probabilities, A);

    // ---- Sigma preparation depending on C ---- //
    if (C == 2)
    {
        // Inverse Sigma directly for Mahalanobis original implementation
        for (int g = 0; g < G; ++g)
        {
            inverseSymmetricPositiveMatrix(A->sigma[g]); // now A->sigma[g] = Sigma^{-1}
        }
    }
    else
    {
        // Cholesky factorization for Mahalanobis stable computation
        for (int g = 0; g < G; ++g)
        {
            choleskyMat(A->sigma[g]); // store L (lower) in A->sigma[g]
        }
    }

    // ---- Mahalanobis distance per group ---- //
    for (int g = 0; g < G; ++g)
    {
        getRow_into(&A->muR, g, A->muG); // \mu_g (size n)
        for (int i = 0; i < n; ++i)
            A->diff[i] = A->feature[i] - A->muG[i];

        double *dst = &A->maha[(size_t)g * (size_t)C];

        if (C == 2)
        {
            // Original implementation with inverse Sigma
            getMahanalobisDist(A->feature, A->muG, A->sigma[g], dst, n, /*reduced*/ false);
        }
        else
        {
            // Current implementation with Cholesky
            double *Sdiag_g = A->diag_Sinv ? &A->diag_Sinv[g * (size_t)n] : NULL;
            double baseline = getMahanalobisDist2(A->sigma[g], A->diff, A->y, A->z, A->ec, Sdiag_g, n, /*need_z*/ true,
                                                  /*need_diag*/ true);

            // Last candidate = baseline
            dst[n] = baseline;
            for (int c = 0; c < n; ++c)
            {
                double diagcc = Sdiag_g ? Sdiag_g[c] : 0.0;
                dst[c] = baseline - 2.0 * A->z[c] + diagcc;
            }
        }
    }

    // ---- Build q’s directly into ctx->q (always in log-space) ---- //
    for (int g = 0; g < G; ++g)
    {
        double *ma = &A->maha[(size_t)g * (size_t)C];

        double logw[C];
        double logw_max = -INFINITY;

        // --- Numerators in log-space ---
        for (int c = 0; c < C; ++c)
        {
            double prior = MATRIX_AT_PTR(probabilities, g, c);
            double logP = (prior > 0.0) ? log(prior) : -INFINITY;
            logw[c] = -0.5 * ma[c] + logP; // exp(-0.5*ma[c]) * prior
            if (isfinite(logw[c]) && logw[c] > logw_max)
                logw_max = logw[c];
        }

        // --- Softmax with shift ---
        // double den = 0.0;
        // for (int c = 0; c < C; ++c)
        // {
        //     double val = isfinite(logw[c]) ? exp(logw[c] - logw_max) : 0.0;
        //     A->QC[c] = val;
        //     den += val;
        // }
        //
        // // --- Log-likelihood contribution ---
        // if (g == 0 && params.computeLL && den > 0.0 && isfinite(logw_max))
        // {
        //     double logden = logw_max + log(den);
        //     *ll += logden * log(normalizeConstant);
        // }
        //
        // // --- Normalize and store q ---
        // for (int c = 0; c < C; ++c)
        // {
        //     double qgc = (den > 0.0) ? (A->QC[c] / den) : 0.0;
        //     Q_3D(ctx->q, b, g, c, G, C) = qgc;
        // }
        // --- Softmax with shift ---
        double den = 0.0;
        for (int c = 0; c < C; ++c)
        {
            double val = (isfinite(logw[c]) && isfinite(logw_max)) ? exp(logw[c] - logw_max) : 0.0;
            A->QC[c] = val;
            den += val;
        }

        // --- Fallback si den == 0: usar priors y renormalizar ---
        if (!(den > 0.0) || !isfinite(den))
        {
            double s = 0.0;
            for (int c = 0; c < C; ++c)
            {
                double prior = MATRIX_AT_PTR(probabilities, g, c);
                double val = (prior > 0.0 && isfinite(prior)) ? prior : 0.0;
                A->QC[c] = val;
                s += val;
            }

            if (s > 0.0)
            {
                for (int c = 0; c < C; ++c)
                    Q_3D(ctx->q, b, g, c, G, C) = A->QC[c] / s;
            }
            else
            {
                double uni = 1.0 / (double)C;
                for (int c = 0; c < C; ++c)
                    Q_3D(ctx->q, b, g, c, G, C) = uni;
            }

            continue;
        }

        // --- Normalize and store q (normal path) ---
        for (int c = 0; c < C; ++c)
        {
            Q_3D(ctx->q, b, g, c, G, C) = A->QC[c] / den;
        }
    }
}

/**
 * @brief Computes the `q` values for all the ballot boxes given a probability matrix. Uses the Multivariate PDF method.
 *
 * Given a probability matrix with, it returns a flattened array with estimations of the conditional probability. The
 * array can be accesed with the macro `Q_3D` (it's a flattened tensor).
 *
 * @param[in] *probabilities. A pointer towards the probabilities matrix.
 *
 * @return A pointer towards the flattened tensor.
 *
 */
static void computeQMultivariatePDFInternal(EMContext *ctx, Matrix *probabilities_by_ballot,
                                            QMethodInput params, double *ll)
{
    *ll = 0.0;

    // ---- Make only one big allocation ---- //
    Arena A = Arena_init((int)ctx->G, (int)ctx->C);

    if (probabilities_by_ballot == NULL)
    {
        Matrix *probabilities = &ctx->probabilities;
        Matrix probabilitiesReduced = removeLastColumn(probabilities);
        for (uint32_t b = 0; b < ctx->B; ++b)
            computeQforABallot(ctx, b, probabilities, &probabilitiesReduced, ll, params, &A);
        freeMatrix(&probabilitiesReduced);
    }
    else
    {
        for (uint32_t b = 0; b < ctx->B; ++b)
        {
            Matrix *probabilities = &probabilities_by_ballot[b];
            Matrix probabilitiesReduced = removeLastColumn(probabilities);
            computeQforABallot(ctx, b, probabilities, &probabilitiesReduced, ll, params, &A);
            freeMatrix(&probabilitiesReduced);
        }
    }

    // ---- Free the arena ---- //
    Arena_free(&A, (int)ctx->G);

    if (isnan(*ll))
        *ll = R_NegInf;
}

void computeQMultivariatePDF(EMContext *ctx, QMethodInput params, double *ll)
{
    computeQMultivariatePDFInternal(ctx, NULL, params, ll);
}

void computeQMultivariatePDFByBallot(EMContext *ctx, Matrix *probabilities_by_ballot, QMethodInput params,
                                     double *ll)
{
    computeQMultivariatePDFInternal(ctx, probabilities_by_ballot, params, ll);
}

double computeLogLikMultivariatePDF(EMContext *ctx, QMethodInput params)
{
    double ll = 0.0;
    params.computeLL = true;
    computeQMultivariatePDF(ctx, params, &ll);
    return ll;
}
