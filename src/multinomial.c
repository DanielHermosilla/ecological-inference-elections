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

#include "multinomial.h"
#include "globals.h"
#include <R.h>
#include <R_ext/Memory.h>
#include <R_ext/RS.h> /* for R_Calloc/R_Free */
#include <Rinternals.h>
#include <Rmath.h>
#include <math.h>
#include <stdint.h>

#ifndef Calloc
#define Calloc(n, type) ((type *)R_chk_calloc((size_t)(n), sizeof(type)))
#endif

#ifndef Free
#define Free(p) R_chk_free((void *)(p))
#endif

double *logGammaArr2 = NULL;

/**
 * @brief Computes the conditional probability of a single ballot box with the Multinomial approach.
 *
 * It is the E-step of `mult` for the models with and without covariates. The factor I_b - 1 of the denominator of `r`
 * cancels in the ratio, so it is not computed.
 *
 * @param[in] *w Voters of each group in the ballot box, separated by `w_stride` positions.
 * @param[in] *x Votes of each candidate in the ballot box, separated by `x_stride` positions.
 * @param[in] *p Probabilities of the ballot box, (g x c) stored by columns.
 * @param[in] G Number of groups.
 * @param[in] C Number of candidates.
 * @param[out] *wp Array of length c with sum_g w_bg p_gc.
 * @param[out] *q Conditional probabilities, (g x c) stored by columns. They are zero when they are not defined, e.g.,
 * in a ballot box without votes.
 */
void computeQMultinomialBallot(const double *w, int w_stride, const double *x, int x_stride, const double *p, int G,
                               int C, double *wp, double *q)
{
    for (int c = 0; c < C; c++)
    {
        double sum = 0.0;
        for (int g = 0; g < G; g++)
            sum += w[g * w_stride] * p[c * G + g];
        wp[c] = sum;
    }

    for (int g = 0; g < G; g++)
    { // --- For each group given a ballot box
        double total = 0.0;
        for (int c = 0; c < C; c++)
        { // ---- Compute x*p*r^{-1} ---- //
            const double p_gc = p[c * G + g];
            const double r = wp[c] - p_gc;
            const double value = r != 0 ? p_gc * x[c * x_stride] / r : 0;
            q[c * G + g] = value;
            total += value;
        }
        for (int c = 0; c < C; c++)
        { // ---- Normalize over the candidates ---- //
            const double result = q[c * G + g] / total;
            q[c * G + g] = isfinite(result) ? result : 0;
        }
    }
}

/*
 * Computes the WHOLE log-likelihood using the Multinomial method.
 *
 * @note: The *ll of the original algorithm will take care of the \Delta log-likelihood, not needing
 * to compute the lgamma function
 *
 * This would be called outside the computing function, so it is not designed to "save" some calculations.
 */
void precomputeLogGammas(EMContext *ctx)
{
    // We must get the biggest W_{bg}
    int biggestB = 0;
    for (uint32_t b = 0; b < TOTAL_BALLOTS; b++)
    {
        if (ctx->ballots_votes[b] > biggestB)
            biggestB = ctx->ballots_votes[b];
    }
    ctx->logGamma = (double *)Calloc(biggestB + 1, double); // R_alloc frees memory automatically
    for (int i = 0; i <= biggestB; i++)
    {
        ctx->logGamma[i] = lgamma1p(i);
    }
}
/**
 * @brief Computes an approximate of the conditional probability by using a Multinomial approach.
 *
 * Given the observables parameters and the probability matrix, it computes an approximation of `q` with the Multinomial
 * approach.
 *
 * @param[in] *probabilities Matrix of dimension (gxc) with the probabilities of each group and candidate.
 * @param[in] params The optional parameters to the function. For this specific method, there's no supported optional
 * parameters yet.
 *
 * @return A (bxgxc) continuos array with the values of each probability. Understand it as a tensor with matrices, but
 * it's fundamental to be a continuos array in memory for simplificating the posteriors calculations.
 *
 */
void computeQMultinomial(EMContext *ctx, QMethodInput params, double *ll)
{
    *ll = 0;
    const int B = (int)TOTAL_BALLOTS;
    const int G = (int)TOTAL_GROUPS;
    const int C = (int)TOTAL_CANDIDATES;
    double *x = (double *)Calloc(C, double);
    double *wp = (double *)Calloc(C, double);

    for (int b = 0; b < B; b++)
    { // --- For each ballot box
        for (int c = 0; c < C; c++)
            x[c] = MATRIX_AT(ctx->intX, c, b);

        computeQMultinomialBallot(&MATRIX_AT(ctx->W, b, 0), B, x, 1, ctx->probabilities.data, G, C, wp,
                                  &Q_3D(ctx->q, b, 0, 0, G, C));

        if (!params.computeLL)
            continue;

        // ---- Add the log-likelihood ---- //
        double total = 0.0;
        for (int c = 0; c < C; c++)
            total += wp[c];
        for (int c = 0; c < C; c++)
        {
            const int x_bc = MATRIX_AT(ctx->intX, c, b);
            if (x_bc > 0 && (wp[c] == 0 || total == 0))
                *ll = -INFINITY;
            else if (wp[c] != 0 && total != 0)
                *ll += x_bc * log(wp[c] / total) - ctx->logGamma[x_bc];
        }
        *ll += ctx->logGamma[ctx->ballots_votes[b]];
    }
    Free(x);
    Free(wp);
}

double computeLogLikMultinomial(EMContext *ctx, QMethodInput params)
{
    double ll = 0.0;
    params.computeLL = true;
    computeQMultinomial(ctx, params, &ll);
    return ll;
}
