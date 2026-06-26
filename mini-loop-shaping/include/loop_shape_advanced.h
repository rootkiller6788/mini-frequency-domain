/**
 * loop_shape_advanced.h - Advanced Loop Shaping Topics
 *
 * Covers advanced loop shaping methods: Youla parameterization,
 * Loop Transfer Recovery (LTR), gap metric and nu-gap metric,
 * and H-infinity loop shaping theory.
 *
 * Youla Parameterization (L8):
 *   All stabilizing controllers for plant G = N/D (coprime):
 *     C = (X + D*Q) / (Y - N*Q),  Q stable, proper
 *   where X, Y solve Bezout: N*X + D*Y = 1.
 *
 * Loop Transfer Recovery (LTR, L8):
 *   LQG/LTR procedure (Doyle & Stein, 1981):
 *   Recover target loop shape L_target = C*G by tuning Kalman
 *   filter or LQR weights to asymptotically approach target.
 *
 * Gap Metric (L8):
 *   delta_g(G1,G2) = || Pi_{G1} - Pi_{G2} ||
 *   Measures distance between graph spaces. Small gap => similar
 *   closed-loop behavior. nu-gap metric refines for robustness.
 *
 * Reference:
 *   - Youla, Jabr, Bongiorno (1976), IEEE TAC 21(3):319-338
 *   - Doyle & Stein (1981), IEEE TAC 26(1):4-16
 *   - Vinnicombe (1993), "Uncertainty and Feedback"
 *   - McFarlane & Glover (1990), Springer
 *   - Zhou, Doyle, Glover (1996), Ch.17
 *
 * Course Mapping:
 *   - MIT 6.245: Youla, LTR, Hinf loop shaping
 *   - Stanford ENGR210B: Gap metric, nu-gap
 *   - Caltech CDS 212: Robust loop shaping
 *   - Cambridge 4F2: Advanced loop shaping
 *
 * Knowledge Levels: L5 (implementation), L8 (advanced topics)
 */
#ifndef LOOP_SHAPE_ADVANCED_H
#define LOOP_SHAPE_ADVANCED_H

#include "loop_transfer.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    TransferFunction *N;  /* Numerator of coprime factorization */
    TransferFunction *D;  /* Denominator */
    TransferFunction *X;  /* Bezout solution X */
    TransferFunction *Y;  /* Bezout solution Y */
} CoprimeFactors;

typedef struct {
    TransferFunction *Q;        /* Youla parameter (stable, proper) */
    TransferFunction *C_youla;  /* Resulting controller */
    int              is_stabilizing;
} YoulaParameterization;

typedef struct {
    double gap_metric;
    double nu_gap_metric;
    double stability_margin;
    int    is_within_margin;
} GapMetricResult;

int coprime_factorization(const TransferFunction *G,
                           CoprimeFactors *factors);
void coprime_factors_free(CoprimeFactors *f);

int youla_parameterize(const CoprimeFactors *cf,
                        const TransferFunction *Q,
                        YoulaParameterization *yp);
void youla_free(YoulaParameterization *yp);

int ltr_target_loop(const TransferFunction *G,
                     const TransferFunction *L_target,
                     TransferFunction **C_ltr,
                     double rho);
int ltr_recovery_check(const TransferFunction *G,
                        const TransferFunction *C_ltr,
                        const TransferFunction *L_target,
                        double *recovery_error);

int gap_metric_compute(const TransferFunction *G1,
                        const TransferFunction *G2,
                        size_t n_freqs,
                        GapMetricResult *result);

int hinf_loop_shape_cost(const TransferFunction *G,
                          const TransferFunction *W1,
                          const TransferFunction *W2,
                          double *gamma_opt);

#ifdef __cplusplus
}
#endif
#endif
