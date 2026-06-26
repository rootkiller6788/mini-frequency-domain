/**
 * loop_shaping.c — Loop Shaping for Robustness Implementation
 *
 * Implements frequency-domain loop shaping tools:
 * mixed-sensitivity weight design, evaluation, and the
 * Glover-McFarlane Loop Shaping Design Procedure (LSDP).
 *
 * Theorem Foundations (L4):
 *   - Mixed-sensitivity: || [W1 S; W2 KS; W3 T] ||_∞ < 1
 *     ensures S ≤ 1/W1, KS ≤ 1/W2, T ≤ 1/W3
 *   - LSDP (McFarlane & Glover, 1990):
 *     ε_max = (inf_{K} || [K; I] (I - GK)^{-1} M^{-1} ||_∞)^{-1}
 *   - Vinnicombe (1993): b_{opt}(G) = √(1 - || [G; I] ||_H^2)
 *     where ||·||_H is the Hankel norm
 *
 * Algorithmic Approach (L5):
 *   - Direct weight evaluation from parametric forms
 *   - Stacked frequency response assembly
 *   - H∞ norm approximation for mixed-sensitivity cost
 *   - LSDP stability margin estimation
 */

#include "loop_shaping.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* Weight design functions                                            */
/* ------------------------------------------------------------------ */

int create_performance_weight(double A, double Ms, double omega_B,
                               size_t n_freqs, const double *omegas,
                               FreqResponse **weight_out)
{
    if (omegas == NULL || weight_out == NULL || n_freqs == 0) return -1;
    if (Ms <= 1.0 || omega_B <= 0.0 || A <= 0.0) return -1;

    FreqResponse *W1 = freqresponse_alloc(n_freqs);
    if (W1 == NULL) return -1;

    /* W1(s) = (s/Ms + ω_B) / (s + ω_B · A)
     *
     * At DC:    |W1(0)|    = ω_B / (ω_B · A) = 1/A
     * At ω_B:   |W1(jω_B)| ≈ (ω_B/Ms + ω_B)/√(ω_B² + ω_B²A²) ≈ 1
     * At ω→∞:   |W1(∞)|   = (1/Ms) / 1 = 1/Ms
     *
     * W1(jω) = (jω/Ms + ω_B) / (jω + ω_B · A)
     */

    for (size_t i = 0; i < n_freqs; i++) {
        double w = omegas[i];
        double complex num = I * w / Ms + omega_B;
        double complex den = I * w + omega_B * A;
        W1->omega[i] = w;
        W1->response[i] = num / den;
    }

    *weight_out = W1;
    return 0;
}

int create_robustness_weight(double A, double Mt, double omega_BT,
                              size_t n_freqs, const double *omegas,
                              FreqResponse **weight_out)
{
    if (omegas == NULL || weight_out == NULL || n_freqs == 0) return -1;
    if (Mt <= 1.0 || omega_BT <= 0.0 || A <= 0.0) return -1;

    FreqResponse *W3 = freqresponse_alloc(n_freqs);
    if (W3 == NULL) return -1;

    /* W3(s) = (s + ω_BT/A) / (ε s + ω_BT) ≈ (s + ω_BT/A) / (ω_BT)
     * for small ε. More generally:
     * W3(s) = (s/A + ω_BT/A) / (s/Mt + ω_BT)
     *        = (s + ω_BT) / (A·s/Mt + A·ω_BT)
     *
     * Simpler standard form:
     * W3(s) = (s + ω_BT/A) / ((1/Mt)·s + ω_BT)
     *
     * At DC:  |W3(0)| = A (small — no robustness requirement at DC)
     * At ω_BT: |W3| crosses 1
     * At ω→∞:  |W3(∞)| = Mt (limits high-freq T to 1/Mt)
     */

    for (size_t i = 0; i < n_freqs; i++) {
        double w = omegas[i];
        double complex num = I * w + omega_BT / A;
        double complex den = I * w / Mt + omega_BT;
        W3->omega[i] = w;
        W3->response[i] = num / den;
    }

    *weight_out = W3;
    return 0;
}

int create_control_weight(double k_control, double omega_1, double omega_2,
                           size_t n_freqs, const double *omegas,
                           FreqResponse **weight_out)
{
    if (omegas == NULL || weight_out == NULL || n_freqs == 0) return -1;

    FreqResponse *W2 = freqresponse_alloc(n_freqs);
    if (W2 == NULL) return -1;

    /* W2(s) = k_control · (1 + s/ω_1) / (1 + s/ω_2)
     *        = k_control · (ω_1 + s) / (ω_1 · (ω_2 + s)/ω_2)
     *        = k_control · ω_2/ω_1 · (s + ω_1) / (s + ω_2)
     *
     * Typical: ω_1 < ω_2 (high-pass: penalize high-freq control)
     *          k_control sets the overall control penalty
     *
     * For constant weight: set ω_1 = ω_2 = 1 → W2 = k_control
     */

    double k = k_control;
    if (fabs(omega_1 - omega_2) > 1e-10) {
        k = k_control * omega_2 / omega_1;
    }

    for (size_t i = 0; i < n_freqs; i++) {
        double w = omegas[i];
        double complex num = I * w + omega_1;
        double complex den = I * w + omega_2;
        W2->omega[i] = w;
        W2->response[i] = k * num / den;
    }

    *weight_out = W2;
    return 0;
}

/* ------------------------------------------------------------------ */
/* Mixed-sensitivity weight management                                */
/* ------------------------------------------------------------------ */

MixedSensitivityWeights *mixed_sensitivity_weights_alloc(size_t n_freqs)
{
    if (n_freqs == 0) return NULL;

    MixedSensitivityWeights *w =
        (MixedSensitivityWeights *)malloc(sizeof(MixedSensitivityWeights));
    if (w == NULL) return NULL;

    memset(w, 0, sizeof(MixedSensitivityWeights));
    w->n_freqs = n_freqs;

    return w;
}

void mixed_sensitivity_weights_free(MixedSensitivityWeights *weights)
{
    if (weights == NULL) return;
    freqresponse_free(weights->W1);
    freqresponse_free(weights->W2);
    freqresponse_free(weights->W3);
    free(weights);
}

/* ------------------------------------------------------------------ */
/* L5: Mixed-Sensitivity Evaluation                                   */
/* ------------------------------------------------------------------ */

int evaluate_mixed_sensitivity(const FreqResponse *S,
                                const FreqResponse *KS,
                                const FreqResponse *T,
                                const MixedSensitivityWeights *weights,
                                MixedSensitivityResult *result)
{
    if (S == NULL || T == NULL || weights == NULL || result == NULL)
        return -1;

    memset(result, 0, sizeof(MixedSensitivityResult));

    double gamma_sq_max = 0.0;
    double omega_peak = S->omega[0];
    double max_W1S = 0.0, max_W2KS = 0.0, max_W3T = 0.0;

    size_t n = S->n;
    if (weights->W1 && weights->W1->n < n) n = weights->W1->n;
    if (weights->W3 && weights->W3->n < n) n = weights->W3->n;
    if (weights->W2 && weights->W2->n < n) n = weights->W2->n;

    for (size_t i = 0; i < n; i++) {
        double gamma_sq_i = 0.0;

        /* W1 · S term */
        if (weights->has_W1 && weights->W1 != NULL) {
            double w1_mag = cabs(weights->W1->response[i]);
            double s_mag = cabs(S->response[i]);
            double prod = w1_mag * s_mag;
            gamma_sq_i += prod * prod;
            if (prod > max_W1S) max_W1S = prod;
        }

        /* W2 · KS term */
        if (weights->has_W2 && weights->W2 != NULL && KS != NULL) {
            double w2_mag = cabs(weights->W2->response[i]);
            double ks_mag = cabs(KS->response[i]);
            double prod = w2_mag * ks_mag;
            gamma_sq_i += prod * prod;
            if (prod > max_W2KS) max_W2KS = prod;
        }

        /* W3 · T term */
        if (weights->has_W3 && weights->W3 != NULL) {
            double w3_mag = cabs(weights->W3->response[i]);
            double t_mag = cabs(T->response[i]);
            double prod = w3_mag * t_mag;
            gamma_sq_i += prod * prod;
            if (prod > max_W3T) max_W3T = prod;
        }

        if (gamma_sq_i > gamma_sq_max) {
            gamma_sq_max = gamma_sq_i;
            omega_peak = S->omega[i];
        }
    }

    result->gamma = sqrt(gamma_sq_max);
    result->omega_peak = omega_peak;
    result->cost_S_weighted = max_W1S;
    result->cost_KS_weighted = max_W2KS;
    result->cost_T_weighted = max_W3T;
    result->spec_satisfied = (result->gamma <= 1.0) ? 1 : 0;
    result->performance_margin = (result->gamma > 1e-10) ?
                                 1.0 / result->gamma : INFINITY;

    return 0;
}

/* ------------------------------------------------------------------ */
/* L8: Glover-McFarlane Loop Shaping Design Procedure                 */
/* ------------------------------------------------------------------ */

/**
 * The LSDP (McFarlane & Glover, 1990, 1992) measures the difficulty
 * of robust stabilization via the maximum stability margin:
 *
 *   ε_max = (1 + λ_max(XZ))^{-1/2}
 *
 * where X, Z are the stabilizing solutions to the normalized
 * coprime factor H∞ Riccati equations.
 *
 * For a given loop shape L(jω), b_{opt}(L) = ε_max gives the
 * maximum achievable stability margin.
 *
 * For SISO: we can estimate ε_max from frequency response data:
 *   b_{opt}(G) ≈ inf_ω √( |1+G|² / (1+|G|²) )
 *
 * This is related to the chordal distance between the Nyquist
 * curve and the point -1.
 */

int evaluate_loop_shape(const FreqResponse *L_shaped,
                         LSDPResult *result)
{
    if (L_shaped == NULL || result == NULL || L_shaped->n < 3)
        return -1;

    memset(result, 0, sizeof(LSDPResult));

    /* Estimate ε_max = inf_ω |1 + L| / √(1 + |L|²)
     *
     * This is the chordal distance from Nyquist to -1,
     * which is the inverse of the H∞ norm in the LSDP.
     */
    double min_chordal = INFINITY;

    for (size_t i = 0; i < L_shaped->n; i++) {
        double L_mag = cabs(L_shaped->response[i]);
        double numer = cabs(1.0 + L_shaped->response[i]);
        double denom = sqrt(1.0 + L_mag * L_mag);

        double chordal_dist;
        if (denom > 1e-15) {
            chordal_dist = numer / denom;
        } else {
            chordal_dist = numer;
        }

        if (chordal_dist < min_chordal) {
            min_chordal = chordal_dist;
        }
    }

    result->epsilon_max = min_chordal;
    result->b_opt = min_chordal;

    /* γ_min = 1 / ε_max */
    if (min_chordal > 1e-10) {
        result->gamma_min = 1.0 / min_chordal;
    } else {
        result->gamma_min = INFINITY;
    }

    /* Find crossover frequency of shaped plant */
    result->omega_crossover = 0.0;
    for (size_t i = 0; i < L_shaped->n - 1; i++) {
        double m0 = cabs(L_shaped->response[i]);
        double m1 = cabs(L_shaped->response[i+1]);
        if ((m0 - 1.0) * (m1 - 1.0) <= 0.0 && m0 > 0 && m1 > 0) {
            /* Interpolate */
            double t = (1.0 - m0) / (m1 - m0);
            result->omega_crossover = L_shaped->omega[i] +
                t * (L_shaped->omega[i+1] - L_shaped->omega[i]);
            break;
        }
    }

    /* Check stabilizability: plant must not have hidden unstable modes.
     * From frequency response: check that |L| does not blow up. */
    result->is_stabilizable = 1;
    for (size_t i = 0; i < L_shaped->n; i++) {
        if (isnan(cabs(L_shaped->response[i])) ||
            isinf(cabs(L_shaped->response[i]))) {
            result->is_stabilizable = 0;
            break;
        }
    }

    /* Check basic loop shape properties */
    double low_freq_mag = cabs(L_shaped->response[0]);
    double high_freq_mag = cabs(L_shaped->response[L_shaped->n - 1]);

    /* Good shape: high low-freq gain, low high-freq gain,
     * smooth roll-off near crossover */
    if (low_freq_mag < 10.0) {
        /* Warning: insufficient low-frequency gain */
    }
    if (high_freq_mag > 0.1) {
        /* Warning: insufficient high-frequency roll-off */
    }

    return 0;
}

/* ------------------------------------------------------------------ */
/* Minimum bandwidth computation                                      */
/* ------------------------------------------------------------------ */

int compute_minimum_bandwidth(double disturbance_freq,
                               double attenuation_required,
                               double rolloff_rate,
                               double *min_bandwidth)
{
    if (min_bandwidth == NULL) return -1;
    if (attenuation_required <= 0.0 || disturbance_freq <= 0.0) return -1;

    /* For disturbance attenuation A at frequency ω_d:
     * Need |S(jω_d)| ≤ 1/A
     *
     * With loop shape |L(jω)| ≈ (ω_c/ω)^n for ω > ω_c:
     * |S(jω_d)| ≈ 1/|L(jω_d)| ≈ (ω_d/ω_c)^n ≤ 1/A
     *
     * Therefore: ω_c ≥ ω_d · A^{1/n}
     *
     * Roll-off rate n in natural units: n = rolloff_rate / 20
     * (e.g., -20 dB/dec → n=1, -40 dB/dec → n=2)
     */

    double n = rolloff_rate / 20.0;
    if (n < 1.0) n = 1.0; /* Minimum is integral action */

    *min_bandwidth = disturbance_freq * pow(attenuation_required, 1.0 / n);

    return 0;
}

/* ------------------------------------------------------------------ */
/* Reporting                                                          */
/* ------------------------------------------------------------------ */

void print_mixed_sensitivity_report(const MixedSensitivityResult *result)
{
    if (result == NULL) {
        printf("No mixed-sensitivity evaluation available.\n");
        return;
    }

    printf("============================================================\n");
    printf("         MIXED-SENSITIVITY EVALUATION REPORT                \n");
    printf("============================================================\n");
    printf("  Cost γ = ||N||_∞ = %.4f\n", result->gamma);
    printf("  Peak frequency:    %.4f rad/s\n", result->omega_peak);

    printf("\n--- Individual Channels ---\n");
    printf("  ||W1 S||_∞  = %.4f  (performance)\n", result->cost_S_weighted);
    printf("  ||W2 KS||_∞ = %.4f  (control effort)\n", result->cost_KS_weighted);
    printf("  ||W3 T||_∞  = %.4f  (robustness)\n", result->cost_T_weighted);

    printf("\n--- Specification ---\n");
    printf("  γ ≤ 1 : %s\n", result->spec_satisfied ? "SATISFIED ✓" : "VIOLATED ✗");
    if (!result->spec_satisfied) {
        printf("  Performance margin: %.4f (need to reduce cost by factor)\n",
               1.0 / result->performance_margin);
    }
    printf("============================================================\n");
}
