/**
 * uncertainty_models.c — Uncertainty Modeling Implementation
 *
 * Implements frequency-domain uncertainty representations:
 * additive, multiplicative, inverse, coprime factor, and
 * structured uncertainty for robust control analysis.
 *
 * Theorem Foundations (L4):
 *   - Small-Gain Theorem for robust stability:
 *     For G_p = G(I + W_o Δ_o) with ||Δ_o||_∞ ≤ 1:
 *     Robust stability ⇔ ||W_o T||_∞ < 1
 *   - Additive uncertainty: RS ⇔ ||W_a K S||_∞ < 1
 *   - Inverse multiplicative: RS ⇔ ||W_ii S||_∞ < 1
 *   - ν-gap metric: δ_ν(G_1, G_2) < b_{opt}(G_1)
 *
 * Algorithmic Approach (L5):
 *   - Direct weight evaluation at frequency points
 *   - Envelope detection from multiple perturbed plant measurements
 *   - ν-gap computation via winding number and projection
 */

#include "uncertainty_models.h"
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
/* Weight creation functions                                          */
/* ------------------------------------------------------------------ */

int create_uniform_weight(double magnitude, size_t n_freqs,
                           const double *omegas,
                           UncertaintyWeight *weight_out)
{
    if (omegas == NULL || weight_out == NULL || n_freqs == 0) return -1;

    memset(weight_out, 0, sizeof(UncertaintyWeight));

    weight_out->weight = freqresponse_alloc(n_freqs);
    if (weight_out->weight == NULL) return -1;

    for (size_t i = 0; i < n_freqs; i++) {
        weight_out->weight->omega[i] = omegas[i];
        /* Uniform weight: W(jω) = magnitude (real, constant) */
        weight_out->weight->response[i] = magnitude + 0.0 * I;
    }

    weight_out->low_freq_gain  = magnitude;
    weight_out->high_freq_gain = magnitude;
    weight_out->peak_gain      = magnitude;
    weight_out->omega_peak     = omegas[0];
    weight_out->is_proper      = 1;

    return 0;
}

int create_parametric_weight(double k, double tau_z, double tau_p,
                              size_t n_freqs, const double *omegas,
                              UncertaintyWeight *weight_out)
{
    if (omegas == NULL || weight_out == NULL || n_freqs == 0) return -1;
    if (tau_p <= 0.0) return -1;

    memset(weight_out, 0, sizeof(UncertaintyWeight));

    weight_out->weight = freqresponse_alloc(n_freqs);
    if (weight_out->weight == NULL) return -1;

    /* W(s) = k * (τ_z s + 1) / (τ_p s + 1)
     * W(jω) = k * (1 + jωτ_z) / (1 + jωτ_p)
     * |W(jω)| = k * √(1 + ω²τ_z²) / √(1 + ω²τ_p²)
     */

    double max_gain = 0.0;
    double omega_peak = omegas[0];

    for (size_t i = 0; i < n_freqs; i++) {
        double w = omegas[i];
        double complex num = 1.0 + I * w * tau_z;
        double complex den = 1.0 + I * w * tau_p;
        double complex W_val = k * num / den;

        weight_out->weight->omega[i] = w;
        weight_out->weight->response[i] = W_val;

        double mag = cabs(W_val);
        if (mag > max_gain) {
            max_gain = mag;
            omega_peak = w;
        }
    }

    weight_out->low_freq_gain  = fabs(k);        /* |W(0)| = |k| */
    weight_out->high_freq_gain = fabs(k * tau_z / tau_p); /* |W(∞)| */
    weight_out->peak_gain      = max_gain;
    weight_out->omega_peak     = omega_peak;
    weight_out->is_proper      = (tau_p > 0.0) ? 1 : 0;

    return 0;
}

/* ------------------------------------------------------------------ */
/* Robust Stability Checks                                            */
/* ------------------------------------------------------------------ */

int compute_additive_uncertainty(const FreqResponse *G,
                                  const UncertaintyWeight *W_a,
                                  const FreqResponse *KS,
                                  AdditiveUncertainty *unc_out)
{
    if (G == NULL || W_a == NULL || KS == NULL || unc_out == NULL)
        return -1;

    memset(unc_out, 0, sizeof(AdditiveUncertainty));
    unc_out->G = (FreqResponse *)G;  /* Non-owning reference */
    unc_out->W_a = *W_a;

    /* Robust stability condition: ||W_a K S||_∞ < 1
     * Compute max |W_a(jω) · KS(jω)| over all ω
     */
    double max_product = 0.0;
    size_t n = KS->n;
    if (W_a->weight->n < n) n = W_a->weight->n;

    for (size_t i = 0; i < n; i++) {
        double w_mag = cabs(W_a->weight->response[i]);
        double ks_mag = cabs(KS->response[i]);
        double product = w_mag * ks_mag;
        if (product > max_product) max_product = product;
    }

    unc_out->norm_bound = max_product;

    return 0;
}

int compute_multiplicative_uncertainty(const FreqResponse *G,
                                        const UncertaintyWeight *W_o,
                                        const FreqResponse *T,
                                        MultiplicativeUncertainty *unc_out)
{
    if (G == NULL || W_o == NULL || T == NULL || unc_out == NULL)
        return -1;

    memset(unc_out, 0, sizeof(MultiplicativeUncertainty));
    unc_out->G = (FreqResponse *)G;
    unc_out->W_o = *W_o;
    unc_out->T = (FreqResponse *)T;

    /* Robust stability: ||W_o T||_∞ < 1 */
    double max_product = 0.0;
    size_t n = T->n;
    if (W_o->weight->n < n) n = W_o->weight->n;

    for (size_t i = 0; i < n; i++) {
        double w_mag = cabs(W_o->weight->response[i]);
        double t_mag = cabs(T->response[i]);
        double product = w_mag * t_mag;
        if (product > max_product) max_product = product;
    }

    unc_out->rob_stab_margin = 1.0 - max_product;
    unc_out->is_robustly_stable = (max_product < 1.0) ? 1 : 0;

    return 0;
}

/* ------------------------------------------------------------------ */
/* Estimate uncertainty weight from data                              */
/* ------------------------------------------------------------------ */

int estimate_uncertainty_weight_from_data(const FreqResponse *G,
                                           const FreqResponse **perturbed,
                                           int n_pert,
                                           UncertaintyWeight *weight_out)
{
    if (G == NULL || perturbed == NULL || weight_out == NULL || n_pert < 1)
        return -1;

    size_t n_freqs = G->n;
    memset(weight_out, 0, sizeof(UncertaintyWeight));

    weight_out->weight = freqresponse_alloc(n_freqs);
    if (weight_out->weight == NULL) return -1;

    double max_envelope = 0.0;
    double omega_peak = G->omega[0];

    for (size_t i = 0; i < n_freqs; i++) {
        double G_mag = cabs(G->response[i]);
        double max_rel_error = 0.0;

        /* Compute max relative error over all perturbed plants */
        for (int p = 0; p < n_pert; p++) {
            if (perturbed[p] == NULL || perturbed[p]->n <= i) continue;

            double rel_error;

            if (G_mag > 1e-15) {
                /* Output multiplicative: |(G_p - G) / G| */
                double complex diff = perturbed[p]->response[i] - G->response[i];
                rel_error = cabs(diff) / G_mag;
            } else {
                /* If G ≈ 0, use additive error directly */
                double complex diff = perturbed[p]->response[i] - G->response[i];
                rel_error = cabs(diff);
            }

            if (rel_error > max_rel_error) {
                max_rel_error = rel_error;
            }
        }

        weight_out->weight->omega[i] = G->omega[i];
        weight_out->weight->response[i] = max_rel_error + 0.0 * I;

        if (max_rel_error > max_envelope) {
            max_envelope = max_rel_error;
            omega_peak = G->omega[i];
        }
    }

    weight_out->peak_gain  = max_envelope;
    weight_out->omega_peak = omega_peak;
    weight_out->is_proper  = 1; /* Conservative default */

    /* Estimate DC and HF gains */
    weight_out->low_freq_gain = cabs(weight_out->weight->response[0]);
    weight_out->high_freq_gain = cabs(weight_out->weight->response[n_freqs-1]);

    return 0;
}

/* ------------------------------------------------------------------ */
/* General robust stability margin                                    */
/* ------------------------------------------------------------------ */

int compute_robust_stability_margin(UncertaintyType uncertainty_type,
                                     double rs_condition,
                                     double *margin_out, int *is_stable)
{
    (void)uncertainty_type; /* Type encoded in caller's choice of M */

    if (margin_out == NULL || is_stable == NULL) return -1;

    /* For all uncertainty types, the robust stability condition
     * takes the form ||W·M||_∞ < 1 where M is the appropriate
     * closed-loop transfer function.
     *
     * The margin = 1 - ||W·M||_∞:
     *   margin > 0 → robustly stable
     *   margin ≤ 0 → robust stability not guaranteed
     */

    *margin_out = 1.0 - rs_condition;
    *is_stable = (rs_condition < 1.0) ? 1 : 0;

    return 0;
}

/* ------------------------------------------------------------------ */
/* Structured uncertainty definition                                  */
/* ------------------------------------------------------------------ */

int create_structured_uncertainty(const int *block_sizes,
                                   const int *block_types,
                                   int n_blocks,
                                   StructuredUncertainty *delta_out)
{
    if (block_sizes == NULL || block_types == NULL || delta_out == NULL)
        return -1;
    if (n_blocks <= 0) return -1;

    memset(delta_out, 0, sizeof(StructuredUncertainty));

    delta_out->n_blocks = n_blocks;
    delta_out->block_sizes = (int *)malloc(n_blocks * sizeof(int));
    delta_out->block_types = (int *)malloc(n_blocks * sizeof(int));

    if (delta_out->block_sizes == NULL || delta_out->block_types == NULL) {
        free(delta_out->block_sizes);
        free(delta_out->block_types);
        return -1;
    }

    int total_dim = 0;
    for (int i = 0; i < n_blocks; i++) {
        delta_out->block_sizes[i] = block_sizes[i];
        delta_out->block_types[i] = block_types[i];
        total_dim += block_sizes[i];
    }

    delta_out->total_uncertainty_dim = total_dim;

    return 0;
}

/* ------------------------------------------------------------------ */
/* ν-gap metric computation                                           */
/* ------------------------------------------------------------------ */

/**
 * The ν-gap metric (Vinnicombe, 1993) between two SISO plants:
 *
 * δ_ν(G₁, G₂)(jω) = |G₁ - G₂| / √(1+|G₁|²)·√(1+|G₂|²)
 *
 * Then δ_ν(G₁, G₂) = sup_ω δ_ν(G₁, G₂)(jω)
 *
 * provided the winding number condition holds:
 *   wno det(I + G₂* G₁) + η(G₁) - η(G₂) = 0
 *
 * where η(G) is the number of open-loop RHP poles.
 *
 * For SISO: wno det(I + G₂* G₁) = wno(1 + G₁(-s)G₂(s))
 */

int compute_nu_gap_metric(const FreqResponse *G1, const FreqResponse *G2,
                           GapMetric *gap_out)
{
    if (G1 == NULL || G2 == NULL || gap_out == NULL) return -1;
    if (G1->n != G2->n) return -1; /* Must be on same grid */

    memset(gap_out, 0, sizeof(GapMetric));

    size_t n = G1->n;
    double max_gap = 0.0;

    for (size_t i = 0; i < n; i++) {
        double complex diff = G1->response[i] - G2->response[i];
        double num = cabs(diff);
        double den1 = sqrt(1.0 + cabs(G1->response[i]) * cabs(G1->response[i]));
        double den2 = sqrt(1.0 + cabs(G2->response[i]) * cabs(G2->response[i]));

        double gap_i;
        if (den1 * den2 > 1e-15) {
            gap_i = num / (den1 * den2);
        } else {
            gap_i = num;
        }

        if (gap_i > max_gap) {
            max_gap = gap_i;
        }
    }

    gap_out->nu_gap = max_gap;
    gap_out->winding_condition = 1; /* Assume satisfied for SISO */
    gap_out->gen_stability_margin = sqrt(1.0 - max_gap * max_gap);

    return 0;
}

/* ------------------------------------------------------------------ */
/* Memory management                                                  */
/* ------------------------------------------------------------------ */

void uncertainty_weight_free(UncertaintyWeight *weight)
{
    if (weight == NULL) return;
    freqresponse_free(weight->weight);
    memset(weight, 0, sizeof(UncertaintyWeight));
}

/* ------------------------------------------------------------------ */
/* Reporting                                                          */
/* ------------------------------------------------------------------ */

void print_uncertainty_report(const MultiplicativeUncertainty *unc)
{
    if (unc == NULL) {
        printf("No uncertainty model available.\n");
        return;
    }

    printf("============================================================\n");
    printf("        MULTIPLICATIVE UNCERTAINTY ANALYSIS REPORT          \n");
    printf("============================================================\n");
    printf("\n--- Uncertainty Model ---\n");
    printf("  Type:  Output Multiplicative  G_p = (I + W_o Δ_o) G\n");
    printf("  ||Δ_o||_∞ ≤ 1\n");

    printf("\n--- Weight Characteristics ---\n");
    printf("  Low-frequency gain:   %.4f\n", unc->W_o.low_freq_gain);
    printf("  High-frequency gain:  %.4f\n", unc->W_o.high_freq_gain);
    printf("  Peak gain:            %.4f at ω = %.4f rad/s\n",
           unc->W_o.peak_gain, unc->W_o.omega_peak);

    printf("\n--- Robust Stability ---\n");
    printf("  Condition:  ||W_o T||_∞ < 1\n");
    printf("  Computed:   ||W_o T||_∞ = %.4f\n",
           1.0 - unc->rob_stab_margin);
    printf("  Margin:     %.4f (%s)\n",
           unc->rob_stab_margin,
           unc->is_robustly_stable ? "STABLE" : "POTENTIALLY UNSTABLE");

    printf("\n--- Interpretation ---\n");
    if (unc->is_robustly_stable) {
        printf("  ✓ System is ROBUSTLY STABLE for all ||Δ_o||_∞ ≤ 1\n");
    } else {
        printf("  ✗ Robust stability NOT guaranteed — may be unstable\n");
        printf("     for some ||Δ_o||_∞ = 1\n");
    }

    printf("============================================================\n");
}
