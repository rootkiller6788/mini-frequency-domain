/**
 * example_uncertainty.c — Uncertainty Modeling & Robust Stability Demo
 *
 * Demonstrates frequency-domain uncertainty modeling and robust
 * stability analysis using multiplicative uncertainty descriptions.
 *
 * Scenarios:
 *   Scenario 1: Boeing 747 longitudinal dynamics with 20% uncertainty
 *               in the pitch rate transfer function
 *   Scenario 2: DC motor with unmodeled high-frequency dynamics
 *   Scenario 3: Flexible structure with parameter uncertainty
 *
 * For each scenario:
 *   1. Define nominal plant G(s) and controller K(s)
 *   2. Construct multiplicative uncertainty weight W_o(s)
 *   3. Compute ||W_o T||_∞ and check robust stability
 *   4. Compute ν-gap to a perturbed plant
 *
 * Course Mapping:
 *   - MIT 6.245: Multivariable robust control, uncertainty modeling
 *   - Stanford ENGR210B: Weight selection for robust performance
 *   - Caltech CDS 212: Robust stability analysis
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

#include "../include/robustness_freq.h"
#include "../include/sensitivity_functions.h"
#include "../include/uncertainty_models.h"
#include "../include/small_gain.h"
#include "../include/loop_shaping.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* Scenario 1: Simplified Boeing 747 pitch dynamics                   */
/* ------------------------------------------------------------------ */

/**
 * Boeing 747 pitch rate transfer function (simplified):
 *   G(s) = q(s)/δ_e(s) ≈ -0.5 (s + 0.3) / (s² + 0.65s + 0.3)
 *
 * This is a simplified model. Real 747 dynamics involve
 * phugoid and short-period modes.
 *
 * Controller: PID tuned for the short-period mode
 *   K(s) = 2 * (1 + 1/s + 0.1s)
 */
static void scenario_747(void)
{
    printf("\n┌──────────────────────────────────────────────────────────┐\n");
    printf("│  Scenario 1: Boeing 747 Pitch Rate Control              │\n");
    printf("│  Unmodeled high-frequency dynamics + 20%% uncertainty     │\n");
    printf("└──────────────────────────────────────────────────────────┘\n");

    int n_pts = 500;
    FreqRange range = { -3.0, 3.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    /* Build nominal plant G(jω) */
    FreqResponse *G = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        double complex s = I * w;
        G->omega[i] = w;
        /* G(s) = -0.5(s+0.3)/(s²+0.65s+0.3) */
        G->response[i] = -0.5 * (s + 0.3) / (s * s + 0.65 * s + 0.3);
    }

    /* Build controller K(jω) = 2*(1 + 1/s + 0.1s) */
    FreqResponse *K = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        double complex s = I * w;
        K->omega[i] = w;
        K->response[i] = 2.0 * (1.0 + 1.0 / s + 0.1 * s);
    }

    /* Compute L = GK, S, T */
    FreqResponse *L = freqresponse_alloc(n);
    FreqResponse *S = freqresponse_alloc(n);
    FreqResponse *T = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        L->omega[i] = omegas[i];
        L->response[i] = G->response[i] * K->response[i];
        S->omega[i] = omegas[i];
        S->response[i] = 1.0 / (1.0 + L->response[i]);
        T->omega[i] = omegas[i];
        T->response[i] = L->response[i] / (1.0 + L->response[i]);
    }

    /* Robustness margins for nominal system */
    RobustnessReport report;
    robustness_analyze(L, &report);
    printf("  Nominal system margins:\n");
    printf("    GM = %.2f dB, PM = %.1f deg, Ms = %.3f\n",
           report.gm_pm.gain_margin_dB,
           report.gm_pm.phase_margin_deg,
           report.Ms);

    /* 20% multiplicative uncertainty at high frequency */
    /* W_o(s) = 0.2 * (s + 1) / (0.02s + 1) — 20% above 1 rad/s */
    UncertaintyWeight W_o;
    create_parametric_weight(0.2, 1.0, 0.02, n, omegas, &W_o);
    printf("\n  Uncertainty weight: W_o(s) = 0.2·(s+1)/(0.02s+1)\n");
    printf("    Low-freq: %.4f, High-freq: %.4f\n",
           W_o.low_freq_gain, W_o.high_freq_gain);

    /* Check robust stability */
    MultiplicativeUncertainty unc;
    compute_multiplicative_uncertainty(G, &W_o, T, &unc);
    printf("\n  Robust stability check: ||W_o T||_∞ < 1 ?\n");
    printf("    Computed ||W_o T||_∞ = %.4f\n",
           1.0 - unc.rob_stab_margin);
    printf("    Robust stability margin: %+.4f\n", unc.rob_stab_margin);
    printf("    Verdict: %s\n",
           unc.is_robustly_stable ?
           "ROBUSTLY STABLE ✓" : "POTENTIALLY UNSTABLE ✗");

    /* Build a perturbed plant (25% different) and compute ν-gap */
    FreqResponse *G_pert = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        double complex s = I * w;
        G_pert->omega[i] = w;
        /* Perturbed: different short-period damping */
        G_pert->response[i] = -0.6 * (s + 0.28) / (s * s + 0.7 * s + 0.35);
    }

    GapMetric gap;
    compute_nu_gap_metric(G, G_pert, &gap);
    printf("\n  ν-gap(G_nom, G_pert) = %.6f\n", gap.nu_gap);
    printf("  Stability margin b_opt = %.6f\n", gap.gen_stability_margin);
    if (gap.nu_gap < gap.gen_stability_margin) {
        printf("  ν-gap < b_opt → Controller stabilizes perturbed plant ✓\n");
    } else {
        printf("  ν-gap > b_opt → Stability not guaranteed for perturbed plant\n");
    }

    /* Cleanup */
    uncertainty_weight_free(&W_o);
    freqresponse_free(G_pert);
    freqresponse_free(T);
    freqresponse_free(S);
    freqresponse_free(L);
    freqresponse_free(K);
    freqresponse_free(G);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Scenario 2: DC Motor with unmodeled high-frequency dynamics        */
/* ------------------------------------------------------------------ */

static void scenario_dc_motor(void)
{
    printf("\n┌──────────────────────────────────────────────────────────┐\n");
    printf("│  Scenario 2: DC Motor with Unmodeled Dynamics           │\n");
    printf("│  Nominal: 1st order  →  Real: 3rd order (flex modes)    │\n");
    printf("└──────────────────────────────────────────────────────────┘\n");

    int n_pts = 500;
    FreqRange range = { -1.0, 4.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    /* Nominal: G(s) = 100/(s(s+5))  (DC motor, 1st order mechanical) */
    FreqResponse *G = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        G->omega[i] = w;
        G->response[i] = 100.0 / (I * w * (I * w + 5.0));
    }

    /* Controller: lead compensator K(s) = 0.5 * (s+2)/(s+20) */
    FreqResponse *K = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        K->omega[i] = w;
        K->response[i] = 0.5 * (I * w + 2.0) / (I * w + 20.0);
    }

    /* Compute T = L/(1+L) */
    FreqResponse *T = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double complex L_val = G->response[i] * K->response[i];
        T->omega[i] = omegas[i];
        T->response[i] = L_val / (1.0 + L_val);
    }

    /* Estimate uncertainty from data: 3 perturbed plants
     * with different amounts of unmodeled dynamics */
    FreqResponse *perturbed[3];
    for (int p = 0; p < 3; p++) {
        perturbed[p] = freqresponse_alloc(n);
        double tau = 0.02 + 0.01 * p; /* Different parasitic time constants */
        for (size_t i = 0; i < n; i++) {
            double w = omegas[i];
            perturbed[p]->omega[i] = w;
            /* Real plant: G_p(s) = 100/(s(s+5)(τs+1)) */
            perturbed[p]->response[i] = 100.0 /
                (I * w * (I * w + 5.0) * (I * w * tau + 1.0));
        }
    }

    UncertaintyWeight W_o_est;
    estimate_uncertainty_weight_from_data(G,
        (const FreqResponse **)perturbed, 3, &W_o_est);
    printf("  Estimated uncertainty weight from 3 perturbed plants:\n");
    printf("    Low-freq gain:  %.6f\n", W_o_est.low_freq_gain);
    printf("    High-freq gain: %.4f\n", W_o_est.high_freq_gain);
    printf("    Peak gain:      %.4f at ω = %.4f rad/s\n",
           W_o_est.peak_gain, W_o_est.omega_peak);

    /* Check robust stability */
    MultiplicativeUncertainty unc;
    compute_multiplicative_uncertainty(G, &W_o_est, T, &unc);
    printf("\n  Robust stability with estimated weight:\n");
    printf("    ||W_o T||_∞ = %.4f\n", 1.0 - unc.rob_stab_margin);
    printf("    Margin = %+.4f → %s\n",
           unc.rob_stab_margin,
           unc.is_robustly_stable ?
           "ROBUSTLY STABLE" : "NOT ROBUSTLY STABLE");

    /* Small-gain verification as alternative */
    /* M = W_o * T (SISO multiplication in frequency domain) */
    FreqResponse *M = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        M->omega[i] = omegas[i];
        M->response[i] = W_o_est.weight->response[i] * T->response[i];
    }

    SmallGainTest sg_test;
    verify_small_gain(M, 1.0, &sg_test);
    printf("\n  Small-gain theorem (||W_o T||_∞ < 1):\n");
    printf("    ||M||_∞ = %.4f\n", sg_test.norm_M);
    printf("    ||M·Δ||_∞ ≤ %.4f (assuming ||Δ||_∞ ≤ 1)\n",
           sg_test.norm_product);
    printf("    Satisfied: %s\n",
           sg_test.is_small_gain_satisfied ? "YES" : "NO");

    /* Cleanup */
    uncertainty_weight_free(&W_o_est);
    freqresponse_free(M);
    for (int p = 0; p < 3; p++) freqresponse_free(perturbed[p]);
    freqresponse_free(T);
    freqresponse_free(K);
    freqresponse_free(G);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Scenario 3: H∞ loop shaping for flexible structure                 */
/* ------------------------------------------------------------------ */

static void scenario_flexible_hinf(void)
{
    printf("\n┌──────────────────────────────────────────────────────────┐\n");
    printf("│  Scenario 3: H∞ Mixed-Sensitivity for Flexible Mode     │\n");
    printf("│  Demonstrates performance weight design and evaluation   │\n");
    printf("└──────────────────────────────────────────────────────────┘\n");

    int n_pts = 500;
    FreqRange range = { -2.0, 4.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    /* Flexible structure: G(s) has a lightly damped mode
     * G(s) = (s² + 2ζ₁ω₁s + ω₁²) / (s(s² + 2ζ₂ω₂s + ω₂²))
     * with ω₁=5, ζ₁=0.5, ω₂=8, ζ₂=0.05
     */
    FreqResponse *G = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        double complex s = I * w;
        G->omega[i] = w;
        /* Nominal: simplified flexible structure */
        double complex num = s * s + 2.0 * 0.5 * 5.0 * s + 25.0;
        double complex den = s * (s * s + 2.0 * 0.05 * 8.0 * s + 64.0);
        G->response[i] = num / den;
    }

    /* H∞-designed controller (simplified representation)
     * K(s) = 0.2 * (s+10)/(s+0.1) * (s²+0.8s+64)/(s²+10s+25) */
    FreqResponse *K = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        double complex s = I * w;
        K->omega[i] = w;
        double complex K1 = 0.2 * (s + 10.0) / (s + 0.1);
        double complex K2 = (s * s + 0.8 * s + 64.0) /
                            (s * s + 10.0 * s + 25.0);
        K->response[i] = K1 * K2;
    }

    /* Compute S and T */
    FreqResponse *S = freqresponse_alloc(n);
    FreqResponse *T = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double complex L_val = G->response[i] * K->response[i];
        S->omega[i] = omegas[i];
        S->response[i] = 1.0 / (1.0 + L_val);
        T->omega[i] = omegas[i];
        T->response[i] = L_val / (1.0 + L_val);
    }

    /* Create mixed-sensitivity weights */
    FreqResponse *W1 = NULL, *W3 = NULL;
    create_performance_weight(0.001, 2.0, 3.0, n, omegas, &W1);
    create_robustness_weight(0.001, 1.5, 30.0, n, omegas, &W3);

    MixedSensitivityWeights *weights = mixed_sensitivity_weights_alloc(n);
    weights->W1 = W1;    weights->has_W1 = 1;
    weights->W3 = W3;    weights->has_W3 = 1;

    MixedSensitivityResult ms_result;
    evaluate_mixed_sensitivity(S, NULL, T, weights, &ms_result);

    printf("\n  Mixed-Sensitivity Evaluation:\n");
    printf("    γ = %.4f\n", ms_result.gamma);
    printf("    ||W1 S||_∞  = %.4f (performance)\n", ms_result.cost_S_weighted);
    printf("    ||W3 T||_∞  = %.4f (robustness)\n", ms_result.cost_T_weighted);
    printf("    Specification γ≤1: %s\n",
           ms_result.spec_satisfied ? "SATISFIED ✓" : "VIOLATED ✗");

    /* Check H∞ norms of individual channels */
    HinfNormResult hinf_S;
    compute_hinf_norm_siso(S, &hinf_S);
    printf("\n  Individual H∞ norms:\n");
    printf("    ||S||_∞  = %.4f at ω = %.4f rad/s\n",
           hinf_S.hinf_norm, hinf_S.omega_peak);

    HinfNormResult hinf_T;
    compute_hinf_norm_siso(T, &hinf_T);
    printf("    ||T||_∞  = %.4f at ω = %.4f rad/s\n",
           hinf_T.hinf_norm, hinf_T.omega_peak);

    /* Robustness margins */
    FreqResponse *L = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        L->omega[i] = omegas[i];
        L->response[i] = G->response[i] * K->response[i];
    }
    RobustnessReport report;
    robustness_analyze(L, &report);
    printf("    GM = %.2f dB, PM = %.1f deg, Ms = %.3f\n",
           report.gm_pm.gain_margin_dB,
           report.gm_pm.phase_margin_deg,
           report.Ms);

    /* Cleanup */
    mixed_sensitivity_weights_free(weights);
    freqresponse_free(L);
    freqresponse_free(T);
    freqresponse_free(S);
    freqresponse_free(K);
    freqresponse_free(G);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Main                                                                */
/* ------------------------------------------------------------------ */

int main(void)
{
    printf("============================================================\n");
    printf("  UNCERTAINTY MODELING & ROBUST STABILITY ANALYSIS         \n");
    printf("  mini-robustness-freq · Frequency Domain Robustness       \n");
    printf("============================================================\n");

    printf("\nThree scenarios demonstrating frequency-domain robustness:\n");
    printf("  1. Boeing 747 pitch control — multiplicative uncertainty\n");
    printf("  2. DC motor — uncertainty weight estimation from data\n");
    printf("  3. Flexible structure — H∞ mixed-sensitivity evaluation\n");

    scenario_747();
    scenario_dc_motor();
    scenario_flexible_hinf();

    printf("\n============================================================\n");
    printf("  KEY TAKEAWAYS:\n");
    printf("  1. Multiplicative uncertainty is the most common model\n");
    printf("     for robust stability: G_p = G(I + W_o Δ_o)\n");
    printf("  2. Robust stability condition: ||W_o T||_∞ < 1\n");
    printf("  3. The ν-gap metric provides a rigorous distance measure\n");
    printf("     between plants w.r.t. closed-loop behavior.\n");
    printf("  4. Mixed-sensitivity H∞ design directly shapes S and T\n");
    printf("     through frequency-dependent weights.\n");
    printf("  5. GM/PM are necessary but NOT sufficient for robust\n");
    printf("     stability under structured uncertainty.\n");
    printf("============================================================\n");

    return 0;
}
