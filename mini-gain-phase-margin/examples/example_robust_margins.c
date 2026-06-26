/**
 * example_robust_margins.c — Robust Stability Margin Analysis
 *
 * Demonstrates advanced robust margin analysis including:
 *   - Vinnicombe gap metric between plant variations
 *   - Bode sensitivity integral evaluation
 *   - Simultaneous gain/phase margin
 *   - Statistical margin analysis (Monte Carlo)
 *   - Application-specific margin verification
 *
 * Plant: Flexible transmission servo with parameter uncertainty
 *   G_nom(s) = K / [s(τ₁s+1)(τ₂s+1)]
 *   Uncertainty: ±20% on K, ±10% on τ₁, ±15% on τ₂
 *
 * Reference:
 *   - Skogestad & Postlethwaite (2005), Ch.7-8
 *   - Vinnicombe (2001), Ch.4 — ν-gap metric
 *   - Doyle, Francis, Tannenbaum (1992)
 *
 * L7 Application: Aerospace control surface actuator
 * L8 Advanced: ν-gap, robust stability, statistical margins
 */
#include "gain_phase_margin.h"
#include "frequency_response.h"
#include "nyquist_margin.h"
#include "robust_margins.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Robust Stability Margin Analysis ===\n");
    printf("Aerospace Actuator with Parameter Uncertainty\n\n");

    /* Nominal plant: G_nom(s) = 100 / [s(0.05s+1)(0.01s+1)] */
    TransferFunction *G_nom = tf_alloc(3, 0);
    tf_set_gain(G_nom, 100.0);
    tf_add_pole(G_nom, 0.0, 0.0);
    tf_add_pole(G_nom, -20.0, 0.0);   /* τ₁ = 0.05 */
    tf_add_pole(G_nom, -100.0, 0.0);  /* τ₂ = 0.01 */

    /* Perturbed plant: +15% gain, -10% on τ₁ */
    TransferFunction *G_pert = tf_alloc(3, 0);
    tf_set_gain(G_pert, 115.0);
    tf_add_pole(G_pert, 0.0, 0.0);
    tf_add_pole(G_pert, -22.22, 0.0);  /* 1/(0.045) = 22.22 */
    tf_add_pole(G_pert, -100.0, 0.0);

    printf("Nominal:  G(s) = 100 / [s(0.05s+1)(0.01s+1)]\n");
    printf("Perturbed: G(s) = 115 / [s(0.045s+1)(0.01s+1)] (+15%% K, -10%% τ₁)\n\n");

    /* Frequency grid */
    int n_freq = 400;
    double *omega = generate_frequency_grid(0.01, 10000.0, n_freq, GRID_LOGARITHMIC);

    /* Nominal margins */
    FrequencyResponse *L_nom = eval_frequency_response(G_nom, omega, n_freq);
    printf("--- Nominal Plant Margins ---\n");
    StabilityMargins sm_nom;
    compute_stability_margins(L_nom, &sm_nom);
    print_margins_report(&sm_nom);

    /* Perturbed margins */
    FrequencyResponse *L_pert = eval_frequency_response(G_pert, omega, n_freq);
    printf("\n--- Perturbed Plant Margins ---\n");
    StabilityMargins sm_pert;
    compute_stability_margins(L_pert, &sm_pert);
    print_margins_report(&sm_pert);

    /* Vinnicombe gap between plants */
    printf("\n--- Vinnicombe Gap Metric ---\n");
    GapMetric gm;
    compute_vinnicombe_gap(G_nom, G_pert, omega, n_freq, &gm);
    printf("  ν-gap δ_ν(G_nom, G_pert) = %.6f\n", gm.nu_gap);
    printf("  Peak chordal distance:    %.6f at ω = %.2f rad/s\n",
           gm.nu_gap, gm.omega_peak);
    printf("  Winding condition:        %s\n",
           gm.winding_ok ? "OK" : "FAILED");
    printf("  Interpretation:           %s\n",
           gm.nu_gap < 0.1 ? "Very similar (small ν-gap)" :
           gm.nu_gap < 0.3 ? "Moderately different" :
           gm.nu_gap < 0.5 ? "Substantially different" :
           "Very different (large ν-gap)");

    /* Bode sensitivity integral */
    printf("\n--- Bode Sensitivity Integral ---\n");
    FrequencyResponse *S_nom = freq_response_alloc((size_t)n_freq);
    if (S_nom) {
        freq_response_sensitivity(L_nom, S_nom, NULL);

        double rhp_real[1] = {0.0}; /* No RHP poles */
        BodeIntegral bi;
        compute_bode_integral(S_nom, 0, rhp_real, &bi);
        printf("  ∫ ln|S| dω (computed):    %.4f\n", bi.total_integral);
        printf("  Theoretical value:         %.4f\n", bi.theoretical_value);
        printf("  Error:                     %.6f\n", bi.integral_error);
        printf("  Positive area (ln|S|>0):   %.4f\n", bi.positive_area);
        printf("  Negative area (ln|S|<0):   %.4f\n", bi.negative_area);
        printf("  Sensitivity peak Ms:       %.2f\n", bi.sensitivity_peak);
        printf("  Waterbed effect:           %s\n",
               bi.positive_area > 0.0 && bi.negative_area < 0.0 ?
               "Confirmed (area balance)" : "Not detected");
        bode_integral_free(&bi);
        freq_response_free(S_nom);
    }

    /* Simultaneous gain/phase margin */
    printf("\n--- Simultaneous Gain/Phase Margin ---\n");
    SimultaneousMargin sim_margin;
    compute_simultaneous_margin(L_nom, &sim_margin);
    printf("  Stable gain range:      [%.3f, %.3f]\n",
           sim_margin.k_min, sim_margin.k_max);
    printf("  Max phase tolerance:    ±%.1f°\n", sim_margin.phi_max_deg);
    printf("  Stable area ratio:      %.1f%%\n", sim_margin.area_ratio * 100.0);

    /* Statistical margins (Monte Carlo) */
    printf("\n--- Statistical Margin Analysis (Monte Carlo) ---\n");
    double param_std[] = {0.15, 0.10, 0.03}; /* 15% gain, 10% τ₁, 3% τ₂ */
    StatisticalMargins stat_sm;
    int n_mc = 100;
    printf("  Running %d Monte Carlo trials...\n", n_mc);
    compute_statistical_margins(G_nom, param_std, 3, n_mc, &stat_sm);
    printf("  P(stable):               %.1f%%\n", stat_sm.prob_stable * 100.0);
    printf("  GM mean ± σ:             %.2f ± %.2f dB\n",
           stat_sm.gm_mean_db, stat_sm.gm_std_db);
    printf("  PM mean ± σ:             %.2f ± %.2f°\n",
           stat_sm.pm_mean_deg, stat_sm.pm_std_deg);
    printf("  GM 95%% worst-case:       %.2f dB\n", stat_sm.gm_95_percentile_db);
    printf("  PM 5%% worst-case:        %.2f°\n", stat_sm.pm_5_percentile_deg);
    printf("  Worst GM observed:       %.2f dB\n", stat_sm.worst_gm_db);
    printf("  Worst PM observed:       %.2f°\n", stat_sm.worst_pm_deg);

    /* Application-specific checks */
    printf("\n--- Application Margin Verification ---\n");
    printf("  MIL-F-9490 Primary FCS:  %s\n",
           check_aerospace_margins(&sm_nom, 1) ? "PASS ✓" : "FAIL");
    printf("  MIL-F-9490 Secondary:    %s\n",
           check_aerospace_margins(&sm_nom, 0) ? "PASS ✓" : "FAIL");
    printf("  Automotive EPS/ESC:      %s\n",
           check_automotive_margins(&sm_nom) ? "PASS ✓" : "FAIL");
    printf("  ISA Process (critical):  %s\n",
           check_industrial_margins(&sm_nom, 1) ? "PASS ✓" : "FAIL");

    /* Cleanup */
    gap_metric_free(&gm);
    freq_response_free(L_nom);
    freq_response_free(L_pert);
    free(omega);
    tf_free(G_nom);
    tf_free(G_pert);

    printf("\n=== Robust Margin Analysis Complete ===\n");
    return 0;
}
