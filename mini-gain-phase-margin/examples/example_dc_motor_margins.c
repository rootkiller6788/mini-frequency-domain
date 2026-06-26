/**
 * example_dc_motor_margins.c — DC Motor Speed Control Margin Analysis
 *
 * Demonstrates gain and phase margin computation for a DC motor
 * speed control system, including:
 *   - Plant modeling as first-order + integrator
 *   - Frequency response evaluation
 *   - GM/PM computation
 *   - Lead compensator design for target PM
 *   - Margin quality assessment
 *
 * DC Motor Model:
 *   G(s) = K_m / (s(τ_m·s + 1))
 *   where K_m = motor gain, τ_m = mechanical time constant
 *
 * Reference:
 *   - Ogata (2010), Example 10-9
 *   - Franklin et al. (2019), §6.7 — DC motor speed control
 *
 * L6 Canonical System: DC motor speed control
 * L7 Application: Industrial motor drive
 * L8 Advanced: Robust margin analysis
 */

#include "gain_phase_margin.h"
#include "frequency_response.h"
#include "nyquist_margin.h"
#include "margin_optimization.h"
#include "robust_margins.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== DC Motor Speed Control — Margin Analysis ===\n\n");

    /* Plant: DC motor G(s) = K_m / (s(τ_m s + 1)) */
    double K_m  = 20.0;   /* Motor gain (rad/s/V) */
    double tau_m = 0.05;  /* Mechanical time constant (s) */

    /* Build transfer function */
    TransferFunction *G = tf_alloc(2, 0);
    tf_set_gain(G, K_m);
    tf_add_pole(G, 0.0, 0.0);       /* Integrator */
    tf_add_pole(G, -1.0 / tau_m, 0.0); /* Mechanical pole at -20 rad/s */

    printf("Plant: G(s) = %.1f / [s(%.3f s + 1)]\n", K_m, tau_m);
    printf("        = %.1f / [s(s + %.1f)]\n\n", K_m / tau_m, 1.0 / tau_m);

    /* Generate frequency grid */
    int n_freq = 500;
    double *omega = generate_frequency_grid(0.01, 1000.0, n_freq, GRID_LOGARITHMIC);

    /* Evaluate frequency response */
    FrequencyResponse *L_open = eval_frequency_response(G, omega, n_freq);

    /* Compute stability margins */
    StabilityMargins sm;
    compute_stability_margins(L_open, &sm);
    print_margins_report(&sm);

    MarginQuality mq = classify_margin_quality(sm.gm.gm_db, sm.pm.pm_deg);
    printf("\nMargin Quality: ");
    switch (mq) {
        case MARGIN_QUALITY_EXCELLENT: printf("EXCELLENT\n"); break;
        case MARGIN_QUALITY_GOOD:      printf("GOOD\n"); break;
        case MARGIN_QUALITY_ADEQUATE:  printf("ADEQUATE\n"); break;
        case MARGIN_QUALITY_MARGINAL:  printf("MARGINAL\n"); break;
        case MARGIN_QUALITY_POOR:      printf("POOR\n"); break;
        case MARGIN_QUALITY_UNSTABLE:  printf("UNSTABLE\n"); break;
    }

    /* Compute disk margin */
    DiskMargin dm;
    compute_symmetric_disk_margin(L_open, &dm);
    printf("\nDisk Margin:\n");
    printf("  Radius:        %.4f\n", dm.radius);
    printf("  Guaranteed GM: %.2f dB\n", dm.gm_up_db);
    printf("  Guaranteed PM: %.2f deg\n", dm.pm_deg);

    /* Lead compensator design to improve PM to 50° */
    printf("\n--- Lead Compensator Design (target PM = 50°) ---\n");
    LeadDesign ld;
    design_lead_for_pm(G, 50.0, &ld);

    printf("  Parameters: K=%.3f, α=%.2f, T=%.4f s\n", ld.K, ld.alpha, ld.T);
    printf("  Max phase lead: %.1f° at ω=%.2f rad/s\n",
           ld.phi_max_deg, ld.omega_max);

    /* Verify compensated system */
    TransferFunction *C_lead = tf_create_lead(ld.K, ld.alpha, ld.T);
    if (C_lead) {
        FrequencyResponse *C_resp = eval_frequency_response(C_lead, omega, n_freq);
        FrequencyResponse *L_comp = freq_response_series(L_open, C_resp);
        if (L_comp) {
            StabilityMargins sm_comp;
            compute_stability_margins(L_comp, &sm_comp);
            printf("\n  Compensated system margins:\n");
            printf("  GM = %.2f dB, PM = %.2f°, ω_c = %.2f rad/s\n",
                   sm_comp.gm.gm_db, sm_comp.pm.pm_deg,
                   sm_comp.pm.omega_gain_cross);
            freq_response_free(L_comp);
        }
        freq_response_free(C_resp);
        tf_free(C_lead);
    }

    /* Check against application specifications */
    printf("\n--- Application Specification Checks ---\n");
    printf("  Aerospace (primary): %s\n",
           check_aerospace_margins(&sm, 1) ? "PASS" : "FAIL");
    printf("  Automotive EPS:      %s\n",
           check_automotive_margins(&sm) ? "PASS" : "FAIL");
    printf("  Industrial (critical): %s\n",
           check_industrial_margins(&sm, 1) ? "PASS" : "FAIL");

    /* Bandwidth-margin tradeoff */
    printf("\n--- Bandwidth vs Margin Tradeoff ---\n");
    BandwidthMarginTradeoff bmt;
    compute_bandwidth_margin_tradeoff(G, &bmt);
    printf("  Max bandwidth (PM ≥ 0):   %.2f rad/s\n", bmt.max_bandwidth);
    printf("  Bandwidth at PM = 45°:    %.2f rad/s\n", bmt.bandwidth_at_45pm);

    bandwidth_margin_tradeoff_free(&bmt);
    freq_response_free(L_open);
    free(omega);
    tf_free(G);

    printf("\n=== Analysis Complete ===\n");
    return 0;
}
