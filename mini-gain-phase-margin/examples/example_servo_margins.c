/**
 * example_servo_margins.c — Servo Position Control Margin Tuning
 *
 * Demonstrates margin-based tuning of a servo position control
 * system with flexible transmission, including:
 *   - Non-minimum-phase plant analysis
 *   - Conditional stability detection
 *   - Lead-lag compensator for simultaneous GM/PM improvement
 *   - Nyquist-based margin verification
 *   - Nichols chart margin analysis
 *
 * Servo Model:
 *   G(s) = K / [s(τ₁s+1)(τ₂s+1)]
 *   where τ₂ > τ₁, creating a conditionally stable situation
 *   at high gains
 *
 * Reference:
 *   - Franklin et al. (2019), §6.8 — Servo design example
 *   - Ogata (2010), Example 10-10
 *
 * L6 Canonical System: Servo position control
 * L7 Application: CNC / robotics joint control
 */
#include "gain_phase_margin.h"
#include "frequency_response.h"
#include "nyquist_margin.h"
#include "bode_stability.h"
#include "margin_optimization.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Servo Position Control — Margin Tuning ===\n\n");

    /* Plant: Servo G(s) = 50 / [s(0.1s+1)(0.02s+1)] */
    TransferFunction *G = tf_alloc(3, 0);
    tf_set_gain(G, 50.0);
    tf_add_pole(G, 0.0, 0.0);    /* Integrator */
    tf_add_pole(G, -10.0, 0.0);   /* τ₁ = 0.1s → pole at -10 */
    tf_add_pole(G, -50.0, 0.0);   /* τ₂ = 0.02s → pole at -50 */

    printf("Plant: G(s) = 50 / [s(0.1s+1)(0.02s+1)]\n");
    printf("Poles: s = 0, -10, -50\n\n");

    int n_freq = 500;
    double *omega = generate_frequency_grid(0.01, 1000.0, n_freq, GRID_LOGARITHMIC);
    FrequencyResponse *L = eval_frequency_response(G, omega, n_freq);

    /* Stability margins */
    StabilityMargins sm;
    compute_stability_margins(L, &sm);
    print_margins_report(&sm);

    /* Bode stability criterion */
    printf("\n--- Bode Stability Analysis ---\n");
    BodeStability bs;
    apply_bode_stability_criterion(L, 1, 0, &bs);
    printf("  Verdict: %s\n", bs.verdict);
    printf("  Conditional: %s\n", bs.is_conditional ? "YES" : "NO");
    printf("  Gain crossings: %d, Phase crossings: %d\n",
           bs.n_gain_crossings, bs.n_phase_crossings);

    /* Nyquist analysis */
    printf("\n--- Nyquist Stability Analysis ---\n");
    NyquistAnalysis na;
    analyze_nyquist_stability(L, 0, &na);
    printf("  Encirclements: %d\n", na.encirclements);
    printf("  Vector margin: %.4f\n", na.vector_margin);
    printf("  Result: %s\n",
           na.result == NYQUIST_STABLE ? "STABLE" :
           na.result == NYQUIST_UNSTABLE ? "UNSTABLE" :
           na.result == NYQUIST_MARGINAL ? "MARGINAL" : "UNDEFINED");

    /* Nichols analysis */
    printf("\n--- Nichols Chart Analysis ---\n");
    NicholsMargin nm;
    compute_nichols_margin(L, &nm);
    printf("  Nichols GM:  %.2f dB\n", nm.gm_db);
    printf("  Nichols PM:  %.2f°\n", nm.pm_deg);
    printf("  M-peak:      %.2f dB at ω = %.2f rad/s\n",
           nm.m_peak_db, nm.omega_m_peak);
    printf("  3 dB envelope: %s\n", nm.within_3dB_envelope ? "PASS" : "FAIL");
    printf("  6 dB envelope: %s\n", nm.within_6dB_envelope ? "PASS" : "FAIL");

    /* Lead-lag compensator design */
    printf("\n--- Lead-Lag Compensator Design ---\n");
    printf("Target: PM ≥ 45°, GM ≥ 10 dB\n");

    LeadLagDesign lld;
    design_leadlag_for_margins(G, 45.0, 10.0, &lld);

    printf("  Lead: α=%.2f, T_lead=%.4f, φ_max=%.1f°\n",
           lld.alpha, lld.T_lead, lld.phi_max_deg);
    printf("  Lag:  β=%.2f, T_lag=%.4f, boost=%.1f dB\n",
           lld.beta, lld.T_lag, lld.low_freq_boost_db);

    /* Verify compensated */
    TransferFunction *C_lead = tf_create_lead(1.0, lld.alpha, lld.T_lead);
    TransferFunction *C_lag  = tf_create_lag(1.0, lld.beta, lld.T_lag);
    if (C_lead && C_lag) {
        FrequencyResponse *C_lead_resp = eval_frequency_response(C_lead, omega, n_freq);
        FrequencyResponse *C_lag_resp  = eval_frequency_response(C_lag, omega, n_freq);
        if (C_lead_resp && C_lag_resp) {
            FrequencyResponse *C_ll = freq_response_series(C_lead_resp, C_lag_resp);
            /* Scale gain */
            for (int i = 0; i < n_freq; i++) {
                C_ll->real_part[i] *= lld.K;
                C_ll->imag_part[i] *= lld.K;
                C_ll->magnitude[i] *= fabs(lld.K);
            }
            FrequencyResponse *L_comp = freq_response_series(L, C_ll);
            if (L_comp) {
                StabilityMargins sm_comp;
                compute_stability_margins(L_comp, &sm_comp);
                printf("\n  Compensated margins:\n");
                printf("  Achieved PM = %.2f°\n", sm_comp.pm.pm_deg);
                printf("  Achieved GM = %.2f dB\n", sm_comp.gm.gm_db);
                printf("  Crossover   = %.2f rad/s\n", sm_comp.pm.omega_gain_cross);
                printf("  Delay margin = %.6f s\n", sm_comp.pm.delay_margin);
                freq_response_free(L_comp);
            }
            freq_response_free(C_ll);
        }
        freq_response_free(C_lead_resp);
        freq_response_free(C_lag_resp);
    }
    tf_free(C_lead);
    tf_free(C_lag);

    /* Gain-phase relation at crossover */
    if (sm.pm.omega_gain_cross > 0) {
        printf("\n--- Gain-Phase Relation at ω_c = %.2f ---\n",
               sm.pm.omega_gain_cross);
        GainPhaseRelation gpr;
        analyze_gain_phase_relation(L, sm.pm.omega_gain_cross, &gpr);
        printf("  Local slope:   %.1f dB/dec\n", gpr.slope_at_cross);
        printf("  Predicted ∠L:  %.1f°\n", gpr.predicted_phase);
        printf("  Actual ∠L:     %.1f°\n", gpr.actual_phase);
        printf("  Discrepancy:   %.1f°\n", gpr.phase_discrepancy);
        printf("  PM from slope: %.1f°\n", gpr.pm_from_slope);
        printf("  PM actual:     %.1f°\n", gpr.pm_actual);
    }

    /* Parameter sensitivity */
    printf("\n--- Margin Sensitivity Analysis ---\n");
    int p_type, p_idx;
    double sensitivity_val;
    find_most_sensitive_parameter(G, &p_type, &p_idx, &sensitivity_val);
    printf("  Most sensitive parameter: ");
    if (p_type < 0) printf("Gain\n");
    else if (p_type == 1) printf("Pole %d (at %.1f)\n", p_idx,
                                  G->poles_real[p_idx]);
    else printf("Zero %d (at %.1f)\n", p_idx,
                G->zeros_real[p_idx]);
    printf("  Sensitivity magnitude: %.2f\n", sensitivity_val);

    /* Cleanup */
    bode_stability_free(&bs);
    nyquist_analysis_free(&na);
    freq_response_free(L);
    free(omega);
    tf_free(G);

    printf("\n=== Servo Margin Analysis Complete ===\n");
    return 0;
}
