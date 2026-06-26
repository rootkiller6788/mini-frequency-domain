/**
 * example_waterbed.c — Waterbed Effect & Bandwidth Trade-offs
 *
 * Demonstrates the fundamental bandwidth-sensitivity trade-off
 * formalized by the Bode Sensitivity Integral (Bode, 1945).
 *
 * Key insight: ∫₀^∞ ln|S(jω)| dω = 0 (for stable systems).
 * → Reducing sensitivity in one frequency band forces an increase
 *   elsewhere — the "waterbed effect."
 *
 * This example:
 *   1. Designs compensators for different bandwidth targets
 *   2. Computes and compares sensitivity functions
 *   3. Visualizes the waterbed trade-off numerically
 *   4. Shows the effect of RHP zero on achievable bandwidth
 *
 * Reference:
 *   - Bode, H.W. (1945), Ch.16-18
 *   - Doyle, Francis, Tannenbaum (1992), Ch.6
 *   - Freudenberg & Looze (1985), IEEE TAC 30(6):555-565
 *   - Stein, G. (2003), "Respect the Unstable"
 */
#include "bandwidth_spec.h"
#include "bandwidth_loop.h"
#include "bandwidth_limits.h"
#include "bandwidth_optimization.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void)
{
    printf("╔══════════════════════════════════════════════╗\n");
    printf("║  Example 3: Waterbed Effect & BW Trade-offs  ║\n");
    printf("╚══════════════════════════════════════════════╝\n\n");

    /* Part 1: Bode Integral on a simple system
     * L(s) = ω_c/s (pure integrator)
     * T(s) = ω_c/(s+ω_c) → first-order closed-loop
     * S(s) = s/(s+ω_c) = 1 - T(s)
     *
     * At low frequencies: |S| ≈ ω/ω_c → ln|S| < 0
     * At high frequencies: |S| ≈ 1 → ln|S| ≈ 0
     * The Bode integral: ∫₀^∞ ln|S(jω)| dω = 0
     *                   (for stable L with 2-pole roll-off)
     */

    printf("─── Part 1: Bode Integral Verification ───\n");

    /* Create L(s) = 10/s → second-order roll-off needed for convergence */
    /* Wrap integrator with additional pole: L(s) = 10/[s(s/100+1)] */
    double p[] = {0.0, -100.0};
    TransferFunction *L = tf_create(NULL, 0, p, 2, 1000.0);

    printf("Loop: L(s) = 1000 / [s·(s+100)] (type-1, 2-pole roll-off)\n\n");

    /* Compute Bode integral numerically */
    double integral = bode_sensitivity_integral(L, 0.01, 1000.0, 1000);
    printf("Bode integral (numerical): %.6f\n", integral);
    printf("Theoretical (no RHP poles): 0.0\n");
    printf("Error: %.6f\n\n", fabs(integral));

    /* Show sensitivity at key frequencies */
    printf("Sensitivity |S(jω)| at key frequencies:\n");
    printf("  ω [rad/s]    |S|        ln|S|      Interpretation\n");
    printf("  ─────────    ───        ─────      ──────────────\n");

    double test_freqs[] = {0.01, 0.1, 1.0, 5.0, 10.0, 20.0, 50.0, 100.0, 500.0};
    for (int i = 0; i < 9; i++) {
        double w = test_freqs[i];
        FrequencyResponse L_resp = tf_evaluate(L, w);
        double denom2 = (1.0+L_resp.real_part)*(1.0+L_resp.real_part)
                       + L_resp.imag_part*L_resp.imag_part;
        double S_mag = sqrt(1.0 / (denom2 + 1e-30));
        double ln_S = log(S_mag);
        const char *interp = ln_S < -0.1 ? "disturbance reduction" :
                              ln_S > 0.1 ? "amplification region" :
                              "transition / 0dB";
        printf("  %9.3f    %7.4f    %8.4f    %s\n", w, S_mag, ln_S, interp);
    }

    /* Part 2: Waterbed trade-off visualization */
    printf("\n─── Part 2: Waterbed Trade-off ───\n");

    /* Design three compensators with increasing bandwidth */
    double target_bws[] = {5.0, 15.0, 30.0};
    /* Use a second-order plant: G(s) = 1/(s² + 2s + 1) */
    TransferFunction *G = tf_create_second_order(1.0, 1.0, 1.0);

    printf("Plant: G(s) = 1/(s² + 2s + 1)\n");
    printf("\nDesigning for increasing bandwidth targets:\n\n");

    for (int k = 0; k < 3; k++) {
        BandwidthSpec spec = bandwidth_spec_default();
        spec.omega_B_target = target_bws[k];
        spec.phase_margin_min = 45.0;

        BwOptimProblem problem;
        memset(&problem, 0, sizeof(problem));
        problem.G = G;
        problem.spec = spec;
        problem.omega_B_initial = target_bws[k];
        problem.tol = 1e-4;
        problem.max_iters = 50;
        problem.constrain_phase_margin = 1;
        problem.constrain_Ms = 1;

        BwOptimResult result = bandwidth_optimize_lead(&problem);

        if (result.converged && result.C_opt) {
            TransferFunction *L_des = tf_series(G, result.C_opt);
            double Ms = compute_Ms_max(L_des, 0.1, 1000.0, 500);
            double Mt = compute_Mt_max(L_des, 0.1, 1000.0, 500);

            printf("Target BW = %.1f rad/s:\n", target_bws[k]);
            printf("  Achieved BW: %.2f rad/s\n", result.omega_B_opt);
            printf("  Phase margin: %.1f deg\n", result.phase_margin);
            printf("  Ms (sensitivity peak): %.3f\n", Ms);
            printf("  Mt (comp. sensitivity peak): %.3f\n", Mt);

            /* Waterbed: estimate bandwidth-sensitivity trade-off */
            double wb_Ms = waterbed_peak_estimate(
                20.0 * log10(result.omega_B_opt / 1.0),
                1.0, result.omega_B_opt);
            printf("  Waterbed Ms estimate: %.3f\n\n", wb_Ms);

            tf_free(L_des);
        }
        bw_optim_result_free(&result);
    }

    /* Part 3: RHP Zero Limitation */
    printf("─── Part 3: RHP Zero Bandwidth Limitation ───\n");

    double rhp_zero = 10.0;
    printf("Plant with RHP zero at s = %.1f\n", rhp_zero);
    printf("Maximum achievable bandwidth:\n");

    for (int i = 0; i < 5; i++) {
        double Ms_req = 1.2 + i * 0.4; /* 1.2, 1.6, 2.0, 2.4, 2.8 */
        double max_bw = rhp_zero_bandwidth_limit(rhp_zero, Ms_req);
        printf("  M_s ≤ %.1f: ω_B ≤ %.2f rad/s\n", Ms_req, max_bw);
    }

    /* Conflict index: RHP pole + RHP zero */
    printf("\nRHP pole-zero conflict analysis:\n");
    printf("  p=0.5, z=10.0: d = %.3f → %s\n",
           rhp_pole_zero_conflict_index(0.5, 10.0),
           rhp_pole_zero_conflict_index(0.5, 10.0) < 0.25 ? "FEASIBLE" :
           rhp_pole_zero_conflict_index(0.5, 10.0) < 1.0 ? "DIFFICULT" : "INFEASIBLE");
    printf("  p=3.0, z=5.0:  d = %.3f → %s\n",
           rhp_pole_zero_conflict_index(3.0, 5.0),
           rhp_pole_zero_conflict_index(3.0, 5.0) < 0.25 ? "FEASIBLE" :
           rhp_pole_zero_conflict_index(3.0, 5.0) < 1.0 ? "DIFFICULT" : "INFEASIBLE");
    printf("  p=8.0, z=5.0:  d = %.3f → %s\n",
           rhp_pole_zero_conflict_index(8.0, 5.0),
           rhp_pole_zero_conflict_index(8.0, 5.0) < 0.25 ? "FEASIBLE" :
           rhp_pole_zero_conflict_index(8.0, 5.0) < 1.0 ? "DIFFICULT" : "INFEASIBLE");

    /* Part 4: Delay limitation */
    printf("\n─── Part 4: Time Delay Bandwidth Limitation ───\n");
    double delay = 0.02; /* 20 ms */
    printf("Time delay τ = %.3f s\n", delay);
    printf("Maximum bandwidth for various phase margins:\n");

    double pm_vals[] = {30.0, 45.0, 60.0, 75.0};
    for (int i = 0; i < 4; i++) {
        double max_bw = delay_bandwidth_limit(delay, pm_vals[i] * M_PI / 180.0);
        printf("  PM ≥ %.0f deg: ω_B ≤ %.1f rad/s (%.1f Hz)\n",
               pm_vals[i], max_bw, max_bw / (2.0 * M_PI));
    }

    /* Cleanup */
    tf_free(L);
    tf_free(G);

    printf("\n╔══════════════════════════════════════════════╗\n");
    printf("║  Waterbed & Limits Analysis Complete          ║\n");
    printf("╚══════════════════════════════════════════════╝\n");

    return 0;
}