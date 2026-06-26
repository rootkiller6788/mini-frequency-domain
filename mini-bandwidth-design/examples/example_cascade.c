/**
 * example_cascade.c — Cascade Control Bandwidth Allocation
 *
 * Demonstrates bandwidth allocation in a cascade control system:
 * position loop (outer) → velocity loop (inner).
 *
 * Classical cascade rule: ω_B_inner ≥ (3-5) · ω_B_outer.
 *
 * This example shows:
 *   1. Bandwidth allocation using geometric progression
 *   2. Effect of separation ratio on performance
 *   3. Controller design for each loop
 *
 * Reference:
 *   - Åström & Hägglund (2006), "Advanced PID Control", Ch.9
 *   - Skogestad & Postlethwaite (2005), Ch.10
 *   - Seborg, Edgar, Mellichamp (2011), Ch.16
 */
#include "bandwidth_spec.h"
#include "bandwidth_loop.h"
#include "bandwidth_limits.h"
#include "bandwidth_allocation.h"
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
    printf("║  Example 2: Cascade Control BW Allocation    ║\n");
    printf("╚══════════════════════════════════════════════╝\n\n");

    /* Two-loop cascade:
     *   Inner loop: current/torque (fast)
     *   Outer loop: position (slow)
     *
     * Typical plants:
     *   G_inner(s) = 1/(0.001s + 1)  — current loop (very fast)
     *   G_outer(s) = 1/(0.1s + 1)    — mechanical dynamics
     */

    TransferFunction *G_inner = tf_create_first_order(1.0, 0.001);
    TransferFunction *G_outer = tf_create_first_order(1.0, 0.1);

    const TransferFunction *plants[] = {G_inner, G_outer};
    CascadeConfig *config = cascade_create(2, plants, NULL);

    printf("Plant Models:\n");
    printf("  Inner (current):  G_i(s) = 1/(%.4fs + 1)\n", 0.001);
    printf("  Outer (position): G_o(s) = 1/(%.3fs + 1)\n\n", 0.1);

    /* Compute cascade separation ratio */
    double sep_ratio = cascade_separation_ratio(2.0, 1.5);
    printf("Recommended separation ratio: %.1f×\n", sep_ratio);

    /* Try different separation ratios */
    double ratios[] = {3.0, 5.0, 10.0};
    for (int r = 0; r < 3; r++) {
        printf("\n─── Separation Ratio = %.1f× ───\n", ratios[r]);

        /* Allocate bandwidth geometrically */
        /* Target outer loop BW = 10 rad/s (~1.6 Hz) */
        cascade_allocate_bandwidth_geometric(config, 10.0, ratios[r]);

        printf("  Outer loop target BW: %.1f rad/s\n", 10.0);
        printf("  Inner loop target BW: %.1f rad/s\n",
               config->loops[0].omega_B_target);
        printf("  Actual ratio: %.1f×\n",
               config->loops[0].omega_B_target / config->loops[1].omega_B_target);

        /* Time-domain implications */
        double ts_outer = bandwidth_to_settling_time(10.0, 0.7);
        double ts_inner = bandwidth_to_settling_time(
            config->loops[0].omega_B_target, 0.7);
        printf("  Outer settling time (est): %.3f s\n", ts_outer);
        printf("  Inner settling time (est): %.4f s\n", ts_inner);

        /* Check Nyquist for digital implementation */
        double fs_min = config->loops[0].omega_B_target / M_PI;
        printf("  Minimum sampling rate: %.0f Hz\n", fs_min);
    }

    /* Design controllers */
    printf("\n─── Controller Design (ratio=5) ───\n");
    cascade_allocate_bandwidth_geometric(config, 10.0, 5.0);
    cascade_design_controllers(config, 50.0);

    /* Verify stability */
    int stable = cascade_verify_stability(config);
    printf("Cascade stability: %s\n\n", stable ? "STABLE ✓" : "UNSTABLE ✗");

    /* Frequency response of the cascade */
    printf("Cascade Frequency Response:\n");
    printf("  ω [rad/s]  |T_outer|  Phase [deg]\n");
    printf("  ─────────  ────────  ───────────\n");
    for (int i = 0; i < 8; i++) {
        double omega = 1.0 * pow(10.0, (double)i / 7.0);
        double mag, phase;
        int loop_idx;
        cascade_frequency_response(config, omega, &mag, &phase, &loop_idx);
        printf("  %9.3f  %8.4f  %11.1f\n", omega, mag, phase);
    }

    /* Bandwidth budget for the cascade system */
    printf("\n─── Bandwidth Budget ───\n");
    BandwidthSpec bw_spec = bandwidth_spec_default();
    bw_spec.omega_B_max = 200.0; /* inner loop BW */
    BandwidthBudget budget = bandwidth_budget_create(&bw_spec);

    double weights[] = {0.4, 0.3, 0.2, 0.1};
    bandwidth_budget_allocate(&budget, weights);
    bandwidth_budget_print(&budget);

    /* Cleanup */
    cascade_free(config);
    tf_free(G_inner);
    tf_free(G_outer);

    printf("\n╔══════════════════════════════════════════════╗\n");
    printf("║  Cascade Bandwidth Allocation Complete        ║\n");
    printf("╚══════════════════════════════════════════════╝\n");

    return 0;
}