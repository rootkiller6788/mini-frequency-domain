/**
 * example_process_control.c — Process Control Nichols Chart Analysis
 *
 * L6 Canonical System: First-Order Plus Dead Time (FOPDT)
 *
 * Transfer function for a typical process:
 *   G(s) = K_p * exp(-θ s) / (τ s + 1)
 *
 * where:
 *   K_p = process gain
 *   τ   = time constant
 *   θ   = dead time (transport delay)
 *
 * L6 Problem:
 *   Analyze how dead time affects the Nichols chart and stability.
 *   Dead time adds phase lag without changing magnitude, pushing
 *   the Nichols curve leftward toward the critical region.
 *
 * L7 Application: Process control is ubiquitous in chemical plants,
 *   refineries (ISO standard), pharmaceutical manufacturing,
 *   and food processing (supplier chain control).
 *
 * This example uses the Pade approximation for dead time:
 *   exp(-θs) ≈ (1 - θs/2) / (1 + θs/2)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/nichols_chart.h"
#include "../include/nichols_m_circles.h"
#include "../include/nichols_n_circles.h"
#include "../include/nichols_freq_analysis.h"
#include "../include/nichols_performance.h"

/**
 * Build the Pade-approximated denominator for dead time.
 *
 * exp(-θs) approximated by exp(-θs) ≈ (1 - θs/2)/(1 + θs/2).
 * Combined with G(s) = Kp/(τs+1), the total:
 *   L(s) = Kp * (1 - θs/2) / ((τs+1)*(1 + θs/2))
 *
 * For controller gain Kc:
 *   L(s) = Kc * Kp * (1 - θs/2) / ((τs+1)*(1 + θs/2))
 */
static void build_fopdt_tf(double Kp, double tau, double theta,
                            double *num, size_t *num_order,
                            double *den, size_t *den_order)
{
    /* Numerator: Kp*(1 - θs/2) = Kp - (Kp*θ/2)*s */
    num[0] = Kp;
    num[1] = -Kp * theta / 2.0;
    *num_order = 2;  /* coefficients b0 + b1*s */

    /* Denominator: (τs+1)*(1 + θs/2) = 1 + (τ+θ/2)s + (τθ/2)s² */
    den[0] = 1.0;
    den[1] = tau + theta / 2.0;
    den[2] = tau * theta / 2.0;
    *den_order = 3;  /* coefficients a0 + a1*s + a2*s² */
}

int main(void)
{
    printf("================================================================\n");
    printf("  Nichols Chart — Process Control with Dead Time\n");
    printf("================================================================\n\n");

    /* ── System: FOPDT ──
     *   Kp = 1.0  (process gain)
     *   τ  = 5.0  (time constant, seconds)
     *   θ  = varies (dead time, seconds)
     */
    double Kp   = 1.0;
    double tau  = 5.0;

    double dead_times[] = {0.0, 0.5, 1.0, 2.0, 3.0};
    size_t n_trials = sizeof(dead_times) / sizeof(dead_times[0]);

    printf("  Process: G(s) = %.1f * exp(-θs) / (%.1f s + 1)\n", Kp, tau);
    printf("  Dead time θ varied: 0.0, 0.5, 1.0, 2.0, 3.0 sec\n\n");

    printf("  %-12s  %-10s  %-10s  %-12s  %-10s\n",
           "Dead time", "PM(°)", "GM(dB)", "ω_c(rad/s)", "Mr(dB)");
    printf("  %-12s  %-10s  %-10s  %-12s  %-10s\n",
           "---------", "--------", "---------", "---------", "--------");

    /* For each dead time, analyze with Kc = 1.0 */
    for (size_t t = 0; t < n_trials; t++) {
        double theta = dead_times[t];

        /* Build transfer function */
        double num[3] = {0};
        double den[4] = {0};
        size_t num_order = 0, den_order = 0;
        build_fopdt_tf(Kp, tau, theta, num, &num_order, den, &den_order);

        double omega[200];
        frequency_sweep_logspace(0.01, 10.0, 200, omega);

        NicholsTrace *trace = nichols_trace_create(256);
        nichols_trace_from_tf(trace, num, num_order - 1, den, den_order - 1,
                              omega, 200);
        nichols_trace_compute_closed_loop(trace);

        NicholsMargins margins = nichols_compute_margins(trace);
        NicholsPerformance perf = nichols_compute_performance(trace);

        printf("  θ=%-9.1f  %-10s  %-10s  %-12s  %-10s\n",
               theta,
               margins.phase_margin_valid
                   ? "" : "∞",
               margins.gain_margin_valid
                   ? "" : "∞",
               !isnan(perf.gain_crossover)
                   ? "" : "N/A",
               !isnan(perf.resonance_peak_db)
                   ? "" : "N/A");

        nichols_trace_destroy(trace);
    }

    /* ── Detailed analysis with dead time ── */
    printf("\n================================================================\n");
    printf("  Detailed FOPDT Analysis (θ = 1.0 sec, Kc varied)\n");
    printf("================================================================\n\n");

    double theta = 1.0;
    printf("  Nichols Trace — L(s) = Kc * exp(-1.0s) / (5.0s + 1)\n\n");
    printf("  %-8s  %-8s  %-8s  %-8s  %-8s  %-8s\n",
           "Kc", "PM(°)", "GM(dB)", "ω_c", "ω_b", "Mp(%)");
    printf("  %-8s  %-8s  %-8s  %-8s  %-8s  %-8s\n",
           "------", "------", "------", "------", "------", "------");

    for (double Kc = 0.5; Kc <= 5.0; Kc += 0.5) {
        /* Build TF with controller gain */
        double num[3] = {Kc * Kp, -Kc * Kp * theta / 2.0, 0};
        /* Denominator is same */
        double den[4] = {1.0, tau + theta/2.0, tau*theta/2.0, 0};
        size_t num_order = 2;
        size_t den_order = 3;

        double omega[200];
        frequency_sweep_logspace(0.01, 10.0, 200, omega);

        NicholsTrace *trace = nichols_trace_create(256);
        nichols_trace_from_tf(trace, num, num_order - 1, den, den_order - 1,
                              omega, 200);

        NicholsMargins margins = nichols_compute_margins(trace);
        NicholsPerformance perf = nichols_compute_performance(trace);

        /* Format the output */
        char pm_str[16], gm_str[16], wc_str[16], wb_str[16], mp_str[16];

        if (margins.phase_margin_valid)
            snprintf(pm_str, sizeof(pm_str), "%.1f", margins.phase_margin_deg);
        else
            snprintf(pm_str, sizeof(pm_str), "∞");

        if (margins.gain_margin_valid)
            snprintf(gm_str, sizeof(gm_str), "%.1f", margins.gain_margin_db);
        else
            snprintf(gm_str, sizeof(gm_str), "∞");

        if (!isnan(perf.gain_crossover))
            snprintf(wc_str, sizeof(wc_str), "%.3f", perf.gain_crossover);
        else
            snprintf(wc_str, sizeof(wc_str), "N/A");

        if (!isnan(perf.bandwidth))
            snprintf(wb_str, sizeof(wb_str), "%.3f", perf.bandwidth);
        else
            snprintf(wb_str, sizeof(wb_str), "N/A");

        if (!isnan(perf.estimated_overshoot_pct))
            snprintf(mp_str, sizeof(mp_str), "%.1f", perf.estimated_overshoot_pct);
        else
            snprintf(mp_str, sizeof(mp_str), "N/A");

        printf("  %-8.1f  %-8s  %-8s  %-8s  %-8s  %-8s\n",
               Kc, pm_str, gm_str, wc_str, wb_str, mp_str);

        nichols_trace_destroy(trace);
    }

    printf("\n  --- Key Observation ---\n");
    printf("  Dead time θ adds phase lag: ∠exp(-jωθ) = -ωθ (rad)\n");
    printf("  This shifts the Nichols curve LEFT, toward the critical\n");
    printf("  point (-180°, 0 dB), reducing stability margins.\n");
    printf("  On the Nichols chart, this means the curve enters\n");
    printf("  higher M-circle regions → larger resonance peak.\n");

    printf("\n================================================================\n");
    printf("  Process control analysis complete.\n");
    printf("  Use M-circles to determine acceptable dead time.\n");
    printf("================================================================\n");

    return 0;
}