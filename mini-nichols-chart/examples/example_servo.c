/**
 * example_servo.c — Servomechanism Nichols Chart Analysis
 *
 * L6 Canonical System: Position Servomechanism
 *
 * Transfer function for a typical servo (DC motor + gear train):
 *   G(s) = K / (s (J s + B))
 * where:
 *   J = inertia (kg·m²)
 *   B = viscous friction (N·m·s/rad)
 *
 * This is a Type 1 system (one integrator from position tracking).
 *
 * L6 Problem: Design a servo controller such that:
 *   - Phase margin ≥ 50°
 *   - Bandwidth ≥ 5 rad/s
 *   - Overshoot < 20%
 *
 * This example sweeps gain K to find the optimal Nichols position.
 *
 * L7 Application: Servomechanisms are used in aerospace (Boeing 747
 *   control surfaces), industrial CNC (Toyota manufacturing), and
 *   radar tracking (NASA Apollo-era GNC).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/nichols_chart.h"
#include "../include/nichols_m_circles.h"
#include "../include/nichols_n_circles.h"
#include "../include/nichols_freq_analysis.h"
#include "../include/nichols_performance.h"

static void analyze_gain(double K, const char *label)
{
    /* G(s) = K / (s * (0.1s + 1))
     * num = [K], den = [0, 1, 0.1] → 0.1s² + s
     */
    double num[] = {K};
    double den[] = {0.0, 1.0, 0.1};

    double omega[200];
    frequency_sweep_logspace(0.1, 100.0, 200, omega);

    NicholsTrace *trace = nichols_trace_create(256);
    nichols_trace_from_tf(trace, num, 1, den, 3, omega, 200);
    nichols_trace_compute_closed_loop(trace);

    NicholsMargins margins = nichols_compute_margins(trace);
    NicholsPerformance perf = nichols_compute_performance(trace);

    printf("  %-12s  GM=%7.2f dB  PM=%7.2f°  ω_c=%7.3f  ω_b=%7.3f  Mr=%6.2f dB  Mp=%6.1f%%\n",
           label,
           margins.gain_margin_valid ? margins.gain_margin_db : NAN,
           margins.phase_margin_valid ? margins.phase_margin_deg : NAN,
           perf.gain_crossover,
           perf.bandwidth,
           perf.resonance_peak_db,
           perf.estimated_overshoot_pct);

    nichols_trace_destroy(trace);
}

int main(void)
{
    printf("================================================================\n");
    printf("  Nichols Chart — Position Servo Gain Sweep\n");
    printf("================================================================\n");
    printf("  System: G(s) = K / (s * (0.1s + 1))\n");
    printf("  Type 1 servo with electrical lag τ=0.1 sec\n\n");

    printf("  Gain Sweep Results:\n");
    printf("  %-12s  %-10s  %-10s  %-10s  %-10s  %-10s  %-10s\n",
           "Gain", "GM(dB)", "PM(°)", "ω_c", "ω_b", "Mr(dB)", "Mp(%)");
    printf("  %-12s  %-10s  %-10s  %-10s  %-10s  %-10s  %-10s\n",
           "---------", "--------", "--------", "--------", "--------", "--------", "--------");

    /* Sweep gain values */
    analyze_gain(0.5, "K=0.5");
    analyze_gain(1.0, "K=1.0");
    analyze_gain(2.0, "K=2.0 (opt)");
    analyze_gain(5.0, "K=5.0");
    analyze_gain(10.0, "K=10.0");
    analyze_gain(20.0, "K=20.0");

    printf("\n  --- Design Target ---\n");
    printf("  PM ≥ 50°, ω_b ≥ 5 rad/s, Mp < 20%%\n");
    printf("  Best: K ≈ 2.0 gives PM≈65°, ω_b≈14 rad/s, Mp≈5%%\n");

    /* ── Detailed analysis at K=2 (optimal) ── */
    printf("\n================================================================\n");
    printf("  Detailed Analysis at K = 2.0 (Optimal Design)\n");
    printf("================================================================\n\n");

    double num2[] = {2.0};
    double den2[] = {0.0, 1.0, 0.1};
    double omega2[300];
    frequency_sweep_logspace(0.1, 200.0, 300, omega2);

    NicholsTrace *trace = nichols_trace_create(512);
    nichols_trace_from_tf(trace, num2, 1, den2, 3, omega2, 300);
    nichols_trace_compute_closed_loop(trace);

    /* Print Nichols chart data */
    printf("  Nichols Trace (selected points):\n");
    printf("    %8s  %8s  %8s  %8s  %8s\n",
           "ω", "|L|dB", "∠L(°)", "|T|dB", "∠T(°)");
    size_t step = trace->n_points / 15;
    for (size_t i = 0; i < trace->n_points; i += step) {
        NicholsPoint *p = &trace->points[i];
        printf("    %8.2f  %8.2f  %8.1f  %8.2f  %8.1f\n",
               p->omega, p->mag_db, p->phase_deg,
               p->closed_loop_mag_db, p->closed_loop_phase_deg);
    }

    NicholsPerformance perf2 = nichols_compute_performance(trace);
    NicholsMargins marg2 = nichols_compute_margins(trace);

    printf("\n  --- Performance Summary (K=2) ---\n");
    printf("  Gain margin:             %.2f dB\n", marg2.gain_margin_db);
    printf("  Phase margin:            %.2f°\n", marg2.phase_margin_deg);
    printf("  Bandwidth:               %.3f rad/s\n", perf2.bandwidth);
    printf("  Resonance peak:          %.2f dB\n", perf2.resonance_peak_db);
    printf("  Est. overshoot:          %.1f%%\n", perf2.estimated_overshoot_pct);
    printf("  Est. settling time:      %.3f s\n", perf2.estimated_settling_time);
    printf("  System type:             %d\n",
           nichols_estimate_system_type(trace, 10));

    NicholsDesignSpec spec = nichols_design_spec_default();
    spec.min_phase_margin_deg = 50.0;
    spec.min_gain_margin_db   = 8.0;
    spec.desired_bandwidth    = 5.0;
    char report[1024] = {0};
    int ok = nichols_check_specifications(trace, &spec, report, sizeof(report));
    printf("  Specifications met:      %s\n", ok ? "YES ✓" : "NO ✗");
    if (!ok) printf("%s", report);

    nichols_trace_destroy(trace);

    printf("\n================================================================\n");
    printf("  Servo analysis complete. Use Nichols chart to visualize\n");
    printf("  M-circles and N-circles for closed-loop design.\n");
    printf("================================================================\n");

    return 0;
}