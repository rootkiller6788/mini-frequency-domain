/**
 * example_dc_motor.c — DC Motor Nichols Chart Analysis
 *
 * L6 Canonical System: DC Motor
 *
 * Transfer function (armature-controlled):
 *   G(s) = K / (s(L_a s + R_a)(J s + B) + K²)
 *
 * Simplified first-order model:
 *   G(s) = K_m / (τ s + 1)   where τ = J/B is mechanical time constant
 *
 * This example demonstrates:
 *   1. Building the Nichols trace from the DC motor transfer function
 *   2. Computing closed-loop performance metrics
 *   3. Evaluating stability margins
 *   4. Testing different gain values via the Nichols chart
 *
 * L7 Application: DC motors are used in servo actuators, robotics,
 *   industrial positioning systems (Bass, Toyota, ISO).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/nichols_chart.h"
#include "../include/nichols_m_circles.h"
#include "../include/nichols_n_circles.h"
#include "../include/nichols_freq_analysis.h"
#include "../include/nichols_performance.h"

int main(void)
{
    printf("==============================================================\n");
    printf("  Nichols Chart Analysis — DC Motor Servo Control\n");
    printf("==============================================================\n\n");

    /* ─────────────────────────────────────────────────────────────
     * System: DC Motor
     *
     * Parameters:
     *   K_m = 50        — motor gain constant (rad/s/V)
     *   τ   = 0.05 sec  — electrical time constant
     *   τ_m = 0.5 sec   — mechanical time constant
     *
     * Open-loop (with gain K):
     *   L(s) = K * 50 / ((0.05s+1)*(0.5s+1))
     *        = 50K / (0.025s² + 0.55s + 1)
     * ──────────────────────────────────────────────────────────── */

    /* Transfer function coefficients for L(s) with K=1:
     * num = [50]
     * den = [1, 0.55, 0.025]  → 0.025s² + 0.55s + 1
     */
    double K_gain = 1.0;
    double num[] = {50.0 * K_gain};
    double den[] = {1.0, 0.55, 0.025};

    /* Frequency sweep: 0.1 to 100 rad/s, 200 points */
    double omega[200];
    frequency_sweep_logspace(0.1, 100.0, 200, omega);

    /* Build Nichols trace */
    NicholsTrace *trace = nichols_trace_create(256);
    size_t n = nichols_trace_from_tf(trace, num, 1, den, 3, omega, 200);
    printf("DC Motor: %zu frequency points evaluated\n\n", n);

    /* Compute closed-loop response */
    nichols_trace_compute_closed_loop(trace);

    /* ── Nichols Chart Data ── */
    printf("--- Nichols Trace (first 5 points) ---\n");
    printf("  ω(rad/s)  |L|(dB)  ∠L(°)  |T|(dB)  ∠T(°)\n");
    printf("  --------  -------  ------  -------  -----\n");
    for (size_t i = 0; i < 5 && i < trace->n_points; i++) {
        NicholsPoint *p = &trace->points[i];
        printf("  %8.3f  %7.2f  %6.1f  %7.2f  %6.1f\n",
               p->omega, p->mag_db, p->phase_deg,
               p->closed_loop_mag_db, p->closed_loop_phase_deg);
    }

    /* ── Stability Margins ── */
    NicholsMargins margins = nichols_compute_margins(trace);
    printf("\n--- Stability Margins ---\n");
    if (margins.gain_margin_valid) {
        printf("  Gain margin (GM):       %.2f dB at ω=%.3f rad/s\n",
               margins.gain_margin_db, margins.phase_crossover_freq);
    } else {
        printf("  Gain margin:            ∞ (no phase crossover)\n");
    }
    if (margins.phase_margin_valid) {
        printf("  Phase margin (PM):      %.2f° at ω=%.3f rad/s\n",
               margins.phase_margin_deg, margins.gain_crossover_freq);
    } else {
        printf("  Phase margin:           ∞ (no gain crossover)\n");
    }

    /* ── Performance Metrics ── */
    NicholsPerformance perf = nichols_compute_performance(trace);
    printf("\n--- Closed-Loop Performance ---\n");
    printf("  DC gain:                %.2f dB\n", perf.dc_gain_db);
    printf("  Steady-state error:     %.2f%%\n", perf.steady_state_error_pct);
    printf("  Resonance peak (Mr):    %.2f dB (%.3f linear)\n",
           perf.resonance_peak_db, perf.resonance_peak_linear);
    printf("  Resonance frequency:    %.3f rad/s\n", perf.resonance_freq);
    printf("  -3 dB Bandwidth:        %.3f rad/s\n", perf.bandwidth);
    printf("  Gain crossover (ω_c):   %.3f rad/s\n", perf.gain_crossover);
    printf("  Est. overshoot:         %.1f%%\n", perf.estimated_overshoot_pct);
    printf("  Est. settling time:     %.3f sec\n", perf.estimated_settling_time);
    printf("  Adequately damped:      %s\n",
           nichols_is_adequately_damped(&perf) ? "YES" : "NO");

    /* ── Check Design Specifications ── */
    NicholsDesignSpec spec = nichols_design_spec_default();
    char report[1024] = {0};
    int spec_ok = nichols_check_specifications(trace, &spec, report, sizeof(report));
    printf("\n--- Design Specification Check ---\n");
    if (spec_ok) {
        printf("  ALL SPECIFICATIONS MET ✓\n");
    } else {
        printf("%s", report);
    }

    /* ── Vector Margin ── */
    double vm = nichols_vector_margin(trace);
    printf("\n--- Robustness ---\n");
    printf("  Vector margin:          %.3f (min |1+L|)\n", vm);
    printf("  Recommended:            VM > 0.5\n");

    nichols_trace_destroy(trace);

    printf("\n==============================================================\n");
    printf("  Analysis complete. Modify gain K for design iterations.\n");
    printf("==============================================================\n");

    return 0;
}