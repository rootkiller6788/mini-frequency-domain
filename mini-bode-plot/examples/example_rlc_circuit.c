/**
 * example_rlc_circuit.c — RLC Circuit Bode Plot Analysis
 *
 * Demonstrates frequency-domain analysis of RLC circuits:
 *   Low-pass: G(s) = 1 / (LCs² + RCs + 1)
 *   Band-pass: G(s) = RCs / (LCs² + RCs + 1)
 *
 * Shows: Bode plot comparison of two filter configurations,
 *        resonance peak detection, Q factor estimation,
 *        crossover frequency analysis, and damping ratio extraction.
 *
 * L6: Canonical system — RLC circuit (electrical).
 * L7: Application — NASA (electrical power system filtering).
 */

#include "bode_core.h"
#include "bode_asymptotic.h"
#include "bode_analysis.h"
#include "bode_stability.h"
#include "bode_systems.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("==============================================\n");
    printf("  Example 2: RLC Circuit Bode Plot Analysis\n");
    printf("==============================================\n\n");

    /* RLC Circuit Parameters:
     *   R = 10 Ω  (damping)
     *   L = 0.1 H (inductance)
     *   C = 0.001 F = 1000 μF (capacitance)
     *
     * Natural frequency: ωn = 1/√(LC) = 1/√(0.1·0.001) = 100 rad/s
     * Damping ratio: ζ = R/2 · √(C/L) = 5 · √(0.01) = 0.5
     * Quality factor: Q = 1/(2ζ) = 1
     */
    double R = 10.0, L = 0.1, C = 0.001;

    printf("Circuit Parameters:\n");
    printf("  R = %.1f Ω, L = %.3f H, C = %.4f F\n", R, L, C);
    printf("  ωn = 1/√(LC) = %.2f rad/s (%.2f Hz)\n",
           1.0/sqrt(L*C), 1.0/(2.0*M_PI*sqrt(L*C)));
    printf("  ζ = R/(2)·√(C/L) = %.3f\n", R/2.0 * sqrt(C/L));
    printf("  Q = 1/(2ζ) = %.3f\n\n", 1.0/(R * sqrt(C/L)));

    /* --- Low-Pass Filter --- */
    printf("--- Low-Pass Filter: G(s) = 1/(LCs² + RCs + 1) ---\n\n");

    TransferFuncCoeff *lp_tf = system_rlc_lowpass(R, L, C);
    if (!lp_tf) {
        printf("ERROR: Failed to create low-pass TF\n");
        return 1;
    }

    BodePlot *lp_plot = bode_plot_from_tf(lp_tf);
    if (!lp_plot) {
        printf("ERROR: Failed to create low-pass Bode plot\n");
        tf_free(lp_tf);
        return 1;
    }

    printf("DC Gain: %.4f (%.2f dB)\n",
           tf_dc_gain(lp_tf), mag_linear_to_db(tf_dc_gain(lp_tf)));

    /* Performance */
    BodePerformance lp_perf = bode_compute_performance(lp_plot, lp_tf);
    printf("\n--- Low-Pass Performance ---\n");
    printf("  Bandwidth: %.4f rad/s (%.4f Hz)\n",
           lp_perf.bandwidth.w_bw_rad_s, lp_perf.bandwidth.f_bw_hz);
    if (lp_perf.resonance.is_resonant) {
        printf("  Resonance: YES at %.4f rad/s\n", lp_perf.resonance.w_r_rad_s);
        printf("  M_r = %.2f dB, Est. ζ = %.4f, Q = %.3f\n",
               lp_perf.resonance.M_r_db, lp_perf.resonance.damping_est,
               lp_perf.resonance.Q_factor);
    } else {
        printf("  Resonance: NONE (ζ ≥ 0.707 or not detected)\n");
    }

    /* Asymptotic analysis for low-pass */
    double lp_poles[] = {-100.0, -100.0};  /* Both at ωn (approx for ζ=0.5) */
    /* For ζ=0.5: poles at -50 ± j86.6 */
    (void)lp_poles;
    printf("  High-freq roll-off: -40 dB/decade (2nd order)\n");

    /* --- Band-Pass Filter --- */
    printf("\n--- Band-Pass Filter: G(s) = RCs/(LCs² + RCs + 1) ---\n\n");

    TransferFuncCoeff *bp_tf = system_rlc_bandpass(R, L, C);
    if (!bp_tf) {
        printf("ERROR: Failed to create band-pass TF\n");
        bode_plot_free(lp_plot);
        tf_free(lp_tf);
        return 1;
    }

    BodePlot *bp_plot = bode_plot_from_tf(bp_tf);
    if (!bp_plot) {
        printf("ERROR: Failed to create band-pass Bode plot\n");
        tf_free(bp_tf);
        bode_plot_free(lp_plot);
        tf_free(lp_tf);
        return 1;
    }

    printf("Center frequency: ω₀ = %.4f rad/s\n", 1.0/sqrt(L*C));
    printf("Bandwidth: BW = R/L = %.2f rad/s\n", R/L);
    printf("Q = ω₀/BW = %.3f\n\n", 1.0/(R * sqrt(C/L)));

    (void)bode_compute_performance(bp_plot, bp_tf);
    printf("--- Band-Pass Performance ---\n");
    printf("  Peak (passband max): from Bode trace\n");
    /* Find peak manually from trace */
    double peak_mag = -HUGE_VAL;
    double peak_freq = 0.0;
    for (size_t i = 0; i < bp_plot->magnitude->n_points; i++) {
        if (bp_plot->magnitude->points[i].mag_db > peak_mag) {
            peak_mag = bp_plot->magnitude->points[i].mag_db;
            peak_freq = bp_plot->magnitude->points[i].freq_rad_s;
        }
    }
    printf("  Peak magnitude: %.2f dB at ω = %.4f rad/s\n", peak_mag, peak_freq);

    /* Phase at center frequency */
    double phase_at_center = bode_interpolate_phase(bp_plot->phase, 1.0/sqrt(L*C));
    printf("  Phase at ω₀: %.2f deg (expected 0° for ideal band-pass)\n",
           phase_at_center);

    /* --- Comparison --- */
    printf("\n--- Comparison: Low-Pass vs Band-Pass ---\n");
    printf("  %15s  %15s  %15s\n", "ω (rad/s)", "|LP| (dB)", "|BP| (dB)");
    printf("  %15s  %15s  %15s\n", "----------", "----------", "----------");

    double comp_freqs[] = {1.0, 10.0, 50.0, 100.0, 200.0, 1000.0};
    for (int i = 0; i < 6; i++) {
        double w = comp_freqs[i];
        double lp_mag = bode_interpolate_mag(lp_plot->magnitude, w);
        double bp_mag = bode_interpolate_mag(bp_plot->magnitude, w);
        printf("  %15.4f  %15.2f  %15.2f\n", w, lp_mag, bp_mag);
    }

    /* Cleanup */
    bode_plot_free(bp_plot);
    tf_free(bp_tf);
    bode_plot_free(lp_plot);
    tf_free(lp_tf);

    printf("\n==============================================\n");
    printf("  RLC Circuit Bode Analysis Complete\n");
    printf("==============================================\n");

    return 0;
}
