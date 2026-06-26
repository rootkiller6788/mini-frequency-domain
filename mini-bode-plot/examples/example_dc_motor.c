/**
 * example_dc_motor.c — DC Motor Bode Plot Analysis
 *
 * Demonstrates frequency-domain analysis of a DC motor:
 *   G(s) = K / (s(Js+B)(Ls+R))
 *
 * Shows: Bode plot construction, bandwidth detection, resonance analysis,
 *        stability margins, and asymptotic approximation.
 *
 * L6: Canonical system — DC motor.
 * L7: Application — Bass (motor speed control).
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
    printf("  Example 1: DC Motor Bode Plot Analysis\n");
    printf("==============================================\n\n");

    /* DC Motor Parameters (typical small servo motor):
     *   Kt = 0.05 N·m/A  (torque constant)
     *   Ke = 0.05 V·s/rad (back-EMF constant)
     *   R  = 2.0 Ω        (armature resistance)
     *   L  = 0.001 H      (armature inductance — typically small)
     *   J  = 0.01 kg·m²   (rotor inertia)
     *   B  = 0.001 N·m·s/rad (viscous friction)
     */
    double Kt = 0.05, Ke = 0.05;
    double R = 2.0, L = 0.001;
    double J = 0.01, B = 0.001;

    printf("Motor Parameters:\n");
    printf("  Kt = %.3f N·m/A, Ke = %.3f V·s/rad\n", Kt, Ke);
    printf("  R  = %.1f Ω, L = %.3f H\n", R, L);
    printf("  J  = %.3f kg·m², B = %.3f N·m·s/rad\n\n", J, B);

    /* Create motor transfer function */
    TransferFuncCoeff *motor_tf = system_dc_motor(Kt, Ke, R, L, J, B);
    if (!motor_tf) {
        printf("ERROR: Failed to create motor transfer function\n");
        return 1;
    }

    printf("Transfer Function: G(s) = Kt / ((Js+B)(Ls+R) + Kt·Ke)\n");
    printf("  Order: numerator %zu, denominator %zu\n",
           motor_tf->num_order, motor_tf->den_order);
    printf("  Relative degree: %d\n", tf_relative_degree(motor_tf));
    printf("  System type: %d\n\n", tf_system_type(motor_tf));

    /* Build Bode plot */
    BodePlot *plot = bode_plot_from_tf(motor_tf);
    if (!plot) {
        printf("ERROR: Failed to create Bode plot\n");
        tf_free(motor_tf);
        return 1;
    }
    printf("Bode plot: %zu frequency points computed\n\n",
           plot->magnitude->n_points);

    /* Performance analysis */
    BodePerformance perf = bode_compute_performance(plot, motor_tf);
    bode_performance_report(&perf);

    /* Stability analysis */
    printf("\n--- Bode Stability Criterion ---\n");
    BodeStabilityResult stab = bode_stability_minimum_phase(
        plot->magnitude, plot->phase);
    bode_stability_report(&stab);

    /* Show a few key Bode points */
    printf("\n--- Key Bode Points ---\n");
    printf("  %12s  %12s  %12s  %12s\n",
           "ω (rad/s)", "|G| (dB)", "∠G (deg)", "ω (Hz)");
    printf("  %12s  %12s  %12s  %12s\n",
           "----------", "----------", "----------", "----------");

    /* Sample points: low, near corner, high */
    double sample_freqs[] = {0.1, 1.0, 10.0, 100.0, 1000.0};
    for (int i = 0; i < 5; i++) {
        BodePoint pt = bode_point_from_tf(motor_tf, sample_freqs[i]);
        printf("  %12.4f  %12.2f  %12.2f  %12.4f\n",
               pt.freq_rad_s, pt.mag_db, pt.phase_deg, pt.freq_hz);
    }

    /* Asymptotic analysis */
    printf("\n--- Asymptotic Approximation ---\n");
    double poles[] = {0.0, -B/J, -R/L};  /* Approximate pole locations */
    AsymptoticMagnitude *am = asymptotic_decompose(motor_tf, NULL, 0, poles, 3);
    if (am) {
        size_t n_corners;
        double *corners = extract_corner_frequencies(poles, 3, NULL, 0, &n_corners);
        printf("  Corner frequencies:\n");
        for (size_t i = 0; i < n_corners; i++) {
            printf("    ω_c%zu = %.4f rad/s (%.4f Hz)\n",
                   i+1, corners[i], corners[i] / (2.0 * M_PI));
        }
        free(corners);

        /* Low-freq and high-freq asymptote slopes */
        double low_slope = low_freq_asymptote_slope(am);
        double high_slope = high_freq_asymptote_slope(am);
        printf("  Low-freq asymptote slope:  %.1f dB/decade\n", low_slope);
        printf("  High-freq asymptote slope: %.1f dB/decade\n", high_slope);

        asymptotic_magnitude_free(am);
    }

    /* Cleanup */
    bode_plot_free(plot);
    tf_free(motor_tf);

    printf("\n==============================================\n");
    printf("  DC Motor Bode Analysis Complete\n");
    printf("==============================================\n");

    return 0;
}
