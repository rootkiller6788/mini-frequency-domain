/**
 * example_mass_spring.c — Mass-Spring-Damper Bode Analysis
 *
 * Demonstrates frequency-domain analysis of a mass-spring-damper system:
 *   G(s) = 1 / (ms² + cs + k)
 *
 * Shows: Bode plot with variable damping, resonance peak characterization,
 *        damping ratio estimation from Bode data, loop-shaping specification,
 *        and design rule verification.
 *
 * L6: Canonical system — mass-spring-damper (mechanical vibration).
 * L7: Application — Toyota (vehicle suspension), Boeing 747 (structural modes).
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
    printf("  Example 3: Mass-Spring-Damper Bode Analysis\n");
    printf("==============================================\n\n");

    /* Analyze three damping cases:
     * Case 1: ζ = 0.1 (lightly damped — sharp resonance)
     * Case 2: ζ = 0.5 (moderately damped — smooth response)
     * Case 3: ζ = 1.0 (critically damped — no overshoot)
     *
     * Fixed: m = 1 kg, k = 100 N/m → ωn = 10 rad/s
     * Variable: c = 2ζ√(km) = 2ζ·10
     */

    double m = 1.0, k = 100.0;
    double wn = sqrt(k/m);
    double damping_cases[] = {0.1, 0.5, 1.0};
    const char *case_names[] = {"Lightly damped (ζ=0.1)",
                                "Moderately damped (ζ=0.5)",
                                "Critically damped (ζ=1.0)"};

    printf("System: m = %.1f kg, k = %.1f N/m → ωn = %.2f rad/s\n\n", m, k, wn);

    /* Table header for comparison */
    printf("%-35s %10s %10s %10s %10s %10s\n",
           "Case", "M_r (dB)", "ω_r", "BW", "ζ_est", "Q");
    printf("%-35s %10s %10s %10s %10s %10s\n",
           "---", "------", "---", "--", "-----", "-");

    for (int d = 0; d < 3; d++) {
        double zeta = damping_cases[d];
        double c = 2.0 * zeta * sqrt(k * m);

        TransferFuncCoeff *tf = system_mass_spring_damper(m, c, k);
        if (!tf) {
            printf("ERROR: Case %d TF creation failed\n", d+1);
            continue;
        }

        BodePlot *plot = bode_plot_from_tf(tf);
        if (!plot) {
            printf("ERROR: Case %d Bode plot creation failed\n", d+1);
            tf_free(tf);
            continue;
        }

        /* Performance analysis */
        BodePerformance perf = bode_compute_performance(plot, tf);

        printf("%-35s %10.2f %10.2f %10.2f %10.4f %10.3f\n",
               case_names[d],
               perf.resonance.is_resonant ? perf.resonance.M_r_db : 0.0,
               perf.resonance.is_resonant ? perf.resonance.w_r_rad_s : 0.0,
               perf.bandwidth.is_found ? perf.bandwidth.w_bw_rad_s : 0.0,
               perf.resonance.is_resonant ? perf.resonance.damping_est : zeta,
               perf.resonance.is_resonant ? perf.resonance.Q_factor : 0.0);

        /* Cleanup */
        bode_plot_free(plot);
        tf_free(tf);
    }

    printf("\n--- Detailed Analysis: Lightly Damped Case (ζ=0.1) ---\n\n");

    double c_light = 2.0 * 0.1 * sqrt(k * m);
    TransferFuncCoeff *tf_light = system_mass_spring_damper(m, c_light, k);
    BodePlot *plot_light = bode_plot_from_tf(tf_light);

    /* Show Bode points near resonance */
    printf("Bode Points Near Resonance (ωn = %.2f rad/s):\n", wn);
    printf("  %10s  %12s  %12s\n", "ω (rad/s)", "|G| (dB)", "∠G (deg)");
    printf("  %10s  %12s  %12s\n", "--------", "---------", "---------");

    double near_res[] = {wn*0.5, wn*0.8, wn*0.9, wn*0.95, wn,
                         wn*1.05, wn*1.1, wn*1.2, wn*1.5, wn*2.0};
    for (int i = 0; i < 10; i++) {
        BodePoint pt = bode_point_from_tf(tf_light, near_res[i]);
        printf("  %10.4f  %12.2f  %12.2f\n", pt.freq_rad_s, pt.mag_db, pt.phase_deg);
    }

    /* Asymptotic approximation */
    printf("\n--- Asymptotic Analysis ---\n");
    double poles[] = {-1.0, -10.0}; /* Approximate for ζ=0.1: -1±j9.95 */
    AsymptoticMagnitude *am = asymptotic_decompose(tf_light, NULL, 0, poles, 2);
    if (am) {
        asymptotic_build_segments(am, 0.1, 1000.0);

        printf("Asymptotic Segments:\n");
        for (size_t i = 0; i < am->n_segments; i++) {
            printf("  Segment %zu: ω [%.2f, %.2f], slope = %.1f dB/dec, "
                   "mag = [%.2f, %.2f] dB\n",
                   i, am->segments[i].w_start, am->segments[i].w_end,
                   am->segments[i].slope_db_per_dec,
                   am->segments[i].mag_at_start_db,
                   am->segments[i].mag_at_end_db);
        }

        /* Compare exact vs asymptotic near corner */
        printf("\n  Exact vs Asymptotic at ωn:\n");
        double mag_exact = bode_interpolate_mag(plot_light->magnitude, wn);
        double mag_asymp = asymptotic_magnitude_at(am, wn);
        printf("  Exact |G(jωn)| = %.2f dB\n", mag_exact);
        printf("  Asymp |G(jωn)| = %.2f dB\n", mag_asymp);
        printf("  Error: %.2f dB (asymptotic misses resonance peak)\n",
               mag_exact - mag_asymp);

        asymptotic_magnitude_free(am);
    }

    /* Design rule verification */
    printf("\n--- Design Rule Application ---\n");

    /* If this were an open-loop system to be controlled:
     * What PM would we need for ζ=0.7 closed-loop? */
    double pm_target = rule_phase_margin_recommendation(0.7);
    printf("  For closed-loop ζ=0.7: target PM ≈ %.1f deg\n", pm_target);

    /* Bode integral bound (minimum-phase → zero) */
    double integral_bound = rule_bode_integral_bound(NULL, 0);
    printf("  Bode integral bound (no RHP poles): %.2f\n", integral_bound);

    /* Minimum gain margin */
    printf("  Recommended minimum GM: %.1f dB\n", rule_min_gain_margin());

    /* What low-freq gain is needed for 2% steady-state error? */
    double gain_needed = rule_low_freq_gain_for_error(0.02, 0);
    printf("  Low-freq gain for 2%% error (Type 0): %.1f dB\n", gain_needed);

    /* Cleanup */
    bode_plot_free(plot_light);
    tf_free(tf_light);

    printf("\n==============================================\n");
    printf("  Mass-Spring-Damper Bode Analysis Complete\n");
    printf("==============================================\n");

    return 0;
}
