/**
 * loop_shape_utils.c - Loop Shaping Utility Functions
 *
 * Generates log-spaced frequency vectors, computes Bode plots
 * from transfer function data, and provides convenience functions
 * for common loop shaping operations.
 *
 * These utilities support the main loop shaping workflow by
 * handling data preparation and result visualization.
 */
#include "loop_shape_design.h"
#include "loop_transfer.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * generate_log_space - Generate log-spaced frequency vector.
 *
 * Creates n points logarithmically spaced between 10^log_min
 * and 10^log_max. Essential for Bode plot generation and
 * frequency-domain analysis.
 *
 * @param omegas    Output array (must be pre-allocated of size n)
 * @param n         Number of points
 * @param log_min   log10 of minimum frequency (e.g., -3 for 0.001 rad/s)
 * @param log_max   log10 of maximum frequency (e.g., 3 for 1000 rad/s)
 */
void generate_log_space(double *omegas, size_t n, double log_min, double log_max) {
    if (omegas == NULL || n == 0) return;
    for (size_t i = 0; i < n; i++) {
        double t = (double)i / (double)(n - 1);
        omegas[i] = pow(10.0, log_min + t * (log_max - log_min));
    }
}

/**
 * compute_bode_data - Compute complete Bode data for a transfer function.
 *
 * Evaluates G(jω) at each frequency, storing magnitude (dB) and
 * phase (degrees). Handles resonances by capping magnitude at 200 dB.
 *
 * @param tf       Transfer function to evaluate
 * @param omegas   Frequency vector [rad/s]
 * @param n        Number of points
 * @param mag_db   Output: magnitude in dB
 * @param phase_deg Output: phase in degrees
 */
void compute_bode_data(const TransferFunction *tf,
                        const double *omegas, size_t n,
                        double *mag_db, double *phase_deg) {
    if (tf == NULL || omegas == NULL || mag_db == NULL ||
        phase_deg == NULL || n == 0) return;
    for (size_t i = 0; i < n; i++) {
        double mag = tf_eval_magnitude(tf, omegas[i]);
        double ph = tf_eval_phase(tf, omegas[i]);
        if (mag < 1e-10) mag_db[i] = -200.0;
        else if (mag > 1e10) mag_db[i] = 200.0;
        else mag_db[i] = 20.0 * log10(mag);
        phase_deg[i] = ph * 180.0 / M_PI;
    }
}

/**
 * find_crossover_frequency - Find gain crossover of |L(jω)| = 1.
 *
 * Searches for the frequency where magnitude crosses 0 dB.
 * Returns 0 if no crossover is found in the given range.
 *
 * @return Crossover frequency [rad/s], or 0.0 if not found.
 */
double find_crossover_frequency(const double *mag_db,
                                 const double *omegas, size_t n) {
    if (mag_db == NULL || omegas == NULL || n < 2) return 0.0;
    for (size_t i = 0; i < n - 1; i++) {
        if (mag_db[i] * mag_db[i+1] <= 0.0 && mag_db[i] >= 0.0) {
            double t = mag_db[i] / (mag_db[i] - mag_db[i+1]);
            return omegas[i] + t * (omegas[i+1] - omegas[i]);
        }
    }
    return 0.0;
}

/**
 * print_loop_shape_report - Print comprehensive loop shaping report.
 *
 * Displays loop shape specification, achieved quality metrics,
 * controller parameters, and key frequency-domain characteristics
 * in a human-readable format.
 */
void print_loop_shape_report(const LoopShapeDesign *design) {
    if (design == NULL) {
        printf("No loop shape design available.\n");
        return;
    }
    printf("\n");
    printf("************************************************************\n");
    printf("**           LOOP SHAPING DESIGN REPORT                   **\n");
    printf("************************************************************\n\n");

    printf("--- Specification ---\n");
    loop_shape_spec_print(design->spec);

    printf("\n--- Plant ---\n");
    tf_print(design->plant);

    printf("\n--- Designed Controller ---\n");
    tf_print(design->controller);

    if (design->loop) {
        printf("\n--- Loop Transfer L(s) Properties ---\n");
        printf("  DC gain:     %.2f dB\n",
               20.0 * log10(tf_eval_magnitude(design->loop, 0.001)));
        printf("  Stable:      %s\n", design->loop->is_stable ? "yes" : "no");
    }

    printf("\n--- Quality Assessment ---\n");
    loop_shape_quality_print(&design->quality);
    printf("  Iterations:  %d / %d\n", design->iteration, design->max_iterations);
    printf("  Converged:   %s\n", design->converged ? "YES" : "NO");

    printf("\n************************************************************\n");
}

/**
 * estimate_bandwidth_from_crossover - Estimate closed-loop bandwidth.
 *
 * For typical design with phase margin ~45-60 deg and -20 dB/dec
 * slope at crossover:
 *   ω_B ≈ 1.5 * ω_c  (approximately)
 *
 * @param omega_c   Gain crossover frequency [rad/s]
 * @param pm_deg    Phase margin at crossover [degrees]
 * @return Estimated closed-loop bandwidth [rad/s]
 */
double estimate_bandwidth_from_crossover(double omega_c, double pm_deg) {
    if (omega_c <= 0.0) return 0.0;
    /* Correction factor based on phase margin */
    double pm_rad = pm_deg * M_PI / 180.0;
    double factor = 1.0 + 0.5 * sin(pm_rad); /* ~1.0 to ~1.5 */
    return omega_c * factor;
}

/**
 * loop_shape_slope_at - Numerically estimate |L| slope at frequency.
 *
 * Computes d(log|L|)/d(log ω) using central difference.
 * Returns slope in units of -N*20 dB/dec where N is the effective
 * roll-off order.
 *
 * @param L_fresp  Loop transfer frequency response
 * @param omega    Frequency of interest [rad/s]
 * @return Slope in natural units (1 = -20 dB/dec, 2 = -40 dB/dec)
 */
double loop_shape_slope_at(const FrequencyResponse *L_fresp, double omega) {
    if (L_fresp == NULL || L_fresp->n < 3) return 0.0;
    /* Find nearest frequency index */
    size_t idx = 0;
    double best_diff = INFINITY;
    for (size_t i = 0; i < L_fresp->n; i++) {
        double diff = fabs(L_fresp->omega[i] - omega);
        if (diff < best_diff) { best_diff = diff; idx = i; }
    }
    if (idx == 0 || idx >= L_fresp->n - 1) return 0.0;
    double d_log_w = log(L_fresp->omega[idx+1]/L_fresp->omega[idx-1]);
    double d_log_mag = log(L_fresp->magnitude[idx+1]/L_fresp->magnitude[idx-1]);
    if (fabs(d_log_w) < 1e-10) return 0.0;
    return -d_log_mag / d_log_w;
}
