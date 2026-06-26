/**
 * lag_design.c - Lag Compensator Design Implementation
 *
 * Implements lag compensator design methodology. A lag compensator
 * increases low-frequency gain (reducing steady-state error) while
 * attempting to minimize the phase lag penalty at the crossover frequency.
 *
 * Core Theory (L4 - Lag Compensation):
 *   C(s) = K * (Ts+1) / (beta*T*s+1), beta > 1
 *
 * DC gain: C(0) = K
 * HF gain: C(j*inf) = K/beta
 *
 * The compensator provides a low-frequency gain boost of beta while
 * attenuating high frequencies by factor 1/beta (relative to DC).
 *
 * Phase at frequency omega (L3):
 *   phi(w) = atan(w*T) - atan(beta*w*T)  [negative for all w > 0]
 *
 * Maximum phase lag at omega_m = 1/(T*sqrt(beta)):
 *   sin(phi_lag_max) = (beta-1)/(beta+1), but this is negative
 *
 * Design Algorithm (L5):
 *   1. beta = boost_desired (the required DC gain increase)
 *   2. Choose T such that lag phase contribution at crossover is minimal
 *   3. T = placement_factor / omega_c (factor typically 5-20)
 *   4. Zero at -1/T is well below crossover
 *   5. Pole at -1/(beta*T) is even further below
 *   6. The phase lag at omega_c is: atan(wc*T) - atan(beta*wc*T)
 *   7. Adjust K to maintain unity loop gain at crossover
 *
 * Implementation Warning (L6):
 *   - Large T values require large capacitors in analog circuits
 *   - Digital implementations need sufficient word length for T
 *   - The pole/zero ratio beta directly gives DC boost
 *   - Settling time increases by ~4*beta*T due to slow mode
 *
 * Reference:
 *   - Ogata (2010), Ch.9.4-9.5, pp. 586-610
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6.4, pp. 370-385
 *   - Astrom & Murray (2008), Ch.11.3, pp. 312-318
 *   - Nise (2015), Ch.11.4-11.5, pp. 633-660
 */
#include "lag_compensator.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─── Theoretical Design Functions ────────────────────────── */

double lag_design_beta_from_boost(double boost_desired) {
    if (boost_desired <= 1.0) return -1.0;
    double beta = boost_desired;
    if (beta > 100.0) beta = 100.0; /* Practical limit */
    return beta;
}

double lag_design_boost_from_beta(double beta) {
    if (beta <= 1.0) return -1.0;
    return beta;
}

double lag_design_omega_m(double beta, double T) {
    if (beta <= 1.0 || T <= 0.0) return -1.0;
    return 1.0 / (T * sqrt(beta));
}

double lag_design_T_from_crossover(double omega_c, double placement_factor) {
    if (omega_c <= 0.0 || placement_factor <= 0.0) return -1.0;
    return placement_factor / omega_c;
}

double lag_design_mag_at_omega(const LagCompensator *lag, double omega) {
    if (lag == NULL) return 0.0;
    double wT = omega * lag->T;
    double num = sqrt(1.0 + wT * wT);
    double den = sqrt(1.0 + lag->beta * lag->beta * wT * wT);
    if (den < 1e-15) return INFINITY;
    return lag->K * num / den;
}

double lag_design_phase_at_omega(const LagCompensator *lag, double omega) {
    if (lag == NULL) return 0.0;
    double wT = omega * lag->T;
    return atan(wT) - atan(lag->beta * wT);
}

double lag_design_phase_at_crossover(double beta, double omega_c, double T) {
    double wcT = omega_c * T;
    return atan(wcT) - atan(beta * wcT);
}

double lag_design_gain_for_crossover(const TransferFunction *plant,
                                      double omega_crossover,
                                      double beta, double T_lag) {
    if (plant == NULL || omega_crossover <= 0.0) return -1.0;
    double plant_mag = tf_eval_magnitude(plant, omega_crossover);
    if (plant_mag < 1e-15) return -1.0;
    /* |C_norm(j*wc)| with K=1 */
    double wcT = omega_crossover * T_lag;
    double norm_lag_mag = sqrt(1.0 + wcT * wcT) /
                          sqrt(1.0 + beta * beta * wcT * wcT);
    if (norm_lag_mag < 1e-15) return -1.0;
    double K = 1.0 / (plant_mag * norm_lag_mag);
    return K;
}

/* ─── Complete Lag Design ─────────────────────────────────── */

LagCompensator *lag_design_full(const TransferFunction *plant,
                                 double boost_desired, double omega_c,
                                 double max_phase_lag_allowed) {
    if (plant == NULL || boost_desired <= 1.0 || omega_c <= 0.0) return NULL;

    /* Step 1: beta from boost */
    double beta = boost_desired;
    if (beta > 100.0) beta = 100.0;

    /* Step 2: Find T that satisfies phase lag constraint */
    double factor = 10.0; /* Start with factor=10 */
    double T = 0.0;
    double phase_lag = 0.0;
    int max_tries = 20;

    for (int i = 0; i < max_tries; i++) {
        T = factor / omega_c;
        phase_lag = lag_design_phase_at_crossover(beta, omega_c, T);
        if (fabs(phase_lag) <= max_phase_lag_allowed) break;
        factor *= 1.5; /* Move zero further below crossover */
        if (factor > 100.0) {
            /* Cannot satisfy phase constraint; use best available */
            break;
        }
    }

    /* Step 3: Compute K for unity loop gain at crossover */
    double K = lag_design_gain_for_crossover(plant, omega_c, beta, T);
    if (K < 0.0) K = 1.0;

    LagCompensator *lag = lag_create(beta, T, K);
    return lag;
}

LagCompensator *lag_design_for_plant(const TransferFunction *plant,
                                      double omega_c, double boost_desired) {
    if (plant == NULL || omega_c <= 0.0 || boost_desired <= 1.0) return NULL;
    /* Default: allow up to 6 degrees phase lag at crossover */
    double max_phase_lag = 6.0 * M_PI / 180.0;
    return lag_design_full(plant, boost_desired, omega_c, max_phase_lag);
}

/* ─── Lag Compensator Construction ────────────────────────── */

LagCompensator *lag_create(double beta, double T, double K) {
    if (beta <= 1.0 || T <= 0.0) return NULL;
    LagCompensator *lag = (LagCompensator *)malloc(sizeof(LagCompensator));
    if (!lag) return NULL;
    lag->beta = beta;
    lag->T = T;
    lag->K = K;
    lag->phi_lag_max = (beta > 1.0) ? -asin((beta - 1.0) / (beta + 1.0)) : 0.0;
    lag->omega_m = (T > 0.0) ? 1.0 / (T * sqrt(beta)) : -1.0;
    lag->z = -1.0 / T;
    lag->p = -1.0 / (beta * T);
    return lag;
}

void lag_free(LagCompensator *lag) {
    free(lag);
}

LagCompensator *lag_copy(const LagCompensator *lag) {
    if (!lag) return NULL;
    return lag_create(lag->beta, lag->T, lag->K);
}

TransferFunction *lag_to_tf(const LagCompensator *lag) {
    if (!lag) return NULL;
    return tf_create_lag(lag->beta, lag->T, lag->K);
}

void lag_print(const LagCompensator *lag) {
    if (!lag) { printf("Lag: NULL\n"); return; }
    printf("==== LAG COMPENSATOR ====\n");
    printf("  C(s) = %.6g * (%.6g*s + 1) / (%.6g*s + 1)\n",
           lag->K, lag->T, lag->beta * lag->T);
    printf("  beta=%.4f  T=%.6g  K=%.6g\n", lag->beta, lag->T, lag->K);
    printf("  phi_lag_max=%.2f deg  omega_m=%.4f rad/s\n",
           lag->phi_lag_max * 180.0 / M_PI, lag->omega_m);
    printf("  Zero at s=%.4f  Pole at s=%.4f\n", lag->z, lag->p);
    printf("  DC gain=%.4f  HF gain=%.4f\n", lag->K, lag->K / lag->beta);
    printf("  Low-freq boost: %.2f dB\n", 20.0 * log10(lag->beta));
    printf("==========================\n");
}

int lag_validate(const LagCompensator *lag) {
    if (!lag) return -1;
    if (lag->beta <= 1.0) return -1;
    if (lag->T <= 0.0) return -2;
    return 0;
}

double lag_estimate_transient(const LagCompensator *lag) {
    if (!lag) return -1.0;
    /* Slowest mode: pole at -1/(beta*T), settling time ~ 4*beta*T */
    return 4.0 * lag->beta * lag->T;
}

double lag_phase_penalty(const LagCompensator *lag, double omega_c) {
    if (!lag) return 0.0;
    return lag_design_phase_at_crossover(lag->beta, omega_c, lag->T);
}
