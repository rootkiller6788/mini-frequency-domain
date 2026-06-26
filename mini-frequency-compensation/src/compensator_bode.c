/**
 * compensator_bode.c - Bode Plot Analysis for Compensator Design
 *
 * Implements frequency-response analysis tools: Bode plot construction,
 * gain/phase margin computation, sensitivity function analysis, bandwidth
 * estimation, and Bode integral constraint computation.
 *
 * The Bode integral (waterbed effect) is a fundamental limitation in
 * feedback control: for a stable loop with relative degree >= 2,
 * the integral of log|S(jw)| over all frequencies is zero. This means
 * that improving sensitivity in one frequency band necessarily worsens
 * it in another — there is no free lunch in feedback design.
 *
 * Reference:
 *   - Bode (1945), Network Analysis and Feedback Amplifier Design
 *   - Doyle, Francis, Tannenbaum (1992), Feedback Control Theory
 *   - Skogestad & Postlethwaite (2005), Multivariable Feedback Control
 *   - Seron, Braslavsky, Goodwin (1997), Fundamental Limitations
 *   - Astrom & Murray (2008), Ch.10-11
 */
#include "compensator_bode.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─── Bode Magnitude Slope ────────────────────────────────── */

double bode_magnitude_slope(const TransferFunction *tf, double omega,
                             double delta) {
    if (tf == NULL || omega <= 0.0) return 0.0;
    if (delta <= 0.0) delta = 0.01;
    double log_w1 = log10(omega * (1.0 - delta));
    double log_w2 = log10(omega * (1.0 + delta));
    if (log_w1 <= -15.0) log_w1 = log10(omega) - delta;
    double w1 = pow(10.0, log_w1);
    double w2 = pow(10.0, log_w2);
    double mag1 = tf_eval_magnitude(tf, w1);
    double mag2 = tf_eval_magnitude(tf, w2);
    if (mag1 < 1e-15 || mag2 < 1e-15) return 0.0;
    double log_mag1 = log10(mag1);
    double log_mag2 = log10(mag2);
    return (log_mag2 - log_mag1) / (log_w2 - log_w1);
}

double bode_gain_phase_consistency(const TransferFunction *tf,
                                    double omega, double *actual) {
    if (tf == NULL) return 0.0;
    double slope = bode_magnitude_slope(tf, omega, 0.01);
    /* Approximate Bode relation: phase ≈ (pi/2) * slope * (180/pi) = 90 * slope deg */
    double predicted_phase = (M_PI / 2.0) * slope;
    double actual_phase = tf_eval_phase(tf, omega);
    if (actual) *actual = actual_phase;
    return actual_phase - predicted_phase;
}

/* ─── Bode Sensitivity Integral ───────────────────────────── */

double bode_sensitivity_integral(const TransferFunction *loop_tf,
                                   double w_start, double w_end, int n_pts) {
    if (loop_tf == NULL || w_start <= 0.0 || w_end <= w_start || n_pts < 3)
        return 0.0;

    /* Bode's theorem: ∫₀^∞ ln|S(jω)| dω = 0 (for stable L, rel deg ≥ 2) */
    /* Use log-spaced frequencies for better coverage, but integrate w.r.t. dω */
    double integral = 0.0;
    double log_w_start = log(w_start);
    double log_w_end = log(w_end);
    double d_log_w = (log_w_end - log_w_start) / (double)(n_pts - 1);

    for (int i = 0; i < n_pts; i++) {
        double log_w = log_w_start + d_log_w * (double)i;
        double w = exp(log_w);
        double complex L = tf_eval_complex(loop_tf, w);
        double complex S = 1.0 / (1.0 + L);
        double Smag = cabs(S);
        if (Smag > 1e-15 && Smag < 1e15) {
            /* dω = w * d(log ω) — Jacobian of exponential mapping */
            double d_omega = w * d_log_w;
            integral += log(Smag) * d_omega;
        }
    }
    return integral;
}

double bode_poisson_integral(const TransferFunction *tf, double omega,
                              const double *rhp_zeros, int n_rhp) {
    if (tf == NULL || rhp_zeros == NULL || n_rhp <= 0) return 0.0;
    double penalty = 0.0;
    for (int i = 0; i < n_rhp; i++) {
        double z = rhp_zeros[i];
        if (z <= 0.0) continue;
        /* Phase contribution from RHP zero at frequency omega: */
        /* arg((jw - z)/(jw + z)) = -2*atan(omega/z) */
        penalty += -2.0 * atan(omega / z);
    }
    return penalty;
}

/* ─── Loop Margin Computation ─────────────────────────────── */

int compute_loop_margins(const FrequencyResponse *L_fresp, size_t n,
                          double *pm, double *gm, double *wc, double *w180) {
    if (!L_fresp || n < 2) return -1;

    /* Initialize outputs */
    double _pm = 0.0, _gm = 0.0, _wc = -1.0, _w180 = -1.0;

    /* Find gain crossover: |L| = 1 */
    for (size_t i = 1; i < n; i++) {
        double m0 = L_fresp->magnitude[i - 1] - 1.0;
        double m1 = L_fresp->magnitude[i] - 1.0;
        if (m0 * m1 <= 0.0) {
            double mag0 = L_fresp->magnitude[i - 1];
            double mag1 = L_fresp->magnitude[i];
            double frac = fabs(mag0 - 1.0) / (fabs(mag0 - 1.0) + fabs(mag1 - 1.0) + 1e-15);
            double phase0 = L_fresp->phase[i - 1];
            double phase1 = L_fresp->phase[i];
            double phase_at_wc = phase0 + frac * (phase1 - phase0);
            _pm = M_PI + phase_at_wc;
            /* Normalize PM to [0, pi] */
            while (_pm > M_PI) _pm -= 2.0 * M_PI;
            while (_pm < -M_PI) _pm += 2.0 * M_PI;
            _wc = L_fresp->omega[i - 1] + frac *
                  (L_fresp->omega[i] - L_fresp->omega[i - 1]);
            break;
        }
    }

    /* Find phase crossover: arg(L) = -pi */
    for (size_t i = 1; i < n; i++) {
        double p0 = L_fresp->phase[i - 1];
        double p1 = L_fresp->phase[i];
        /* Normalize phases */
        while (p0 > M_PI) p0 -= 2.0 * M_PI;
        while (p0 < -M_PI) p0 += 2.0 * M_PI;
        while (p1 > M_PI) p1 -= 2.0 * M_PI;
        while (p1 < -M_PI) p1 += 2.0 * M_PI;

        if ((p0 + M_PI) * (p1 + M_PI) <= 0.0) {
            double frac = fabs(p0 + M_PI) / (fabs(p0 + M_PI) + fabs(p1 + M_PI) + 1e-15);
            double mag0 = L_fresp->magnitude[i - 1];
            double mag1 = L_fresp->magnitude[i];
            double mag_at_w180 = mag0 + frac * (mag1 - mag0);
            if (mag_at_w180 > 1e-15)
                _gm = -20.0 * log10(mag_at_w180);
            else
                _gm = INFINITY;
            _w180 = L_fresp->omega[i - 1] + frac *
                    (L_fresp->omega[i] - L_fresp->omega[i - 1]);
            break;
        }
    }

    if (pm) *pm = _pm;
    if (gm) *gm = _gm;
    if (wc) *wc = _wc;
    if (w180) *w180 = _w180;
    return 0;
}

int compute_loop_margins_from_tf(const TransferFunction *loop_tf,
                                   double *pm, double *gm, double *wc) {
    if (loop_tf == NULL) return -1;
    size_t n = 1000;
    double *omegas = (double *)malloc(n * sizeof(double));
    if (!omegas) return -1;
    generate_log_space(omegas, n, 0.001, 1000.0);
    FrequencyResponse *fr = freqresp_alloc(n);
    if (!fr) { free(omegas); return -1; }
    tf_frequency_response(loop_tf, omegas, n, fr);
    double w180;
    compute_loop_margins(fr, n, pm, gm, wc, &w180);
    freqresp_free(fr);
    free(omegas);
    return 0;
}

void compute_sensitivity_magnitudes(const FrequencyResponse *L_fresp,
                                     size_t n, double *S_mag, double *T_mag) {
    if (!L_fresp || !S_mag || !T_mag) return;
    for (size_t i = 0; i < n; i++) {
        double complex L = L_fresp->real_part[i] + I * L_fresp->imag_part[i];
        double complex S = 1.0 / (1.0 + L);
        double complex T = L / (1.0 + L);
        S_mag[i] = cabs(S);
        T_mag[i] = cabs(T);
    }
}

/* ─── Bandwidth Computation ───────────────────────────────── */

double compute_bandwidth(const FrequencyResponse *T_fresp, size_t n) {
    if (!T_fresp || n < 2) return -1.0;
    double target = 1.0 / sqrt(2.0); /* -3 dB */
    for (size_t i = 1; i < n; i++) {
        if (T_fresp->magnitude[i - 1] >= target &&
            T_fresp->magnitude[i] <= target) {
            double m0 = T_fresp->magnitude[i - 1];
            double m1 = T_fresp->magnitude[i];
            double frac = (m0 - target) / (m0 - m1 + 1e-15);
            return T_fresp->omega[i - 1] + frac *
                   (T_fresp->omega[i] - T_fresp->omega[i - 1]);
        }
    }
    return -1.0;
}

double compute_bandwidth_from_loop(double omega_c, double PM) {
    if (omega_c <= 0.0) return -1.0;
    /* Approximation: w_B = w_c * f(PM) */
    /* f(PM) ranges from ~1.0 (PM≈0) to ~2.0 (PM≈90 deg) */
    double PM_deg = PM * 180.0 / M_PI;
    double factor;
    if (PM_deg < 30.0) {
        factor = 1.0 + PM_deg / 30.0 * 0.3; /* 1.0 to 1.3 */
    } else if (PM_deg < 60.0) {
        factor = 1.3 + (PM_deg - 30.0) / 30.0 * 0.5; /* 1.3 to 1.8 */
    } else {
        factor = 1.8 + (PM_deg - 60.0) / 30.0 * 0.4; /* 1.8 to 2.2 */
    }
    return omega_c * factor;
}

double compute_delay_margin(double PM, double omega_c) {
    if (omega_c <= 0.0) return -1.0;
    return PM / omega_c;
}

/* ─── Asymptotic Bode Plot Construction ───────────────────── */

void bode_asymptote_construct(const TransferFunction *tf,
                               double *omegas, double *mag_asymp,
                               double *phase_asymp, size_t n_freqs,
                               double w_min, double w_max) {
    if (!tf || !omegas || !mag_asymp || !phase_asymp || n_freqs < 2) return;
    generate_log_space(omegas, n_freqs, w_min, w_max);

    for (size_t k = 0; k < n_freqs; k++) {
        double w = omegas[k];
        /* Asymptotic magnitude slope */
        double slope = 0.0;
        /* Constant gain */
        double mag_db = 20.0 * log10(fabs(tf->gain));
        /* Poles contribute -20 dB/dec above break frequency */
        for (int i = 0; i < tf->n_poles; i++) {
            double w_break = fabs(tf->poles_real[i]);
            if (tf->poles_imag[i] != 0.0) {
                w_break = sqrt(tf->poles_real[i] * tf->poles_real[i] +
                               tf->poles_imag[i] * tf->poles_imag[i]);
            }
            if (w > w_break) {
                mag_db -= 20.0 * log10(w / w_break);
                slope -= 1.0;
            }
        }
        /* Zeros contribute +20 dB/dec above break frequency */
        for (int i = 0; i < tf->n_zeros; i++) {
            double w_break = fabs(tf->zeros_real[i]);
            if (tf->zeros_imag[i] != 0.0) {
                w_break = sqrt(tf->zeros_real[i] * tf->zeros_real[i] +
                               tf->zeros_imag[i] * tf->zeros_imag[i]);
            }
            if (w > w_break) {
                mag_db += 20.0 * log10(w / w_break);
                slope += 1.0;
            }
        }
        mag_asymp[k] = mag_db;
        /* Approximate phase from slope: phase ≈ 90 * slope (deg) */
        phase_asymp[k] = 90.0 * slope;
    }
}

double bode_find_crossover(const double *mag_db, const double *omegas,
                            size_t n) {
    if (!mag_db || !omegas || n < 2) return -1.0;
    for (size_t i = 1; i < n; i++) {
        if (mag_db[i - 1] * mag_db[i] <= 0.0) {
            double frac = fabs(mag_db[i - 1]) /
                         (fabs(mag_db[i - 1]) + fabs(mag_db[i]) + 1e-15);
            return omegas[i - 1] + frac * (omegas[i] - omegas[i - 1]);
        }
    }
    return -1.0;
}

double bode_find_phase_crossover(const double *phase_deg,
                                   const double *omegas, size_t n) {
    if (!phase_deg || !omegas || n < 2) return -1.0;
    for (size_t i = 1; i < n; i++) {
        double p0 = phase_deg[i - 1] + 180.0;
        double p1 = phase_deg[i] + 180.0;
        if (p0 * p1 <= 0.0) {
            double frac = fabs(p0) / (fabs(p0) + fabs(p1) + 1e-15);
            return omegas[i - 1] + frac * (omegas[i] - omegas[i - 1]);
        }
    }
    return -1.0;
}

/* ─── Compensator Cascade Analysis ────────────────────────── */

int bode_cascade_effect(const TransferFunction *plant_tf,
                         const TransferFunction *comp_tf,
                         const double *omegas, size_t n,
                         BodeData *bd) {
    if (!plant_tf || !comp_tf || !omegas || !bd || n < 2) return -1;
    if (n > bd->n_freqs) return -1;

    TransferFunction *loop = tf_series(plant_tf, comp_tf);
    if (!loop) return -1;

    FrequencyResponse *fr = freqresp_alloc(n);
    if (!fr) { tf_free(loop); return -1; }

    tf_frequency_response(loop, omegas, n, fr);
    bode_data_compute(bd, fr);

    freqresp_free(fr);
    tf_free(loop);
    return 0;
}

/* ─── Design Validation ───────────────────────────────────── */

double bode_validate_design(const TransferFunction *loop_tf,
                             const CompensatorRequirements *req,
                             const double *omegas, size_t n) {
    if (!loop_tf || !req || !omegas || n < 2) return 0.0;

    FrequencyResponse *fr = freqresp_alloc(n);
    if (!fr) return 0.0;
    tf_frequency_response(loop_tf, omegas, n, fr);

    double pm, gm, wc, w180;
    compute_loop_margins(fr, n, &pm, &gm, &wc, &w180);

    /* Compute scores for each requirement */
    double pm_score = (pm >= req->phase_margin_target) ? 1.0 :
                       fmax(0.0, pm / req->phase_margin_target);

    double gm_score = (gm >= req->gain_margin_target) ? 1.0 :
                       fmax(0.0, gm / req->gain_margin_target);

    double cross_score = 1.0;
    if (wc > 0 && req->crossover_target > 0)
        cross_score = 1.0 - fmin(fabs(wc - req->crossover_target) /
                                   req->crossover_target, 1.0);

    /* DC gain */
    double dc_mag = tf_eval_magnitude(loop_tf, 1e-6);
    double dc_score = (dc_mag >= req->dc_gain_min) ? 1.0 :
                       fmax(0.0, dc_mag / req->dc_gain_min);

    /* Overall score */
    double score = (pm_score * 0.35 + gm_score * 0.2 +
                    cross_score * 0.25 + dc_score * 0.2);

    freqresp_free(fr);
    return score;
}
