/**
 * robustness_freq.c — Frequency Domain Robustness Metrics Implementation
 *
 * Implements computation of all classical and modern robustness margins
 * from frequency response data: gain margin, phase margin, delay margin,
 * vector margin (modulus margin), and disk margin.
 *
 * Theorem Foundations (L4):
 *   - Nyquist Stability Criterion (Nyquist, 1932)
 *   - Bode's Gain-Phase Relation (Bode, 1945)
 *   - Vector margin = 1/Ms, relationship to H∞ norm
 *   - Disk margin: Blight, Dailey, Gangsaas (1994)
 *
 * Algorithmic Approach (L5):
 *   - Bisection search for crossover frequencies
 *   - Linear interpolation on log-magnitude and unwrapped phase
 *   - Direct search for vector margin
 *   - Iterative disk fitting
 */

#include "robustness_freq.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* Internal helpers                                                    */
/* ------------------------------------------------------------------ */

/**
 * interpolate_mag_at — Linearly interpolate magnitude (linear scale)
 * at a given frequency from discrete data. Uses log-log interpolation
 * for better accuracy with Bode plot data.
 */
static double interpolate_mag_at(const FreqResponse *L, double omega_target)
{
    if (L->n < 2) return cabs(L->response[0]);

    /* Find bracketing indices */
    size_t i;
    for (i = 0; i < L->n - 1; i++) {
        if (L->omega[i] <= omega_target && L->omega[i+1] >= omega_target)
            break;
    }
    if (i >= L->n - 1) {
        /* Extrapolate: return nearest endpoint */
        if (omega_target <= L->omega[0]) return cabs(L->response[0]);
        return cabs(L->response[L->n - 1]);
    }

    /* Log-log interpolation */
    double log_w0 = log(L->omega[i]);
    double log_w1 = log(L->omega[i+1]);
    double log_wt = log(omega_target);
    double t = (log_wt - log_w0) / (log_w1 - log_w0);

    double mag0 = cabs(L->response[i]);
    double mag1 = cabs(L->response[i+1]);

    /* Interpolate in log-magnitude space */
    if (mag0 <= 0 || mag1 <= 0) {
        return mag0 + t * (mag1 - mag0);
    }
    double log_mag = log(mag0) + t * (log(mag1) - log(mag0));
    return exp(log_mag);
}

/**
 * interpolate_phase_at — Linearly interpolate unwrapped phase
 * at a given frequency.
 */
static double interpolate_phase_at(const FreqResponse *L, double omega_target)
{
    if (L->n < 2) return carg(L->response[0]);

    size_t i;
    for (i = 0; i < L->n - 1; i++) {
        if (L->omega[i] <= omega_target && L->omega[i+1] >= omega_target)
            break;
    }
    if (i >= L->n - 1) {
        if (omega_target <= L->omega[0]) return carg(L->response[0]);
        return carg(L->response[L->n - 1]);
    }

    double log_w0 = log(L->omega[i]);
    double log_w1 = log(L->omega[i+1]);
    double log_wt = log(omega_target);
    double t = (log_wt - log_w0) / (log_w1 - log_w0);

    double phi0 = carg(L->response[i]);
    double phi1 = carg(L->response[i+1]);

    /* Handle phase wrapping: ensure phi1 is close to phi0 */
    while (phi1 - phi0 > M_PI)  phi1 -= 2.0 * M_PI;
    while (phi1 - phi0 < -M_PI) phi1 += 2.0 * M_PI;

    double phi = phi0 + t * (phi1 - phi0);

    /* Wrap to (-π, π] */
    while (phi > M_PI)  phi -= 2.0 * M_PI;
    while (phi <= -M_PI) phi += 2.0 * M_PI;

    return phi;
}

/**
 * find_crossover_by_magnitude — Bisection search for frequency where |L| = target_mag.
 *
 * Searches within [omega_lo, omega_hi] where the magnitude crosses
 * target_mag. Uses log-frequency bisection.
 */
static int find_crossover_by_magnitude(const FreqResponse *L,
                                        double omega_lo, double omega_hi,
                                        double target_mag,
                                        double *omega_cross)
{
    const int max_iter = 50;
    const double tol = 1e-8;

    double w_lo = omega_lo;
    double w_hi = omega_hi;
    double m_lo = interpolate_mag_at(L, w_lo);
    double m_hi = interpolate_mag_at(L, w_hi);

    /* Check if crossover exists */
    if ((m_lo - target_mag) * (m_hi - target_mag) > 0) {
        return -1; /* No crossover in this interval */
    }

    for (int iter = 0; iter < max_iter; iter++) {
        double w_mid = sqrt(w_lo * w_hi); /* Geometric mean for log scaling */
        double m_mid = interpolate_mag_at(L, w_mid);

        if (fabs(m_mid - target_mag) < tol) {
            *omega_cross = w_mid;
            return 0;
        }

        if ((m_lo - target_mag) * (m_mid - target_mag) < 0) {
            w_hi = w_mid;
            m_hi = m_mid;
        } else {
            w_lo = w_mid;
            m_lo = m_mid;
        }
    }

    *omega_cross = sqrt(w_lo * w_hi);
    return 0;
}

/**
 * norm_phase_diff — Normalize phase difference to (-π, π] range.
 *
 * Returns the signed angular distance from phase p to target,
 * wrapped to (-π, π]. Used for bisection to detect phase crossover.
 */
static double norm_phase_diff(double p, double target)
{
    double d = p - target;
    while (d > M_PI)  d -= 2.0 * M_PI;
    while (d < -M_PI) d += 2.0 * M_PI;
    return d;
}

/**
 * find_crossover_by_phase — Bisection for frequency where phase = target_phase.
 */
static int find_crossover_by_phase(const FreqResponse *L,
                                    double omega_lo, double omega_hi,
                                    double target_phase_rad,
                                    double *omega_cross)
{
    const int max_iter = 50;
    const double tol = 1e-6;

    double w_lo = omega_lo;
    double w_hi = omega_hi;
    double p_lo = interpolate_phase_at(L, w_lo);
    double p_hi = interpolate_phase_at(L, w_hi);

    double d_lo = norm_phase_diff(p_lo, target_phase_rad);
    double d_hi = norm_phase_diff(p_hi, target_phase_rad);

    if (d_lo * d_hi > 0) {
        return -1; /* No crossover */
    }

    for (int iter = 0; iter < max_iter; iter++) {
        double w_mid = sqrt(w_lo * w_hi);
        double p_mid = interpolate_phase_at(L, w_mid);
        double d_mid = norm_phase_diff(p_mid, target_phase_rad);

        if (fabs(d_mid) < tol) {
            *omega_cross = w_mid;
            return 0;
        }

        if (d_lo * d_mid < 0) {
            w_hi = w_mid;
            d_hi = d_mid;
        } else {
            w_lo = w_mid;
            d_lo = d_mid;
        }
    }

    *omega_cross = sqrt(w_lo * w_hi);
    return 0;
}

/* ------------------------------------------------------------------ */
/* L5: Gain and Phase Margin Computation                              */
/* ------------------------------------------------------------------ */

int compute_gain_phase_margin(const FreqResponse *L, GainPhaseMargin *gm_pm)
{
    if (L == NULL || gm_pm == NULL || L->n < 2) return -1;

    memset(gm_pm, 0, sizeof(GainPhaseMargin));
    gm_pm->converged = 1;

    /* Step 1: Compute magnitude and phase at all points */
    size_t n = L->n;
    double *mag = (double *)malloc(n * sizeof(double));
    double *phase_raw = (double *)malloc(n * sizeof(double));
    if (mag == NULL || phase_raw == NULL) {
        free(mag); free(phase_raw);
        return -1;
    }

    for (size_t i = 0; i < n; i++) {
        mag[i] = cabs(L->response[i]);
        phase_raw[i] = carg(L->response[i]);
    }

    /* Find gain crossover(s): |L(jω)| = 1 (0 dB) */
    gm_pm->omega_gc = 0.0;
    int found_gc = 0;
    for (size_t i = 0; i < n - 1; i++) {
        if ((mag[i] - 1.0) * (mag[i+1] - 1.0) <= 0.0 &&
            mag[i] > 1e-10 && mag[i+1] > 1e-10) {
            double w_cross;
            if (find_crossover_by_magnitude(L, L->omega[i], L->omega[i+1],
                                             1.0, &w_cross) == 0) {
                /* Take the highest gain crossover for PM */
                if (w_cross > gm_pm->omega_gc || !found_gc) {
                    gm_pm->omega_gc = w_cross;
                    found_gc = 1;
                }
            }
        }
    }

    /* Find phase crossover(s): ∠L(jω) = -π (-180°) */
    gm_pm->omega_pc = 0.0;
    int found_pc = 0;
    for (size_t i = 0; i < n - 1; i++) {
        double p1 = phase_raw[i];
        double p2 = phase_raw[i+1];

        /* Normalize phase difference */
        double dp = p2 - p1;
        while (dp > M_PI)  dp -= 2.0 * M_PI;
        while (dp < -M_PI) dp += 2.0 * M_PI;
        double p2_adj = p1 + dp;

        /* Check if phase crosses -π */
        double target = -M_PI;
        double need1 = p1 - target;
        double need2 = p2_adj - target;
        while (need1 > M_PI)  need1 -= 2.0 * M_PI;
        while (need1 < -M_PI) need1 += 2.0 * M_PI;
        while (need2 > M_PI)  need2 -= 2.0 * M_PI;
        while (need2 < -M_PI) need2 += 2.0 * M_PI;

        if (need1 * need2 <= 0.0) {
            double w_cross;
            if (find_crossover_by_phase(L, L->omega[i], L->omega[i+1],
                                         target, &w_cross) == 0) {
                if (w_cross > gm_pm->omega_pc || !found_pc) {
                    gm_pm->omega_pc = w_cross;
                    found_pc = 1;
                }
            }
        }
    }

    /* Compute margins */
    if (found_gc) {
        double pm = interpolate_phase_at(L, gm_pm->omega_gc);
        /* PM = π + ∠L(jω_gc) = π + phase at ω_gc */
        gm_pm->phase_margin_rad = M_PI + pm;
        gm_pm->phase_margin_deg = gm_pm->phase_margin_rad * 180.0 / M_PI;
    } else {
        gm_pm->phase_margin_rad = INFINITY;
        gm_pm->phase_margin_deg = INFINITY;
        gm_pm->converged = 0;
    }

    if (found_pc) {
        double gm_mag = interpolate_mag_at(L, gm_pm->omega_pc);
        if (gm_mag > 1e-15) {
            gm_pm->gain_margin = 1.0 / gm_mag;
            gm_pm->gain_margin_dB = 20.0 * log10(gm_pm->gain_margin);
        } else {
            gm_pm->gain_margin = INFINITY;
            gm_pm->gain_margin_dB = INFINITY;
        }
    } else {
        gm_pm->gain_margin = INFINITY;
        gm_pm->gain_margin_dB = INFINITY;
    }

    free(mag);
    free(phase_raw);
    return 0;
}

/* ------------------------------------------------------------------ */
/* L5: Delay Margin                                                   */
/* ------------------------------------------------------------------ */

int compute_delay_margin(const GainPhaseMargin *gm_pm, DelayMargin *dm)
{
    if (gm_pm == NULL || dm == NULL) return -1;

    memset(dm, 0, sizeof(DelayMargin));

    dm->phase_margin_rad = gm_pm->phase_margin_rad;
    dm->omega_gc = gm_pm->omega_gc;

    if (isinf(gm_pm->phase_margin_rad) || gm_pm->omega_gc <= 1e-15) {
        dm->delay_margin_sec = INFINITY;
    } else {
        /* τ_max = PM / ω_gc */
        dm->delay_margin_sec = gm_pm->phase_margin_rad / gm_pm->omega_gc;
    }

    return 0;
}

/* ------------------------------------------------------------------ */
/* L5: Vector Margin (Modulus Margin)                                 */
/* ------------------------------------------------------------------ */

int compute_vector_margin(const FreqResponse *L, VectorMargin *vm)
{
    if (L == NULL || vm == NULL || L->n == 0) return -1;

    memset(vm, 0, sizeof(VectorMargin));

    double min_dist = INFINITY;
    double omega_min = 0.0;

    for (size_t i = 0; i < L->n; i++) {
        /* |1 + L(jω)| */
        double complex one_plus_L = 1.0 + L->response[i];
        double dist = cabs(one_plus_L);

        if (dist < min_dist) {
            min_dist = dist;
            omega_min = L->omega[i];
        }
    }

    vm->vector_margin = min_dist;
    vm->omega_vm = omega_min;

    /* Ms = 1 / VM */
    if (min_dist > 1e-15) {
        vm->Ms = 1.0 / min_dist;
    } else {
        vm->Ms = INFINITY; /* Closed loop unstable or marginally stable */
    }

    return 0;
}

/* ------------------------------------------------------------------ */
/* L5: Disk Margin                                                    */
/* ------------------------------------------------------------------ */

int compute_disk_margin(const FreqResponse *L, DiskMargin *dm_out)
{
    if (L == NULL || dm_out == NULL || L->n == 0) return -1;

    memset(dm_out, 0, sizeof(DiskMargin));

    /* The disk margin D is the distance from -1 to the Nyquist curve
     * in the chordal metric. D = min_ω |1 + L| / sqrt(1 + |L|²)
     *
     * Actually, the standard disk margin is:
     *   D = min_ω |1 + L(jω)| = VM (same as vector margin for SISO)
     *
     * The guaranteed simultaneous margins from disk D:
     *   GM_guaranteed_dB ≥ 20 log10((1+D)/(1-D))  for D < 1
     *   PM_guaranteed_deg ≥ 2 arcsin(D) * 180/π   for D < 1
     */

    /* Compute VM first */
    double min_dist = INFINITY;
    double worst_T = 0.0;

    for (size_t i = 0; i < L->n; i++) {
        double complex one_plus_L = 1.0 + L->response[i];
        double dist = cabs(one_plus_L);

        if (dist < min_dist) {
            min_dist = dist;
            /* T = L/(1+L) */
            double complex T_val = L->response[i] / one_plus_L;
            worst_T = cabs(T_val);
        }
    }

    dm_out->disk_margin_rad = min_dist;
    dm_out->disk_center = -1.0;

    if (min_dist < 1.0 && min_dist > 0.0) {
        double D = min_dist;
        dm_out->guaranteed_gm_dB = 20.0 * log10((1.0 + D) / (1.0 - D));
        dm_out->guaranteed_pm_deg = 2.0 * asin(D) * 180.0 / M_PI;
    } else if (min_dist >= 1.0) {
        /* Disk radius > 1: margins are infinite */
        dm_out->guaranteed_gm_dB = INFINITY;
        dm_out->guaranteed_pm_deg = 180.0; /* Maximum possible */
    } else {
        dm_out->guaranteed_gm_dB = 0.0;
        dm_out->guaranteed_pm_deg = 0.0;
    }

    dm_out->worst_case_T = worst_T;

    return 0;
}

/* ------------------------------------------------------------------ */
/* Full robustness analysis                                           */
/* ------------------------------------------------------------------ */

int robustness_analyze(const FreqResponse *L, RobustnessReport *report)
{
    if (L == NULL || report == NULL || L->n < 2) return -1;

    memset(report, 0, sizeof(RobustnessReport));

    int ret = 0;

    ret |= compute_gain_phase_margin(L, &report->gm_pm);
    ret |= compute_delay_margin(&report->gm_pm, &report->delay);
    ret |= compute_vector_margin(L, &report->vector);
    ret |= compute_disk_margin(L, &report->disk);

    report->Ms = report->vector.Ms;

    /* Compute Mt = max |T| = max |L/(1+L)| */
    double max_T = 0.0;
    for (size_t i = 0; i < L->n; i++) {
        double complex one_plus_L = 1.0 + L->response[i];
        if (cabs(one_plus_L) > 1e-15) {
            double complex T_val = L->response[i] / one_plus_L;
            double mag_T = cabs(T_val);
            if (mag_T > max_T) max_T = mag_T;
        }
    }
    report->Mt = max_T;

    /* Estimate closed-loop bandwidth: frequency where |T| crosses 0.707 */
    report->bandwidth = 0.0;
    for (size_t i = 0; i < L->n; i++) {
        double complex one_plus_L = 1.0 + L->response[i];
        if (cabs(one_plus_L) > 1e-15) {
            double complex T_val = L->response[i] / one_plus_L;
            if (cabs(T_val) <= 0.7071 && report->bandwidth == 0.0 && i > 0) {
                /* Linear interpolation for -3dB crossing */
                double complex T_prev, one_plus_L_prev;
                one_plus_L_prev = 1.0 + L->response[i-1];
                T_prev = L->response[i-1] / one_plus_L_prev;
                double m0 = cabs(T_prev);
                double m1 = cabs(T_val);
                if (m0 > 0.7071 && m1 <= 0.7071) {
                    double t = (0.7071 - m0) / (m1 - m0);
                    report->bandwidth = L->omega[i-1] +
                        t * (L->omega[i] - L->omega[i-1]);
                }
            }
        }
    }

    return (ret != 0) ? -1 : 0;
}

/* ------------------------------------------------------------------ */
/* Frequency grid generation                                          */
/* ------------------------------------------------------------------ */

FreqResponse *freqresponse_alloc(size_t n)
{
    if (n == 0) return NULL;

    FreqResponse *fr = (FreqResponse *)malloc(sizeof(FreqResponse));
    if (fr == NULL) return NULL;

    fr->n = n;
    fr->omega = (double *)malloc(n * sizeof(double));
    fr->response = (double complex *)malloc(n * sizeof(double complex));

    if (fr->omega == NULL || fr->response == NULL) {
        free(fr->omega);
        free(fr->response);
        free(fr);
        return NULL;
    }

    memset(fr->omega, 0, n * sizeof(double));
    memset(fr->response, 0, n * sizeof(double complex));

    return fr;
}

void freqresponse_free(FreqResponse *fr)
{
    if (fr == NULL) return;
    free(fr->omega);
    free(fr->response);
    free(fr);
}

int freqresponse_generate_log(const FreqRange *range, double **omegas,
                               size_t *n_out)
{
    if (range == NULL || omegas == NULL || n_out == NULL) return -1;
    if (range->n_points < 2) return -1;
    if (range->log_min >= range->log_max) return -1;

    int n = range->n_points;
    double *w = (double *)malloc(n * sizeof(double));
    if (w == NULL) return -1;

    double step = (range->log_max - range->log_min) / (n - 1);
    for (int i = 0; i < n; i++) {
        w[i] = pow(10.0, range->log_min + i * step);
    }

    *omegas = w;
    *n_out = n;
    return 0;
}

/* ------------------------------------------------------------------ */
/* Nyquist encirclement checking                                      */
/* ------------------------------------------------------------------ */

int check_nyquist_encirclements(const FreqResponse *L, int rhs_poles_L,
                                 int *Z)
{
    if (L == NULL || Z == NULL || L->n < 3) return -1;

    /* Count net CCW encirclements of -1 by tracking cumulative
     * angle change of 1 + L(jω) along the Nyquist contour.
     *
     * For discrete data, count signed crossings of the negative
     * real axis to the left of -1.
     */

    int encirclements = 0;
    double prev_real = creal(L->response[0]);
    double prev_imag = cimag(L->response[0]);

    for (size_t i = 1; i < L->n; i++) {
        double cur_real = creal(L->response[i]);
        double cur_imag = cimag(L->response[i]);

        /* Check for crossing of negative real axis left of -1 */
        if (prev_imag * cur_imag < 0.0) {
            /* Interpolate to find crossing point */
            double t = prev_imag / (prev_imag - cur_imag);
            double cross_real = prev_real + t * (cur_real - prev_real);

            if (cross_real < -1.0) {
                /* Crossing left of -1: count it */
                if (prev_imag > 0.0 && cur_imag < 0.0) {
                    encirclements++; /* CCW: + to - is clockwise in standard */
                } else if (prev_imag < 0.0 && cur_imag > 0.0) {
                    encirclements--; /* CW crossing counted as negative */
                }
            }
        }

        prev_real = cur_real;
        prev_imag = cur_imag;
    }

    /* For the full Nyquist contour (including ω < 0 mirror),
     * the total N should be doubled. Adjust sign convention:
     * CCW encirclements are positive. Standard convention:
     * N = (number of CCW encirclements of -1)
     *
     * We track crossings: imag going from + to - while real < -1
     * = clockwise encirclement, counted as -1 each.
     *
     * Nyquist: Z = N + P → Z_rhp = P + N (using our counting)
     */

    *Z = rhs_poles_L + encirclements;

    return 0;
}

/* ------------------------------------------------------------------ */
/* Stability classification                                            */
/* ------------------------------------------------------------------ */

const char *classify_stability_from_margins(const RobustnessReport *report,
                                             int rhs_poles_L)
{
    if (report == NULL) return "INVALID";

    /* Classical gain/phase margin check */
    int gm_ok = (report->gm_pm.gain_margin > 1.0 ||
                 isinf(report->gm_pm.gain_margin));
    int pm_ok = (report->gm_pm.phase_margin_deg > 0.0 ||
                 isinf(report->gm_pm.phase_margin_deg));

    /* Vector margin check: VM > 0 means stable */
    int vm_ok = (report->vector.vector_margin > 0.0);

    /* Ms check: Ms < 2 is standard */
    int ms_good = (report->Ms < 2.0);

    if (!gm_ok && rhs_poles_L == 0) {
        return "UNSTABLE (GM <= 1, stable open-loop)";
    }
    if (!pm_ok && rhs_poles_L == 0) {
        return "UNSTABLE (PM <= 0, stable open-loop)";
    }
    if (!vm_ok) {
        return "MARGINALLY STABLE OR UNSTABLE (VM = 0)";
    }
    if (report->Ms >= 6.0) {
        return "FRAGILE (Ms >= 6, near instability)";
    }
    if (!ms_good) {
        return "POOR ROBUSTNESS (2 <= Ms < 6)";
    }
    if (report->gm_pm.phase_margin_deg >= 45.0 &&
        report->gm_pm.gain_margin >= 3.0) {
        return "GOOD ROBUSTNESS (PM>=45°, GM>=3)";
    }
    if (report->gm_pm.phase_margin_deg >= 30.0 &&
        report->gm_pm.gain_margin >= 2.0) {
        return "ADEQUATE ROBUSTNESS (PM>=30°, GM>=2)";
    }

    return "MARGINAL (check Nyquist criterion)";
}

/* ------------------------------------------------------------------ */
/* Reporting                                                          */
/* ------------------------------------------------------------------ */

void print_robustness_report(const RobustnessReport *report)
{
    if (report == NULL) {
        printf("No robustness report available.\n");
        return;
    }

    printf("============================================================\n");
    printf("            FREQUENCY DOMAIN ROBUSTNESS REPORT              \n");
    printf("============================================================\n");
    printf("\n--- Classical Margins ---\n");
    printf("  Gain Margin:       ");
    if (isinf(report->gm_pm.gain_margin)) {
        printf("INFINITE\n");
    } else {
        printf("%.4f (%.2f dB)\n",
               report->gm_pm.gain_margin, report->gm_pm.gain_margin_dB);
    }
    printf("  Phase Margin:      %.2f deg (%.4f rad)\n",
           report->gm_pm.phase_margin_deg, report->gm_pm.phase_margin_rad);
    printf("  Gain Crossover:    %.4f rad/s\n", report->gm_pm.omega_gc);
    printf("  Phase Crossover:   %.4f rad/s\n", report->gm_pm.omega_pc);

    printf("\n--- Delay Margin ---\n");
    printf("  Max Delay:         %.6f sec\n", report->delay.delay_margin_sec);

    printf("\n--- Vector Margin (Modulus Margin) ---\n");
    printf("  Vector Margin:     %.4f\n", report->vector.vector_margin);
    printf("  Peak Sensitivity:  %.4f (Ms = 1/VM)\n", report->vector.Ms);
    printf("  VM Frequency:      %.4f rad/s\n", report->vector.omega_vm);

    printf("\n--- Disk Margin ---\n");
    printf("  Disk Radius:       %.4f\n", report->disk.disk_margin_rad);
    printf("  Guaranteed GM:     %.2f dB\n", report->disk.guaranteed_gm_dB);
    printf("  Guaranteed PM:     %.2f deg\n", report->disk.guaranteed_pm_deg);
    printf("  Worst-case |T|:    %.4f\n", report->disk.worst_case_T);

    printf("\n--- Summary ---\n");
    printf("  Ms (peak S):       %.4f\n", report->Ms);
    printf("  Mt (peak T):       %.4f\n", report->Mt);
    printf("  Bandwidth (-3dB):  %.4f rad/s\n", report->bandwidth);

    const char *verdict = classify_stability_from_margins(report, 0);
    printf("  Verdict:           %s\n", verdict);
    printf("============================================================\n");
}
