/**
 * gain_phase_margin.c — Gain and Phase Margin Computation
 *
 * Implements the core algorithms for computing gain margin, phase
 * margin, delay margin, and vector margin from frequency response data.
 *
 * Theory (L4):
 *   - GM = 1/|L(jω_pc)| where ∠L(jω_pc) = -180°
 *   - PM = 180° + ∠L(jω_gc) where |L(jω_gc)| = 1
 *   - Delay margin: τ_max = PM_rad / ω_gc
 *   - Vector margin: VM = min_ω |1 + L(jω)|
 *
 * Crossover Detection (L5):
 *   Gain crossings are found where |L(jω)| - 1 changes sign.
 *   Phase crossings are found where Im[L(jω)] changes sign
 *   while Re[L(jω)] < 0 (ensuring the -180° branch).
 *
 *   Linear interpolation is used between frequency samples to
 *   refine crossing frequency estimates beyond grid resolution.
 *
 * Reference:
 *   - Ogata (2010), Ch.10
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6
 *   - Astrom & Murray (2008), Ch.9
 *   - Nise (2019), Ch.11
 *
 * Complexity:
 *   - Crossover detection: O(n) single pass
 *   - Margin computation: O(n) evaluation at all frequencies
 *   - Vector margin: O(n) minimum search
 */

#include "gain_phase_margin.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* Frequency Response Memory Management                                */
/* ------------------------------------------------------------------ */

FrequencyResponse *freq_response_alloc(size_t n) {
    if (n == 0) return NULL;
    FrequencyResponse *fr = calloc(1, sizeof(FrequencyResponse));
    if (!fr) return NULL;
    fr->omega      = calloc(n, sizeof(double));
    fr->real_part  = calloc(n, sizeof(double));
    fr->imag_part  = calloc(n, sizeof(double));
    fr->magnitude  = calloc(n, sizeof(double));
    fr->phase      = calloc(n, sizeof(double));
    if (!fr->omega || !fr->real_part || !fr->imag_part
        || !fr->magnitude || !fr->phase) {
        freq_response_free(fr);
        return NULL;
    }
    fr->n        = n;
    fr->capacity = n;
    fr->owned    = 1;
    return fr;
}

void freq_response_free(FrequencyResponse *fr) {
    if (!fr) return;
    if (fr->owned) {
        free(fr->omega);
        free(fr->real_part);
        free(fr->imag_part);
        free(fr->magnitude);
        free(fr->phase);
    }
    free(fr);
}

int freq_response_compute_magnitude(FrequencyResponse *fr) {
    if (!fr || fr->n == 0) return -1;
    for (size_t i = 0; i < fr->n; i++) {
        fr->magnitude[i] = hypot(fr->real_part[i], fr->imag_part[i]);
        fr->phase[i]     = atan2(fr->imag_part[i], fr->real_part[i]);
    }
    return 0;
}

double freq_response_mag_to_db(double mag) {
    if (mag < 1e-10) return -200.0;
    return 20.0 * log10(mag);
}

double freq_response_db_to_mag(double db) {
    return pow(10.0, db / 20.0);
}

/* ------------------------------------------------------------------ */
/* Crossover Detection                                                 */
/* ------------------------------------------------------------------ */

int find_gain_crossovers(const FrequencyResponse *L,
                         int *cross_idx, int max_cross, int *n_cross) {
    if (!L || !cross_idx || !n_cross || L->n < 2) return -1;
    *n_cross = 0;
    for (size_t i = 0; i < L->n - 1; i++) {
        if (*n_cross >= max_cross) break;
        double a = L->magnitude[i] - 1.0;
        double b = L->magnitude[i + 1] - 1.0;
        if (a * b <= 0.0) {
            cross_idx[*n_cross] = (int)i;
            (*n_cross)++;
        }
    }
    return 0;
}

int find_phase_crossovers(const FrequencyResponse *L,
                          int *cross_idx, int max_cross, int *n_cross) {
    if (!L || !cross_idx || !n_cross || L->n < 2) return -1;
    *n_cross = 0;
    for (size_t i = 0; i < L->n - 1; i++) {
        if (*n_cross >= max_cross) break;
        /* Phase crossing at -180° means Im[L] crosses 0 with Re[L] < 0 */
        double a = L->imag_part[i];
        double b = L->imag_part[i + 1];
        if ((a <= 0.0 && b > 0.0) || (a >= 0.0 && b < 0.0)) {
            /* Check that Re is negative at crossing (otherwise it's 0°) */
            double t = fabs(a) / (fabs(a) + fabs(b));
            double re_mid = L->real_part[i] + t * (L->real_part[i + 1] - L->real_part[i]);
            if (re_mid < 0.0) {
                cross_idx[*n_cross] = (int)i;
                (*n_cross)++;
            }
        }
    }
    return 0;
}

int interpolate_crossover(const FrequencyResponse *L, int idx, int mode,
                          double *omega_out) {
    if (!L || !omega_out || idx < 0 || idx >= (int)L->n - 1) return -1;
    if (L->omega[idx] >= L->omega[idx + 1]) return -1;

    if (mode == 0) {
        /* Gain crossing: interpolate |L|² - 1 = 0 */
        double mag0 = L->magnitude[idx];
        double mag1 = L->magnitude[idx + 1];
        double f0 = mag0 - 1.0;
        double f1 = mag1 - 1.0;
        if (fabs(f1 - f0) < 1e-15) {
            *omega_out = 0.5 * (L->omega[idx] + L->omega[idx + 1]);
            return 0;
        }
        double alpha = -f0 / (f1 - f0);
        if (alpha < 0.0) alpha = 0.0;
        if (alpha > 1.0) alpha = 1.0;
        *omega_out = L->omega[idx] * (1.0 - alpha) + L->omega[idx + 1] * alpha;
    } else {
        /* Phase crossing: interpolate Im[L] = 0 */
        double im0 = L->imag_part[idx];
        double im1 = L->imag_part[idx + 1];
        if (fabs(im1 - im0) < 1e-15) {
            *omega_out = 0.5 * (L->omega[idx] + L->omega[idx + 1]);
            return 0;
        }
        double alpha = -im0 / (im1 - im0);
        if (alpha < 0.0) alpha = 0.0;
        if (alpha > 1.0) alpha = 1.0;
        *omega_out = L->omega[idx] * (1.0 - alpha) + L->omega[idx + 1] * alpha;
    }
    return 0;
}

/* ------------------------------------------------------------------ */
/* Gain Margin Computation                                             */
/* ------------------------------------------------------------------ */

int compute_gain_margin(const FrequencyResponse *L, GainMargin *gm) {
    if (!L || !gm || L->n == 0) return -2;
    memset(gm, 0, sizeof(GainMargin));

    int cross_idx[64];
    int n_cross = 0;
    find_phase_crossovers(L, cross_idx, 64, &n_cross);

    gm->n_crossings = n_cross;
    if (n_cross == 0) {
        /* No phase crossover → infinite gain margin (stable for all gains) */
        gm->gm_linear = INFINITY;
        gm->gm_db     = INFINITY;
        gm->omega_phase_cross = 0.0;
        gm->min_gm_db = INFINITY;
        gm->max_gm_db = INFINITY;
        gm->is_conditional = 0;
        return 0;
    }

    /* Evaluate GM at each phase crossover and find the critical ones */
    double min_gm_lin = INFINITY, max_gm_lin = 0.0;
    int primary_idx = cross_idx[0];
    double primary_omega = 0.0;

    for (int k = 0; k < n_cross; k++) {
        int i = cross_idx[k];
        double omega_pc;
        interpolate_crossover(L, i, 1, &omega_pc);

        /* Magnitude at phase crossover (interpolated) */
        double log_om0 = log(L->omega[i]);
        double log_om1 = log(L->omega[i + 1]);
        double log_om_pc = log(omega_pc);
        double t = (log_om_pc - log_om0) / (log_om1 - log_om0);
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;
        double mag_pc = L->magnitude[i] + t * (L->magnitude[i + 1] - L->magnitude[i]);
        if (mag_pc < 1e-15) mag_pc = 1e-15;

        double gm_lin = 1.0 / mag_pc;

        if (gm_lin < min_gm_lin) {
            min_gm_lin = gm_lin;
            primary_idx = i;
            primary_omega = omega_pc;
        }
        if (gm_lin > max_gm_lin) {
            max_gm_lin = gm_lin;
        }
    }

    gm->omega_phase_cross = primary_omega;
    gm->mag_at_cross = 1.0 / min_gm_lin;
    gm->gm_linear = min_gm_lin;
    gm->gm_db     = freq_response_mag_to_db(min_gm_lin);
    gm->phase_at_cross = L->phase[primary_idx];
    gm->crossing_index = primary_idx;

    gm->min_gm_db = freq_response_mag_to_db(min_gm_lin);
    gm->max_gm_db = freq_response_mag_to_db(max_gm_lin);

    /* Conditional stability: more than 2 phase crossings */
    gm->is_conditional = (n_cross >= 3) ? 1 : 0;

    return 0;
}

/* ------------------------------------------------------------------ */
/* Phase Margin Computation                                            */
/* ------------------------------------------------------------------ */

int compute_phase_margin(const FrequencyResponse *L, PhaseMargin *pm) {
    if (!L || !pm || L->n == 0) return -2;
    memset(pm, 0, sizeof(PhaseMargin));

    int cross_idx[64];
    int n_cross = 0;
    find_gain_crossovers(L, cross_idx, 64, &n_cross);

    pm->n_crossings = n_cross;
    if (n_cross == 0) {
        /* No gain crossover → PM is undefined or infinite */
        pm->pm_deg = INFINITY;
        pm->pm_rad = INFINITY;
        pm->omega_gain_cross = 0.0;
        pm->delay_margin = INFINITY;
        pm->is_conditional = 0;
        return 0;
    }

    /* Find the highest-frequency gain crossover (critical for PM) */
    int primary_idx = cross_idx[0];
    double primary_omega = 0.0;
    double highest_omega = 0.0;

    for (int k = 0; k < n_cross; k++) {
        int i = cross_idx[k];
        double omega_gc;
        interpolate_crossover(L, i, 0, &omega_gc);
        if (omega_gc > highest_omega) {
            highest_omega = omega_gc;
            primary_idx = i;
            primary_omega = omega_gc;
        }
    }

    pm->omega_gain_cross = primary_omega;

    /* Phase at gain crossover (interpolated) */
    double log_om0 = log(L->omega[primary_idx]);
    double log_om1 = log(L->omega[primary_idx + 1]);
    if (L->omega[primary_idx + 1] <= L->omega[primary_idx]) {
        pm->phase_at_cross = L->phase[primary_idx] * 180.0 / M_PI;
    } else {
        double log_om_gc = log(primary_omega);
        double t = (log_om_gc - log_om0) / (log_om1 - log_om0);
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;
        double phase_rad = L->phase[primary_idx]
                         + t * (L->phase[primary_idx + 1] - L->phase[primary_idx]);
        pm->phase_at_cross = phase_rad * 180.0 / M_PI;
    }

    /* PM = 180° + ∠L(jω_gc) */
    pm->pm_deg = 180.0 + pm->phase_at_cross;
    pm->pm_rad = pm->pm_deg * M_PI / 180.0;
    pm->mag_at_cross = L->magnitude[primary_idx];
    pm->crossing_index = primary_idx;

    /* Conditional: more than 2 gain crossings */
    pm->is_conditional = (n_cross >= 3) ? 1 : 0;

    /* Delay margin */
    if (pm->pm_rad > 0.0 && pm->omega_gain_cross > 0.0) {
        pm->delay_margin = pm->pm_rad / pm->omega_gain_cross;
    } else {
        pm->delay_margin = 0.0;
    }

    pm->pm_45_ratio = pm->pm_deg / 45.0;

    return 0;
}

/* ------------------------------------------------------------------ */
/* Combined Stability Margins                                          */
/* ------------------------------------------------------------------ */

int compute_stability_margins(const FrequencyResponse *L, StabilityMargins *sm) {
    if (!L || !sm || L->n == 0) return -1;
    memset(sm, 0, sizeof(StabilityMargins));

    compute_gain_margin(L, &sm->gm);
    compute_phase_margin(L, &sm->pm);

    /* Vector margin: min |1 + L(jω)| */
    double vm_min = INFINITY;
    for (size_t i = 0; i < L->n; i++) {
        double one_plus_re = 1.0 + L->real_part[i];
        double one_plus_im = L->imag_part[i];
        double dist = hypot(one_plus_re, one_plus_im);
        if (dist < vm_min) vm_min = dist;
    }
    sm->vector_margin = vm_min;

    /* Sensitivity and complementary sensitivity peaks */
    double ms_max = 0.0, mt_max = 0.0;
    for (size_t i = 0; i < L->n; i++) {
        double re = L->real_part[i], im = L->imag_part[i];
        double denom_re = 1.0 + re;
        double denom_im = im;
        double denom_mag = hypot(denom_re, denom_im);
        if (denom_mag > 1e-15) {
            double s_mag = 1.0 / denom_mag;
            if (s_mag > ms_max) ms_max = s_mag;
            double t_mag = hypot(re, im) / denom_mag;
            if (t_mag > mt_max) mt_max = t_mag;
        }
    }
    sm->sensitivity_peak = ms_max;
    sm->compl_sens_peak = mt_max;

    /* Margin adequacy checks */
    sm->gm_adequate = (sm->gm.gm_db >= 6.0) ? 1 : 0;
    sm->pm_adequate = (sm->pm.pm_deg >= 30.0) ? 1 : 0;
    sm->margins_ok  = (sm->gm_adequate && sm->pm_adequate) ? 1 : 0;

    /* Stability determination */
    if (isinf(sm->gm.gm_db) && isinf(sm->pm.pm_deg)) {
        sm->is_stable = 1;
        sm->stability_label = "Stable (infinite margins)";
    } else if (sm->gm.gm_db < 0.0 || sm->pm.pm_deg < 0.0) {
        sm->is_stable = 0;
        sm->stability_label = "Unstable (negative margins)";
    } else if (sm->gm.gm_db >= 0.0 && sm->pm.pm_deg >= 0.0) {
        sm->is_stable = 1;
        if (sm->gm.is_conditional) {
            sm->stability_label = "Conditionally stable";
        } else {
            sm->stability_label = "Stable (positive margins)";
        }
    } else {
        sm->is_stable = 0;
        sm->stability_label = "Unknown";
    }

    return 0;
}

/* ------------------------------------------------------------------ */
/* Delay Margin Computation                                            */
/* ------------------------------------------------------------------ */

int compute_delay_margin(const PhaseMargin *pm, DelayMargin *dm) {
    if (!pm || !dm) return -1;
    memset(dm, 0, sizeof(DelayMargin));
    if (pm->omega_gain_cross <= 0.0 || pm->pm_rad <= 0.0) return -1;

    dm->max_delay_s     = pm->pm_rad / pm->omega_gain_cross;
    dm->omega_critical  = pm->omega_gain_cross;
    dm->phase_margin_rad = pm->pm_rad;
    dm->binding_crossing = pm->crossing_index;
    return 0;
}

/* ------------------------------------------------------------------ */
/* Vector Margin Computation                                           */
/* ------------------------------------------------------------------ */

int compute_vector_margin(const FrequencyResponse *L, VectorMargin *vm) {
    if (!L || !vm || L->n == 0) return -1;
    memset(vm, 0, sizeof(VectorMargin));

    double min_dist = INFINITY;
    size_t min_idx = 0;

    for (size_t i = 0; i < L->n; i++) {
        double dx = L->real_part[i] - (-1.0);
        double dy = L->imag_part[i] - 0.0;
        double dist = hypot(dx, dy);
        if (dist < min_dist) {
            min_dist = dist;
            min_idx = i;
        }
    }

    /* Refine with interpolation around minimum */
    if (min_idx > 0 && min_idx < L->n - 1) {
        /* Quadratic fit near minimum to improve accuracy */
        double d0 = hypot(L->real_part[min_idx - 1] + 1.0, L->imag_part[min_idx - 1]);
        double d1 = min_dist;
        double d2 = hypot(L->real_part[min_idx + 1] + 1.0, L->imag_part[min_idx + 1]);
        double log_om0 = log(L->omega[min_idx - 1]);
        double log_om1 = log(L->omega[min_idx]);
        double log_om2 = log(L->omega[min_idx + 1]);
        double h1 = log_om1 - log_om0;
        double h2 = log_om2 - log_om1;
        if (h1 > 0 && h2 > 0) {
            double a = ((d2 - d1) / h2 - (d1 - d0) / h1) / (h1 + h2);
            double b = (d1 - d0) / h1 - a * h1;
            if (fabs(a) > 1e-15) {
                double log_om_min = log_om1 - b / (2.0 * a);
                vm->omega_vm = exp(log_om_min);
                /* Clamp to reasonable range */
                if (vm->omega_vm < L->omega[min_idx - 1]) vm->omega_vm = L->omega[min_idx - 1];
                if (vm->omega_vm > L->omega[min_idx + 1]) vm->omega_vm = L->omega[min_idx + 1];
                /* Estimate VM at refined omega */
                double t_q = (log(vm->omega_vm) - log_om1) / h2;
                if (t_q < 0) t_q = (log(vm->omega_vm) - log_om0) / h1;
                vm->vm = d1 + a * (log(vm->omega_vm) - log_om1)
                            * (log(vm->omega_vm) - log_om1);
                if (vm->vm < 0) vm->vm = min_dist;
            } else {
                vm->vm = min_dist;
                vm->omega_vm = L->omega[min_idx];
            }
        } else {
            vm->vm = min_dist;
            vm->omega_vm = L->omega[min_idx];
        }
    } else {
        vm->vm = min_dist;
        vm->omega_vm = L->omega[min_idx];
    }

    vm->real_at_vm = L->real_part[min_idx];
    vm->imag_at_vm = L->imag_part[min_idx];

    if (vm->vm > 0.0) {
        vm->ms = 1.0 / vm->vm;
    } else {
        vm->ms = INFINITY;
    }

    /* Check convexity: second derivative of distance near minimum */
    if (min_idx > 0 && min_idx < L->n - 1) {
        double d0 = hypot(L->real_part[min_idx - 1] + 1.0, L->imag_part[min_idx - 1]);
        double d2 = hypot(L->real_part[min_idx + 1] + 1.0, L->imag_part[min_idx + 1]);
        vm->is_convex = (d0 >= min_dist && d2 >= min_dist) ? 1 : 0;
    } else {
        vm->is_convex = 1;
    }

    return 0;
}

/* ------------------------------------------------------------------ */
/* Margin Quality Classification                                       */
/* ------------------------------------------------------------------ */

MarginQuality classify_margin_quality(double gm_db, double pm_deg) {
    if (gm_db <= 0.0 || pm_deg <= 0.0) return MARGIN_QUALITY_UNSTABLE;
    if (gm_db >= 12.0 && pm_deg >= 60.0) return MARGIN_QUALITY_EXCELLENT;
    if (gm_db >= 8.0  && pm_deg >= 45.0) return MARGIN_QUALITY_GOOD;
    if (gm_db >= 6.0  && pm_deg >= 30.0) return MARGIN_QUALITY_ADEQUATE;
    if (gm_db >= 3.0  && pm_deg >= 15.0) return MARGIN_QUALITY_MARGINAL;
    return MARGIN_QUALITY_POOR;
}

StabilityType classify_stability_type(const StabilityMargins *sm, int is_min_phase) {
    if (!sm) return STABILITY_UNSTABLE;
    if (sm->gm.is_conditional) return STABILITY_CONDITIONAL;
    if (fabs(sm->gm.gm_db) < 0.01 || fabs(sm->pm.pm_deg) < 0.1) return STABILITY_MARGINAL;
    if (!sm->is_stable) return STABILITY_UNSTABLE;
    return is_min_phase ? STABILITY_STABLE_MIN_PHASE : STABILITY_STABLE_NON_MIN_PH;
}

const char *margins_to_string(double gm_db, double pm_deg) {
    static char buf[128];
    if (isinf(gm_db) && isinf(pm_deg)) {
        snprintf(buf, sizeof(buf), "GM = ∞ dB, PM = ∞°");
    } else if (isinf(gm_db)) {
        snprintf(buf, sizeof(buf), "GM = ∞ dB, PM = %.1f°", pm_deg);
    } else if (isinf(pm_deg)) {
        snprintf(buf, sizeof(buf), "GM = %.1f dB, PM = ∞°", gm_db);
    } else {
        snprintf(buf, sizeof(buf), "GM = %.1f dB, PM = %.1f°", gm_db, pm_deg);
    }
    return buf;
}

void print_margins_report(const StabilityMargins *sm) {
    if (!sm) { printf("NULL margins\n"); return; }
    printf("=== Stability Margins Report ===\n");
    printf("Gain Margin:     %.2f dB  (linear: %.3f)  @ ω_pc = %.3f rad/s\n",
           sm->gm.gm_db, sm->gm.gm_linear, sm->gm.omega_phase_cross);
    printf("Phase Margin:    %.2f°    (%.3f rad)     @ ω_gc = %.3f rad/s\n",
           sm->pm.pm_deg, sm->pm.pm_rad, sm->pm.omega_gain_cross);
    printf("Delay Margin:    %.6f s\n", sm->pm.delay_margin);
    printf("Vector Margin:   %.4f  (Ms = %.2f)\n", sm->vector_margin, sm->sensitivity_peak);
    printf("Sens. Peak Ms:   %.2f\n", sm->sensitivity_peak);
    printf("Comp. Sens. Mt:  %.2f\n", sm->compl_sens_peak);
    printf("GM Adequate (≥6dB):  %s\n", sm->gm_adequate ? "YES" : "NO");
    printf("PM Adequate (≥30°):  %s\n", sm->pm_adequate ? "YES" : "NO");
    printf("Overall:         %s\n", sm->stability_label);
    MarginQuality mq = classify_margin_quality(sm->gm.gm_db, sm->pm.pm_deg);
    const char *qual_str[] = {"Excellent","Good","Adequate","Marginal","Poor","Unstable"};
    printf("Quality:         %s\n", qual_str[mq]);
    printf("================================\n");
}

/* ------------------------------------------------------------------ */
/* Bandwidth and Crossover Relations                                   */
/* ------------------------------------------------------------------ */

double find_bandwidth(const FrequencyResponse *T) {
    if (!T || T->n == 0) return -1.0;
    double target = 1.0 / sqrt(2.0); /* -3 dB = 0.707 */
    /* Find last crossing of |T| down through -3 dB */
    int last_cross = -1;
    for (size_t i = 0; i < T->n - 1; i++) {
        double a = T->magnitude[i] - target;
        double b = T->magnitude[i + 1] - target;
        if (a >= 0.0 && b <= 0.0) last_cross = (int)i;
    }
    if (last_cross < 0) return -1.0;
    double alpha = (target - T->magnitude[last_cross])
                 / (T->magnitude[last_cross + 1] - T->magnitude[last_cross]);
    if (alpha < 0.0) alpha = 0.0;
    if (alpha > 1.0) alpha = 1.0;
    return T->omega[last_cross] * (1.0 - alpha) + T->omega[last_cross + 1] * alpha;
}

double compute_margin_to_damping(double pm_deg) {
    /* ζ ≈ PM/100 for second-order dominant, valid for PM < 70° */
    if (pm_deg <= 0.0) return 0.0;
    if (pm_deg >= 90.0) return 1.0;
    return pm_deg / 100.0;
}

double compute_margin_to_overshoot(double pm_deg) {
    double zeta = compute_margin_to_damping(pm_deg);
    if (zeta <= 0.0) return 100.0;
    if (zeta >= 1.0) return 0.0;
    return 100.0 * exp(-M_PI * zeta / sqrt(1.0 - zeta * zeta));
}

double compute_required_pm_for_overshoot(double overshoot_percent) {
    if (overshoot_percent <= 0.0) return 90.0;
    if (overshoot_percent >= 100.0) return 0.0;
    /* Invert: OS = 100·exp(-π·ζ/√(1-ζ²)) → ζ = -ln(OS/100)/√(π²+ln²(OS/100)) */
    double ln_os = log(overshoot_percent / 100.0);
    double zeta = -ln_os / sqrt(M_PI * M_PI + ln_os * ln_os);
    return zeta * 100.0;
}
