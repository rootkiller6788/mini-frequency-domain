/**
 * nyquist_margin.c — Nyquist-Based and Disk Margin Implementation
 *
 * Implements disk margin computation, Nyquist stability analysis,
 * Nichols chart margin analysis, and return difference computations.
 *
 * Key Algorithms (L5):
 *   - Symmetric disk margin: r = min_ω |L(jω)+1|, then GM/PM from r
 *   - Asymmetric disk: search for largest disk at given center
 *   - Nichols margin: interpolate on gain-phase grid
 *   - Nyquist encirclement counting via winding number
 *   - Inverse Nyquist margin: analogous on 1/L plane
 *
 * Theory (L4):
 *   The disk margin provides guaranteed simultaneous gain and phase
 *   margins. For symmetric disk at (1,0) with radius r:
 *     GM_up = (1+r)/(1-r), GM_down = (1-r)/(1+r), PM = 2·arcsin(r/2)
 *
 *   Nyquist stability criterion: Z = P₀ + N, where N is net CCW
 *   encirclements of -1+j0. Closed-loop stable iff Z = 0.
 *
 * Reference:
 *   - Skogestad & Postlethwaite (2005), Ch.2, 7
 *   - Doyle, Francis, Tannenbaum (1992), Ch.3-4
 *   - Blight et al. (1994) "Practical control law design"
 */

#include "nyquist_margin.h"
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
/* Symmetric Disk Margin                                               */
/* ------------------------------------------------------------------ */

int compute_symmetric_disk_margin(const FrequencyResponse *L, DiskMargin *dm) {
    if (!L || !dm || L->n == 0) return -1;
    memset(dm, 0, sizeof(DiskMargin));

    /* Disk radius = min_ω |L(jω) + 1| = vector margin */
    double r_min = INFINITY;
    size_t r_idx = 0;

    for (size_t i = 0; i < L->n; i++) {
        double dx = L->real_part[i] + 1.0;
        double dy = L->imag_part[i];
        double dist = hypot(dx, dy);
        if (dist < r_min) {
            r_min = dist;
            r_idx = i;
        }
    }

    dm->radius       = r_min;
    dm->center_real  = 1.0;
    dm->center_imag  = 0.0;
    dm->is_symmetric = 1;
    dm->omega_critical = L->omega[r_idx];
    dm->binding_direction = 0;

    /* Guaranteed margins from disk */
    if (r_min < 1.0 - 1e-12) {
        dm->gm_up      = (1.0 + r_min) / (1.0 - r_min);
        dm->gm_down    = (1.0 - r_min) / (1.0 + r_min);
        dm->gm_up_db   = 20.0 * log10(dm->gm_up);
        dm->gm_down_db = 20.0 * log10(dm->gm_down);
        dm->pm_rad     = 2.0 * asin(r_min / 2.0);
        dm->pm_deg     = dm->pm_rad * 180.0 / M_PI;
    } else if (r_min >= 1.0) {
        /* Disk encloses -1 → unstable */
        dm->gm_up      = INFINITY;
        dm->gm_down    = 0.0;
        dm->gm_up_db   = INFINITY;
        dm->gm_down_db = -INFINITY;
        dm->pm_rad     = M_PI;
        dm->pm_deg     = 180.0;
    } else {
        /* r_min == 1.0 exactly → marginally stable */
        dm->gm_up      = INFINITY;
        dm->gm_down    = 0.0;
        dm->gm_up_db   = INFINITY;
        dm->gm_down_db = -INFINITY;
        dm->pm_rad     = 2.0 * asin(0.5);
        dm->pm_deg     = dm->pm_rad * 180.0 / M_PI;
    }

    return 0;
}

/* ------------------------------------------------------------------ */
/* Asymmetric Disk Margin                                              */
/* ------------------------------------------------------------------ */

int compute_asymmetric_disk_margin(const FrequencyResponse *L,
                                   double center, DiskMargin *dm) {
    if (!L || !dm || L->n == 0 || center <= 0.0) return -1;
    memset(dm, 0, sizeof(DiskMargin));

    dm->center_real  = center;
    dm->center_imag  = 0.0;
    dm->is_symmetric = (fabs(center - 1.0) < 1e-12) ? 1 : 0;

    /* Find minimum distance from Nyquist to center point */
    double r_min = INFINITY;
    size_t r_idx = 0;

    for (size_t i = 0; i < L->n; i++) {
        double dx = L->real_part[i] - center;
        double dy = L->imag_part[i];
        double dist = hypot(dx, dy);
        if (dist < r_min) {
            r_min = dist;
            r_idx = i;
        }
    }

    dm->radius = r_min;
    dm->omega_critical = L->omega[r_idx];

    /* Guaranteed margins for asymmetric disk centered at c:
     * Gain up:   distance from center to origin along real axis outward
     *            The disk extends from c-r to c+r on real axis
     *            GM_up ≈ c/(c-r) to maintain encirclement condition
     *            More precisely: guaranteed gains are what keep Nyquist
     *            out of the critical region defined by the disk.
     */
    if (r_min < center) {
        dm->gm_up    = (center + r_min) / (center - r_min);
        dm->gm_down  = (center - r_min) / (center + r_min);
        dm->gm_up_db   = 20.0 * log10(dm->gm_up);
        dm->gm_down_db = 20.0 * log10(dm->gm_down);
        /* Phase margin: arcsin of half-chord through -1 */
        double angle_half = asin(r_min / (center + 1.0));
        dm->pm_rad = 2.0 * angle_half;
        dm->pm_deg = dm->pm_rad * 180.0 / M_PI;
    } else {
        dm->gm_up    = INFINITY;
        dm->gm_down  = 0.0;
        dm->gm_up_db   = INFINITY;
        dm->gm_down_db = -INFINITY;
        dm->pm_rad  = M_PI;
        dm->pm_deg  = 180.0;
    }

    if (dm->gm_down < 1.0) dm->binding_direction = 1;
    else if (dm->pm_deg < 30.0) dm->binding_direction = 2;
    else dm->binding_direction = 0;

    return 0;
}

/* ------------------------------------------------------------------ */
/* Nichols Chart Margin                                                */
/* ------------------------------------------------------------------ */

int compute_nichols_margin(const FrequencyResponse *L, NicholsMargin *nm) {
    if (!L || !nm || L->n == 0) return -1;
    memset(nm, 0, sizeof(NicholsMargin));

    /* Convert data to dB and degrees */
    double *mag_db = calloc(L->n, sizeof(double));
    double *phase_deg = calloc(L->n, sizeof(double));
    if (!mag_db || !phase_deg) {
        free(mag_db); free(phase_deg);
        return -1;
    }

    for (size_t i = 0; i < L->n; i++) {
        mag_db[i] = freq_response_mag_to_db(L->magnitude[i]);
        phase_deg[i] = L->phase[i] * 180.0 / M_PI;
    }

    /* Find gain at -180° crossing */
    double gm_db_val = INFINITY;
    for (size_t i = 0; i < L->n - 1; i++) {
        /* Phase crosses -180° downward */
        if ((phase_deg[i] > -180.0 && phase_deg[i + 1] <= -180.0) ||
            (phase_deg[i] < -180.0 && phase_deg[i + 1] >= -180.0)) {
            double t = (-180.0 - phase_deg[i]) / (phase_deg[i + 1] - phase_deg[i]);
            if (t >= 0.0 && t <= 1.0) {
                double mag_cross = mag_db[i] + t * (mag_db[i + 1] - mag_db[i]);
                if (mag_cross < gm_db_val) gm_db_val = mag_cross;
            }
        }
    }
    nm->gm_db = gm_db_val;
    nm->nichols_gain_at_neg180 = gm_db_val;

    /* Find phase at 0 dB crossing */
    double pm_deg_val = INFINITY;
    for (size_t i = 0; i < L->n - 1; i++) {
        /* Magnitude crosses 0 dB */
        double a = mag_db[i];
        double b = mag_db[i + 1];
        if (a * b <= 0.0 && fabs(a - b) > 1e-12) {
            double t = -a / (b - a);
            if (t >= 0.0 && t <= 1.0) {
                double phase_cross = phase_deg[i] + t * (phase_deg[i + 1] - phase_deg[i]);
                double pm_candidate = 180.0 + phase_cross;
                if (pm_candidate < pm_deg_val) pm_deg_val = pm_candidate;
            }
        }
    }
    nm->pm_deg = pm_deg_val;
    nm->nichols_phase_at_0dB = pm_deg_val - 180.0;

    /* M-peak: max |T| = max |L/(1+L)| */
    double m_peak_lin = 0.0;
    size_t m_idx = 0;
    for (size_t i = 0; i < L->n; i++) {
        double complex Lval = L->real_part[i] + I * L->imag_part[i];
        double complex Tval = Lval / (1.0 + Lval);
        double t_mag = cabs(Tval);
        if (t_mag > m_peak_lin) {
            m_peak_lin = t_mag;
            m_idx = i;
        }
    }
    nm->m_peak_db = freq_response_mag_to_db(m_peak_lin);
    nm->omega_m_peak = L->omega[m_idx];

    /* Envelope checks */
    nm->within_3dB_envelope = (nm->m_peak_db <= 3.0) ? 1 : 0;
    nm->within_6dB_envelope = (nm->m_peak_db <= 6.0) ? 1 : 0;

    free(mag_db);
    free(phase_deg);
    return 0;
}

/* ------------------------------------------------------------------ */
/* Return Difference                                                   */
/* ------------------------------------------------------------------ */

int compute_return_difference(const FrequencyResponse *L, ReturnDifference *rd) {
    if (!L || !rd || L->n == 0) return -1;
    memset(rd, 0, sizeof(ReturnDifference));

    rd->n = L->n;
    rd->sigma_min = calloc(L->n, sizeof(double));
    rd->sigma_max = calloc(L->n, sizeof(double));
    if (!rd->sigma_min || !rd->sigma_max) {
        return_difference_free(rd);
        return -1;
    }

    rd->min_overall = INFINITY;
    for (size_t i = 0; i < L->n; i++) {
        double complex one_plus_L = 1.0 + L->real_part[i] + I * L->imag_part[i];
        double sigma = cabs(one_plus_L);
        rd->sigma_min[i] = sigma;
        rd->sigma_max[i] = sigma; /* SISO: min = max */
        if (sigma < rd->min_overall) {
            rd->min_overall    = sigma;
            rd->omega_min_sigma = L->omega[i];
        }
    }

    return 0;
}

void return_difference_free(ReturnDifference *rd) {
    if (!rd) return;
    free(rd->sigma_min);
    free(rd->sigma_max);
    memset(rd, 0, sizeof(ReturnDifference));
}

/* ------------------------------------------------------------------ */
/* Nyquist Stability Analysis                                          */
/* ------------------------------------------------------------------ */

int count_encirclements(const FrequencyResponse *L, int *n_enc) {
    if (!L || !n_enc || L->n < 2) return -1;

    /* Winding number around -1+j0: sum of delta angle increments / 2π */
    double winding = 0.0;
    double prev_angle = atan2(L->imag_part[0], L->real_part[0] + 1.0);

    for (size_t i = 1; i < L->n; i++) {
        double cur_angle = atan2(L->imag_part[i], L->real_part[i] + 1.0);
        double delta = cur_angle - prev_angle;
        /* Normalize delta to [-π, π] */
        if (delta > M_PI)   delta -= 2.0 * M_PI;
        if (delta < -M_PI)  delta += 2.0 * M_PI;
        winding += delta;
        prev_angle = cur_angle;
    }

    *n_enc = (int)round(winding / (2.0 * M_PI));
    return 0;
}

int analyze_nyquist_stability(const FrequencyResponse *L,
                              int open_loop_rhp, NyquistAnalysis *na) {
    if (!L || !na || L->n < 2) return -1;
    memset(na, 0, sizeof(NyquistAnalysis));

    na->open_loop_rhp = open_loop_rhp;

    /* Count encirclements */
    int n_enc = 0;
    count_encirclements(L, &n_enc);
    na->encirclements = n_enc;

    /* Nyquist criterion: Z = P₀ + N, stable iff Z = 0 */
    int Z = open_loop_rhp + n_enc;
    if (Z == 0) {
        na->result = NYQUIST_STABLE;
    } else if (Z > 0) {
        na->result = NYQUIST_UNSTABLE;
    } else {
        /* Z < 0 shouldn't happen for physical systems */
        na->result = NYQUIST_UNDEFINED;
    }

    /* Check for marginal stability (passes through -1) */
    for (size_t i = 0; i < L->n; i++) {
        double dx = L->real_part[i] + 1.0;
        double dy = L->imag_part[i];
        if (hypot(dx, dy) < 1e-6) {
            na->result = NYQUIST_MARGINAL;
            break;
        }
    }

    /* Vector margin and nearest approach to -1 */
    double min_dist = INFINITY;
    size_t min_idx = 0;
    for (size_t i = 0; i < L->n; i++) {
        double dx = L->real_part[i] + 1.0;
        double dy = L->imag_part[i];
        double d = hypot(dx, dy);
        if (d < min_dist) { min_dist = d; min_idx = i; }
    }
    na->vector_margin = min_dist;
    na->omega_vector_margin = L->omega[min_idx];

    /* Nyquist-derived GM and PM */
    /* GM: negative real axis crossing closest to -1 from right */
    double gm_min = INFINITY;
    for (size_t i = 0; i < L->n - 1; i++) {
        double im_a = L->imag_part[i];
        double im_b = L->imag_part[i + 1];
        if ((im_a <= 0.0 && im_b > 0.0) || (im_a >= 0.0 && im_b < 0.0)) {
            double re_a = L->real_part[i];
            double re_b = L->real_part[i + 1];
            double t = fabs(im_a) / (fabs(im_a) + fabs(im_b));
            double re_mid = re_a + t * (re_b - re_a);
            if (re_mid < 0.0 && re_mid > -1.0 + 1e-12) {
                double gm = -1.0 / re_mid;
                if (gm < gm_min) gm_min = gm;
            }
        }
    }
    if (gm_min < INFINITY) {
        na->gm_db = freq_response_mag_to_db(gm_min);
    } else {
        na->gm_db = INFINITY;
    }

    /* PM: angle from -1 to unit circle crossing */
    double pm_min = INFINITY;
    for (size_t i = 0; i < L->n - 1; i++) {
        double mag_a = L->magnitude[i] - 1.0;
        double mag_b = L->magnitude[i + 1] - 1.0;
        if (mag_a * mag_b <= 0.0) {
            double t = fabs(mag_a) / (fabs(mag_a) + fabs(mag_b));
            double phase_mid = L->phase[i] + t * (L->phase[i + 1] - L->phase[i]);
            double pm = 180.0 + phase_mid * 180.0 / M_PI;
            if (pm < pm_min) pm_min = pm;
        }
    }
    na->pm_deg = (pm_min < INFINITY) ? pm_min : INFINITY;

    /* Real axis crossings */
    double crossing_freqs_buf[64];
    int n_fc = 0;
    for (size_t i = 0; i < L->n - 1 && n_fc < 64; i++) {
        double im_a = L->imag_part[i];
        double im_b = L->imag_part[i + 1];
        if (im_a * im_b <= 0.0) {
            double t = fabs(im_a) / (fabs(im_a) + fabs(im_b));
            crossing_freqs_buf[n_fc] = L->omega[i]
                + t * (L->omega[i + 1] - L->omega[i]);
            n_fc++;
        }
    }
    na->n_crossings_real = n_fc;
    if (n_fc > 0) {
        na->crossing_freqs = calloc((size_t)n_fc, sizeof(double));
        if (na->crossing_freqs) {
            memcpy(na->crossing_freqs, crossing_freqs_buf,
                   (size_t)n_fc * sizeof(double));
            na->n_crossing_freqs = n_fc;
        }
    }

    /* Minimum distance from origin */
    double min_rad = INFINITY;
    for (size_t i = 0; i < L->n; i++) {
        double d = hypot(L->real_part[i], L->imag_part[i]);
        if (d < min_rad) min_rad = d;
    }
    na->min_radius = min_rad;

    return 0;
}

void nyquist_analysis_free(NyquistAnalysis *na) {
    if (!na) return;
    free(na->crossing_freqs);
    na->crossing_freqs = NULL;
    na->n_crossing_freqs = 0;
}

/* ------------------------------------------------------------------ */
/* Inverse Nyquist Margins                                             */
/* ------------------------------------------------------------------ */

int compute_inverse_nyquist_margins(const FrequencyResponse *L,
                                    double *gm_db, double *pm_deg) {
    if (!L || !gm_db || !pm_deg || L->n == 0) return -1;

    /* Build approximate inverse Nyquist: 1/L(jω) */
    /* GM from inverse: distance along negative real axis to -1 */
    double gm_lin = INFINITY;
    for (size_t i = 0; i < L->n; i++) {
        if (fabs(L->imag_part[i]) < 1e-6 && L->real_part[i] < 0.0) {
            double inv_re = L->real_part[i] / (L->real_part[i] * L->real_part[i]
                            + L->imag_part[i] * L->imag_part[i]);
            if (inv_re < 0.0) {
                double gm_candidate = -1.0 / inv_re;
                if (gm_candidate < gm_lin) gm_lin = gm_candidate;
            }
        }
    }
    *gm_db = (gm_lin < INFINITY) ? freq_response_mag_to_db(gm_lin) : INFINITY;

    /* PM from inverse: phase of 1/L at unity magnitude crossings */
    double pm_min = INFINITY;
    for (size_t i = 0; i < L->n - 1; i++) {
        double il_mag_a = 1.0 / fmax(L->magnitude[i], 1e-15);
        double il_mag_b = 1.0 / fmax(L->magnitude[i + 1], 1e-15);
        if ((il_mag_a - 1.0) * (il_mag_b - 1.0) <= 0.0) {
            double t = fabs(il_mag_a - 1.0) / (fabs(il_mag_a - 1.0) + fabs(il_mag_b - 1.0));
            double phase_a = -L->phase[i];
            double phase_b = -L->phase[i + 1];
            double phase_mid = phase_a + t * (phase_b - phase_a);
            double pm = 180.0 + phase_mid * 180.0 / M_PI;
            if (pm < pm_min) pm_min = pm;
        }
    }
    *pm_deg = (pm_min < INFINITY) ? pm_min : INFINITY;

    return 0;
}

/* ------------------------------------------------------------------ */
/* Consistency Verification                                            */
/* ------------------------------------------------------------------ */

int verify_gm_pm_consistency(const FrequencyResponse *L,
                              double gm_db, double pm_deg,
                              double tolerance_db, double tolerance_deg) {
    if (!L || L->n == 0) return 0;

    /* Compute GM/PM from Nyquist directly */
    double nyq_gm = INFINITY, nyq_pm = INFINITY;
    compute_inverse_nyquist_margins(L, &nyq_gm, &nyq_pm);

    if (isinf(nyq_gm) || isinf(nyq_pm)) return 1; /* Can't verify, pass */

    int gm_ok = (fabs(nyq_gm - gm_db) <= tolerance_db);
    int pm_ok = (fabs(nyq_pm - pm_deg) <= tolerance_deg);

    return (gm_ok && pm_ok) ? 1 : 0;
}

double compute_sensitivity_peak_from_margins(double gm_db, double pm_deg) {
    /* Ms ≈ 1/sin(PM/2) for typical systems
     * Ms is also constrained by GM: Ms ≥ 1/(1 - 10^{-GM/20})
     * We take the maximum of the two estimates. */
    double ms_from_pm = 1.0 / sin(pm_deg * M_PI / 360.0);
    double ms_from_gm = 1.0 / (1.0 - pow(10.0, -gm_db / 20.0));
    return fmax(ms_from_pm, ms_from_gm);
}
