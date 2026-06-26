/**
 * @file nyquist_stability.c
 * Stability criterion, encirclement counting, margins, jw-pole handling.
 */
#include "nyquist_core.h"
#include "nyquist_stability.h"
#include <string.h>
#include <stdlib.h>

/* ===== L4: Encirclement Counting via Ray Casting ===== */

int nyq_count_encirclements_raycast(const nyq_plot_t *plot, int *N,
                                     int *cw_enc, int *ccw_enc) {
    if (!plot || !N || plot->num_points < 2) {
        if (N) *N = 0;
        if (cw_enc) *cw_enc = 0;
        if (ccw_enc) *ccw_enc = 0;
        return -1;
    }
    const double cx = NYQ_CRITICAL_POINT_RE;
    const double cy = NYQ_CRITICAL_POINT_IM;
    int crossings_cw = 0, crossings_ccw = 0;
    for (int i = 0; i < plot->num_points; i++) {
        int j = (i + 1) % plot->num_points;
        double x1 = plot->points[i].L_re_im.re;
        double y1 = plot->points[i].L_re_im.im;
        double x2 = plot->points[j].L_re_im.re;
        double y2 = plot->points[j].L_re_im.im;
        if ((y1 > cy && y2 > cy) || (y1 <= cy && y2 <= cy)) continue;
        if (y1 == y2) continue;
        double t = (cy - y1) / (y2 - y1);
        double x_int = x1 + t * (x2 - x1);
        if (x_int < cx) continue;
        if (y1 < y2) crossings_cw++;
        else crossings_ccw++;
    }
    *N = crossings_cw - crossings_ccw;
    if (cw_enc) *cw_enc = crossings_cw;
    if (ccw_enc) *ccw_enc = crossings_ccw;
    return 0;
}

/* ===== L4: Encirclement Counting via Angle Summation ===== */

int nyq_count_encirclements(const nyq_plot_t *plot, int *N) {
    if (!plot || !N || plot->num_points < 2) { if (N) *N = 0; return -1; }
    const double cx = NYQ_CRITICAL_POINT_RE, cy = NYQ_CRITICAL_POINT_IM;
    double total_angle = 0.0;
    for (int i = 0; i < plot->num_points; i++) {
        int j = (i + 1) % plot->num_points;
        double dx1 = plot->points[i].L_re_im.re - cx;
        double dy1 = plot->points[i].L_re_im.im - cy;
        double dx2 = plot->points[j].L_re_im.re - cx;
        double dy2 = plot->points[j].L_re_im.im - cy;
        double cross = dx1 * dy2 - dy1 * dx2;
        double dot = dx1 * dx2 + dy1 * dy2;
        total_angle += atan2(cross, dot);
    }
    int wind = (int)round(total_angle / (2.0 * M_PI));
    *N = -wind;
    return 0;
}

/* ===== L4: Nyquist Stability Criterion ===== */

int nyq_stability_criterion(const nyq_system_t *sys, const nyq_plot_t *plot,
                             nyq_stability_result_t *result) {
    if (!sys || !plot || !result) return -1;
    if (!plot->is_computed) return -2;
    memset(result, 0, sizeof(nyq_stability_result_t));
    result->P = nyq_count_rhp_poles(sys);
    int N, cw, ccw;
    nyq_count_encirclements_raycast(plot, &N, &cw, &ccw);
    result->N = N;
    result->clockwise_enc = cw;
    result->counterclock_enc = ccw;
    result->Z = N + result->P;
    result->is_stable = (result->Z == 0);
    return 0;
}

bool nyq_is_stable(const nyq_system_t *sys, const nyq_plot_t *plot) {
    nyq_stability_result_t result;
    if (nyq_stability_criterion(sys, plot, &result) != 0) return false;
    return result.is_stable;
}

int nyq_stability_analyze(const nyq_system_t *sys,
                           nyq_stability_result_t *result,
                           double w_min, double w_max, int num_pts) {
    if (!sys || !result) return -1;
    nyq_plot_t plot;
    nyq_plot_init(&plot, sys);
    int n = nyq_plot_compute_auto(&plot, w_min, w_max, num_pts);
    if (n <= 0) { nyq_plot_free(&plot); return -1; }
    int ret = nyq_stability_criterion(sys, &plot, result);
    nyq_plot_free(&plot);
    return ret;
}

/* ===== L4: Simplified Nyquist Criterion ===== */

int nyq_simplified_criterion(const nyq_system_t *sys, const nyq_plot_t *plot,
                              bool *stable) {
    if (!sys || !plot || !stable) return -1;
    int P = nyq_count_rhp_poles(sys);
    if (P > 0) { *stable = false; return -1; }
    int N;
    if (nyq_count_encirclements_raycast(plot, &N, NULL, NULL) != 0) {
        *stable = false; return -1;
    }
    *stable = (N == 0);
    return 0;
}

/* ===== L4: Conditional Stability ===== */

int nyq_is_conditionally_stable(const nyq_plot_t *plot, bool *is_cond,
                                 double *K_min, double *K_max) {
    if (!plot || !is_cond) return -1;
    *is_cond = false;
    if (K_min) *K_min = 0.0;
    if (K_max) *K_max = 0.0;
    double real_vals[NYQ_MAX_CROSSINGS], omegas[NYQ_MAX_CROSSINGS];
    int n = nyq_plot_real_axis_crossings((nyq_plot_t*)plot, omegas, real_vals, NYQ_MAX_CROSSINGS);
    double neg_crossings[NYQ_MAX_CROSSINGS];
    int n_neg = 0;
    for (int i = 0; i < n; i++) {
        if (real_vals[i] < -1e-12) neg_crossings[n_neg++] = real_vals[i];
    }
    if (n_neg < 3) {
        if (K_min) *K_min = 0.0;
        if (K_max) *K_max = (n_neg >= 1) ? (-1.0 / neg_crossings[n_neg-1]) : 1e300;
        return 0;
    }
    /* Bubble sort neg_crossings (most negative first) */
    for (int i = 0; i < n_neg - 1; i++)
        for (int j = i + 1; j < n_neg; j++)
            if (neg_crossings[j] < neg_crossings[i]) {
                double t = neg_crossings[i]; neg_crossings[i] = neg_crossings[j]; neg_crossings[j] = t;
            }
    double K_vals[NYQ_MAX_CROSSINGS];
    for (int i = 0; i < n_neg; i++) K_vals[i] = -1.0 / neg_crossings[i];
    double K_lower = 0.0, K_upper = 1e300;
    for (int i = 0; i < n_neg; i++) {
        if (K_vals[i] <= 1.0 && K_vals[i] > K_lower) K_lower = K_vals[i];
        if (K_vals[i] >= 1.0 && K_vals[i] < K_upper) K_upper = K_vals[i];
    }
    *is_cond = (K_lower > 1e-9 && K_upper < 1e299);
    if (K_min) *K_min = K_lower;
    if (K_max) *K_max = K_upper;
    return 0;
}

int nyq_stable_gain_range(const nyq_plot_t *plot, double *K_min, double *K_max) {
    bool is_cond;
    return nyq_is_conditionally_stable(plot, &is_cond, K_min, K_max);
}

/* ===== L4: Gain Margin ===== */

int nyq_gain_margin(const nyq_plot_t *plot,
                     double *gm_dB, double *gm_linear, double *w_pc) {
    if (!plot || !gm_dB || !gm_linear || !w_pc) return -1;
    double best_w = 0.0, best_mag = 1e300;
    for (int i = 0; i < plot->num_real_crossings; i++) {
        if (plot->real_crossings[i].real_value < 0.0) {
            double mag = fabs(plot->real_crossings[i].real_value);
            if (mag > best_mag) { best_mag = mag; best_w = plot->real_crossings[i].omega; }
        }
    }
    if (best_w == 0.0 && best_mag > 1e299) {
        *gm_dB = 1e300; *gm_linear = 1e300; *w_pc = 0.0; return -1;
    }
    *gm_linear = 1.0 / best_mag;
    *gm_dB = -20.0 * log10(best_mag);
    *w_pc = best_w;
    return 0;
}

/* ===== L4: Phase Margin ===== */

int nyq_phase_margin(const nyq_plot_t *plot,
                      double *pm_deg, double *pm_rad, double *w_gc) {
    if (!plot || !pm_deg || !pm_rad || !w_gc) return -1;
    int best_idx = -1;
    double best_dist = 1e300;
    for (int i = 0; i < plot->num_points; i++) {
        double dist_to_unit = fabs(plot->points[i].magnitude_dB);
        if (dist_to_unit < best_dist) { best_dist = dist_to_unit; best_idx = i; }
    }
    if (best_idx < 0) { *pm_deg = 0.0; *pm_rad = 0.0; *w_gc = 0.0; return -1; }
    double phase = plot->points[best_idx].phase_deg;
    while (phase > 0.0) phase -= 360.0;
    *pm_deg = 180.0 + phase;
    *pm_rad = (*pm_deg) * M_PI / 180.0;
    *w_gc = plot->points[best_idx].omega;
    return 0;
}

/* ===== L4: Modulus Margin ===== */

int nyq_modulus_margin(const nyq_plot_t *plot, double *mm, double *w_mm) {
    if (!plot || !mm) return -1;
    double min_dist = 1e300, best_w = 0.0;
    for (int i = 0; i < plot->num_points; i++) {
        double dx = plot->points[i].L_re_im.re - NYQ_CRITICAL_POINT_RE;
        double dy = plot->points[i].L_re_im.im - NYQ_CRITICAL_POINT_IM;
        double d = sqrt(dx * dx + dy * dy);
        if (d < min_dist) { min_dist = d; best_w = plot->points[i].omega; }
    }
    *mm = min_dist;
    if (w_mm) *w_mm = best_w;
    return 0;
}

/* ===== L4: Delay Margin ===== */

int nyq_delay_margin(const nyq_plot_t *plot, double *tau_max) {
    if (!plot || !tau_max) return -1;
    double pm_deg, pm_rad, w_gc;
    int ret = nyq_phase_margin(plot, &pm_deg, &pm_rad, &w_gc);
    if (ret != 0 || w_gc < 1e-12) { *tau_max = 0.0; return -1; }
    *tau_max = pm_rad / w_gc;
    return 0;
}

/* ===== L5: Crossover Frequency Detection ===== */

int nyq_find_phase_crossovers(const nyq_plot_t *plot,
                               double *freqs, double *mags, int max_n) {
    if (!plot || !freqs || max_n <= 0) return 0;
    int count = 0;
    for (int i = 1; i < plot->num_points && count < max_n; i++) {
        double im1 = plot->points[i-1].L_re_im.im;
        double im2 = plot->points[i].L_re_im.im;
        if (im1 * im2 < 0.0) {
            double t = -im1 / (im2 - im1);
            double re = plot->points[i-1].L_re_im.re +
                        t * (plot->points[i].L_re_im.re - plot->points[i-1].L_re_im.re);
            if (re < 0.0) {
                double w = plot->points[i-1].omega +
                           t * (plot->points[i].omega - plot->points[i-1].omega);
                freqs[count] = w;
                if (mags) mags[count] = fabs(re);
                count++;
            }
        }
    }
    return count;
}

int nyq_find_gain_crossovers(const nyq_plot_t *plot,
                              double *freqs, double *phases, int max_n) {
    if (!plot || !freqs || max_n <= 0) return 0;
    int count = 0;
    for (int i = 1; i < plot->num_points && count < max_n; i++) {
        double mag1 = plot->points[i-1].magnitude_dB;
        double mag2 = plot->points[i].magnitude_dB;
        if (mag1 * mag2 < 0.0) {
            double t = -mag1 / (mag2 - mag1);
            double w = plot->points[i-1].omega +
                       t * (plot->points[i].omega - plot->points[i-1].omega);
            double ph = plot->points[i-1].phase_deg +
                        t * (plot->points[i].phase_deg - plot->points[i-1].phase_deg);
            freqs[count] = w;
            if (phases) phases[count] = ph;
            count++;
        }
    }
    return count;
}

int nyq_find_real_crossings(const nyq_plot_t *plot,
                             double *freqs, double *real_vals, int max_n) {
    return nyq_plot_real_axis_crossings((nyq_plot_t*)plot, freqs, real_vals, max_n);
}

/* ===== L4: Compute All Margins ===== */

int nyq_compute_margins(const nyq_plot_t *plot, nyq_margins_t *margins) {
    if (!plot || !margins) return -1;
    memset(margins, 0, sizeof(nyq_margins_t));
    double gm_dB, gm_lin, w_pc;
    int gm_ok = (nyq_gain_margin(plot, &gm_dB, &gm_lin, &w_pc) == 0);
    double pm_deg, pm_rad, w_gc;
    int pm_ok = (nyq_phase_margin(plot, &pm_deg, &pm_rad, &w_gc) == 0);
    double mm, w_mm;
    int mm_ok = (nyq_modulus_margin(plot, &mm, &w_mm) == 0);
    double tau_max;
    int dm_ok = (nyq_delay_margin(plot, &tau_max) == 0);
    if (gm_ok) {
        margins->gain_margin_dB = gm_dB;
        margins->gain_margin_linear = gm_lin;
        margins->phase_crossover_freq = w_pc;
    }
    if (pm_ok) {
        margins->phase_margin_deg = pm_deg;
        margins->phase_margin_rad = pm_rad;
        margins->gain_crossover_freq = w_gc;
    }
    if (mm_ok) {
        margins->modulus_margin = mm;
        margins->vector_margin = mm;
        margins->sensitivity_peak = (mm > 1e-12) ? (1.0 / mm) : 1e300;
    }
    if (dm_ok) margins->delay_margin = tau_max;
    margins->margins_valid = (gm_ok || pm_ok || mm_ok);
    return margins->margins_valid ? 0 : -1;
}

/* ===== L4: Positive Feedback Nyquist ===== */

int nyq_positive_feedback_stability(const nyq_system_t *sys,
                                     const nyq_plot_t *plot,
                                     nyq_stability_result_t *result) {
    if (!sys || !plot || !result) return -1;
    memset(result, 0, sizeof(nyq_stability_result_t));
    result->P = nyq_count_rhp_poles(sys);
    nyq_plot_t shifted_plot;
    nyq_plot_init(&shifted_plot, sys);
    for (int i = 0; i < plot->num_points; i++) {
        nyq_complex_t shifted = NYQ_CMPLX(
            plot->points[i].L_re_im.re - 2.0,
            plot->points[i].L_re_im.im
        );
        nyq_plot_add_point(&shifted_plot, shifted, plot->points[i].omega, i);
    }
    shifted_plot.is_computed = true;
    int N, cw, ccw;
    nyq_count_encirclements_raycast(&shifted_plot, &N, &cw, &ccw);
    nyq_plot_free(&shifted_plot);
    result->N = N;
    result->clockwise_enc = cw;
    result->counterclock_enc = ccw;
    result->Z = N + result->P;
    result->is_stable = (result->Z == 0);
    return 0;
}

/* ===== L4: Nyquist for Systems with jw-Axis Poles ===== */

int nyq_stability_with_jw_poles(const nyq_system_t *sys,
                                 nyq_stability_result_t *result,
                                 double w_min, double w_max, int num_pts,
                                 double indent_radius) {
    if (!sys || !result) return -1;
    double jw_vals[16];
    int n_jw = nyq_count_jw_poles(sys, jw_vals, 16);
    int n_origin = nyq_count_origin_poles(sys);
    if (indent_radius < 1e-12) indent_radius = 1e-6;
    nyq_plot_t plot;
    nyq_plot_init(&plot, sys);
    nyq_contour_t contour;
    memset(&contour, 0, sizeof(contour));
    contour.type = NYQ_CONTOUR_STANDARD;
    contour.indent_radius = indent_radius;
    contour.has_indent = (n_jw > 0 || n_origin > 0);
    contour.num_indents = n_jw + (n_origin > 0 ? 1 : 0);
    double log_wmin = log10(w_min), log_wmax = log10(w_max);
    int idx = 0;
    for (int i = 0; i < num_pts && idx < NYQ_MAX_CONTOUR_PTS; i++) {
        double log_w = log_wmin + (log_wmax - log_wmin) * i / (num_pts - 1);
        double w = pow(10.0, log_w);
        bool skip = false;
        for (int j = 0; j < n_jw; j++) {
            if (fabs(w - fabs(jw_vals[j])) < indent_radius * 2.0) { skip = true; break; }
        }
        if (n_origin > 0 && w < indent_radius * 10.0) skip = true;
        if (skip) continue;
        contour.points[idx].s = NYQ_CMPLX(0.0, w);
        contour.points[idx].segment = NYQ_SEG_POS_JW_AXIS;
        idx++;
    }
    contour.num_points = idx;
    if (nyq_plot_compute(&plot, &contour) <= 0) { nyq_plot_free(&plot); return -2; }
    int ret = nyq_stability_criterion(sys, &plot, result);
    nyq_plot_free(&plot);
    return ret;
}

/* ===== L3: Cauchy Argument Principle Verification ===== */

int nyq_cauchy_argument_verify(const nyq_system_t *sys, const nyq_plot_t *plot,
                                int *Z, int *P_f, int *enc_F) {
    if (!sys || !plot) return -1;
    *P_f = nyq_count_rhp_poles(sys);
    double total_angle = 0.0;
    for (int i = 0; i < plot->num_points; i++) {
        int j = (i + 1) % plot->num_points;
        double f1_re = plot->points[i].L_re_im.re + 1.0;
        double f1_im = plot->points[i].L_re_im.im;
        double f2_re = plot->points[j].L_re_im.re + 1.0;
        double f2_im = plot->points[j].L_re_im.im;
        double cross = f1_re * f2_im - f1_im * f2_re;
        double dot = f1_re * f2_re + f1_im * f2_im;
        total_angle += atan2(cross, dot);
    }
    *enc_F = -(int)round(total_angle / (2.0 * M_PI));
    *Z = (*enc_F) + (*P_f);
    return 0;
}
