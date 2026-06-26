/**
 * @file nyquist_core.c
 * Core Nyquist implementations: L1-L6.
 */
#include "nyquist_core.h"
#include <string.h>
#include <stdlib.h>

/* === L1: System Lifecycle === */
void nyq_system_init(nyq_system_t *sys) {
    if (!sys) return;
    sys->gain = 1.0; sys->num_poles = 0; sys->num_zeros = 0;
    sys->time_delay = 0.0; sys->has_delay = false;
    memset(sys->poles, 0, sizeof(sys->poles));
    memset(sys->zeros, 0, sizeof(sys->zeros));
}

void nyq_system_clear(nyq_system_t *sys) {
    if (!sys) return;
    sys->gain = 1.0; sys->num_poles = 0; sys->num_zeros = 0;
    sys->time_delay = 0.0; sys->has_delay = false;
    memset(sys->poles, 0, sizeof(sys->poles));
    memset(sys->zeros, 0, sizeof(sys->zeros));
}

int nyq_system_add_pole(nyq_system_t *sys, nyq_complex_t loc, int multiplicity) {
    if (!sys || sys->num_poles >= NYQ_MAX_POLES) return -1;
    if (multiplicity < 1) multiplicity = 1;
    sys->poles[sys->num_poles].location = loc;
    sys->poles[sys->num_poles].multiplicity = multiplicity;
    sys->poles[sys->num_poles].is_pole = true;
    sys->num_poles++; return 0;
}

int nyq_system_add_zero(nyq_system_t *sys, nyq_complex_t loc, int multiplicity) {
    if (!sys || sys->num_zeros >= NYQ_MAX_ZEROS) return -1;
    if (multiplicity < 1) multiplicity = 1;
    sys->zeros[sys->num_zeros].location = loc;
    sys->zeros[sys->num_zeros].multiplicity = multiplicity;
    sys->zeros[sys->num_zeros].is_pole = false;
    sys->num_zeros++; return 0;
}

void nyq_system_set_gain(nyq_system_t *sys, double K) { if (sys) sys->gain = K; }
void nyq_system_set_delay(nyq_system_t *sys, double tau) {
    if (!sys) return;
    sys->time_delay = tau;
    sys->has_delay = (tau > 0.0);
}

int nyq_system_validate(const nyq_system_t *sys) {
    if (!sys) return -1;
    if (sys->num_poles < 0 || sys->num_poles > NYQ_MAX_POLES) return -2;
    if (sys->num_zeros < 0 || sys->num_zeros > NYQ_MAX_ZEROS) return -3;
    if (sys->gain == 0.0) return -4;
    return 0;
}

void nyq_system_print(const nyq_system_t *sys, FILE *fp) {
    if (!sys || !fp) return;
    fprintf(fp, "--- Nyquist System L(s) ---\n");
    fprintf(fp, "  Gain K = %g\n", sys->gain);
    fprintf(fp, "  Poles (%d):", sys->num_poles);
    for (int i = 0; i < sys->num_poles; i++) {
        fprintf(fp, " %g%+gj", sys->poles[i].location.re, sys->poles[i].location.im);
        if (sys->poles[i].multiplicity > 1) fprintf(fp, "(x%d)", sys->poles[i].multiplicity);
    }
    fprintf(fp, "\n  Zeros (%d):", sys->num_zeros);
    for (int i = 0; i < sys->num_zeros; i++) {
        fprintf(fp, " %g%+gj", sys->zeros[i].location.re, sys->zeros[i].location.im);
        if (sys->zeros[i].multiplicity > 1) fprintf(fp, "(x%d)", sys->zeros[i].multiplicity);
    }
    if (sys->has_delay) fprintf(fp, "\n  Time delay tau = %g s", sys->time_delay);
    fprintf(fp, "\n");
}

int nyq_system_copy(nyq_system_t *dst, const nyq_system_t *src) {
    if (!dst || !src) return -1;
    memcpy(dst, src, sizeof(nyq_system_t));
    return 0;
}

/* === L1: Pole Counting === */
int nyq_count_rhp_poles(const nyq_system_t *sys) {
    if (!sys) return 0;
    int c = 0;
    for (int i = 0; i < sys->num_poles; i++)
        if (sys->poles[i].location.re > 0.0) c += sys->poles[i].multiplicity;
    return c;
}

int nyq_count_jw_poles(const nyq_system_t *sys, double *jw_values, int max_jw) {
    if (!sys) return 0;
    int c = 0;
    for (int i = 0; i < sys->num_poles; i++) {
        if (fabs(sys->poles[i].location.re) < 1e-12 && fabs(sys->poles[i].location.im) > 1e-12) {
            if (jw_values && c < max_jw) jw_values[c] = sys->poles[i].location.im;
            c += sys->poles[i].multiplicity;
        }
    }
    return c;
}

int nyq_count_origin_poles(const nyq_system_t *sys) {
    if (!sys) return 0;
    int c = 0;
    for (int i = 0; i < sys->num_poles; i++)
        if (fabs(sys->poles[i].location.re) < 1e-12 && fabs(sys->poles[i].location.im) < 1e-12)
            c += sys->poles[i].multiplicity;
    return c;
}

/* === L2: Complex Arithmetic === */
nyq_complex_t nyq_complex_add(nyq_complex_t a, nyq_complex_t b) { return NYQ_CMPLX(a.re+b.re, a.im+b.im); }
nyq_complex_t nyq_complex_sub(nyq_complex_t a, nyq_complex_t b) { return NYQ_CMPLX(a.re-b.re, a.im-b.im); }
nyq_complex_t nyq_complex_mul(nyq_complex_t a, nyq_complex_t b) { return NYQ_CMPLX(a.re*b.re-a.im*b.im, a.re*b.im+a.im*b.re); }
nyq_complex_t nyq_complex_div(nyq_complex_t a, nyq_complex_t b) {
    double d = b.re*b.re + b.im*b.im;
    if (d < 1e-30) return NYQ_CMPLX(1e300*(a.re*b.re+a.im*b.im>0?1:-1), 1e300*(a.im*b.re-a.re*b.im>0?1:-1));
    return NYQ_CMPLX((a.re*b.re+a.im*b.im)/d, (a.im*b.re-a.re*b.im)/d);
}
nyq_complex_t nyq_complex_neg(nyq_complex_t a) { return NYQ_CMPLX(-a.re, -a.im); }
nyq_complex_t nyq_complex_conj(nyq_complex_t a) { return NYQ_CMPLX(a.re, -a.im); }
nyq_complex_t nyq_complex_inv(nyq_complex_t a) {
    double d = a.re*a.re + a.im*a.im;
    if (d < 1e-30) return NYQ_CMPLX(1e300*(a.re>0?1:-1), 1e300*(a.im>0?1:-1));
    return NYQ_CMPLX(a.re/d, -a.im/d);
}
double nyq_complex_abs(nyq_complex_t c) { return sqrt(c.re*c.re + c.im*c.im); }
double nyq_complex_arg(nyq_complex_t c) { return atan2(c.im, c.re); }
nyq_complex_t nyq_complex_exp(nyq_complex_t c) { double es = exp(c.re); return NYQ_CMPLX(es*cos(c.im), es*sin(c.im)); }
nyq_complex_t nyq_complex_log(nyq_complex_t c) {
    double r = nyq_complex_abs(c), th = nyq_complex_arg(c);
    if (r < 1e-30) return NYQ_CMPLX(-1e300, th);
    return NYQ_CMPLX(log(r), th);
}
nyq_complex_t nyq_complex_pow_real(nyq_complex_t c, double p) {
    double r = nyq_complex_abs(c), th = nyq_complex_arg(c);
    double rp = pow(r, p), nt = p * th;
    return NYQ_CMPLX(rp*cos(nt), rp*sin(nt));
}
nyq_complex_t nyq_complex_from_polar(double r, double th) { return NYQ_CMPLX(r*cos(th), r*sin(th)); }

/* === L3: Transfer Function Evaluation === */

nyq_complex_t nyq_evaluate_L(const nyq_system_t *sys, nyq_complex_t s) {
    if (!sys) return NYQ_CMPLX(1.0, 0.0);
    if (sys->num_poles == 0 && sys->num_zeros == 0) {
        nyq_complex_t r = NYQ_CMPLX(sys->gain, 0.0);
        if (sys->has_delay) {
            nyq_complex_t d = NYQ_CMPLX(-sys->time_delay*s.re, -sys->time_delay*s.im);
            r = nyq_complex_mul(r, nyq_complex_exp(d));
        }
        return r;
    }
    double lm = log(fabs(sys->gain));
    double ph = (sys->gain < 0) ? M_PI : 0.0;
    for (int i = 0; i < sys->num_zeros; i++) {
        nyq_complex_t diff = nyq_complex_sub(s, sys->zeros[i].location);
        double rr = nyq_complex_abs(diff), th = nyq_complex_arg(diff);
        lm += sys->zeros[i].multiplicity * log(rr);
        ph += sys->zeros[i].multiplicity * th;
    }
    for (int i = 0; i < sys->num_poles; i++) {
        nyq_complex_t diff = nyq_complex_sub(s, sys->poles[i].location);
        double rr = nyq_complex_abs(diff), th = nyq_complex_arg(diff);
        lm -= sys->poles[i].multiplicity * log(rr);
        ph -= sys->poles[i].multiplicity * th;
    }
    if (sys->has_delay) { lm -= sys->time_delay * s.re; ph -= sys->time_delay * s.im; }
    return NYQ_CMPLX(exp(lm)*cos(ph), exp(lm)*sin(ph));
}

nyq_complex_t nyq_evaluate_closed_loop(const nyq_system_t *sys, nyq_complex_t s) {
    nyq_complex_t L = nyq_evaluate_L(sys, s);
    nyq_complex_t one = NYQ_CMPLX(1.0, 0.0);
    return nyq_complex_div(L, nyq_complex_add(one, L));
}

nyq_complex_t nyq_evaluate_sensitivity(const nyq_system_t *sys, nyq_complex_t s) {
    nyq_complex_t L = nyq_evaluate_L(sys, s);
    return nyq_complex_inv(nyq_complex_add(NYQ_CMPLX(1.0,0.0), L));
}

nyq_complex_t nyq_evaluate_complementary_sensitivity(const nyq_system_t *sys, nyq_complex_t s) {
    return nyq_evaluate_closed_loop(sys, s);
}

nyq_complex_t nyq_evaluate_characteristic(const nyq_system_t *sys, nyq_complex_t s) {
    nyq_complex_t L = nyq_evaluate_L(sys, s);
    return NYQ_CMPLX(1.0 + L.re, L.im);
}

double nyq_return_difference(const nyq_system_t *sys, nyq_complex_t s) {
    nyq_complex_t F = nyq_evaluate_characteristic(sys, s);
    return nyq_complex_abs(F);
}

/* === L3: Frequency Response === */

void nyq_frequency_response(const nyq_system_t *sys, double omega,
                             double *mag_out, double *phase_deg_out) {
    nyq_complex_t s = NYQ_CMPLX(0.0, omega);
    nyq_complex_t L = nyq_evaluate_L(sys, s);
    if (mag_out) {
        double m = nyq_complex_abs(L);
        *mag_out = (m > 1e-300) ? 20.0*log10(m) : -600.0;
    }
    if (phase_deg_out) *phase_deg_out = nyq_complex_arg(L) * 180.0 / M_PI;
}

nyq_complex_t nyq_freqresp_complex(const nyq_system_t *sys, double omega) {
    return nyq_evaluate_L(sys, NYQ_CMPLX(0.0, omega));
}

/* === L5: Nyquist Contour Construction === */

int nyq_contour_create_standard(nyq_contour_t *contour,
                                 double w_min, double w_max, int num_pts,
                                 double indent_radius) {
    if (!contour || num_pts < 10 || w_min <= 0 || w_max <= w_min) return 0;
    memset(contour, 0, sizeof(nyq_contour_t));
    contour->type = NYQ_CONTOUR_STANDARD;
    contour->indent_radius = indent_radius;
    contour->has_indent = false;
    contour->num_indents = 0;
    int idx = 0;
    double lmin = log10(w_min), lmax = log10(w_max);
    /* Positive jw axis */
    for (int i = 0; i < num_pts && idx < NYQ_MAX_CONTOUR_PTS; i++) {
        double lw = lmin + (lmax - lmin) * i / (num_pts - 1);
        double w = pow(10.0, lw);
        contour->points[idx].s = NYQ_CMPLX(0.0, w);
        contour->points[idx].segment = NYQ_SEG_POS_JW_AXIS;
        idx++;
    }
    /* Infinite RHP semicircle */
    int ns = num_pts / 4; if (ns < 5) ns = 5;
    double Rs = w_max * 2.0;
    for (int i = 0; i < ns && idx < NYQ_MAX_CONTOUR_PTS; i++) {
        double th = M_PI/2.0 * (1.0 - (double)i/(ns-1)*2.0);
        contour->points[idx].s = NYQ_CMPLX(Rs*cos(th), Rs*sin(th));
        contour->points[idx].segment = NYQ_SEG_INF_SEMICIRCLE;
        idx++;
    }
    /* Negative jw axis (mirror of positive) */
    for (int i = num_pts - 1; i >= 0 && idx < NYQ_MAX_CONTOUR_PTS; i--) {
        double lw = lmin + (lmax - lmin) * i / (num_pts - 1);
        double w = pow(10.0, lw);
        contour->points[idx].s = NYQ_CMPLX(0.0, -w);
        contour->points[idx].segment = NYQ_SEG_NEG_JW_AXIS;
        idx++;
    }
    contour->num_points = idx;
    return idx;
}

int nyq_contour_create_rhp_region(nyq_contour_t *contour,
                                   double sigma_max, double w_max, int num_pts) {
    if (!contour || num_pts < 20 || sigma_max < 0 || w_max <= 0) return 0;
    memset(contour, 0, sizeof(nyq_contour_t));
    contour->type = NYQ_CONTOUR_RHP;
    int idx = 0, ns = num_pts / 4; if (ns < 5) ns = 5;
    /* Up at Re=sigma_max */
    for (int i = 0; i < ns && idx < NYQ_MAX_CONTOUR_PTS; i++) {
        double w = -w_max + 2.0*w_max*i/(ns-1);
        contour->points[idx].s = NYQ_CMPLX(sigma_max, w);
        contour->points[idx].segment = 0; idx++;
    }
    /* Right at Im=+w_max */
    for (int i = 0; i < ns && idx < NYQ_MAX_CONTOUR_PTS; i++) {
        double s = sigma_max - sigma_max*i/(ns-1);
        contour->points[idx].s = NYQ_CMPLX(s, w_max);
        contour->points[idx].segment = 0; idx++;
    }
    /* Down at Re=0 */
    for (int i = 0; i < ns && idx < NYQ_MAX_CONTOUR_PTS; i++) {
        double w = w_max - 2.0*w_max*i/(ns-1);
        contour->points[idx].s = NYQ_CMPLX(0.0, w);
        contour->points[idx].segment = 0; idx++;
    }
    /* Left at Im=-w_max */
    for (int i = 0; i < ns && idx < NYQ_MAX_CONTOUR_PTS; i++) {
        double s = sigma_max*i/(ns-1);
        contour->points[idx].s = NYQ_CMPLX(s, -w_max);
        contour->points[idx].segment = 0; idx++;
    }
    contour->num_points = idx;
    return idx;
}

int nyq_contour_create_custom(nyq_contour_t *contour,
                               const nyq_complex_t *s_points, int num_pts) {
    if (!contour || !s_points || num_pts <= 0 || num_pts > NYQ_MAX_CONTOUR_PTS) return 0;
    memset(contour, 0, sizeof(nyq_contour_t));
    contour->type = NYQ_CONTOUR_CUSTOM;
    for (int i = 0; i < num_pts; i++) {
        contour->points[i].s = s_points[i];
        contour->points[i].segment = i;
    }
    contour->num_points = num_pts;
    return num_pts;
}

void nyq_contour_free(nyq_contour_t *contour) { if (contour) memset(contour, 0, sizeof(nyq_contour_t)); }
int nyq_contour_copy(nyq_contour_t *dst, const nyq_contour_t *src) {
    if (!dst || !src) return -1;
    memcpy(dst, src, sizeof(nyq_contour_t)); return 0;
}

/* === L5: Nyquist Plot Construction === */

void nyq_plot_init(nyq_plot_t *plot, const nyq_system_t *sys) {
    if (!plot) return;
    memset(plot, 0, sizeof(nyq_plot_t));
    if (sys) nyq_system_copy(&plot->system, sys);
}

int nyq_plot_add_point(nyq_plot_t *plot, nyq_complex_t L_val,
                        double omega, int contour_idx) {
    if (!plot || plot->num_points >= NYQ_MAX_PLOT_PTS) return -1;
    int i = plot->num_points;
    plot->points[i].L_re_im = L_val;
    plot->points[i].omega = omega;
    double m = nyq_complex_abs(L_val);
    plot->points[i].magnitude_dB = (m > 1e-300) ? 20.0*log10(m) : -600.0;
    plot->points[i].phase_deg = nyq_complex_arg(L_val) * 180.0 / M_PI;
    plot->points[i].contour_idx = contour_idx;
    plot->num_points++;
    return i;
}

static void detect_real_crossings(nyq_plot_t *plot) {
    plot->num_real_crossings = 0;
    for (int i = 1; i < plot->num_points && plot->num_real_crossings < NYQ_MAX_CROSSINGS; i++) {
        double im1 = plot->points[i-1].L_re_im.im, im2 = plot->points[i].L_re_im.im;
        if (im1 * im2 < 0.0) {
            double t = -im1 / (im2 - im1);
            double re = plot->points[i-1].L_re_im.re + t*(plot->points[i].L_re_im.re - plot->points[i-1].L_re_im.re);
            double w = plot->points[i-1].omega + t*(plot->points[i].omega - plot->points[i-1].omega);
            int j = plot->num_real_crossings;
            plot->real_crossings[j].omega = w;
            plot->real_crossings[j].real_value = re;
            plot->real_crossings[j].left_to_right = (im1 < 0.0 && im2 > 0.0);
            plot->num_real_crossings++;
        }
    }
}

static void detect_gain_crossovers(nyq_plot_t *plot) {
    plot->num_gain_crossings = 0;
    for (int i = 1; i < plot->num_points && plot->num_gain_crossings < NYQ_MAX_CROSSINGS; i++) {
        double m1 = plot->points[i-1].magnitude_dB, m2 = plot->points[i].magnitude_dB;
        if (m1 * m2 < 0.0) {
            double t = -m1 / (m2 - m1);
            plot->gain_crossing_freqs[plot->num_gain_crossings] =
                plot->points[i-1].omega + t*(plot->points[i].omega - plot->points[i-1].omega);
            plot->num_gain_crossings++;
        }
    }
}

static void detect_phase_crossovers(nyq_plot_t *plot) {
    plot->num_phase_crossings = 0;
    for (int i = 1; i < plot->num_points && plot->num_phase_crossings < NYQ_MAX_CROSSINGS; i++) {
        double p1 = plot->points[i-1].phase_deg, p2 = plot->points[i].phase_deg;
        while (p1 > -90.0) p1 -= 360.0;
        while (p1 < -450.0) p1 += 360.0;
        while (p2 > -90.0) p2 -= 360.0;
        while (p2 < -450.0) p2 += 360.0;
        if (p1 != p2 && ((p1 > -180.0 && p2 < -180.0) || (p1 < -180.0 && p2 > -180.0))) {
            double t = (-180.0 - p1) / (p2 - p1);
            plot->phase_crossing_freqs[plot->num_phase_crossings] =
                plot->points[i-1].omega + t*(plot->points[i].omega - plot->points[i-1].omega);
            plot->num_phase_crossings++;
        }
    }
}

int nyq_plot_compute(nyq_plot_t *plot, const nyq_contour_t *contour) {
    if (!plot || !contour || contour->num_points <= 0) return 0;
    plot->num_points = 0; plot->is_computed = false;
    nyq_contour_copy(&plot->contour, contour);
    plot->w_min = 1e300; plot->w_max = -1e300;
    for (int i = 0; i < contour->num_points && plot->num_points < NYQ_MAX_PLOT_PTS; i++) {
        nyq_complex_t s = contour->points[i].s;
        nyq_complex_t L = nyq_evaluate_L(&plot->system, s);
        double omega = (fabs(s.re) < 1e-12) ? s.im : 0.0;
        nyq_plot_add_point(plot, L, omega, i);
        if (fabs(omega) < plot->w_min) plot->w_min = fabs(omega);
        if (fabs(omega) > plot->w_max) plot->w_max = fabs(omega);
    }
    nyq_plot_finalize(plot);
    plot->is_computed = true;
    return plot->num_points;
}

int nyq_plot_compute_auto(nyq_plot_t *plot, double w_min, double w_max, int num_pts) {
    nyq_contour_t c;
    int n = nyq_contour_create_standard(&c, w_min, w_max, num_pts, 1e-6);
    if (n <= 0) return 0;
    int r = nyq_plot_compute(plot, &c);
    nyq_contour_free(&c);
    return r;
}

void nyq_plot_finalize(nyq_plot_t *plot) {
    if (!plot || plot->num_points == 0) return;
    detect_real_crossings(plot);
    detect_gain_crossovers(plot);
    detect_phase_crossovers(plot);
    plot->is_computed = true;
}

void nyq_plot_free(nyq_plot_t *plot) { if (plot) memset(plot, 0, sizeof(nyq_plot_t)); }

void nyq_plot_print(const nyq_plot_t *plot, FILE *fp) {
    if (!plot || !fp) return;
    fprintf(fp, "--- Nyquist Plot ---\n  Points: %d\n  Freq range: [%g,%g] rad/s\n",
            plot->num_points, plot->w_min, plot->w_max);
    fprintf(fp, "  Real crossings: %d\n", plot->num_real_crossings);
    for (int i = 0; i < plot->num_real_crossings; i++)
        fprintf(fp, "    w=%g Re=%g\n", plot->real_crossings[i].omega, plot->real_crossings[i].real_value);
    fprintf(fp, "  Gain crossovers: %d\n", plot->num_gain_crossings);
    for (int i = 0; i < plot->num_gain_crossings; i++)
        fprintf(fp, "    %g rad/s\n", plot->gain_crossing_freqs[i]);
    fprintf(fp, "  Phase crossovers: %d\n", plot->num_phase_crossings);
    for (int i = 0; i < plot->num_phase_crossings; i++)
        fprintf(fp, "    %g rad/s\n", plot->phase_crossing_freqs[i]);
}

int nyq_plot_real_axis_crossings(nyq_plot_t *plot, double *omegas, double *real_vals, int max_cross) {
    if (!plot || !omegas || !real_vals || max_cross <= 0) return 0;
    int n = (plot->num_real_crossings < max_cross) ? plot->num_real_crossings : max_cross;
    for (int i = 0; i < n; i++) { omegas[i] = plot->real_crossings[i].omega; real_vals[i] = plot->real_crossings[i].real_value; }
    return n;
}

double nyq_plot_distance_to_critical(const nyq_plot_t *plot, double *distances, int max_pts) {
    if (!plot || plot->num_points == 0) return -1.0;
    double md = 1e300;
    int n = (plot->num_points < max_pts) ? plot->num_points : max_pts;
    for (int i = 0; i < n; i++) {
        double dx = plot->points[i].L_re_im.re - NYQ_CRITICAL_POINT_RE;
        double dy = plot->points[i].L_re_im.im - NYQ_CRITICAL_POINT_IM;
        double d = sqrt(dx*dx + dy*dy);
        if (distances) distances[i] = d;
        if (d < md) md = d;
    }
    return md;
}

/* === L6: Canonical System Factories === */

void nyq_system_second_order(nyq_system_t *sys, double zeta, double wn) {
    if (!sys) return;
    nyq_system_init(sys);
    sys->gain = wn * wn;
    if (zeta < 1.0) {
        double wd = wn * sqrt(1.0 - zeta*zeta);
        nyq_system_add_pole(sys, NYQ_CMPLX(-zeta*wn, wd), 1);
        nyq_system_add_pole(sys, NYQ_CMPLX(-zeta*wn, -wd), 1);
    } else if (zeta == 1.0) {
        nyq_system_add_pole(sys, NYQ_CMPLX(-wn, 0.0), 2);
    } else {
        double s1 = wn * (-zeta + sqrt(zeta*zeta - 1.0));
        double s2 = wn * (-zeta - sqrt(zeta*zeta - 1.0));
        nyq_system_add_pole(sys, NYQ_CMPLX(s1, 0.0), 1);
        nyq_system_add_pole(sys, NYQ_CMPLX(s2, 0.0), 1);
    }
}

void nyq_system_type1_second_order(nyq_system_t *sys, double zeta, double wn) {
    if (!sys) return;
    nyq_system_init(sys);
    sys->gain = wn * wn;
    nyq_system_add_pole(sys, NYQ_CMPLX(0.0, 0.0), 1);
    nyq_system_add_pole(sys, NYQ_CMPLX(-2.0*zeta*wn, 0.0), 1);
}

void nyq_system_third_order(nyq_system_t *sys, double p1, double p2, double p3) {
    if (!sys) return;
    nyq_system_init(sys);
    sys->gain = 1.0;
    nyq_system_add_pole(sys, NYQ_CMPLX(p1, 0.0), 1);
    nyq_system_add_pole(sys, NYQ_CMPLX(p2, 0.0), 1);
    nyq_system_add_pole(sys, NYQ_CMPLX(p3, 0.0), 1);
}

void nyq_system_nonminimum_phase(nyq_system_t *sys, double zero_rhp,
                                  double pole1, double pole2) {
    if (!sys) return;
    nyq_system_init(sys);
    sys->gain = 1.0;
    nyq_system_add_zero(sys, NYQ_CMPLX(zero_rhp, 0.0), 1);
    nyq_system_add_pole(sys, NYQ_CMPLX(pole1, 0.0), 1);
    nyq_system_add_pole(sys, NYQ_CMPLX(pole2, 0.0), 1);
}

void nyq_system_foptd(nyq_system_t *sys, double K, double T, double tau) {
    if (!sys) return;
    nyq_system_init(sys);
    sys->gain = K;
    sys->time_delay = tau;
    sys->has_delay = (tau > 0.0);
    nyq_system_add_pole(sys, NYQ_CMPLX(-1.0/T, 0.0), 1);
}

void nyq_system_type1_servo(nyq_system_t *sys, double K, double T) {
    if (!sys) return;
    nyq_system_init(sys);
    sys->gain = K;
    nyq_system_add_pole(sys, NYQ_CMPLX(0.0, 0.0), 1);
    nyq_system_add_pole(sys, NYQ_CMPLX(-1.0/T, 0.0), 1);
}

void nyq_system_conditionally_stable(nyq_system_t *sys, double K) {
    if (!sys) return;
    nyq_system_init(sys);
    sys->gain = K;
    nyq_system_add_pole(sys, NYQ_CMPLX(0.0, 0.0), 3);
    nyq_system_add_zero(sys, NYQ_CMPLX(-1.0, 0.0), 2);
}
