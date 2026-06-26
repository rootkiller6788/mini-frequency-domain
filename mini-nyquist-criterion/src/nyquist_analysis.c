/**
 * @file nyquist_analysis.c
 * @brief Frequency-domain analysis: sensitivity, complementary sensitivity,
 *        bandwidth estimation, resonance, Bode-Nyquist conversion, phase
 *        unwrapping, and comprehensive analysis reports.
 *
 * Each function implements an independent knowledge point from L3-L7.
 */

#include "nyquist_core.h"
#include "nyquist_analysis.h"
#include <string.h>

/* ===== L5: Log-space Frequency Sweep ===== */

int nyq_logspace_freqs(double *w_out, double w_min, double w_max, int num_pts) {
    if (!w_out || w_min <= 0 || w_max <= w_min || num_pts < 2) return 0;
    double log_min = log10(w_min), log_max = log10(w_max);
    for (int i = 0; i < num_pts; i++) {
        double log_w = log_min + (log_max - log_min) * i / (num_pts - 1);
        w_out[i] = pow(10.0, log_w);
    }
    return num_pts;
}

int nyq_linspace_freqs(double *w_out, double w_min, double w_max, int num_pts) {
    if (!w_out || num_pts < 2) return 0;
    double step = (w_max - w_min) / (num_pts - 1);
    for (int i = 0; i < num_pts; i++) w_out[i] = w_min + step * i;
    return num_pts;
}

/* ===== L5: Nyquist Plot Interpolation ===== */

nyq_complex_t nyq_interpolate_L_at_freq(const nyq_plot_t *plot, double omega) {
    /** Linear interpolation of L(jw) at frequency omega using the
     *  two nearest Nyquist plot points. */
    if (!plot || plot->num_points < 2)
        return NYQ_CMPLX(0.0, 0.0);
    /* Find bounding indices */
    int lo = 0, hi = plot->num_points - 1;
    for (int i = 0; i < plot->num_points - 1; i++) {
        double w1 = fabs(plot->points[i].omega);
        double w2 = fabs(plot->points[i+1].omega);
        if (omega >= w1 && omega <= w2) { lo = i; hi = i + 1; break; }
    }
    double w1 = fabs(plot->points[lo].omega);
    double w2 = fabs(plot->points[hi].omega);
    if (fabs(w2 - w1) < 1e-15) return plot->points[lo].L_re_im;
    double t = (omega - w1) / (w2 - w1);
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;
    return NYQ_CMPLX(
        plot->points[lo].L_re_im.re + t * (plot->points[hi].L_re_im.re - plot->points[lo].L_re_im.re),
        plot->points[lo].L_re_im.im + t * (plot->points[hi].L_re_im.im - plot->points[lo].L_re_im.im)
    );
}

void nyq_interpolate_freq_response(const nyq_plot_t *plot, double omega,
                                    double *mag_dB, double *phase_deg) {
    nyq_complex_t L = nyq_interpolate_L_at_freq(plot, omega);
    double mag = sqrt(L.re * L.re + L.im * L.im);
    if (mag_dB) *mag_dB = (mag > 1e-300) ? 20.0 * log10(mag) : -600.0;
    if (phase_deg) *phase_deg = atan2(L.im, L.re) * 180.0 / M_PI;
}

/* ===== L5: Sensitivity Function ===== */

int nyq_sensitivity_magnitude(const nyq_plot_t *plot,
                               double *S_mag_dB, int max_pts) {
    /** S(jw) = 1 / (1 + L(jw)). For each Nyquist point, compute |S| in dB. */
    if (!plot || !S_mag_dB || max_pts <= 0) return 0;
    int n = (plot->num_points < max_pts) ? plot->num_points : max_pts;
    for (int i = 0; i < n; i++) {
        double L_re = plot->points[i].L_re_im.re;
        double L_im = plot->points[i].L_re_im.im;
        double den_re = 1.0 + L_re;
        double den_im = L_im;
        double den_mag = sqrt(den_re * den_re + den_im * den_im);
        if (den_mag < 1e-15) {
            S_mag_dB[i] = 600.0; /* near-singular: large sensitivity */
        } else {
            S_mag_dB[i] = -20.0 * log10(den_mag);
        }
    }
    return n;
}

int nyq_comp_sensitivity_magnitude(const nyq_plot_t *plot,
                                    double *T_mag_dB, int max_pts) {
    /** T(jw) = L(jw) / (1 + L(jw)).
     *  |T| = |L| / |1+L|. When |L| >> 1, |T| approx 1.
     *  When |L| << 1, |T| approx |L|. */
    if (!plot || !T_mag_dB || max_pts <= 0) return 0;
    int n = (plot->num_points < max_pts) ? plot->num_points : max_pts;
    for (int i = 0; i < n; i++) {
        double L_re = plot->points[i].L_re_im.re;
        double L_im = plot->points[i].L_re_im.im;
        double L_mag = sqrt(L_re * L_re + L_im * L_im);
        double den_re = 1.0 + L_re;
        double den_im = L_im;
        double den_mag = sqrt(den_re * den_re + den_im * den_im);
        if (den_mag < 1e-15) {
            T_mag_dB[i] = 0.0; /* |T| -> 1 when denominator small with numerator */
        } else {
            T_mag_dB[i] = 20.0 * log10(L_mag / den_mag);
        }
    }
    return n;
}

/* ===== L5: Sensitivity Peaks ===== */

int nyq_sensitivity_peak(const nyq_plot_t *plot, double *Ms, double *w_Ms) {
    /** Ms = max_w |S(jw)|. The peak sensitivity is a key robustness metric.
     *  Ms = 1 / MM (modulus margin).
     *  Ms < 2.0 is a typical requirement for good robustness. */
    if (!plot || !Ms) return -1;
    double max_S = 0.0, best_w = 0.0;
    for (int i = 0; i < plot->num_points; i++) {
        double dx = plot->points[i].L_re_im.re - NYQ_CRITICAL_POINT_RE;
        double dy = plot->points[i].L_re_im.im - NYQ_CRITICAL_POINT_IM;
        double dist = sqrt(dx * dx + dy * dy);
        if (dist < 1e-15) dist = 1e-15;
        double S = 1.0 / dist;
        if (S > max_S) { max_S = S; best_w = plot->points[i].omega; }
    }
    *Ms = max_S;
    if (w_Ms) *w_Ms = best_w;
    return 0;
}

int nyq_comp_sensitivity_peak(const nyq_plot_t *plot, double *Mt, double *w_Mt) {
    /** Mt = max_w |T(jw)|. The peak complementary sensitivity.
     *  Large Mt indicates resonant amplification. */
    if (!plot || !Mt) return -1;
    double max_T = 0.0, best_w = 0.0;
    for (int i = 0; i < plot->num_points; i++) {
        double L_re = plot->points[i].L_re_im.re;
        double L_im = plot->points[i].L_re_im.im;
        double L_mag = sqrt(L_re * L_re + L_im * L_im);
        double den_re = 1.0 + L_re, den_im = L_im;
        double den_mag = sqrt(den_re * den_re + den_im * den_im);
        if (den_mag < 1e-15) { *Mt = 1e300; if (w_Mt) *w_Mt = plot->points[i].omega; return 0; }
        double T = L_mag / den_mag;
        if (T > max_T) { max_T = T; best_w = plot->points[i].omega; }
    }
    *Mt = max_T;
    if (w_Mt) *w_Mt = best_w;
    return 0;
}

/* ===== L3: Closed-Loop Bandwidth ===== */

int nyq_closed_loop_bandwidth(const nyq_plot_t *plot, double *w_b) {
    /** The closed-loop bandwidth w_b is approximately the gain crossover
     *  frequency (where |L(jw)| = 1 = 0 dB) for well-designed systems.
     *  For a more precise estimate, find where |T(jw)| = -3 dB. */
    if (!plot || !w_b) return -1;
    /* Strategy: find the first frequency where |T| drops below -3 dB
     *  from its DC value. For systems with |T(0)| approx 1, -3 dB
     *  corresponds to |T| = 1/sqrt(2) approx 0.707. */
    double T_DC = 0.0; /* Estimate |T(0)| from lowest frequency */
    int lo = 0;
    for (int i = 0; i < plot->num_points; i++) {
        if (fabs(plot->points[i].omega) < fabs(plot->points[lo].omega)) lo = i;
    }
    double L_re0 = plot->points[lo].L_re_im.re;
    double L_im0 = plot->points[lo].L_re_im.im;
    double L_mag0 = sqrt(L_re0 * L_re0 + L_im0 * L_im0);
    double den0 = sqrt((1.0 + L_re0) * (1.0 + L_re0) + L_im0 * L_im0);
    T_DC = (den0 > 1e-15) ? (L_mag0 / den0) : 1.0;

    double target = T_DC * 0.707106781; /* -3 dB relative to DC */
    for (int i = 0; i < plot->num_points - 1; i++) {
        double w1 = fabs(plot->points[i].omega);
        double L_re1 = plot->points[i].L_re_im.re;
        double L_im1 = plot->points[i].L_re_im.im;
        double T1 = sqrt(L_re1*L_re1 + L_im1*L_im1) /
                    sqrt((1.0+L_re1)*(1.0+L_re1) + L_im1*L_im1);
        double w2 = fabs(plot->points[i+1].omega);
        double L_re2 = plot->points[i+1].L_re_im.re;
        double L_im2 = plot->points[i+1].L_re_im.im;
        double T2 = sqrt(L_re2*L_re2 + L_im2*L_im2) /
                    sqrt((1.0+L_re2)*(1.0+L_re2) + L_im2*L_im2);
        if ((T1 - target) * (T2 - target) <= 0.0 && w2 > w1) {
            double t = (target - T1) / (T2 - T1);
            *w_b = w1 + t * (w2 - w1);
            return 0;
        }
    }
    /* Fallback: use gain crossover as approximation */
    return -1;
}

int nyq_crossover_frequency(const nyq_plot_t *plot, double *w_gc) {
    /** Find the primary gain crossover frequency (0 dB crossing). */
    if (!plot || !w_gc) return -1;
    if (plot->num_gain_crossings > 0) {
        *w_gc = plot->gain_crossing_freqs[0];
        return 0;
    }
    /* If no exact crossing found, estimate from nearest point to 0 dB */
    int best = 0;
    double best_dist = 1e300;
    for (int i = 0; i < plot->num_points; i++) {
        double d = fabs(plot->points[i].magnitude_dB);
        if (d < best_dist) { best_dist = d; best = i; }
    }
    *w_gc = fabs(plot->points[best].omega);
    return 0;
}

/* ===== L3: Resonance ===== */

int nyq_resonance(const nyq_plot_t *plot, double *Mr, double *w_r) {
    /** Mr = max_w |T(jw)| when there is a resonant peak.
     *  For second-order systems: Mr = 1/(2*zeta*sqrt(1-zeta^2)) for zeta < 1/sqrt(2).
     *  Mr = 1.0 means no resonance (overdamped or critically damped). */
    if (!plot || !Mr) return -1;
    double max_T = 1.0, best_w = 0.0;
    for (int i = 0; i < plot->num_points; i++) {
        double L_re = plot->points[i].L_re_im.re;
        double L_im = plot->points[i].L_re_im.im;
        double L_mag = sqrt(L_re * L_re + L_im * L_im);
        double den_mag = sqrt((1.0 + L_re) * (1.0 + L_re) + L_im * L_im);
        if (den_mag < 1e-12) { *Mr = 1e300; *w_r = plot->points[i].omega; return 0; }
        double T = L_mag / den_mag;
        if (T > max_T) { max_T = T; best_w = fabs(plot->points[i].omega); }
    }
    *Mr = max_T;
    if (w_r) *w_r = best_w;
    return 0;
}

/* ===== L3: Damping Ratio Estimation ===== */

double nyq_estimate_damping(const nyq_plot_t *plot) {
    /** Estimate damping ratio from phase margin.
     *  Approximate relationship: PM_deg approx 100 * zeta for zeta < 0.7.
     *  More accurately: zeta = sin(PM_rad / 2) for simple cases.
     *  This is a rough estimate valid for second-order dominant systems. */
    if (!plot) return -1.0;
    double pm_deg, pm_rad, w_gc;
    if (nyq_phase_margin(plot, &pm_deg, &pm_rad, &w_gc) != 0) return -1.0;
    /* zeta approx sin(PM/2) for second-order systems */
    double zeta = sin(pm_rad / 2.0);
    if (zeta < 0.0) zeta = 0.0;
    if (zeta > 1.0) zeta = 1.0;
    return zeta;
}

double nyq_estimate_settling_time(const nyq_plot_t *plot) {
    /** Estimate settling time: ts approx 4 / (zeta * w_b).
     *  Uses damping estimated from PM and bandwidth from crossover. */
    if (!plot) return -1.0;
    double zeta = nyq_estimate_damping(plot);
    if (zeta < 1e-12) return 1e300;
    double w_b;
    if (nyq_closed_loop_bandwidth(plot, &w_b) != 0) {
        if (nyq_crossover_frequency(plot, &w_b) != 0) return -1.0;
    }
    if (w_b < 1e-12) return 1e300;
    return 4.0 / (zeta * w_b);
}

/* ===== L5: Bode-to-Nyquist Conversion ===== */

int nyq_to_bode_magnitude(const nyq_plot_t *plot,
                           double *freqs, double *mag_dB, int max_pts) {
    if (!plot || !freqs || !mag_dB || max_pts <= 0) return 0;
    int n = (plot->num_points < max_pts) ? plot->num_points : max_pts;
    for (int i = 0; i < n; i++) {
        freqs[i] = fabs(plot->points[i].omega);
        mag_dB[i] = plot->points[i].magnitude_dB;
    }
    return n;
}

int nyq_to_bode_phase(const nyq_plot_t *plot,
                       double *freqs, double *phase_deg, int max_pts) {
    if (!plot || !freqs || !phase_deg || max_pts <= 0) return 0;
    int n = (plot->num_points < max_pts) ? plot->num_points : max_pts;
    for (int i = 0; i < n; i++) {
        freqs[i] = fabs(plot->points[i].omega);
        phase_deg[i] = plot->points[i].phase_deg;
    }
    return n;
}

int nyq_from_bode(nyq_plot_t *plot,
                   const double *freqs, const double *mag_dB,
                   const double *phase_deg, int num_pts) {
    /** Construct a Nyquist plot from Bode data.
     *  L(jw) = 10^(mag_dB/20) * exp(j * phase_deg * pi/180) */
    if (!plot || !freqs || !mag_dB || !phase_deg || num_pts <= 0) return 0;
    plot->num_points = 0;
    for (int i = 0; i < num_pts && plot->num_points < NYQ_MAX_PLOT_PTS; i++) {
        double mag_lin = pow(10.0, mag_dB[i] / 20.0);
        double phase_rad = phase_deg[i] * M_PI / 180.0;
        nyq_complex_t L = NYQ_CMPLX(mag_lin * cos(phase_rad), mag_lin * sin(phase_rad));
        nyq_plot_add_point(plot, L, freqs[i], i);
    }
    plot->is_computed = true;
    nyq_plot_finalize(plot);
    return plot->num_points;
}

/* ===== L3: Nyquist Plot Axis Intercepts ===== */

int nyq_real_axis_intercepts(const nyq_plot_t *plot,
                              double *real_vals, double *omegas, int max_n) {
    return nyq_plot_real_axis_crossings((nyq_plot_t*)plot, omegas, real_vals, max_n);
}

int nyq_imag_axis_intercepts(const nyq_plot_t *plot,
                              double *imag_vals, double *omegas, int max_n) {
    if (!plot || !imag_vals || max_n <= 0) return 0;
    int count = 0;
    for (int i = 1; i < plot->num_points && count < max_n; i++) {
        double re1 = plot->points[i-1].L_re_im.re;
        double re2 = plot->points[i].L_re_im.re;
        if (re1 * re2 < 0.0) {
            double t = -re1 / (re2 - re1);
            double im = plot->points[i-1].L_re_im.im +
                        t * (plot->points[i].L_re_im.im - plot->points[i-1].L_re_im.im);
            double w = plot->points[i-1].omega +
                       t * (plot->points[i].omega - plot->points[i-1].omega);
            imag_vals[count] = im;
            if (omegas) omegas[count] = w;
            count++;
        }
    }
    return count;
}

/* ===== L3: High-Frequency Behavior ===== */

int nyq_high_frequency_behavior(const nyq_system_t *sys,
                                 int *relative_degree, double *hf_phase_mult) {
    /** Determine the relative degree r = n_poles - n_zeros.
     *  As w -> infinity: |L(jw)| ~ K / w^r, arg(L) ~ -r * 90 degrees. */
    if (!sys) return -1;
    int r = sys->num_poles - sys->num_zeros;
    if (relative_degree) *relative_degree = r;
    if (hf_phase_mult) *hf_phase_mult = (double)r * (-90.0);
    return 0;
}

/* ===== L3: Low-Frequency Behavior (System Type) ===== */

int nyq_low_frequency_behavior(const nyq_system_t *sys,
                                int *type_num, double *K_v) {
    /** Determine system type from the number of poles at origin.
     *  Type 0: no integrator, |L(0)| = K, phase starts at 0 deg.
     *  Type 1: one integrator, |L(jw)| ~ K/w at low w, phase at -90 deg.
     *  Type 2: two integrators, |L| ~ K/w^2, phase at -180 deg. */
    if (!sys) return -1;
    int n_origin = nyq_count_origin_poles(sys);
    if (type_num) *type_num = n_origin;
    if (K_v) {
        if (n_origin == 1) {
            /* Velocity error constant Kv = lim_{s->0} s*L(s) */
            /* For L(s) with a pole at origin: L(s) = K/s * N(s)/D(s)
             *  Kv = lim_{s->0} s * L(s) = K * N(0)/D(0) */
            double num_val = 1.0, den_val = 1.0;
            nyq_complex_t zero = NYQ_CMPLX(0.0, 0.0);
            for (int i = 0; i < sys->num_zeros; i++) {
                nyq_complex_t d = nyq_complex_sub(zero, sys->zeros[i].location);
                num_val *= pow(nyq_complex_abs(d), sys->zeros[i].multiplicity);
            }
            for (int i = 0; i < sys->num_poles; i++) {
                if (fabs(sys->poles[i].location.re) < 1e-12 &&
                    fabs(sys->poles[i].location.im) < 1e-12) continue; /* skip origin pole */
                nyq_complex_t d = nyq_complex_sub(zero, sys->poles[i].location);
                den_val *= pow(nyq_complex_abs(d), sys->poles[i].multiplicity);
            }
            *K_v = sys->gain * num_val / den_val;
        } else if (n_origin == 2) {
            /* Acceleration error constant Ka */
            double num_val = 1.0, den_val = 1.0;
            nyq_complex_t zero = NYQ_CMPLX(0.0, 0.0);
            for (int i = 0; i < sys->num_zeros; i++) {
                nyq_complex_t d = nyq_complex_sub(zero, sys->zeros[i].location);
                num_val *= pow(nyq_complex_abs(d), sys->zeros[i].multiplicity);
            }
            int skip_origin = 0;
            for (int i = 0; i < sys->num_poles; i++) {
                if (fabs(sys->poles[i].location.re) < 1e-12 &&
                    fabs(sys->poles[i].location.im) < 1e-12 &&
                    skip_origin < 2) { skip_origin++; continue; }
                nyq_complex_t d = nyq_complex_sub(zero, sys->poles[i].location);
                den_val *= pow(nyq_complex_abs(d), sys->poles[i].multiplicity);
            }
            *K_v = sys->gain * num_val / den_val;
        } else {
            *K_v = sys->gain;
        }
    }
    return 0;
}

/* ===== L5: Phase Unwrapping ===== */

int nyq_unwrap_phase(double *phase_deg, int num_pts, double jump_threshold) {
    /** Phase unwrapping: remove 360-degree jumps to produce a continuous
     *  phase curve. Essential for systems with high relative degree. */
    if (!phase_deg || num_pts < 2) return -1;
    if (jump_threshold <= 0.0) jump_threshold = 180.0;
    for (int i = 1; i < num_pts; i++) {
        double diff = phase_deg[i] - phase_deg[i-1];
        while (diff > jump_threshold) {
            phase_deg[i] -= 360.0;
            diff -= 360.0;
        }
        while (diff < -jump_threshold) {
            phase_deg[i] += 360.0;
            diff += 360.0;
        }
    }
    return 0;
}

/* ===== L7: Comprehensive Frequency-Domain Analysis Report ===== */

void nyq_analysis_report(const nyq_system_t *sys, const nyq_plot_t *plot,
                          FILE *fp) {
    if (!sys || !plot || !fp) return;
    fprintf(fp, "========================================================\n");
    fprintf(fp, "  NYQUIST FREQUENCY-DOMAIN ANALYSIS REPORT\n");
    fprintf(fp, "========================================================\n\n");

    /* System summary */
    fprintf(fp, "--- System Summary ---\n");
    nyq_system_print(sys, fp);

    int P = nyq_count_rhp_poles(sys);
    int n_origin = nyq_count_origin_poles(sys);
    fprintf(fp, "  Open-loop RHP poles (P): %d\n", P);
    fprintf(fp, "  Integrators (poles at origin): %d\n", n_origin);

    /* Nyquist plot summary */
    fprintf(fp, "\n--- Nyquist Plot Summary ---\n");
    fprintf(fp, "  Points: %d\n", plot->num_points);
    fprintf(fp, "  Frequency range: [%g, %g] rad/s\n", plot->w_min, plot->w_max);

    /* Stability result */
    fprintf(fp, "\n--- Stability Analysis ---\n");
    nyq_stability_result_t stab_result;
    if (nyq_stability_criterion(sys, plot, &stab_result) == 0) {
        fprintf(fp, "  N (encirclements): %d\n", stab_result.N);
        fprintf(fp, "  P (open-loop RHP): %d\n", stab_result.P);
        fprintf(fp, "  Z (closed-loop RHP): %d\n", stab_result.Z);
        fprintf(fp, "  CLOSED-LOOP STABLE: %s\n",
                stab_result.is_stable ? "YES" : "NO");
    }

    /* Stability margins */
    fprintf(fp, "\n--- Stability Margins ---\n");
    nyq_margins_t margins;
    if (nyq_compute_margins(plot, &margins) == 0) {
        fprintf(fp, "  Gain Margin:       %.2f dB (%.4f linear)\n",
                margins.gain_margin_dB, margins.gain_margin_linear);
        fprintf(fp, "  Phase Margin:      %.2f deg (%.4f rad)\n",
                margins.phase_margin_deg, margins.phase_margin_rad);
        fprintf(fp, "  Gain Crossover:    %.4f rad/s\n", margins.gain_crossover_freq);
        fprintf(fp, "  Phase Crossover:   %.4f rad/s\n", margins.phase_crossover_freq);
        fprintf(fp, "  Modulus Margin:    %.6f\n", margins.modulus_margin);
        fprintf(fp, "  Delay Margin:      %.6f s\n", margins.delay_margin);
        fprintf(fp, "  Sensitivity Peak:  %.4f (%.2f dB)\n",
                margins.sensitivity_peak,
                20.0 * log10(margins.sensitivity_peak > 0 ? margins.sensitivity_peak : 1e-6));
    }

    /* Sensitivity analysis */
    fprintf(fp, "\n--- Sensitivity Analysis ---\n");
    double Ms, w_Ms, Mt, w_Mt;
    if (nyq_sensitivity_peak(plot, &Ms, &w_Ms) == 0)
        fprintf(fp, "  Peak Sensitivity Ms: %.4f at %.4f rad/s\n", Ms, w_Ms);
    if (nyq_comp_sensitivity_peak(plot, &Mt, &w_Mt) == 0)
        fprintf(fp, "  Peak Comp. Sensitivity Mt: %.4f at %.4f rad/s\n", Mt, w_Mt);

    /* Performance estimates */
    fprintf(fp, "\n--- Performance Estimates ---\n");
    double zeta = nyq_estimate_damping(plot);
    double ts = nyq_estimate_settling_time(plot);
    double w_b, w_gc;
    fprintf(fp, "  Est. Damping Ratio: %.4f\n", zeta);
    if (nyq_closed_loop_bandwidth(plot, &w_b) == 0)
        fprintf(fp, "  Closed-Loop BW:     %.4f rad/s\n", w_b);
    if (nyq_crossover_frequency(plot, &w_gc) == 0)
        fprintf(fp, "  Crossover Freq:     %.4f rad/s\n", w_gc);
    fprintf(fp, "  Est. Settling Time: %.4f s\n", ts);

    /* Conditional stability */
    fprintf(fp, "\n--- Conditional Stability ---\n");
    bool is_cond;
    double K_min, K_max;
    if (nyq_is_conditionally_stable(plot, &is_cond, &K_min, &K_max) == 0) {
        fprintf(fp, "  Conditionally Stable: %s\n", is_cond ? "YES" : "NO");
        if (is_cond)
            fprintf(fp, "  Stable Gain Range: [%.4f, %.4f]\n", K_min, K_max);
    }

    /* High-frequency behavior */
    int rel_deg;
    double hf_phase;
    nyq_high_frequency_behavior(sys, &rel_deg, &hf_phase);
    fprintf(fp, "\n--- High-Frequency Behavior ---\n");
    fprintf(fp, "  Relative Degree: %d\n", rel_deg);
    fprintf(fp, "  Asymptotic Phase: %.1f deg\n", hf_phase);

    /* Low-frequency behavior */
    int type_num;
    double K_error;
    nyq_low_frequency_behavior(sys, &type_num, &K_error);
    fprintf(fp, "\n--- Low-Frequency Behavior ---\n");
    fprintf(fp, "  System Type: %d\n", type_num);
    if (type_num >= 1)
        fprintf(fp, "  Error Constant: %.6f\n", K_error);

    fprintf(fp, "\n========================================================\n");
    fprintf(fp, "  END OF REPORT\n");
    fprintf(fp, "========================================================\n");
}
