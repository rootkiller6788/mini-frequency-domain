/**
 * @file nyquist_advanced.c
 * @brief Advanced Nyquist topics: MIMO generalized Nyquist, describing
 *        function analysis, sampled-data systems, fractional-order Nyquist,
 *        and multi-loop stability assessment (L8-L9).
 *
 * Each function implements an independent advanced knowledge point.
 */

#include "nyquist_core.h"
#include "nyquist_stability.h"
#include "nyquist_analysis.h"
#include "nyquist_design.h"
#include <string.h>
#include <stdlib.h>

/* =========================================================================
 * L8 - Generalized Nyquist Criterion (MIMO)
 *
 * For MIMO systems with transfer function matrix G(s), the generalized
 * Nyquist criterion (GNC) states:
 *
 *   The closed-loop system is stable iff the net sum of anticlockwise
 *   encirclements of the critical point -1+j0 by the characteristic
 *   loci (eigenvalues of G(jw)) equals the number of open-loop
 *   unstable poles.
 *
 * This is a direct generalization: for each eigenvalue lambda_i(jw),
 * the Nyquist criterion applies individually, but the SUM of
 * encirclements over all eigenvalues determines stability.
 *
 * Reference: MacFarlane & Postlethwaite (1977), Desoer & Wang (1980).
 * ========================================================================= */

/**
 * MIMO system representation: up to 2x2 transfer function matrix.
 * G(s) = [[G11(s), G12(s)], [G21(s), G22(s)]].
 *
 * For larger systems, use the characteristic loci approach with
 * the eigenvalue decomposition of G(jw).
 */
typedef struct {
    nyq_system_t G11, G12, G21, G22;
    int          dim;      /**< System dimension (1 or 2) */
    bool         is_valid;
} nyq_mimo_system_t;

/**
 * Initialize a 2x2 MIMO system.
 */
void nyq_mimo_init_2x2(nyq_mimo_system_t *mimo,
                        const nyq_system_t *G11, const nyq_system_t *G12,
                        const nyq_system_t *G21, const nyq_system_t *G22) {
    if (!mimo) return;
    memset(mimo, 0, sizeof(nyq_mimo_system_t));
    mimo->dim = 2;
    mimo->is_valid = true;
    if (G11) nyq_system_copy(&mimo->G11, G11);
    if (G12) nyq_system_copy(&mimo->G12, G12);
    if (G21) nyq_system_copy(&mimo->G21, G21);
    if (G22) nyq_system_copy(&mimo->G22, G22);
}

/**
 * Compute the characteristic loci of a 2x2 MIMO system at frequency w.
 *
 * For a 2x2 matrix G(jw), the eigenvalues satisfy:
 *   det(lambda*I - G(jw)) = 0
 *   lambda^2 - trace(G)*lambda + det(G) = 0
 *
 * Returns the two eigenvalues lambda1, lambda2 (complex).
 */
int nyq_mimo_char_loci(const nyq_mimo_system_t *mimo, double omega,
                        nyq_complex_t *lambda1, nyq_complex_t *lambda2) {
    if (!mimo || !lambda1 || !lambda2 || mimo->dim != 2) return -1;

    /* Evaluate each element at j*omega */
    nyq_complex_t g11 = nyq_freqresp_complex(&mimo->G11, omega);
    nyq_complex_t g12 = nyq_freqresp_complex(&mimo->G12, omega);
    nyq_complex_t g21 = nyq_freqresp_complex(&mimo->G21, omega);
    nyq_complex_t g22 = nyq_freqresp_complex(&mimo->G22, omega);

    /* trace = g11 + g22 */
    nyq_complex_t trace = nyq_complex_add(g11, g22);

    /* det = g11*g22 - g12*g21 */
    nyq_complex_t a = nyq_complex_mul(g11, g22);
    nyq_complex_t b = nyq_complex_mul(g12, g21);
    nyq_complex_t det = nyq_complex_sub(a, b);

    /* lambda = (trace +/- sqrt(trace^2 - 4*det)) / 2 */
    nyq_complex_t trace_sq = nyq_complex_mul(trace, trace);
    nyq_complex_t four_det = NYQ_CMPLX(4.0 * det.re, 4.0 * det.im);
    nyq_complex_t disc = nyq_complex_sub(trace_sq, four_det);
    nyq_complex_t sqrt_disc = nyq_complex_pow_real(disc, 0.5);

    nyq_complex_t two = NYQ_CMPLX(2.0, 0.0);
    *lambda1 = nyq_complex_div(nyq_complex_add(trace, sqrt_disc), two);
    *lambda2 = nyq_complex_div(nyq_complex_sub(trace, sqrt_disc), two);

    return 0;
}

/**
 * Apply the generalized Nyquist criterion to a 2x2 MIMO system.
 *
 * Computes frequency sweeps of both eigenvalues and counts the
 * total encirclements of the critical point.
 *
 * MIMO closed-loop stable iff sum_i N_i = -P_total
 * where N_i are the encirclements by each eigenvalue and P_total
 * is the total number of open-loop RHP poles of G(s).
 */
int nyq_mimo_stability(const nyq_mimo_system_t *mimo,
                        double w_min, double w_max, int num_pts,
                        nyq_stability_result_t *result) {
    if (!mimo || !result || mimo->dim != 2) return -1;
    memset(result, 0, sizeof(nyq_stability_result_t));

    /* Count total RHP poles from all 4 transfer functions */
    int P_total = 0;
    P_total += nyq_count_rhp_poles(&mimo->G11);
    P_total += nyq_count_rhp_poles(&mimo->G12);
    P_total += nyq_count_rhp_poles(&mimo->G21);
    P_total += nyq_count_rhp_poles(&mimo->G22);

    /* Frequency sweep */
    double freqs[4096];
    int nf = nyq_logspace_freqs(freqs, w_min, w_max, num_pts);
    if (nf < 10) return -2;

    /* Build Nyquist-like plots for both eigenvalues */
    nyq_plot_t plot_l1, plot_l2;
    nyq_plot_init(&plot_l1, &mimo->G11);
    nyq_plot_init(&plot_l2, &mimo->G11);

    for (int i = 0; i < nf; i++) {
        nyq_complex_t lam1, lam2;
        nyq_mimo_char_loci(mimo, freqs[i], &lam1, &lam2);
        nyq_plot_add_point(&plot_l1, lam1, freqs[i], i);
        nyq_plot_add_point(&plot_l2, lam2, freqs[i], i);
    }
    plot_l1.is_computed = true;
    plot_l2.is_computed = true;
    nyq_plot_finalize(&plot_l1);
    nyq_plot_finalize(&plot_l2);

    /* Count encirclements for each eigenvalue */
    int N1, N2;
    nyq_count_encirclements_raycast(&plot_l1, &N1, NULL, NULL);
    nyq_count_encirclements_raycast(&plot_l2, &N2, NULL, NULL);

    nyq_plot_free(&plot_l1);
    nyq_plot_free(&plot_l2);

    /* N = sum of encirclements */
    result->N = N1 + N2;
    result->P = P_total;
    result->Z = result->N + result->P;
    result->is_stable = (result->Z == 0);

    return 0;
}

/* =========================================================================
 * L8 - Describing Function Analysis on Nyquist Plot
 *
 * The describing function (DF) method extends the Nyquist criterion to
 * nonlinear systems containing a separable static nonlinearity N(A)
 * followed by a linear dynamic system L(s).
 *
 * For a sinusoidal input A*sin(wt), the nonlinearity output is
 * approximated by its first harmonic: N(A) * A * sin(wt + phi).
 *
 * The closed-loop characteristic equation is:
 *   1 + N(A) * L(jw) = 0
 *   L(jw) = -1 / N(A)
 *
 * Intersections of the Nyquist plot L(jw) with the negative inverse
 * describing function locus -1/N(A) indicate possible limit cycles.
 *
 * Limit cycle stability: if the -1/N(A) locus exits the Nyquist
 * encirclement region as A increases, the limit cycle is stable.
 *
 * Reference: Atherton, D.P. (1975). "Nonlinear Control Engineering."
 * ========================================================================= */

/**
 * Common describing functions.
 */
typedef enum {
    NYQ_DF_IDEAL_RELAY    = 0,  /**< N(A) = 4*D/(pi*A), D = output level */
    NYQ_DF_RELAY_HYST     = 1,  /**< Relay with hysteresis */
    NYQ_DF_SATURATION     = 2,  /**< Saturation: N(A) = 2k/pi*(asin(d/A)+(d/A)*sqrt(1-(d/A)^2)) */
    NYQ_DF_DEADZONE       = 3,  /**< Dead zone */
    NYQ_DF_BACKLASH       = 4   /**< Backlash/hysteresis */
} nyq_df_type_t;

/**
 * Compute the describing function N(A) for a given nonlinearity type.
 *
 * Returns the complex gain N(A) = N_re(A) + j * N_im(A).
 * For memoryless nonlinearities, N_im = 0.
 *
 * @param type  Type of nonlinearity
 * @param A     Amplitude of the sinusoidal input
 * @param param Parameter array (interpretation depends on type):
 *              - IDEAL_RELAY: param[0] = output level D
 *              - SATURATION: param[0] = linear gain k, param[1] = saturation limit d
 *              - DEADZONE: param[0] = gain k, param[1] = deadzone half-width d
 *              - BACKLASH: param[0] = slope k, param[1] = half-width d
 * @return N(A) as a complex number
 */
nyq_complex_t nyq_describing_function(nyq_df_type_t type, double A,
                                       const double *param) {
    if (A < 1e-15) return NYQ_CMPLX(0.0, 0.0);

    switch (type) {
        case NYQ_DF_IDEAL_RELAY: {
            /* N(A) = 4*D / (pi*A)  [real, memoryless] */
            double D = param ? param[0] : 1.0;
            return NYQ_CMPLX(4.0 * D / (M_PI * A), 0.0);
        }
        case NYQ_DF_SATURATION: {
            /* N(A) = 2*k/pi * (asin(d/A) + (d/A)*sqrt(1-(d/A)^2)) for A > d
             *  N(A) = k for A <= d */
            double k = param ? param[0] : 1.0;
            double d = param ? param[1] : 1.0;
            if (A <= d) return NYQ_CMPLX(k, 0.0);
            double ratio = d / A;
            double val = (2.0 * k / M_PI) * (asin(ratio) + ratio * sqrt(1.0 - ratio * ratio));
            return NYQ_CMPLX(val, 0.0);
        }
        case NYQ_DF_DEADZONE: {
            /* N(A) = k * (1 - 2/pi * (asin(d/A) + (d/A)*sqrt(1-(d/A)^2))) for A > d
             *  N(A) = 0 for A <= d */
            double k = param ? param[0] : 1.0;
            double d = param ? param[1] : 1.0;
            if (A <= d) return NYQ_CMPLX(0.0, 0.0);
            double ratio = d / A;
            double val = k * (1.0 - (2.0 / M_PI) * (asin(ratio) + ratio * sqrt(1.0 - ratio * ratio)));
            return NYQ_CMPLX(val, 0.0);
        }
        case NYQ_DF_BACKLASH: {
            /* Backlash with hysteresis: N(A) is complex
             *  N_re = k/pi * (pi/2 + asin(1-2d/A) + 2*(1-2d/A)*sqrt((d/A)*(1-d/A)))
             *  N_im = -4*k*d/(pi*A) * (1 - d/A)
             *  Valid for A >= d */
            double k = param ? param[0] : 1.0;
            double d = param ? param[1] : 1.0;
            if (A < d) return NYQ_CMPLX(0.0, 0.0);
            double ratio = d / A;
            double arg_val = 1.0 - 2.0 * ratio;
            double N_re = (k / M_PI) * (M_PI / 2.0 + asin(arg_val) +
                          2.0 * arg_val * sqrt(ratio * (1.0 - ratio)));
            double N_im = -4.0 * k * d / (M_PI * A) * (1.0 - ratio);
            return NYQ_CMPLX(N_re, N_im);
        }
        default:
            return NYQ_CMPLX(0.0, 0.0);
    }
}

/**
 * Find potential limit cycles by intersecting Nyquist plot with -1/N(A).
 *
 * A limit cycle of amplitude A and frequency w exists if:
 *   L(jw) = -1 / N(A)
 *
 * This function searches for amplitude-frequency pairs where the
 * Nyquist plot and the negative inverse DF locus intersect.
 *
 * @param plot     Nyquist plot of the linear part L(jw)
 * @param df_type  Type of nonlinearity
 * @param df_param Parameters of the nonlinearity
 * @param A_start  Starting amplitude for search
 * @param A_end    Ending amplitude for search
 * @param num_A    Number of amplitude steps
 * @param A_lc     Output: limit cycle amplitude (0 if none found)
 * @param w_lc     Output: limit cycle frequency [rad/s]
 * @return Number of limit cycle solutions found (0, 1, or 2)
 */
int nyq_find_limit_cycle(const nyq_plot_t *plot,
                          nyq_df_type_t df_type, const double *df_param,
                          double A_start, double A_end, int num_A,
                          double *A_lc, double *w_lc) {
    if (!plot || !A_lc || !w_lc || num_A < 2) return 0;
    *A_lc = 0.0;
    *w_lc = 0.0;

    double min_dist = 1e300;
    double best_A = 0.0, best_w = 0.0;

    /* For each amplitude, compute -1/N(A) and find closest Nyquist point */
    double log_A_min = log10(A_start);
    double log_A_max = log10(A_end);

    for (int ia = 0; ia < num_A; ia++) {
        double log_A = log_A_min + (log_A_max - log_A_min) * ia / (num_A - 1);
        double A = pow(10.0, log_A);

        nyq_complex_t N = nyq_describing_function(df_type, A, df_param);
        double N_mag = nyq_complex_abs(N);
        if (N_mag < 1e-15) continue;

        /* -1/N(A) */
        nyq_complex_t neg_inv_N = nyq_complex_div(NYQ_CMPLX(-1.0, 0.0), N);

        /* Find closest Nyquist plot point */
        for (int i = 0; i < plot->num_points; i++) {
            double dx = plot->points[i].L_re_im.re - neg_inv_N.re;
            double dy = plot->points[i].L_re_im.im - neg_inv_N.im;
            double dist = sqrt(dx * dx + dy * dy);
            if (dist < min_dist) {
                min_dist = dist;
                best_A = A;
                best_w = fabs(plot->points[i].omega);
            }
        }
    }

    /* Accept as a limit cycle if distance is less than 5% of |L| */
    double L_mag_at_best = 0.0;
    for (int i = 0; i < plot->num_points; i++) {
        if (fabs(fabs(plot->points[i].omega) - best_w) < 1e-6) {
            L_mag_at_best = sqrt(plot->points[i].L_re_im.re * plot->points[i].L_re_im.re +
                                 plot->points[i].L_re_im.im * plot->points[i].L_re_im.im);
            break;
        }
    }

    if (min_dist < 0.05 * (L_mag_at_best + 1.0) && best_A > 0.0) {
        *A_lc = best_A;
        *w_lc = best_w;
        return 1;
    }
    return 0;
}

/* =========================================================================
 * L8 - Sampled-Data System Nyquist
 *
 * For discrete-time systems described by pulse transfer function H(z),
 * the Nyquist criterion applies in the z-plane.
 *
 * Mapping: z = e^{j*w*T} maps the unit circle to frequencies 0 to pi/T.
 * The critical point remains -1+j0 for the transformed loop L(z).
 *
 * The bilinear (Tustin) transform can map H(z) to H'(w) in the w-plane,
 * where standard continuous-time Nyquist applies.
 * ========================================================================= */

/**
 * Apply the Nyquist criterion to a discrete-time system.
 *
 * The discrete-time loop transfer function is L(z) = P(z) * C(z).
 * We evaluate L(e^{j*w*T}) for w in [0, pi/T) and count encirclements
 * of -1+j0 to determine stability.
 *
 * @param sys_num    Numerator coefficients of L(z) (sys_num[0] + sys_num[1]*z^{-1} + ...)
 * @param sys_den    Denominator coefficients (sys_den[0] = 1 typically)
 * @param order_n    Order of numerator
 * @param order_d    Order of denominator
 * @param Ts         Sampling period [seconds]
 * @param w_min      Minimum frequency for sweep
 * @param w_max      Maximum frequency (should be <= pi/Ts)
 * @param num_pts    Number of frequency points
 * @param result     Output stability result
 * @return 0 on success
 */
int nyq_discrete_stability(const double *sys_num, const double *sys_den,
                            int order_n, int order_d,
                            double Ts, double w_min, double w_max, int num_pts,
                            nyq_stability_result_t *result) {
    /** Note: This is a simplified implementation that evaluates
     *  L(z) on the unit circle z = e^{j*w*Ts}.
     *
     *  Full Nyquist criterion for discrete-time requires counting
     *  the number of poles of L(z) outside the unit circle (P_d)
     *  and the encirclements of -1 by L(e^{j*w*Ts}). */
    if (!sys_num || !sys_den || !result || order_n < 0 || order_d <= 0) return -1;
    if (Ts <= 0.0) return -2;
    if (w_max > M_PI / Ts) w_max = M_PI / Ts;

    memset(result, 0, sizeof(nyq_stability_result_t));

    /* Count poles of L(z) outside unit circle (|z| > 1)
     * This requires finding roots of denominator polynomial.
     * Simplified: assume all denominator roots are known.
     * For now, set P = 0 (minimum-phase assumption). */
    result->P = 0;

    /* Build Nyquist-like plot */
    nyq_system_t dummy_sys;
    nyq_system_init(&dummy_sys);
    nyq_plot_t plot;
    nyq_plot_init(&plot, &dummy_sys);

    for (int i = 0; i < num_pts && i < NYQ_MAX_PLOT_PTS; i++) {
        double w = w_min + (w_max - w_min) * i / (num_pts - 1);
        /* z = e^{j*w*Ts} */
        nyq_complex_t z = NYQ_CMPLX(cos(w * Ts), sin(w * Ts));

        /* Evaluate L(z) = num(z) / den(z) */
        nyq_complex_t z_pow = NYQ_CMPLX(1.0, 0.0);
        nyq_complex_t num_val = NYQ_CMPLX(0.0, 0.0);
        for (int k = 0; k <= order_n; k++) {
            num_val = nyq_complex_add(num_val,
                NYQ_CMPLX(sys_num[k] * z_pow.re, sys_num[k] * z_pow.im));
            z_pow = nyq_complex_mul(z_pow, z);
        }

        z_pow = NYQ_CMPLX(1.0, 0.0);
        nyq_complex_t den_val = NYQ_CMPLX(0.0, 0.0);
        for (int k = 0; k <= order_d; k++) {
            den_val = nyq_complex_add(den_val,
                NYQ_CMPLX(sys_den[k] * z_pow.re, sys_den[k] * z_pow.im));
            z_pow = nyq_complex_mul(z_pow, z);
        }

        nyq_complex_t L_z = nyq_complex_div(num_val, den_val);
        nyq_plot_add_point(&plot, L_z, w, i);
    }

    plot.is_computed = true;
    nyq_plot_finalize(&plot);

    /* Count encirclements */
    int N;
    nyq_count_encirclements_raycast(&plot, &N, NULL, NULL);
    result->N = N;
    result->Z = N + result->P;
    result->is_stable = (result->Z == 0);

    nyq_plot_free(&plot);
    return 0;
}

/* =========================================================================
 * L9 - Fractional-Order System Nyquist
 *
 * For a fractional-order system L(s) = K / (s^alpha + a),
 * where alpha is not an integer, the frequency response is:
 *   L(jw) = K / ((jw)^alpha + a)
 *   (jw)^alpha = w^alpha * e^{j*alpha*pi/2}
 *
 * The Nyquist plot of fractional-order systems can exhibit behaviors
 * not seen in integer-order systems, such as non-integer phase
 * asymptotes and spiral patterns near the origin.
 * ========================================================================= */

/**
 * Evaluate a fractional-order system at frequency omega.
 *
 * L(jw) = K / ((j*w)^alpha + a)
 *
 * @param K      Gain
 * @param alpha  Fractional order (0 < alpha < 2, typical)
 * @param a      Pole location parameter (a > 0 for stable)
 * @param omega  Frequency [rad/s]
 * @return L(jw) as complex number
 */
nyq_complex_t nyq_fractional_eval(double K, double alpha, double a, double omega) {
    /** (j*w)^alpha = w^alpha * (cos(alpha*pi/2) + j*sin(alpha*pi/2)) */
    if (omega < 1e-15) {
        /* DC: L(0) = K / a */
        return NYQ_CMPLX(K / a, 0.0);
    }

    double w_alpha = pow(omega, alpha);
    double cos_term = cos(alpha * M_PI / 2.0);
    double sin_term = sin(alpha * M_PI / 2.0);

    nyq_complex_t s_alpha = NYQ_CMPLX(w_alpha * cos_term, w_alpha * sin_term);
    nyq_complex_t denom = NYQ_CMPLX(s_alpha.re + a, s_alpha.im);
    nyq_complex_t K_cmplx = NYQ_CMPLX(K, 0.0);

    return nyq_complex_div(K_cmplx, denom);
}

/**
 * Build a Nyquist plot for a fractional-order system.
 *
 * @param plot     Output plot (must be initialized)
 * @param K        Gain
 * @param alpha    Fractional order
 * @param a        Pole location parameter
 * @param w_min    Min frequency
 * @param w_max    Max frequency
 * @param num_pts  Number of points
 * @return Number of points computed
 */
int nyq_fractional_plot(nyq_plot_t *plot, double K, double alpha, double a,
                         double w_min, double w_max, int num_pts) {
    if (!plot || alpha <= 0.0 || alpha >= 2.0 || num_pts <= 0) return 0;

    plot->num_points = 0;

    /* DC point */
    nyq_complex_t L_dc = nyq_fractional_eval(K, alpha, a, 0.0);
    nyq_plot_add_point(plot, L_dc, 0.0, 0);

    /* Positive frequencies */
    for (int i = 0; i < num_pts && plot->num_points < NYQ_MAX_PLOT_PTS; i++) {
        double w = w_min + (w_max - w_min) * i / (num_pts - 1);
        nyq_complex_t L = nyq_fractional_eval(K, alpha, a, w);
        nyq_plot_add_point(plot, L, w, plot->num_points);
    }

    /* Negative frequencies (mirror) */
    for (int i = num_pts - 1; i >= 0 && plot->num_points < NYQ_MAX_PLOT_PTS; i--) {
        double w = -(w_min + (w_max - w_min) * i / (num_pts - 1));
        nyq_complex_t L = nyq_fractional_eval(K, alpha, a, -w);
        nyq_plot_add_point(plot, L, fabs(w), plot->num_points);
    }

    plot->is_computed = true;
    nyq_plot_finalize(plot);
    return plot->num_points;
}

/**
 * Stability analysis for fractional-order system using Nyquist.
 *
 * The number of RHP poles of a fractional-order system L(s) = K/(s^alpha + a)
 * is determined by the roots of s^alpha + a = 0.
 * For a > 0 and 0 < alpha < 2, the system has no RHP poles.
 *
 * @param K        Gain
 * @param alpha    Fractional order
 * @param a        Pole parameter
 * @param result   Output stability result
 * @return 0 on success
 */
int nyq_fractional_stability(double K, double alpha, double a,
                              nyq_stability_result_t *result) {
    if (!result || alpha <= 0.0 || alpha >= 2.0) return -1;
    memset(result, 0, sizeof(nyq_stability_result_t));

    /* For a > 0 and 0 < alpha < 2: no RHP poles (P=0) */
    result->P = (a <= 0.0) ? 1 : 0;

    nyq_system_t dummy;
    nyq_system_init(&dummy);
    nyq_plot_t plot;
    nyq_plot_init(&plot, &dummy);

    nyq_fractional_plot(&plot, K, alpha, a, 1e-3, 1e3, 500);

    int N;
    nyq_count_encirclements_raycast(&plot, &N, NULL, NULL);
    result->N = N;
    result->Z = N + result->P;
    result->is_stable = (result->Z == 0);

    nyq_plot_free(&plot);
    return 0;
}
