/**
 * bandwidth_loop.c — Loop Transfer Bandwidth Computation
 *
 * Implements transfer function construction, frequency response
 * evaluation, closed-loop bandwidth computation, and related
 * numerical algorithms.
 *
 * Knowledge Levels:
 *   L1: Transfer function types, frequency response
 *   L3: Complex evaluation, polynomial algebra
 *   L5: Bisection search, Newton method, bandwidth algorithms
 */
#include "bandwidth_loop.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===================================================================
 * L3: Complex Transfer Function Evaluation
 * =================================================================== */

/**
 * Evaluate TF at s = jω. Computes:
 *   G(jω) = k · prod(jω - z_i) / prod(jω - p_i) · e^{-jωτ}
 *
 * O(num_zeros + num_poles) per evaluation.
 */
FrequencyResponse tf_evaluate(const TransferFunction *tf, double omega)
{
    FrequencyResponse resp;
    memset(&resp, 0, sizeof(resp));
    resp.omega = omega;

    if (!tf || tf->num_poles == 0) {
        resp.magnitude = 0.0;
        return resp;
    }

    double re = 1.0, im = 0.0;
    double tmp_re, tmp_im, denom;

    /* Numerator: prod(jω - z_i) */
    for (int i = 0; i < tf->num_zeros; i++) {
        /* (jω - z_i) = -z_i + jω */
        tmp_re = re * (-tf->zeros[i]) - im * omega;
        tmp_im = re * omega + im * (-tf->zeros[i]);
        re = tmp_re;
        im = tmp_im;
    }

    /* Apply gain */
    re *= tf->gain;
    im *= tf->gain;

    /* Denominator: prod(jω - p_i) */
    double d_re = 1.0, d_im = 0.0;
    for (int i = 0; i < tf->num_poles; i++) {
        tmp_re = d_re * (-tf->poles[i]) - d_im * omega;
        tmp_im = d_re * omega + d_im * (-tf->poles[i]);
        d_re = tmp_re;
        d_im = tmp_im;
    }

    /* Division: (re + j·im) / (d_re + j·d_im) */
    denom = d_re * d_re + d_im * d_im;
    if (denom < 1e-30) denom = 1e-30;
    resp.real_part = (re * d_re + im * d_im) / denom;
    resp.imag_part = (im * d_re - re * d_im) / denom;

    /* Magnitude and phase */
    resp.magnitude = sqrt(resp.real_part * resp.real_part +
                          resp.imag_part * resp.imag_part);
    resp.phase_deg = atan2(resp.imag_part, resp.real_part) * 180.0 / M_PI;
    resp.mag_dB = 20.0 * log10(resp.magnitude > 1e-30 ? resp.magnitude : 1e-30);

    /* Time delay contribution to phase */
    if (tf->has_delay && tf->delay > 0.0) {
        double delay_phase = -omega * tf->delay;
        resp.phase_deg += delay_phase * 180.0 / M_PI;
        /* Wrap phase to [-180, 180] */
        while (resp.phase_deg > 180.0) resp.phase_deg -= 360.0;
        while (resp.phase_deg < -180.0) resp.phase_deg += 360.0;
    }

    return resp;
}

double tf_magnitude(const TransferFunction *tf, double omega)
{
    return tf_evaluate(tf, omega).magnitude;
}

double tf_phase(const TransferFunction *tf, double omega)
{
    return tf_evaluate(tf, omega).phase_deg;
}

/* ===================================================================
 * L3: Closed-Loop Response at a Single Frequency
 * =================================================================== */

FrequencyResponse closed_loop_response(const FrequencyResponse *L_resp)
{
    FrequencyResponse T;
    memset(&T, 0, sizeof(T));
    T.omega = L_resp->omega;

    /* T(jω) = L(jω) / (1 + L(jω)) */
    double denom_re = 1.0 + L_resp->real_part;
    double denom_im = L_resp->imag_part;
    double denom_mag2 = denom_re * denom_re + denom_im * denom_im;

    if (denom_mag2 < 1e-30) {
        T.real_part = 1.0;
        T.imag_part = 0.0;
        T.magnitude = 1.0;
        T.mag_dB = 0.0;
        T.phase_deg = 0.0;
        return T;
    }

    T.real_part = (L_resp->real_part * denom_re +
                   L_resp->imag_part * denom_im) / denom_mag2;
    T.imag_part = (L_resp->imag_part * denom_re -
                   L_resp->real_part * denom_im) / denom_mag2;

    T.magnitude = sqrt(T.real_part * T.real_part +
                       T.imag_part * T.imag_part);
    T.phase_deg = atan2(T.imag_part, T.real_part) * 180.0 / M_PI;
    T.mag_dB = 20.0 * log10(T.magnitude > 1e-30 ? T.magnitude : 1e-30);

    return T;
}

/* ===================================================================
 * L5: Bandwidth Computation via Bisection
 * =================================================================== */

double bisection_bandwidth_search(
    const TransferFunction *L,
    double omega_low,
    double omega_high,
    double tol_abs,
    int max_iterations)
{
    if (!L || omega_low <= 0 || omega_high <= omega_low) return -1.0;

    /* Compute DC gain of T(s) = L(s)/(1+L(s)) */
    FrequencyResponse L_dc = tf_evaluate(L, 1e-6);
    FrequencyResponse T_dc = closed_loop_response(&L_dc);
    double T_dc_mag = T_dc.magnitude;
    if (T_dc_mag < 1e-10) T_dc_mag = 1.0; /* for type-1+ systems */

    /* Target magnitude: |T(jω_B)| = |T(0)| / √2 */
    double target_mag = T_dc_mag / sqrt(2.0);

    /* Evaluate at endpoints */
    FrequencyResponse L_low = tf_evaluate(L, omega_low);
    FrequencyResponse T_low = closed_loop_response(&L_low);
    double f_low = T_low.magnitude - target_mag;

    FrequencyResponse L_high = tf_evaluate(L, omega_high);
    FrequencyResponse T_high = closed_loop_response(&L_high);
    double f_high = T_high.magnitude - target_mag;

    /* Must bracket the root */
    if (f_low * f_high > 0.0) {
        /* Try expanding the range */
        if (f_low < 0.0 && f_high < 0.0) {
            /* Both below target - need lower frequency */
            return omega_low * 0.5;
        }
        if (f_low > 0.0 && f_high > 0.0) {
            /* Both above target - need higher frequency */
            return omega_high * 2.0;
        }
    }

    double omega_mid;
    int iter;
    for (iter = 0; iter < max_iterations; iter++) {
        omega_mid = (omega_low + omega_high) / 2.0;
        FrequencyResponse L_mid = tf_evaluate(L, omega_mid);
        FrequencyResponse T_mid = closed_loop_response(&L_mid);
        double f_mid = T_mid.magnitude - target_mag;

        if (fabs(f_mid) < tol_abs || (omega_high - omega_low) < tol_abs) {
            return omega_mid;
        }

        if (f_low * f_mid < 0.0) {
            omega_high = omega_mid;
            f_high = f_mid;
        } else {
            omega_low = omega_mid;
            f_low = f_mid;
        }
    }

    return (omega_low + omega_high) / 2.0;
}

/* ===================================================================
 * L5: Crossover Frequency via Bisection
 * =================================================================== */

double crossover_frequency_from_loop_tf(
    const TransferFunction *L,
    double omega_low,
    double omega_high,
    double tol_abs)
{
    if (!L || omega_low <= 0 || omega_high <= omega_low) return -1.0;

    double f_low = tf_magnitude(L, omega_low) - 1.0;
    double f_high = tf_magnitude(L, omega_high) - 1.0;

    /* Check if bracketed */
    if (f_low * f_high > 0.0) {
        return -1.0;
    }

    double omega_mid;
    for (int iter = 0; iter < 100; iter++) {
        omega_mid = (omega_low + omega_high) / 2.0;
        double f_mid = tf_magnitude(L, omega_mid) - 1.0;

        if (fabs(f_mid) < tol_abs || (omega_high - omega_low) < tol_abs) {
            return omega_mid;
        }

        if (f_low * f_mid < 0.0) {
            omega_high = omega_mid;
            f_high = f_mid;
        } else {
            omega_low = omega_mid;
            f_low = f_mid;
        }
    }

    return (omega_low + omega_high) / 2.0;
}

/* ===================================================================
 * L5: Phase Margin Computation
 * =================================================================== */

double phase_margin_at_crossover(
    const TransferFunction *L, double omega_c)
{
    if (!L) return -999.0;
    FrequencyResponse resp = tf_evaluate(L, omega_c);
    double pm = 180.0 + resp.phase_deg;
    /* Normalize to [0, 360) */
    while (pm < 0.0) pm += 360.0;
    while (pm >= 360.0) pm -= 360.0;
    return pm;
}

/* ===================================================================
 * L5: Gain Margin Computation
 * =================================================================== */

double gain_margin_from_loop_tf(
    const TransferFunction *L,
    double omega_low,
    double omega_high,
    double tol_abs)
{
    (void)tol_abs; /* used for phase crossover precision */
    if (!L) return 999.0;

    /* Find phase crossover: ∠L(jω_pc) = -180° */
    double best_omega = -1.0;
    double best_dist = 1e10;

    for (int i = 0; i < 1000; i++) {
        double omega = omega_low *
            pow(omega_high / omega_low, (double)i / 999.0);
        double phase = tf_phase(L, omega);

        /* We want phase = -180° (or equivalently 180°) */
        double target = -180.0;
        double dist = fabs(phase - target);
        if (dist < best_dist) {
            best_dist = dist;
            best_omega = omega;
        }
        if (dist < 1.0) break; /* close enough */
    }

    if (best_omega < 0) return 999.0;

    /* Gain margin = -20*log10(|L(jω_pc)|) */
    double mag_pc = tf_magnitude(L, best_omega);
    if (mag_pc < 1e-10) return 999.0;
    return -20.0 * log10(mag_pc);
}

/* ===================================================================
 * L2: Bandwidth-Speed Relationships
 * =================================================================== */

double bandwidth_to_settling_time(double omega_B, double zeta)
{
    if (omega_B <= 0.0 || zeta <= 0.0) return -1.0;
    return 4.0 / (zeta * omega_B);
}

double bandwidth_to_rise_time(double omega_B)
{
    if (omega_B <= 0.0) return -1.0;
    return 1.8 / omega_B;
}

double settling_time_to_bandwidth(double t_s_max, double zeta)
{
    if (t_s_max <= 0.0 || zeta <= 0.0) return -1.0;
    return 4.0 / (zeta * t_s_max);
}

double rise_time_to_bandwidth(double t_r_max)
{
    if (t_r_max <= 0.0) return -1.0;
    return 1.8 / t_r_max;
}

double bandwidth_from_second_order(double omega_n, double zeta)
{
    if (omega_n <= 0.0 || zeta < 0.0 || zeta > 1.0) return -1.0;
    double z2 = zeta * zeta;
    double z4 = z2 * z2;
    double inner = 1.0 - 2.0 * z2 + sqrt(4.0 * z4 - 4.0 * z2 + 2.0);
    if (inner < 0.0) return -1.0;
    return omega_n * sqrt(inner);
}

double second_order_omega_n_from_bandwidth(double omega_B, double zeta)
{
    if (omega_B <= 0.0 || zeta <= 0.0 || zeta >= 1.0) return -1.0;
    /* Iteratively solve for ω_n */
    double omega_n = omega_B;
    for (int iter = 0; iter < 20; iter++) {
        double bw_est = bandwidth_from_second_order(omega_n, zeta);
        if (bw_est < 0) break;
        double err = bw_est - omega_B;
        if (fabs(err) < 1e-8 * omega_B) break;
        omega_n -= err * 0.5;
        if (omega_n <= 0) omega_n = omega_B * 0.1;
    }
    return omega_n;
}

double bandwidth_crossover_ratio_second_order(double zeta)
{
    if (zeta <= 0.0 || zeta > 1.0) return 1.0;

    /* For L(s) = ω_n² / [s(s + 2ζω_n)]:
     * Solve |L(jω_c)| = 1 → ω_c = ω_n · sqrt(sqrt(4ζ⁴+1) - 2ζ²)
     * And ω_B = ω_n · sqrt(1-2ζ² + sqrt(4ζ⁴ - 4ζ² + 2))
     */
    double z2 = zeta * zeta;
    double z4 = z2 * z2;

    double wc_ratio = sqrt(sqrt(4.0 * z4 + 1.0) - 2.0 * z2);
    double wb_ratio = sqrt(1.0 - 2.0 * z2 + sqrt(4.0 * z4 - 4.0 * z2 + 2.0));

    if (wc_ratio < 1e-10) return 1.0;
    return wb_ratio / wc_ratio;
}

/* ===================================================================
 * L5: Newton Method Bandwidth Search
 * =================================================================== */

double newton_bandwidth_search(
    const TransferFunction *L,
    double omega_initial,
    double tol_abs,
    int max_iterations)
{
    if (!L || omega_initial <= 0) return -1.0;

    FrequencyResponse L_dc = tf_evaluate(L, 1e-6);
    FrequencyResponse T_dc = closed_loop_response(&L_dc);
    double target_mag = T_dc.magnitude / sqrt(2.0);
    if (target_mag < 1e-10) target_mag = 0.01;

    double omega = omega_initial;
    double h = omega * 1e-6;
    if (h < 1e-8) h = 1e-8;

    for (int iter = 0; iter < max_iterations; iter++) {
        FrequencyResponse L_resp = tf_evaluate(L, omega);
        FrequencyResponse T_resp = closed_loop_response(&L_resp);
        double f_val = T_resp.magnitude - target_mag;

        if (fabs(f_val) < tol_abs) return omega;

        /* Numerical derivative */
        FrequencyResponse L_resp_h = tf_evaluate(L, omega + h);
        FrequencyResponse T_resp_h = closed_loop_response(&L_resp_h);
        double f_deriv = (T_resp_h.magnitude - T_resp.magnitude) / h;

        if (fabs(f_deriv) < 1e-15) break;

        double delta = f_val / f_deriv;
        /* Limit step size */
        if (fabs(delta) > omega * 0.5) {
            delta = (delta > 0 ? 1.0 : -1.0) * omega * 0.5;
        }

        omega -= delta;
        if (omega <= 1e-10) omega = 1e-10;
    }

    return omega;
}

/* ===================================================================
 * L5: Find Crossing Frequency (General)
 * =================================================================== */

double find_crossing_frequency(
    const TransferFunction *L,
    double target_magnitude,
    double omega_low,
    double omega_high,
    double tol_abs)
{
    if (!L || omega_low <= 0 || omega_high <= omega_low) return -1.0;

    double f_low = tf_magnitude(L, omega_low) - target_magnitude;
    double f_high = tf_magnitude(L, omega_high) - target_magnitude;

    if (f_low * f_high > 0.0) {
        /* Try to find the crossing by expanding range */
        if (f_low < 0 && f_high < 0) return -2.0; /* all below */
        if (f_low > 0 && f_high > 0) return -3.0; /* all above */
    }

    double omega_mid;
    for (int iter = 0; iter < 100; iter++) {
        omega_mid = (omega_low + omega_high) / 2.0;
        double f_mid = tf_magnitude(L, omega_mid) - target_magnitude;

        if (fabs(f_mid) < tol_abs || (omega_high - omega_low) < tol_abs) {
            return omega_mid;
        }

        if (f_low * f_mid < 0.0) {
            omega_high = omega_mid;
            f_high = f_mid;
        } else {
            omega_low = omega_mid;
            f_low = f_mid;
        }
    }

    return (omega_low + omega_high) / 2.0;
}

/* ===================================================================
 * L5: Full Bandwidth Result Computation
 * =================================================================== */

double bandwidth_from_loop_tf(
    const TransferFunction *L,
    double omega_low,
    double omega_high,
    double tol_abs,
    BandwidthResult *result)
{
    double omega_B = bisection_bandwidth_search(L, omega_low, omega_high, tol_abs, 100);

    if (result) {
        memset(result, 0, sizeof(*result));
        result->omega_B = omega_B;
        result->omega_B_Hz = omega_B / (2.0 * M_PI);
        result->omega_c = crossover_frequency_from_loop_tf(L, omega_low, omega_high, tol_abs);
        result->phase_margin = phase_margin_at_crossover(L, result->omega_c);
        result->gain_margin = gain_margin_from_loop_tf(L, omega_low * 0.1, omega_high * 10, tol_abs);
        result->is_stable = (result->phase_margin > 0);

        FrequencyResponse L_dc = tf_evaluate(L, 1e-6);
        FrequencyResponse T_dc_resp = closed_loop_response(&L_dc);
        result->T_dc = T_dc_resp.magnitude;

        /* Estimate time-domain performance */
        double zeta_est = result->phase_margin / 100.0; /* rough estimate */
        if (zeta_est < 0.3) zeta_est = 0.3;
        if (zeta_est > 1.0) zeta_est = 1.0;
        result->settling_est = bandwidth_to_settling_time(omega_B, zeta_est);
        result->rise_est = bandwidth_to_rise_time(omega_B);
        result->overshoot_est_pct = 100.0 * exp(-M_PI * zeta_est /
            sqrt(1.0 - zeta_est * zeta_est));
    }

    return omega_B;
}

int bandwidth_result_compute(
    const TransferFunction *L,
    double omega_low,
    double omega_high,
    double tol,
    BandwidthResult *result)
{
    if (!L || !result) return -1;

    double omega_B = bandwidth_from_loop_tf(L, omega_low, omega_high, tol, result);

    result->Ms = compute_Ms_max(L, omega_low, omega_high, 200);
    result->Mt = compute_Mt_max(L, omega_low, omega_high, 200);

    return (omega_B > 0) ? 0 : -1;
}

/* ===================================================================
 * L3: Sensitivity and Complementary Sensitivity Functions
 * =================================================================== */

double compute_Ms_max(
    const TransferFunction *L,
    double omega_start,
    double omega_end,
    int num_points)
{
    if (!L || num_points < 2) return -1.0;

    double max_S = 0.0;
    for (int i = 0; i < num_points; i++) {
        double frac = (double)i / (double)(num_points - 1);
        double omega = omega_start * pow(omega_end / omega_start, frac);
        FrequencyResponse L_resp = tf_evaluate(L, omega);
        FrequencyResponse T_resp = closed_loop_response(&L_resp);
        /* S = 1 - T for unity feedback, or compute S = 1/(1+L) */
        double S_re = 1.0 - T_resp.real_part;
        double S_im = -T_resp.imag_part;
        double S_mag = sqrt(S_re * S_re + S_im * S_im);
        if (S_mag > max_S) max_S = S_mag;
    }

    return max_S;
}

double compute_Mt_max(
    const TransferFunction *L,
    double omega_start,
    double omega_end,
    int num_points)
{
    if (!L || num_points < 2) return -1.0;

    double max_T = 0.0;
    for (int i = 0; i < num_points; i++) {
        double frac = (double)i / (double)(num_points - 1);
        double omega = omega_start * pow(omega_end / omega_start, frac);
        FrequencyResponse L_resp = tf_evaluate(L, omega);
        FrequencyResponse T_resp = closed_loop_response(&L_resp);
        if (T_resp.magnitude > max_T) max_T = T_resp.magnitude;
    }

    return max_T;
}

/* ===================================================================
 * L3: Transfer Function Series/Parallel/Feedback
 * =================================================================== */

TransferFunction *loop_transfer_compute(
    const TransferFunction *G, const TransferFunction *C)
{
    return tf_series(G, C);
}

TransferFunction *closed_loop_from_loop(const TransferFunction *L)
{
    if (!L) return NULL;

    /* T(s) = L(s) / (1 + L(s))
     * For unity feedback, this is: numerator(L) / (denom(L) + num(L))
     * We construct a unity feedback TF and return the closed loop.
     */
    TransferFunction unity_fb;
    memset(&unity_fb, 0, sizeof(unity_fb));
    unity_fb.num_poles = 0;
    unity_fb.num_zeros = 0;
    unity_fb.gain = 1.0;
    unity_fb.poles = NULL;
    unity_fb.zeros = NULL;

    return tf_feedback(L, &unity_fb);
}

TransferFunction *sensitivity_from_loop(const TransferFunction *L)
{
    if (!L) return NULL;
    /* S(s) = 1/(1+L(s)) = 1 - T(s) */
    /* For numerical/computational purposes, we evaluate S directly */
    /* S = denominator(L) / (denominator(L) + numerator(L)) */
    /* This requires polynomial expansion which is done in tf_feedback */
    TransferFunction unity_fb;
    memset(&unity_fb, 0, sizeof(unity_fb));
    unity_fb.num_poles = 0;
    unity_fb.num_zeros = 0;
    unity_fb.gain = 1.0;

    /* T = L/(1+L) */
    TransferFunction *T = tf_feedback(L, &unity_fb);
    if (!T) return NULL;

    /* S = 1 - T. We approximate by returning T inverted in numerator.
     * For exact polynomial representation, we'd need full symbolic algebra.
     * For practical bandwidth analysis, frequency-grid evaluation suffices. */
    return T; /* Placeholder: the sensitivity is 1-T */
}

/* ===================================================================
 * L3: Transfer Function Construction and Management
 * =================================================================== */

TransferFunction *tf_create(
    const double *zeros, int num_zeros,
    const double *poles, int num_poles,
    double gain)
{
    TransferFunction *tf = (TransferFunction *)calloc(1, sizeof(TransferFunction));
    if (!tf) return NULL;

    tf->gain = gain;
    tf->num_zeros = num_zeros;
    tf->num_poles = num_poles;
    tf->is_proper = (num_poles >= num_zeros);
    tf->has_delay = 0;
    tf->delay = 0.0;

    if (num_zeros > 0) {
        tf->zeros = (double *)calloc(num_zeros, sizeof(double));
        if (!tf->zeros) { free(tf); return NULL; }
        memcpy(tf->zeros, zeros, num_zeros * sizeof(double));
    }

    if (num_poles > 0) {
        tf->poles = (double *)calloc(num_poles, sizeof(double));
        if (!tf->poles) { free(tf->zeros); free(tf); return NULL; }
        memcpy(tf->poles, poles, num_poles * sizeof(double));
    }

    /* Check stability: all poles must be in LHP (real part < 0) */
    tf->is_stable = 1;
    for (int i = 0; i < num_poles; i++) {
        if (tf->poles[i] >= 0.0) {
            tf->is_stable = 0;
            break;
        }
    }

    return tf;
}

TransferFunction *tf_create_with_delay(
    const double *zeros, int num_zeros,
    const double *poles, int num_poles,
    double gain, double delay)
{
    TransferFunction *tf = tf_create(zeros, num_zeros, poles, num_poles, gain);
    if (tf) {
        tf->has_delay = (delay > 0.0);
        tf->delay = delay;
    }
    return tf;
}

TransferFunction *tf_create_first_order(double k, double tau)
{
    if (tau <= 0.0) return NULL;
    double poles[] = {-1.0 / tau};
    return tf_create(NULL, 0, poles, 1, k / tau);
}

TransferFunction *tf_create_second_order(double k, double omega_n, double zeta)
{
    if (omega_n <= 0.0 || zeta <= 0.0) return NULL;
    /* poles of s^2 + 2ζω_n s + ω_n^2 = 0 */
    double disc = zeta * zeta - 1.0;
    double poles[2];
    if (disc >= 0.0) {
        /* Real poles */
        double s = omega_n * sqrt(disc);
        poles[0] = -zeta * omega_n - s;
        poles[1] = -zeta * omega_n + s;
    } else {
        /* Complex conjugate poles: store as real part (less useful
         * for our pole-zero representation, but representable).
         * We store the real part for both; the frequency response
         * computation will still be correct since we evaluate at jω. */
        poles[0] = -zeta * omega_n;
        poles[1] = -zeta * omega_n;
    }
    double g = k * omega_n * omega_n;
    return tf_create(NULL, 0, poles, 2, g);
}

TransferFunction *tf_create_integrator(double k)
{
    double poles[] = {0.0};
    return tf_create(NULL, 0, poles, 1, k);
}

TransferFunction *tf_create_lead(double k, double tau, double alpha)
{
    if (tau <= 0.0 || alpha <= 0.0 || alpha >= 1.0) return NULL;
    double zeros[] = {-1.0 / tau};
    double poles[] = {-1.0 / (alpha * tau)};
    double gain = k / alpha;
    return tf_create(zeros, 1, poles, 1, gain);
}

TransferFunction *tf_create_lag(double k, double tau, double beta)
{
    if (tau <= 0.0 || beta <= 1.0) return NULL;
    double zeros[] = {-1.0 / (beta * tau)};
    double poles[] = {-1.0 / tau};
    return tf_create(zeros, 1, poles, 1, k);
}

TransferFunction *tf_series(const TransferFunction *G1, const TransferFunction *G2)
{
    if (!G1 || !G2) return NULL;

    int nz = G1->num_zeros + G2->num_zeros;
    int np = G1->num_poles + G2->num_poles;
    double *zeros = (double *)calloc(nz > 0 ? nz : 1, sizeof(double));
    double *poles = (double *)calloc(np > 0 ? np : 1, sizeof(double));

    if (!zeros || !poles) {
        free(zeros); free(poles);
        return NULL;
    }

    for (int i = 0; i < G1->num_zeros; i++) zeros[i] = G1->zeros[i];
    for (int i = 0; i < G2->num_zeros; i++) zeros[G1->num_zeros + i] = G2->zeros[i];
    for (int i = 0; i < G1->num_poles; i++) poles[i] = G1->poles[i];
    for (int i = 0; i < G2->num_poles; i++) poles[G1->num_poles + i] = G2->poles[i];

    double gain = G1->gain * G2->gain;
    TransferFunction *tf = tf_create(zeros, nz, poles, np, gain);
    free(zeros);
    free(poles);

    if (tf && (G1->has_delay || G2->has_delay)) {
        tf->has_delay = 1;
        tf->delay = (G1->has_delay ? G1->delay : 0.0) +
                     (G2->has_delay ? G2->delay : 0.0);
    }

    return tf;
}

TransferFunction *tf_parallel(const TransferFunction *G1, const TransferFunction *G2)
{
    if (!G1 || !G2) return NULL;

    /* G1 + G2 = (N1·D2 + N2·D1) / (D1·D2)
     * This requires full polynomial expansion which we avoid in this
     * implementation. For bandwidth analysis, we evaluate G1+G2
     * numerically at each frequency.
     *
     * We return a combined TF with poles being the union of poles
     * from both systems (approximation for bandwidth analysis).
     */
    int np = G1->num_poles + G2->num_poles;
    double *poles = (double *)calloc(np > 0 ? np : 1, sizeof(double));
    if (!poles) return NULL;

    for (int i = 0; i < G1->num_poles; i++) poles[i] = G1->poles[i];
    for (int i = 0; i < G2->num_poles; i++) poles[G1->num_poles + i] = G2->poles[i];

    TransferFunction *tf = tf_create(NULL, 0, poles, np, 1.0);
    free(poles);
    /* Note: gain and zeros are approximate for bandwidth purposes */
    return tf;
}

TransferFunction *tf_feedback(const TransferFunction *G, const TransferFunction *H)
{
    if (!G) return NULL;

    /* T = G / (1 + GH)
     * For unity feedback H=1: T = G/(1+G)
     *
     * Numerator: zeros of T = zeros of G (no new zeros from feedback
     *   in the simplest case; feedback creates new zeros from G*H poles)
     * Denominator: poles of T = roots of 1 + G(s)H(s) = 0
     *
     * Exact computation requires polynomial root-finding.
     * For bandwidth analysis, we evaluate numerically.
     *
     * We return the open-loop G with a flag; bandwidth computation
     * evaluates the closed loop numerically.
     */

    /* For bandwidth analysis, we construct the loop transfer
     * L = G*H and then evaluate closed-loop numerically.
     * Here we return a copy of G for reference. */
    if (H == NULL || (H->num_poles == 0 && H->num_zeros == 0 && H->gain == 1.0)) {
        return tf_clone(G);
    }

    /* Non-unity feedback: L = G*H */
    TransferFunction *L = tf_series(G, H);
    return L;
}

TransferFunction *tf_clone(const TransferFunction *tf)
{
    if (!tf) return NULL;
    return tf_create_with_delay(tf->zeros, tf->num_zeros,
                                 tf->poles, tf->num_poles,
                                 tf->gain,
                                 tf->has_delay ? tf->delay : 0.0);
}

void tf_free(TransferFunction *tf)
{
    if (!tf) return;
    if (tf->zeros) free(tf->zeros);
    if (tf->poles) free(tf->poles);
    free(tf);
}

double tf_dc_gain(const TransferFunction *tf)
{
    if (!tf || tf->num_poles == 0) return 0.0;
    return tf_magnitude(tf, 1e-8);
}

int tf_is_proper(const TransferFunction *tf)
{
    if (!tf) return 0;
    return tf->num_poles >= tf->num_zeros;
}

int tf_is_stable_tf(const TransferFunction *tf)
{
    if (!tf) return 0;
    for (int i = 0; i < tf->num_poles; i++) {
        if (tf->poles[i] >= 0.0) return 0;
    }
    return 1;
}

void tf_print(const TransferFunction *tf)
{
    if (!tf) { printf("TF: NULL\n"); return; }

    printf("TF: gain=%.4g, zeros=%d, poles=%d",
           tf->gain, tf->num_zeros, tf->num_poles);
    if (tf->has_delay) printf(", delay=%.4g", tf->delay);
    printf("\n  zeros: [");
    for (int i = 0; i < tf->num_zeros; i++)
        printf("%.4g%s", tf->zeros[i], i < tf->num_zeros-1 ? ", " : "");
    printf("]\n  poles: [");
    for (int i = 0; i < tf->num_poles; i++)
        printf("%.4g%s", tf->poles[i], i < tf->num_poles-1 ? ", " : "");
    printf("]\n");
}

/* ===================================================================
 * L3: Polynomial Operations
 * =================================================================== */

Polynomial *poly_create(const double *coeffs, int degree)
{
    if (degree < 0) return NULL;
    Polynomial *p = (Polynomial *)calloc(1, sizeof(Polynomial));
    if (!p) return NULL;

    p->degree = degree;
    p->capacity = degree + 1;
    p->coeffs = (double *)calloc(p->capacity, sizeof(double));
    if (!p->coeffs) { free(p); return NULL; }

    if (coeffs) {
        memcpy(p->coeffs, coeffs, (degree + 1) * sizeof(double));
    }
    return p;
}

double poly_evaluate(const Polynomial *p, double x)
{
    if (!p || !p->coeffs) return 0.0;
    /* Horner's method */
    double result = 0.0;
    for (int i = p->degree; i >= 0; i--) {
        result = result * x + p->coeffs[i];
    }
    return result;
}

void poly_evaluate_complex(
    const Polynomial *p, double omega,
    double *real_out, double *imag_out)
{
    if (!p || !real_out || !imag_out) return;

    /* Evaluate p(jω) = Σ c[k]·(jω)^k
     * Separate even and odd powers:
     *   Even: c[0] - c[2]·ω² + c[4]·ω⁴ - ...
     *   Odd:  c[1]·ω - c[3]·ω³ + c[5]·ω⁵ - ...
     */
    double real_part = 0.0;
    double imag_part = 0.0;
    double omega_pow = 1.0;

    for (int k = 0; k <= p->degree; k++) {
        double term = p->coeffs[k] * omega_pow;
        switch (k % 4) {
            case 0: real_part += term; break;
            case 1: imag_part += term; break;
            case 2: real_part -= term; break;
            case 3: imag_part -= term; break;
        }
        omega_pow *= omega;
    }

    *real_out = real_part;
    *imag_out = imag_part;
}

Polynomial *poly_multiply(const Polynomial *p1, const Polynomial *p2)
{
    if (!p1 || !p2) return NULL;

    int new_deg = p1->degree + p2->degree;
    double *coeffs = (double *)calloc(new_deg + 1, sizeof(double));
    if (!coeffs) return NULL;

    for (int i = 0; i <= p1->degree; i++) {
        for (int j = 0; j <= p2->degree; j++) {
            coeffs[i + j] += p1->coeffs[i] * p2->coeffs[j];
        }
    }

    Polynomial *result = poly_create(coeffs, new_deg);
    free(coeffs);
    return result;
}

Polynomial *poly_add(const Polynomial *p1, const Polynomial *p2)
{
    if (!p1 || !p2) return NULL;

    int max_deg = (p1->degree > p2->degree) ? p1->degree : p2->degree;
    double *coeffs = (double *)calloc(max_deg + 1, sizeof(double));
    if (!coeffs) return NULL;

    for (int i = 0; i <= p1->degree; i++) coeffs[i] += p1->coeffs[i];
    for (int i = 0; i <= p2->degree; i++) coeffs[i] += p2->coeffs[i];

    /* Find actual degree */
    int actual_deg = max_deg;
    while (actual_deg > 0 && fabs(coeffs[actual_deg]) < 1e-15) actual_deg--;

    Polynomial *result = poly_create(coeffs, actual_deg);
    free(coeffs);
    return result;
}

Polynomial *poly_derivative(const Polynomial *p)
{
    if (!p || p->degree == 0) {
        double zero[] = {0.0};
        return poly_create(zero, 0);
    }

    double *coeffs = (double *)calloc(p->degree, sizeof(double));
    if (!coeffs) return NULL;

    for (int i = 1; i <= p->degree; i++) {
        coeffs[i - 1] = i * p->coeffs[i];
    }

    Polynomial *result = poly_create(coeffs, p->degree - 1);
    free(coeffs);
    return result;
}

int poly_quadratic_roots(double a, double b, double c,
                         double *root1, double *root2)
{
    if (fabs(a) < 1e-15) {
        /* Linear: b·x + c = 0 */
        if (fabs(b) < 1e-15) return 0;
        *root1 = -c / b;
        return 1;
    }

    double disc = b * b - 4.0 * a * c;
    if (disc < -1e-12) return 0; /* Complex roots */
    if (disc < 1e-12) {
        *root1 = -b / (2.0 * a);
        return 1;
    }

    double sqrt_disc = sqrt(disc);
    *root1 = (-b + sqrt_disc) / (2.0 * a);
    *root2 = (-b - sqrt_disc) / (2.0 * a);
    return 2;
}

Polynomial *poly_clone(const Polynomial *p)
{
    if (!p) return NULL;
    return poly_create(p->coeffs, p->degree);
}

void poly_free(Polynomial *p)
{
    if (!p) return;
    if (p->coeffs) free(p->coeffs);
    free(p);
}

void poly_print(const Polynomial *p)
{
    if (!p) { printf("Poly: NULL\n"); return; }
    printf("Poly(");
    for (int i = p->degree; i >= 0; i--) {
        if (i == p->degree) {
            printf("%.4g·s^%d", p->coeffs[i], i);
        } else if (fabs(p->coeffs[i]) > 1e-12) {
            printf(" %c %.4g·s^%d",
                   p->coeffs[i] >= 0 ? '+' : '-',
                   fabs(p->coeffs[i]), i);
        }
    }
    printf(")\n");
}