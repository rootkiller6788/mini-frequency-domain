/**
 * bode_core.c — Core Bode Plot Implementation
 *
 * Implements complex arithmetic, transfer function evaluation,
 * frequency sweep generation, and Bode trace computation.
 *
 * Every function implements an independent knowledge point from
 * classical frequency-domain control theory.
 */

#include "bode_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>

/* ==========================================================================
 * Complex Arithmetic Operations (L3: Mathematical Structures)
 * ========================================================================== */

ComplexNum complex_add(ComplexNum a, ComplexNum b) {
    ComplexNum result;
    result.re = a.re + b.re;
    result.im = a.im + b.im;
    return result;
}

ComplexNum complex_sub(ComplexNum a, ComplexNum b) {
    ComplexNum result;
    result.re = a.re - b.re;
    result.im = a.im - b.im;
    return result;
}

ComplexNum complex_mul(ComplexNum a, ComplexNum b) {
    /* (a + jb)(c + jd) = (ac - bd) + j(ad + bc) */
    ComplexNum result;
    result.re = a.re * b.re - a.im * b.im;
    result.im = a.re * b.im + a.im * b.re;
    return result;
}

ComplexNum complex_div(ComplexNum a, ComplexNum b) {
    /* (a + jb)/(c + jd) = (ac+bd)/(c²+d²) + j(bc-ad)/(c²+d²) */
    ComplexNum result;
    double den = b.re * b.re + b.im * b.im;
    if (den < 1e-30) {
        /* Division by near-zero: return infinity-like values */
        result.re = (a.re * b.re + a.im * b.im >= 0) ? HUGE_VAL : -HUGE_VAL;
        result.im = (a.im * b.re - a.re * b.im >= 0) ? HUGE_VAL : -HUGE_VAL;
        return result;
    }
    result.re = (a.re * b.re + a.im * b.im) / den;
    result.im = (a.im * b.re - a.re * b.im) / den;
    return result;
}

double complex_mag(ComplexNum z) {
    /* Avoid overflow for large values using hypot */
    return hypot(z.re, z.im);
}

double complex_arg(ComplexNum z) {
    return atan2(z.im, z.re);
}

ComplexNum complex_conj(ComplexNum z) {
    ComplexNum result;
    result.re = z.re;
    result.im = -z.im;
    return result;
}

ComplexNum complex_from_polar(double magnitude, double phase_rad) {
    ComplexNum result;
    result.re = magnitude * cos(phase_rad);
    result.im = magnitude * sin(phase_rad);
    return result;
}

ComplexNum complex_jomega(double omega) {
    ComplexNum result;
    result.re = 0.0;
    result.im = omega;
    return result;
}

/* ==========================================================================
 * Frequency Coordinate Transforms (L3: Mathematical Structures)
 * ========================================================================== */

double mag_linear_to_db(double mag_linear) {
    if (mag_linear <= 0.0) {
        return -HUGE_VAL;  /* log10(0) → -∞ */
    }
    return 20.0 * log10(mag_linear);
}

double mag_db_to_linear(double mag_db) {
    return pow(10.0, mag_db / 20.0);
}

double rad_to_deg(double rad) {
    return rad * 180.0 / M_PI;
}

double deg_to_rad(double deg) {
    return deg * M_PI / 180.0;
}

double rad_s_to_hz(double rad_s) {
    return rad_s / (2.0 * M_PI);
}

double hz_to_rad_s(double hz) {
    return hz * 2.0 * M_PI;
}

double safe_log10(double x) {
    if (x <= 0.0) return -HUGE_VAL;
    return log10(x);
}

double decades_between(double w_low, double w_high) {
    if (w_low <= 0.0 || w_high <= 0.0) return 0.0;
    if (w_high <= w_low) return 0.0;
    return log10(w_high / w_low);
}

/* ==========================================================================
 * Transfer Function Construction (L1: Core Definitions)
 * ========================================================================== */

TransferFuncCoeff* tf_alloc(size_t num_order, size_t den_order) {
    TransferFuncCoeff *tf = (TransferFuncCoeff*)calloc(1, sizeof(TransferFuncCoeff));
    if (!tf) return NULL;

    /* Coefficients stored in ascending power: coeff[k] is coefficient of s^k
     * So array length = order + 1 */
    tf->num = (double*)calloc(num_order + 1, sizeof(double));
    if (!tf->num) { free(tf); return NULL; }

    tf->den = (double*)calloc(den_order + 1, sizeof(double));
    if (!tf->den) { free(tf->num); free(tf); return NULL; }

    tf->num_order = num_order;
    tf->den_order = den_order;
    tf->gain = 1.0;
    return tf;
}

void tf_free(TransferFuncCoeff *tf) {
    if (!tf) return;
    free(tf->num);
    free(tf->den);
    free(tf);
}

int tf_set_coeff(TransferFuncCoeff *tf,
                 const double *num_coeff, size_t num_order,
                 const double *den_coeff, size_t den_order,
                 double gain) {
    if (!tf || !num_coeff || !den_coeff) return -1;
    if (num_order > tf->num_order || den_order > tf->den_order) return -2;

    memcpy(tf->num, num_coeff, (num_order + 1) * sizeof(double));
    memcpy(tf->den, den_coeff, (den_order + 1) * sizeof(double));
    tf->num_order = num_order;
    tf->den_order = den_order;
    tf->gain = gain;
    return 0;
}

TransferFuncCoeff* tf_create(const double *num_coeff, size_t num_order,
                             const double *den_coeff, size_t den_order,
                             double gain) {
    TransferFuncCoeff *tf = tf_alloc(num_order, den_order);
    if (!tf) return NULL;

    int rc = tf_set_coeff(tf, num_coeff, num_order, den_coeff, den_order, gain);
    if (rc != 0) {
        tf_free(tf);
        return NULL;
    }
    return tf;
}

int tf_system_type(const TransferFuncCoeff *tf) {
    if (!tf || !tf->den) return 0;
    /* Count consecutive zero coefficients at the low end of denominator
     * den[0] = a_0, den[1] = a_1, each zero means a factor of s */
    int type = 0;
    for (size_t i = 0; i <= tf->den_order; i++) {
        if (fabs(tf->den[i]) < 1e-12) {
            type++;
        } else {
            break;
        }
    }
    return type;
}

int tf_relative_degree(const TransferFuncCoeff *tf) {
    if (!tf) return 0;
    int rd = (int)tf->den_order - (int)tf->num_order;
    return (rd >= 0) ? rd : 0;
}

double tf_dc_gain(const TransferFuncCoeff *tf) {
    if (!tf) return 0.0;
    /* DC gain = G(0) = N(0)/D(0) = num[0]*gain / den[0] */
    if (fabs(tf->den[0]) < 1e-15) {
        /* Integrator present → infinite DC gain */
        return HUGE_VAL;
    }
    return tf->gain * tf->num[0] / tf->den[0];
}

/* ==========================================================================
 * Polynomial and Transfer Function Evaluation (L5: Computational Methods)
 * ========================================================================== */

ComplexNum poly_evaluate_complex(const double *coeff, size_t order, ComplexNum s) {
    /* Horner's method for polynomial evaluation at complex s.
     * coeff[0] = constant term, coeff[order] = leading coefficient.
     * P(s) = coeff[order] * s^order + ... + coeff[1] * s + coeff[0]
     *
     * Algorithm: result = coeff[order]
     *   for k = order-1 down to 0: result = result * s + coeff[k]
     *
     * Complexity: O(order) complex multiplies and adds.
     * Numerical stability: excellent for well-conditioned polynomials.
     *
     * Reference: Higham, N.J. (2002), "Accuracy and Stability of Numerical
     *   Algorithms", 2nd ed., SIAM, §5.
     */
    ComplexNum result;
    if (order == 0) {
        result.re = coeff[0];
        result.im = 0.0;
        return result;
    }

    result.re = coeff[order];
    result.im = 0.0;

    for (size_t k = order; k > 0; k--) {
        /* result = result * s + coeff[k-1] */
        ComplexNum temp = complex_mul(result, s);
        result.re = temp.re + coeff[k - 1];
        result.im = temp.im;
    }
    return result;
}

ComplexNum tf_evaluate_complex(const TransferFuncCoeff *tf, ComplexNum s, int *is_valid) {
    if (is_valid) *is_valid = 1;

    if (!tf || !tf->num || !tf->den) {
        if (is_valid) *is_valid = 0;
        ComplexNum zero = {0.0, 0.0};
        return zero;
    }

    ComplexNum numerator = poly_evaluate_complex(tf->num, tf->num_order, s);
    ComplexNum denominator = poly_evaluate_complex(tf->den, tf->den_order, s);

    /* Apply gain to numerator */
    numerator.re *= tf->gain;
    numerator.im *= tf->gain;

    double den_mag_sq = denominator.re * denominator.re + denominator.im * denominator.im;

    if (den_mag_sq < 1e-30) {
        if (is_valid) *is_valid = 0;
        ComplexNum inf = {HUGE_VAL, HUGE_VAL};
        return inf;
    }

    /* G(s) = N(s)/D(s) = N(s) * conj(D(s)) / |D(s)|² */
    ComplexNum result;
    result.re = (numerator.re * denominator.re + numerator.im * denominator.im) / den_mag_sq;
    result.im = (numerator.im * denominator.re - numerator.re * denominator.im) / den_mag_sq;
    return result;
}

ComplexNum tf_evaluate_freq(const TransferFuncCoeff *tf, double omega, int *is_valid) {
    ComplexNum s = complex_jomega(omega);
    return tf_evaluate_complex(tf, s, is_valid);
}

BodePoint bode_point_from_tf(const TransferFuncCoeff *tf, double omega) {
    BodePoint point;
    memset(&point, 0, sizeof(BodePoint));

    int is_valid = 1;
    ComplexNum G = tf_evaluate_freq(tf, omega, &is_valid);

    point.freq_rad_s = omega;
    point.freq_hz = rad_s_to_hz(omega);
    point.real_part = G.re;
    point.imag_part = G.im;

    if (is_valid) {
        point.mag_linear = complex_mag(G);
        point.mag_db = mag_linear_to_db(point.mag_linear);
        point.phase_rad = complex_arg(G);
        point.phase_deg = rad_to_deg(point.phase_rad);
    } else {
        point.mag_linear = HUGE_VAL;
        point.mag_db = HUGE_VAL;
        point.phase_rad = 0.0;
        point.phase_deg = 0.0;
    }

    return point;
}

/* ==========================================================================
 * Frequency Sweep Generation (L5: Computational Methods)
 * ========================================================================== */

double* freq_sweep_logspace(double w_min, double w_max, size_t n_points) {
    if (w_min <= 0.0 || w_max <= w_min || n_points < 2) return NULL;

    double *freq = (double*)malloc(n_points * sizeof(double));
    if (!freq) return NULL;

    double log_w_min = log10(w_min);
    double log_w_max = log10(w_max);
    double delta = (log_w_max - log_w_min) / (double)(n_points - 1);

    for (size_t i = 0; i < n_points; i++) {
        freq[i] = pow(10.0, log_w_min + delta * (double)i);
    }

    return freq;
}

double* freq_sweep_linspace(double w_min, double w_max, size_t n_points) {
    if (w_max <= w_min || n_points < 2) return NULL;

    double *freq = (double*)malloc(n_points * sizeof(double));
    if (!freq) return NULL;

    double delta = (w_max - w_min) / (double)(n_points - 1);

    for (size_t i = 0; i < n_points; i++) {
        freq[i] = w_min + delta * (double)i;
    }

    return freq;
}

double* freq_sweep_octave(double w_min, double w_max, size_t points_per_octave,
                          size_t *n_points_out) {
    if (w_min <= 0.0 || w_max <= w_min || points_per_octave == 0) return NULL;

    /* Number of octaves: log2(w_max / w_min) */
    double n_octaves = log2(w_max / w_min);
    size_t n_points = (size_t)ceil(n_octaves * (double)points_per_octave) + 1;

    double *freq = (double*)malloc(n_points * sizeof(double));
    if (!freq) return NULL;

    double factor = pow(2.0, 1.0 / (double)points_per_octave);

    for (size_t i = 0; i < n_points; i++) {
        freq[i] = w_min * pow(factor, (double)i);
        if (freq[i] > w_max) {
            freq[i] = w_max;
            n_points = i + 1;
            break;
        }
    }

    if (n_points_out) *n_points_out = n_points;
    return freq;
}

double* freq_sweep_decade(double w_min, double w_max, size_t points_per_decade,
                          size_t *n_points_out) {
    if (w_min <= 0.0 || w_max <= w_min || points_per_decade == 0) return NULL;

    double n_decades = log10(w_max / w_min);
    size_t n_points = (size_t)ceil(n_decades * (double)points_per_decade) + 1;

    double *freq = (double*)malloc(n_points * sizeof(double));
    if (!freq) return NULL;

    double factor = pow(10.0, 1.0 / (double)points_per_decade);

    for (size_t i = 0; i < n_points; i++) {
        freq[i] = w_min * pow(factor, (double)i);
        if (freq[i] > w_max) {
            freq[i] = w_max;
            n_points = i + 1;
            break;
        }
    }

    if (n_points_out) *n_points_out = n_points;
    return freq;
}

double* freq_sweep_generate(const FrequencyRange *range, size_t *n_points_out) {
    if (!range) return NULL;

    switch (range->grid_type) {
        case BODE_GRID_LINEAR:
            return freq_sweep_linspace(range->w_min, range->w_max, range->n_points);
        case BODE_GRID_OCTAVE: {
            size_t n;
            double *f = freq_sweep_octave(range->w_min, range->w_max, range->n_points, &n);
            if (n_points_out) *n_points_out = n;
            return f;
        }
        case BODE_GRID_DECADE: {
            size_t n;
            double *f = freq_sweep_decade(range->w_min, range->w_max, range->n_points, &n);
            if (n_points_out) *n_points_out = n;
            return f;
        }
        case BODE_GRID_ADAPTIVE:
            /* Adaptive: fall back to logspace with more points */
            /* In a full implementation, this would use corner-aware refinement */
            return freq_sweep_logspace(range->w_min, range->w_max,
                                       range->n_points > 0 ? range->n_points : 200);
        case BODE_GRID_LOGARITHMIC:
        default:
            return freq_sweep_logspace(range->w_min, range->w_max, range->n_points);
    }
}

/* ==========================================================================
 * Bode Trace Construction (L5: Computational Methods)
 * ========================================================================== */

BodeTrace* bode_trace_alloc(size_t n_points) {
    BodeTrace *trace = (BodeTrace*)calloc(1, sizeof(BodeTrace));
    if (!trace) return NULL;

    trace->capacity = n_points;
    trace->n_points = 0;
    trace->points = (BodePoint*)calloc(n_points, sizeof(BodePoint));
    if (!trace->points) {
        free(trace);
        return NULL;
    }
    trace->is_valid = 1;
    return trace;
}

void bode_trace_free(BodeTrace *trace) {
    if (!trace) return;
    free(trace->points);
    free(trace);
}

int bode_trace_compute(const TransferFuncCoeff *tf, const double *freq_sweep,
                       size_t n_points, BodeTrace *trace) {
    if (!tf || !freq_sweep || !trace) return -1;
    if (n_points > trace->capacity) return -2;

    for (size_t i = 0; i < n_points; i++) {
        trace->points[i] = bode_point_from_tf(tf, freq_sweep[i]);
    }
    trace->n_points = n_points;
    trace->is_valid = 1;
    return 0;
}

BodePlot* bode_plot_from_tf(const TransferFuncCoeff *tf) {
    if (!tf) return NULL;

    /* Determine frequency range: 2 decades beyond corner frequencies */
    FrequencyRange range = bode_suggest_range(tf, 50);

    double *freq = freq_sweep_generate(&range, &range.n_points);
    if (!freq) return NULL;

    BodePlot *plot = (BodePlot*)calloc(1, sizeof(BodePlot));
    if (!plot) { free(freq); return NULL; }

    plot->tf = (TransferFuncCoeff*)tf;

    /* Allocate and compute magnitude trace */
    plot->magnitude = bode_trace_alloc(range.n_points);
    if (!plot->magnitude) { free(freq); free(plot); return NULL; }

    int rc = bode_trace_compute(tf, freq, range.n_points, plot->magnitude);
    if (rc != 0) { free(freq); bode_plot_free(plot); return NULL; }

    /* Phase trace shares the same data (BodePoints contain both mag and phase) */
    plot->phase = bode_trace_alloc(range.n_points);
    if (!plot->phase) { free(freq); bode_plot_free(plot); return NULL; }

    rc = bode_trace_compute(tf, freq, range.n_points, plot->phase);
    if (rc != 0) { free(freq); bode_plot_free(plot); return NULL; }

    plot->dc_gain_db = mag_linear_to_db(tf_dc_gain(tf));
    plot->high_freq_slope = -20.0 * (double)tf_relative_degree(tf);

    free(freq);
    return plot;
}

void bode_plot_free(BodePlot *plot) {
    if (!plot) return;
    bode_trace_free(plot->magnitude);
    bode_trace_free(plot->phase);
    free(plot->asymptotes);
    free(plot);
}

FrequencyRange bode_suggest_range(const TransferFuncCoeff *tf, size_t points_per_decade) {
    FrequencyRange range;
    memset(&range, 0, sizeof(range));

    if (!tf) {
        range.w_min = 0.01;
        range.w_max = 100.0;
        range.n_points = 200;
        range.grid_type = BODE_GRID_LOGARITHMIC;
        return range;
    }

    /* For simple cases, estimate corner frequencies.
     * In a full implementation, we'd find actual roots of num and den polynomials.
     * Here we use a heuristic based on coefficient ratios as magnitude estimators. */

    /* Estimate dominant time constants from coefficient ratios.
     * For a polynomial a_n s^n + ... + a_0, approximate corners as ratios
     * of adjacent coefficients (dominant pole approximation).
     *
     * Reference: Ogata (2010), §5.4, Dominant pole concept. */

    double min_corner = HUGE_VAL;
    double max_corner = 0.0;
    int found = 0;

    /* Extract corners from denominator coefficients */
    for (size_t k = 1; k <= tf->den_order; k++) {
        if (fabs(tf->den[k]) > 1e-15 && fabs(tf->den[k-1]) > 1e-15) {
            double ratio = tf->den[k-1] / tf->den[k];
            if (ratio > 0) {
                double corner = sqrt(ratio);  /* approximate corner freq */
                if (corner < min_corner) min_corner = corner;
                if (corner > max_corner) max_corner = corner;
                found = 1;
            }
        }
    }

    /* Extract corners from numerator coefficients */
    for (size_t k = 1; k <= tf->num_order; k++) {
        if (fabs(tf->num[k]) > 1e-15 && fabs(tf->num[k-1]) > 1e-15) {
            double ratio = tf->num[k-1] / tf->num[k];
            if (ratio > 0) {
                double corner = sqrt(ratio);
                if (corner < min_corner) min_corner = corner;
                if (corner > max_corner) max_corner = corner;
                found = 1;
            }
        }
    }

    if (!found) {
        /* Default: 0.01 to 100 rad/s */
        range.w_min = 0.01;
        range.w_max = 100.0;
    } else {
        /* Extend at least 2 decades beyond extreme corners */
        range.w_min = min_corner / 100.0;
        if (range.w_min < 1e-6) range.w_min = 1e-6;
        range.w_max = max_corner * 100.0;
        if (range.w_max > 1e8) range.w_max = 1e8;
    }

    range.n_points = points_per_decade * (size_t)ceil(decades_between(range.w_min, range.w_max));
    if (range.n_points < 100) range.n_points = 100;
    if (range.n_points > 10000) range.n_points = 10000;
    range.grid_type = BODE_GRID_LOGARITHMIC;

    return range;
}
