/**
 * nichols_freq_analysis.c — Frequency Response Analysis on Nichols Chart
 *
 * Maps open-loop transfer functions to the Nichols plane and extracts
 * stability margins, bandwidth, and crossover frequencies.
 *
 * Knowledge Points:
 *   1. tf_evaluate:                     L1 transfer function evaluation at jω
 *   2. frequency_sweep_logspace:         L5 logarithmic frequency sweep
 *   3. frequency_sweep_linspace:         L5 linear frequency sweep
 *   4. nichols_trace_create:             L1 trace lifecycle
 *   5. nichols_trace_destroy:            L1 memory management
 *   6. nichols_trace_append:             L1 dynamic array management
 *   7. nichols_trace_from_tf:            L5 building trace from transfer func
 *   8. nichols_trace_compute_closed_loop: L1 computing T for all points
 *   9. nichols_compute_margins:          L4 gain/phase margin computation
 *  10. nichols_find_bandwidth:           L5 -3dB bandwidth determination
 *  11. nichols_find_gain_crossover:      L5 gain crossover frequency
 *  12. nichols_find_phase_crossover:     L5 phase crossover frequency
 *  13. nichols_find_freq_at_cl_mag:      L5 closed-loop magnitude interpolation
 *
 * Reference:
 *   - Nichols (1947), Ogata (2010), Franklin et al. (2019)
 */

#include "nichols_freq_analysis.h"
#include <stdlib.h>
#include <stdio.h>
#include <float.h>

/* ================================================================== */
/* L1: Transfer Function Evaluation                                    */
/* ================================================================== */

/**
 * Evaluate G(s) = num(s)/den(s) at s = jω using Horner's method.
 *
 * L1 Definition:
 *   G(jω) = (b0 + b1*jω + b2*(jω)² + ... + bm*(jω)^m) /
 *           (a0 + a1*jω + a2*(jω)² + ... + an*(jω)^n)
 *
 * L5 Algorithm:
 *   Uses Horner's method (nested multiplication) for O(m+n) evaluation.
 *   num_s and den_s are computed via:
 *     poly(z) = c0 + z*(c1 + z*(c2 + ... z*(cn)...))
 *   where z = jω.
 *
 * Edge cases:
 *   - den(ω) ≈ 0 → returns HUGE_VAL+I*HUGE_VAL
 *   - num_order=0 (constant numerator): returns b0/den(jω)
 */
double complex tf_evaluate(const double *num, size_t num_order,
                            const double *den, size_t den_order,
                            double omega)
{
    if (!den || den_order == 0 || omega < 0.0) {
        return NAN + I * NAN;
    }

    double complex s = 0.0 + I * omega;

    /* Horner for numerator */
    double complex num_s = 0.0;
    if (num && num_order > 0) {
        int m = (int)(num_order - 1);
        for (int k = m; k >= 0; k--) {
            num_s = num_s * s + num[k];
        }
    } else {
        /* Constant numerator (num = NULL or order 0 means G=1) */
        num_s = 1.0;
    }

    /* Horner for denominator */
    double complex den_s = 0.0;
    int n = (int)(den_order > 0 ? den_order - 1 : 0);
    for (int k = n; k >= 0; k--) {
        den_s = den_s * s + den[k];
    }

    double den_mag = cabs(den_s);
    if (den_mag < 1e-15) {
        double complex inf; __real__ inf = INFINITY; __imag__ inf = INFINITY; return inf;
    }

    return num_s / den_s;
}

/**
 * Generate logarithmically-spaced frequencies.
 *
 * L5 Algorithm:
 *   ω_k = ω_min * 10^(k * Δ / (n-1)) where Δ = log10(ω_max/ω_min)
 *
 * Edge cases:
 *   - n_points=0 or 1: handled gracefully
 *   - ω_min=0: special-cased (use linear near zero then log)
 */
void frequency_sweep_logspace(double omega_min, double omega_max,
                              size_t n_points, double *omega_out)
{
    if (!omega_out || n_points == 0) return;

    if (n_points == 1) {
        omega_out[0] = omega_min;
        return;
    }

    if (omega_min < 1e-15) {
        /* Start from a small positive value */
        omega_min = 1e-3;
    }

    double log_min = log10(omega_min);
    double log_max = log10(omega_max);
    double step = (log_max - log_min) / (double)(n_points - 1);

    for (size_t k = 0; k < n_points; k++) {
        omega_out[k] = pow(10.0, log_min + k * step);
    }
}

/**
 * Generate linearly-spaced frequencies.
 *
 * ω_k = ω_min + k * (ω_max - ω_min) / (n-1)
 */
void frequency_sweep_linspace(double omega_min, double omega_max,
                              size_t n_points, double *omega_out)
{
    if (!omega_out || n_points == 0) return;

    if (n_points == 1) {
        omega_out[0] = omega_min;
        return;
    }

    double step = (omega_max - omega_min) / (double)(n_points - 1);
    for (size_t k = 0; k < n_points; k++) {
        omega_out[k] = omega_min + k * step;
    }
}

/* ================================================================== */
/* L1: NicholsTrace Lifecycle                                          */
/* ================================================================== */

/**
 * Allocate a NicholsTrace.
 *
 * @param capacity Initial capacity (number of NicholsPoint elements)
 * @return Allocated trace, or NULL on failure.
 */
NicholsTrace *nichols_trace_create(size_t capacity)
{
    NicholsTrace *trace = (NicholsTrace*)malloc(sizeof(NicholsTrace));
    if (!trace) return NULL;

    if (capacity == 0) capacity = 64;

    trace->points = (NicholsPoint*)malloc(capacity * sizeof(NicholsPoint));
    if (!trace->points) {
        free(trace);
        return NULL;
    }

    trace->n_points  = 0;
    trace->capacity  = capacity;
    trace->omega_min = 0.0;
    trace->omega_max = 0.0;

    return trace;
}

/**
 * Free all memory.
 */
void nichols_trace_destroy(NicholsTrace *trace)
{
    if (!trace) return;
    free(trace->points);
    free(trace);
}

/**
 * Append a NicholsPoint to the trace. Doubles capacity if full.
 *
 * @return 0 on success, -1 on allocation failure.
 */
int nichols_trace_append(NicholsTrace *trace, const NicholsPoint *point)
{
    if (!trace || !point) return -1;

    /* Resize if needed */
    if (trace->n_points >= trace->capacity) {
        size_t new_cap = trace->capacity * 2;
        NicholsPoint *new_pts = (NicholsPoint*)realloc(
            trace->points, new_cap * sizeof(NicholsPoint));
        if (!new_pts) return -1;
        trace->points   = new_pts;
        trace->capacity = new_cap;
    }

    trace->points[trace->n_points] = *point;
    trace->n_points++;

    /* Update frequency bounds */
    if (trace->n_points == 1) {
        trace->omega_min = point->omega;
        trace->omega_max = point->omega;
    } else {
        if (point->omega < trace->omega_min) trace->omega_min = point->omega;
        if (point->omega > trace->omega_max) trace->omega_max = point->omega;
    }

    return 0;
}

/**
 * Build a Nichols trace from a transfer function.
 *
 * Evaluates L(jω_k) at each frequency ω_k using tf_evaluate,
 * converts to NicholsPoint, and appends.
 *
 * Complexity: O(n_freq * max(num_order, den_order))
 */
size_t nichols_trace_from_tf(
    NicholsTrace *trace,
    const double *num, size_t num_order,
    const double *den, size_t den_order,
    const double *omega, size_t n_freq)
{
    if (!trace || !omega || n_freq == 0) return 0;

    size_t added = 0;
    for (size_t k = 0; k < n_freq; k++) {
        double complex L = tf_evaluate(num, num_order, den, den_order, omega[k]);

        /* Skip invalid evaluations */
        if (isnan(creal(L)) || isinf(creal(L))) continue;

        NicholsPoint np = nichols_from_complex(L, omega[k]);
        if (nichols_trace_append(trace, &np) != 0) break;
        added++;
    }
    return added;
}

/**
 * Compute closed-loop T(jω) = L/(1+L) for all points in the trace.
 *
 * Each point's closed_loop_mag_db and closed_loop_phase_deg are updated.
 */
void nichols_trace_compute_closed_loop(NicholsTrace *trace)
{
    if (!trace) return;

    for (size_t i = 0; i < trace->n_points; i++) {
        double complex L = nichols_to_complex(&trace->points[i]);
        double complex T = nichols_compute_closed_loop(L);
        double tx = creal(T);
        double ty = cimag(T);

        trace->points[i].closed_loop_mag_db = mag_linear_to_db(sqrt(tx*tx + ty*ty));
        trace->points[i].closed_loop_phase_deg = atan2(ty, tx) * (180.0 / M_PI);
    }
}

/* ================================================================== */
/* L4: Stability Margins                                               */
/* ================================================================== */

/**
 * Compute gain and phase margins from a Nichols trace.
 *
 * L4 Theory:
 *   Gain margin: measured along the -180° line. GM = -|L|_dB at phase=-180°.
 *   Phase margin: measured along the 0 dB line. PM = 180° + ∠L_jgc.
 *
 * L5 Algorithm:
 *   1. Find phase crossover: where ∠L crosses -180° (or 180°)
 *   2. Find gain crossover: where |L| crosses 0 dB
 *   3. Interpolate between frequency points for accurate crossover values
 *
 * Special cases:
 *   - System stable with no -180° crossing: GM = ∞ (valid but not computed)
 *   - System with no 0 dB crossing: PM = ∞
 *   - Multiple crossovers: first one encountered is used
 */
NicholsMargins nichols_compute_margins(const NicholsTrace *trace)
{
    NicholsMargins margins;
    margins.gain_margin_db        = -HUGE_VAL;
    margins.phase_margin_deg      = 0.0;
    margins.phase_crossover_freq  = NAN;
    margins.gain_crossover_freq   = NAN;
    margins.gain_margin_valid     = 0;
    margins.phase_margin_valid    = 0;

    if (!trace || trace->n_points < 2) return margins;

    /* Find phase crossover: ∠L = -180° (or equivalently 180° in engineering) */
    for (size_t i = 1; i < trace->n_points; i++) {
        double phase0 = trace->points[i-1].phase_deg;
        double phase1 = trace->points[i].phase_deg;

        /* Wrap phases and check for -180° crossing */
        /* Target crossing: phase = -180° */
        double target = -180.0;

        if ((phase0 <= target && target <= phase1) ||
            (phase1 <= target && target <= phase0) ||
            (phase0 <= target+360.0 && target+360.0 <= phase1) ||
            (phase1 <= target+360.0 && target+360.0 <= phase0)) {

            /* Interpolate frequency */
            double d0 = fabs(phase0 - target);
            double d1 = fabs(phase1 - target);
            double t = d0 / (d0 + d1 + 1e-15);
            margins.phase_crossover_freq = trace->points[i-1].omega * t
                                         + trace->points[i].omega * (1.0 - t);

            /* Interpolate magnitude at crossover */
            double mag0 = trace->points[i-1].mag_db;
            double mag1 = trace->points[i].mag_db;
            margins.gain_margin_db = -(mag0 * t + mag1 * (1.0 - t));
            margins.gain_margin_valid = 1;
            break;
        }
    }

    /* Find gain crossover: |L| = 0 dB */
    for (size_t i = 1; i < trace->n_points; i++) {
        double mag0 = trace->points[i-1].mag_db;
        double mag1 = trace->points[i].mag_db;

        if ((mag0 <= 0.0 && 0.0 <= mag1) ||
            (mag1 <= 0.0 && 0.0 <= mag0)) {

            /* Interpolate frequency */
            double d0 = fabs(mag0);
            double d1 = fabs(mag1);
            double t = d0 / (d0 + d1 + 1e-15);
            margins.gain_crossover_freq = trace->points[i-1].omega * t
                                        + trace->points[i].omega * (1.0 - t);

            /* Interpolate phase at crossover */
            double phase0 = trace->points[i-1].phase_deg;
            double phase1 = trace->points[i].phase_deg;
            double phase_at_gc = phase0 * t + phase1 * (1.0 - t);

            /* Phase margin = 180° + phase (since Nichols convention uses negative phases) */
            margins.phase_margin_deg = 180.0 + phase_at_gc;
            margins.phase_margin_valid = 1;
            break;
        }
    }

    return margins;
}

/* ================================================================== */
/* L5: Bandwidth and Crossover Determination                           */
/* ================================================================== */

/**
 * Find the -3 dB bandwidth from the Nichols trace.
 *
 * L2 Definition:
 *   Bandwidth ω_b: the frequency where |T| drops to -3 dB
 *   relative to its DC (low-frequency) value.
 *
 * L5 Algorithm:
 *   1. Compute closed-loop response if needed
 *   2. Estimate DC |T| from lowest frequency point
 *   3. Find ω where |T(ω)| = |T(0)| - 3 dB
 *
 * Interpolates between bracketing frequency points.
 */
double nichols_find_bandwidth(const NicholsTrace *trace)
{
    if (!trace || trace->n_points < 2) return NAN;

    /* Compute closed-loop response */
    NicholsTrace *mut_trace = (NicholsTrace*)trace;
    nichols_trace_compute_closed_loop(mut_trace);

    /* DC gain: closed-loop |T| at lowest frequency */
    double dc_gain_db = trace->points[0].closed_loop_mag_db;
    double target_db  = dc_gain_db - 3.0;

    /* Find where |T| crosses target */
    for (size_t i = 1; i < trace->n_points; i++) {
        double mag0 = trace->points[i-1].closed_loop_mag_db;
        double mag1 = trace->points[i].closed_loop_mag_db;

        if ((mag0 >= target_db && target_db >= mag1) ||
            (mag1 >= target_db && target_db >= mag0)) {
            /* Interpolate frequency */
            double d0 = fabs(mag0 - target_db);
            double d1 = fabs(mag1 - target_db);
            double t = d0 / (d0 + d1 + 1e-15);
            return trace->points[i-1].omega * t
                 + trace->points[i].omega * (1.0 - t);
        }
    }

    /* Bandwidth not reached in frequency range; return highest ω */
    return trace->points[trace->n_points - 1].omega;
}

/**
 * Find gain crossover frequency ω_c where |L| = 1 (0 dB).
 */
double nichols_find_gain_crossover(const NicholsTrace *trace)
{
    if (!trace || trace->n_points < 2) return NAN;

    for (size_t i = 1; i < trace->n_points; i++) {
        double mag0 = trace->points[i-1].mag_db;
        double mag1 = trace->points[i].mag_db;

        if ((mag0 <= 0.0 && 0.0 <= mag1) ||
            (mag1 <= 0.0 && 0.0 <= mag0)) {
            double d0 = fabs(mag0);
            double d1 = fabs(mag1);
            double t = d0 / (d0 + d1 + 1e-15);
            return trace->points[i-1].omega * t
                 + trace->points[i].omega * (1.0 - t);
        }
    }
    return NAN;
}

/**
 * Find phase crossover frequency ω_pc where ∠L = -180°.
 */
double nichols_find_phase_crossover(const NicholsTrace *trace)
{
    if (!trace || trace->n_points < 2) return NAN;

    double target = -180.0;

    for (size_t i = 1; i < trace->n_points; i++) {
        double p0 = trace->points[i-1].phase_deg;
        double p1 = trace->points[i].phase_deg;

        if ((p0 <= target && target <= p1) ||
            (p1 <= target && target <= p0)) {
            double d0 = fabs(p0 - target);
            double d1 = fabs(p1 - target);
            double t = d0 / (d0 + d1 + 1e-15);
            return trace->points[i-1].omega * t
                 + trace->points[i].omega * (1.0 - t);
        }
    }
    return NAN;
}

/**
 * Find frequency where closed-loop |T| equals target in dB.
 */
double nichols_find_freq_at_cl_mag(
    const NicholsTrace *trace, double target_cl_mag_db)
{
    if (!trace || trace->n_points < 2) return NAN;

    /* Ensure closed-loop is computed */
    NicholsTrace *mt = (NicholsTrace*)trace;
    nichols_trace_compute_closed_loop(mt);

    for (size_t i = 1; i < trace->n_points; i++) {
        double m0 = trace->points[i-1].closed_loop_mag_db;
        double m1 = trace->points[i].closed_loop_mag_db;

        if ((m0 <= target_cl_mag_db && target_cl_mag_db <= m1) ||
            (m1 <= target_cl_mag_db && target_cl_mag_db <= m0)) {
            double d0 = fabs(m0 - target_cl_mag_db);
            double d1 = fabs(m1 - target_cl_mag_db);
            double t = d0 / (d0 + d1 + 1e-15);
            return trace->points[i-1].omega * t
                 + trace->points[i].omega * (1.0 - t);
        }
    }
    return NAN;
}