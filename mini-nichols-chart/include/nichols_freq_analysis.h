/**
 * nichols_freq_analysis.h — Frequency Response Analysis on Nichols Chart
 *
 * This module maps open-loop frequency response data L(jω) onto the
 * Nichols chart and extracts closed-loop performance information.
 *
 * L1 Definition:
 *   Frequency response analysis on the Nichols chart involves:
 *      1. Evaluating L(jω) at a set of frequencies
 *      2. Plotting points (|L|_dB, ∠L_deg) on the chart
 *      3. Reading closed-loop |T| and ∠T from M/N contours
 *
 * L2 Concept:
 *   The Nichols chart integrates frequency response and closed-loop
 *   analysis into a single view. The shape of the L(jω) curve relative
 *   to the -180° line and 0 dB point determines stability margins.
 *
 * L4 Fundamental Laws:
 *   Nyquist criterion on Nichols chart:
 *     Gain margin (GM): |L(jω_pc)| at phase = -180° (x-axis)
 *     Phase margin (PM): 180°+∠L(jω_gc) at |L|=0 dB (line)
 *   These are read directly from the chart coordinates.
 *
 * Reference:
 *   - Nichols (1947)
 *   - Ogata (2010), Modern Control Engineering, Ch.8
 *   - Franklin et al. (2019), Ch.6
 *
 * Course Mapping:
 *   - MIT 6.302: Frequency-domain analysis
 *   - Stanford ENGR105: Loop analysis
 *   - ETH 151-0591: Frequenzgang-Analyse
 *
 * Knowledge Levels:
 *   L1: Frequency sweep, Nichols trace definition
 *   L2: Gain/phase margin from Nichols plot
 *   L4: Nyquist stability on Nichols plane
 *   L5: Interpolation, margin computation
 */

#ifndef NICHOLS_FREQ_ANALYSIS_H
#define NICHOLS_FREQ_ANALYSIS_H

#include "nichols_chart.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ────────────────────────────────────────────────────────────────── */
/* L1: Frequency Sweep Data Structures                                 */
/* ────────────────────────────────────────────────────────────────── */

/**
 * struct NicholsTrace — A frequency response curve mapped onto
 * the Nichols chart, represented as an array of NicholsPoints.
 */
typedef struct {
    NicholsPoint *points;
    size_t        n_points;
    size_t        capacity;
    double        omega_min;   /**< Minimum frequency in sweep       */
    double        omega_max;   /**< Maximum frequency in sweep       */
} NicholsTrace;

/* ────────────────────────────────────────────────────────────────── */
/* L1: Transfer Function Evaluation                                    */
/* ────────────────────────────────────────────────────────────────── */

/**
 * Evaluate open-loop L(jω) at a single frequency for a transfer
 * function specified by numerator and denominator coefficients.
 *
 * L1 Definition:
 *   G(s) = (b0 + b1*s + ... + bm*s^m) / (a0 + a1*s + ... + an*s^n)
 *   Evaluated at s = jω using Horner's method.
 *
 * Complexity: O(m+n)
 */
double complex tf_evaluate(const double *num, size_t num_order,
                            const double *den, size_t den_order,
                            double omega);

/**
 * Generate a logarithmically-spaced frequency sweep.
 * ω_k = ω_min * 10^(k * log10(ω_max/ω_min) / (n-1))
 *
 * Complexity: O(n)
 */
void frequency_sweep_logspace(double omega_min, double omega_max,
                              size_t n_points, double *omega_out);

/**
 * Generate a linearly-spaced frequency sweep.
 * Complexity: O(n)
 */
void frequency_sweep_linspace(double omega_min, double omega_max,
                              size_t n_points, double *omega_out);

/* ────────────────────────────────────────────────────────────────── */
/* L1: Nichols Trace Lifecycle                                         */
/* ────────────────────────────────────────────────────────────────── */

/** Allocate a NicholsTrace with given capacity. Returns NULL on failure. */
NicholsTrace *nichols_trace_create(size_t capacity);

/** Free all memory. */
void nichols_trace_destroy(NicholsTrace *trace);

/**
 * Append a Nichols point to the trace. Resizes if needed.
 * Returns 0 on success, -1 on allocation failure.
 * Complexity: O(1) amortized
 */
int nichols_trace_append(NicholsTrace *trace, const NicholsPoint *point);

/**
 * Build a Nichols trace from a transfer function over a frequency sweep.
 *
 * Evaluates L(jω_k) at each frequency, converts to NicholsPoint,
 * and appends to the trace.
 *
 * Complexity: O(n_freq * (num_order + den_order))
 */
size_t nichols_trace_from_tf(
    NicholsTrace *trace,
    const double *num, size_t num_order,
    const double *den, size_t den_order,
    const double *omega, size_t n_freq);

/**
 * Compute closed-loop response for all points in the trace.
 * Complexity: O(trace->n_points)
 */
void nichols_trace_compute_closed_loop(NicholsTrace *trace);

/* ────────────────────────────────────────────────────────────────── */
/* L4: Stability Margins from Nichols Chart                            */
/* ────────────────────────────────────────────────────────────────── */

/**
 * struct NicholsMargins — Gain and phase margins from Nichols chart.
 *
 * L4 Definition:
 *   Gain margin: distance to 0 dB line at phase = -180° (in dB)
 *   Phase margin: distance to -180° line at magnitude = 0 dB (in degrees)
 *   Calculated by interpolating the Nichols trace.
 */
typedef struct {
    double gain_margin_db;       /**< GM in dB (> 0 for stability)    */
    double phase_margin_deg;     /**< PM in degrees (> 0 for stable)  */
    double phase_crossover_freq; /**< ω_pc where ∠L=-180°             */
    double gain_crossover_freq;  /**< ω_gc where |L|=0 dB             */
    int    gain_margin_valid;    /**< 1 if GM computed, 0 if L never crosses -180° */
    int    phase_margin_valid;   /**< 1 if PM computed                */
} NicholsMargins;

/**
 * Compute gain and phase margins from a Nichols trace by interpolating
 * the open-loop frequency response.
 *
 * L4 Theory:
 *   Gain margin = -|L(jω_pc)|_dB where ∠L(jω_pc) = -180°
 *   Phase margin = 180° + ∠L(jω_gc) where |L(jω_gc)| = 0 dB
 *
 * Uses linear interpolation between frequency points to find exact
 * crossover locations.
 *
 * Complexity: O(n)
 */
NicholsMargins nichols_compute_margins(const NicholsTrace *trace);

/* ────────────────────────────────────────────────────────────────── */
/* L5: Bandwidth and Cutoff Determination                              */
/* ────────────────────────────────────────────────────────────────── */

/**
 * Determine the closed-loop -3 dB bandwidth from the Nichols trace.
 *
 * L2 Definition:
 *   Bandwidth ω_b is the frequency where |T(jω)| drops to
 *   -3 dB relative to its low-frequency value.
 *
 * L5 Algorithm:
 *   1. Compute closed-loop response for all points
 *   2. Find the low-frequency |T| (approximated by max |T| or DC gain)
 *   3. Find ω where |T(ω)|_dB = |T(0)|_dB - 3
 *
 * Interpolates between frequency points.
 *
 * Complexity: O(n)
 */
double nichols_find_bandwidth(const NicholsTrace *trace);

/**
 * Determine the cutoff frequency ω_c where |L(jω_c)| = 1 (0 dB).
 * This is the gain crossover frequency.
 *
 * Complexity: O(n)
 */
double nichols_find_gain_crossover(const NicholsTrace *trace);

/**
 * Find the phase crossover frequency ω_pc where ∠L(jω_pc) = -180°.
 * Complexity: O(n)
 */
double nichols_find_phase_crossover(const NicholsTrace *trace);

/**
 * Find the frequency where closed-loop |T| achieves a given
 * magnitude in dB by interpolation.
 *
 * Complexity: O(n)
 */
double nichols_find_freq_at_cl_mag(
    const NicholsTrace *trace, double target_cl_mag_db);

#ifdef __cplusplus
}
#endif

#endif /* NICHOLS_FREQ_ANALYSIS_H */