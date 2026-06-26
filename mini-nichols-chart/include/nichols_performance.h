/**
 * nichols_performance.h — Performance Specification from Nichols Chart
 *
 * Extracts closed-loop performance specifications directly from
 * the position and shape of the open-loop curve on the Nichols chart.
 *
 * L1 Definitions:
 *   - Resonance peak Mr: maximum |T(jω)| over frequency
 *   - Resonance frequency ω_r: frequency at which Mr occurs
 *   - Bandwidth ω_b: frequency where |T| drops to -3 dB
 *   - Cutoff frequency ω_c: frequency where |L| = 1 (0 dB)
 *   - Settling time ts: time to reach and stay within ±2%
 *   - Peak overshoot Mp: maximum percent overshoot
 *
 * L2 Concept:
 *   The Nichols chart provides a unified view of open-loop shaping
 *   and closed-loop performance. Desired specifications are regions
 *   the Nichols curve must enter (for tracking) or avoid (for noise).
 *
 * L6 Canonical Systems:
 *   DC motor, servo mechanism, and process control systems are
 *   classical examples where Nichols chart analysis is applied.
 *
 * Reference:
 *   - Nichols (1947)
 *   - Ogata (2010), Ch.8, Ch.10
 *   - Franklin et al. (2019), Ch.6, Ch.7
 *
 * Course Mapping:
 *   - MIT 6.302: Loop shaping for performance
 *   - Stanford ENGR105: Control design specifications
 *   - ETH 151-0591: Reglersynthese im Nichols-Diagramm
 *   - Cambridge 3F2: Performance analysis
 *
 * Knowledge Levels:
 *   L1: Performance specifications
 *   L2: Open-loop vs closed-loop performance
 *   L5: Specification computation algorithms
 *   L6: DC motor, servo, process control analysis
 *   L7: Industrial servo applications
 */

#ifndef NICHOLS_PERFORMANCE_H
#define NICHOLS_PERFORMANCE_H

#include "nichols_chart.h"
#include "nichols_freq_analysis.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ────────────────────────────────────────────────────────────────── */
/* L1: Performance Specification Structure                             */
/* ────────────────────────────────────────────────────────────────── */

/**
 * struct NicholsPerformance — Closed-loop performance metrics.
 *
 * L1 Definition:
 *   All quantities derived from the closed-loop frequency response
 *   T(jω) = L(jω)/(1+L(jω)) mapped through the Nichols chart.
 */
typedef struct {
    double resonance_peak_db;      /**< Mr in dB                         */
    double resonance_peak_linear;  /**< Mr in linear scale                */
    double resonance_freq;         /**< ω_r (rad/s)                     */
    double bandwidth;              /**< ω_b (rad/s), -3dB point          */
    double gain_crossover;         /**< ω_c (rad/s), |L|=1              */
    double phase_crossover;        /**< ω_pc (rad/s), ∠L=-180°          */
    double dc_gain_db;             /**< |T(0)| in dB                     */
    double steady_state_error_pct; /**< Percent steady-state error        */
    int    is_stable;              /**< 1 if margins > 0, else 0         */
    double estimated_overshoot_pct;/**< Estimated step response overshoot */
    double estimated_settling_time;/**< Estimated settling time (sec)     */
} NicholsPerformance;

/* ────────────────────────────────────────────────────────────────── */
/* L2: Design Specification Regions                                    */
/* ────────────────────────────────────────────────────────────────── */

/**
 * struct NicholsDesignSpec — Design specifications for Nichols chart.
 *
 * L2 Concept:
 *   Control design specifications translate to forbidden/required
 *   regions on the Nichols chart:
 *     - Low-frequency region: high gain for tracking
 *     - Mid-frequency region: shape near crossover for stability
 *     - High-frequency region: low gain for noise rejection
 */
typedef struct {
    double min_low_freq_gain_db;   /**< Min |L| at low ω (tracking)     */
    double max_high_freq_gain_db;  /**< Max |L| at high ω (noise rej)   */
    double min_phase_margin_deg;   /**< Minimum phase margin             */
    double min_gain_margin_db;     /**< Minimum gain margin              */
    double max_resonance_peak_db;  /**< Maximum allowed Mr               */
    double desired_bandwidth;      /**< Desired ω_b (rad/s)             */
    double low_freq_bound;         /**< ω marking low-freq region limit  */
    double high_freq_bound;        /**< ω marking high-freq region start */
} NicholsDesignSpec;

/**
 * Create a default design specification with conservative values.
 * Complexity: O(1)
 */
NicholsDesignSpec nichols_design_spec_default(void);

/**
 * Check if a Nichols trace meets all design specifications.
 *
 * @param trace  Nichols trace with computed closed-loop data
 * @param spec   Design specifications
 * @param report Output: null-terminated string describing failures (may be NULL)
 * @param report_size Size of report buffer
 * @return 1 if all specs met, 0 otherwise
 *
 * Complexity: O(n)
 */
int nichols_check_specifications(
    const NicholsTrace *trace,
    const NicholsDesignSpec *spec,
    char *report, size_t report_size);

/* ────────────────────────────────────────────────────────────────── */
/* L5: Performance Metric Computation                                  */
/* ────────────────────────────────────────────────────────────────── */

/**
 * Compute all performance metrics from a Nichols trace.
 *
 * L5 Algorithm:
 *   1. Compute closed-loop response for all points
 *   2. Find resonance peak
 *   3. Find bandwidth
 *   4. Estimate time-domain performance from frequency-domain
 *
 * Complexity: O(n)
 */
NicholsPerformance nichols_compute_performance(const NicholsTrace *trace);

/**
 * Estimate the DC (steady-state) gain from the trace.
 * Approximated by the closed-loop |T| at the lowest frequency.
 * Complexity: O(1) [requires trace with valid data]
 */
double nichols_estimate_dc_gain(const NicholsTrace *trace);

/**
 * Estimate steady-state error for a unity-feedback step response.
 *
 * L2 Concept:
 *   ess = 1/(1+Kp) where Kp = lim_{s→0} L(s) is the position
 *   error constant. Kp is estimated from low-frequency |L|.
 *
 * Complexity: O(1)
 */
double nichols_estimate_steady_error(const NicholsTrace *trace);

/**
 * Estimate the system type (number of integrators) from the
 * low-frequency slope of the Nichols trace.
 *
 * L1 Definition:
 *   Type 0: flat at low ω → finite position error
 *   Type 1: -20 dB/decade at low ω → zero position error
 *   Type 2: -40 dB/decade → zero velocity error
 *
 * Complexity: O(k) where k = points at low ω
 */
int nichols_estimate_system_type(const NicholsTrace *trace,
                                  size_t n_low_points);

/**
 * Estimate the phase margin from |T| peak using the approximate
 * relationship: PM ≈ 100 * Mr for Mr in linear scale near 1.
 *
 * L4 Theorem: For a second-order system,
 *   Mr = (2ζ√(1-ζ²))⁻¹, PM = tan⁻¹(2ζ/√(√(4ζ⁴+1)-2ζ²))
 *
 * Complexity: O(1)
 */
double nichols_estimate_pm_from_resonance(double mr_linear);

/**
 * Determine if the system has adequate damping based on Nichols
 * chart characteristics.
 *
 * L2 Concept: The system is adequately damped if the Nichols
 * curve does not approach the critical point (-180°, 0 dB)
 * too closely, as measured by gain and phase margins.
 *
 * @return 1 if adequately damped (PM>30°, GM>6dB), 0 otherwise.
 * Complexity: O(1)
 */
int nichols_is_adequately_damped(const NicholsPerformance *perf);

/**
 * Compute the vector margin (shortest distance to -1) from Nichols data.
 *
 * L1 Definition:
 *   Vector margin VM = min_ω |1+L(jω)|.
 *   On Nichols chart, this is the minimum Euclidean distance
 *   (in complex plane) from any L(jω) point to -1.
 *
 * Complexity: O(n)
 */
double nichols_vector_margin(const NicholsTrace *trace);

#ifdef __cplusplus
}
#endif

#endif /* NICHOLS_PERFORMANCE_H */