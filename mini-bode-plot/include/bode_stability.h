/**
 * bode_stability.h — Bode Stability Criterion and Marginal Analysis
 *
 * Implements the Bode stability criterion for minimum-phase and non-minimum-phase
 * systems, along with robust stability analysis using gain and phase margins.
 *
 * Knowledge Coverage:
 *   L1: BodeStabilityResult, StabilityMargins, RobustnessSpec
 *   L2: Bode stability criterion — closed-loop stability from open-loop Bode plot
 *   L3: Polar vs. rectangular stability criteria, s→jω mapping
 *   L4: Bode stability theorem, Nyquist simplified for minimum-phase systems
 *   L5: Crossover detection, margin computation, robustness assessment
 *
 * Nine-School Coverage:
 *   MIT 6.302 — Bode stability criterion, gain/phase margins
 *   Stanford ENGR105 — Stability analysis in frequency domain
 *   Caltech CDS 110 — Stability margins interpretation
 *   ETH 151-0591 — Stabilitätskriterium nach Bode
 *   Cambridge 3F2 — Nyquist and Bode stability
 *
 * Theorem (Bode Stability Criterion, 1945):
 *   For a minimum-phase open-loop system L(s), the closed-loop system
 *   with unity feedback is stable if and only if:
 *     GM > 0 dB AND PM > 0°
 *   where GM is evaluated at ω_pc (∠L = -180°) and
 *         PM is evaluated at ω_gc (|L| = 0 dB).
 *
 * Theorem (Generalization to Non-Minimum-Phase):
 *   For non-minimum-phase L(s), one must also check that |L(jω_pc)|_dB < 0
 *   for ALL phase crossover frequencies where the phase crosses -180°
 *   from above (on the Nichols/Nyquist plot).
 *
 * Reference:
 *   Bode, H.W. (1945), "Network Analysis and Feedback Amplifier Design", Ch.18
 *   Ogata, K. (2010), "Modern Control Engineering", §7.7
 *   Åström, K.J., Murray, R.M. (2008), "Feedback Systems", Ch.9
 */

#ifndef BODE_STABILITY_H
#define BODE_STABILITY_H

#include "bode_core.h"
#include "bode_analysis.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Stability Data Structures
 * ========================================================================== */

/**
 * StabilityMargins — Classical stability margins.
 *
 * L1 Definition:
 *   Gain Margin (GM): The factor by which the gain can be increased
 *     before instability. GM_dB = -20*log10(|L(jω_pc)|).
 *     GM > 0 dB → stable; GM < 0 dB → unstable.
 *
 *   Phase Margin (PM): The additional phase lag that can be tolerated
 *     before instability. PM = 180° + ∠L(jω_gc).
 *     PM > 0° → stable; PM < 0° → unstable.
 */
typedef struct {
    double gm_db;                /**< Gain margin in dB */
    double gm_linear;            /**< Gain margin (linear factor) */
    double pm_deg;               /**< Phase margin in degrees */
    double pm_rad;               /**< Phase margin in radians */
    double w_gc_rad_s;           /**< Gain crossover frequency (rad/s) */
    double w_pc_rad_s;           /**< Phase crossover frequency (rad/s) */
    int gc_found;                /**< 1 if gain crossover detected */
    int pc_found;                /**< 1 if phase crossover detected */
} StabilityMargins;

/**
 * BodeStabilityVerdict — Enumeration of closed-loop stability results.
 */
typedef enum {
    STABILITY_STABLE             = 0, /**< System is stable */
    STABILITY_UNSTABLE           = 1, /**< System is unstable */
    STABILITY_MARGINALLY_STABLE  = 2, /**< Marginally stable (ω_gc = ω_pc) */
    STABILITY_INDETERMINATE      = 3  /**< Cannot determine from Bode alone */
} BodeStabilityVerdict;

/**
 * BodeStabilityResult — Complete stability analysis from Bode data.
 */
typedef struct {
    BodeStabilityVerdict verdict;     /**< Stability determination */
    StabilityMargins margins;         /**< Gain and phase margins */
    int is_minimum_phase;             /**< 1 if open-loop is minimum-phase */
    const char *reason;               /**< Human-readable explanation */
    double delay_margin_seconds;      /**< Maximum tolerable time delay */
} BodeStabilityResult;

/**
 * RobustnessSpec — Frequency-domain robustness requirements.
 *
 * L2: Robustness is the ability to maintain stability despite model
 * uncertainty. Classical robustness metrics:
 *   - Minimum GM: e.g., GM ≥ 6 dB
 *   - Minimum PM: e.g., PM ≥ 30° (or 45° for good damping)
 *   - Maximum sensitivity: Ms ≤ 2 (≈ 6 dB)
 *   - Crossover limitation: ω_gc related to bandwidth constraints
 */
typedef struct {
    double min_gm_db;            /**< Minimum required gain margin (dB) */
    double min_pm_deg;           /**< Minimum required phase margin (deg) */
    double max_sensitivity;      /**< Maximum sensitivity Ms (linear) */
    double max_complementary;    /**< Maximum complementary sensitivity Mt */
    double desired_bandwidth;    /**< Desired closed-loop bandwidth (rad/s) */
    double max_crossover;        /**< Maximum allowable gain crossover */
} RobustnessSpec;

/**
 * BodeRobustness — Robustness check results.
 */
typedef struct {
    RobustnessSpec spec;         /**< Required specifications */
    StabilityMargins actual;     /**< Actual margins */
    int gm_ok;                   /**< 1 if GM meets spec */
    int pm_ok;                   /**< 1 if PM meets spec */
    int all_ok;                  /**< 1 if all checks passed */
} BodeRobustness;

/* ==========================================================================
 * L4: Bode Stability Criterion
 * ========================================================================== */

/**
 * Apply the Bode stability criterion to determine closed-loop stability.
 *
 * For minimum-phase L(s), the closed loop is stable iff:
 *   GM_dB > 0 AND PM_deg > 0
 *
 * For non-minimum-phase L(s), additional checks are needed:
 *   Must verify no encirclements of the -1 point (Nyquist criterion).
 *
 * L4: Bode Stability Criterion — the frequency-domain stability test
 *     that made Bode plots the dominant design tool.
 *
 * References:
 *   Bode (1945), Theorem 18.1
 *   Nyquist (1932), "Regeneration Theory"
 *   Hsu, J.C., Meyer, A.U. (1968), "Modern Control Principles"
 */
BodeStabilityResult bode_stability_check(const TransferFuncCoeff *loop_tf,
                                         const BodeTrace *mag,
                                         const BodeTrace *phase,
                                         int is_minimum_phase);

/**
 * Simplified Bode stability check — assumes minimum-phase L(s).
 *
 * The most common usage: determines stability from Bode magnitude and
 * phase traces of a minimum-phase open-loop transfer function.
 */
BodeStabilityResult bode_stability_minimum_phase(const BodeTrace *mag,
                                                  const BodeTrace *phase);

/**
 * Check if a transfer function is minimum-phase.
 *
 * A system is minimum-phase if all its poles and zeros are in the
 * left half-plane (LHP), i.e., have negative real parts.
 *
 * Minimum-phase property → phase is uniquely determined by magnitude
 * (Bode gain-phase integral).
 *
 * L2: Minimum-phase concept — essential for Bode stability criterion.
 */
int tf_is_minimum_phase(const double *poles, size_t n_poles,
                        const double *zeros, size_t n_zeros);

/* ==========================================================================
 * L5: Margin Computation
 * ========================================================================== */

/**
 * Compute stability margins from Bode magnitude and phase traces.
 *
 * Finds gain and phase crossover frequencies and computes the
 * corresponding margins.
 *
 * L5: Margin computation algorithm — O(n_points).
 */
StabilityMargins bode_compute_margins(const BodeTrace *mag,
                                      const BodeTrace *phase);

/**
 * Compute the time delay margin from the phase margin.
 *
 * T_delay = PM_rad / ω_gc
 *
 * This is the maximum additional time delay the system can tolerate
 * before becoming unstable, assuming the delay does not affect magnitude.
 *
 * L4: Delay margin — a critical robustness metric for systems with
 *     computation/communication/transport delays.
 *
 * Reference: Skogestad & Postlethwaite (2005), §4.2.4.
 */
double bode_delay_margin(const StabilityMargins *margins);

/**
 * Compute the vector margin (minimum distance from Nyquist curve to -1).
 *
 * Vector margin = min_ω |1 + L(jω)|
 *   ≈ 1/Ms where Ms is the peak sensitivity
 *   = |1 + L(jω_gc)| evaluated at the frequency closest to -1
 *
 * L4: Vector margin — a single-number robustness metric that
 *     captures both gain and phase margin simultaneously.
 *
 * Reference: Åström & Murray (2008), §9.3.
 */
double bode_vector_margin(const TransferFuncCoeff *loop_tf,
                          const double *freq_sweep, size_t n_points);

/* ==========================================================================
 * L5: Robustness Assessment
 * ========================================================================== */

/**
 * Create a standard robustness specification.
 *
 * Common defaults:
 *   min_gm_db = 6.0
 *   min_pm_deg = 45.0
 *   max_sensitivity = 2.0
 *   max_complementary = 1.5
 */
RobustnessSpec robustness_spec_default(void);

/**
 * Create an aggressive (tighter) robustness specification.
 *
 * For high-performance systems:
 *   min_gm_db = 8.0
 *   min_pm_deg = 60.0
 *   max_sensitivity = 1.6
 */
RobustnessSpec robustness_spec_aggressive(void);

/**
 * Check if a system's margins satisfy a robustness specification.
 *
 * L5: Robustness verification — ensures the system meets design
 *     requirements for stability under uncertainty.
 */
BodeRobustness bode_check_robustness(const StabilityMargins *margins,
                                     const RobustnessSpec *spec);

/**
 * Estimate the maximum sensitivity Ms from Bode margins.
 *
 * Ms ≈ 1 / sin(PM_rad / 2) (approximate, for simple systems)
 *
 * L4: Sensitivity-margin relationship — a fundamental tradeoff.
 */
double estimate_sensitivity_from_margins(const StabilityMargins *margins);

/**
 * Estimate the peak complementary sensitivity Mt from margins.
 *
 * Mt correlates with the resonance peak and decreases with larger PM.
 */
double estimate_complementary_sensitivity(const StabilityMargins *margins);

/* ==========================================================================
 * L5: Stability Decision Support
 * ========================================================================== */

/**
 * Compute the stability boundaries in the (K, T_delay) parameter space.
 *
 * For a system with variable gain K and time delay T_d, finds the
 * critical combinations that bring the system to the stability boundary.
 *
 * L4: Stability boundary tracing — extends the Bode criterion to
 *     parameter-space analysis.
 */
int bode_stability_boundary(const TransferFuncCoeff *tf,
                            double *k_critical, double *delay_critical);

/**
 * Determine the maximum allowable gain for stability.
 *
 * K_max = 10^(GM_dB / 20) * K_current
 *
 * L5: Gain margin interpretation — how much gain increase is tolerable.
 */
double bode_max_allowable_gain(const StabilityMargins *margins, double current_gain);

/**
 * Determine if the Bode plot itself is sufficient to determine stability.
 *
 * Returns 1 if the open-loop system is minimum-phase and the
 * Bode stability criterion gives a definite answer.
 */
int bode_is_conclusive(const TransferFuncCoeff *tf,
                       const double *poles, size_t n_poles);

/**
 * Get a human-readable description of the stability verdict.
 */
const char* bode_stability_verdict_string(BodeStabilityVerdict verdict);

/**
 * Print a formatted stability analysis report to stdout.
 */
void bode_stability_report(const BodeStabilityResult *result);

#ifdef __cplusplus
}
#endif

#endif /* BODE_STABILITY_H */
