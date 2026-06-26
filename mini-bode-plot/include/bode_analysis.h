/**
 * bode_analysis.h — Bode Plot Analysis Metrics
 *
 * Extracts quantitative metrics from Bode plots: bandwidth, resonance peaks,
 * roll-off rates, crossover frequencies, and system characterization.
 *
 * Knowledge Coverage:
 *   L1: BandwidthMetrics, ResonanceInfo, CrossoverPoint, RolloffAnalysis
 *   L2: Bandwidth as frequency-domain performance measure
 *   L3: -3 dB point, logarithmic interpolation
 *   L4: Waterbed effect (Bode integral), gain-bandwidth tradeoff
 *   L5: Bandwidth detection, peak finding, roll-off estimation
 *
 * Nine-School Coverage:
 *   MIT 6.302 — Bandwidth and time-response relationship
 *   Stanford ENGR105 — Frequency-domain metrics
 *   Caltech CDS 110 — Crossover frequency interpretation
 *   ETH 151-0591 — Durchtrittsfrequenz, Bandbreite
 *   Cambridge 3F2 — Frequency response metrics
 *
 * References:
 *   Bode, H.W. (1945), Ch.18 — Gain-phase relations
 *   Åström, K.J., Murray, R.M., "Feedback Systems" (2008), Ch.9
 *   Skogestad, S., Postlethwaite, I., "Multivariable Feedback Control" (2005), §2.4
 */

#ifndef BODE_ANALYSIS_H
#define BODE_ANALYSIS_H

#include "bode_core.h"
#include "bode_asymptotic.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Analysis Data Structures
 * ========================================================================== */

/**
 * BandwidthMetrics — Frequency-domain bandwidth characterization.
 *
 * L1 Definition:
 *   ω_bw = the frequency at which |G(jω)| drops 3 dB below its
 *   low-frequency (DC or passband) value.
 *
 * In closed-loop: The bandwidth is the frequency where |T(jω)| = -3 dB.
 * Bandwidth correlates with speed of response: ω_bw ≈ 1.8 / t_rise.
 *
 * For systems with resonance: ω_bw may be redefined relative to peak.
 */
typedef struct {
    double w_bw_rad_s;       /**< -3 dB bandwidth (rad/s) */
    double f_bw_hz;          /**< -3 dB bandwidth (Hz) */
    double mag_at_bw_db;     /**< Magnitude at bandwidth (≈ -3 dB) */
    double dc_gain_db;       /**< Reference DC/passband gain (dB) */
    double mag_threshold_db; /**< Threshold used (typ. -3 dB) */
    int is_found;            /**< 1 if bandwidth successfully detected */
} BandwidthMetrics;

/**
 * ResonanceInfo — Resonance peak or dip characterization.
 *
 * L1: A resonance occurs when |G(jω)| attains a local maximum > 0 dB
 * (in closed-loop) or > passband value. Characterized by:
 *   - M_r: resonant peak magnitude (dB above passband)
 *   - ω_r: resonant frequency
 *   - Q: quality factor ≈ M_r (linear)
 *
 * For second-order systems: M_r = 1/(2ζ√(1-ζ²)) for ζ < 0.707.
 */
typedef struct {
    double w_r_rad_s;       /**< Resonant frequency (rad/s) */
    double M_r_db;          /**< Resonant peak magnitude (dB) */
    double M_r_linear;      /**< Resonant peak (linear scale) */
    double damping_est;     /**< Estimated damping ratio ζ */
    double Q_factor;        /**< Quality factor Q */
    int is_resonant;        /**< 1 if resonance detected */
    int is_anti_resonant;   /**< 1 if anti-resonance (dip) detected */
} ResonanceInfo;

/**
 * CrossoverPoint — Multiple crossover types on the Bode plot.
 *
 * L2: Crossover frequencies are key design parameters:
 *   - Gain crossover ω_gc: where |G|_dB = 0 dB (unity gain)
 *   - Phase crossover ω_pc: where ∠G = -180° (or ±180°)
 *   - These two define stability margins (Gain Margin, Phase Margin)
 */
typedef struct {
    double w_gain_crossover;  /**< Gain crossover ω_gc where |G|=1 (0 dB) */
    double w_phase_crossover; /**< Phase crossover ω_pc where ∠G = -180° */
    double gain_margin_db;    /**< Gain margin: -|G(jω_pc)|_dB */
    double phase_margin_deg;  /**< Phase margin: 180° + ∠G(jω_gc) */
    int gc_found;             /**< 1 if gain crossover found */
    int pc_found;             /**< 1 if phase crossover found */
} CrossoverPoint;

/**
 * RolloffAnalysis — High-frequency roll-off characterization.
 *
 * L2: The roll-off rate determines noise rejection and the system's
 * ability to attenuate high-frequency disturbances.
 *
 * For classical control: -20(n-m) dB/decade ultimate roll-off.
 */
typedef struct {
    double rolloff_db_per_dec; /**< Measured roll-off rate (dB/decade) */
    double rolloff_db_per_oct; /**< Measured roll-off rate (dB/octave) */
    double w_range_start;      /**< Start of roll-off measurement band */
    double w_range_end;        /**< End of roll-off measurement band */
    double r_squared;          /**< Linearity of roll-off (1.0 = perfect) */
    int is_linear_rolloff;     /**< 1 if region shows linear roll-off */
} RolloffAnalysis;

/**
 * BodePerformance — Complete frequency-domain performance summary.
 *
 * Aggregates all Bode-plot-derived performance metrics for a system.
 *
 * L6: This is the standard performance characterization for any
 *     classical control system.
 */
typedef struct {
    BandwidthMetrics bandwidth;   /**< Bandwidth characterization */
    ResonanceInfo resonance;      /**< Resonance detection */
    CrossoverPoint crossover;     /**< Stability crossover frequencies */
    RolloffAnalysis rolloff;      /**< High-frequency roll-off */
    double dc_gain_db;            /**< DC (static) gain */
    int system_type;              /**< Number of free integrators */
    int relative_degree;          /**< Pole excess (n - m) */
    double phase_at_dc_deg;       /**< Phase at ω→0 */
} BodePerformance;

/* ==========================================================================
 * L5: Bandwidth Detection
 * ========================================================================== */

/**
 * Find the -3 dB bandwidth from a magnitude trace.
 *
 * Searches for the frequency at which the magnitude has dropped by
 * threshold_dB from the reference level (typically the DC gain).
 *
 * Uses logarithmic interpolation between measured points for accuracy.
 *
 * Algorithm:
 *   1. Determine reference level (DC or passband maximum)
 *   2. Find crossing of (reference - threshold_dB)
 *   3. Logarithmically interpolate between bracketing points
 *
 * Complexity: O(n_points)
 */
BandwidthMetrics bode_find_bandwidth(const BodeTrace *mag_trace, double threshold_db);

/**
 * Find the passband reference level for bandwidth computation.
 *
 * For low-pass systems: the DC gain.
 * For band-pass systems: the maximum gain in the passband.
 *
 * L5: Passband reference determination.
 */
double bode_find_passband_reference(const BodeTrace *mag_trace);

/* ==========================================================================
 * L5: Resonance Peak Detection
 * ========================================================================== */

/**
 * Detect resonance peaks in a magnitude trace.
 *
 * Searches for local maxima that exceed the passband reference by
 * at least min_peak_db. For second-order-like peaks, estimates the
 * equivalent damping ratio.
 *
 * Algorithm:
 *   1. Compute passband reference
 *   2. Find all local maxima in smoothed magnitude data
 *   3. Select the maximum that exceeds threshold
 *   4. Estimate ζ from M_r using: ζ = √((1-√(1-1/M_r²))/2)
 *
 * Complexity: O(n_points)
 *
 * L5: Resonance detection and damping estimation algorithm.
 */
ResonanceInfo bode_find_resonance(const BodeTrace *mag_trace, double min_peak_db);

/**
 * Estimate damping ratio from resonant peak magnitude.
 *
 * For a standard second-order system: M_r = 1/(2ζ√(1-ζ²))
 *
 * Inverse formula (valid for M_r > 1, ζ < 0.707):
 *   ζ = √((1 - √(1 - 1/M_r²))/2)
 *
 * L4: Damping estimation from frequency response — a fundamental
 *     relationship in classical control.
 */
double damping_from_resonance_peak(double M_r_linear);

/**
 * Estimate damping ratio from phase margin.
 *
 * For second-order dominant systems: ζ ≈ PM_deg / 100
 *
 * (Approximate rule: ζ ≈ 0.01 × PM_deg, valid for PM < 60°)
 *
 * L4: Phase margin to damping ratio mapping — approximate but useful.
 */
double damping_from_phase_margin(double phase_margin_deg);

/* ==========================================================================
 * L5: Crossover and Margin Detection
 * ========================================================================== */

/**
 * Find gain and phase crossover frequencies and stability margins.
 *
 * Scans the Bode magnitude trace for |G| = 0 dB (gain crossover) and
 * the phase trace for ∠G = -180° (phase crossover).
 *
 * Algorithm:
 *   1. For gain crossover: find ω where magnitude crosses 0 dB
 *      (logarithmic interpolation between points)
 *   2. For phase crossover: find ω where phase crosses -180°
 *   3. Compute gain margin = -|G(jω_pc)|_dB
 *   4. Compute phase margin = 180° + ∠G(jω_gc)
 *
 * Complexity: O(n_points)
 *
 * L4: Stability margins from Bode plot — Nyquist's frequency-domain
 *     stability analysis applied to the Bode representation.
 */
CrossoverPoint bode_find_crossovers(const BodeTrace *mag_trace,
                                    const BodeTrace *phase_trace);

/**
 * Compute gain margin from a Bode trace.
 *
 * GM = -20*log10(|G(jω_pc)|) where ∠G(jω_pc) = -180°
 *
 * Positive GM in dB indicates stability for minimum-phase systems.
 */
double bode_gain_margin(const BodeTrace *mag_trace, const BodeTrace *phase_trace);

/**
 * Compute phase margin from a Bode trace.
 *
 * PM = 180° + ∠G(jω_gc) where |G(jω_gc)| = 1 (0 dB)
 *
 * Positive PM in degrees indicates stability for minimum-phase systems.
 */
double bode_phase_margin(const BodeTrace *mag_trace, const BodeTrace *phase_trace);

/* ==========================================================================
 * L5: Roll-off Analysis
 * ========================================================================== */

/**
 * Analyze the high-frequency roll-off region of a Bode magnitude trace.
 *
 * Identifies the frequency band where the magnitude decays linearly
 * (in dB vs log ω) and estimates the roll-off rate via linear regression.
 *
 * Roll-off rate = -20 · (n_poles - n_zeros) dB/decade = -20 · relative_degree.
 *
 * L5: Roll-off detection via linear regression on dB/log10(ω) data.
 */
RolloffAnalysis bode_analyze_rolloff(const BodeTrace *mag_trace,
                                     double w_range_start, double w_range_end);

/**
 * Estimate the relative degree from the measured roll-off rate.
 *
 * relative_degree ≈ |rolloff_dB_dec| / 20
 *
 * Useful for system identification from Bode data.
 */
int estimate_relative_degree_from_rolloff(double rolloff_db_per_dec);

/* ==========================================================================
 * L5: Complete Performance Analysis
 * ========================================================================== */

/**
 * Compute the complete frequency-domain performance summary.
 *
 * Aggregates all Bode-derived metrics into a single BodePerformance struct:
 *   - Bandwidth (3 dB point)
 *   - Resonance detection and damping estimation
 *   - Stability margins (GM, PM)
 *   - Roll-off analysis
 *   - DC gain, system type, relative degree
 *
 * L6: This is the standard system characterization workflow for
 *     classical control analysis.
 *
 * Complexity: O(4·n_points)
 */
BodePerformance bode_compute_performance(const BodePlot *plot,
                                         const TransferFuncCoeff *tf);

/**
 * Print a formatted BodePerformance report to stdout.
 *
 * L6: Human-readable performance summary for analysis workflows.
 */
void bode_performance_report(const BodePerformance *perf);

/* ==========================================================================
 * L5: Frequency-Domain Interpolation
 * ========================================================================== */

/**
 * Logarithmically interpolate the magnitude at a target frequency.
 *
 * Uses log-log linear interpolation between the two nearest measured
 * points in the Bode trace.
 *
 * L5: Interpolation for accurate crossover/margin determination.
 */
double bode_interpolate_mag(const BodeTrace *trace, double w_target);

/**
 * Logarithmically interpolate the phase at a target frequency.
 *
 * L5: Phase interpolation at non-measured frequencies.
 */
double bode_interpolate_phase(const BodeTrace *trace, double w_target);

/**
 * Find the frequency at which the magnitude crosses a target value (dB).
 *
 * Returns the frequency (via log interpolation) where |G| = target_db.
 * Used for crossover and bandwidth determination.
 *
 * L5: Threshold crossing detection algorithm.
 */
double bode_find_mag_crossing(const BodeTrace *trace, double target_db, int *found);

/**
 * Find the frequency at which the phase crosses a target value (deg).
 *
 * L5: Phase crossing detection for stability analysis.
 */
double bode_find_phase_crossing(const BodeTrace *trace, double target_deg, int *found);

#ifdef __cplusplus
}
#endif

#endif /* BODE_ANALYSIS_H */
