/**
 * bode_asymptotic.h — Asymptotic Bode Plot Approximation
 *
 * Implements the piecewise-linear asymptotic magnitude approximation and
 * the composite phase approximation for Bode plots.
 *
 * Knowledge Coverage:
 *   L1: AsymptoteCorner, AsymptoticMagnitude, AsymptoticPhase
 *   L2: Asymptotic approximation concept — piecewise-linear on log-log
 *   L3: Additive property on dB scale, log-frequency decomposition
 *   L4: Bode's first theorem — each factor adds its own asymptote
 *   L5: Corner frequency detection, slope construction, phase template
 *
 * Nine-School Coverage:
 *   MIT 6.302 — Bode asymptote construction for hand analysis
 *   Stanford ENGR105 — Asymptotic sketching techniques
 *   Berkeley ME132 — Frequency response decomposition
 *   ETH 151-0591 — Knickfrequenzen und Asymptoten
 *   Cambridge 3F2 — Bode plot construction
 *   清华 自动控制原理 — 伯德图渐近线绘制
 *
 * Theorem (Bode's Superposition Principle, 1945):
 *   The asymptotic magnitude plot of a cascade G(s) = G1(s)·G2(s)...Gn(s)
 *   is the sum of the individual asymptotic magnitude plots in dB:
 *     |G(jω)|_dB,asymp = Σ|Gk(jω)|_dB,asymp
 *
 *   This follows directly from the logarithmic property:
 *     20*log10(|G1·G2|) = 20*log10(|G1|) + 20*log10(|G2|)
 *
 * Theorem (Asymptotic Phase, Bode 1945):
 *   For a minimum-phase factor (1 + s/ω0)^{±1}, the phase asymptote
 *   is approximated by: 0° for ω << ω0, ±45° at ω = ω0, ±90° for ω >> ω0.
 *   The transition spans approximately two decades (ω0/10 to 10ω0).
 *
 * References:
 *   Bode, H.W., "Network Analysis and Feedback Amplifier Design" (1945), Ch.14
 *   Ogata, K., "Modern Control Engineering" (2010), §7.3
 *   Franklin, G.F., Powell, J.D., Emami-Naeini, A., "Feedback Control" (2019), §6.1
 */

#ifndef BODE_ASYMPTOTIC_H
#define BODE_ASYMPTOTIC_H

#include "bode_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Asymptotic Data Structures
 * ========================================================================== */

/**
 * AsymptoteFactorType — Classification of elementary factors.
 *
 * L1: Each transfer function can be factored into elementary terms,
 * each contributing a known asymptotic shape. This factorization
 * is the foundation of Bode's hand-sketching method.
 *
 * Bode (1945) identified six elementary factor types:
 */
typedef enum {
    FACTOR_GAIN_K       = 0,  /**< Constant gain: K */
    FACTOR_S             = 1,  /**< Free differentiator/integrator: s^{±n} */
    FACTOR_REAL_ZERO     = 2,  /**< First-order zero: (1 + s/ωz) */
    FACTOR_REAL_POLE     = 3,  /**< First-order pole: 1/(1 + s/ωp) */
    FACTOR_COMPLEX_ZERO  = 4,  /**< Second-order zero: (1 + 2ζ s/ωn + s²/ωn²) */
    FACTOR_COMPLEX_POLE  = 5,  /**< Second-order pole: 1/(1 + 2ζ s/ωn + s²/ωn²) */
    FACTOR_TIME_DELAY    = 6   /**< Pure delay: e^{-sT} */
} AsymptoteFactorType;

/**
 * AsymptoteFactor — One elementary factor in the Bode decomposition.
 *
 * L1 Definition: A transfer function G(s) can be decomposed as
 *   G(s) = K · Π (1 + s/ωz_i) · Π 1/(1 + s/ωp_j) · Π (1 + 2ζ_k s/ωn_k + s²/ωn_k²)...
 *
 * Each factor contributes independently to the magnitude (additive in dB)
 * and phase (additive in degrees) asymptotic plots.
 */
typedef struct {
    AsymptoteFactorType type;   /**< Type of this elementary factor */
    double corner_freq;         /**< Corner/break frequency ω0 (rad/s) */
    double damping;             /**< Damping ratio ζ (for complex factors) */
    int multiplicity;           /**< Multiplicity n (e.g., s² has multiplicity 2) */
    double gain_db;             /**< Gain contribution in dB (for K factor) */
    double delay_seconds;       /**< Time delay T in seconds */
} AsymptoteFactor;

/**
 * AsymptoticCorner — A single corner (break) point on the asymptotic plot.
 *
 * At each corner frequency ωc, the slope of the magnitude asymptote
 * changes by ±20 dB/dec per multiplicity (for real factors) or
 * ±40 dB/dec per multiplicity (for complex factors at low damping).
 */
typedef struct {
    double freq_rad_s;           /**< Corner frequency ωc (rad/s) */
    double freq_log10;           /**< log10(ωc) */
    double slope_change_db_dec;  /**< Slope change at this corner */
    AsymptoteFactorType src_type;/**< Which factor caused this corner */
    double mag_at_corner_db;     /**< Asymptotic magnitude at ωc (dB) */
    double damping;              /**< Damping if complex factor */
    int multiplicity;            /**< Multiplicity of the factor */
} AsymptoticCorner;

/**
 * AsymptoticMagnitude — Complete asymptotic magnitude decomposition.
 *
 * Contains the factored representation and the resulting piecewise-linear
 * magnitude plot as a sequence of slope segments.
 */
typedef struct {
    AsymptoteFactor *factors;     /**< Array of elementary factors */
    size_t n_factors;             /**< Number of factors */
    AsymptoticCorner *corners;    /**< Sorted corner points */
    size_t n_corners;             /**< Number of corners */
    BodeSlopeSegment *segments;   /**< Resulting slope segments */
    size_t n_segments;            /**< Number of segments */
} AsymptoticMagnitude;

/**
 * AsymptoticPhase — Phase approximation for each factor.
 *
 * The standard straight-line phase approximation uses three segments:
 *   ω < ω0/10:  0° (or final asymptotic value for integrators)
 *   ω0/10 ≤ ω ≤ 10ω0:  ±45° * multiplicity / decade (linear in log ω)
 *   ω > 10ω0:  ±90° * multiplicity (asymptotic value)
 *
 * L5: This is the classical hand-construction phase template.
 */
typedef struct {
    double *freq;                /**< Frequency array */
    double *phase_deg;           /**< Composite phase approximation */
    size_t n_points;             /**< Number of points */
} AsymptoticPhase;

/**
 * AsymptoticBode — Combined asymptotic magnitude + phase plot.
 *
 * Represents the complete Bode asymptotic approximation — the classical
 * hand-sketching tool used for preliminary control design.
 */
typedef struct {
    AsymptoticMagnitude *mag;    /**< Asymptotic magnitude */
    AsymptoticPhase *phase;      /**< Asymptotic phase */
    TransferFuncCoeff *tf;       /**< Source transfer function */
} AsymptoticBode;

/* ==========================================================================
 * L2: Factor Construction and Analysis
 * ========================================================================== */

/**
 * Create a gain factor: K.
 *
 * Contributes 20*log10(K) dB constant to magnitude, 0° to phase.
 */
AsymptoteFactor factor_gain(double K);

/**
 * Create a free integrator factor: 1/s^n (n ≥ 1).
 *
 * Contributes -20n dB/decade slope through the origin,
 * phase = -90°·n at all frequencies.
 *
 * For a differentiator s^n, use n < 0.
 */
AsymptoteFactor factor_free_integrator(int n);

/**
 * Create a first-order zero factor: (1 + s/ω_z).
 *
 * Below ω_z: 0 dB slope contribution.
 * Above ω_z: +20 dB/decade slope contribution per multiplicity.
 * Phase: 0°→+45° at ω_z→+90° asymptotically.
 */
AsymptoteFactor factor_real_zero(double w_z, int multiplicity);

/**
 * Create a first-order pole factor: 1/(1 + s/ω_p).
 *
 * Below ω_p: 0 dB slope contribution.
 * Above ω_p: -20 dB/decade slope contribution per multiplicity.
 * Phase: 0°→-45° at ω_p→-90° asymptotically.
 */
AsymptoteFactor factor_real_pole(double w_p, int multiplicity);

/**
 * Create a complex zero pair: (1 + 2ζs/ωn + s²/ωn²).
 *
 * Below ωn: 0 dB slope contribution.
 * Above ωn: +40 dB/decade slope contribution.
 * Phase: 0°→+90° at ωn→+180° asymptotically.
 *
 * For ζ < 0.707, exhibits resonant peaking near ωn.
 */
AsymptoteFactor factor_complex_zero(double wn, double zeta, int multiplicity);

/**
 * Create a complex pole pair: 1/(1 + 2ζs/ωn + s²/ωn²).
 *
 * Below ωn: 0 dB slope contribution.
 * Above ωn: -40 dB/decade slope contribution.
 * Phase: 0°→-90° at ωn→-180° asymptotically.
 *
 * For ζ < 0.707, exhibits resonant dip (anti-resonance).
 */
AsymptoteFactor factor_complex_pole(double wn, double zeta, int multiplicity);

/**
 * Create a time delay factor: e^{-sT}.
 *
 * Magnitude: |e^{-jωT}| = 1 → 0 dB at all frequencies.
 * Phase: ∠e^{-jωT} = -ωT radians = -57.3·ωT degrees.
 *
 * Note: Time delay affects phase only, not magnitude.
 */
AsymptoteFactor factor_time_delay(double T_seconds);

/**
 * Compute the slope contribution of a single factor at a given frequency ω.
 *
 * Returns the slope in dB/decade that this factor contributes
 * at frequency ω (based on whether ω is well below or above the corner).
 *
 * L5: Slope contribution evaluation.
 */
double factor_slope_contribution(const AsymptoteFactor *factor, double omega);

/**
 * Compute the phase contribution of a single factor at a given frequency ω.
 *
 * Uses the exact phase formula (not asymptotic approximation):
 *   For real zero at ωz: atan(ω/ωz)
 *   For real pole at ωp: -atan(ω/ωp)
 *   For complex: appropriate arctan expression
 *
 * L5: Exact individual phase computation.
 */
double factor_phase_contribution(const AsymptoteFactor *factor, double omega);

/**
 * Compute the magnitude contribution of a single factor at frequency ω
 * in the asymptotic (piecewise-linear) sense.
 *
 * For ω << ωc: 0 dB contribution
 * For ω >> ωc: ±20 dB/dec·multiplicity contribution
 *
 * L5: Asymptotic magnitude of a single factor.
 */
double factor_asymp_mag_contribution(const AsymptoteFactor *factor, double omega);

/* ==========================================================================
 * L4: Bode's Theorems — Decomposition and Construction
 * ========================================================================== */

/**
 * Factorize a rational transfer function into elementary Bode factors.
 *
 * Algorithm:
 *   1. Extract overall gain K
 *   2. For each pole/zero, classify as real or complex
 *   3. Sort factors by corner frequency
 *
 * Theorem (Bode, 1945, §14.2):
 *   Any rational minimum-phase transfer function can be uniquely
 *   decomposed into a product of elementary factors of the six types.
 *
 * Complexity: O(n²) for root classification (could use polynomial
 *   root-finding, but here we factor by known corner frequencies).
 *
 * L4: Bode decomposition theorem — implementation.
 */
AsymptoticMagnitude* asymptotic_decompose(const TransferFuncCoeff *tf,
                                          const double *zeros, size_t n_zeros,
                                          const double *poles, size_t n_poles);

/**
 * Compute the asymptotic magnitude at a given frequency from the
 * complete set of elementary factors.
 *
 * Sums the dB contributions of all factors at frequency ω.
 *
 * L5: Composite asymptotic magnitude computation — O(n_factors).
 */
double asymptotic_magnitude_at(const AsymptoticMagnitude *asymp, double omega);

/**
 * Build the piecewise-linear magnitude segments from corner data.
 *
 * Sorts corners by frequency and constructs segments between them.
 * The resulting segment array represents the complete asymptotic
 * magnitude plot.
 *
 * L5: Segment construction algorithm — O(n log n).
 */
int asymptotic_build_segments(AsymptoticMagnitude *asymp, double w_min, double w_max);

/**
 * Compute the asymptotic phase at each frequency in a sweep.
 *
 * Uses the straight-line phase approximation:
 *   For each factor, phase changes linearly in log10(ω) from
 *   0.1ωc to 10ωc for real factors, or from 0.1ωn to 10ωn for complex.
 *
 * L5: Asymptotic phase sweep — O(N · n_factors).
 */
AsymptoticPhase* asymptotic_phase_sweep(const AsymptoticMagnitude *asymp,
                                        const double *freq_sweep, size_t n_points);

/**
 * Construct a complete AsymptoticBode from a factored transfer function.
 *
 * L5: End-to-end asymptotic Bode plot construction.
 */
AsymptoticBode* asymptotic_bode_build(const TransferFuncCoeff *tf,
                                      const double *zeros, size_t n_zeros,
                                      const double *poles, size_t n_poles,
                                      const double *freq_sweep, size_t n_points);

/**
 * Free an AsymptoticBode and all owned memory.
 */
void asymptotic_bode_free(AsymptoticBode *abode);

/**
 * Free an AsymptoticMagnitude and all owned memory.
 */
void asymptotic_magnitude_free(AsymptoticMagnitude *asymp);

/**
 * Free an AsymptoticPhase and all owned memory.
 */
void asymptotic_phase_free(AsymptoticPhase *phase);

/* ==========================================================================
 * L5: Corner Frequency Detection and Slope Analysis
 * ========================================================================== */

/**
 * Extract corner frequencies from a sorted list of poles and zeros.
 *
 * A corner frequency is any positive real pole or zero frequency.
 * For complex pairs, the natural frequency ωn is the corner.
 *
 * Returns a sorted array of corner frequencies.
 *
 * caller must free the returned array.
 */
double* extract_corner_frequencies(const double *poles, size_t n_poles,
                                   const double *zeros, size_t n_zeros,
                                   size_t *n_corners_out);

/**
 * Compute the asymptotic slope in dB/decade at a given frequency.
 *
 * Slope is determined by counting the net number of poles vs zeros
 * whose corner frequencies are below ω.
 *
 * Formula: slope = -20 · (poles_below - zeros_below) - 20 · type
 *
 * L5: Asymptotic slope computation — O(n_corners).
 */
double asymptotic_slope_at(const AsymptoticMagnitude *asymp, double omega);

/**
 * Determine the low-frequency asymptote slope.
 *
 * For a Type-N system: slope = -20N dB/decade.
 * Characterizes the system's steady-state error behavior.
 *
 * L2: The low-frequency asymptote reveals the system type.
 */
double low_freq_asymptote_slope(const AsymptoticMagnitude *asymp);

/**
 * Determine the high-frequency asymptote slope.
 *
 * slope = -20 * (n_poles - n_zeros) dB/decade.
 * This is the ultimate roll-off rate.
 *
 * L2: High-frequency roll-off and its relation to relative degree.
 */
double high_freq_asymptote_slope(const AsymptoticMagnitude *asymp);

/* ==========================================================================
 * L5: Exact-to-Asymptotic Comparison
 * ========================================================================== */

/**
 * Compute the maximum deviation between exact and asymptotic magnitude.
 *
 * Returns the maximum absolute difference in dB over the frequency sweep.
 * Useful for verifying that the asymptotic approximation is within
 * acceptable error bounds (typically < 3 dB except near corners).
 *
 * L5: Error analysis for asymptotic methods.
 */
double asymptotic_max_error(const BodeTrace *exact_mag,
                            const AsymptoticMagnitude *asymp,
                            const double *freq, size_t n_points);

#ifdef __cplusplus
}
#endif

#endif /* BODE_ASYMPTOTIC_H */
