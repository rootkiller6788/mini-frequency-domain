/**
 * bode_core.h — Bode Plot Core Definitions and Operations
 *
 * Implements the fundamental data structures and frequency response
 * computation for Bode plot generation.
 *
 * Knowledge Coverage:
 *   L1: BodePoint, BodeTrace, BodePlot, FrequencyRange, ComplexNum
 *   L2: Magnitude (dB) and Phase (degrees) response concepts
 *   L3: Complex frequency response, s=jω substitution, dB conversion
 *   L4: Transfer function evaluation via Horner's method
 *   L5: Frequency sweep generation, Bode trace computation
 *
 * Nine-School Coverage:
 *   MIT 6.302 — Frequency response fundamentals
 *   Stanford ENGR105 — Bode plot construction
 *   Caltech CDS 110 — Graphical frequency analysis
 *   ETH 151-0591 — Frequenzkennlinien
 *   Cambridge 3F2 — Bode diagrams
 *
 * References:
 *   Bode, H.W., "Network Analysis and Feedback Amplifier Design" (1945)
 *   Ogata, K., "Modern Control Engineering" (2010), Ch.7
 *   Franklin, G.F., "Feedback Control of Dynamic Systems" (2019), Ch.6
 */

#ifndef BODE_CORE_H
#define BODE_CORE_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Core Data Structures — Definitions
 * ========================================================================== */

/**
 * BodePoint — A single point on a Bode plot.
 *
 * Represents the frequency response G(jω) at one frequency value:
 *   - magnitude in decibels: 20*log10(|G(jω)|)
 *   - phase in degrees: arg(G(jω)) * 180/π
 *
 * Theorem (Bode, 1945):
 *   For a minimum-phase system, the phase response is uniquely determined
 *   by the magnitude response through the Bode gain-phase integral.
 */
typedef struct {
    double freq_rad_s;  /**< Frequency in rad/s (ω) */
    double freq_hz;     /**< Frequency in Hz (f = ω/2π) */
    double mag_db;      /**< Magnitude in dB: 20*log10(|G(jω)|) */
    double mag_linear;  /**< Linear magnitude: |G(jω)| */
    double phase_deg;   /**< Phase in degrees: ∠G(jω) * 180/π */
    double phase_rad;   /**< Phase in radians: arg(G(jω)) */
    double real_part;   /**< Re(G(jω)) */
    double imag_part;   /**< Im(G(jω)) */
} BodePoint;

/**
 * BodeGridStyle — Enumeration for frequency grid spacing strategies.
 *
 * L5 Knowledge: Different grid spacings serve different purposes:
 *   - LOGARITHMIC: Uniform spacing on log scale (standard Bode)
 *   - LINEAR: Uniform linear spacing (for zoomed analysis)
 *   - OCTAVE: One point per octave (factor of 2)
 *   - DECADE: One point per decade (factor of 10)
 *   - ADAPTIVE: Dense near corners, sparse elsewhere
 */
typedef enum {
    BODE_GRID_LOGARITHMIC = 0,
    BODE_GRID_LINEAR      = 1,
    BODE_GRID_OCTAVE      = 2,
    BODE_GRID_DECADE      = 3,
    BODE_GRID_ADAPTIVE    = 4
} BodeGridStyle;

/**
 * FrequencyRange — Defines the frequency interval for Bode analysis.
 *
 * Standard Bode plot convention: ω ∈ [ω_min, ω_max] extending at least
 * one decade below the lowest corner frequency and one decade above
 * the highest corner frequency.
 */
typedef struct {
    double w_min;            /**< Minimum frequency (rad/s) */
    double w_max;            /**< Maximum frequency (rad/s) */
    double w_min_hz;         /**< Minimum frequency (Hz) */
    double w_max_hz;         /**< Maximum frequency (Hz) */
    size_t n_points;         /**< Number of frequency points */
    BodeGridStyle grid_type; /**< Grid spacing strategy */
} FrequencyRange;

/**
 * ComplexNum — Standard complex number representation.
 *
 * Used for transfer function evaluation: G(s) where s=jω.
 * L3: Mathematical structure — complex plane operations.
 */
typedef struct {
    double re;  /**< Real part */
    double im;  /**< Imaginary part */
} ComplexNum;

/**
 * BodeTrace — A complete Bode frequency response trace.
 *
 * Contains arrays of BodePoint indexed by frequency, representing
 * the complete magnitude and phase response of a system over a
 * specified frequency range.
 */
typedef struct {
    BodePoint *points;        /**< Array of BodePoint (owned) */
    size_t n_points;          /**< Number of points in trace */
    size_t capacity;          /**< Allocated capacity */
    FrequencyRange freq_range;/**< Frequency range covered */
    int is_valid;             /**< Validity flag */
} BodeTrace;

/**
 * TransferFuncCoeff — Rational transfer function representation.
 *
 * G(s) = (b_m s^m + b_{m-1} s^{m-1} + ... + b_0) /
 *        (a_n s^n + a_{n-1} s^{n-1} + ... + a_0)
 *
 * where n >= m for proper transfer functions.
 *
 * L1: Transfer function definition — the fundamental object of
 * classical control theory.
 */
typedef struct {
    double *num;       /**< Numerator coefficients (b_m ... b_0), length m+1 */
    double *den;       /**< Denominator coefficients (a_n ... a_0), length n+1 */
    size_t num_order;  /**< Numerator order m (degree) */
    size_t den_order;  /**< Denominator order n (degree) */
    double gain;       /**< Overall gain K (factored out for convenience) */
} TransferFuncCoeff;

/**
 * BodeSlopeSegment — One segment of the asymptotic magnitude approximation.
 *
 * Each segment has a constant slope in dB/decade determined by the
 * excess of poles over zeros in that frequency region.
 *
 * L2: Concept — asymptotic approximation as a piecewise-linear
 *     construction on log-log axes.
 */
typedef struct {
    double w_start;          /**< Start frequency (rad/s) */
    double w_end;            /**< End frequency (rad/s) */
    double slope_db_per_dec; /**< Slope in dB/decade */
    double mag_at_start_db;  /**< Magnitude at segment start (dB) */
    double mag_at_end_db;    /**< Magnitude at segment end (dB) */
} BodeSlopeSegment;

/**
 * BodePlot — The complete Bode plot encompassing magnitude and phase data.
 *
 * Contains both the exact frequency response trace and optionally the
 * asymptotic approximation for magnitude.
 */
typedef struct {
    BodeTrace *magnitude;     /**< Magnitude response trace */
    BodeTrace *phase;         /**< Phase response trace */
    BodeSlopeSegment *asymptotes; /**< Asymptotic segments (optional) */
    size_t n_asymptotes;      /**< Number of asymptote segments */
    TransferFuncCoeff *tf;    /**< Source transfer function (optional) */
    double dc_gain_db;        /**< DC (ω=0) gain in dB */
    double high_freq_slope;   /**< High-frequency asymptotic slope (dB/dec) */
} BodePlot;

/* ==========================================================================
 * L2: Core Concept Operations
 * ========================================================================== */

/**
 * O(1) complex arithmetic operations.
 *
 * These implement the elementary operations on the ComplexNum type,
 * enabling transfer function evaluation in the frequency domain.
 */

/** Complex addition: z = a + b */
ComplexNum complex_add(ComplexNum a, ComplexNum b);

/** Complex subtraction: z = a - b */
ComplexNum complex_sub(ComplexNum a, ComplexNum b);

/** Complex multiplication: z = a * b */
ComplexNum complex_mul(ComplexNum a, ComplexNum b);

/** Complex division: z = a / b (b ≠ 0) */
ComplexNum complex_div(ComplexNum a, ComplexNum b);

/** Complex magnitude: |z| = sqrt(re² + im²) */
double complex_mag(ComplexNum z);

/** Complex argument: arg(z) = atan2(im, re), returns radians */
double complex_arg(ComplexNum z);

/** Complex conjugate: z* = re - j·im */
ComplexNum complex_conj(ComplexNum z);

/** Complex from polar: z = r·e^(j·θ) */
ComplexNum complex_from_polar(double magnitude, double phase_rad);

/** Pure imaginary s = jω (used for frequency response evaluation) */
ComplexNum complex_jomega(double omega);

/* ==========================================================================
 * L3: Mathematical Structure — Frequency Coordinate Transforms
 * ========================================================================== */

/**
 * Convert linear magnitude to decibels.
 *
 * Formula: dB = 20 * log10(|magnitude|)
 *
 * Theorem (Bode, 1945): The dB scale linearizes multiplicative gains:
 *   |G1·G2|_dB = |G1|_dB + |G2|_dB
 *
 * This property makes the asymptotic approximation additive.
 */
double mag_linear_to_db(double mag_linear);

/**
 * Convert decibels to linear magnitude.
 *
 * Formula: |G| = 10^(dB / 20)
 */
double mag_db_to_linear(double mag_db);

/**
 * Convert radians to degrees.
 * Formula: deg = rad * 180 / π
 */
double rad_to_deg(double rad);

/**
 * Convert degrees to radians.
 * Formula: rad = deg * π / 180
 */
double deg_to_rad(double deg);

/**
 * Convert rad/s to Hz.
 * Formula: f = ω / (2π)
 */
double rad_s_to_hz(double rad_s);

/**
 * Convert Hz to rad/s.
 * Formula: ω = 2π * f
 */
double hz_to_rad_s(double hz);

/**
 * Compute log10 of a positive number, with safety.
 * Returns -INFINITY for x <= 0.
 */
double safe_log10(double x);

/**
 * Compute the number of decades between two frequencies.
 *
 * L3: The decade is the fundamental unit of the logarithmic frequency
 *     axis in Bode plots: n_decades = log10(ω_high / ω_low).
 */
double decades_between(double w_low, double w_high);

/* ==========================================================================
 * L5: Computation Methods — Transfer Function Evaluation
 * ========================================================================== */

/**
 * Evaluate a polynomial P(s) = p_n s^n + ... + p_0 at a complex s.
 *
 * Uses Horner's method for O(n) complexity and numerical stability.
 * Polynomial coefficients are stored in ascending order: p[0] = p_0.
 *
 * Algorithm (Horner, 1819):
 *   result = p[n]
 *   for k = n-1 down to 0: result = result * s + p[k]
 *
 * Reference: Higham, N.J., "Accuracy and Stability of Numerical
 *   Algorithms" (2002), §5.
 */
ComplexNum poly_evaluate_complex(const double *coeff, size_t order, ComplexNum s);

/**
 * Evaluate transfer function G(s) = N(s)/D(s) at a complex frequency s.
 *
 * G(s) = (num_gain * (b_m s^m + ... + b_0)) / (a_n s^n + ... + a_0)
 *
 * Returns G(s) as a complex number. Handles D(s)=0 by setting is_valid=0.
 *
 * L5: This is the core computational primitive for all Bode analysis.
 *     O(m + n) complexity via Horner evaluation of numerator and
 *     denominator polynomials.
 */
ComplexNum tf_evaluate_complex(const TransferFuncCoeff *tf, ComplexNum s, int *is_valid);

/**
 * Evaluate transfer function at s = jω (frequency response).
 *
 * This is the most common evaluation mode for Bode plots.
 * G(jω) = N(jω) / D(jω)
 *
 * Returns the complex frequency response at angular frequency ω.
 */
ComplexNum tf_evaluate_freq(const TransferFuncCoeff *tf, double omega, int *is_valid);

/**
 * Compute a single BodePoint from transfer function at frequency ω.
 *
 * Populates all fields: magnitude (dB and linear), phase (deg and rad),
 * real and imaginary parts, frequency (rad/s and Hz).
 *
 * O(m + n) via tf_evaluate_freq.
 */
BodePoint bode_point_from_tf(const TransferFuncCoeff *tf, double omega);

/* ==========================================================================
 * L5: Computation Methods — Frequency Sweep
 * ========================================================================== */

/**
 * Generate a logarithmically-spaced frequency vector.
 *
 * Creates frequencies from ω_min to ω_max with uniform spacing on a
 * logarithmic scale. This is the standard Bode plot frequency vector.
 *
 * ω[i] = ω_min * (ω_max/ω_min)^(i / (n-1))
 *
 * Complexity: O(n)
 */
double* freq_sweep_logspace(double w_min, double w_max, size_t n_points);

/**
 * Generate a linearly-spaced frequency vector.
 *
 * ω[i] = ω_min + i * (ω_max - ω_min) / (n-1)
 *
 * Complexity: O(n)
 */
double* freq_sweep_linspace(double w_min, double w_max, size_t n_points);

/**
 * Generate frequency vector with octave spacing.
 *
 * Each point is a factor of 2 from the previous:
 * ω[i] = ω_min * 2^(i / points_per_octave)
 *
 * Complexity: O(n)
 */
double* freq_sweep_octave(double w_min, double w_max, size_t points_per_octave,
                          size_t *n_points_out);

/**
 * Generate frequency vector with decade spacing.
 *
 * Each point is a factor of 10 from the previous:
 * ω[i] = ω_min * 10^(i / points_per_decade)
 *
 * Complexity: O(n)
 */
double* freq_sweep_decade(double w_min, double w_max, size_t points_per_decade,
                          size_t *n_points_out);

/**
 * Generate a frequency vector using the specified grid style.
 *
 * Dispatches to the appropriate sweep function based on BodeGridStyle.
 * Allocates memory; caller must free.
 */
double* freq_sweep_generate(const FrequencyRange *range, size_t *n_points_out);

/* ==========================================================================
 * L5: Computation Methods — Bode Trace Construction
 * ========================================================================== */

/**
 * Allocate and initialize a BodeTrace.
 *
 * Pre-allocates capacity for n_points BodePoint entries.
 * Returns NULL on allocation failure.
 */
BodeTrace* bode_trace_alloc(size_t n_points);

/**
 * Free a BodeTrace and all owned memory.
 */
void bode_trace_free(BodeTrace *trace);

/**
 * Compute a complete Bode trace from a transfer function over a
 * frequency range.
 *
 * Evaluates G(jω) at each frequency in the sweep and populates
 * a BodeTrace with the results.
 *
 * Complexity: O(N * (m + n)) where N = n_points.
 *
 * L5: This is the primary Bode plot generation algorithm.
 */
int bode_trace_compute(const TransferFuncCoeff *tf, const double *freq_sweep,
                       size_t n_points, BodeTrace *trace);

/**
 * Construct a complete BodePlot from a transfer function.
 *
 * Automatically determines appropriate frequency range (at least two
 * decades beyond corner frequencies) and computes both magnitude and
 * phase traces.
 *
 * Returns NULL on failure.
 *
 * L5: End-to-end Bode plot construction algorithm.
 */
BodePlot* bode_plot_from_tf(const TransferFuncCoeff *tf);

/**
 * Free a BodePlot and all owned memory.
 */
void bode_plot_free(BodePlot *plot);

/**
 * Determine a sensible frequency range for a transfer function.
 *
 * Identifies corner frequencies from poles and zeros, then extends
 * two decades below the smallest and two decades above the largest.
 *
 * L5: Corner frequency detection from polynomial roots.
 */
FrequencyRange bode_suggest_range(const TransferFuncCoeff *tf, size_t points_per_decade);

/* ==========================================================================
 * L1: Transfer Function Construction and Management
 * ========================================================================== */

/**
 * Allocate a transfer function with specified numerator and denominator orders.
 *
 * Sets all coefficients to zero. Caller must set coefficients.
 * Returns NULL on allocation failure.
 */
TransferFuncCoeff* tf_alloc(size_t num_order, size_t den_order);

/**
 * Free a transfer function and all owned coefficient arrays.
 */
void tf_free(TransferFuncCoeff *tf);

/**
 * Set transfer function coefficients from arrays.
 *
 * Copies coefficient data into the pre-allocated tf.
 * num_coeff in descending order: [b_m, ..., b_0]
 * den_coeff in descending order: [a_n, ..., a_0]
 */
int tf_set_coeff(TransferFuncCoeff *tf,
                 const double *num_coeff, size_t num_order,
                 const double *den_coeff, size_t den_order,
                 double gain);

/**
 * Create a transfer function from coefficient arrays.
 *
 * Convenience function: allocates + sets in one call.
 * Returns NULL on failure.
 */
TransferFuncCoeff* tf_create(const double *num_coeff, size_t num_order,
                             const double *den_coeff, size_t den_order,
                             double gain);

/**
 * Get the system type (number of free integrators, i.e., poles at s=0).
 *
 * The system type determines the steady-state error characteristics:
 *   Type 0: no integrator — finite steady-state error to step
 *   Type 1: one integrator — zero steady-state error to step
 *   Type 2: two integrators — zero error to step and ramp
 *
 * L2: Core concept — system type from pole-zero structure.
 */
int tf_system_type(const TransferFuncCoeff *tf);

/**
 * Get the relative degree (pole excess) of a transfer function.
 *
 * relative_degree = den_order - num_order
 *
 * Determines the high-frequency roll-off rate: -20*(relative_degree) dB/decade.
 *
 * L2: Core concept — relative degree and high-frequency asymptote.
 */
int tf_relative_degree(const TransferFuncCoeff *tf);

/**
 * Compute the DC gain (s=0) of a transfer function.
 *
 * G(0) = b_0 / a_0 * gain
 *
 * For type ≥ 1 systems, DC gain is infinite (returns INFINITY).
 *
 * L2: DC gain — the steady-state amplification for constant inputs.
 */
double tf_dc_gain(const TransferFuncCoeff *tf);

#ifdef __cplusplus
}
#endif

#endif /* BODE_CORE_H */
