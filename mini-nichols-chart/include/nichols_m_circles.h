/**
 * nichols_m_circles.h — M-Circles: Constant Closed-Loop Magnitude Contours
 *
 * M-circles are loci of constant closed-loop magnitude |T(jω)| = M
 * in the open-loop Nichols plane (|L|_dB, ∠L_deg).
 *
 * L1 Definition:
 *   For a given M > 0, the set of open-loop points L = x+jy satisfying
 *   |T| = |L/(1+L)| = M forms a circle in the complex L-plane.
 *
 * L4 Theorem (M-circle equation):
 *   From |L/(1+L)| = M:
 *     M^2 = (x^2 + y^2) / ((1+x)^2 + y^2)
 *   Rearranging yields (for M ≠ 1):
 *     (x - x_c)^2 + y^2 = r^2
 *   where center x_c = -M^2/(M^2-1), radius r = |M/(M^2-1)|.
 *   For M = 1: x = -1/2 (vertical line).
 *
 * In Nichols coordinates (dB, degrees):
 *   The contour is obtained by varying phase, computing |L| from the
 *   M-circle equation, and converting to dB:
 *     |L| = sqrt((M^2*(2x+1) - x^2) / (M^2 - 1))  [for each x]
 *
 * L2 Concept:
 *   M-circles reveal closed-loop resonance: the peak M value
 *   determines overshoot. A Nichols curve tangent to M = +3 dB
 *   corresponds to Mp ≈ 1.4 (41% overshoot).
 *
 * L3 Math Structure:
 *   The M-circle family forms a coaxial system of circles.
 *   M < 1: circles center on positive real axis (|T| < 1, attenuation)
 *   M > 1: circles center on negative real axis (|T| > 1, amplification)
 *   M = 1: degenerate line at Re(L) = -1/2
 *   M → ∞: circle shrinks to point (-1, 0) — the critical point
 *
 * Reference:
 *   - Nichols (1947), "Frequency Response Methods"
 *   - Ogata (2010), Modern Control Engineering, Sec. 8-5
 *   - Franklin et al. (2019), Feedback Control, Sec. 6.4
 *
 * Course Mapping:
 *   - MIT 6.302: M-circles for resonance peak determination
 *   - Stanford ENGR105: constant-M loci design
 *   - Caltech CDS 110: Nichols chart analysis
 *   - Cambridge 3F2: M and N circle interpretation
 *
 * Knowledge Levels:
 *   L1: M-circle definition and parameters
 *   L2: Resonance peak and overshoot prediction
 *   L3: Circle geometry, coaxial system
 *   L4: M-circle derivation from |L/(1+L)|=M
 *   L5: M-circle computation algorithms
 */

#ifndef NICHOLS_M_CIRCLES_H
#define NICHOLS_M_CIRCLES_H

#include "nichols_chart.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ────────────────────────────────────────────────────────────────── */
/* L1: M-Circle Parameters                                             */
/* ────────────────────────────────────────────────────────────────── */

/** Standard M-circle levels in dB, commonly used in Nichols charts */
#define NICHOLS_M_LEVELS_COUNT 11

/**
 * struct MCircle — An M-circle: constant closed-loop magnitude contour.
 *
 * L1 Definition:
 *   An M-circle is the set of open-loop complex values L such that
 *   |T| = |L/(1+L)| = M.
 *
 *   - m_db: M in decibels, M_db = 20*log10(M)
 *   - m_linear: M in linear scale
 *   - center_x: x-coordinate of circle center, = -M²/(M²-1) for M≠1
 *   - radius: circle radius, = |M/(M²-1)| for M≠1
 *   - is_degenerate: 1 if M=1 (degenerate line), 0 otherwise
 */
typedef struct {
    double m_db;
    double m_linear;
    double center_x;
    double radius;
    int    is_degenerate;
} MCircle;

/**
 * Determine if an M-value corresponds to amplification or attenuation.
 * M > 1 (0 dB): amplification region, T amplifies input
 * M < 1 (0 dB): attenuation region, T attenuates input
 * M = 1 (0 dB): unity closed-loop gain
 */
typedef enum {
    NICHOLS_ATTENUATION,  /**< M < 1, |T| < 1 (0 dB) */
    NICHOLS_UNITY,        /**< M = 1, |T| = 1 (0 dB) */
    NICHOLS_AMPLIFICATION /**< M > 1, |T| > 1 (0 dB) */
} NicholsRegionType;

/* ────────────────────────────────────────────────────────────────── */
/* L4: M-Circle Equation and Properties                                */
/* ────────────────────────────────────────────────────────────────── */

/**
 * Compute the M-circle parameters (center, radius) from M in dB.
 *
 * L4 Derivation:
 *   |L/(1+L)| = m, where m = 10^(m_db/20)
 *   => m²((1+x)²+y²) = x²+y²
 *   => (m²-1)x² + 2m²x + (m²-1)y² + m² = 0
 *   => x² + 2(m²/(m²-1))x + y² + m²/(m²-1) = 0   [m≠1]
 *   => (x + m²/(m²-1))² + y² = m²/(m²-1)²
 *   => center = (-m²/(m²-1), 0), radius = |m/(m²-1)|
 *
 * For m = 1: 2x + 1 = 0 => x = -1/2 (vertical line)
 *
 * Complexity: O(1)
 */
MCircle mcircle_compute(double m_db);

/**
 * For a given open-loop real part x (Re(L)), compute |L| such that
 * the point (x, y) lies on the M-circle defined by m_db.
 *
 * |L|² = (m²(2x+1) - x²) / (m²-1)   for m≠1
 * |L|² = x² + (x+1)²                for m=1 (from M-circle degeneracy)
 *
 * Returns -1.0 if no real solution exists (point cannot lie on circle).
 *
 * Complexity: O(1)
 */
double mcircle_magnitude_at_real_part(double m_db, double x);

/**
 * Determine the Nichols region for a given M value.
 * Complexity: O(1)
 */
NicholsRegionType mcircle_region(double m_db);

/**
 * Compute the open-loop magnitude in dB at which the M-circle
 * intersects the Nichols phase axis for a given closed-loop M.
 *
 * For a given phase φ, the open-loop |L| that yields |T|=M is:
 *   |L|² = (M²(2|L|cosφ + 1) - |L|²cos²φ) / (M²-1)
 * Solving for |L|...
 *
 * Returns -1 if no intersection.
 * Complexity: O(1)
 */
double mcircle_mag_at_phase(double m_db, double phase_rad);

/* ────────────────────────────────────────────────────────────────── */
/* L5: M-Circle Generation and Analysis                                */
/* ────────────────────────────────────────────────────────────────── */

/**
 * Generate a set of standard M-circle levels in dB for plotting.
 * Writes `nlevels` values into the `levels` array.
 * Standard set: -12, -6, -3, -1, 0, 1, 3, 6, 9, 12, 18 dB
 * Complexity: O(nlevels)
 */
size_t mcircle_standard_levels(double *levels, size_t nlevels);

/**
 * Trace an M-circle contour in Nichols coordinates.
 *
 * Generates (phase, mag_db) pairs that satisfy |L/(1+L)| = m_db.
 * Sweeps open-loop phase and computes the corresponding magnitude.
 *
 * @param m_db       Closed-loop magnitude in dB
 * @param phase_start Starting phase in degrees
 * @param phase_end   Ending phase in degrees
 * @param n_points    Number of points to generate
 * @param phase_out   Output: phase array (degrees)
 * @param mag_db_out  Output: magnitude array (dB)
 * @return Number of valid points generated.
 * Complexity: O(n_points)
 */
size_t mcircle_trace(
    double m_db,
    double phase_start, double phase_end,
    size_t n_points,
    double *phase_out,
    double *mag_db_out);

/**
 * Find the peak closed-loop magnitude (resonance peak) from an
 * array of Nichols points representing a frequency response curve.
 *
 * L2 Concept:
 *   The resonance peak Mr is the maximum closed-loop magnitude
 *   over the frequency sweep. It indicates the worst-case
 *   amplification and correlates with overshoot in step response.
 *
 * L4 Theorem:
 *   Mr = max_ω |T(jω)| = max_ω |L(jω)/(1+L(jω))|
 *   Found where the curve is tangent to the highest M-circle.
 *
 * @param points     Array of Nichols points (open-loop data)
 * @param n_points   Number of points
 * @return Peak closed-loop magnitude in dB. NAN if n_points==0.
 * Complexity: O(n)
 */
double mcircle_find_resonance_peak(
    const NicholsPoint *points, size_t n_points);

/**
 * Find the frequency at which the resonance peak occurs.
 *
 * @param points     Array of Nichols points
 * @param n_points   Number of points
 * @return Resonance frequency ω_r in rad/s. NAN if not found.
 * Complexity: O(n)
 */
double mcircle_find_resonance_freq(
    const NicholsPoint *points, size_t n_points);

/**
 * Compute |T| at a given point from M-circle interpolation.
 *
 * Direct formula for closed-loop magnitude from open-loop point:
 * |T| = sqrt((x²+y²)/((1+x)²+y²)) where L = x+jy
 *
 * @param L  Open-loop complex value
 * @return |T| in linear scale
 * Complexity: O(1)
 */
double mcircle_closed_loop_mag_linear(double complex L);

/**
 * Estimate the percent overshoot from the resonance peak Mr.
 *
 * L4 Theorem (approximate, second-order dominant):
 *   Mp = 100 * exp(-πζ/√(1-ζ²)) where ζ ≈ 1/(2Mr) for large Mr
 *   More specific: for unity-feedback second-order system,
 *   |T(jω_r)| = 1/(2ζ√(1-ζ²)) when ζ<0.707.
 *
 * Uses the empirical formula Mp% ≈ 100*(Mr-1) for modest Mr.
 * Complexity: O(1)
 */
double mcircle_estimate_overshoot_percent(double mr_linear);

#ifdef __cplusplus
}
#endif

#endif /* NICHOLS_M_CIRCLES_H */