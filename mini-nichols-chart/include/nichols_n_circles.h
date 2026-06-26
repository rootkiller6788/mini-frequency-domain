/**
 * nichols_n_circles.h — N-Circles: Constant Closed-Loop Phase Contours
 *
 * N-circles are loci of constant closed-loop phase ∠T(jω) = α
 * in the open-loop Nichols plane.
 *
 * L1 Definition:
 *   For a given phase angle α, the set of open-loop points L = x+jy
 *   satisfying ∠T = tan⁻¹(Im(T)/Re(T)) = α forms a circle in the
 *   complex L-plane.
 *
 * L4 Theorem (N-circle equation):
 *   From T = L/(1+L) = (x+jy)/(1+x+jy):
 *     ∠T = tan⁻¹(y/(x²+x+y²)) = α
 *   Let N = tan(α). Then:
 *     N(x²+x+y²) = y
 *     x² + y² + x - y/N = 0
 *     (x + 1/2)² + (y - 1/(2N))² = 1/4 + 1/(4N²)
 *   Center: (-1/2, 1/(2N)), Radius: (1/2)√(1+1/N²)
 *
 *   For N=0 (α=0° or 180°): y=0, x(x+1)=0 → x=0 or x=-1.
 *
 * L2 Concept:
 *   N-circles reveal the closed-loop phase behavior. When the
 *   Nichols curve crosses N=0 (the real axis between 0 and -1),
 *   the closed-loop system has 0° or 180° phase—indicating
 *   the gain crossover and phase crossover points.
 *
 * L3 Math Structure:
 *   All N-circles pass through the origin (0,0) and the critical
 *   point (-1,0). The family forms a coaxial system orthogonal
 *   to the M-circles (since the M and N mappings are conformal).
 *
 * Reference:
 *   - Nichols (1947), "Frequency Response Methods"
 *   - Ogata (2010), Modern Control Engineering, Sec. 8-6
 *   - Franklin et al. (2019), Feedback Control, Sec. 6.4
 *
 * Course Mapping:
 *   - MIT 6.302: N-circles for phase determination
 *   - Stanford ENGR105: Constant-phase loci
 *   - Caltech CDS 110: Nichols chart analysis
 *   - Cambridge 3F2: M and N circle interpretation
 *
 * Knowledge Levels:
 *   L1: N-circle definition and parameters
 *   L2: Phase determination from open-loop data
 *   L3: Circle geometry, orthogonal families
 *   L4: N-circle equation derivation
 *   L5: N-circle computation and tracing
 */

#ifndef NICHOLS_N_CIRCLES_H
#define NICHOLS_N_CIRCLES_H

#include "nichols_chart.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ────────────────────────────────────────────────────────────────── */
/* L1: N-Circle Parameters                                             */
/* ────────────────────────────────────────────────────────────────── */

/** Standard N-circle levels in degrees, commonly used in Nichols charts */
#define NICHOLS_N_LEVELS_COUNT 11

/**
 * struct NCircle — An N-circle: constant closed-loop phase contour.
 *
 * L1 Definition:
 *   An N-circle is the set of open-loop complex values L such that
 *   ∠T = ∠(L/(1+L)) = α.
 *
 *   - phase_deg: α in degrees
 *   - n_value: N = tan(α) in radians
 *   - center_x: x-coordinate of circle center, = -1/2
 *   - center_y: y-coordinate of circle center, = 1/(2N) for N≠0
 *   - radius: circle radius, = (1/2)√(1+1/N²)
 *   - is_degenerate: 1 if N=0 (degenerate to two points: 0, -1)
 */
typedef struct {
    double phase_deg;
    double n_value;
    double center_x;
    double center_y;
    double radius;
    int    is_degenerate;
} NCircle;

/* ────────────────────────────────────────────────────────────────── */
/* L4: N-Circle Equation and Properties                                */
/* ────────────────────────────────────────────────────────────────── */

/**
 * Compute N-circle parameters from phase angle in degrees.
 *
 * L4 Derivation:
 *   ∠(L/(1+L)) = α, N = tan(α)
 *   N(x²+x+y²) = y → x²+y²+x-y/N = 0
 *   (x+1/2)² + (y-1/(2N))² = 1/4 + 1/(4N²)
 *
 * Complexity: O(1)
 */
NCircle ncircle_compute(double phase_deg);

/**
 * For a given open-loop real part x, compute |L|² such that
 * the point (x, y) lies on the N-circle.
 *
 * From x²+x+y²-y/N = 0, substituting y = ±√(|L|²-x²):
 * |L|² + x - (±√(|L|²-x²))/N = 0
 *
 * Returns -1 if no real solution exists.
 * Complexity: O(1)
 */
double ncircle_magnitude_sq_at_real_part(double n_value, double x);

/**
 * Compute open-loop phase in radians for N-circle intersection
 * at a given open-loop magnitude.
 *
 * For a given |L|, the open-loop phase where L lies on the N-circle:
 *   |L|² + |L|cosφ - (|L|sinφ)/N = 0
 * This is a transcendental equation solved via iterative method.
 *
 * Returns phase in radians, or NAN if no solution.
 * Complexity: O(1) [using analytical root]
 */
double ncircle_phase_at_magnitude(double n_value, double mag_linear);

/* ────────────────────────────────────────────────────────────────── */
/* L5: N-Circle Generation and Analysis                                */
/* ────────────────────────────────────────────────────────────────── */

/**
 * Generate a set of standard N-circle phase levels in degrees.
 * Standard set: -180, -150, -120, -90, -60, -30, -15, -5, 0, 15, 30 degrees.
 * Complexity: O(nlevels)
 */
size_t ncircle_standard_levels(double *levels_dB, size_t nlevels);

/**
 * Trace an N-circle contour in Nichols coordinates.
 *
 * Generates (phase, mag_db) pairs such that ∠(L/(1+L)) = phase_deg.
 * Sweeps open-loop phase and computes corresponding magnitude.
 *
 * @param phase_circle Target closed-loop phase in degrees
 * @param phase_start   Starting open-loop phase (degrees)
 * @param phase_end     Ending open-loop phase (degrees)
 * @param n_points      Number of points
 * @param phase_out     Output: open-loop phase (degrees)
 * @param mag_db_out    Output: open-loop magnitude (dB)
 * @return Number of valid points.
 * Complexity: O(n_points)
 */
size_t ncircle_trace(
    double phase_circle,
    double phase_start, double phase_end,
    size_t n_points,
    double *phase_out,
    double *mag_db_out);

/**
 * Find the frequency at which the Nichols curve crosses a specific
 * N-circle (achieves a specific closed-loop phase).
 *
 * L5 Algorithm:
 *   Scans the frequency response data and finds the first frequency
 *   where |∠T(ω) - target_phase| < tolerance.
 *
 * @param points        Array of Nichols points
 * @param n_points      Number of points
 * @param target_phase  Target closed-loop phase in degrees
 * @param tolerance     Tolerance in degrees
 * @return Frequency ω (rad/s) or NAN if not found.
 * Complexity: O(n)
 */
double ncircle_find_crossover_freq(
    const NicholsPoint *points, size_t n_points,
    double target_phase, double tolerance);

/**
 * Compute ∠T at a given open-loop point.
 * Complexity: O(1)
 */
double ncircle_closed_loop_phase_deg(double complex L);

#ifdef __cplusplus
}
#endif

#endif /* NICHOLS_N_CIRCLES_H */