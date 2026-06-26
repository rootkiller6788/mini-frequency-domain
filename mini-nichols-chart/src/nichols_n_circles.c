/**
 * nichols_n_circles.c — N-Circle Computation and Analysis
 *
 * Implements constant closed-loop phase contours (N-circles)
 * for the Nichols chart.
 *
 * Knowledge Points:
 *   1. ncircle_compute:                     L4 N-circle from ∠(L/(1+L))=α equation
 *   2. ncircle_magnitude_sq_at_real_part:    L5 |L|² for given Re(L) on N-circle
 *   3. ncircle_phase_at_magnitude:           L5 phase for given |L| on N-circle
 *   4. ncircle_standard_levels:              L5 standard phase levels
 *   5. ncircle_trace:                        L5 tracing N-contour in Nichols coords
 *   6. ncircle_find_crossover_freq:          L5 finding phase crossover
 *   7. ncircle_closed_loop_phase_deg:        L1 direct closed-loop phase formula
 *
 * Reference:
 *   - Nichols (1947), Ogata (2010), Franklin et al. (2019)
 */

#include "nichols_n_circles.h"
#include <stdlib.h>
#include <math.h>
#include <float.h>

/* ================================================================== */
/* L4: N-Circle from ∠(L/(1+L)) = α                                   */
/* ================================================================== */

/**
 * Compute N-circle center and radius from phase angle.
 *
 * L4 Derivation:
 *   T = L/(1+L), ∠T = α, N = tan(α).
 *
 *   From T = (x+jy)/((1+x)+jy):
 *     Imag(T) = y / ((1+x)²+y²)
 *     Real(T) = (x(1+x)+y²) / ((1+x)²+y²) = (x²+x+y²) / ((1+x)²+y²)
 *     tan(∠T) = y / (x²+x+y²) = N
 *
 *   → N(x²+x+y²) = y
 *   → x² + x + y² - y/N = 0
 *   → (x + 1/2)² + (y - 1/(2N))² = 1/4 + 1/(4N²)
 *
 *   Center: (-1/2, 1/(2N))
 *   Radius: (1/2)√(1 + 1/N²)
 *
 * Edge cases:
 *   N = 0 (α = 0° or 180°): degenerate → y = 0, x²+x = 0 → x=0 or x=-1
 *   N → ±∞ (α = ±90°): center→(-1/2, 0), radius→1/2
 */
NCircle ncircle_compute(double phase_deg)
{
    NCircle nc;
    nc.phase_deg = phase_deg;

    double alpha_rad = phase_deg * (M_PI / 180.0);
    double N_val = tan(alpha_rad);
    nc.n_value = N_val;

    /* Handle degenerate case N ≈ 0 */
    if (fabs(N_val) < 1e-14) {
        nc.is_degenerate = 1;
        nc.center_x = -0.5;
        nc.center_y = 0.0;
        nc.radius   = HUGE_VAL;  /* degenerate: two points (0,0) and (-1,0) */
    } else {
        nc.is_degenerate = 0;
        nc.center_x = -0.5;
        nc.center_y = 1.0 / (2.0 * N_val);
        nc.radius   = 0.5 * sqrt(1.0 + 1.0 / (N_val * N_val));
    }
    return nc;
}

/**
 * Compute |L|² for a given real part x on the N-circle.
 *
 * L5 Algorithm:
 *   From x² + x + y² - y/N = 0 and y² = |L|² - x²:
 *     |L|² - x² + x² + x = y/N
 *     |L|² + x = y/N
 *   But y = ±√(|L|² - x²), so:
 *     |L|² + x = ±√(|L|² - x²) / N
 *     (|L|² + x)² = (|L|² - x²) / N²
 *     N²(|L|² + x)² = |L|² - x²
 *   This is implicit. Solve directly:
 *     N²(|L|⁴ + 2x|L|² + x²) = |L|² - x²
 *     N²|L|⁴ + (2N²x - 1)|L|² + (N²x² + x²) = 0
 *     N²|L|⁴ + (2N²x - 1)|L|² + x²(N²+1) = 0
 *
 *   This is quadratic in |L|². Let u = |L|²:
 *     N²u² + (2N²x - 1)u + x²(N²+1) = 0
 *
 *   Returns the nonnegative root, or -1 if none exists.
 */
double ncircle_magnitude_sq_at_real_part(double n_value, double x)
{
    if (fabs(n_value) < 1e-14) {
        /* N=0: y=0, so the only possible points are x=0 or x=-1 */
        if (fabs(x) < 1e-14) return 0.0;        /* origin */
        if (fabs(x + 1.0) < 1e-14) return 1.0;  /* (-1,0) → |L|²=1 */
        return -1.0;
    }

    double N2 = n_value * n_value;
    double a = N2;
    double b = 2.0 * N2 * x - 1.0;
    double c = x * x + N2 * x * x;  /* = x²(N²+1) */

    double disc = b * b - 4.0 * a * c;
    if (disc < 0.0) return -1.0;

    double sqrt_disc = sqrt(disc);
    double u1 = (-b + sqrt_disc) / (2.0 * a);
    double u2 = (-b - sqrt_disc) / (2.0 * a);

    /* Return the nonnegative root */
    if (u1 >= 0.0) return u1;
    if (u2 >= 0.0) return u2;
    return -1.0;
}

/**
 * Compute open-loop phase for a given |L| on the N-circle.
 *
 * L5 Algorithm:
 *   From N(x²+x+y²) = y and x = |L|cosφ, y = |L|sinφ:
 *     N(|L|² + |L|cosφ) = |L|sinφ
 *     N|L| + N cosφ|L| = |L|sinφ
 *     N|L| + N cosφ|L| - |L|sinφ = 0
 *     N|L| = |L|(sinφ - N cosφ) → if |L|>0: sinφ - N cosφ = N
 *
 *   sinφ - N cosφ = N
 *   Using sinφ - N cosφ = √(1+N²) sin(φ - atan(N)):
 *     √(1+N²) sin(φ - atan(N)) = N
 *     sin(φ - atan(N)) = N / √(1+N²)
 *     φ = atan(N) + asin(N / √(1+N²))
 *
 *   Alternative normalization:
 *     φ = atan2(N, 1) + asin(N / √(N²+1))
 *     = atan(N) + atan(N) = 2 * atan(N)  [since asin(N/√(1+N²))=atan(N)]
 *
 * Wait, check: asin(N/√(1+N²)) = atan(N) for N>0.
 * So φ = 2*atan(N) is one solution.
 *
 * The other solution (sin = N/√(1+N²) also at π-...):
 *     φ = π - asin(N/√(1+N²)) + atan(N)
 *
 * Returns phase in radians.
 */
double ncircle_phase_at_magnitude(double n_value, double mag_linear)
{
    (void)mag_linear;  /* The phase is independent of |L| on the N-circle!
                           The N-circle is given by sinφ - N cosφ = N,
                           which does not involve |L|. But wait —
                           actually, N(x²+x+y²)=y where x,y depend on |L|.
                           Let me re-derive:

                           N(|L|²cos²φ+|L|cosφ+|L|²sin²φ) = |L|sinφ
                           N(|L|² + |L|cosφ) = |L|sinφ
                           Divide by |L| (assuming |L|>0):
                           N(|L| + cosφ) = sinφ

                           Hmm, that's |L|-dependent. For a given |L|,
                           need to solve N|L| + N cosφ - sinφ = 0.

                           sinφ - N cosφ = N|L|
                           √(1+N²) sin(φ - atan(N)) = N|L|
                           sin(φ - atan(N)) = N|L| / √(1+N²)

                           This has a solution only if |N|L|| ≤ √(1+N²).
                           φ = atan(N) + asin(N|L|/√(1+N²))

                           So phase depends on |L|. */

    if (fabs(n_value) < 1e-14) {
        /* N=0: sinφ=0 → φ=0 or φ=π */
        return (mag_linear < 0.5) ? 0.0 : M_PI;
    }

    double N_mag = n_value * mag_linear;
    double norm = sqrt(1.0 + n_value * n_value);

    if (fabs(N_mag / norm) > 1.0) {
        return NAN;  /* No solution for this |L| */
    }

    return atan(n_value) + asin(N_mag / norm);
}

/* ================================================================== */
/* L5: N-Circle Generation                                             */
/* ================================================================== */

/**
 * Generate standard N-circle phase levels.
 *
 * Standard levels in degrees: -180, -150, -120, -90, -60, -30, -15, -5, 0, +15, +30
 */
size_t ncircle_standard_levels(double *levels, size_t nlevels)
{
    static const double standard[] = {
        -180.0, -150.0, -120.0, -90.0, -60.0, -30.0, -15.0, -5.0, 0.0, 15.0, 30.0
    };
    size_t n_core = sizeof(standard) / sizeof(standard[0]);
    size_t n = (nlevels < n_core) ? nlevels : n_core;

    for (size_t i = 0; i < n; i++) {
        levels[i] = standard[i];
    }
    return n;
}

/**
 * Trace an N-circle contour in Nichols coordinates.
 *
 * L5 Algorithm:
 *   For each open-loop phase in the sweep range:
 *   1. Convert to radians
 *   2. Solve for |L| from the N-circle equation:
 *        N(|L|² + |L|cosφ) = |L|sinφ
 *        N|L|² + N|L|cosφ - |L|sinφ = 0
 *        |L|(N|L| + N cosφ - sinφ) = 0
 *        |L|=0 or |L| = (sinφ - N cosφ)/N
 *   3. Convert |L| to dB
 *
 * For N≠0, the N-circle passes through the origin (|L|=0) and
 * the critical point (-1,0 at φ=180°, |L|=1 if N permits).
 */
size_t ncircle_trace(
    double phase_circle,
    double phase_start, double phase_end,
    size_t n_points,
    double *phase_out,
    double *mag_db_out)
{
    if (!phase_out || !mag_db_out || n_points < 2) return 0;

    double alpha_rad = phase_circle * (M_PI / 180.0);
    double N_val = tan(alpha_rad);
    size_t count = 0;

    if (fabs(N_val) < 1e-14) {
        /* N=0: the N-circle degenerates to the points 0 and -1.
         * In Nichols plane, this corresponds to |L|=0 (phase arbitrary)
         * and |L|=1, phase=180°. Just output the degenerate locus. */
        for (size_t k = 0; k < n_points && count < n_points; k++) {
            double phase_deg = phase_start
                + k * (phase_end - phase_start) / (double)(n_points - 1);
            phase_out[count]  = phase_deg;
            mag_db_out[count] = -40.0;  /* very small magnitude */
            count++;
        }
        return count;
    }

    for (size_t k = 0; k < n_points; k++) {
        double phase_deg = phase_start
            + k * (phase_end - phase_start) / (double)(n_points - 1);
        double phase_rad = phase_deg * (M_PI / 180.0);
        double cos_phi = cos(phase_rad);
        double sin_phi = sin(phase_rad);

        /* Solve N|L|² + (N cosφ - sinφ)|L| = 0
         * |L| = (sinφ - N cosφ) / N */
        double mag_lin = (sin_phi - N_val * cos_phi) / N_val;

        if (mag_lin > 1e-15) {
            phase_out[count]  = phase_deg;
            mag_db_out[count] = 20.0 * log10(mag_lin);
            count++;
        }
    }
    return count;
}

/**
 * Find the frequency where ∠T achieves a target phase.
 *
 * L5 Algorithm:
 *   Linear scan of the Nichols trace to find where
 *   |closed_loop_phase - target| is minimized below tolerance.
 *
 * If found, interpolates between the two bracketing frequency points.
 */
double ncircle_find_crossover_freq(
    const NicholsPoint *points, size_t n_points,
    double target_phase, double tolerance)
{
    if (!points || n_points < 2) return NAN;

    for (size_t i = 1; i < n_points; i++) {
        double p0 = points[i-1].closed_loop_phase_deg;
        double p1 = points[i].closed_loop_phase_deg;

        /* Check if target is between these two points */
        if ((p0 - target_phase) * (p1 - target_phase) <= 0.0) {
            /* Linear interpolation */
            double d0 = fabs(p0 - target_phase);
            double d1 = fabs(p1 - target_phase);
            if (d0 + d1 < 1e-15) {
                return points[i-1].omega;
            }
            double t = d0 / (d0 + d1);
            return points[i-1].omega * (1.0 - t) + points[i].omega * t;
        }
    }

    /* No exact crossing; find closest point */
    double best_freq = NAN;
    double best_diff = HUGE_VAL;

    for (size_t i = 0; i < n_points; i++) {
        double diff = fabs(points[i].closed_loop_phase_deg - target_phase);
        if (diff < best_diff) {
            best_diff = diff;
            best_freq = points[i].omega;
        }
    }

    if (best_diff <= tolerance) return best_freq;
    return NAN;
}

/**
 * Direct closed-loop phase computation.
 *
 * ∠T = atan2(Im(T), Re(T)) where T = L/(1+L).
 */
double ncircle_closed_loop_phase_deg(double complex L)
{
    double complex T = L / (1.0 + L);
    return atan2(cimag(T), creal(T)) * (180.0 / M_PI);
}