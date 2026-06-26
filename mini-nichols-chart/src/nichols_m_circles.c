/**
 * nichols_m_circles.c — M-Circle Computation and Analysis
 *
 * Implements constant closed-loop magnitude contours (M-circles)
 * for the Nichols chart. Each function implements an independent
 * knowledge point.
 *
 * Knowledge Points:
 *   1. mcircle_compute:                L4 M-circle from |L/(1+L)|=M equation
 *   2. mcircle_magnitude_at_real_part:  L5 solving for |L| on M-circle
 *   3. mcircle_region:                  L1 amplification/attenuation classification
 *   4. mcircle_mag_at_phase:            L5 |L| for given phase on M-circle
 *   5. mcircle_standard_levels:         L5 standard contour set
 *   6. mcircle_trace:                   L5 tracing M-contour in Nichols coords
 *   7. mcircle_find_resonance_peak:     L5 peak detection algorithm
 *   8. mcircle_find_resonance_freq:     L5 resonance frequency extraction
 *   9. mcircle_closed_loop_mag_linear:  L1 closed-loop magnitude formula
 *  10. mcircle_estimate_overshoot_percent: L2 overshoot from resonance
 *
 * Reference:
 *   - Nichols (1947), Ogata (2010), Franklin et al. (2019)
 */

#include "nichols_m_circles.h"
#include <stdlib.h>
#include <math.h>
#include <float.h>

/* ================================================================== */
/* L4: M-Circle from |L/(1+L)| = M                                     */
/* ================================================================== */

/**
 * Compute M-circle center and radius from M in dB.
 *
 * L4 Derivation:
 *   Let m = 10^(m_db/20). From |L/(1+L)| = m:
 *     m^2 = (x^2+y^2) / ((1+x)^2+y^2)
 *     m^2((1+x)^2+y^2) = x^2+y^2
 *     (m^2-1)x^2 + (m^2-1)y^2 + 2m^2x + m^2 = 0
 *
 *   For m != 1:
 *     x^2 + y^2 + 2(m^2/(m^2-1))x + m^2/(m^2-1) = 0
 *     (x + m^2/(m^2-1))^2 + y^2 = m^2/(m^2-1)^2
 *     center_x = -m^2/(m^2-1), radius = |m/(m^2-1)|
 *
 *   For m == 1:
 *     2x + 1 = 0 → x = -1/2 (vertical line, is_degenerate=1)
 *
 * Edge cases:
 *   - m → 0+: center_x → 0, radius → 0 (origin)
 *   - m → 1:  center_x → -∞, radius → ∞ (approach degeneracy)
 *   - m → ∞:  center_x → -1, radius → 0 (critical point)
 */
MCircle mcircle_compute(double m_db)
{
    MCircle mc;
    mc.m_db = m_db;
    mc.m_linear = pow(10.0, m_db / 20.0);
    double m = mc.m_linear;

    /* Check near-unity (M ≈ 1, 0 dB) */
    if (fabs(m - 1.0) < 1e-13) {
        mc.is_degenerate = 1;
        mc.center_x = -0.5;
        mc.radius   = HUGE_VAL;  /* vertical line, infinite radius */
    } else {
        mc.is_degenerate = 0;
        double m2 = m * m;
        double den = m2 - 1.0;
        mc.center_x = -m2 / den;
        mc.radius   = fabs(m / den);
    }
    return mc;
}

/**
 * Compute |L| at a given real part x for M-circle intersection.
 *
 * L5 Algorithm:
 *   From the M-circle equation in linear coordinates:
 *     (m^2-1)(x^2+y^2) + 2m^2x + m^2 = 0
 *     (m^2-1)(|L|^2) + 2m^2x + m^2 = 0   [since y^2=|L|^2-x^2? No!]
 *
 *   Wait — y^2 = |L|^2 - x^2, so:
 *     (m^2-1)x^2 + (m^2-1)(|L|^2-x^2) + 2m^2x + m^2 = 0
 *     (m^2-1)|L|^2 + 2m^2x + m^2 = 0
 *     |L|^2 = -(2m^2x + m^2) / (m^2-1)
 *           = m^2(-2x - 1) / (m^2-1)
 *
 *   For m=1: |L|^2 = x^2 + (2x+1)²? No —
 *     At degeneracy x=-1/2, any y satisfies 2x+1=0.
 *     So |L|^2 = (-1/2)^2 + y^2, unbounded.
 *
 * Returns -1.0 if the RHS is negative (no real solution).
 */
double mcircle_magnitude_at_real_part(double m_db, double x)
{
    double m = pow(10.0, m_db / 20.0);
    double m2 = m * m;

    if (fabs(m - 1.0) < 1e-13) {
        /* Degenerate M=1: x must be -1/2 */
        if (fabs(x + 0.5) < 1e-13) {
            return -1.0;  /* any magnitude works, return sentinel */
        }
        return -1.0;
    }

    double den = m2 - 1.0;
    double num = m2 * (-2.0 * x - 1.0);

    if (num / den < 0.0) return -1.0;

    return sqrt(num / den);
}

/**
 * Determine the amplification/attenuation region for an M value.
 */
NicholsRegionType mcircle_region(double m_db)
{
    if (fabs(m_db) < 1e-13) return NICHOLS_UNITY;
    if (m_db > 0.0)         return NICHOLS_AMPLIFICATION;
    return NICHOLS_ATTENUATION;
}

/**
 * Compute |L| at a given phase for M-circle intersection.
 *
 * L5 Algorithm:
 *   L = |L|*(cosφ + j*sinφ) → x = |L|cosφ
 *   From the M-circle: (m²-1)|L|² + 2m²(|L|cosφ) + m² = 0
 *   This is quadratic in |L|:
 *     (m²-1)|L|² + (2m²cosφ)|L| + m² = 0
 *
 *   For m=1: |L| = -m²/(2m²cosφ) ? No — as m→1, we get 2|L|cosφ + 1 = 0
 *     |L| = -1/(2cosφ)
 *
 *   For m≠1:
 *     a = m²-1, b = 2m²cosφ, c = m²
 *     |L| = [-2m²cosφ ± sqrt(4m⁴cos²φ - 4m²(m²-1))] / (2(m²-1))
 *
 * Returns the positive root if it exists, -1 otherwise.
 */
double mcircle_mag_at_phase(double m_db, double phase_rad)
{
    double m = pow(10.0, m_db / 20.0);
    double m2 = m * m;
    double cos_phi = cos(phase_rad);

    if (fabs(m - 1.0) < 1e-13) {
        /* Degenerate: 2|L|cosφ + 1 = 0 → |L| = -1/(2cosφ) */
        if (fabs(cos_phi) < 1e-15) return -1.0;
        double L = -1.0 / (2.0 * cos_phi);
        if (L <= 0.0) return -1.0;
        return L;
    }

    double a = m2 - 1.0;
    double b = 2.0 * m2 * cos_phi;
    double c = m2;

    double disc = b * b - 4.0 * a * c;
    if (disc < 0.0) return -1.0;

    double sqrt_disc = sqrt(disc);
    /* Two possible roots; take the positive one */
    double L1 = (-b + sqrt_disc) / (2.0 * a);
    double L2 = (-b - sqrt_disc) / (2.0 * a);

    /* Return the valid positive root */
    if (L1 > 1e-15) return L1;
    if (L2 > 1e-15) return L2;
    return -1.0;
}

/* ================================================================== */
/* L5: M-Circle Generation                                             */
/* ================================================================== */

/**
 * Generate standard M-circle levels for plotting.
 *
 * Standard engineering levels (dB): -12, -6, -3, -1, 0, +1, +3, +6, +9, +12, +18
 * These are the levels typically pre-drawn on commercially available Nichols charts.
 */
size_t mcircle_standard_levels(double *levels, size_t nlevels)
{
    static const double standard[] = {
        -12.0, -6.0, -3.0, -1.0, 0.0, 1.0, 3.0, 6.0, 9.0, 12.0, 18.0
    };
    size_t n_core = sizeof(standard) / sizeof(standard[0]);
    size_t n = (nlevels < n_core) ? nlevels : n_core;

    for (size_t i = 0; i < n; i++) {
        levels[i] = standard[i];
    }
    return n;
}

/**
 * Trace an M-circle contour in Nichols coordinates.
 *
 * L5 Algorithm:
 *   Sweeps the open-loop phase from phase_start to phase_end,
 *   at each phase computes |L| from the M-circle equation using
 *   mcircle_mag_at_phase(), then converts to dB.
 *
 * The trace captures the M-circle shape in (phase_deg, mag_db) space.
 *
 * For m > 1 (amplification): the M-circle is a closed loop in the
 *   Nichols plane, centered near the critical point (-180°, 0 dB).
 * For m < 1 (attenuation): the M-circle is an open contour.
 */
size_t mcircle_trace(
    double m_db,
    double phase_start, double phase_end,
    size_t n_points,
    double *phase_out,
    double *mag_db_out)
{
    if (!phase_out || !mag_db_out || n_points < 2) return 0;

    size_t count = 0;

    for (size_t k = 0; k < n_points; k++) {
        double phase_deg = phase_start
            + k * (phase_end - phase_start) / (double)(n_points - 1);
        double phase_rad = phase_deg * (M_PI / 180.0);

        double mag_lin = mcircle_mag_at_phase(m_db, phase_rad);
        if (mag_lin > 0.0) {
            phase_out[count]  = phase_deg;
            mag_db_out[count] = 20.0 * log10(mag_lin);
            count++;
        }
    }
    return count;
}

/**
 * Find the resonance peak Mr from Nichols frequency response data.
 *
 * L5 Algorithm:
 *   For each Nichols point, compute |T(jω)| = |L/(1+L)|.
 *   Track the maximum.
 *
 * L2 Concept:
 *   The resonance peak Mr is the worst-case amplification.
 *   In the Nichols chart, it's where the curve is tangent to
 *   the highest M-circle. For second-order systems:
 *     Mr ≈ 1/(2ζ√(1-ζ²)) (ζ < 0.707)
 *
 * Complexity: O(n)
 */
double mcircle_find_resonance_peak(
    const NicholsPoint *points, size_t n_points)
{
    if (!points || n_points == 0) return NAN;

    double max_mag = -HUGE_VAL;
    for (size_t i = 0; i < n_points; i++) {
        if (points[i].closed_loop_mag_db > max_mag) {
            max_mag = points[i].closed_loop_mag_db;
        }
    }
    return max_mag;
}

/**
 * Find the resonance frequency ω_r (where Mr occurs).
 *
 * Complexity: O(n)
 */
double mcircle_find_resonance_freq(
    const NicholsPoint *points, size_t n_points)
{
    if (!points || n_points == 0) return NAN;

    double max_mag = -HUGE_VAL;
    double best_omega = NAN;

    for (size_t i = 0; i < n_points; i++) {
        if (points[i].closed_loop_mag_db > max_mag) {
            max_mag = points[i].closed_loop_mag_db;
            best_omega = points[i].omega;
        }
    }
    return best_omega;
}

/**
 * Compute |T| in linear scale directly.
 *
 * |T| = |L/(1+L)| = sqrt((x²+y²)/((1+x)²+y²))
 *
 * L1 Definition: direct closed-loop magnitude formula.
 */
double mcircle_closed_loop_mag_linear(double complex L)
{
    double x = creal(L);
    double y = cimag(L);
    double num = x * x + y * y;
    double den = (1.0 + x) * (1.0 + x) + y * y;

    if (den < 1e-30) return HUGE_VAL;
    return sqrt(num / den);
}

/**
 * Estimate percent overshoot from resonance peak Mr.
 *
 * L2 Concept:
 *   For a second-order dominant system, the resonance peak
 *   Mr and overshoot Mp are both functions of damping ratio ζ.
 *
 *   Empirical approximate formula:
 *     Mp% ≈ 100 * (Mr - 1) / ζ, or simply:
 *     Mp% ≈ 100 * Mr^(1/2) * (Mr - 1) for 1 < Mr < 1.5
 *
 *   A more precise second-order formula:
 *     If Mr > 1: ζ ≈ sqrt((Mr - sqrt(Mr²-1))/(2Mr))
 *     Then Mp% = 100 * exp(-πζ/√(1-ζ²))
 *
 * This simplifies to: for Mr near 1 (in linear scale),
 * the overshoot is approximately 70*(Mr-1) for many systems.
 */
double mcircle_estimate_overshoot_percent(double mr_linear)
{
    if (mr_linear <= 0.0) return 0.0;

    /* For Mr in linear scale, estimate damping ratio */
    if (mr_linear < 1.001) {
        /* No appreciable resonance → heavily damped */
        return 0.0;
    }

    /* ζ ≈ sqrt((Mr - 1)/(2Mr)) approximation (second-order) */
    double zeta = sqrt((mr_linear - 1.0) / (2.0 * mr_linear));

    /* Clamp ζ for numerical stability */
    if (zeta >= 1.0) return 0.0;
    if (zeta < 0.001) zeta = 0.001;

    /* Mp% = 100 * exp(-πζ/√(1-ζ²)) */
    double overshoot = 100.0 * exp(-M_PI * zeta / sqrt(1.0 - zeta * zeta));
    return overshoot;
}