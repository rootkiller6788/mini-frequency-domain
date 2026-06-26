/**
 * nichols_chart.c — Nichols Chart Core Implementation
 *
 * Implements the fundamental Nichols chart: coordinate transforms,
 * grid computation, and chart lifecycle management.
 *
 * Knowledge Points (one per function):
 *   1. mag_linear_to_db:           L1 dB conversion definition
 *   2. mag_db_to_linear:           L1 inverse dB conversion
 *   3. nichols_from_complex:       L1 complex→Nichols coordinate mapping
 *   4. nichols_to_complex:         L1 Nichols→complex inverse mapping
 *   5. nichols_normalize_phase_deg:L1 phase wrapping to Nichols range
 *   6. nichols_compute_closed_loop: L1 closed-loop T = L/(1+L)
 *   7. nichols_closed_loop_mag_db: L1 |T| in dB
 *   8. nichols_closed_loop_phase_deg: L1 ∠T in degrees
 *   9. nichols_point_in_bounds:    L1 bounds checking
 *  10. nichols_chart_create:       L2 chart lifecycle
 *  11. nichols_chart_create_custom: L2 custom chart
 *  12. nichols_chart_destroy:      L2 memory management
 *  13. nichols_chart_compute_grid:  L5 grid computation
 *  14. nichols_chart_lookup_cl_mag: L5 bilinear interpolation
 *  15. nichols_chart_profile_at_mag_db: L5 horizontal profile
 *  16. nichols_chart_profile_at_phase: L5 vertical profile
 *
 * Reference:
 *   - Nichols (1947)
 *   - Ogata (2010), Ch.8
 */

#include "nichols_chart.h"
#include <stdlib.h>
#include <stdio.h>
#include <errno.h>
#include <float.h>

/* ================================================================== */
/* L1: Coordinate Transform Functions                                  */
/* ================================================================== */

/**
 * Linear magnitude to dB conversion.
 *
 * L1 Definition: dB = 20 * log10(|L|)
 * Corner cases:
 *   - mag_linear <= 0 → returns -INFINITY (log of non-positive)
 */
double mag_linear_to_db(double mag_linear)
{
    if (mag_linear <= 0.0) {
        return -HUGE_VAL;
    }
    return 20.0 * log10(mag_linear);
}

/**
 * dB to linear magnitude conversion.
 *
 * L1 Definition: |L| = 10^(dB/20)
 * Corner case:
 *   - mag_db = -INFINITY → returns 0.0
 */
double mag_db_to_linear(double mag_db)
{
    if (mag_db <= -1e300) {
        return 0.0;
    }
    return pow(10.0, mag_db / 20.0);
}

/**
 * Convert complex open-loop L(jω) to a NicholsPoint.
 *
 * L1 Definition:
 *   mag_db = 20*log10(sqrt(x²+y²))
 *   phase_deg = atan2(y, x) * 180/π
 */
NicholsPoint nichols_from_complex(double complex L, double omega)
{
    NicholsPoint np;
    double x = creal(L);
    double y = cimag(L);
    double mag_linear = sqrt(x*x + y*y);

    np.mag_db    = mag_linear_to_db(mag_linear);
    np.phase_deg = atan2(y, x) * (180.0 / M_PI);
    np.omega     = omega;

    /* Compute closed-loop for completeness */
    double complex T = nichols_compute_closed_loop(L);
    double tx = creal(T);
    double ty = cimag(T);
    np.closed_loop_mag_db    = mag_linear_to_db(sqrt(tx*tx + ty*ty));
    np.closed_loop_phase_deg = atan2(ty, tx) * (180.0 / M_PI);

    return np;
}

/**
 * Convert a NicholsPoint back to complex L(jω).
 *
 * |L| = 10^(mag_db/20), ∠L = phase_deg * π/180
 */
double complex nichols_to_complex(const NicholsPoint *np)
{
    if (!np) {
        return NAN + I * NAN;
    }
    double mag_linear = mag_db_to_linear(np->mag_db);
    double phase_rad  = np->phase_deg * (M_PI / 180.0);
    return mag_linear * (cos(phase_rad) + I * sin(phase_rad));
}

/**
 * Normalize phase angle to [-360°, 0°] range.
 *
 * The Nichols chart uses negative phase angles (lag).
 * This function wraps arbitrary phase to the canonical display range.
 *
 * Algorithm: subtract/add 360° until in range.
 */
double nichols_normalize_phase_deg(double phase_deg)
{
    /* Phase range is [-360, 0] */
    double result = phase_deg;
    while (result > 0.0) {
        result -= 360.0;
    }
    while (result < -360.0) {
        result += 360.0;
    }
    /* Handle the boundary case: exactly 0° or exactly -360° */
    if (result >= -1e-12 && result <= 1e-12) {
        result = 0.0;
    }
    return result;
}

/**
 * Compute the closed-loop transfer function T = L/(1+L).
 *
 * L1 Definition:
 *   T(jω) = L(jω) / (1 + L(jω))
 *
 * This is the fundamental feedback connection mapping.
 *
 * L3 Math:
 *   The function f(L) = L/(1+L) is a Möbius transformation
 *   (specifically a Cayley transform family). It maps the
 *   critical line Re(L) = -1/2 to the unit circle |T| = 1.
 *
 * Corner case: If L ≈ -1 (the critical point), division by zero
 * occurs. Returns HUGE_VAL + I*HUGE_VAL.
 */
double complex nichols_compute_closed_loop(double complex L)
{
    double complex denominator = 1.0 + L;
    double den_mag = cabs(denominator);

    /* Check for singularity at L = -1 */
    if (den_mag < 1e-15) {
        errno = ERANGE;
        double complex inf;
        __real__ inf = INFINITY;
        __imag__ inf = INFINITY;
        return inf;
    }
    return L / denominator;
}

/**
 * Closed-loop magnitude in dB.
 *
 * |T|_dB = 20*log10(|L/(1+L)|)
 *
 * L2 Concept:
 *   When |L| ≫ 1 (high gain), |T| ≈ 1 (0 dB) → good tracking.
 *   When |L| ≪ 1 (low gain), |T| ≈ |L| (≪ 1) → good noise rejection.
 */
double nichols_closed_loop_mag_db(double complex L)
{
    double complex T = nichols_compute_closed_loop(L);
    double cl_mag = cabs(T);
    return mag_linear_to_db(cl_mag);
}

/**
 * Closed-loop phase in degrees.
 *
 * ∠T = atan2(Im(T), Re(T)) * 180/π
 */
double nichols_closed_loop_phase_deg(double complex L)
{
    double complex T = nichols_compute_closed_loop(L);
    return atan2(cimag(T), creal(T)) * (180.0 / M_PI);
}

/**
 * Check whether a point in the Nichols plane is within chart bounds.
 *
 * Returns 1 if phase and magnitude are both within the chart range.
 */
int nichols_point_in_bounds(const NicholsChart *chart,
                             double phase_deg, double mag_db)
{
    if (!chart) return 0;
    return (phase_deg >= chart->phase_min && phase_deg <= chart->phase_max &&
            mag_db >= chart->mag_min && mag_db <= chart->mag_max);
}

/* ================================================================== */
/* L2: NicholsChart Lifecycle                                          */
/* ================================================================== */

/**
 * Create a NicholsChart with default parameters.
 *
 * Default ranges follow the conventions established by Nichols (1947):
 *   Phase: [-360°, 0°]
 *   Magnitude: [-40, +40] dB
 *   Resolution: 1° phase step, 0.5 dB magnitude step
 *
 * The grid is NOT precomputed—call nichols_chart_compute_grid() separately.
 */
NicholsChart *nichols_chart_create(void)
{
    return nichols_chart_create_custom(
        NICHOLS_DEFAULT_PHASE_MIN, NICHOLS_DEFAULT_PHASE_MAX,
        NICHOLS_DEFAULT_MAG_MIN,   NICHOLS_DEFAULT_MAG_MAX,
        NICHOLS_DEFAULT_PHASE_STEP, NICHOLS_DEFAULT_MAG_STEP);
}

/**
 * Create a NicholsChart with custom axis ranges.
 *
 * Validates all parameters:
 *   - phase_min < phase_max
 *   - mag_min < mag_max
 *   - phase_step > 0, mag_step > 0
 *
 * Computes grid dimensions and allocates the grid array.
 */
NicholsChart *nichols_chart_create_custom(
    double phase_min, double phase_max,
    double mag_min,    double mag_max,
    double phase_step, double mag_step)
{
    /* Parameter validation */
    if (phase_min >= phase_max || mag_min >= mag_max ||
        phase_step <= 0.0  || mag_step <= 0.0) {
        return NULL;
    }

    NicholsChart *chart = (NicholsChart*)malloc(sizeof(NicholsChart));
    if (!chart) return NULL;

    chart->phase_min = phase_min;
    chart->phase_max = phase_max;
    chart->mag_min   = mag_min;
    chart->mag_max   = mag_max;

    /* Compute grid dimensions */
    chart->grid.phase_min  = phase_min;
    chart->grid.phase_max  = phase_max;
    chart->grid.mag_min    = mag_min;
    chart->grid.mag_max    = mag_max;
    chart->grid.phase_step = phase_step;
    chart->grid.mag_step   = mag_step;

    chart->grid.n_phase = (size_t)((phase_max - phase_min) / phase_step) + 1;
    chart->grid.n_mag   = (size_t)((mag_max - mag_min) / mag_step) + 1;

    /* Allocate grid array */
    size_t grid_size = chart->grid.n_phase * chart->grid.n_mag;
    chart->grid.grid = (double*)calloc(grid_size, sizeof(double));
    if (!chart->grid.grid) {
        free(chart);
        return NULL;
    }

    /* Initialize M-circle and N-circle storage (empty, populated later) */
    chart->n_m_circles = 0;
    chart->m_levels    = NULL;
    chart->n_n_circles = 0;
    chart->n_levels    = NULL;

    return chart;
}

/**
 * Free all resources held by the NicholsChart.
 */
void nichols_chart_destroy(NicholsChart *chart)
{
    if (!chart) return;
    free(chart->grid.grid);
    free(chart->m_levels);
    free(chart->n_levels);
    free(chart);
}

/* ================================================================== */
/* L5: Grid Computation and Interpolation                              */
/* ================================================================== */

/**
 * Compute closed-loop magnitude at every grid point.
 *
 * This is the core computation that generates the (M,N) contour
 * landscape. For each grid point (phase_i, mag_j):
 *   1. Convert to complex L = |L|*exp(j*phase_rad)
 *   2. Compute |T| = |L/(1+L)| in dB
 *   3. Store in grid[i * n_mag + j]
 *
 * L3 Math:
 *   The mapping f(L) = L/(1+L) is the Cayley transform of
 *   the left half-plane. For Re(L) > -1/2, |T| < 1 (after
 *   accounting for the transform mapping -1 to infinity).
 *
 * L5 Computational:
 *   O(n_phase * n_mag) double-precision complex arithmetic.
 */
void nichols_chart_compute_grid(NicholsChart *chart)
{
    if (!chart || !chart->grid.grid) return;

    size_t n_phase = chart->grid.n_phase;
    size_t n_mag   = chart->grid.n_mag;
    double phase_min = chart->grid.phase_min;
    double phase_step = chart->grid.phase_step;
    double mag_min = chart->grid.mag_min;
    double mag_step = chart->grid.mag_step;

    for (size_t i = 0; i < n_phase; i++) {
        double phase_deg = phase_min + i * phase_step;
        double phase_rad = phase_deg * (M_PI / 180.0);
        double cos_phi = cos(phase_rad);
        double sin_phi = sin(phase_rad);

        for (size_t j = 0; j < n_mag; j++) {
            double mag_db = mag_min + j * mag_step;
            double mag_lin = mag_db_to_linear(mag_db);

            double x = mag_lin * cos_phi;
            double y = mag_lin * sin_phi;
            double complex L = x + I * y;

            double complex T = nichols_compute_closed_loop(L);
            double cl_mag_lin = cabs(T);
            double cl_mag_db = mag_linear_to_db(cl_mag_lin);

            chart->grid.grid[i * n_mag + j] = cl_mag_db;
        }
    }
}

/**
 * Bilinear interpolation lookup of closed-loop |T| in dB.
 *
 * L5 Algorithm:
 *   Given (phase_deg, mag_db):
 *   1. Find the four surrounding grid points
 *   2. Interpolate bilinearly in (phase, mag) space
 *   3. Return the interpolated |T|_dB value
 *
 * Bilinear interpolation formula:
 *   f(p, m) ≈ (1-t_p)(1-t_m)*f00 + t_p*(1-t_m)*f10
 *           + (1-t_p)*t_m*f01 + t_p*t_m*f11
 *
 * where t_p, t_m are normalized coordinates in [0,1].
 *
 * Corner cases:
 *   - Point outside bounds → returns NAN
 *   - Exactly on a grid point → returns exact value
 */
double nichols_chart_lookup_cl_mag(
    const NicholsChart *chart,
    double phase_deg,
    double mag_db)
{
    if (!chart || !chart->grid.grid) return NAN;

    const NicholsGrid *g = &chart->grid;

    /* Check bounds */
    if (phase_deg < g->phase_min || phase_deg > g->phase_max ||
        mag_db < g->mag_min || mag_db > g->mag_max) {
        return NAN;
    }

    /* Find grid cell indices */
    double phase_idx = (phase_deg - g->phase_min) / g->phase_step;
    double mag_idx   = (mag_db - g->mag_min) / g->mag_step;

    size_t i0 = (size_t)phase_idx;
    size_t i1 = i0 + 1;
    size_t j0 = (size_t)mag_idx;
    size_t j1 = j0 + 1;

    /* Clamp to valid range */
    if (i1 >= g->n_phase) { i1 = i0; i0 = (i0 > 0) ? i0 - 1 : 0; }
    if (j1 >= g->n_mag)   { j1 = j0; j0 = (j0 > 0) ? j0 - 1 : 0; }

    /* Fractional offsets */
    double t_phase = phase_idx - (double)i0;
    double t_mag   = mag_idx - (double)j0;

    /* Four corner values */
    double f00 = g->grid[i0 * g->n_mag + j0];
    double f10 = g->grid[i1 * g->n_mag + j0];
    double f01 = g->grid[i0 * g->n_mag + j1];
    double f11 = g->grid[i1 * g->n_mag + j1];

    /* Bilinear interpolation */
    double f = (1.0 - t_phase) * (1.0 - t_mag) * f00
             + t_phase          * (1.0 - t_mag) * f10
             + (1.0 - t_phase) * t_mag          * f01
             + t_phase          * t_mag          * f11;

    return f;
}

/**
 * Extract horizontal profile: |T| vs phase at constant open-loop gain.
 *
 * L5 Algorithm:
 *   For the given mag_db value, find the nearest grid row and
 *   copy the closed-loop magnitude values along the phase axis.
 *
 * If mag_db is between grid rows, interpolate between the two
 * nearest rows.
 */
size_t nichols_chart_profile_at_mag_db(
    const NicholsChart *chart,
    double mag_db,
    double *phase_out,
    double *cl_mag_out,
    size_t max_points)
{
    if (!chart || !chart->grid.grid || !phase_out || !cl_mag_out) return 0;

    /* Find the two nearest magnitude grid rows */
    double mag_idx_d = (mag_db - chart->grid.mag_min) / chart->grid.mag_step;
    size_t j0 = (size_t)mag_idx_d;
    size_t j1 = j0 + 1;
    if (mag_db < chart->grid.mag_min || mag_db > chart->grid.mag_max) {
        return 0;
    }
    /* Clamp j1 */
    if (j1 >= chart->grid.n_mag) {
        j1 = j0;
        if (j0 > 0) j0--;
    }

    double t_mag = mag_idx_d - (double)j0;
    size_t n_phase = chart->grid.n_phase;
    size_t n = (n_phase < max_points) ? n_phase : max_points;

    for (size_t i = 0; i < n; i++) {
        double f0 = chart->grid.grid[i * chart->grid.n_mag + j0];
        double f1 = chart->grid.grid[i * chart->grid.n_mag + j1];
        phase_out[i]  = chart->grid.phase_min + i * chart->grid.phase_step;
        cl_mag_out[i] = (1.0 - t_mag) * f0 + t_mag * f1;
    }
    return n;
}

/**
 * Extract vertical profile: |T| vs magnitude at constant open-loop phase.
 *
 * Identical structure to horizontal profile but along the magnitude axis.
 */
size_t nichols_chart_profile_at_phase(
    const NicholsChart *chart,
    double phase_deg,
    double *mag_db_out,
    double *cl_mag_out,
    size_t max_points)
{
    if (!chart || !chart->grid.grid || !mag_db_out || !cl_mag_out) return 0;

    /* Normalize phase into chart range */
    double phase_n = nichols_normalize_phase_deg(phase_deg);
    if (phase_n < chart->grid.phase_min || phase_n > chart->grid.phase_max) {
        return 0;
    }

    /* Find two nearest phase grid columns */
    double phase_idx_d = (phase_n - chart->grid.phase_min) / chart->grid.phase_step;
    size_t i0 = (size_t)phase_idx_d;
    size_t i1 = i0 + 1;
    if (i1 >= chart->grid.n_phase) {
        i1 = i0;
        if (i0 > 0) i0--;
    }

    double t_phase = phase_idx_d - (double)i0;
    size_t n_mag = chart->grid.n_mag;
    size_t n = (n_mag < max_points) ? n_mag : max_points;

    for (size_t j = 0; j < n; j++) {
        double f0 = chart->grid.grid[i0 * chart->grid.n_mag + j];
        double f1 = chart->grid.grid[i1 * chart->grid.n_mag + j];
        mag_db_out[j] = chart->grid.mag_min + j * chart->grid.mag_step;
        cl_mag_out[j] = (1.0 - t_phase) * f0 + t_phase * f1;
    }
    return n;
}