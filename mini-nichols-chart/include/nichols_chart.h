/**
 * nichols_chart.h — Nichols Chart Core Definitions
 *
 * The Nichols chart is a frequency-domain graphical tool that plots
 * open-loop magnitude (dB) vs. open-loop phase (degrees) on a rectangular
 * grid, with superimposed constant closed-loop magnitude (M-circles) and
 * constant closed-loop phase (N-circles) contours.
 *
 * Invented by Nathaniel B. Nichols (1947), from the MIT Radiation
 * Laboratory, the chart enables direct visual determination of the
 * closed-loop frequency response from open-loop L(jω) = G(jω)H(jω).
 *
 * Closed-loop relationship: T(s) = L(s) / (1 + L(s))
 *
 * Reference:
 *   - Nichols, N.B., "Frequency Response Methods", Trans. AIEE (1947)
 *   - James, Nichols, Phillips, "Theory of Servomechanisms" (1947)
 *   - Ogata, "Modern Control Engineering" (2010), Ch.8
 *   - Franklin, Powell, Emami-Naeini, "Feedback Control" (2019), Ch.6
 *
 * Course Mapping:
 *   - MIT 6.302: Nichols chart closed-loop analysis
 *   - Stanford ENGR105: Graphical frequency-domain design
 *   - Berkeley ME132: Nichols chart interpretation
 *   - ETH 151-0591: Frequenzkennlinienverfahren
 *
 * Knowledge Levels Covered:
 *   L1: Nichols chart definition, coordinate system, M/N mapping
 *   L2: Closed-loop performance via open-loop shape
 *   L3: Complex mapping L→L/(1+L), dB/logarithmic coordinates
 *   L5: Chart generation and grid computation
 */

#ifndef NICHOLS_CHART_H
#define NICHOLS_CHART_H

#include <stddef.h>
#include <complex.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ────────────────────────────────────────────────────────────────── */
/* L1: Core Data Types — Nichols Chart Coordinate System              */
/* ────────────────────────────────────────────────────────────────── */

/** Phase range for Nichols chart (degrees) */
#define NICHOLS_PHASE_MIN_DEG  (-360.0)
#define NICHOLS_PHASE_MAX_DEG  (0.0)
#define NICHOLS_DEFAULT_PHASE_MIN  (-360.0)
#define NICHOLS_DEFAULT_PHASE_MAX  (0.0)

/** Magnitude range for Nichols chart (dB) */
#define NICHOLS_MAG_MIN_DB    (-40.0)
#define NICHOLS_MAG_MAX_DB    (40.0)
#define NICHOLS_DEFAULT_MAG_MIN    (-40.0)
#define NICHOLS_DEFAULT_MAG_MAX    (40.0)

/** Default grid resolution */
#define NICHOLS_DEFAULT_PHASE_STEP  (1.0)
#define NICHOLS_DEFAULT_MAG_STEP    (0.5)

/**
 * struct NicholsPoint — A single point on the Nichols chart.
 *
 * L1 Definition:
 *   A point in the Nichols plane is defined by the open-loop
 *   frequency response L(jω) at a specific frequency ω.
 *
 *   - mag_db:  20*log10(|L(jω)|)
 *   - phase_deg: ∠L(jω) in degrees
 *   - omega: the angular frequency ω (rad/s)
 *   - closed_loop_mag_db: |T(jω)| in dB
 *   - closed_loop_phase_deg: ∠T(jω) in degrees
 */
typedef struct {
    double mag_db;
    double phase_deg;
    double omega;
    double closed_loop_mag_db;
    double closed_loop_phase_deg;
} NicholsPoint;

/**
 * struct NicholsGrid — Discretized Nichols chart grid.
 *
 * A uniform rectangular grid covering the phase-magnitude plane.
 * grid[i*n_mag + j] stores the closed-loop |T| in dB at open-loop
 * coordinates (phase_i, mag_j).
 */
typedef struct {
    double phase_min;
    double phase_max;
    double mag_min;
    double mag_max;
    double phase_step;
    double mag_step;
    size_t n_phase;
    size_t n_mag;
    double *grid;
} NicholsGrid;

/**
 * struct NicholsChart — Complete Nichols chart with M/N contours.
 *
 * L1 Definition:
 *   The Nichols chart is the coordinate system (|L|_dB × ∠L_deg)
 *   with superimposed M-circles and N-circles to read closed-loop
 *   response directly from open-loop frequency response data.
 *
 * L2 Concept:
 *   The chart embodies feedback design: closed-loop performance
 *   is determined by where the open-loop curve lies relative to
 *   M and N contours. The designer shapes L(jω) to stay away from
 *   high-M regions and follow desirable N trajectories.
 */
typedef struct {
    NicholsGrid grid;
    size_t n_m_circles;
    double *m_levels;
    size_t n_n_circles;
    double *n_levels;
    double phase_min;
    double phase_max;
    double mag_min;
    double mag_max;
} NicholsChart;

/* ────────────────────────────────────────────────────────────────── */
/* L1: Coordinate Transform Functions                                  */
/* ────────────────────────────────────────────────────────────────── */

/** Linear magnitude to dB: dB = 20*log10(|L|). Returns -INFINITY for mag_linear ≤ 0. */
double mag_linear_to_db(double mag_linear);

/** dB to linear magnitude: |L| = 10^(dB/20). */
double mag_db_to_linear(double mag_db);

/** Convert complex L(jω) to NicholsPoint. */
NicholsPoint nichols_from_complex(double complex L, double omega);

/** Convert NicholsPoint back to complex L(jω). */
double complex nichols_to_complex(const NicholsPoint *np);

/** Normalize phase to [-360°, 0°] Nichols range. */
double nichols_normalize_phase_deg(double phase_deg);

/** Compute T(jω) = L/(1+L). Returns HUGE_VAL+I*HUGE_VAL at L=-1. */
double complex nichols_compute_closed_loop(double complex L);

/** |T| in dB = 20*log10(|L/(1+L)|). */
double nichols_closed_loop_mag_db(double complex L);

/** ∠T in degrees = atan2(Im(T), Re(T))*180/π. */
double nichols_closed_loop_phase_deg(double complex L);

/** Check if (phase_deg, mag_db) is inside chart bounds. Returns 1 if in bounds. */
int nichols_point_in_bounds(const NicholsChart *chart,
                             double phase_deg, double mag_db);

/* ────────────────────────────────────────────────────────────────── */
/* L2: NicholsChart Lifecycle and API                                 */
/* ────────────────────────────────────────────────────────────────── */

/** Create NicholsChart with defaults: phase [-360,0]°, mag [-40,+40] dB. */
NicholsChart *nichols_chart_create(void);

/** Create NicholsChart with custom ranges and step sizes. */
NicholsChart *nichols_chart_create_custom(
    double phase_min, double phase_max,
    double mag_min,    double mag_max,
    double phase_step, double mag_step);

/** Free all memory. */
void nichols_chart_destroy(NicholsChart *chart);

/**
 * Compute closed-loop magnitude grid.
 *
 * For each grid point: |T|_dB = 20*log10(|L/(1+L)|).
 * This is the core computation generating M/N contour data.
 *
 * L3 Math: f(L)=L/(1+L) is the Cayley transform; |T|<1 iif Re(L)>-1/2.
 *
 * Complexity: O(n_phase * n_mag)
 */
void nichols_chart_compute_grid(NicholsChart *chart);

/** Bilinear interpolation lookup of |T| in dB. Returns NAN if OOB. */
double nichols_chart_lookup_cl_mag(
    const NicholsChart *chart,
    double phase_deg,
    double mag_db);

/** Profile at constant open-loop magnitude: |T| vs phase. */
size_t nichols_chart_profile_at_mag_db(
    const NicholsChart *chart,
    double mag_db,
    double *phase_out,
    double *cl_mag_out,
    size_t max_points);

/** Profile at constant open-loop phase: |T| vs magnitude. */
size_t nichols_chart_profile_at_phase(
    const NicholsChart *chart,
    double phase_deg,
    double *mag_db_out,
    double *cl_mag_out,
    size_t max_points);

#ifdef __cplusplus
}
#endif

#endif /* NICHOLS_CHART_H */