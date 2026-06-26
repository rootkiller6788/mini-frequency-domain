/**
 * nyquist_margin.h — Nyquist-Based and Disk Margin Analysis
 *
 * Extends classical gain/phase margins to the Nyquist-based
 * framework. The Nyquist plot provides a geometrically intuitive
 * interpretation: stability margins are distances from the
 * critical point -1+j0 along various directions.
 *
 * Key concepts (L1-L4):
 *   - Vector margin:     min_ω |L(jω) + 1| = 1/Ms
 *   - Disk margin:       Largest disk centered at 1+j0 that excludes
 *                         the Nyquist plot → simultaneous GM/PM bound
 *   - Nichols chart margin: Margin on Nichols (gain/phase) plane
 *   - Inverse Nyquist margin: Stability from inverse Nyquist (1/L)
 *   - Return difference: I + L(jω), used in sensitivity analysis
 *   - Return ratio:      L(jω), the loop transfer itself
 *
 * Disk Margin Theory (L4):
 *   The symmetric disk margin is the radius of the largest circle
 *   centered at (1, 0) on the Nyquist plane that the Nyquist
 *   contour does not enter. It guarantees simultaneous gain and
 *   phase margin:
 *     GM_disk = (1 + r)/(1 - r),  PM_disk = 2·arcsin(r/2)
 *   where r is the disk radius.
 *
 * Reference:
 *   - Skogestad & Postlethwaite (2005), Ch.2, Ch.7
 *   - Doyle, Francis, Tannenbaum (1992), Ch.3-4
 *   - Blight, Dailey, Gangsaas (1994) "Practical control law design"
 *   - Bates & Postlethwaite (2002) "Robust Multivariable Control"
 *   - Tits & Balakrishnan (2004) "Disk margins"
 *
 * Course Mapping:
 *   - MIT 6.302: Nyquist criterion, vector margin
 *   - Stanford ENGR210B: Disk margins for robust control
 *   - Caltech CDS 212: Robustness analysis via margins
 *   - ETH 151-0563: Mehrgrössenregelung und Robustheit
 *   - Cambridge 4F2: Robust stability margins
 *
 * Knowledge Levels:
 *   L1: Vector margin, disk margin, return difference
 *   L2: Robustness from Nyquist distance
 *   L3: Complex plane geometry, conformal mapping
 *   L4: Small gain theorem, Nyquist criterion
 *   L5: Disk margin computation, Nichols envelope
 */

#ifndef NYQUIST_MARGIN_H
#define NYQUIST_MARGIN_H

#include "gain_phase_margin.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* L1: Disk Margin Structures                                          */
/* ------------------------------------------------------------------ */

/**
 * struct DiskMargin — Disk-based simultaneous gain/phase margin.
 *
 * A disk of radius r centered at c = (1, 0) on the Nyquist plane
 * that does not intersect the Nyquist locus provides:
 *   - Guaranteed gain margin:    (c+r)/(c-r) upward, (c-r)/(c+r) downward
 *   - Guaranteed phase margin:   ±2·arcsin(r/(2c))
 *
 * The symmetric disk (centered at 1+j0) gives:
 *   GM_up = (1+r)/(1-r),  GM_down = (1-r)/(1+r)
 *   PM = 2·arcsin(r/2)
 *
 * The general disk at center x+j0 (x > 0) models asymmetric gain
 * uncertainty that is more realistic for many applications.
 */
typedef struct {
    double radius;             /* Disk radius on Nyquist plane */
    double center_real;        /* Center real coordinate (typ. 1.0) */
    double center_imag;        /* Center imag coordinate (typ. 0.0) */
    double gm_up;              /* Upper gain margin = (c+r)/(c-r) */
    double gm_down;            /* Lower gain margin = (c-r)/(c+r) */
    double gm_up_db;           /* Upper GM in dB */
    double gm_down_db;         /* Lower GM in dB */
    double pm_deg;             /* Guaranteed phase margin (degrees) */
    double pm_rad;             /* Guaranteed phase margin (radians) */
    double omega_critical;     /* Frequency where margin is binding (rad/s) */
    int    binding_direction;  /* 0=upper GM, 1=lower GM, 2=PM */
    int    is_symmetric;       /* 1 if center is at (1, 0) */
} DiskMargin;

/**
 * struct NicholsMargin — Margin computed from Nichols plane.
 *
 * The Nichols chart plots |L| (dB) vs ∠L (degrees). Margins are
 * defined by distance to the -180° / 0 dB point. The Nichols plane
 * reveals closed-loop resonance (M-circles) and is widely used in
 * aerospace control design (MIL-F-8785, MIL-F-9490).
 *
 * On the Nichols chart:
 *   - Gain margin:      dB distance to 0 dB at -180° phase
 *   - Phase margin:     degree distance to -180° at 0 dB
 *   - M-peak:           Maximum closed-loop magnitude (from M-contours)
 *   - Nichols envelope: 3 dB or 6 dB resonance bounds
 */
typedef struct {
    double gm_db;              /* Gain margin from Nichols (dB) */
    double pm_deg;             /* Phase margin from Nichols (degrees) */
    double m_peak_db;          /* Closed-loop resonance peak (dB) */
    double omega_m_peak;       /* Frequency of M-peak (rad/s) */
    double nichols_phase_at_0dB;   /* Phase at 0 dB crossing (degrees) */
    double nichols_gain_at_neg180; /* Gain at -180° crossing (dB) */
    int    within_6dB_envelope;    /* 1 if closed-loop |T| ≤ 6 dB */
    int    within_3dB_envelope;    /* 1 if closed-loop |T| ≤ 3 dB */
} NicholsMargin;

/**
 * struct ReturnDifference — Return difference I + L and related.
 *
 * Return difference matrix: F(jω) = I + L(jω)
 *   - σ_min(F) → inverse of Ms (robustness indicator)
 *   - σ_max(F) → related to noise amplification
 *
 * These are central to robustness analysis via the small-gain
 * theorem and structured singular value framework.
 */
typedef struct {
    double *sigma_min;         /* Min singular value of I+L at each ω */
    double *sigma_max;         /* Max singular value of I+L at each ω */
    double  min_overall;       /* min_ω σ_min(I+L) = 1/Ms */
    double  omega_min_sigma;   /* ω at which σ_min is minimized */
    size_t  n;                 /* Number of frequency points */
} ReturnDifference;

/* ------------------------------------------------------------------ */
/* L4: Nyquist Criterion Structures                                    */
/* ------------------------------------------------------------------ */

/**
 * enum NyquistResult — Classification of Nyquist analysis result.
 */
typedef enum {
    NYQUIST_STABLE      = 0,   /* N = -P₀, closed-loop stable */
    NYQUIST_UNSTABLE    = 1,   /* N ≠ -P₀, closed-loop unstable */
    NYQUIST_MARGINAL    = 2,   /* Passes through -1+j0 */
    NYQUIST_UNDEFINED   = 3    /* Cannot determine */
} NyquistResult;

/**
 * struct NyquistAnalysis — Complete Nyquist stability analysis.
 */
typedef struct {
    NyquistResult result;       /* Stability verdict */
    int    encirclements;       /* N: net CCW encirclements of -1 */
    int    open_loop_rhp;       /* P₀: open-loop RHP poles */
    double vector_margin;       /* Minimum distance to -1 */
    double omega_vector_margin; /* ω at vector margin minimum */
    double gm_db;               /* Nyquist-derived gain margin */
    double pm_deg;              /* Nyquist-derived phase margin */
    double min_radius;          /* Minimum distance from origin to Nyquist */
    int    n_crossings_real;    /* Negative real axis crossings */
    double *crossing_freqs;     /* Frequencies at crossings */
    int    n_crossing_freqs;    /* Number of crossing frequencies stored */
} NyquistAnalysis;

/* ------------------------------------------------------------------ */
/* L5: Disk Margin Computation                                         */
/* ------------------------------------------------------------------ */

/**
 * compute_symmetric_disk_margin — Compute symmetric disk around (1,0).
 *
 * Finds the largest radius r such that the circle centered at (1,j0)
 * with radius r does not intersect the Nyquist locus.
 *
 * Algorithm: For each frequency point, the distance to (1,j0) is |L+1|.
 * The disk radius is r = min_ω |L(jω) + 1| = vector margin.
 * Then GM_up = (1+r)/(1-r), GM_down = (1-r)/(1+r), PM = 2·arcsin(r/2).
 *
 * @param L          Loop frequency response
 * @param dm         Output disk margin
 * @return           0 on success, -1 on error (invalid input)
 */
int compute_symmetric_disk_margin(const FrequencyResponse *L, DiskMargin *dm);

/**
 * compute_asymmetric_disk_margin — Compute disk at arbitrary center x.
 *
 * Models asymmetric gain uncertainty where gain increase margin
 * may differ from gain decrease margin. Center at x > 0 on real axis.
 *
 * For center x: r = min_ω |L(jω) - x + 1|? No, the general disk
 * is centered at x+j0, and the disk must not intersect Nyquist.
 * The guaranteed margins are computed from the largest disk
 * that fits between the Nyquist plot and point (1,0).
 *
 * @param L          Loop frequency response
 * @param center     Center coordinate on real axis (>0)
 * @param dm         Output disk margin
 * @return           0 on success
 */
int compute_asymmetric_disk_margin(const FrequencyResponse *L,
                                   double center, DiskMargin *dm);

/**
 * compute_nichols_margin — Compute margins on Nichols chart.
 *
 * Interpolates gain-phase data to find exact 0 dB and -180°
 * crossings on the Nichols plane.
 *
 * @param L          Loop frequency response
 * @param nm         Output Nichols margin data
 * @return           0 on success
 */
int compute_nichols_margin(const FrequencyResponse *L, NicholsMargin *nm);

/**
 * compute_return_difference — Compute I+L and its singular values.
 *
 * For SISO, σ_min(I+L) = |1+L|, σ_max(I+L) = |1+L| (identical).
 * This function provides the framework for MIMO extension.
 *
 * @param L          Loop frequency response
 * @param rd         Output return difference data (caller must free sigma arrays)
 * @return           0 on success
 */
int compute_return_difference(const FrequencyResponse *L, ReturnDifference *rd);

/**
 * return_difference_free — Free return difference arrays.
 */
void return_difference_free(ReturnDifference *rd);

/* ------------------------------------------------------------------ */
/* L4: Nyquist Stability Analysis                                      */
/* ------------------------------------------------------------------ */

/**
 * analyze_nyquist_stability — Full Nyquist stability analysis.
 *
 * Computes encirclements, determines stability per Nyquist criterion,
 * and extracts margins directly from Nyquist locus geometry.
 *
 * For a system with P₀ open-loop RHP poles:
 *   N = net CCW encirclements of -1+j0
 *   Z = P₀ + N = number of closed-loop RHP poles
 *   Closed-loop stable iff Z = 0, i.e., N = -P₀
 *
 * @param L             Loop frequency response (must cover 0 to ∞)
 * @param open_loop_rhp Number of open-loop RHP poles (P₀)
 * @param na            Output Nyquist analysis
 * @return              0 on success
 */
int analyze_nyquist_stability(const FrequencyResponse *L,
                              int open_loop_rhp, NyquistAnalysis *na);

/**
 * nyquist_analysis_free — Free NyquistAnalysis internal arrays.
 */
void nyquist_analysis_free(NyquistAnalysis *na);

/**
 * count_encirclements — Count encirclements of -1+j0 by Nyquist locus.
 *
 * Uses winding number algorithm: sum of angle increments around
 * the critical point. Positive = CCW encirclements.
 *
 * @param L          Loop frequency response (sorted ω)
 * @param n_enc      Output: net encirclements
 * @return           0 on success
 */
int count_encirclements(const FrequencyResponse *L, int *n_enc);

/* ------------------------------------------------------------------ */
/* L5: Inverse Nyquist and Inverse Margins                             */
/* ------------------------------------------------------------------ */

/**
 * compute_inverse_nyquist_margins — Margins from inverse Nyquist (1/L).
 *
 * The inverse Nyquist plot (1/L(jω)) maps gain/phase margins to
 * distance from -1+j0 along different axes. Useful for MIMO
 * generalizations and for analyzing constant-M and constant-N circles.
 *
 * @param L          Loop frequency response
 * @param gm_db      Output gain margin (dB)
 * @param pm_deg     Output phase margin (degrees)
 * @return           0 on success
 */
int compute_inverse_nyquist_margins(const FrequencyResponse *L,
                                    double *gm_db, double *pm_deg);

/* ------------------------------------------------------------------ */
/* L2: Margin Relationship Checks                                      */
/* ------------------------------------------------------------------ */

/**
 * verify_gm_pm_consistency — Check GM/PM are consistent with Nyquist.
 *
 * Verifies that GM and PM computed from Bode data are consistent
 * with the geometry of the Nyquist plot. Reports discrepancy.
 *
 * @param L          Loop frequency response
 * @param gm_db      GM from Bode method
 * @param pm_deg     PM from Bode method
 * @param tolerance  Allowed discrepancy (e.g., 1.0 dB, 2.0 deg)
 * @return           1 if consistent, 0 if inconsistent
 */
int verify_gm_pm_consistency(const FrequencyResponse *L,
                              double gm_db, double pm_deg,
                              double tolerance_db, double tolerance_deg);

/**
 * compute_sensitivity_peak_from_margins — Estimate Ms from GM/PM.
 *
 * Approximate upper bound: Ms ≤ 1 / min{|1+L(jω)|}
 * For typical systems: Ms ≈ 1/sin(PM/2) (worst-case)
 *
 * @param gm_db      Gain margin (dB)
 * @param pm_deg     Phase margin (degrees)
 * @return           Estimated Ms (sensitivity peak)
 */
double compute_sensitivity_peak_from_margins(double gm_db, double pm_deg);

#ifdef __cplusplus
}
#endif

#endif /* NYQUIST_MARGIN_H */
