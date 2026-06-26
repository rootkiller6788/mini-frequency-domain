/**
 * gain_phase_margin.h — Gain and Phase Margin Core Definitions
 *
 * Gain margin (GM) and phase margin (PM) are the two primary measures of
 * relative stability for SISO feedback systems. They quantify how much
 * uncertainty in gain or phase a system can tolerate before instability.
 *
 * Key Definitions (L1):
 *   - Gain Margin:      GM = 1/|L(jω_pc)|  where ∠L(jω_pc) = -180°
 *     In dB:            GM_dB = -20·log₁₀|L(jω_pc)|
 *   - Phase Margin:     PM = 180° + ∠L(jω_gc)  where |L(jω_gc)| = 1 (0 dB)
 *   - Gain Crossover:   ω_gc such that |L(jω_gc)| = 1
 *   - Phase Crossover:   ω_pc such that ∠L(jω_pc) = -180° (mod 360°)
 *   - Delay Margin:      DM = PM / ω_gc  (in seconds)
 *   - Vector Margin:     Minimum distance from -1 on Nyquist plot
 *
 * Reference:
 *   - Ogata "Modern Control Engineering" (2010), Ch.10
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6
 *   - Astrom & Murray "Feedback Systems" (2008), Ch.9
 *   - Skogestad & Postlethwaite (2005), Ch.2
 *   - Nise "Control Systems Engineering" (2019), Ch.11
 *
 * Course Mapping:
 *   - MIT 6.302: Stability margins, Bode criterion
 *   - Stanford ENGR105: Relative stability, margin tradeoffs
 *   - Berkeley ME132: Gain/phase margin interpretation
 *   - Caltech CDS 101/110: Stability margins fundamentals
 *   - ETH 151-0591: Stabilitätsreserve
 *   - Cambridge 3F2: Classical stability margins
 *   - Georgia Tech ECE 6550: Nyquist-based margins
 *   - Purdue ME 575: Industrial margin specifications
 *   - Tsinghua 自动控制原理: 幅值裕度与相角裕度
 *
 * Knowledge Levels Covered:
 *   L1: GM, PM, crossover frequencies, delay margin, vector margin
 *   L2: Relative stability, robustness interpretation
 *   L3: Complex log-magnitude, argument evaluation
 *   L5: Numerical crossover detection, margin computation
 */

#ifndef GAIN_PHASE_MARGIN_H
#define GAIN_PHASE_MARGIN_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L1: Frequency Response Data Structure                               */
/* ------------------------------------------------------------------ */

/**
 * struct FrequencyResponse — Sampled frequency response of a system.
 *
 * For a system G(s), the frequency response is G(jω) evaluated at
 * a set of frequencies ω[0..n-1]. Complex values are stored as
 * (real, imag), (magnitude, phase) pairs for computational convenience.
 *
 * Both polar and rectangular forms are precomputed to avoid redundant
 * trig/hypot calls during margin search algorithms.
 */
typedef struct {
    double *omega;        /* rad/s, frequency vector [n] */
    double *real_part;    /* Re[G(jω)], rectangular [n] */
    double *imag_part;    /* Im[G(jω)], rectangular [n] */
    double *magnitude;    /* |G(jω)|, linear scale [n] */
    double *phase;        /* ∠G(jω), radians in [-π, π] [n] */
    size_t  n;            /* Number of frequency points */
    size_t  capacity;     /* Allocated capacity */
    int     owned;        /* 1 if this struct owns the memory */
} FrequencyResponse;

/**
 * enum MarginUnit — Units for expressing gain margin.
 */
typedef enum {
    MARGIN_LINEAR = 0,    /* GM as dimensionless ratio */
    MARGIN_DB     = 1,    /* GM in dB: 20·log₁₀(GM) */
    MARGIN_BOTH   = 2     /* Both representations stored */
} MarginUnit;

/* ------------------------------------------------------------------ */
/* L1: Gain Margin Structure                                           */
/* ------------------------------------------------------------------ */

/**
 * struct GainMargin — Gain margin with complete diagnostic data.
 *
 * Gain margin is evaluated at the phase crossover frequency ω_pc
 * where ∠L(jω_pc) = -180° (or equivalently, the first crossing of
 * the negative real axis on the Nyquist plot).
 *
 * For a minimum-phase system:
 *   GM > 1 (GM_dB > 0 dB) → stable closed-loop
 *   GM = 1 (GM_dB = 0 dB) → marginally stable
 *   GM < 1 (GM_dB < 0 dB) → unstable closed-loop
 *
 * For systems with multiple phase crossovers, multiple GM values
 * may exist; gm_stability_determines which crossing is critical.
 */
typedef struct {
    double gm_linear;           /* GM as ratio (dimensionless) */
    double gm_db;               /* GM in dB = 20·log₁₀(gm_linear) */
    double omega_phase_cross;   /* Phase crossover frequency (rad/s) */
    double phase_at_cross;      /* Phase at crossing (should be ±π rad) */
    double mag_at_cross;        /* |L(jω_pc)| (linear) */
    int    crossing_index;      /* Index in frequency vector */
    int    n_crossings;         /* Number of -180° crossings found */
    int    is_conditional;      /* 1 if system is conditionally stable */
    double min_gm_db;           /* Minimum GM across all crossings */
    double max_gm_db;           /* Maximum GM across all crossings */
} GainMargin;

/* ------------------------------------------------------------------ */
/* L1: Phase Margin Structure                                          */
/* ------------------------------------------------------------------ */

/**
 * struct PhaseMargin — Phase margin with complete diagnostic data.
 *
 * Phase margin is evaluated at the gain crossover frequency ω_gc
 * where |L(jω_gc)| = 1 (0 dB). It measures the additional phase lag
 * that would bring the Nyquist plot exactly to -1.
 *
 * Typical design specifications:
 *   PM ≥ 30° — minimum for adequate robustness
 *   PM ≥ 45° — good robustness, reasonable overshoot
 *   PM ≥ 60° — conservative design, low overshoot
 *   PM <  0° — unstable closed-loop
 *
 * PM ≈ 100·ζ for second-order dominant systems (ζ < 0.7).
 */
typedef struct {
    double pm_deg;              /* Phase margin in degrees */
    double pm_rad;              /* Phase margin in radians */
    double omega_gain_cross;    /* Gain crossover frequency (rad/s) */
    double phase_at_cross;      /* ∠L(jω_gc) in degrees */
    double mag_at_cross;        /* |L(jω_gc)| (~1.0, but may differ from
                                   numerical error) */
    int    crossing_index;      /* Index in frequency vector */
    int    n_crossings;         /* Number of 0 dB crossings found */
    int    is_conditional;      /* 1 if multiple gain crossings exist */
    double delay_margin;        /* DM = PM_rad / ω_gc (seconds) */
    double pm_45_ratio;         /* PM/45°, normalized measure */
} PhaseMargin;

/* ------------------------------------------------------------------ */
/* L1: Combined Stability Margins                                      */
/* ------------------------------------------------------------------ */

/**
 * struct StabilityMargins — Complete stability margin assessment.
 *
 * Combines gain margin, phase margin, delay margin, and vector margin
 * into a single structure for comprehensive stability evaluation.
 *
 * Includes quality flags for margin adequacy against typical
 * industrial standards (GM ≥ 6 dB, PM ≥ 30° per Skogestad).
 */
typedef struct {
    GainMargin   gm;            /* Gain margin data */
    PhaseMargin  pm;            /* Phase margin data */
    double       vector_margin; /* Min distance from -1+j0 on Nyquist */
    double       sensitivity_peak; /* Ms = max_ω |1/(1+L(jω))| */
    double       compl_sens_peak;  /* Mt = max_ω |L(jω)/(1+L(jω))| */
    int          gm_adequate;   /* 1 if GM ≥ 6 dB */
    int          pm_adequate;   /* 1 if PM ≥ 30° */
    int          margins_ok;    /* 1 if both GM and PM are adequate */
    int          is_stable;     /* 1 if closed-loop stable (per margins) */
    const char  *stability_label; /* Text description */
} StabilityMargins;

/* ------------------------------------------------------------------ */
/* L1: Delay Margin Structure                                          */
/* ------------------------------------------------------------------ */

/**
 * struct DelayMargin — Pure time delay stability margin.
 *
 * A pure delay e^{-τs} adds phase lag = -τ·ω without changing gain.
 * The maximum delay the system can tolerate before instability is:
 *   τ_max = PM / ω_gc
 * where PM is in radians and ω_gc is the gain crossover frequency.
 *
 * For systems with multiple gain crossovers, the most restrictive
 * delay margin is computed.
 */
typedef struct {
    double max_delay_s;         /* Maximum tolerable delay (seconds) */
    double omega_critical;      /* ω_gc used for computation (rad/s) */
    double phase_margin_rad;    /* PM used (radians) */
    int    binding_crossing;    /* Which gain crossing is binding */
} DelayMargin;

/* ------------------------------------------------------------------ */
/* L1: Vector Margin Structure                                         */
/* ------------------------------------------------------------------ */

/**
 * struct VectorMargin — Minimum distance from Nyquist to -1.
 *
 * Vector margin = min_ω |L(jω) - (-1)| = min_ω |1 + L(jω)|
 * = 1 / Ms, where Ms is the sensitivity peak.
 *
 * Larger vector margin → greater robustness (inverse of Ms).
 */
typedef struct {
    double vm;                  /* Vector margin (minimum distance to -1) */
    double omega_vm;            /* Frequency at which VM occurs (rad/s) */
    double real_at_vm;          /* Re[L(jω_vm)] */
    double imag_at_vm;          /* Im[L(jω_vm)] */
    double ms;                  /* Ms = 1/VM, sensitivity peak */
    int    is_convex;           /* 1 if Nyquist is convex near -1 */
} VectorMargin;

/* ------------------------------------------------------------------ */
/* L2: Margin Classification                                           */
/* ------------------------------------------------------------------ */

/**
 * enum MarginQuality — Qualitative margin assessment.
 */
typedef enum {
    MARGIN_QUALITY_EXCELLENT = 0,  /* GM ≥ 12 dB, PM ≥ 60° */
    MARGIN_QUALITY_GOOD     = 1,   /* GM ≥ 8 dB, PM ≥ 45° */
    MARGIN_QUALITY_ADEQUATE = 2,   /* GM ≥ 6 dB, PM ≥ 30° */
    MARGIN_QUALITY_MARGINAL = 3,   /* GM ≥ 3 dB, PM ≥ 15° */
    MARGIN_QUALITY_POOR     = 4,   /* GM ≥ 0 dB, PM ≥ 0° but below marginal */
    MARGIN_QUALITY_UNSTABLE = 5    /* GM < 0 dB or PM < 0° */
} MarginQuality;

/**
 * enum StabilityType — Type of stability based on margins.
 */
typedef enum {
    STABILITY_STABLE_MIN_PHASE   = 0,  /* Stable, minimum-phase */
    STABILITY_STABLE_NON_MIN_PH  = 1,  /* Stable, non-minimum-phase */
    STABILITY_CONDITIONAL        = 2,  /* Conditionally stable */
    STABILITY_MARGINAL           = 3,  /* Marginally stable (pole on jω axis) */
    STABILITY_UNSTABLE           = 4   /* Unstable */
} StabilityType;

/* ------------------------------------------------------------------ */
/* L1: Core Margin Computation API                                     */
/* ------------------------------------------------------------------ */

/**
 * freq_response_alloc — Allocate a frequency response structure.
 *
 * @param n      Number of frequency points
 * @return       Allocated and zero-initialized structure
 *
 * Complexity: O(n) memory allocation
 */
FrequencyResponse *freq_response_alloc(size_t n);

/**
 * freq_response_free — Free a frequency response structure.
 *
 * @param fr     Structure to free (NULL-safe)
 *
 * Complexity: O(1) deallocation
 */
void freq_response_free(FrequencyResponse *fr);

/**
 * freq_response_compute_magnitude — Compute |·| from real/imag parts.
 *
 * Recomputes magnitude = hypot(real, imag) for all frequency points.
 * Also recomputes phase = atan2(imag, real).
 *
 * @param fr     Frequency response (modified in-place)
 * @return       0 on success, -1 on error (NULL or empty)
 *
 * Complexity: O(n)
 */
int freq_response_compute_magnitude(FrequencyResponse *fr);

/**
 * freq_response_compute_dB — Convert magnitude to dB.
 *
 * @param mag    Input magnitude (linear)
 * @return       20·log₁₀(mag), with -200 dB floor for mag < 1e-10
 */
double freq_response_mag_to_db(double mag);

/**
 * freq_response_db_to_mag — Convert dB to linear magnitude.
 *
 * @param db     dB value
 * @return       10^(db/20)
 */
double freq_response_db_to_mag(double db);

/**
 * compute_gain_margin — Compute gain margin from frequency response.
 *
 * Searches for phase crossover frequencies (where ∠L = -180° ± 5°)
 * and evaluates |L| at those frequencies. For conditionally stable
 * systems, reports the minimum upward and downward gain margins.
 *
 * Algorithm (L5): Phase crossing detection via zero-crossing of
 * Im[L] with sign change, refined by linear interpolation.
 *
 * @param L      Open-loop frequency response L(jω)
 * @param gm     Output gain margin structure
 * @return       0 on success, -1 if no crossing found, -2 on error
 */
int compute_gain_margin(const FrequencyResponse *L, GainMargin *gm);

/**
 * compute_phase_margin — Compute phase margin from frequency response.
 *
 * Searches for gain crossover frequencies (where |L| = 1, i.e., 0 dB)
 * and evaluates ∠L at those frequencies.
 *
 * Algorithm (L5): Gain crossing detection via zero-crossing of
 * |L| - 1 with sign change, refined by linear interpolation.
 *
 * @param L      Open-loop frequency response L(jω)
 * @param pm     Output phase margin structure
 * @return       0 on success, -1 if no crossing found, -2 on error
 */
int compute_phase_margin(const FrequencyResponse *L, PhaseMargin *pm);

/**
 * compute_stability_margins — Compute all stability margins at once.
 *
 * Computes GM, PM, vector margin, and Ms/Mt peaks in a single pass
 * over the frequency response data for efficiency.
 *
 * @param L      Open-loop frequency response L(jω)
 * @param sm     Output combined stability margins
 * @return       0 on success, <0 on error
 */
int compute_stability_margins(const FrequencyResponse *L, StabilityMargins *sm);

/**
 * compute_delay_margin — Compute maximum tolerable time delay.
 *
 * τ_max = PM (rad) / ω_gc
 *
 * @param pm     Phase margin data (must have valid ω_gc)
 * @param dm     Output delay margin structure
 * @return       0 on success, -1 if ω_gc is zero or invalid
 */
int compute_delay_margin(const PhaseMargin *pm, DelayMargin *dm);

/**
 * compute_vector_margin — Compute minimum distance to -1 on Nyquist.
 *
 * VM = min_ω |L(jω) + 1|
 *
 * Uses linear interpolation between frequency samples to improve
 * accuracy near the minimum.
 *
 * @param L      Open-loop frequency response L(jω)
 * @param vm     Output vector margin structure
 * @return       0 on success, -1 on error
 */
int compute_vector_margin(const FrequencyResponse *L, VectorMargin *vm);

/* ------------------------------------------------------------------ */
/* L2: Margin Quality Assessment                                       */
/* ------------------------------------------------------------------ */

/**
 * classify_margin_quality — Classify margins per industrial standards.
 *
 * Classification thresholds:
 *   Excellent:  GM ≥ 12 dB AND PM ≥ 60°
 *   Good:       GM ≥ 8 dB  AND PM ≥ 45°
 *   Adequate:   GM ≥ 6 dB  AND PM ≥ 30°
 *   Marginal:   GM ≥ 3 dB  AND PM ≥ 15°
 *   Poor:       GM > 0 dB  AND PM > 0° but below Marginal
 *   Unstable:   GM ≤ 0 dB  OR  PM ≤ 0°
 *
 * @param gm_db  Gain margin in dB
 * @param pm_deg Phase margin in degrees
 * @return       MarginQuality enum value
 */
MarginQuality classify_margin_quality(double gm_db, double pm_deg);

/**
 * classify_stability_type — Determine stability type from margins.
 *
 * Uses GM sign, PM sign, presence of multiple crossings, and
 * minimum-phase check to classify stability.
 *
 * @param sm     Stability margins data
 * @param is_min_phase  1 if open-loop is minimum phase
 * @return       StabilityType enum value
 */
StabilityType classify_stability_type(const StabilityMargins *sm, int is_min_phase);

/**
 * margins_to_string — Convert margins to human-readable label.
 *
 * @param gm_db  Gain margin in dB
 * @param pm_deg Phase margin in degrees
 * @return       Statically allocated string
 */
const char *margins_to_string(double gm_db, double pm_deg);

/**
 * print_margins_report — Print comprehensive margin analysis to stdout.
 *
 * @param sm     Stability margins data
 */
void print_margins_report(const StabilityMargins *sm);

/* ------------------------------------------------------------------ */
/* L5: Crossover Detection Algorithms                                  */
/* ------------------------------------------------------------------ */

/**
 * find_gain_crossovers — Find all 0 dB crossing frequencies.
 *
 * Searches for frequencies where |L(jω)| crosses 1.0 (0 dB).
 * Returns indices i where (|L[i]|-1) * (|L[i+1]|-1) < 0.
 *
 * @param L            Frequency response
 * @param cross_idx    Output array of crossing indices (caller allocates)
 * @param max_cross    Maximum number of crossings to report
 * @param n_cross      Output: actual number found
 * @return             0 on success, <0 on error
 */
int find_gain_crossovers(const FrequencyResponse *L,
                         int *cross_idx, int max_cross, int *n_cross);

/**
 * find_phase_crossovers — Find all -180° phase crossings.
 *
 * Searches for frequencies where ∠L(jω) crosses ±π (mod 2π).
 * Uses Im[L] = 0 with Re[L] < 0 as primary detection, then
 * refines with sign-of-imag change detection.
 *
 * @param L            Frequency response
 * @param cross_idx    Output array of crossing indices
 * @param max_cross    Maximum number of crossings to report
 * @param n_cross      Output: actual number found
 * @return             0 on success, <0 on error
 */
int find_phase_crossovers(const FrequencyResponse *L,
                          int *cross_idx, int max_cross, int *n_cross);

/**
 * interpolate_crossover — Refine crossover frequency by interpolation.
 *
 * Uses linear interpolation in |L|² - 1 (for gain crossing) or
 * Im[L] (for phase crossing) to estimate the exact crossing frequency.
 *
 * @param L            Frequency response
 * @param idx          Index of crossing (between idx and idx+1)
 * @param mode         0 = gain crossing, 1 = phase crossing
 * @param omega_out    Refined crossover frequency estimate
 * @return             0 on success, -1 on error
 */
int interpolate_crossover(const FrequencyResponse *L, int idx, int mode,
                          double *omega_out);

/* ------------------------------------------------------------------ */
/* L2: Bandwidth and Crossover Relations                               */
/* ------------------------------------------------------------------ */

/**
 * find_bandwidth — Find closed-loop bandwidth from complementary sensitivity.
 *
 * Bandwidth ω_B: |T(jω_B)| = 1/√2 ≈ 0.707 (-3 dB).
 * For feedback systems, ω_B ≈ ω_gc for typical designs.
 *
 * @param T      Complementary sensitivity |T(jω)|
 * @return       Bandwidth ω_B in rad/s, -1 if not found
 */
double find_bandwidth(const FrequencyResponse *T);

/**
 * compute_margin_to_overshoot — Estimate step-response overshoot from PM.
 *
 * For second-order dominant systems:
 *   ζ ≈ PM(deg)/100   (for PM < 70°)
 *   OS% = 100 · exp(-π·ζ/√(1-ζ²))
 *
 * This is an approximation; actual overshoot depends on all poles/zeros.
 *
 * @param pm_deg Phase margin in degrees
 * @return       Estimated percent overshoot
 */
double compute_margin_to_overshoot(double pm_deg);

/**
 * compute_margin_to_damping — Estimate damping ratio from PM.
 *
 * @param pm_deg Phase margin in degrees
 * @return       Estimated damping ratio ζ
 */
double compute_margin_to_damping(double pm_deg);

/**
 * compute_required_pm_for_overshoot — Minimum PM for target overshoot.
 *
 * @param overshoot_percent  Maximum allowed percent overshoot (e.g., 10%)
 * @return                   Required phase margin in degrees
 */
double compute_required_pm_for_overshoot(double overshoot_percent);

#ifdef __cplusplus
}
#endif

#endif /* GAIN_PHASE_MARGIN_H */
