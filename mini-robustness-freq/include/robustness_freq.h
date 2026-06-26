/**
 * robustness_freq.h — Frequency Domain Robustness Metrics
 *
 * Defines core data structures and APIs for classical robustness
 * analysis in the frequency domain: gain margin, phase margin,
 * delay margin, vector margin (modulus margin), and disk margin.
 *
 * Reference:
 *   - Skogestad & Postlethwaite, "Multivariable Feedback Control" (2005), Ch.2
 *   - Doyle, Francis, Tannenbaum, "Feedback Control Theory" (1992), Ch.3
 *   - Åström & Murray, "Feedback Systems" (2008), Ch.9
 *
 * Course Mapping:
 *   - MIT 6.302: Classical frequency-domain robustness
 *   - Stanford ENGR105: Stability margins
 *   - Caltech CDS 110: Gain/phase margin interpretation
 *   - ETH 151-0591: Robustness metrics
 *
 * Knowledge Levels Covered:
 *   L1: Definitions of all robustness margins
 *   L2: Core concept of robustness quantification
 *   L4: Nyquist-based margin interpretation
 *   L5: Numerical computation algorithms
 */

#ifndef ROBUSTNESS_FREQ_H
#define ROBUSTNESS_FREQ_H

#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L1: Core Data Structures — Robustness Margins                      */
/* ------------------------------------------------------------------ */

/**
 * struct GainPhaseMargin — Classical SISO gain and phase margins.
 *
 * Definition (L1):
 *   Gain margin GM = 1/|L(jω_pc)| where ω_pc is the phase crossover
 *   frequency: ∠L(jω_pc) = -180°.
 *   Phase margin PM = 180° + ∠L(jω_gc) where ω_gc is gain crossover:
 *   |L(jω_gc)| = 1.
 *
 * Both are expressed in natural units (GM as ratio, PM in radians)
 * and engineering units (GM_dB, PM_deg).
 */
typedef struct {
    double gain_margin;         /**< GM as ratio (unitless), >1 for stable */
    double gain_margin_dB;      /**< GM in dB, 20*log10(gain_margin) */
    double phase_margin_rad;    /**< PM in radians */
    double phase_margin_deg;    /**< PM in degrees */
    double omega_pc;            /**< Phase crossover frequency [rad/s] */
    double omega_gc;            /**< Gain crossover frequency [rad/s] */
    int    converged;           /**< 1 if computation converged, 0 otherwise */
} GainPhaseMargin;

/**
 * struct DelayMargin — Time-delay robustness.
 *
 * Definition (L1):
 *   The maximum additional time delay τ_max the feedback loop can
 *   tolerate before instability: τ_max = PM / ω_gc.
 *
 * For a system with PM = 45° at ω_gc = 10 rad/s,
 * τ_max = (π/4) / 10 ≈ 0.0785 s.
 */
typedef struct {
    double delay_margin_sec;    /**< Maximum tolerable delay [seconds] */
    double phase_margin_rad;    /**< PM used for this computation */
    double omega_gc;            /**< Gain crossover frequency [rad/s] */
} DelayMargin;

/**
 * struct VectorMargin — Shortest distance from Nyquist locus to -1.
 *
 * Definition (L1):
 *   VM = min_ω |1 + L(jω)| = 1 / max_ω |S(jω)| = 1 / Ms
 *
 * where Ms = peak sensitivity. VM is the radius of the largest
 * circle centered at -1 that does not intersect the Nyquist plot.
 * VM ∈ (0, 1] for stable closed-loop systems.
 */
typedef struct {
    double vector_margin;       /**< VM = min|1+L(jω)| ∈ (0,1] */
    double Ms;                  /**< Peak sensitivity = 1/VM */
    double omega_vm;            /**< Frequency where minimum occurs [rad/s] */
} VectorMargin;

/**
 * struct DiskMargin — Disk-based stability margin.
 *
 * Definition (L1):
 *   The disk margin is the largest disk centered at -1 that does
 *   not intersect the Nyquist curve. It simultaneously captures
 *   both gain and phase uncertainty tolerance.
 *
 *   α = VM / |L(jω_vm)|  relates disk margin to relative uncertainty.
 *
 * Reference: Blight, Dailey, Gangsaas (1994), "Practical control law
 *   design for aircraft using multivariable techniques"
 */
typedef struct {
    double disk_margin_rad;     /**< Disk margin radius */
    double disk_center;         /**< Disk center on real axis, typically -1 */
    double guaranteed_gm_dB;    /**< Guaranteed gain margin from disk */
    double guaranteed_pm_deg;   /**< Guaranteed phase margin from disk */
    double worst_case_T;        /**< Worst-case complementary sensitivity peak */
} DiskMargin;

/**
 * struct RobustnessReport — Complete robustness summary.
 *
 * Aggregates all margin types into one report structure for
 * comprehensive analysis. Used as output by robustness_analyze().
 */
typedef struct {
    GainPhaseMargin gm_pm;      /**< Classical gain/phase margins */
    DelayMargin      delay;     /**< Time-delay margin */
    VectorMargin     vector;    /**< Vector margin (modulus margin) */
    DiskMargin       disk;      /**< Disk margin */
    double           Ms;        /**< Peak sensitivity */
    double           Mt;        /**< Peak complementary sensitivity */
    double           bandwidth; /**< Closed-loop bandwidth [rad/s] */
} RobustnessReport;

/* ------------------------------------------------------------------ */
/* Frequency response data representation                             */
/* ------------------------------------------------------------------ */

/**
 * struct FreqResponse — Complex frequency response at discrete frequencies.
 *
 * Represents L(jω_k) for k = 0,...,n-1. Used as input to all margin
 * computation functions.
 */
typedef struct {
    size_t           n;         /**< Number of frequency points */
    double          *omega;     /**< Frequency vector [rad/s], length n */
    double complex  *response;  /**< Complex response L(jω_k), length n */
} FreqResponse;

/**
 * struct FreqRange — Logarithmically spaced frequency grid specification.
 *
 * Used to generate frequency vectors for Bode/Nyquist analysis.
 * n_points logarithmically spaced between omega_min and omega_max.
 * omega_min = 10^log_min, omega_max = 10^log_max.
 */
typedef struct {
    double log_min;             /**< log10 of minimum frequency */
    double log_max;             /**< log10 of maximum frequency */
    int    n_points;            /**< Number of frequency points */
} FreqRange;

/* ------------------------------------------------------------------ */
/* L5: Margin Computation API                                         */
/* ------------------------------------------------------------------ */

/**
 * compute_gain_phase_margin — Compute classical gain and phase margins.
 *
 * Algorithm (L5):
 *   Uses bisection search on interpolated magnitude/phase data to
 *   find crossover frequencies, then computes GM and PM.
 *   O(n log(1/ε)) for n frequency points and tolerance ε.
 *
 * For systems with multiple crossovers, returns the smallest margin
 * (most conservative). If no crossover is found (e.g., for
 * unconditionally stable systems), GM = INFINITY.
 *
 * @param L       Open-loop frequency response L(jω)
 * @param gm_pm   Output: computed gain and phase margins
 * @return        0 on success, -1 if data invalid
 */
int compute_gain_phase_margin(const FreqResponse *L, GainPhaseMargin *gm_pm);

/**
 * compute_delay_margin — Maximum tolerable time delay.
 *
 * From the phase margin: τ_max = PM / ω_gc.
 * Returns INFINITY if phase margin is undefined (gain margin case).
 *
 * @param gm_pm   Previously computed gain/phase margins
 * @param dm      Output: computed delay margin
 * @return        0 on success, -1 if gm_pm invalid
 */
int compute_delay_margin(const GainPhaseMargin *gm_pm, DelayMargin *dm);

/**
 * compute_vector_margin — Shortest distance from Nyquist to -1.
 *
 * Scans all frequencies to find min |1 + L(jω_k)|.
 * The vector margin is a fundamentally superior robustness metric
 * to GM/PM because it captures simultaneous gain+phase perturbations.
 * O(n) scan.
 *
 * @param L       Open-loop frequency response L(jω)
 * @param vm      Output: computed vector margin
 * @return        0 on success, -1 if data invalid
 */
int compute_vector_margin(const FreqResponse *L, VectorMargin *vm);

/**
 * compute_disk_margin — Disk margin from Nyquist data.
 *
 * Computes the largest disk centered at -1 that does not intersect
 * the Nyquist curve. Uses iterative search. The disk margin D provides
 * simultaneous guaranteed GM and PM bounds.
 *
 * Guaranteed GM_dB ≥ 20 log10((1+D)/(1-D))
 * Guaranteed PM_deg ≥ 2 arcsin(D) * 180/π
 *
 * @param L       Open-loop frequency response L(jω)
 * @param dm_out  Output: computed disk margin
 * @return        0 on success, -1 if data invalid
 */
int compute_disk_margin(const FreqResponse *L, DiskMargin *dm_out);

/**
 * robustness_analyze — Full robustness analysis.
 *
 * Convenience function that computes all margin types and fills
 * a complete RobustnessReport. This is the primary user-facing API.
 *
 * @param L       Open-loop frequency response L(jω)
 * @param report  Output: complete robustness report
 * @return        0 on success, -1 if any computation failed
 */
int robustness_analyze(const FreqResponse *L, RobustnessReport *report);

/* ------------------------------------------------------------------ */
/* Frequency grid generation                                          */
/* ------------------------------------------------------------------ */

/**
 * freqresponse_alloc — Allocate a FreqResponse with specified size.
 *
 * @param n       Number of frequency points
 * @return        Pointer to allocated FreqResponse, or NULL on failure.
 *                Caller must call freqresponse_free().
 */
FreqResponse *freqresponse_alloc(size_t n);

/**
 * freqresponse_free — Free all memory associated with FreqResponse.
 *
 * @param fr      Pointer to FreqResponse to free (safe if NULL)
 */
void freqresponse_free(FreqResponse *fr);

/**
 * freqresponse_generate_log — Generate log-spaced frequency vector.
 *
 * Creates n_points logarithmically spaced frequencies from
 * 10^log_min to 10^log_max.
 *
 * @param range   Specification of frequency range
 * @param omegas  Output: allocated array of length range.n_points
 * @return        0 on success, -1 on invalid parameters
 */
int freqresponse_generate_log(const FreqRange *range, double **omegas,
                               size_t *n_out);

/**
 * print_robustness_report — Print human-readable robustness report.
 *
 * Outputs all margins with engineering units to stdout.
 */
void print_robustness_report(const RobustnessReport *report);

/* ------------------------------------------------------------------ */
/* Stability classification from margins                              */
/* ------------------------------------------------------------------ */

/**
 * classify_stability_from_margins — Stability verdict from margins.
 *
 * Returns stability classification based on all available margins.
 * Considers: gain margin, phase margin, vector margin, and
 * presence of RHP poles in L(s).
 *
 * @param report          Robustness report
 * @param rhs_poles_L     Number of open-loop RHP poles (0 for stable plant)
 * @return                String literal describing stability state
 */
const char *classify_stability_from_margins(const RobustnessReport *report,
                                             int rhs_poles_L);

/**
 * check_nyquist_encirclements — Verify Nyquist encirclement count.
 *
 * Given the Nyquist plot (discrete samples), counts encirclements
 * of the -1 point. Z = N + P where Z = closed-loop RHP poles,
 * N = net CCW encirclements, P = open-loop RHP poles.
 *
 * @param L               Open-loop frequency response
 * @param rhs_poles_L     Number of open-loop RHP poles (P)
 * @param Z               Output: estimated closed-loop RHP poles
 * @return                0 on success, -1 if encirclement ambiguous
 */
int check_nyquist_encirclements(const FreqResponse *L, int rhs_poles_L,
                                 int *Z);

#ifdef __cplusplus
}
#endif

#endif /* ROBUSTNESS_FREQ_H */
