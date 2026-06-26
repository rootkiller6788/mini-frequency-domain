/**
 * bode_stability.h — Bode Stability Criterion and Gain-Phase Relation
 *
 * The Bode stability criterion is a simplified version of the Nyquist
 * criterion that applies to minimum-phase and certain non-minimum-phase
 * systems. Combined with Bode's gain-phase relation, it provides deep
 * insight into the connection between loop shape, stability margins,
 * and achievable performance.
 *
 * Key Theorems (L4):
 *
 *   1. Bode Stability Criterion:
 *      For a minimum-phase open-loop system, the closed-loop is stable
 *      iff at the gain crossover frequency ω_gc (where |L| = 1),
 *      the phase ∠L(jω_gc) > -180° (i.e., PM > 0°).
 *
 *   2. Bode Gain-Phase Relation:
 *      For a minimum-phase system:
 *        ∠G(jω₀) = (1/π) ∫_{-∞}^{∞} d(log|G|)/dν · ln coth(|ν|/2) dν
 *      where ν = ln(ω/ω₀).
 *
 *   3. Approximate gain-phase relation:
 *      If |G(jω)| decays at -n·20 dB/dec near ω₀, then
 *        ∠G(jω₀) ≈ -n·90°
 *      This is the basis for the PM ≈ 90° - n·90° rule.
 *
 *   4. Conditional Stability:
 *      A system is conditionally stable if it is stable for the
 *      nominal gain but becomes unstable for both higher AND lower
 *      gains. Characterized by multiple gain crossover frequencies.
 *
 * Reference:
 *   - Bode (1945) "Network Analysis and Feedback Amplifier Design" (original)
 *   - Ogata (2010), Ch.10 — Bode diagrams
 *   - Franklin et al. (2019), Ch.6 — stability from Bode plots
 *   - Astrom & Murray (2008), Ch.9 — Bode's formula
 *   - Doyle, Francis, Tannenbaum (1992), Ch.4 — fundamental limits
 *
 * Course Mapping:
 *   - MIT 6.302: Bode's integral, gain-phase relation
 *   - Stanford ENGR105: Bode stability criterion
 *   - Berkeley ME132: Bode plot stability analysis
 *   - Caltech CDS 101: Bode's theorems
 *   - Cambridge 3F2: Bode stability analysis
 *
 * Knowledge Levels:
 *   L1: Bode plot definition, gain/phase crossover
 *   L2: Bode stability criterion for minimum-phase
 *   L3: Log-log slope, complex analysis
 *   L4: Bode gain-phase relation (theorem), conditional stability
 *   L5: Bode plot computation, crossover detection
 */

#ifndef BODE_STABILITY_H
#define BODE_STABILITY_H

#include "gain_phase_margin.h"
#include "frequency_response.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L1: Bode Asymptote Structures                                       */
/* ------------------------------------------------------------------ */

/**
 * struct BodeAsymptote — Piecewise-linear asymptotic Bode approximation.
 *
 * Each asymptote segment has a constant slope (in dB/decade) and
 * spans a frequency range. The collection of segments approximates
 * the magnitude response.
 *
 * Corner (break) frequencies occur at ω = |pole| or ω = |zero|.
 * At each corner, slope changes by:
 *   -20 dB/dec per pole
 *   +20 dB/dec per zero
 */
typedef struct {
    double  omega_start;       /* Start of this segment (rad/s) */
    double  omega_end;         /* End of this segment (rad/s) */
    double  slope_db_per_dec;  /* Slope in dB/decade */
    double  mag_at_start;      /* Magnitude at segment start (dB) */
    double  phase_contrib;     /* Phase contribution of this segment (°) */
} BodeAsymptote;

/**
 * struct BodeDiagram — Complete Bode magnitude and phase data.
 *
 * Stores both exact and asymptotic magnitude/phase responses
 * for comparison and analysis.
 */
typedef struct {
    double *omega;               /* Frequency grid (rad/s) [n] */
    double *mag_db_exact;        /* Exact magnitude (dB) [n] */
    double *mag_db_asymptotic;   /* Asymptotic magnitude (dB) [n] */
    double *phase_deg_exact;     /* Exact phase (degrees) [n] */
    double *phase_deg_asymptotic;/* Asymptotic phase approximation [n] */
    size_t  n;                   /* Number of frequency points */
    int     n_breakpoints;       /* Number of corner frequencies */
    double *breakpoints;         /* Corner frequency locations [n_breakpoints] */
    BodeAsymptote *segments;     /* Asymptote segments */
    int     n_segments;          /* Number of segments */
} BodeDiagram;

/* ------------------------------------------------------------------ */
/* L4: Bode Stability Structures                                       */
/* ------------------------------------------------------------------ */

/**
 * struct BodeStability — Bode stability analysis result.
 *
 * Determines closed-loop stability for minimum-phase systems
 * using only the Bode plot (without full Nyquist computation).
 *
 * Extension to non-minimum-phase: the Bode criterion can be extended
 * if the number of RHP poles is known and phase crossings are
 * correctly interpreted.
 */
typedef struct {
    int     is_stable;           /* 1 if closed-loop stable per Bode */
    int     is_minimum_phase;    /* 1 if plant is minimum phase */
    int     n_gain_crossings;    /* Number of 0 dB crossings */
    int     n_phase_crossings;   /* Number of -180° crossings */
    double *gain_cross_omega;    /* Gain crossover frequencies [n_gain_crossings] */
    double *phase_cross_omega;   /* Phase crossover frequencies [n_phase_crossings] */
    double  gm_db_bode;          /* Bode-derived gain margin */
    double  pm_deg_bode;         /* Bode-derived phase margin */
    int     is_conditional;      /* 1 if conditionally stable */
    double  gain_increase_limit; /* Max gain increase before instability */
    double  gain_decrease_limit; /* Min gain decrease (from nominal) before instability */
    const char *verdict;         /* Text verdict */
} BodeStability;

/* ------------------------------------------------------------------ */
/* L4: Gain-Phase Relation Analysis                                    */
/* ------------------------------------------------------------------ */

/**
 * struct GainPhaseRelation — Bode gain-phase relation analysis.
 *
 * For a minimum-phase system, the phase at any frequency is
 * determined by the slope of the magnitude curve at ALL frequencies,
 * weighted by the kernel ln coth(|ν|/2).
 *
 * This structure holds the analysis of the relationship between
 * |L(jω)| slope and ∠L(jω) at the crossover frequency.
 */
typedef struct {
    double omega_c;              /* Crossover frequency (rad/s) */
    double slope_at_cross;       /* Slope of |L| at ω_c (dB/dec) */
    double predicted_phase;      /* ∠L predicted from slope (-n·90°) */
    double actual_phase;         /* Actual ∠L at ω_c */
    double phase_discrepancy;    /* actual - predicted */
    double pm_from_slope;        /* PM predicted from slope */
    double pm_actual;            /* Actual PM */
    int    slope_valid;          /* 1 if slope-based prediction is accurate */
} GainPhaseRelation;

/* ------------------------------------------------------------------ */
/* L5: Bode Diagram Computation                                        */
/* ------------------------------------------------------------------ */

/**
 * compute_bode_diagram — Compute full Bode diagram (exact + asymptotic).
 *
 * @param plant       Transfer function
 * @param omega       Frequency grid
 * @param n           Number of frequency points
 * @param bd          Output Bode diagram data
 * @return            0 on success
 *
 * Complexity: O(n · (n_poles + n_zeros))
 */
int compute_bode_diagram(const TransferFunction *plant,
                         const double *omega, int n,
                         BodeDiagram *bd);

/**
 * bode_diagram_free — Free Bode diagram internal arrays.
 */
void bode_diagram_free(BodeDiagram *bd);

/**
 * compute_bode_asymptotes — Compute asymptotic Bode segments.
 *
 * Determines breakpoints, sorts them, and constructs piecewise-linear
 * magnitude approximation segments.
 *
 * @param plant       Transfer function
 * @param omega_min   Minimum frequency for display
 * @param omega_max   Maximum frequency for display
 * @param bd          BodeDiagram to fill with asymptote data
 * @return            0 on success
 */
int compute_bode_asymptotes(const TransferFunction *plant,
                            double omega_min, double omega_max,
                            BodeDiagram *bd);

/* ------------------------------------------------------------------ */
/* L4: Bode Stability Criterion                                        */
/* ------------------------------------------------------------------ */

/**
 * apply_bode_stability_criterion — Determine stability from Bode data.
 *
 * For minimum-phase systems with exactly one gain crossover:
 *   PM > 0° ↔ stable,  PM < 0° ↔ unstable
 *
 * For conditionally stable systems: checks both upward and downward
 * gain margins.
 *
 * @param L           Open-loop frequency response
 * @param is_min_phase 1 if L(s) is minimum-phase
 * @param n_open_rhp  Number of open-loop RHP poles (0 for min-phase)
 * @param bs          Output Bode stability analysis
 * @return            0 on success
 */
int apply_bode_stability_criterion(const FrequencyResponse *L,
                                   int is_min_phase, int n_open_rhp,
                                   BodeStability *bs);

/**
 * bode_stability_free — Free BodeStability internal arrays.
 */
void bode_stability_free(BodeStability *bs);

/**
 * detect_conditional_stability — Check for conditional stability.
 *
 * A system is conditionally stable if there are 3 or more gain
 * crossover frequencies. The GM must be reported as a pair:
 * (gain increase limit, gain decrease limit).
 *
 * @param L           Loop frequency response
 * @return            1 if conditionally stable, 0 otherwise
 */
int detect_conditional_stability(const FrequencyResponse *L);

/* ------------------------------------------------------------------ */
/* L4: Bode Gain-Phase Relation Analysis                               */
/* ------------------------------------------------------------------ */

/**
 * analyze_gain_phase_relation — Analyze slope-phase relationship.
 *
 * Computes the local slope of |L(jω)| at ω_c (via finite differences
 * in log-log space) and compares with the predicted phase from
 * Bode's approximate relation: ∠L ≈ (π/2) · n, where n is the
 * local slope in decades.
 *
 * @param L           Loop frequency response
 * @param omega_c     Crossover frequency for analysis (rad/s)
 * @param gpr         Output gain-phase relation data
 * @return            0 on success
 */
int analyze_gain_phase_relation(const FrequencyResponse *L,
                                double omega_c, GainPhaseRelation *gpr);

/**
 * compute_local_slope — Compute local |L| slope in dB/dec.
 *
 * Uses centered finite differences in log₁₀(ω) space to estimate
 * the local slope of the magnitude response.
 *
 * @param L           Frequency response
 * @param omega_target Target frequency (rad/s)
 * @return            Slope in dB/decade
 */
double compute_local_slope(const FrequencyResponse *L, double omega_target);

/**
 * compute_phase_from_slope — Predict phase from Bode's gain-phase relation.
 *
 * For a transfer function whose magnitude slope is approximately
 * constant at -n·20 dB/dec near ω₀:
 *   ∠G(jω₀) ≈ -n·90°
 *
 * For non-minimum-phase systems, RHP zeros reduce phase further.
 *
 * @param slope_db_per_dec  Local slope in dB/decade
 * @param is_min_phase      1 if minimum phase
 * @param n_rhp_zeros       Number of RHP zeros
 * @return                  Predicted phase in degrees
 */
double compute_phase_from_slope(double slope_db_per_dec,
                                int is_min_phase, int n_rhp_zeros);

/* ------------------------------------------------------------------ */
/* L5: Stability Margin Sensitivity                                   */
/* ------------------------------------------------------------------ */

/**
 * compute_margin_sensitivity — How margins change with parameter changes.
 *
 * Computes d(GM)/dθ and d(PM)/dθ for parameter θ, useful for
 * understanding which parameters most affect stability.
 *
 * Uses finite-difference approximation of the sensitivity derivative.
 *
 * @param plant_nominal    Nominal plant
 * @param param_index      Which pole/zero/gain to perturb (0-based)
 * @param is_pole          1=pole, 0=zero, -1=gain
 * @param d_gm_db_dp       Output: d(GM)/d(parameter) in dB/unit
 * @param d_pm_deg_dp      Output: d(PM)/d(parameter) in deg/unit
 * @return                 0 on success
 */
int compute_margin_sensitivity(const TransferFunction *plant_nominal,
                               int param_index, int is_pole,
                               double *d_gm_db_dp, double *d_pm_deg_dp);

/**
 * find_most_sensitive_parameter — Identify which parameter most affects PM.
 *
 * Evaluates margin sensitivity to each pole, zero, and gain and
 * returns the index of the most influential parameter.
 *
 * @param plant         Plant transfer function
 * @param param_type    Output: 1=pole, 0=zero, -1=gain
 * @param param_index   Output: index of most sensitive parameter
 * @param sensitivity   Output: magnitude of sensitivity (deg per unit)
 * @return              0 on success
 */
int find_most_sensitive_parameter(const TransferFunction *plant,
                                  int *param_type, int *param_index,
                                  double *sensitivity);

#ifdef __cplusplus
}
#endif

#endif /* BODE_STABILITY_H */
