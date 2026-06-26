/**
 * robust_margins.h — Robust Stability Margins (Structured Uncertainty)
 *
 * Extends classical margins to handle structured uncertainty.
 * While classical GM/PM assume independent gain and phase uncertainty,
 * real systems have frequency-dependent, structured uncertainty that
 * couples gain and phase variations.
 *
 * Key concepts (L1-L8):
 *   - Structured singular value μ: generalization of SISO margins
 *   - MIMO gain/phase margins: per-channel margins for multivariable systems
 *   - Simultaneous gain/phase margin: both vary simultaneously
 *   - Statistical margins: probability of stability given uncertainty distribution
 *   - Worst-case margin: minimum of all structured uncertainty directions
 *   - μ-gap metric: distance between plants in frequency domain
 *   - Vinnicombe gap: chordal distance between plants
 *
 * The structured singular value μ (L8) provides a unified framework:
 * For a structured uncertainty set Δ, robust stability is equivalent to
 * μ(M) < 1 for all ω, where M = N₁₁ of the standard M-Δ interconnection.
 * For SISO systems with complex gain uncertainty, μ reduces exactly to
 * the classical disk margin.
 *
 * Reference:
 *   - Skogestad & Postlethwaite (2005), Ch.7-8 — robust stability
 *   - Zhou, Doyle, Glover (1996), Ch.11 — μ analysis and synthesis
 *   - Doyle (1982) "Analysis of feedback systems with structured uncertainties"
 *   - Vinnicombe (2001) "Uncertainty and Feedback"
 *   - Safonov (1980) "Stability and Robustness of Multivariable Feedback Systems"
 *
 * Course Mapping:
 *   - MIT 6.245: Multivariable robust control, μ analysis
 *   - Stanford ENGR210B: Robust control, structured uncertainty
 *   - Caltech CDS 212: Robust stability and performance
 *   - ETH 151-0563: Robuste Regelung
 *   - Cambridge 4F2: Robustness
 *
 * Knowledge Levels:
 *   L1: Multivariable margin definitions
 *   L2: Robustness concepts
 *   L3: Linear fractional transformation, singular values
 *   L4: Structured small-gain theorem, μ upper/lower bounds
 *   L5: μ bound computation, gap metric computation
 *   L7: Aerospace margin specifications
 *   L8: Structured singular value, μ-gap, Vinnicombe gap
 */

#ifndef ROBUST_MARGINS_H
#define ROBUST_MARGINS_H

#include "gain_phase_margin.h"
#include "frequency_response.h"
#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L1: Multi-Loop Margin Structures                                    */
/* ------------------------------------------------------------------ */

/**
 * struct MIMOMargins — Margins for multi-input multi-output systems.
 *
 * For a MIMO system with loop transfer L(s) ∈ C^{m×m}:
 *   - GM per channel: gain change in loop i before instability
 *   - PM per channel: phase change in loop i before instability
 *   - Simultaneous margins: all channels vary together
 *   - Worst-case channel: which channel limits overall margin
 *
 * Per-channel margins are computed with all other loops closed
 * (not open-loop! That would be the classical but incorrect approach.)
 * The correct formulation uses the return difference I + L(s).
 */
typedef struct {
    int     n_channels;          /* Number of channels (m × m) */
    double *gm_db_per_channel;   /* GM per channel [m] with other loops closed */
    double *pm_deg_per_channel;  /* PM per channel [m] with other loops closed */
    double  simultaneous_gm_db;  /* GM when all channels vary equally */
    double  simultaneous_pm_deg; /* PM when all channels vary equally */
    double  worst_gm_db;         /* Minimum GM across all channels */
    double  worst_pm_deg;        /* Minimum PM across all channels */
    int     worst_channel;       /* Index of worst channel (0-based) */
    double  h_inf_norm;          /* ||S||∞ = 1/vector_margin */
    double  h_inf_norm_T;        /* ||T||∞ */
} MIMOMargins;

/**
 * struct SimultaneousMargin — Simultaneous gain and phase variation.
 *
 * Tests stability when gain is multiplied by k ∈ [k_min, k_max]
 * AND phase is shifted by φ ∈ [-φ_max, φ_max] simultaneously.
 * This models realistic uncertainty more accurately than independent
 * GM/PM because real perturbations often affect gain and phase together.
 */
typedef struct {
    double k_min;              /* Minimum gain multiplier for stability */
    double k_max;              /* Maximum gain multiplier for stability */
    double phi_max_deg;        /* Maximum phase shift for stability */
    double k_at_phi_max;       /* Gain range at max phase shift */
    double phi_at_k_min_deg;   /* Phase range at min gain */
    double omega_critical;     /* Frequency of worst-case (rad/s) */
    double area_ratio;         /* Stable area / total area in (k,φ) space */
} SimultaneousMargin;

/* ------------------------------------------------------------------ */
/* L4: Structured Singular Value μ                                     */
/* ------------------------------------------------------------------ */

/**
 * struct MuBound — Upper/lower bounds on structured singular value.
 *
 * μ(M) bounds for a given frequency:
 *   Lower bound: max_{Δ} {σ̄(Δ) : det(I - MΔ) = 0}⁻¹
 *   Upper bound: min_{D ∈ D} σ̄(D M D⁻¹)
 *
 * The structured singular value μ generalizes the SISO GM/PM:
 *   - SISO: μ = |L/(1+L)| is related to |T|
 *   - Full-block: μ = σ̄(M) (all uncertainty structures same)
 *   - Diagonal: μ = μ_diag(M) (each channel independent)
 *
 * D-scales are computed from the optimal diagonal similarity scaling.
 */
typedef struct {
    double mu_lower;           /* Lower bound of μ */
    double mu_upper;           /* Upper bound of μ (D-scaling) */
    double mu_lower_peak;      /* Peak μ lower bound across frequency */
    double mu_upper_peak;      /* Peak μ upper bound across frequency */
    double omega_peak;         /* Frequency of peak μ (rad/s) */
    double robust_gm_db;       /* Robust GM: 1/μ_upper at phase crossover */
    double robust_pm_deg;      /* Robust PM: from μ at gain crossover */
    int    robustly_stable;    /* 1 if μ_upper_peak < 1 */
} MuBound;

/* ------------------------------------------------------------------ */
/* L3: Gap Metric Structures                                           */
/* ------------------------------------------------------------------ */

/**
 * struct GapMetric — ν-gap (Vinnicombe gap) between two plants.
 *
 * The ν-gap δ_ν(P₁, P₂) ∈ [0, 1] measures the "distance" between
 * two plants in a way that directly relates to robust stability:
 *   - If δ_ν < b_opt(P₁), then a controller stabilizing P₁ with
 *     b(P₁, C) > δ_ν also stabilizes P₂.
 *   - b(P, C) = ||[P;I](I-CP)⁻¹[-C, I]||∞⁻¹
 *
 * The chordal distance at each ω is:
 *   κ(P₁(jω), P₂(jω)) = |P₁-P₂| / √(1+|P₁|²)√(1+|P₂|²)
 * The ν-gap is the supremum over ω of κ, provided the winding
 * number condition holds.
 */
typedef struct {
    double nu_gap;             /* ν-gap metric value (0 to 1) */
    double omega_peak;         /* Frequency of peak chordal distance */
    double *kappa_per_freq;    /* Chordal distance at each ω */
    size_t  n_freq;            /* Number of frequency points */
    int     winding_ok;        /* Winding number condition satisfied */
    int     equivalent;        /* 1 if δ_ν = 0 (identical plants) */
} GapMetric;

/**
 * struct BodeIntegral — Bode sensitivity integral constraints.
 *
 * Bode's sensitivity integral theorem (L4):
 * For any stable loop L(s) with at least 2 more poles than zeros:
 *   ∫₀^∞ ln|S(jω)| dω = π · Σ Re(pᵢ)
 * where Re(pᵢ) are the real parts of the unstable poles of L(s).
 *
 * This integral constraint imposes a fundamental waterbed effect:
 * reducing sensitivity in one frequency range necessarily increases
 * it elsewhere. The area of ln|S| reduction must equal the area of
 * ln|S| amplification.
 *
 * Extensions:
 *   - RHP zero constraint: ∫₀^∞ ln|S| · W_z(ω) dω = π·ln|B_p^{-1}(z)|
 *   - Time delay constraint: upper bound on achievable bandwidth
 */
typedef struct {
    double total_integral;          /* ∫₀^∞ ln|S(jω)| dω (numerical) */
    double theoretical_value;       /* π·Σ Re(p_unstable) */
    double integral_error;          /* |computed - theoretical| */
    double *ln_S;                   /* ln|S(jω)| per frequency */
    double *omega;                  /* Frequency grid */
    size_t  n;                      /* Number of points */
    double  positive_area;          /* ∫ where ln|S| > 0 */
    double  negative_area;          /* ∫ where ln|S| < 0 */
    double  sensitivity_peak;       /* Ms = max|S| */
    double  complementary_peak;     /* Mt = max|T| */
} BodeIntegral;

/* ------------------------------------------------------------------ */
/* L5: Statistical Margin Analysis                                     */
/* ------------------------------------------------------------------ */

/**
 * struct StatisticalMargins — Probabilistic stability margins.
 *
 * When plant parameters are uncertain with known distributions,
 * the margin becomes a random variable. Statistical margins
 * compute the probability of stability given parameter uncertainty.
 *
 * Uses Monte Carlo sampling of uncertain parameters to estimate
 * P(stable) and the distribution of GM/PM.
 */
typedef struct {
    double prob_stable;            /* P(closed-loop stable) */
    double gm_mean_db;            /* Mean of GM distribution (dB) */
    double gm_std_db;             /* Std dev of GM (dB) */
    double pm_mean_deg;           /* Mean of PM (degrees) */
    double pm_std_deg;            /* Std dev of PM (degrees) */
    double gm_95_percentile_db;   /* 95th percentile worst-case GM */
    double pm_5_percentile_deg;   /* 5th percentile worst-case PM */
    int    n_samples;              /* Number of Monte Carlo samples */
    int    n_stable;               /* Number of stable samples */
    double worst_gm_db;           /* Minimum GM observed */
    double worst_pm_deg;          /* Minimum PM observed */
} StatisticalMargins;

/* ------------------------------------------------------------------ */
/* L5: Gap Metric Computation Functions                                */
/* ------------------------------------------------------------------ */

/**
 * compute_vinnicombe_gap — Compute ν-gap between two transfer functions.
 *
 * @param P1, P2      Transfer functions to compare
 * @param omega       Frequency grid
 * @param n           Number of frequency points
 * @param gm          Output gap metric
 * @return            0 on success
 */
int compute_vinnicombe_gap(const TransferFunction *P1,
                           const TransferFunction *P2,
                           const double *omega, int n,
                           GapMetric *gm);

/**
 * gap_metric_free — Free internal arrays of GapMetric.
 */
void gap_metric_free(GapMetric *gm);

/**
 * compute_chordal_distance — Chordal distance at single frequency.
 *
 * κ(P₁, P₂)(jω) = |P₁(jω) - P₂(jω)| / √(1+|P₁|²)·√(1+|P₂|²)
 *
 * @return           Chordal distance ∈ [0, 1]
 */
double compute_chordal_distance(double complex P1_jw, double complex P2_jw);

/* ------------------------------------------------------------------ */
/* L5: Bode Integral Computation                                       */
/* ------------------------------------------------------------------ */

/**
 * compute_bode_integral — Compute Bode sensitivity integral.
 *
 * Numerically integrates ln|S(jω)| over a wide frequency range
 * and compares with the theoretical value π·Σ Re(p_unstable).
 *
 * Validates the fundamental sensitivity trade-off constraint.
 *
 * @param S           Sensitivity frequency response
 * @param n_open_rhp  Number of open-loop RHP poles
 * @param rhp_real    Array of real parts of RHP poles
 * @param bi          Output Bode integral data
 * @return            0 on success
 *
 * Complexity: O(n) numerical integration
 */
int compute_bode_integral(const FrequencyResponse *S,
                          int n_open_rhp, const double *rhp_real,
                          BodeIntegral *bi);

/**
 * bode_integral_free — Free BodeIntegral internal arrays.
 */
void bode_integral_free(BodeIntegral *bi);

/**
 * compute_poisson_integral — Poisson integral constraint for RHP zero.
 *
 * For a RHP zero at s = z (z > 0):
 *   ∫₀^∞ ln|S(jω)| · (2z)/(z² + ω²) dω = π·ln|B_p^{-1}(z)|
 *
 * where B_p(s) is the Blaschke product of RHP poles.
 *
 * @param S           Sensitivity
 * @param z           RHP zero location (real positive)
 * @param n_open_rhp  Number of RHP poles
 * @param rhp_poles   Array of RHP pole locations (real positive)
 * @return            Computed integral value
 */
double compute_poisson_integral(const FrequencyResponse *S,
                                double z, int n_open_rhp,
                                const double *rhp_poles);

/* ------------------------------------------------------------------ */
/* L5: Robust Margin Computation                                       */
/* ------------------------------------------------------------------ */

/**
 * compute_statistical_margins — Monte Carlo margin distribution.
 *
 * Samples plant parameters from Gaussian distributions, computes
 * GM/PM for each sample, and estimates statistical properties.
 *
 * @param nominal_tf    Nominal transfer function
 * @param param_std     Std dev of each parameter (vector)
 * @param n_params      Number of uncertain parameters
 * @param n_samples     Number of Monte Carlo trials
 * @param sm            Output statistical margins
 * @return              0 on success
 *
 * Complexity: O(n_samples · n_params · n_freq)
 */
int compute_statistical_margins(const TransferFunction *nominal_tf,
                                const double *param_std, int n_params,
                                int n_samples, StatisticalMargins *sm);

/**
 * compute_simultaneous_margin — Simultaneous gain/phase margin.
 *
 * Tests stability over a grid of (gain_multiplier, phase_shift)
 * to determine the stable region in the (k, φ) plane.
 *
 * @param L           Nominal loop frequency response
 * @param sm          Output simultaneous margin data
 * @return            0 on success
 */
int compute_simultaneous_margin(const FrequencyResponse *L,
                                SimultaneousMargin *sm);

/**
 * compute_mu_upper_bound — D-scaling upper bound for μ.
 *
 * For block-diagonal uncertainty structure:
 *   μ_upper = min_D σ̄(D M D⁻¹)
 *
 * @param M           M = N₁₁ of standard M-Δ form at a frequency
 * @param n           Dimension of M
 * @return            Upper bound for μ
 *
 * Complexity: O(n³) per frequency (eigenvalue computation)
 */
double compute_mu_upper_bound(const double complex *M, int n);

/* ------------------------------------------------------------------ */
/* L7: Application Margin Specifications                               */
/* ------------------------------------------------------------------ */

/**
 * check_aerospace_margins — Verify margins against MIL-F-9490 specs.
 *
 * Aerospace standard requirements:
 *   - GM ≥ 6 dB (primary flight control)
 *   - PM ≥ 45° (primary), PM ≥ 30° (secondary)
 *   - Nichols 6 dB envelope for closed-loop resonance
 *
 * @param sm          Stability margins
 * @param is_primary  1 for primary flight control, 0 for secondary
 * @return            1 if meets spec, 0 if fails
 */
int check_aerospace_margins(const StabilityMargins *sm, int is_primary);

/**
 * check_automotive_margins — Verify margins against automotive specs.
 *
 * Automotive EPS/ESC requirements:
 *   - GM ≥ 8 dB (higher due to varying load)
 *   - PM ≥ 40°
 *   - Sensitivity peak ≤ 6 dB (Ms ≤ 2)
 *
 * @param sm          Stability margins
 * @return            1 if meets spec, 0 if fails
 */
int check_automotive_margins(const StabilityMargins *sm);

/**
 * check_industrial_margins — Verify against process industry specs.
 *
 * ISA/IEC process control guidelines:
 *   - GM ≥ 3-6 dB (dependent on process risk)
 *   - PM ≥ 30° (typical), PM ≥ 45° (critical loop)
 *   - Maximum sensitivity ≤ 2.0
 *
 * @param sm          Stability margins
 * @param critical    1 for safety-critical loop
 * @return            1 if meets spec, 0 if fails
 */
int check_industrial_margins(const StabilityMargins *sm, int critical);

#ifdef __cplusplus
}
#endif

#endif /* ROBUST_MARGINS_H */
