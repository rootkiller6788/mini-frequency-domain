/**
 * small_gain.h — Small-Gain Theorem and H∞ Analysis
 *
 * Implements the small-gain theorem, H∞ norm computation,
 * structured singular value (μ) analysis, and related robust
 * control verification tools.
 *
 * Reference:
 *   - Zames, "On the input-output stability of time-varying nonlinear
 *     feedback systems" IEEE TAC 11(2):228-238, 11(3):465-476 (1966)
 *   - Doyle, "Analysis of feedback systems with structured uncertainties"
 *     IEE Proc. 129(6):242-250 (1982)
 *   - Skogestad & Postlethwaite (2005), Ch.8
 *   - Zhou, Doyle, Glover (1996), Ch.8-11
 *   - Packard & Doyle, Automatica 29(1):71-109 (1993)
 *
 * Course Mapping:
 *   - MIT 6.245: Small-gain, passivity, μ-analysis
 *   - Stanford ENGR210B: H∞ optimization, μ-synthesis
 *   - Caltech CDS 212: Robust control, μ-analysis
 *   - Cambridge 4F2: Robust stability conditions
 *
 * Knowledge Levels Covered:
 *   L1: H∞ norm definition, μ definition
 *   L2: Robust stability via small-gain
 *   L4: Small-gain theorem (proof sketched)
 *   L5: H∞ norm computation, μ bounds
 *   L8: D-K iteration, mixed-μ
 */

#ifndef SMALL_GAIN_H
#define SMALL_GAIN_H

#include "robustness_freq.h"
#include "uncertainty_models.h"
#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L1: H∞ Norm Definition and Computation                             */
/* ------------------------------------------------------------------ */

/**
 * struct HinfNormResult — H∞ norm computation result.
 *
 * The H∞ norm of a stable transfer function G(s) is:
 *   ||G||_∞ = sup_{ω ∈ R} σ̄(G(jω))
 *
 * For SISO systems: ||G||_∞ = max_ω |G(jω)|
 * For MIMO systems: ||G||_∞ = max_ω σ_max(G(jω))
 *
 * The H∞ norm represents the worst-case energy gain:
 *   ||G||_∞ = sup_{u ≠ 0} ||y||_2 / ||u||_2
 */
typedef struct {
    double       hinf_norm;         /**< Computed ||G||_∞ */
    double       omega_peak;        /**< Frequency of peak gain [rad/s] */
    int          converged;         /**< 1 if computation converged */
    int          n_iterations;      /**< Number of iterations for bisection */
    double       lower_bound;       /**< Lower bound from sampled frequencies */
    double       upper_bound;       /**< Upper bound from extrapolation */
} HinfNormResult;

/**
 * struct SingularValueData — Singular value frequency response.
 *
 * For MIMO systems, stores σ_min(G(jω)) and σ_max(G(jω))
 * at each frequency point.
 */
typedef struct {
    size_t        n_freqs;          /**< Number of frequency points */
    double       *omega;            /**< Frequency vector [rad/s] */
    double       *sigma_min;        /**< Minimum singular value at each ω */
    double       *sigma_max;        /**< Maximum singular value at each ω */
} SingularValueData;

/* ------------------------------------------------------------------ */
/* L1: Structured Singular Value μ                                    */
/* ------------------------------------------------------------------ */

/**
 * struct MuResult — Structured singular value computation result.
 *
 * Definition: For M ∈ C^{n×n} and block structure Δ,
 *   μ_Δ(M) = 1 / min{ σ̄(Δ) : Δ ∈ Δ, det(I - MΔ) = 0 }
 *
 * If no such Δ exists, μ_Δ(M) = 0.
 *
 * Bounds:
 *   ρ(M) ≤ μ_Δ(M) ≤ σ̄(M)  (spectral radius ≤ μ ≤ max singular value)
 *
 * For Δ = δI (unstructured single full block):
 *   μ_Δ(M) = σ̄(M)
 *
 * μ is the principal analysis tool for structured robust stability:
 *   Robust stability ⇔ μ_Δ(N11(jω)) < 1  ∀ω
 */
typedef struct {
    double       mu_lower;          /**< Lower bound on μ (power iteration) */
    double       mu_upper;          /**< Upper bound on μ (D-scaling) */
    double       mu_exact;          /**< Exact μ if computable (e.g., 2 blocks) */
    int          is_exact;          /**< 1 if μ is known exactly */
    double       omega;             /**< Frequency at which μ was computed */
    int          n_iterations;      /**< Iterations for lower bound */
} MuResult;

/* ------------------------------------------------------------------ */
/* L4: Small-Gain Theorem                                             */
/* ------------------------------------------------------------------ */

/**
 * struct SmallGainTest — Small-gain theorem verification result.
 *
 * Small-Gain Theorem (Zames, 1966):
 *   For a feedback interconnection of stable systems M and Δ:
 *   If ||M Δ||_∞ < 1, then the closed loop is stable.
 *
 * For normalized uncertainty (||Δ||_∞ ≤ 1), condition reduces to:
 *   ||M||_∞ < 1
 *
 * For MIMO: condition is ||M||_∞ < 1 where ||·||_∞ is the H∞ norm.
 *
 * Generalization to structured uncertainty: μ_Δ(M) < 1
 *
 * This struct stores both the test parameters and result.
 */
typedef struct {
    double       norm_M;            /**< ||M||_∞ of the M subsystem */
    double       norm_Delta;        /**< Assumed bound on ||Δ||_∞ */
    double       norm_product;      /**< ||M Δ||_∞ or upper bound */
    int          is_small_gain_satisfied; /**< 1 if ||M Δ||_∞ < 1 */
    double       stability_margin;  /**< 1 - ||M Δ||_∞ (positive = stable) */
} SmallGainTest;

/* ------------------------------------------------------------------ */
/* L5: H∞ Norm Computation API                                        */
/* ------------------------------------------------------------------ */

/**
 * compute_hinf_norm_siso — H∞ norm of SISO system.
 *
 * Finds the peak magnitude of G(jω) over the frequency grid.
 * Uses dense sampling followed by local refinement via parabolic
 * interpolation near candidate peaks.
 *
 * Computational complexity: O(n log n) with n frequency points.
 * Bisection on ω to refine peak location.
 *
 * @param G           Frequency response G(jω)
 * @param result      Output: H∞ norm and peak frequency
 * @return            0 on success
 */
int compute_hinf_norm_siso(const FreqResponse *G, HinfNormResult *result);

/**
 * compute_sv_frequency_response — Singular values of MIMO response.
 *
 * For a MIMO system with m outputs and p inputs, stores the
 * frequency-dependent minimum and maximum singular values.
 * Uses the relationship σ_max = sqrt(λ_max(G*G)) and
 * σ_min = sqrt(λ_min(G*G)) for full-rank G.
 *
 * At each frequency ω_k, G(jω_k) is an m×p complex matrix.
 * For MIMO systems, ||G||_∞ = max_k σ_max(G(jω_k)).
 *
 * @param H           Array of complex matrices, each m×p, at n_freqs points
 * @param m           Number of outputs (rows)
 * @param p           Number of inputs (columns)
 * @param n_freqs     Number of frequency points
 * @param omega       Frequency vector
 * @param sv_data     Output: singular value frequency response
 * @return            0 on success
 */
int compute_sv_frequency_response(const double complex *H,
                                   int m, int p, size_t n_freqs,
                                   const double *omega,
                                   SingularValueData *sv_data);

/**
 * compute_hinf_norm_mimo — H∞ norm of MIMO system.
 *
 * ||G||_∞ = max_ω σ̄(G(jω))
 *
 * @param sv_data     Pre-computed singular value data
 * @param result      Output: H∞ norm and peak frequency
 * @return            0 on success
 */
int compute_hinf_norm_mimo(const SingularValueData *sv_data,
                            HinfNormResult *result);

/**
 * allocate_singular_value_data — Allocate SingularValueData.
 */
SingularValueData *allocate_singular_value_data(size_t n_freqs);

/**
 * free_singular_value_data — Free SingularValueData.
 */
void free_singular_value_data(SingularValueData *sv_data);

/* ------------------------------------------------------------------ */
/* L4: Small-Gain Theorem Verification                                */
/* ------------------------------------------------------------------ */

/**
 * verify_small_gain — Verify small-gain condition for feedback loop.
 *
 * Checks ||M||_∞ * ||Δ||_∞ < 1 for the feedback interconnection
 * of stable M and Δ.
 *
 * For the standard robust stability setup with normalized
 * uncertainty (||Δ||_∞ ≤ 1):
 *   robust stability ⇔ ||M||_∞ < 1
 *
 * @param M               Frequency response of nominal M subsystem
 * @param norm_Delta      Assumed H∞ norm bound on Δ (typically 1)
 * @param test_out        Output: small-gain test result
 * @return                0 on success
 */
int verify_small_gain(const FreqResponse *M, double norm_Delta,
                       SmallGainTest *test_out);

/**
 * verify_structured_small_gain — μ-based robust stability.
 *
 * For structured uncertainty Δ = diag(Δ₁, ..., Δ_n):
 *   Robust stability ⇔ μ_Δ(M(jω)) < 1 for all ω
 *
 * This function:
 * 1. Computes μ upper and lower bounds at each frequency
 * 2. Checks if max_ω μ_upper(ω) < 1
 * 3. Returns the worst-case μ over all frequencies
 *
 * @param M_at_freq         Array of M(jω_k) matrices (length n_freqs)
 * @param n_freqs           Number of frequency points
 * @param delta             Structured uncertainty description
 * @param worst_case_mu     Output: max μ over all ω
 * @param worst_case_omega  Output: frequency of worst-case μ
 * @param is_robustly_stable Output: 1 if max μ < 1
 * @return                  0 on success
 */
int verify_structured_small_gain(const double complex *M_at_freq,
                                  size_t n_freqs,
                                  const StructuredUncertainty *delta,
                                  double *worst_case_mu,
                                  double *worst_case_omega,
                                  int *is_robustly_stable);

/* ------------------------------------------------------------------ */
/* L8: Structured Singular Value μ — Bounds                            */
/* ------------------------------------------------------------------ */

/**
 * compute_mu_lower_bound — Power iteration for μ lower bound.
 *
 * Uses the power iteration (Packard & Doyle, 1988) to compute
 * a lower bound on μ_Δ(M). The algorithm alternates between
 * singular vector computation and block-diagonal projection.
 *
 * Convergence is typically fast (5-20 iterations) but not
 * guaranteed to find the global maximum.
 *
 * @param M               Complex matrix to analyze (n×n)
 * @param n               Matrix dimension
 * @param delta           Block structure description
 * @param max_iters       Maximum iterations
 * @param tol             Convergence tolerance
 * @param mu_lower        Output: lower bound on μ
 * @param n_iters         Output: iterations performed
 * @return                0 on success
 */
int compute_mu_lower_bound(const double complex *M, int n,
                            const StructuredUncertainty *delta,
                            int max_iters, double tol,
                            double *mu_lower, int *n_iters);

/**
 * compute_mu_upper_bound — D-scaling upper bound for μ.
 *
 * μ_Δ(M) ≤ inf_{D ∈ D} σ̄(D M D^{-1})
 *
 * where D is the set of scaling matrices commuting with Δ.
 * This is a convex optimization problem (LMI) that gives
 * the best known upper bound.
 *
 * For this implementation, uses alternating optimization
 * over the scaling matrices (approximate solution).
 *
 * @param M               Complex matrix to analyze (n×n)
 * @param n               Matrix dimension
 * @param delta           Block structure description
 * @param max_iters       Maximum iterations for scaling optimization
 * @param tol             Convergence tolerance
 * @param mu_upper        Output: upper bound on μ
 * @return                0 on success
 */
int compute_mu_upper_bound(const double complex *M, int n,
                            const StructuredUncertainty *delta,
                            int max_iters, double tol,
                            double *mu_upper);

/**
 * compute_mu — Compute μ with both bounds.
 *
 * Convenience function: returns lower bound (from power iteration),
 * upper bound (from D-scaling), and marks as exact if bounds match
 * within tolerance.
 *
 * @param M               Complex matrix at a single frequency
 * @param n               Matrix dimension
 * @param delta           Block structure
 * @param omega           Current frequency (for record-keeping)
 * @param result          Output: μ result with bounds
 * @return                0 on success
 */
int compute_mu(const double complex *M, int n,
                const StructuredUncertainty *delta,
                double omega, MuResult *result);

/**
 * compute_mu_frequency_sweep — μ analysis over frequency range.
 *
 * Computes μ_Δ(M(jω)) bounds over a frequency grid and
 * determines robust stability.
 *
 * @param M_at_freq         Array of M(jω) matrices, length n_freqs
 * @param n                 Matrix dimension (n×n at each freq)
 * @param n_freqs           Number of frequency points
 * @param omega             Frequency vector [rad/s]
 * @param delta             Structured uncertainty
 * @param mu_values         Output: array of MuResult, length n_freqs
 * @param is_robustly_stable Output: 1 if μ < 1 for all ω
 * @param peak_mu           Output: maximum μ over all ω
 * @param peak_omega        Output: frequency of peak μ
 * @return                  0 on success
 */
int compute_mu_frequency_sweep(const double complex *M_at_freq,
                                int n, size_t n_freqs,
                                const double *omega,
                                const StructuredUncertainty *delta,
                                MuResult *mu_values,
                                int *is_robustly_stable,
                                double *peak_mu, double *peak_omega);

/* ------------------------------------------------------------------ */
/* Condition number for robustness                                    */
/* ------------------------------------------------------------------ */

/**
 * compute_hinf_condition_number — H∞ condition number.
 *
 * κ_∞(G) = ||G||_∞ · ||G^{-1}||_∞ (for square systems)
 * Indicates sensitivity to modeling errors.
 *
 * For square G, high κ_∞ indicates poor robustness to
 * multiplicative uncertainty at the plant input or output.
 *
 * For non-square systems, uses pseudo-inverse condition.
 *
 * @param sv_data     Singular value frequency response
 * @param cond_out    Output: max condition number
 * @param omega_out   Output: frequency of max condition number
 * @return            0 on success
 */
int compute_hinf_condition_number(const SingularValueData *sv_data,
                                   double *cond_out, double *omega_out);

/**
 * print_small_gain_report — Print small-gain analysis report.
 */
void print_small_gain_report(const SmallGainTest *test);

/**
 * print_mu_report — Print μ-analysis report.
 */
void print_mu_report(const MuResult *result);

#ifdef __cplusplus
}
#endif

#endif /* SMALL_GAIN_H */
