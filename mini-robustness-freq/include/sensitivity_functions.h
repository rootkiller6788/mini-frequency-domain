/**
 * sensitivity_functions.h — Sensitivity Functions and Fundamental Limits
 *
 * Defines the sensitivity S(jω) and complementary sensitivity T(jω)
 * functions, the fundamental S+T=1 identity, Bode sensitivity integrals
 * (waterbed effect), and related frequency-domain limits.
 *
 * Reference:
 *   - Bode, H.W. "Network Analysis and Feedback Amplifier Design" (1945)
 *   - Freudenberg & Looze, IEEE TAC 30(6):555-565 (1985)
 *   - Seron, Braslavsky, Goodwin, "Fundamental Limitations in Filtering
 *     and Control" (1997)
 *   - Skogestad & Postlethwaite (2005), Ch.5-6
 *
 * Course Mapping:
 *   - MIT 6.302: Sensitivity integrals, fundamental limitations
 *   - Stanford ENGR210B: S/T mixed sensitivity
 *   - ETH 151-0563: Robust performance via sensitivity
 *   - Cambridge 4F2: Bode integral interpretation
 *
 * Knowledge Levels Covered:
 *   L1: Definitions of S, T, input sensitivity Si, control sensitivity KS
 *   L2: S+T=1 trade-off, waterbed effect
 *   L3: Complex analysis of sensitivity functions
 *   L4: Bode sensitivity integral (first and second)
 *   L5: Numerical computation of S, T, and integrals
 */

#ifndef SENSITIVITY_FUNCTIONS_H
#define SENSITIVITY_FUNCTIONS_H

#include "robustness_freq.h"
#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L1: Sensitivity Function Structures                                */
/* ------------------------------------------------------------------ */

/**
 * struct SensitivitySet — Complete set of four sensitivity functions.
 *
 * For a feedback loop with plant G(s) and controller K(s) in
 * negative unity feedback:
 *
 *   L(s) = G(s)K(s)    (loop transfer function, breaking at output)
 *   S(s) = 1/(1+L(s))  (sensitivity function)
 *   T(s) = L(s)/(1+L(s)) = 1 - S(s)  (complementary sensitivity)
 *   Si(s) = 1/(1+Li(s)) where Li(s) = K(s)G(s) (input sensitivity)
 *   KS(s) = K(s)S(s)   (control sensitivity)
 *   SG(s) = S(s)G(s)   (plant output sensitivity to input disturbance)
 *
 * All functions are evaluated on the same frequency grid.
 */
typedef struct {
    FreqResponse *L;        /**< Loop transfer L(jω) = G(jω)K(jω) */
    FreqResponse *S;        /**< Sensitivity S(jω) = 1/(1+L(jω)) */
    FreqResponse *T;        /**< Complementary sensitivity T(jω) = L/(1+L) */
    FreqResponse *Si;       /**< Input sensitivity Si(jω) */
    FreqResponse *KS;       /**< Control sensitivity K(jω)S(jω) */
    size_t        n_freqs;  /**< Number of frequency points */
} SensitivitySet;

/**
 * struct SensitivityPeaks — Key peak metrics from sensitivity analysis.
 *
 * Ms = max_ω |S(jω)| (peak sensitivity)
 * Mt = max_ω |T(jω)| (peak complementary sensitivity)
 * Mks = max_ω |K(jω)S(jω)| (peak control effort)
 *
 * Typical requirements:
 *   Ms < 2.0  (reasonable robustness, GM > 2, PM > 30°)
 *   Ms < 1.4  (good robustness, GM > 3.5, PM > 45°)
 *   Mt < 1.3  (no significant peaking in closed loop)
 */
typedef struct {
    double Ms;              /**< Peak sensitivity ||S||_∞ */
    double Mt;              /**< Peak complementary sensitivity ||T||_∞ */
    double Mks;             /**< Peak control sensitivity ||KS||_∞ */
    double omega_Ms;        /**< Frequency where Ms occurs [rad/s] */
    double omega_Mt;        /**< Frequency where Mt occurs [rad/s] */
    double omega_Mks;       /**< Frequency where Mks occurs [rad/s] */
} SensitivityPeaks;

/**
 * struct BodeIntegralResult — Numerical Bode integral computation.
 *
 * Bode's first sensitivity integral (for stable L with pole excess ≥ 2):
 *   ∫_0^∞ ln|S(jω)| dω = π · Σ_k Re(p_k)
 *
 * where p_k are the unstable poles of L(s). For stable L(s), the
 * integral is exactly 0 — area of sensitivity reduction below ω_c
 * must be exactly balanced by area of sensitivity amplification
 * above ω_c. This is the "waterbed effect".
 *
 * Second integral (weighted):
 *   ∫_0^∞ ω^k ln|S(jω)| dω = (-1)^k π/(k+1) · Σ Re(p_i^{k+1})
 */
typedef struct {
    double bode_integral;           /**< Numerical value of ∫ln|S| dω */
    double theoretical_value;       /**< π · Σ Re(p_k) for comparison */
    double abs_error;               /**< |computed - theoretical| */
    int    converged;               /**< 1 if integration converged */
    double truncation_error;        /**< Estimated error from finite range */
} BodeIntegralResult;

/**
 * struct WaterbedAnalysis — Analysis of the waterbed effect.
 *
 * Quantifies the sensitivity trade-off:
 *   A_red = area of |S| < 1 below crossover
 *   A_amp = area of |S| > 1 above crossover
 *
 * For stable L(s) with proper roll-off: A_red + A_amp = 0
 * in log scale: area of sensitivity reduction = area of amplification.
 */
typedef struct {
    double area_reduction;      /**< ∫ln|S| dω over region where |S|<1 */
    double area_amplification;  /**< ∫ln|S| dω over region where |S|>1 */
    double omega_crossover;     /**< Crossover frequency where |S|=1 */
    double net_balance;         /**< area_reduction + area_amplification */
    int    is_balanced;         /**< 1 if |net_balance| < tolerance */
} WaterbedAnalysis;

/* ------------------------------------------------------------------ */
/* L5: Sensitivity Computation API                                    */
/* ------------------------------------------------------------------ */

/**
 * compute_sensitivity_set — Compute all sensitivity functions from L.
 *
 * Given L(jω_k) at discrete frequencies, computes:
 *   S(jω_k) = 1 / (1 + L(jω_k))
 *   T(jω_k) = L(jω_k) / (1 + L(jω_k))
 *
 * For input sensitivity Si and control sensitivity KS,
 * requires controller K(s) separately.
 *
 * Verifies S+T=1 identity numerically: |S+T-1| < ε for each ω_k.
 * O(n) computation.
 *
 * @param L           Loop transfer function L(jω), length n
 * @param set_out     Output: allocated SensitivitySet with S and T filled
 * @return            0 on success, -1 on allocation failure or division by zero
 */
int compute_sensitivity_set(const FreqResponse *L, SensitivitySet *set_out);

/**
 * compute_sensitivity_peaks — Compute peak sensitivity values.
 *
 * Scans all frequency points to find max |S|, max |T|, max |KS|.
 * Returns the peak values and corresponding frequencies.
 * O(3n) linear scan.
 *
 * @param set       Sensitivity set (must have S, T, KS computed)
 * @param peaks     Output: peak values and frequencies
 * @return          0 on success
 */
int compute_sensitivity_peaks(const SensitivitySet *set,
                               SensitivityPeaks *peaks);

/**
 * sensitivity_set_alloc — Allocate a SensitivitySet for n frequencies.
 *
 * Allocates internal FreqResponse structures for L, S, T, Si, KS.
 * Caller must free with sensitivity_set_free().
 *
 * @param n_freqs   Number of frequency points
 * @return          Allocated set, or NULL on failure
 */
SensitivitySet *sensitivity_set_alloc(size_t n_freqs);

/**
 * sensitivity_set_free — Free a SensitivitySet.
 *
 * @param set       Set to free (safe if NULL)
 */
void sensitivity_set_free(SensitivitySet *set);

/**
 * verify_st_identity — Verify |S(jω) + T(jω) - 1| < ε for all ω.
 *
 * The identity S(w) + T(w) ≡ 1 is exact mathematically.
 * Numerical errors may cause small deviations. This function
 * checks consistency and returns the maximum observed error.
 *
 * @param set       Sensitivity set with S and T computed
 * @param max_error Output: maximum |S+T-1| observed
 * @return          1 if identity holds within tolerance, 0 otherwise
 */
int verify_st_identity(const SensitivitySet *set, double *max_error);

/* ------------------------------------------------------------------ */
/* L4: Bode Sensitivity Integral (Fundamental Theorem)                */
/* ------------------------------------------------------------------ */

/**
 * compute_bode_integral — Numerically compute ∫_0^∞ ln|S(jω)| dω.
 *
 * Uses trapezoidal integration on log-spaced frequency grid.
 * The theoretical value for stable L(s) with pole excess ≥ 2 is 0,
 * meaning ∫_0^∞ ln|S(jω)| dω = 0.
 *
 * For L(s) with RHP poles p_k, the integral equals π · Σ Re(p_k).
 *
 * Algorithm: Composite trapezoidal on log-spaced ω with
 * extrapolation to ω=0 and ω→∞ using known asymptotic behavior.
 * O(n) after grid is set up.
 *
 * @param S           Sensitivity function S(jω)
 * @param rhs_poles   Array of open-loop RHP pole locations (can be NULL)
 * @param n_rhs       Number of RHP poles (0 for stable L)
 * @param result      Output: integral result and error estimates
 * @return            0 on success
 */
int compute_bode_integral(const FreqResponse *S,
                           const double complex *rhs_poles, int n_rhs,
                           BodeIntegralResult *result);

/**
 * compute_weighted_bode_integral — Second Bode integral (k=1).
 *
 * ∫_0^∞ ω · ln|S(jω)| dω = (-π/2) · Σ Re(p_i^2)
 *
 * @param S           Sensitivity function
 * @param rhs_poles   RHP pole locations
 * @param n_rhs       Number of RHP poles
 * @param result      Output: weighted integral value
 * @return            0 on success
 */
int compute_weighted_bode_integral(const FreqResponse *S,
                                    const double complex *rhs_poles,
                                    int n_rhs, BodeIntegralResult *result);

/**
 * analyze_waterbed — Quantify the waterbed effect.
 *
 * Separates the frequency range into regions where |S| < 1
 * (disturbance attenuation) and |S| > 1 (disturbance amplification),
 * and computes the integral over each region.
 *
 * The waterbed effect says: for any stable L(s), frequency regions
 * where |S| < 1 must be compensated by regions where |S| > 1.
 * The total area under ln|S| is constrained to be zero.
 *
 * @param S           Sensitivity function
 * @param analysis    Output: waterbed decomposition
 * @return            0 on success
 */
int analyze_waterbed(const FreqResponse *S, WaterbedAnalysis *analysis);

/* ------------------------------------------------------------------ */
/* L2: Fundamental Limits and Trade-offs                              */
/* ------------------------------------------------------------------ */

/**
 * compute_crossover_constraints — Fundamental constraints at crossover.
 *
 * At gain crossover frequency ω_c where |L|=1:
 *   |S(ω_c)| = 1 / |1 + e^{jφ_m}| = 1 / √(2(1-cos(φ_m)))
 *
 * So |S| at crossover is determined by phase margin alone.
 *   PM=30° → |S|≈2.0, PM=45° → |S|≈1.3, PM=60° → |S|≈1.0
 *
 * Returns the minimum achievable |S| at each frequency given
 * the Bode gain-phase relation (approximately).
 *
 * @param pm_deg     Phase margin in degrees
 * @param S_at_wc    Output: computed |S(ω_c)| at crossover
 * @return           0 on success
 */
int compute_crossover_constraints(double pm_deg, double *S_at_wc);

/**
 * compute_bandwidth_sensitivity_tradeoff — Bandwidth vs peak sensitivity.
 *
 * Returns the achievable bandwidth for a given peak sensitivity
 * constraint Ms_max and roll-off rate.
 */
int compute_bandwidth_sensitivity_tradeoff(double Ms_max,
                                            double phase_margin_min_deg,
                                            double *achievable_bandwidth_ratio);

/**
 * print_sensitivity_report — Print comprehensive sensitivity analysis.
 */
void print_sensitivity_report(const SensitivitySet *set,
                               const SensitivityPeaks *peaks);

#ifdef __cplusplus
}
#endif

#endif /* SENSITIVITY_FUNCTIONS_H */
