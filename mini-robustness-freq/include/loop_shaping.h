/**
 * loop_shaping.h — Loop Shaping for Robustness
 *
 * Provides frequency-domain loop shaping tools: mixed-sensitivity
 * formulation, weighting function design, and the Glover-McFarlane
 * loop shaping design procedure (LSDP).
 *
 * Reference:
 *   - McFarlane & Glover, "Robust Controller Design Using Normalized
 *     Coprime Factor Plant Descriptions" (1990), Springer
 *   - Skogestad & Postlethwaite (2005), Ch.9
 *   - Zhou, Doyle, Glover (1996), Ch.17-18
 *   - Vinnicombe, "Uncertainty and Feedback" (2001)
 *
 * Course Mapping:
 *   - Cambridge 4F2: Loop shaping, H∞ loop shaping
 *   - ETH 151-0563: Mixed sensitivity, weighting design
 *   - MIT 6.245: H∞ loop shaping
 *
 * Knowledge Levels Covered:
 *   L1: Mixed sensitivity S/KS/T formulation
 *   L2: Loop shaping objectives (low ω: performance, high ω: robustness)
 *   L5: Weight design and mixed-sensitivity evaluation
 *   L8: Glover-McFarlane LSDP
 */

#ifndef LOOP_SHAPING_H
#define LOOP_SHAPING_H

#include "robustness_freq.h"
#include "sensitivity_functions.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L1: Mixed-Sensitivity Weights                                      */
/* ------------------------------------------------------------------ */

/**
 * enum WeightObjective — Which closed-loop transfer to weight.
 */
typedef enum {
    WEIGHT_S  = 0,  /**< Weight on sensitivity S (performance) */
    WEIGHT_KS = 1,  /**< Weight on control sensitivity KS (actuator limits) */
    WEIGHT_T  = 2,  /**< Weight on complementary sensitivity T (robustness) */
    WEIGHT_SG = 3,  /**< Weight on plant output SG (disturbance rejection) */
} WeightObjective;

/**
 * struct MixedSensitivityWeights — Weights for mixed-sensitivity design.
 *
 * The standard mixed-sensitivity problem:
 *   minimize || [W1 S; W2 KS; W3 T] ||_∞
 *
 * W1(s): performance weight (low-pass, large at low ω)
 * W2(s): control weight (high-pass, large at high ω to roll off K)
 * W3(s): robustness weight (high-pass, large at high ω for uncertainty)
 *
 * Typical forms:
 *   W1(s) = (s/Ms + ω_B) / (s + ω_B ε)  — enforces Ms peak, bandwidth ω_B
 *   W2(s) = const (constant weight on control)
 *   W3(s) = (s + ω_BT/A) / (ε s + ω_BT) — enforces Mt peak at high ω
 */
typedef struct {
    FreqResponse *W1;           /**< Performance weight W1(jω) */
    FreqResponse *W2;           /**< Control weight W2(jω) */
    FreqResponse *W3;           /**< Robustness weight W3(jω) */
    size_t        n_freqs;      /**< Number of frequency points */
    int           has_W1;       /**< 1 if W1 is defined */
    int           has_W2;       /**< 1 if W2 is defined */
    int           has_W3;       /**< 1 if W3 is defined */
} MixedSensitivityWeights;

/**
 * struct MixedSensitivityResult — Mixed-sensitivity evaluation.
 *
 * Evaluates the stacked cost:
 *   N(jω) = [W1(jω)S(jω); W2(jω)K(jω)S(jω); W3(jω)T(jω)]
 *
 * The H∞ norm of N quantifies the worst-case performance:
 *   γ = ||N||_∞
 *
 * Objectives:
 *   γ < 1: all weighted specifications are satisfied
 *   γ = 1: specifications are met exactly
 *   γ > 1: at least one specification is violated
 */
typedef struct {
    double       gamma;             /**< ||N||_∞ (mixed-sensitivity cost) */
    double       omega_peak;        /**< Frequency of peak cost */
    double       cost_S_weighted;   /**< max_ω |W1 S| */
    double       cost_KS_weighted;  /**< max_ω |W2 KS| */
    double       cost_T_weighted;   /**< max_ω |W3 T| */
    int          spec_satisfied;    /**< 1 if γ ≤ 1 */
    double       performance_margin;/**< 1/γ if γ>1, or 0 (higher is better) */
} MixedSensitivityResult;

/* ------------------------------------------------------------------ */
/* L5: Weight Design Functions                                        */
/* ------------------------------------------------------------------ */

/**
 * create_performance_weight — Create W1(s) for sensitivity shaping.
 *
 * Standard form:
 *   W1(s) = (s/Ms + ω_B) / (s + ω_B · A)
 *
 * At low frequencies: |W1| ≈ 1/A (constrains steady-state error)
 * At ω_B (bandwidth): |W1| crosses 1
 * At high frequencies: |W1| → 1/Ms (constrains peak sensitivity)
 *
 * Parameters:
 *   A  ≈ 0: tight integral action (ε = A << 1 typically)
 *   Ms > 1: maximum peak sensitivity allowed (e.g., 1.4 to 2.0)
 *   ω_B: desired closed-loop bandwidth
 *
 * @param A              Low-frequency gain parameter (typically 0.001)
 * @param Ms             Maximum peak sensitivity (1 < Ms < 6)
 * @param omega_B        Desired bandwidth [rad/s]
 * @param n_freqs        Number of frequency points
 * @param omegas         Frequency vector
 * @param weight_out     Output: W1(jω) frequency response
 * @return               0 on success
 */
int create_performance_weight(double A, double Ms, double omega_B,
                               size_t n_freqs, const double *omegas,
                               FreqResponse **weight_out);

/**
 * create_robustness_weight — Create W3(s) for complementary sensitivity.
 *
 * Standard form:
 *   W3(s) = (s + ω_BT/A) / (ε · s + ω_BT)
 *
 * At low frequencies: |W3| ≈ A (small, allows T≈1)
 * At ω_BT (robustness bandwidth): |W3| crosses 1
 * At high frequencies: |W3| → 1/ε (constrains high-frequency T)
 *
 * This weight enforces the robustness specification:
 *   |T(jω)| ≤ 1/|W3(jω)| for all ω
 *
 * @param A              Low-frequency value (small, e.g., 0.001)
 * @param Mt             Maximum complementary sensitivity peak
 * @param omega_BT       Robustness bandwidth [rad/s]
 * @param n_freqs        Number of frequency points
 * @param omegas         Frequency vector
 * @param weight_out     Output: W3(jω) frequency response
 * @return               0 on success
 */
int create_robustness_weight(double A, double Mt, double omega_BT,
                              size_t n_freqs, const double *omegas,
                              FreqResponse **weight_out);

/**
 * create_control_weight — Create constant or high-pass W2(s).
 *
 * Form:
 *   W2(s) = k_control · (1 + s/ω_2) / (1 + s/ω_1)
 *
 * Used to limit control effort at high frequencies.
 * For constant weight, set ω_1 = ω_2 = 1 and k_control = desired value.
 *
 * @param k_control      Control weight magnitude
 * @param omega_1        Numerator corner [rad/s] (set to 1 for constant)
 * @param omega_2        Denominator corner [rad/s] (set to 1 for constant)
 * @param n_freqs        Number of frequency points
 * @param omegas         Frequency vector
 * @param weight_out     Output: W2(jω) frequency response
 * @return               0 on success
 */
int create_control_weight(double k_control, double omega_1, double omega_2,
                           size_t n_freqs, const double *omegas,
                           FreqResponse **weight_out);

/* ------------------------------------------------------------------ */
/* L5: Mixed-Sensitivity Evaluation                                   */
/* ------------------------------------------------------------------ */

/**
 * evaluate_mixed_sensitivity — Evaluate mixed-sensitivity cost.
 *
 * Computes the stacked frequency response:
 *   N(jω_k) = [W1(jω_k)·S(jω_k); W2(jω_k)·KS(jω_k); W3(jω_k)·T(jω_k)]
 *
 * Then computes the H∞ norm (maximum singular value for this
 * vector-valued transfer function) and the individual channel costs.
 *
 * The mixed-sensitivity cost γ = ||N||_∞ determines whether
 * all weighted specifications are satisfied.
 *
 * @param S             Sensitivity S(jω)
 * @param KS            Control sensitivity KS(jω)
 * @param T             Complementary sensitivity T(jω)
 * @param weights       Mixed-sensitivity weights
 * @param result        Output: evaluated cost
 * @return              0 on success
 */
int evaluate_mixed_sensitivity(const FreqResponse *S,
                                const FreqResponse *KS,
                                const FreqResponse *T,
                                const MixedSensitivityWeights *weights,
                                MixedSensitivityResult *result);

/* ------------------------------------------------------------------ */
/* L8: Glover-McFarlane Loop Shaping Design Procedure (LSDP)           */
/* ------------------------------------------------------------------ */

/**
 * struct LSDPResult — Loop shaping design procedure result.
 *
 * The LSDP (McFarlane & Glover, 1990) consists of:
 * 1. Shape the open-loop G with pre/post compensators W1, W2:
 *    G_s = W2 · G · W1
 * 2. Design a robust stabilizing controller K_∞ for the shaped plant
 * 3. Final controller: K = W1 · K_∞ · W2
 *
 * The maximum achievable stability margin ε_max is a key metric:
 *   ε_max = (1 + λ_max(XZ))^{-1/2}
 *
 * where X, Z solve the normalized coprime factor H∞ Riccati equations.
 * ε_max ∈ (0, 1]; ε_max close to 1 indicates good loop shape.
 */
typedef struct {
    double       epsilon_max;       /**< Maximum stability margin ∈ (0,1] */
    double       b_opt;             /**< b_{opt}(G_s) = ε_max (generalized) */
    double       gamma_min;         /**< Minimal H∞ cost = 1/ε_max */
    double       omega_crossover;   /**< Crossover of shaped plant [rad/s] */
    int          is_stabilizable;   /**< 1 if shaped plant is stabilizable */
} LSDPResult;

/**
 * evaluate_loop_shape — Evaluate a loop shape for LSDP.
 *
 * Checks if the loop shape L_s = W2 G W1 satisfies:
 * 1. High gain at low frequency (|L_s| >> 1 for ω << ω_c)
 * 2. Low gain at high frequency (|L_s| << 1 for ω >> ω_c)
 * 3. Roll-off rate near crossover ~ -20 dB/dec (good PM)
 *
 * Returns shape quality metrics including the maximum achievable
 * stability margin for the shaped plant.
 *
 * @param L_shaped       Shaped loop transfer L_s(jω)
 * @param result         Output: LSDP evaluation
 * @return               0 on success
 */
int evaluate_loop_shape(const FreqResponse *L_shaped,
                         LSDPResult *result);

/* ------------------------------------------------------------------ */
/* Complementary sensitivity constraints                              */
/* ------------------------------------------------------------------ */

/**
 * compute_minimum_bandwidth — Minimum bandwidth for given performance.
 *
 * Given a required disturbance attenuation A at frequency ω_d,
 * computes the minimum bandwidth needed:
 *   ω_B ≥ ω_d · (1/A)^{1/n}  for roll-off rate n.
 *
 * For integral action (n=1): ω_B ≥ ω_d / A
 *
 * @param disturbance_freq      Frequency of disturbance [rad/s]
 * @param attenuation_required  Required |S| at disturbance frequency
 * @param rolloff_rate          Loop roll-off rate (dB/dec), typically 20
 * @param min_bandwidth         Output: minimum bandwidth [rad/s]
 * @return                      0 on success
 */
int compute_minimum_bandwidth(double disturbance_freq,
                               double attenuation_required,
                               double rolloff_rate,
                               double *min_bandwidth);

/**
 * mixed_sensitivity_weights_alloc — Allocate MixedSensitivityWeights.
 */
MixedSensitivityWeights *mixed_sensitivity_weights_alloc(size_t n_freqs);

/**
 * mixed_sensitivity_weights_free — Free MixedSensitivityWeights.
 */
void mixed_sensitivity_weights_free(MixedSensitivityWeights *weights);

/**
 * print_mixed_sensitivity_report — Print mixed-sensitivity analysis.
 */
void print_mixed_sensitivity_report(const MixedSensitivityResult *result);

#ifdef __cplusplus
}
#endif

#endif /* LOOP_SHAPING_H */
