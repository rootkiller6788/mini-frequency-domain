/**
 * uncertainty_models.h — Frequency-Domain Uncertainty Modeling
 *
 * Defines structured and unstructured uncertainty representations
 * for robust control: additive, multiplicative (input/output),
 * feedback, coprime factor, and structured uncertainty descriptions.
 *
 * Reference:
 *   - Doyle, "Analysis of feedback systems with structured uncertainties"
 *     IEE Proc. 129(6):242-250 (1982)
 *   - Skogestad & Postlethwaite (2005), Ch.7-8
 *   - Zhou, Doyle, Glover, "Robust and Optimal Control" (1996), Ch.9-11
 *   - Packard & Doyle, "The complex structured singular value"
 *     Automatica 29(1):71-109 (1993)
 *
 * Course Mapping:
 *   - MIT 6.245: Multivariable robust control, μ-analysis
 *   - Stanford ENGR210B: Uncertainty modeling
 *   - Caltech CDS 212: Robust control, Δ structures
 *   - ETH 151-0563: Robust control, uncertainty descriptions
 *
 * Knowledge Levels Covered:
 *   L1: Definitions of uncertainty types (additive, multiplicative, etc.)
 *   L2: Robust stability condition for each uncertainty type
 *   L3: Complex matrix analysis, singular value constraints
 *   L8: Structured singular value μ, LFT representations
 */

#ifndef UNCERTAINTY_MODELS_H
#define UNCERTAINTY_MODELS_H

#include "robustness_freq.h"
#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L1: Uncertainty Model Types (enum)                                 */
/* ------------------------------------------------------------------ */

/**
 * enum UncertaintyType — Classification of uncertainty representation.
 *
 * Additive:          G_p = G + W_a Δ_a,  ||Δ_a||_∞ ≤ 1
 * Output Multiplicative: G_p = (I + W_o Δ_o) G,  ||Δ_o||_∞ ≤ 1
 * Input Multiplicative:  G_p = G (I + W_i Δ_i),   ||Δ_i||_∞ ≤ 1
 * Inverse Output Mult:   G_p = (I - W_io Δ_io)^{-1} G
 * Inverse Input Mult:    G_p = G (I - W_ii Δ_ii)^{-1}
 * Feedback:              G_p = G (I - Δ_f G)^{-1}
 * Coprime Factor:        G_p = (M + Δ_M)^{-1} (N + Δ_N)
 */
typedef enum {
    UNCERTAINTY_ADDITIVE = 0,
    UNCERTAINTY_OUTPUT_MULTIPLICATIVE,
    UNCERTAINTY_INPUT_MULTIPLICATIVE,
    UNCERTAINTY_INVERSE_OUTPUT_MULTIPLICATIVE,
    UNCERTAINTY_INVERSE_INPUT_MULTIPLICATIVE,
    UNCERTAINTY_FEEDBACK,
    UNCERTAINTY_COPRIME_FACTOR,
    UNCERTAINTY_STRUCTURED,
    UNCERTAINTY_COUNT
} UncertaintyType;

/**
 * struct UncertaintyWeight — Frequency-dependent uncertainty weight.
 *
 * Represents a weighting function W(jω) that bounds the uncertainty:
 *   σ̄(Δ(jω)) ≤ |W(jω)| for all ω
 *
 * Common weight forms:
 *   Type 1: W(s) = (τs + r0) / ((τ/r∞)s + 1) * k
 *   Type 2: W(s) = k / (τs + 1)^m  (low-frequency uncertainty)
 *
 * The weight is stored as a frequency response for generality,
 * but can also be described parametrically.
 */
typedef struct {
    FreqResponse *weight;       /**< |W(jω)| at each frequency */
    double        low_freq_gain; /**< |W(0)|, DC uncertainty */
    double        high_freq_gain;/**< |W(∞)|, high-frequency uncertainty */
    double        peak_gain;    /**< max |W(jω)| */
    double        omega_peak;   /**< Frequency of peak gain */
    int           is_proper;    /**< 1 if W(s) is proper (no differentiation) */
} UncertaintyWeight;

/**
 * struct AdditiveUncertainty — Additive uncertainty model.
 *
 * G_p(s) = G(s) + W_a(s) Δ_a(s),  ||Δ_a||_∞ ≤ 1
 *
 * Robust stability condition:
 *   ||W_a K S||_∞ < 1   or equivalently   ||W_a K (I+GK)^{-1}||_∞ < 1
 *
 * The weight W_a bounds the absolute error: |G_p(jω) - G(jω)| ≤ |W_a(jω)|
 */
typedef struct {
    FreqResponse       *G;         /**< Nominal plant G(jω) */
    UncertaintyWeight   W_a;       /**< Additive uncertainty weight */
    double              norm_bound; /**< Required: ||W_a K S||_∞ < 1 */
} AdditiveUncertainty;

/**
 * struct MultiplicativeUncertainty — Output multiplicative uncertainty.
 *
 * G_p(s) = (I + W_o(s) Δ_o(s)) G(s),  ||Δ_o||_∞ ≤ 1
 *
 * Robust stability condition:
 *   ||W_o T||_∞ < 1   where T = G K (I + G K)^{-1}
 *
 * This is the most common uncertainty model. W_o bounds the
 * relative error: |(G_p - G) / G| ≤ |W_o|
 */
typedef struct {
    FreqResponse       *G;         /**< Nominal plant G(jω) */
    UncertaintyWeight   W_o;       /**< Output multiplicative weight */
    FreqResponse       *T;         /**< Complementary sensitivity T(jω) */
    double              rob_stab_margin; /**< 1 - ||W_o T||_∞, positive=stable */
    int                 is_robustly_stable; /**< 1 if ||W_o T||_∞ < 1 */
} MultiplicativeUncertainty;

/**
 * struct InverseMultiplicativeUncertainty — Inverse multiplicative.
 *
 * G_p(s) = G(s) (I + W_iI(s) Δ_iI(s))^{-1},  ||Δ_iI||_∞ ≤ 1
 *
 * Robust stability condition: ||W_iI S||_∞ < 1
 * Useful for plants with uncertainty at low frequencies (e.g., friction).
 */
typedef struct {
    FreqResponse       *G;
    UncertaintyWeight   W_ii;
    FreqResponse       *S;
    double              rob_stab_margin;
    int                 is_robustly_stable;
} InverseMultiplicativeUncertainty;

/**
 * struct StructuredUncertainty — Block-diagonal structured uncertainty.
 *
 * Δ = diag(δ₁ I_{r₁}, ..., δ_s I_{r_s}, Δ₁, ..., Δ_f)
 *
 * where δ_i ∈ C (repeated scalar blocks) and Δ_j ∈ C^{m_j×m_j}
 * (full complex blocks). This is the most general uncertainty
 * representation for μ-analysis.
 */
typedef struct {
    int     n_blocks;               /**< Total number of blocks */
    int    *block_sizes;            /**< Size of each block, length n_blocks */
    int    *block_types;            /**< 0=repeated scalar, 1=full block */
    int     total_uncertainty_dim;  /**< Σ block_sizes[i] */
} StructuredUncertainty;

/* ------------------------------------------------------------------ */
/* L1: LFT (Linear Fractional Transformation) Structures              */
/* ------------------------------------------------------------------ */

/**
 * struct LFTModel — Upper LFT representation.
 *
 * N = [N11 N12; N21 N22] partitioned compatibly with Δ.
 * The perturbed system is F_u(N, Δ) = N22 + N21 Δ (I - N11 Δ)^{-1} N12
 *
 * This is the standard framework for robust stability/performance
 * analysis using the structured singular value μ.
 */
typedef struct {
    int                n_states;   /**< Number of states in generalized plant */
    int                n_inputs;   /**< Total inputs [w; u] */
    int                n_outputs;  /**< Total outputs [z; y] */
    int                n_delta;    /**< Dimension of uncertainty Δ */
    double complex    *A;          /**< State matrix, n_states × n_states */
    double complex    *B;          /**< Input matrix, n_states × n_inputs */
    double complex    *C;          /**< Output matrix, n_outputs × n_states */
    double complex    *D;          /**< Feedthrough, n_outputs × n_inputs */
} LFTModel;

/* ------------------------------------------------------------------ */
/* L5: Uncertainty Computation API                                    */
/* ------------------------------------------------------------------ */

/**
 * create_uniform_weight — Create a uniform uncertainty weight.
 *
 * W(jω) = magnitude for all ω. Simplest weight form.
 *
 * @param magnitude     Constant weight magnitude
 * @param n_freqs       Number of frequency points for weight
 * @param omegas        Frequency vector
 * @param weight_out    Output: allocated uncertainty weight
 * @return              0 on success
 */
int create_uniform_weight(double magnitude, size_t n_freqs,
                           const double *omegas,
                           UncertaintyWeight *weight_out);

/**
 * create_parametric_weight — Create weight from parameters.
 *
 * W(s) = k * (τ_z * s + 1) / (τ_p * s + 1)
 *
 * This is the standard first-order weight. At DC: |W(0)| = k.
 * At high frequency: |W(∞)| = k * τ_z / τ_p.
 *
 * @param k             DC gain
 * @param tau_z         Zero time constant (τ_z < τ_p for high-freq emphasis)
 * @param tau_p         Pole time constant
 * @param n_freqs       Number of frequency points
 * @param omegas        Frequency vector [rad/s]
 * @param weight_out    Output: allocated uncertainty weight
 * @return              0 on success
 */
int create_parametric_weight(double k, double tau_z, double tau_p,
                              size_t n_freqs, const double *omegas,
                              UncertaintyWeight *weight_out);

/**
 * compute_additive_uncertainty — Setup additive uncertainty model.
 *
 * Computes the robust stability condition for additive uncertainty:
 *   ||W_a K S||_∞ < 1
 *
 * @param G            Nominal plant frequency response
 * @param W_a          Additive uncertainty weight (must be pre-computed)
 * @param KS           Controller times sensitivity (K(jω)S(jω))
 * @param unc_out      Output: additive uncertainty model with verdict
 * @return             0 on success
 */
int compute_additive_uncertainty(const FreqResponse *G,
                                  const UncertaintyWeight *W_a,
                                  const FreqResponse *KS,
                                  AdditiveUncertainty *unc_out);

/**
 * compute_multiplicative_uncertainty — Setup multiplicative uncertainty model.
 *
 * Computes the robust stability condition for output multiplicative
 * uncertainty: ||W_o T||_∞ < 1
 *
 * This is the most widely used uncertainty model. T = L/(1+L).
 *
 * @param G            Nominal plant frequency response
 * @param W_o          Output multiplicative uncertainty weight
 * @param T            Complementary sensitivity T(jω)
 * @param unc_out      Output: multiplicative uncertainty model with verdict
 * @return             0 on success
 */
int compute_multiplicative_uncertainty(const FreqResponse *G,
                                        const UncertaintyWeight *W_o,
                                        const FreqResponse *T,
                                        MultiplicativeUncertainty *unc_out);

/**
 * estimate_uncertainty_weight_from_data — Estimate W from measurements.
 *
 * Given nominal model G and a set of perturbed plant measurements
 * G_p[i] at each frequency, estimates the multiplicative weight
 * W_o(jω) as the envelope:
 *   |W_o(jω_k)| = max_i |(G_p[i](jω_k) - G(jω_k)) / G(jω_k)|
 *
 * @param G                Nominal plant
 * @param perturbed        Array of n_pert perturbed plant responses
 * @param n_pert           Number of perturbed plants
 * @param weight_out       Output: estimated uncertainty weight
 * @return                 0 on success
 */
int estimate_uncertainty_weight_from_data(const FreqResponse *G,
                                           const FreqResponse **perturbed,
                                           int n_pert,
                                           UncertaintyWeight *weight_out);

/**
 * compute_robust_stability_margin — General robust stability check.
 *
 * For a given uncertainty type, computes the robust stability
 * margin: 1 / μ_Δ(N11) or via the small-gain condition.
 *
 * Returns the margin: value > 1 implies robust stability with
 * room to spare; value < 1 implies potential instability.
 *
 * @param uncertainty_type    Type of uncertainty model
 * @param rs_condition        The ||W·M||_∞ value to check against 1
 * @param margin_out          Output: robustness margin
 * @param is_stable           Output: 1 if robustly stable, 0 if not
 * @return                    0 on success
 */
int compute_robust_stability_margin(UncertaintyType uncertainty_type,
                                     double rs_condition,
                                     double *margin_out, int *is_stable);

/**
 * create_structured_uncertainty — Define structured uncertainty Δ.
 *
 * Creates a block-diagonal structured uncertainty description
 * for μ-analysis. Each block i is specified by its size and type
 * (repeated scalar or full block).
 *
 * Example: Δ = diag(δ₁, δ₂, Δ₃) where δ₁,δ₂ ∈ C (scalar) and
 * Δ₃ ∈ C^{2×2} has block_sizes=[1,1,2], block_types=[0,0,1].
 *
 * @param block_sizes       Array of block sizes
 * @param block_types       Array of block types (0=scalar, 1=full)
 * @param n_blocks          Number of blocks
 * @param delta_out         Output: structured uncertainty descriptor
 * @return                  0 on success
 */
int create_structured_uncertainty(const int *block_sizes,
                                   const int *block_types,
                                   int n_blocks,
                                   StructuredUncertainty *delta_out);

/**
 * uncertainty_weight_free — Free an uncertainty weight.
 */
void uncertainty_weight_free(UncertaintyWeight *weight);

/**
 * print_uncertainty_report — Print uncertainty analysis report.
 */
void print_uncertainty_report(const MultiplicativeUncertainty *unc);

/* ------------------------------------------------------------------ */
/* L3: Gap Metric — Distance between plants                           */
/* ------------------------------------------------------------------ */

/**
 * struct GapMetric — ν-gap metric between two plants.
 *
 * The ν-gap metric (Vinnicombe, 1993) measures the distance between
 * two plants in terms of closed-loop behavior:
 *   δ_ν(G₁, G₂) = || (I+G₂G₂*)^{-1/2} (G₁-G₂) (I+G₁*G₁)^{-1/2} ||_∞
 *
 * δ_ν ∈ [0, 1]. δ_ν < 1 is the robust stability condition.
 * A controller stabilizing G₁ will stabilize all G₂ with
 * δ_ν(G₁, G₂) < b_{G₁,K} where b_{G₁,K} is the generalized
 * stability margin.
 *
 * Reference: Vinnicombe, "Uncertainty and Feedback" (2001)
 */
typedef struct {
    double nu_gap;              /**< ν-gap metric between G1 and G2 */
    double gen_stability_margin;/**< b_{G,K} = ||[I;K](I-GK)^{-1}[I G]||_∞^{-1} */
    int    winding_condition;   /**< 1 if winding number condition satisfied */
} GapMetric;

/**
 * compute_nu_gap_metric — Compute ν-gap between two SISO plants.
 *
 * @param G1           Frequency response of first plant
 * @param G2           Frequency response of second plant
 * @param gap_out      Output: ν-gap metric result
 * @return             0 on success
 */
int compute_nu_gap_metric(const FreqResponse *G1, const FreqResponse *G2,
                           GapMetric *gap_out);

#ifdef __cplusplus
}
#endif

#endif /* UNCERTAINTY_MODELS_H */
