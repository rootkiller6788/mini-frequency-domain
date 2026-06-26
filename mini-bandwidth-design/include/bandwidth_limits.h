/**
 * bandwidth_limits.h — Fundamental Bandwidth Limitations
 *
 * Documents and computes the fundamental, unavoidable limits on
 * achievable control system bandwidth. These limits arise from
 * physics (causality, time delay), mathematics (analytic function
 * theory, Bode integrals), and practical constraints.
 *
 * The Bode Sensitivity Integral (Bode, 1945):
 *   For open-loop stable plants with at least 2-pole roll-off:
 *     ∫₀^∞ ln|S(jω)| dω = π · Σ Re(p_i)   (where p_i are RHP poles)
 *   Or equivalently (no RHP poles):
 *     ∫₀^∞ ln|S(jω)| dω = 0
 *
 *   Meaning: The area of sensitivity reduction (ln|S| < 0) must be
 *   balanced by sensitivity amplification (ln|S| > 0) elsewhere.
 *   This is the "waterbed effect" — pushing sensitivity down in one
 *   frequency band forces it up in another.
 *
 * Bode Gain-Phase Relation (L4):
 *   For a minimum-phase transfer function L(s):
 *     ∠L(jω₀) = (1/π) ∫_{-∞}^∞ (d ln|L| / du) · ln|coth(|u|/2)| du
 *   Approximate form:
 *     ∠L(jω₀) ≈ (π/2) · d(log₁₀|L|) / d(log₁₀ ω)
 *   Meaning: -20 dB/dec slope → -90° phase; -40 dB/dec → -180°.
 *   To achieve > 90° phase margin, the crossover slope must be
 *   shallower than -40 dB/dec.
 *
 * RHP Zero Limitation (Freudenberg & Looze, 1985):
 *   For a RHP zero at s = z (z > 0):
 *     M_s ≥ ∏ᵢ |(z + p̄ᵢ) / (z - pᵢ)|   (over all RHP poles pᵢ)
 *   The achievable bandwidth is limited: ω_B < z/2 (practical rule).
 *   A RHP zero fundamentally limits the maximum bandwidth.
 *
 * RHP Pole Limitation:
 *   For a RHP pole at s = p (p > 0):
 *     The bandwidth must satisfy: ω_B > 2·p
 *   RHP poles demand high bandwidth for stabilization.
 *
 * Time Delay Limitation (Skogestad & Postlethwaite, 2005):
 *   For a plant with time delay τ:
 *     ω_B · τ < π/3  ≈ 1.05   (for PM > 60°)
 *     ω_B · τ < 1      (approximate practical limit)
 *   Time delay fundamentally limits bandwidth.
 *
 * Reference:
 *   - Bode, H.W. (1945), Ch.16-18
 *   - Freudenberg & Looze (1985), "Right Half Plane Poles and Zeros
 *     and Design Tradeoffs in Feedback Systems", IEEE TAC 30(6)
 *   - Doyle, Francis, Tannenbaum (1992), Ch.6
 *   - Seron, Braslavsky, Goodwin (1997), "Fundamental Limitations
 *     in Filtering and Control", Springer
 *   - Skogestad & Postlethwaite (2005), Ch.5
 *   - Stein, G. (2003), "Respect the Unstable", IEEE Control Systems
 *
 * Course Mapping:
 *   - MIT 6.302: Fundamental bandwidth limits, Bode integral
 *   - Cambridge 4F2: Bode integral, design trade-offs
 *   - Caltech CDS 212: Robustness limitations
 *   - ETH 151-0563: Performance limits
 *   - Stanford ENGR210B: Fundamental limitations
 *
 * Knowledge Levels:
 *   L4: Bode integrals, RHP zero/pole limits, time delay limits
 *   L5: Numerical computation of bandwidth bounds
 */
#ifndef BANDWIDTH_LIMITS_H
#define BANDWIDTH_LIMITS_H

#include "bandwidth_spec.h"
#include "bandwidth_loop.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L4: Bode Sensitivity Integral
 * =================================================================== */

/**
 * Compute the Bode sensitivity integral numerically.
 *
 * I = ∫₀^∞ ln|S(jω)| dω
 *
 * For stable L(s) with at least 2-pole roll-off, I = 0.
 * For L(s) with RHP poles p_i: I = π · Σ Re(p_i).
 *
 * The integral is computed over a finite frequency range [ω₁, ω₂]
 * using trapezoidal integration on a logarithmic frequency grid.
 *
 * Returns the integral value.
 */
double bode_sensitivity_integral(
    const TransferFunction *L,
    double omega_min,
    double omega_max,
    int num_points);

/**
 * Compute the Bode sensitivity integral using analytic formula
 * for systems with known RHP poles.
 *
 * I_theoretical = π · Σ Re(p_rhp_i)
 */
double bode_sensitivity_integral_theoretical(
    const double *rhp_poles, int num_rhp_poles);

/**
 * Verify the Bode integral by comparing numerical and theoretical
 * values. Returns the relative error.
 */
double bode_integral_verify(
    const TransferFunction *L,
    const double *rhp_poles, int num_rhp_poles,
    double omega_min, double omega_max, int num_points);

/* ===================================================================
 * L4: Bode Gain-Phase Relation (Bode, 1945)
 * =================================================================== */

/**
 * Compute phase from gain slope using the approximate Bode formula:
 * ∠L(jω) ≈ (π/2) · d(log₁₀|L|)/d(log₁₀ ω) · (180/π)
 *         = 90° × slope in decades
 *
 * Given magnitude values on a log-spaced frequency grid,
 * estimates the phase at each frequency.
 *
 * Parameters:
 *   omega:    array of frequencies [rad/s] (log-spaced)
 *   mag_dB:   array of magnitudes [dB]
 *   n:        number of frequency points
 *   phase_deg_out: output array of estimated phase [deg]
 */
void bode_phase_from_gain(
    const double *omega,
    const double *mag_dB,
    int n,
    double *phase_deg_out);

/**
 * Compute the minimum phase for a given gain function.
 * Solves the full Bode integral for the phase at frequency ω₀:
 *   φ(ω₀) = (1/π) ∫_{-∞}^{∞} (dM/du) · ln|coth(|u|/2)| du
 * where M(u) = ln|L(j e^u)|.
 *
 * Returns phase in degrees.
 */
double minimum_phase_at_frequency(
    const TransferFunction *L, double omega);

/* ===================================================================
 * L4: RHP Zero Bandwidth Limitation
 * =================================================================== */

/**
 * Compute the maximum achievable bandwidth given a RHP zero at s = z.
 *
 * For bandwidth defined as the -3dB frequency of T(s):
 *   ω_B_max ≈ z / 2     (practical engineering rule)
 *   ω_B_max < z         (theoretical absolute bound)
 *
 * More precisely (Skogestad, 2005):
 *   For acceptable performance (M_s < 2), ω_B < z/2.
 *
 * Returns the recommended maximum bandwidth [rad/s].
 */
double rhp_zero_bandwidth_limit(double z, double Ms_max);

/**
 * Compute the lower bound on sensitivity peak due to RHP zero.
 *
 * For a RHP zero at z and RHP poles at p_i:
 *   M_s,min = ∏ |(z + conj(p_i)) / (z - p_i)|
 *
 * If there are no RHP poles, the product is 1 and the RHP zero
 * does not by itself force a sensitivity peak > 1. However,
 * combined with bandwidth requirements, the constraint is binding.
 */
double rhp_zero_sensitivity_bound(
    double z,
    const double *rhp_poles, int num_rhp_poles);

/**
 * Compute the Poisson integral constraint from a RHP zero.
 * For T(s) having a RHP zero at z = x+jy (x > 0):
 *   ∫₀^∞ ln|T(jω)| · (2x/(x² + (ω-y)²)) · dω/π = ln|B_p^{-1}(z)|
 *
 * This imposes frequency-domain constraints on T(s).
 * Returns the integral value. The constraint means |T| cannot be
 * arbitrarily shaped in the presence of RHP zeros.
 */
double poisson_integral_rhp_zero(
    double z_real, double z_imag,
    const double *rhp_poles, int num_rhp_poles);

/* ===================================================================
 * L4: RHP Pole Bandwidth Requirement
 * =================================================================== */

/**
 * Compute the minimum required bandwidth for stabilization
 * of a plant with RHP pole at s = p.
 *
 * For acceptable stabilization:
 *   ω_B_min > 2 · p     (practical rule)
 *   ω_B_min > p         (theoretical minimum)
 *
 * Returns the recommended minimum bandwidth [rad/s].
 */
double rhp_pole_bandwidth_requirement(double p);

/**
 * Compute the RHP pole-zero conflict indicator.
 * If a RHP zero is closer to the origin than a RHP pole (z < p),
 * the system is extremely difficult to control because the zero
 * limits bandwidth while the pole demands high bandwidth.
 *
 * Returns a "difficulty index" d ≥ 0:
 *   d = 0: no conflict
 *   0 < d < 1: moderate difficulty
 *   d ≥ 1: severe difficulty (z < p)
 */
double rhp_pole_zero_conflict_index(double p, double z);

/* ===================================================================
 * L4: Time Delay Bandwidth Limitation
 * =================================================================== */

/**
 * Maximum bandwidth achievable with a time delay τ.
 *
 * The delay contributes phase lag: ∠e^{-jωτ} = -ωτ [rad] = -57.3·ωτ [deg].
 * To maintain phase margin φ_m:
 *   ω_c · τ < π - φ_m    (in radians)
 *   ω_c < (π - φ_m) / τ
 *
 * For φ_m = 60°=π/3:  ω_c < (π - π/3)/τ = 2π/(3τ)
 * For φ_m = 45°=π/4:  ω_c < (3π/4)/τ
 *
 * Since ω_B ≈ ω_c for typical designs:
 *   ω_B_max = (π - φ_m) / τ   [rad/s]
 *
 * Parameters:
 *   tau:     time delay [s]
 *   phi_m:   desired phase margin [rad]
 *   Returns: maximum bandwidth [rad/s]
 */
double delay_bandwidth_limit(double tau, double phi_m_rad);

/**
 * Maximum delay allowed for a target bandwidth.
 * Inverse of delay_bandwidth_limit:
 *   τ_max = (π - φ_m) / ω_B
 */
double max_delay_for_bandwidth(double omega_B, double phi_m_rad);

/* ===================================================================
 * L4: Waterbed Effect Analysis
 * =================================================================== */

/**
 * Compute the "waterbed" trade-off: if sensitivity is reduced
 * by ΔS_dB in a low-frequency band [0, ω₁], the resulting
 * sensitivity peak is at least:
 *
 *   M_s ≥ (1/ω₁) · (10^{ΔS_dB/20} - 1) [simplified estimate]
 *
 * This follows from the Bode integral constraint.
 *
 * Parameters:
 *   delta_S_dB: sensitivity reduction in low band [dB]
 *   omega_1:    upper bound of the reduced band [rad/s]
 *   omega_2:    frequency where the peak occurs (typically ω_B)
 *   Returns: estimated minimum sensitivity peak
 */
double waterbed_peak_estimate(
    double delta_S_dB,
    double omega_1,
    double omega_2);

/**
 * Given a maximum allowed sensitivity peak Ms_max, compute the
 * maximum feasible sensitivity reduction in [0, ω₁].
 *
 * ΔS_max_dB = 20·log₁₀(M_s_max · ω₁/ω₂)
 *
 * Returns the maximum feasible reduction [dB].
 */
double waterbed_max_reduction(
    double Ms_max, double omega_1, double omega_2);

/* ===================================================================
 * L5: Comprehensive Bandwidth Limit Analysis
 * =================================================================== */

/**
 * struct BandwidthLimits — aggregated bandwidth limits from all
 * fundamental constraints.
 */
typedef struct {
    double omega_B_min_rhp_pole;    /* min BW for RHP pole stabilization */
    double omega_B_max_rhp_zero;    /* max BW due to RHP zero */
    double omega_B_max_delay;       /* max BW due to time delay */
    double omega_B_max_actuator;    /* max BW due to actuator saturation */
    double omega_B_max_sensor;      /* max BW due to sensor bandwidth */
    double omega_B_max_sampling;    /* max BW due to sampling (Nyquist) */
    double omega_B_max_noise;       /* max BW due to noise attenuation req */
    double omega_B_overall_min;     /* overall min = max of all lower bounds */
    double omega_B_overall_max;     /* overall max = min of all upper bounds */
    int     is_feasible;            /* 1 if min ≤ max */
    int     binding_constraint;     /* which constraint is most limiting */
    char    binding_name[64];       /* name of the binding constraint */
} BandwidthLimits;

/**
 * Compute all bandwidth limits for a given plant and specification.
 * Aggregates RHP zero, RHP pole, delay, actuator, sensor, sampling,
 * and noise constraints.
 */
BandwidthLimits bandwidth_limits_compute(
    const TransferFunction *G,
    const BandwidthSpec *spec);

/**
 * Compute the achievable bandwidth envelope: for each frequency,
 * what is the maximum achievable |T(jω)| given fundamental limits?
 *
 * Fills magnitude_dB_out with the envelope values at each frequency
 * in the omega array.
 */
void achievable_bandwidth_envelope(
    const TransferFunction *G,
    const BandwidthSpec *spec,
    const double *omega, int n,
    double *magnitude_dB_out);

/**
 * Print a human-readable summary of all bandwidth limits.
 */
void bandwidth_limits_print(const BandwidthLimits *limits);

#ifdef __cplusplus
}
#endif

#endif /* BANDWIDTH_LIMITS_H */