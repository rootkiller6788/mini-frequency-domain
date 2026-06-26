/**
 * lead_compensator.h - Lead Compensator Design
 *
 * A lead compensator has transfer function:
 *   C(s) = K * (Ts + 1) / (alpha*T*s + 1),  0 < alpha < 1
 *
 * The pole is further from the origin than the zero (|p| > |z|), producing
 * a phase lead that can improve phase margin and system bandwidth.
 *
 * Theory (L4 - Maximum Phase Lead Theorem):
 *   Given alpha in (0,1), the maximum phase lead phi_max occurs at
 *   frequency omega_m = 1/(T*sqrt(alpha)), and:
 *     sin(phi_max) = (1 - alpha) / (1 + alpha)
 *   Equivalently: alpha = (1 - sin(phi_max)) / (1 + sin(phi_max))
 *
 * Design Procedure (L5):
 *   1. Determine required phase lead: phi_lead = PM_desired - PM_current + margin
 *   2. Compute alpha from phi_lead
 *   3. Place omega_m at desired crossover frequency
 *   4. Compute T = 1/(omega_m * sqrt(alpha))
 *   5. Adjust gain K to maintain crossover
 *
 * Bode Plot Effect:
 *   - Magnitude: +20 dB/dec slope between zero (1/T) and pole (1/(alpha*T))
 *   - Phase:   positive "bump" from roughly 0.1/T to 10/(alpha*T)
 *   - Maximum phase at omega_m = 1/(T*sqrt(alpha))
 *   - Magnitude at omega_m: |C(j*omega_m)| = 1/sqrt(alpha) in linear, 10*log10(1/alpha) dB
 *
 * Practical Limits (L6):
 *   - alpha typically 0.05 to 0.3 (phi_max ≈ 30° to 65°)
 *   - Single lead stage provides at most about 55-60° practical phase boost
 *   - Multiple lead stages can be cascaded for more phase lead
 *   - Noise amplification at high frequencies is the limiting factor
 *
 * Reference:
 *   - Ogata (2010), Ch.9.2-9.3
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6.3
 *   - Astrom & Murray (2008), Ch.11.3
 *   - Nise (2015), Ch.11.2-11.3
 *
 * Course Mapping:
 *   - MIT 6.302: Lead compensation design
 *   - Stanford ENGR105: Phase margin improvement
 *   - Cambridge 3F2: Lead network design
 *   - ETH 151-0591: Phasenanhebende Kompensation
 *   - Berkeley ME132: Lead compensator tuning
 *   - Caltech CDS 110: Bode lead design
 */
#ifndef LEAD_COMPENSATOR_H
#define LEAD_COMPENSATOR_H

#include "freq_compensator.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Lead Compensator Structure ──────────────────────── */
typedef struct {
    double alpha;       /* 0 < alpha < 1, pole/zero ratio */
    double T;           /* time constant (seconds) */
    double K;           /* DC gain */
    double phi_max;     /* maximum phase lead (rad) */
    double omega_m;     /* frequency of max phase lead (rad/s) */
    double z;           /* zero location: z = -1/T */
    double p;           /* pole location: p = -1/(alpha*T) */
} LeadCompensator;

/* ─── Lead Design Methods ─────────────────────────────── */

/**
 * lead_design_alpha_from_phi - Compute alpha for required phase lead.
 *
 * Theorem: alpha = (1 - sin(phi)) / (1 + sin(phi))
 * This is derived from sin(phi) = (1-alpha)/(1+alpha).
 *
 * @param phi_required  Required phase lead (rad), typically 0.3-1.0 rad (17-57 deg)
 * @return              alpha in (0,1), or -1 if phi out of range
 */
double lead_design_alpha_from_phi(double phi_required);

/**
 * lead_design_phi_from_alpha - Compute maximum phase lead from alpha.
 *
 * @param alpha  Pole/zero ratio, 0 < alpha < 1
 * @return       Maximum phase lead (rad)
 */
double lead_design_phi_from_alpha(double alpha);

/**
 * lead_design_omega_m - Compute frequency of maximum phase lead.
 *
 * omega_m = 1 / (T * sqrt(alpha))
 *
 * @param alpha  Pole/zero ratio
 * @param T      Time constant
 * @return       omega_m (rad/s)
 */
double lead_design_omega_m(double alpha, double T);

/**
 * lead_design_T - Compute T to place omega_m at target frequency.
 *
 * T = 1 / (omega_target * sqrt(alpha))
 *
 * @param alpha          Pole/zero ratio
 * @param omega_target   Desired omega_m (rad/s)
 * @return               Time constant T
 */
double lead_design_T(double alpha, double omega_target);

/**
 * lead_design_mag_at_omega - Magnitude of lead compensator at frequency omega.
 *
 * |C(jw)| = K * sqrt(1 + (wT)^2) / sqrt(1 + (alpha*wT)^2)
 *
 * @param lead   Lead compensator
 * @param omega  Frequency (rad/s)
 * @return       Magnitude (linear)
 */
double lead_design_mag_at_omega(const LeadCompensator *lead, double omega);

/**
 * lead_design_phase_at_omega - Phase contribution at frequency omega.
 *
 * arg(C(jw)) = atan(wT) - atan(alpha*wT)
 *
 * @param lead   Lead compensator
 * @param omega  Frequency (rad/s)
 * @return       Phase (rad)
 */
double lead_design_phase_at_omega(const LeadCompensator *lead, double omega);

/**
 * lead_design_gain_for_crossover - Compute K to maintain crossover.
 *
 * Given plant magnitude |G(j*wc)|, compute K such that
 * |G(j*wc)| * K * |C_norm(j*wc)| = 1 (0 dB)
 *
 * @param plant              Plant transfer function
 * @param omega_crossover    Desired crossover frequency (rad/s)
 * @param alpha              Lead alpha parameter
 * @param T_lead             Lead time constant
 * @return                   Required gain K
 */
double lead_design_gain_for_crossover(const TransferFunction *plant,
                                       double omega_crossover,
                                       double alpha, double T_lead);

/**
 * lead_design_full - Complete lead compensator design.
 *
 * Given plant, current phase margin, desired phase margin, and
 * desired crossover frequency, compute the full lead compensator.
 *
 * Algorithm (L5):
 *   1. phi_required = PM_desired - PM_current + safety_margin (5-10 deg)
 *   2. alpha = (1-sin(phi_required)) / (1+sin(phi_required))
 *   3. T = 1/(omega_c * sqrt(alpha))
 *   4. K = 1/(|G(j*wc)| * |C_norm(j*wc)|)
 *
 * @param plant           Plant transfer function
 * @param PM_current      Current phase margin (rad)
 * @param PM_desired      Desired phase margin (rad)
 * @param omega_c         Desired crossover frequency (rad/s)
 * @param safety_margin   Extra phase margin (rad), typically 0.087-0.175 (5-10 deg)
 * @return                Lead compensator (caller must free)
 */
LeadCompensator *lead_design_full(const TransferFunction *plant,
                                   double PM_current, double PM_desired,
                                   double omega_c, double safety_margin);

/**
 * lead_design_for_plant - Quick lead design given plant and specs.
 *
 * Simplified interface that computes current PM automatically.
 *
 * @param plant           Plant transfer function
 * @param omega_c         Desired crossover frequency (rad/s)
 * @param PM_desired      Desired phase margin (rad)
 * @return                Lead compensator
 */
LeadCompensator *lead_design_for_plant(const TransferFunction *plant,
                                        double omega_c, double PM_desired);

/**
 * lead_design_multi_stage - Multi-stage lead compensator.
 *
 * When a single lead stage cannot provide enough phase, use n stages.
 * Each stage provides phi_required/n phase lead.
 *
 * @param phi_required   Total required phase lead (rad)
 * @param omega_c        Desired crossover (rad/s)
 * @param n_stages       Number of lead stages (2 or 3 typical)
 * @param K_total        Total DC gain
 * @return               Array of n_stages LeadCompensator structs (caller frees)
 */
LeadCompensator *lead_design_multi_stage(double phi_required, double omega_c,
                                          int n_stages, double K_total);

/* ─── Lead Compensator Construction ──────────────────── */
LeadCompensator *lead_create(double alpha, double T, double K);
void lead_free(LeadCompensator *lead);
LeadCompensator *lead_copy(const LeadCompensator *lead);
TransferFunction *lead_to_tf(const LeadCompensator *lead);
void lead_print(const LeadCompensator *lead);

/**
 * lead_validate - Check if lead parameters are practically feasible.
 *
 * @return 0 if valid, -1 if alpha out of range, -2 if T invalid, -3 if K invalid
 */
int lead_validate(const LeadCompensator *lead);

/**
 * lead_estimate_noise_gain - Estimate high-frequency noise amplification.
 *
 * Lead compensator amplifies high frequencies by factor 1/alpha.
 * This function computes |C(j*inf)| = K/alpha.
 *
 * @return High-frequency gain (linear)
 */
double lead_estimate_noise_gain(const LeadCompensator *lead);

/**
 * lead_sensitivity_check - Compute sensitivity of phase to parameter variations.
 *
 * Returns d(phase)/d(alpha) at omega_m, indicating how sensitive
 * the achieved phase margin is to component tolerances.
 *
 * @param lead  Lead compensator
 * @return      d(phi_max)/d(alpha)
 */
double lead_sensitivity_check(const LeadCompensator *lead);

#ifdef __cplusplus
}
#endif
#endif /* LEAD_COMPENSATOR_H */
