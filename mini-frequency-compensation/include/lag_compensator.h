/**
 * lag_compensator.h - Lag Compensator Design
 *
 * A lag compensator has transfer function:
 *   C(s) = K * (Ts + 1) / (beta*T*s + 1),  beta > 1
 *
 * The pole is closer to the origin than the zero (|p| < |z|), producing
 * a phase lag. The primary purpose is to increase low-frequency gain
 * (reduce steady-state error) while maintaining phase margin at crossover.
 *
 * Theory (L4 - Lag Network Phase Properties):
 *   The maximum phase lag occurs at omega_m = 1/(T*sqrt(beta)):
 *     sin(phi_lag_max) = (beta - 1) / (beta + 1)
 *   However, the lag is placed at frequencies well below crossover
 *   (typically omega_z/10 < omega_c) so the negative phase contribution
 *   at crossover is minimal (usually 5-12 degrees).
 *
 * Design Procedure (L5):
 *   1. Determine required low-frequency gain increase: boost = ess_current/ess_desired
 *   2. Choose beta = boost (or beta = boost * safety_factor)
 *   3. Place zero well below crossover: omega_z = omega_c / (5 to 20)
 *   4. Compute T = 1/omega_z
 *   5. Pole is at -1/(beta*T), which is even lower
 *   6. Adjust gain K to maintain crossover frequency
 *
 * Bode Plot Effect:
 *   - Magnitude: -20 dB/dec between pole (1/(beta*T)) and zero (1/T)
 *   - DC gain increase: beta in linear, 20*log10(beta) dB
 *   - Phase: negative "dip" from roughly 0.1/(beta*T) to 10/T
 *   - Maximum phase lag at omega_m = 1/(T*sqrt(beta))
 *   - Phase contribution at omega_c: approximately -atan(beta*T*wc) + atan(T*wc)
 *
 * Practical Limits (L6):
 *   - beta typically 2 to 20 (6 to 26 dB DC boost)
 *   - Zero placed at omega_c/10 or lower to minimize phase lag at crossover
 *   - Higher beta gives more DC boost but larger phase lag
 *   - T becomes large for low omega_z, requiring large capacitors in analog
 *
 * Reference:
 *   - Ogata (2010), Ch.9.4-9.5
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6.4
 *   - Astrom & Murray (2008), Ch.11.3
 *   - Nise (2015), Ch.11.4-11.5
 *
 * Course Mapping:
 *   - MIT 6.302: Lag compensation for error reduction
 *   - Stanford ENGR105: Steady-state error improvement
 *   - Cambridge 3F2: Lag network design
 *   - ETH 151-0591: Phasenabsenkende Kompensation
 *   - Berkeley ME132: Lag compensator tuning
 *   - Caltech CDS 110: Bode lag design
 */
#ifndef LAG_COMPENSATOR_H
#define LAG_COMPENSATOR_H

#include "freq_compensator.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Lag Compensator Structure ───────────────────────── */
typedef struct {
    double beta;        /* beta > 1, zero/pole ratio (low-freq gain boost) */
    double T;           /* time constant (seconds) */
    double K;           /* DC gain */
    double phi_lag_max; /* maximum phase lag (rad, negative) */
    double omega_m;     /* frequency of max phase lag (rad/s) */
    double z;           /* zero location: z = -1/T */
    double p;           /* pole location: p = -1/(beta*T) */
} LagCompensator;

/* ─── Lag Design Methods ──────────────────────────────── */

/**
 * lag_design_beta_from_boost - Compute beta for required DC boost.
 *
 * beta = boost_desired (or boost * safety factor)
 * DC gain increase = 20*log10(beta) dB
 *
 * @param boost_desired  Required low-frequency gain increase (linear)
 * @return               beta > 1, or -1 if boost <= 1
 */
double lag_design_beta_from_boost(double boost_desired);

/**
 * lag_design_boost_from_beta - Compute DC boost from beta.
 *
 * @param beta  Zero/pole ratio (>1)
 * @return      DC gain increase factor (linear)
 */
double lag_design_boost_from_beta(double beta);

/**
 * lag_design_omega_m - Frequency of maximum phase lag.
 *
 * omega_m = 1 / (T * sqrt(beta))
 *
 * @param beta  Zero/pole ratio
 * @param T     Time constant
 * @return      omega_m (rad/s)
 */
double lag_design_omega_m(double beta, double T);

/**
 * lag_design_T_from_crossover - Compute T to place zero well below crossover.
 *
 * T = factor / omega_c, where factor is typically 5 to 20
 *
 * @param omega_c          Crossover frequency (rad/s)
 * @param placement_factor  5-20 (how far below crossover to place zero)
 * @return                 Time constant T
 */
double lag_design_T_from_crossover(double omega_c, double placement_factor);

/**
 * lag_design_mag_at_omega - Magnitude of lag compensator at frequency omega.
 *
 * |C(jw)| = K * sqrt(1 + (wT)^2) / sqrt(1 + (beta*wT)^2)
 *
 * @param lag    Lag compensator
 * @param omega  Frequency (rad/s)
 * @return       Magnitude (linear)
 */
double lag_design_mag_at_omega(const LagCompensator *lag, double omega);

/**
 * lag_design_phase_at_omega - Phase contribution at frequency omega.
 *
 * arg(C(jw)) = atan(wT) - atan(beta*wT)  (negative for w>0)
 *
 * @param lag    Lag compensator
 * @param omega  Frequency (rad/s)
 * @return       Phase (rad, negative)
 */
double lag_design_phase_at_omega(const LagCompensator *lag, double omega);

/**
 * lag_design_phase_at_crossover - Phase lag contributed at crossover.
 *
 * Provides the phase lag that the lag network adds at the crossover frequency.
 * This is the "penalty" for increasing DC gain.
 *
 * @param beta     Lag ratio
 * @param omega_c  Crossover frequency (rad/s)
 * @param T        Time constant
 * @return         Phase lag at crossover (rad, negative)
 */
double lag_design_phase_at_crossover(double beta, double omega_c, double T);

/**
 * lag_design_gain_for_crossover - Compute K to maintain crossover.
 *
 * @param plant              Plant transfer function
 * @param omega_crossover    Crossover frequency (rad/s)
 * @param beta               Lag beta parameter
 * @param T_lag              Lag time constant
 * @return                   Required gain K
 */
double lag_design_gain_for_crossover(const TransferFunction *plant,
                                      double omega_crossover,
                                      double beta, double T_lag);

/**
 * lag_design_full - Complete lag compensator design.
 *
 * Given plant, required DC boost, and crossover frequency, compute
 * the full lag compensator that increases DC gain beta-fold while
 * attempting to minimize phase lag at crossover.
 *
 * Algorithm (L5):
 *   1. beta = boost_desired
 *   2. Choose placement factor: start with 10, increase if phase lag too large
 *   3. T = factor / omega_c
 *   4. Check phase lag at crossover: delta_phi = atan(wc*T) - atan(beta*wc*T)
 *   5. If |delta_phi| > max_phase_lag_allowed, increase factor
 *   6. K = 1/(|G(j*wc)| * |C_norm(j*wc)|) to maintain crossover
 *
 * @param plant                   Plant transfer function
 * @param boost_desired           Required DC gain increase (linear, >1)
 * @param omega_c                 Crossover frequency (rad/s)
 * @param max_phase_lag_allowed   Max allowable phase lag (rad), e.g., 0.1 (5.7 deg)
 * @return                        Lag compensator (caller must free)
 */
LagCompensator *lag_design_full(const TransferFunction *plant,
                                 double boost_desired, double omega_c,
                                 double max_phase_lag_allowed);

/**
 * lag_design_for_plant - Quick lag design given plant and required DC boost.
 *
 * @param plant           Plant transfer function
 * @param omega_c         Crossover frequency (rad/s)
 * @param boost_desired   Required DC gain increase
 * @return                Lag compensator
 */
LagCompensator *lag_design_for_plant(const TransferFunction *plant,
                                      double omega_c, double boost_desired);

/* ─── Lag Compensator Construction ───────────────────── */
LagCompensator *lag_create(double beta, double T, double K);
void lag_free(LagCompensator *lag);
LagCompensator *lag_copy(const LagCompensator *lag);
TransferFunction *lag_to_tf(const LagCompensator *lag);
void lag_print(const LagCompensator *lag);

/**
 * lag_validate - Check if lag parameters are practically feasible.
 *
 * @return 0 if valid, -1 if beta <= 1, -2 if T invalid
 */
int lag_validate(const LagCompensator *lag);

/**
 * lag_estimate_transient - Estimate settling time penalty of lag network.
 *
 * The lag pole introduces a slow mode with time constant beta*T.
 * This function estimates the additional settling time.
 *
 * @param lag  Lag compensator
 * @return     Slow mode settling time (4 * beta * T)
 */
double lag_estimate_transient(const LagCompensator *lag);

/**
 * lag_phase_penalty - Compute phase lag penalty at omega_c.
 *
 * @param lag     Lag compensator
 * @param omega_c Crossover frequency
 * @return        Phase lag at omega_c (rad, negative)
 */
double lag_phase_penalty(const LagCompensator *lag, double omega_c);

#ifdef __cplusplus
}
#endif
#endif /* LAG_COMPENSATOR_H */
