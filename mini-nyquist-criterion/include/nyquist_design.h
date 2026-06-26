/**
 * @file nyquist_design.h
 * @brief Nyquist-Based Controller Design - Lead/Lag Compensation, PID Tuning,
 *        Loop Shaping, and Robust Stability via Nyquist Methods
 *
 * The Nyquist plot provides rich information for controller design:
 * - The shape of L(jw) near the critical point determines stability margins
 * - Lead compensation adds phase at a target frequency
 * - Lag compensation increases low-frequency gain
 * - PID can be shaped in the frequency domain
 * - Robust stability can be assessed via the Nyquist plot of uncertain systems
 *
 * Reference:
 *   Ogata, K. (2010). "Modern Control Engineering", 5th ed., Ch. 8-9.
 *   Astrom, K.J. & Hagglund, T. (2006). "Advanced PID Control."
 *   Skogestad, S. & Postlethwaite, I. (2005). "Multivariable Feedback
 *     Control", 2nd ed., Ch. 2, 7-8.
 *   Ziegler, J.G. & Nichols, N.B. (1942). "Optimum Settings for Automatic
 *     Controllers." Trans. ASME.
 */

#ifndef NYQUIST_DESIGN_H
#define NYQUIST_DESIGN_H

#include "nyquist_core.h"
#include "nyquist_stability.h"
#include "nyquist_analysis.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L7 - Lead Compensator Design via Nyquist
 * ========================================================================= */

/**
 * Design a lead compensator using Nyquist plot specifications.
 *
 * Lead compensator: C(s) = Kc * (s + zc) / (s + pc), with zc < pc.
 * The compensator adds phase lead phi_max at frequency w_m:
 *   sin(phi_max) = (alpha - 1) / (alpha + 1) where alpha = pc/zc
 *   w_m = sqrt(zc * pc)
 *
 * Design approach:
 *   1. Determine required phase lead = desired_PM - current_PM + safety_margin
 *   2. Place w_m at the desired gain crossover frequency
 *   3. Compute zc = w_m / sqrt(alpha), pc = w_m * sqrt(alpha)
 *   4. Adjust Kc to place |Kc*C(jw_m)*P(jw_m)| = 1
 *
 * @param plant          Plant transfer function
 * @param desired_PM_deg Desired phase margin [degrees]
 * @param desired_w_gc   Desired gain crossover frequency [rad/s]
 * @param safety_margin  Extra phase to add [degrees] (typically 5-10 deg)
 * @param Kc             Output: compensator gain
 * @param zc             Output: compensator zero location
 * @param pc             Output: compensator pole location
 * @return 0 on success
 */
int nyq_design_lead(const nyq_system_t *plant,
                     double desired_PM_deg, double desired_w_gc,
                     double safety_margin,
                     double *Kc, double *zc, double *pc);

/**
 * Verify a lead compensator design by computing the compensated loop
 * and checking the achieved phase margin and gain crossover frequency.
 *
 * @param plant           Plant system
 * @param Kc, zc, pc      Lead compensator parameters
 * @param achieved_PM     Output: achieved phase margin
 * @param achieved_w_gc   Output: achieved gain crossover frequency
 * @return 0 on success
 */
int nyq_verify_lead(const nyq_system_t *plant,
                     double Kc, double zc, double pc,
                     double *achieved_PM, double *achieved_w_gc);

/* =========================================================================
 * L7 - Lag Compensator Design via Nyquist
 * ========================================================================= */

/**
 * Design a lag compensator using Nyquist plot specifications.
 *
 * Lag compensator: C(s) = Kc * (s + zc) / (s + pc), with pc < zc.
 * It provides gain increase at low frequencies without significantly
 * affecting the phase margin.
 *
 * Design approach:
 *   1. Choose zc at approximately 1/10 of the desired gain crossover freq
 *   2. Choose pc from the required low-frequency gain increase
 *   3. Adjust Kc to meet the steady-state error specification
 *
 * @param plant            Plant system
 * @param desired_PM_deg   Desired phase margin [degrees]
 * @param desired_w_gc     Desired gain crossover frequency [rad/s]
 * @param lf_gain_boost_dB Low-frequency gain boost required [dB]
 * @param Kc               Output: compensator gain
 * @param zc               Output: compensator zero
 * @param pc               Output: compensator pole
 * @return 0 on success
 */
int nyq_design_lag(const nyq_system_t *plant,
                    double desired_PM_deg, double desired_w_gc,
                    double lf_gain_boost_dB,
                    double *Kc, double *zc, double *pc);

/* =========================================================================
 * L7 - PID Contour Design via Nyquist
 * ========================================================================= */

/**
 * Design a PID controller using frequency-domain specifications
 * interpreted on the Nyquist plot.
 *
 * PID: C(s) = Kp + Ki/s + Kd*s = Kp * (1 + 1/(Ti*s) + Td*s)
 * For frequency-domain design, we work with the series form:
 *   C(s) = Kc * (1 + 1/(Ti*s)) * (1 + Td*s)
 *
 * Design approach (Ziegler-Nichols frequency response method):
 *   1. Find ultimate gain Ku and ultimate period Pu from Nyquist
 *   2. Ku = 1/|L(jw_pc)| where w_pc is phase crossover
 *   3. Pu = 2*pi / w_pc
 *   4. Apply ZN tuning rules for P, PI, or PID
 *
 * @param plant    Plant system
 * @param pid_type "P", "PI", or "PID"
 * @param Kp       Output: proportional gain
 * @param Ki       Output: integral gain
 * @param Kd       Output: derivative gain
 * @return 0 on success
 */
int nyq_design_pid_zn(const nyq_system_t *plant, const char *pid_type,
                       double *Kp, double *Ki, double *Kd);

/**
 * Design a PID controller targeting specific gain and phase margins.
 *
 * This method uses optimization to shape the Nyquist plot so that
 * it passes through the specified margin points.
 *
 * @param plant          Plant system
 * @param target_PM_deg  Target phase margin [degrees]
 * @param target_w_gc    Target gain crossover frequency [rad/s]
 * @param Kp, Ki, Kd     Output: PID gains
 * @return 0 on success
 */
int nyq_design_pid_margin(const nyq_system_t *plant,
                           double target_PM_deg, double target_w_gc,
                           double *Kp, double *Ki, double *Kd);

/**
 * Compute the ultimate gain Ku (gain that causes marginal stability)
 * and the ultimate period Pu using Nyquist analysis.
 *
 * Ku is the gain that makes |Ku*L(jw_pc)| = 1 at the phase crossover.
 * Pu = 2*pi / w_pc.
 *
 * These are the Ziegler-Nichols tuning parameters.
 *
 * @param plant  Plant system
 * @param Ku     Output: ultimate gain (proportional)
 * @param Pu     Output: ultimate period [seconds]
 * @return 0 on success
 */
int nyq_ultimate_gain_period(const nyq_system_t *plant,
                              double *Ku, double *Pu);

/* =========================================================================
 * L7 - Loop Shaping on Nyquist
 * ========================================================================= */

/**
 * Perform series compensation loop shaping using Nyquist plot constraints.
 *
 * Given a target loop shape L_desired(jw), design a series compensator
 * C(s) such that L(jw) = C(jw)*P(jw) is as close as possible to the
 * desired loop shape in the frequency domain.
 *
 * The key frequency-domain constraints are:
 *   - Low frequency: |L(jw)| >> 1 for disturbance rejection
 *   - Crossover region: appropriate slope and PM
 *   - High frequency: |L(jw)| << 1 for noise attenuation
 *
 * @param plant           Plant system
 * @param target_freqs    Target frequency grid [rad/s]
 * @param target_mag_dB   Target loop magnitude [dB]
 * @param target_phase    Target loop phase [degrees]
 * @param num_targets     Number of target points
 * @param num_stages      Number of compensator stages (1-3)
 * @param Kc, zc, pc      Output: compensator parameters (up to 3 stages)
 * @return 0 on success
 */
int nyq_loop_shape(const nyq_system_t *plant,
                    const double *target_freqs,
                    const double *target_mag_dB,
                    const double *target_phase,
                    int num_targets, int num_stages,
                    double *Kc, double *zc, double *pc);

/* =========================================================================
 * L8 - Robust Stability via Nyquist
 * ========================================================================= */

/**
 * Assess robust stability for a plant with multiplicative uncertainty.
 *
 * Multiplicative uncertainty model: P_real(s) = P_nom(s) * (1 + Delta(s)*W(s))
 * where |Delta(jw)| <= 1 and W(s) is the uncertainty weight.
 *
 * Robust stability condition (from small gain theorem on Nyquist):
 *   |T(jw) * W(jw)| < 1  for all w
 * equivalently, the Nyquist plot of L(s) must not intersect the
 * uncertainty disk at any frequency.
 *
 * @param plant_nom       Nominal plant
 * @param W_mag_dB        Uncertainty weight magnitude [dB] at frequencies
 * @param W_freqs          Frequency grid for weight
 * @param num_W_freqs     Number of frequency points in weight
 * @param rs_margin       Output: robust stability margin (> 1 is safe)
 * @param worst_w         Output: worst-case frequency
 * @return 0 if robustly stable, 1 if uncertain
 */
int nyq_robust_stability(const nyq_system_t *plant_nom,
                          const double *W_mag_dB, const double *W_freqs,
                          int num_W_freqs,
                          double *rs_margin, double *worst_w);

/**
 * Compute the disk margin from a Nyquist plot.
 *
 * The disk margin is the largest circle centered at the critical point
 * that does not intersect the Nyquist plot. It simultaneously accounts
 * for gain and phase uncertainties.
 *
 * A disk margin of D means the system can tolerate simultaneous
 * gain variations of 1/(1+D) to 1/(1-D) and phase variations of
 * +/- arcsin(D) at each frequency.
 *
 * @param plot         Computed Nyquist plot
 * @param disk_margin  Output: disk margin (0 to 1)
 * @param w_worst      Output: worst frequency
 * @return 0 on success
 */
int nyq_disk_margin(const nyq_plot_t *plot,
                     double *disk_margin, double *w_worst);

/* =========================================================================
 * L8 - Nichols Chart Based Design
 * ========================================================================= */

/**
 * Map Nyquist plot data to Nichols chart coordinates (phase vs magnitude).
 * The Nichols chart is useful for closed-loop design as contours of
 * constant |T| and constant arg(T) can be overlaid.
 *
 * @param plot        Nyquist plot
 * @param phase_deg   Output: phase in degrees
 * @param mag_dB      Output: magnitude in dB
 * @param max_pts     Maximum points
 * @return Number of points converted
 */
int nyq_to_nichols(const nyq_plot_t *plot,
                    double *phase_deg, double *mag_dB, int max_pts);

/**
 * Compute the closed-loop magnitude contours from open-loop data.
 * For a given open-loop magnitude and phase (from Nichols chart),
 * compute the closed-loop magnitude |T| = |L/(1+L)|.
 *
 * This is used to find the resonance peak M_p and assess closed-loop
 * performance without computing the closed-loop transfer function.
 *
 * @param L_mag_dB    Open-loop magnitude [dB]
 * @param L_phase_deg Open-loop phase [degrees]
 * @param num_pts     Number of points
 * @param T_mag_dB    Output: |T| in dB
 */
void nyq_closed_loop_magnitude_nichols(const double *L_mag_dB,
                                        const double *L_phase_deg,
                                        int num_pts, double *T_mag_dB);

#ifdef __cplusplus
}
#endif

#endif /* NYQUIST_DESIGN_H */
