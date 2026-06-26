/**
 * @file nyquist_stability.h
 * @brief Nyquist Stability Criterion - Encirclement Counting and Stability
 *        Assessment
 *
 * This header declares the core Nyquist stability assessment functions:
 * encirclement counting, the Nyquist stability criterion, simplified
 * Nyquist for minimum-phase systems, conditional stability detection,
 * and stability margin extraction from Nyquist plots.
 *
 * Reference:
 *   Nyquist, H. (1932). "Regeneration Theory." Bell System Tech. J.
 *   Bode, H.W. (1945). "Network Analysis and Feedback Amplifier Design."
 *   MacFarlane, A.G.J. & Postlethwaite, I. (1977). "The generalized
 *     Nyquist stability criterion." Int. J. Control, 25(1).
 *   Desoer, C.A. & Wang, Y.T. (1980). "On the generalized Nyquist
 *     stability criterion." IEEE TAC, 25(2).
 */

#ifndef NYQUIST_STABILITY_H
#define NYQUIST_STABILITY_H

#include "nyquist_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L4 - Encirclement Counting (Winding Number)
 * ========================================================================= */

/**
 * Count the net number of clockwise encirclements of the critical point
 * -1 + j0 by the Nyquist plot.
 *
 * Uses a ray-casting method from the critical point: for each consecutive
 * pair of points, compute the signed angle contribution. The sum gives
 * the total winding number.
 *
 * Algorithm: Winding number via angle accumulation
 *   sum_{i} Delta_theta_i where Delta_theta_i = atan2(cross, dot)
 *   of vectors from critical point to consecutive Nyquist points.
 *
 * Complexity: O(num_points)
 *
 * @param plot  Computed Nyquist plot
 * @param N     Output: net clockwise encirclements (>0 = CW, <0 = CCW)
 * @return 0 on success, -1 on error
 */
int nyq_count_encirclements(const nyq_plot_t *plot, int *N);

/**
 * Count encirclements using the ray-crossing method.
 * Casts a horizontal ray from the critical point to +infinity and
 * counts signed crossings of Nyquist plot segments.
 *
 * This method is more robust than angle accumulation for plots with
 * rapid phase changes and is the preferred implementation.
 *
 * @param plot     Computed Nyquist plot
 * @param N        Output: net clockwise encirclements
 * @param cw_enc   Output: raw clockwise crossings count
 * @param ccw_enc  Output: raw counter-clockwise crossings count
 * @return 0 on success
 */
int nyq_count_encirclements_raycast(const nyq_plot_t *plot, int *N,
                                     int *cw_enc, int *ccw_enc);

/* =========================================================================
 * L4 - Nyquist Stability Criterion
 * ========================================================================= */

/**
 * Apply the full Nyquist stability criterion.
 *
 * N = Z - P
 *   N = net clockwise encirclements of -1+j0 by L(s)
 *   Z = number of closed-loop RHP poles
 *   P = number of open-loop RHP poles
 *
 * The closed-loop system is stable iff Z = 0, i.e., N = -P
 * (for negative feedback; for positive feedback, the critical point
 * is +1+j0 and N = Z - P still holds with the encirclements of +1).
 *
 * @param sys    Open-loop system L(s) = G(s)H(s)
 * @param plot   Computed Nyquist plot of L(s)
 * @param result Output stability result
 * @return 0 on success, -1 if plot not computed
 */
int nyq_stability_criterion(const nyq_system_t *sys, const nyq_plot_t *plot,
                             nyq_stability_result_t *result);

/**
 * Convenience: is the closed-loop system stable?
 *
 * @param sys   Open-loop system
 * @param plot  Computed Nyquist plot
 * @return true if closed-loop stable
 */
bool nyq_is_stable(const nyq_system_t *sys, const nyq_plot_t *plot);

/**
 * Run the full stability analysis: compute plot, count encirclements,
 * and return the stability result. One-shot convenience function.
 */
int nyq_stability_analyze(const nyq_system_t *sys,
                           nyq_stability_result_t *result,
                           double w_min, double w_max, int num_pts);

/* =========================================================================
 * L4 - Simplified Nyquist Criterion
 * ========================================================================= */

/**
 * Apply the simplified Nyquist criterion for minimum-phase systems
 * (systems with NO open-loop RHP poles or zeros).
 *
 * For minimum-phase systems, closed-loop stability is equivalent to:
 * the Nyquist plot of L(jw) for w: 0 -> +infinity must NOT encircle
 * the critical point -1 + j0.
 *
 * This is equivalent to: at the phase crossover frequency w_pc where
 * arg(L) = -180 deg, we must have |L(jw_pc)| < 1 (0 dB).
 *
 * @param sys   Open-loop system (must be minimum-phase)
 * @param plot  Nyquist plot
 * @param stable Output: true if stable
 * @return 0 on success, -1 if system is non-minimum-phase
 */
int nyq_simplified_criterion(const nyq_system_t *sys, const nyq_plot_t *plot,
                              bool *stable);

/* =========================================================================
 * L4 - Conditional Stability
 * ========================================================================= */

/**
 * Determine if a system is conditionally stable.
 *
 * A conditionally stable system becomes unstable if the loop gain is
 * EITHER increased OR decreased from the nominal value. The Nyquist
 * plot crosses the negative real axis at multiple points, some to the
 * left and some to the right of the critical point.
 *
 * @param plot         Computed Nyquist plot
 * @param is_cond      Output: true if conditionally stable
 * @param K_min        Output: minimum gain for stability (if cond. stable)
 * @param K_max        Output: maximum gain for stability (if cond. stable)
 * @return 0 on success
 */
int nyq_is_conditionally_stable(const nyq_plot_t *plot, bool *is_cond,
                                 double *K_min, double *K_max);

/**
 * Find the stable gain range: [K_min, K_max] for which the closed-loop
 * system is stable. Uses real-axis crossings of the Nyquist plot.
 *
 * For a conditionally stable system returned as K_min > 0, K_max < infinity.
 * For an unconditionally stable system: K_min = 0, K_max = infinity.
 * For an unstable system: K_min = K_max = 0 (no stabilizing gain).
 */
int nyq_stable_gain_range(const nyq_plot_t *plot,
                           double *K_min, double *K_max);

/* =========================================================================
 * L4 - Gain and Phase Margins from Nyquist
 * ========================================================================= */

/**
 * Compute all stability margins from a Nyquist plot.
 *
 * Gain Margin (GM): 1/|L(jw_pc)|, where w_pc is the phase crossover.
 *   In dB: GM_dB = -20*log10(|L(jw_pc)|)
 *   Positive GM means |L| < 1 at phase crossover (stable).
 *
 * Phase Margin (PM): 180 + arg(L(jw_gc)), where w_gc is gain crossover.
 *   Positive PM adds robustness.
 *
 * Modulus Margin (MM): min_w |1 + L(jw)| — the closest approach of the
 *   Nyquist plot to -1+j0. Related to sensitivity peak Ms = 1/MM.
 *
 * @param plot    Computed Nyquist plot
 * @param margins Output margins structure
 * @return 0 on success
 */
int nyq_compute_margins(const nyq_plot_t *plot, nyq_margins_t *margins);

/**
 * Compute only the gain margin from Nyquist plot.
 * Uses real-axis crossings to the left of the critical point.
 *
 * @param plot         Computed Nyquist plot
 * @param gm_dB        Output: gain margin in dB
 * @param gm_linear    Output: gain margin (linear factor)
 * @param w_pc         Output: phase crossover frequency [rad/s]
 * @return 0 on success, -1 if margin is undefined (infinite)
 */
int nyq_gain_margin(const nyq_plot_t *plot,
                     double *gm_dB, double *gm_linear, double *w_pc);

/**
 * Compute only the phase margin from Nyquist plot.
 * PM = 180 deg + arg(L(jw_gc)) where |L(jw_gc)| = 1.
 *
 * @param plot    Computed Nyquist plot
 * @param pm_deg  Output: phase margin in degrees
 * @param pm_rad  Output: phase margin in radians
 * @param w_gc    Output: gain crossover frequency [rad/s]
 * @return 0 on success
 */
int nyq_phase_margin(const nyq_plot_t *plot,
                      double *pm_deg, double *pm_rad, double *w_gc);

/**
 * Compute the modulus margin: min_w |1 + L(jw)|.
 * This is the shortest distance from the Nyquist plot to -1+j0.
 *
 * The sensitivity peak Ms = 1 / MM.
 * A typical requirement is MM >= 0.5 (Ms <= 2) for good robustness.
 *
 * @param plot  Computed Nyquist plot
 * @param mm    Output: modulus margin
 * @param w_mm  Output: frequency at which MM occurs [rad/s]
 * @return 0 on success
 */
int nyq_modulus_margin(const nyq_plot_t *plot, double *mm, double *w_mm);

/**
 * Compute the delay margin: the maximum time delay tau_max such that
 * the system remains stable.
 *
 * tau_max = PM / w_gc  (phase margin in radians / gain crossover freq)
 *
 * This is a first-order approximation valid when the delay does not
 * significantly alter the gain crossover frequency.
 *
 * @param plot        Computed Nyquist plot
 * @param tau_max     Output: maximum tolerable delay [seconds]
 * @return 0 on success
 */
int nyq_delay_margin(const nyq_plot_t *plot, double *tau_max);

/* =========================================================================
 * L5 - Crossover Frequency Detection
 * ========================================================================= */

/**
 * Find the phase crossover frequency(ies): frequencies where
 * Im[L(jw)] = 0 AND Re[L(jw)] < 0 (negative real axis crossing).
 *
 * Uses linear interpolation between adjacent Nyquist plot points to
 * accurately locate zero-crossings of the imaginary part.
 *
 * @param plot      Computed Nyquist plot
 * @param freqs     Output: phase crossover frequencies [rad/s]
 * @param mags      Output: |L| at each crossing
 * @param max_n     Maximum number of crossings to detect
 * @return Number of phase crossover frequencies found
 */
int nyq_find_phase_crossovers(const nyq_plot_t *plot,
                               double *freqs, double *mags, int max_n);

/**
 * Find the gain crossover frequency(ies): frequencies where
 * |L(jw)| = 1 (0 dB).
 *
 * Uses log-domain linear interpolation.
 *
 * @param plot    Computed Nyquist plot
 * @param freqs   Output: gain crossover frequencies [rad/s]
 * @param phases  Output: arg(L) in degrees at each crossing
 * @param max_n   Maximum number of crossings
 * @return Number of gain crossover frequencies found
 */
int nyq_find_gain_crossovers(const nyq_plot_t *plot,
                              double *freqs, double *phases, int max_n);

/**
 * Find all real-axis crossings of the Nyquist plot.
 * These are frequencies w where Im[L(jw)] = 0.
 * Returns both the frequency and the real value of L at the crossing.
 */
int nyq_find_real_crossings(const nyq_plot_t *plot,
                             double *freqs, double *real_vals, int max_n);

/* =========================================================================
 * L4 - Positive Feedback Nyquist
 * ========================================================================= */

/**
 * Apply the Nyquist criterion for positive feedback systems.
 * For positive feedback, the critical point is +1+j0 instead of -1+j0.
 * The criterion becomes: N_{+1} encirclements of +1, N = Z - P.
 */
int nyq_positive_feedback_stability(const nyq_system_t *sys,
                                     const nyq_plot_t *plot,
                                     nyq_stability_result_t *result);

/* =========================================================================
 * L4 - Nyquist for Systems with jw-Axis Poles
 * ========================================================================= */

/**
 * Apply the Nyquist criterion for systems with poles on the jw axis.
 * Such systems require contour indentations around the jw-axis poles.
 * The net angle contribution from each indentation must be accounted for.
 *
 * This function detects jw-axis poles in the system, creates the
 * appropriate Nyquist contour with indentations, computes the plot,
 * and applies the stability criterion.
 *
 * @param sys           Open-loop system
 * @param result        Output stability result
 * @param w_min         Minimum frequency
 * @param w_max         Maximum frequency
 * @param num_pts       Number of points
 * @param indent_radius Radius of indentations
 * @return 0 on success
 */
int nyq_stability_with_jw_poles(const nyq_system_t *sys,
                                 nyq_stability_result_t *result,
                                 double w_min, double w_max, int num_pts,
                                 double indent_radius);

/* =========================================================================
 * L3 - Nyquist and Cauchy Argument Principle
 * ========================================================================= */

/**
 * Verify the Cauchy argument principle on a Nyquist plot.
 *
 * For a meromorphic function F(s) = 1 + L(s), the number of
 * clockwise encirclements of the origin by F(s) equals Z - P,
 * where Z = closed-loop RHP zeros, P = open-loop RHP poles of F.
 *
 * This function evaluates both L(s) and F(s) = 1 + L(s) along
 * the contour and verifies consistency.
 *
 * @param sys      Open-loop system
 * @param plot     Nyquist plot of L(s)
 * @param Z        Output: Z from encirclements of origin by F(s)
 * @param P_f      Output: P for F(s) = open-loop RHP poles
 * @param enc_F    Output: encirclements of origin by F(s)
 * @return 0 on success
 */
int nyq_cauchy_argument_verify(const nyq_system_t *sys, const nyq_plot_t *plot,
                                int *Z, int *P_f, int *enc_F);

#ifdef __cplusplus
}
#endif

#endif /* NYQUIST_STABILITY_H */
