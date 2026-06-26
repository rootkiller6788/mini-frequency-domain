/**
 * @file nyquist_analysis.h
 * @brief Nyquist Frequency-Domain Analysis - Advanced Frequency Response
 *        Analysis, Sensitivity/Complementary Sensitivity, and System Metrics
 *
 * This header covers frequency-domain analysis functions that operate on
 * Nyquist plot data: bandwidth estimation, sensitivity and complementary
 * sensitivity peaks, resonance metrics, Bode-to-Nyquist conversion,
 * and comprehensive frequency-domain performance assessment.
 *
 * Reference:
 *   Astrom, K.J. & Murray, R.M. (2021). "Feedback Systems", 2nd ed., Ch. 10-12.
 *   Skogestad, S. & Postlethwaite, I. (2005). "Multivariable Feedback Control."
 *   Franklin, G.F., Powell, J.D. & Emami-Naeini, A. (2019). Ch. 6.
 *   Doyle, J.C., Francis, B.A. & Tannenbaum, A.R. (1992). "Feedback Control
 *     Theory."
 */

#ifndef NYQUIST_ANALYSIS_H
#define NYQUIST_ANALYSIS_H

#include "nyquist_core.h"
#include "nyquist_stability.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L5 - Frequency Sweep and Interpolation
 * ========================================================================= */

/**
 * Generate a logarithmic frequency sweep vector.
 *
 * w[i] = w_min * 10^{i * log10(w_max/w_min) / (num_pts - 1)}
 *
 * @param w_out    Output frequency array
 * @param w_min    Minimum frequency [rad/s]
 * @param w_max    Maximum frequency [rad/s]
 * @param num_pts  Number of points
 * @return Number of frequencies generated
 */
int nyq_logspace_freqs(double *w_out, double w_min, double w_max, int num_pts);

/**
 * Generate a linearly-spaced frequency vector.
 */
int nyq_linspace_freqs(double *w_out, double w_min, double w_max, int num_pts);

/**
 * Interpolate the value of L(jw) at a specific frequency from
 * Nyquist plot data using linear interpolation in the log-frequency domain.
 */
nyq_complex_t nyq_interpolate_L_at_freq(const nyq_plot_t *plot, double omega);

/**
 * Interpolate the magnitude and phase at a specific frequency.
 */
void nyq_interpolate_freq_response(const nyq_plot_t *plot, double omega,
                                    double *mag_dB, double *phase_deg);

/* =========================================================================
 * L5 - Sensitivity and Complementary Sensitivity
 * ========================================================================= */

/**
 * Compute the sensitivity function S(jw) = 1/(1+L(jw)) at each point
 * of the Nyquist plot. The sensitivity function quantifies disturbance
 * rejection: |S(jw)| << 1 indicates good disturbance rejection.
 *
 * @param plot        Computed Nyquist plot
 * @param S_mag_dB    Output: |S(jw)| in dB at each frequency point
 * @param max_pts     Maximum points to compute
 * @return Number of points computed
 */
int nyq_sensitivity_magnitude(const nyq_plot_t *plot,
                               double *S_mag_dB, int max_pts);

/**
 * Compute the complementary sensitivity T(jw) = L(jw)/(1+L(jw)).
 * T(jw) quantifies noise transmission and reference tracking.
 * The fundamental constraint: S(jw) + T(jw) = 1.
 *
 * @param plot        Computed Nyquist plot
 * @param T_mag_dB    Output: |T(jw)| in dB
 * @param max_pts     Maximum points
 * @return Number of points computed
 */
int nyq_comp_sensitivity_magnitude(const nyq_plot_t *plot,
                                    double *T_mag_dB, int max_pts);

/**
 * Find the peak sensitivity Ms = max_w |S(jw)|.
 *
 * Ms is a key robustness metric:
 *   Ms < 1.3 : Excellent robustness
 *   Ms < 2.0 : Good robustness (typical requirement)
 *   Ms > 2.0 : Marginal robustness
 *   Ms > 4.0 : Poor robustness
 *
 * @param plot  Computed Nyquist plot
 * @param Ms    Output: peak sensitivity (linear scale)
 * @param w_Ms  Output: frequency at which Ms occurs [rad/s]
 * @return 0 on success
 */
int nyq_sensitivity_peak(const nyq_plot_t *plot, double *Ms, double *w_Ms);

/**
 * Find the peak complementary sensitivity Mt = max_w |T(jw)|.
 *
 * Large Mt (> 1.5) indicates resonant amplification at some frequency,
 * which can cause ringing in step responses and amplify sensor noise.
 *
 * @param plot  Computed Nyquist plot
 * @param Mt    Output: peak complementary sensitivity
 * @param w_Mt  Output: frequency of peak
 * @return 0 on success
 */
int nyq_comp_sensitivity_peak(const nyq_plot_t *plot, double *Mt, double *w_Mt);

/* =========================================================================
 * L3 - Closed-Loop Frequency-Domain Metrics
 * ========================================================================= */

/**
 * Estimate the closed-loop bandwidth from the Nyquist plot.
 *
 * The closed-loop bandwidth w_b is defined as the frequency where
 * |T(jw)| drops to -3 dB (1/sqrt(2)) of its DC value.
 *
 * For systems with |T(0)| = 1 (good tracking), w_b is approximately
 * the gain crossover frequency (where |L(jw)| = 1).
 *
 * @param plot  Computed Nyquist plot
 * @param w_b   Output: closed-loop bandwidth [rad/s]
 * @return 0 on success, -1 if cannot determine
 */
int nyq_closed_loop_bandwidth(const nyq_plot_t *plot, double *w_b);

/**
 * Estimate the open-loop crossover frequency (0 dB frequency) from
 * the Nyquist plot. This is the gain crossover frequency w_gc where
 * |L(jw_gc)| = 1 (0 dB).
 *
 * w_gc is a critical design parameter; it approximately equals the
 * closed-loop bandwidth for well-designed systems.
 */
int nyq_crossover_frequency(const nyq_plot_t *plot, double *w_gc);

/**
 * Find the resonant peak Mr and resonant frequency w_r.
 *
 * Mr = max_w |T(jw)| when |T| has a peak > 1.
 * For second-order dominant systems: Mr = 1/(2*zeta*sqrt(1-zeta^2))
 *
 * @param plot  Computed Nyquist plot
 * @param Mr    Output: resonant peak (linear), 1.0 if no resonance
 * @param w_r   Output: resonant frequency [rad/s]
 * @return 0 on success
 */
int nyq_resonance(const nyq_plot_t *plot, double *Mr, double *w_r);

/**
 * Estimate the damping ratio zeta from Nyquist plot data.
 * Uses the relationship between phase margin and damping ratio:
 *   PM ≈ 100 * zeta (degrees) for zeta < 0.7
 *
 * More accurate: zeta ≈ PM_deg / 100 for PM < 70 deg.
 */
double nyq_estimate_damping(const nyq_plot_t *plot);

/**
 * Estimate settling time from Nyquist data.
 * Uses the approximate relationship: ts ≈ 4 / (zeta * w_b)
 *   where zeta is estimated from PM and w_b is the closed-loop bandwidth.
 *
 * @param plot  Computed Nyquist plot
 * @return Estimated settling time [seconds], -1 on error
 */
double nyq_estimate_settling_time(const nyq_plot_t *plot);

/* =========================================================================
 * L5 - Bode-Nyquist Conversion
 * ========================================================================= */

/**
 * Compute Bode magnitude data from a Nyquist plot.
 * For each frequency point, extracts |L(jw)| in dB.
 *
 * @param plot      Nyquist plot (must have jw-axis portion)
 * @param freqs     Output: frequency array [rad/s]
 * @param mag_dB    Output: magnitude in dB
 * @param max_pts   Maximum points
 * @return Number of Bode magnitude points
 */
int nyq_to_bode_magnitude(const nyq_plot_t *plot,
                           double *freqs, double *mag_dB, int max_pts);

/**
 * Compute Bode phase data from a Nyquist plot.
 */
int nyq_to_bode_phase(const nyq_plot_t *plot,
                       double *freqs, double *phase_deg, int max_pts);

/**
 * Construct a Nyquist plot from Bode magnitude and phase data.
 * This is the inverse operation: given magnitude and phase at each
 * frequency, compute L(jw) = |L| * exp(j * arg(L)).
 *
 * @param plot       Output: Nyquist plot (initialized)
 * @param freqs      Input: frequency array
 * @param mag_dB     Input: magnitude in dB
 * @param phase_deg  Input: phase in degrees
 * @param num_pts    Number of frequency points
 * @return Number of Nyquist points constructed
 */
int nyq_from_bode(nyq_plot_t *plot,
                   const double *freqs, const double *mag_dB,
                   const double *phase_deg, int num_pts);

/* =========================================================================
 * L3 - Nyquist Plot Properties
 * ========================================================================= */

/**
 * Compute the real-axis intercepts: points where the Nyquist plot
 * crosses the real axis (Im = 0).
 *
 * These intercepts are critical for:
 * - Determining gain margin
 * - Checking conditional stability
 * - Evaluating the encirclement count
 *
 * @param plot         Computed Nyquist plot
 * @param real_vals    Output: real values of L at crossing points
 * @param omegas       Output: corresponding frequencies
 * @param max_n        Maximum crossings to detect
 * @return Number of real-axis intercepts found
 */
int nyq_real_axis_intercepts(const nyq_plot_t *plot,
                              double *real_vals, double *omegas, int max_n);

/**
 * Compute the imaginary-axis intercepts: points where the Nyquist
 * plot crosses the imaginary axis (Re = 0).
 */
int nyq_imag_axis_intercepts(const nyq_plot_t *plot,
                              double *imag_vals, double *omegas, int max_n);

/**
 * Find the asymptotic behavior (high-frequency) of the Nyquist plot.
 * For L(s) with relative degree r = n_poles - n_zeros:
 *   As w -> infinity, |L(jw)| ~ K / w^r, arg(L) ~ -r * 90 deg
 *
 * @param sys              Open-loop system
 * @param relative_degree  Output: relative degree of L(s)
 * @param hf_phase_mult    Output: phase multiple for asymptotic behavior
 * @return 0 on success
 */
int nyq_high_frequency_behavior(const nyq_system_t *sys,
                                 int *relative_degree, double *hf_phase_mult);

/**
 * Determine the low-frequency behavior (type number) from the Nyquist
 * plot. The approach angle to the origin as w -> 0 indicates the
 * system type:
 *   Type 0: starts on positive real axis at K
 *   Type 1: approaches from -90 deg, |L| -> infinity
 *   Type 2: approaches from -180 deg, |L| -> infinity
 *
 * @param sys        Open-loop system
 * @param type_num   Output: system type number (0, 1, 2, ...)
 * @param K_v        Output: velocity error constant (for type >= 1)
 * @return 0 on success
 */
int nyq_low_frequency_behavior(const nyq_system_t *sys,
                                int *type_num, double *K_v);

/* =========================================================================
 * L5 - Phase Unwrapping
 * ========================================================================= */

/**
 * Unwrap the phase of the Nyquist plot.
 * Removes 360-degree jumps to produce a continuous phase curve.
 * Essential for systems with high relative degree or time delays.
 *
 * @param phase_deg   Input/output: phase array in degrees
 * @param num_pts     Number of points
 * @param jump_threshold  Threshold for detecting wraps (default 180 deg)
 * @return 0 on success
 */
int nyq_unwrap_phase(double *phase_deg, int num_pts, double jump_threshold);

/* =========================================================================
 * L7 - Comprehensive Frequency-Domain Report
 * ========================================================================= */

/**
 * Generate a comprehensive frequency-domain analysis report.
 * Prints all stability margins, crossover frequencies, sensitivity
 * metrics, and performance estimates to the given file stream.
 *
 * @param sys   Open-loop system
 * @param plot  Computed Nyquist plot
 * @param fp    Output file stream (stdout for console)
 */
void nyq_analysis_report(const nyq_system_t *sys, const nyq_plot_t *plot,
                          FILE *fp);

#ifdef __cplusplus
}
#endif

#endif /* NYQUIST_ANALYSIS_H */
