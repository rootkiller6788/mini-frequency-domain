/**
 * compensator_bode.h - Bode Plot Analysis for Compensator Design
 *
 * Provides frequency-response analysis tools specifically for
 * compensator design: margin computation, Bode plot generation,
 * sensitivity analysis, and the Bode integral constraints.
 *
 * Bode's Gain-Phase Relationship (L4):
 *   For a minimum-phase system, the phase at frequency omega is
 *   uniquely determined by the slope of the magnitude curve:
 *     arg(G(jw)) ≈ (pi/2) * d(log|G|)/d(log w)  (approximate)
 *   More precisely (Bode's integral):
 *     arg(G(jw0)) = (1/pi) ∫_{-inf}^{+inf} d(log|G|)/du * ln(coth|u|/2) du
 *   where u = log(w/w0).
 *
 * Bode Sensitivity Integral (L4):
 *   For a stable loop L(s) with relative degree >= 2:
 *     ∫_0^∞ ln|S(jw)| dw = 0   (waterbed effect)
 *   Meaning: improving sensitivity in one frequency range inevitably
 *   worsens it in another.
 *
 * Design Implications (L2):
 *   - The gain-phase relationship constrains achievable loop shapes
 *   - Lead compensators increase phase by increasing slope
 *   - The waterbed effect limits broadband disturbance rejection
 *
 * Reference:
 *   - Bode (1945), Network Analysis and Feedback Amplifier Design
 *   - Doyle, Francis, Tannenbaum (1992), Feedback Control Theory, Ch.3
 *   - Skogestad & Postlethwaite (2005), Ch.2, Ch.5
 *   - Seron, Braslavsky, Goodwin (1997), Fundamental Limitations in Filtering and Control
 *
 * Course Mapping:
 *   - MIT 6.302: Bode plot analysis
 *   - Stanford ENGR105: Frequency response methods
 *   - Cambridge 3F2: Bode diagrams
 *   - ETH 151-0591: Bode-Diagramm Analyse
 *   - Berkeley ME132: Frequency response design
 *   - Caltech CDS 110: Bode methods
 */
#ifndef COMPENSATOR_BODE_H
#define COMPENSATOR_BODE_H

#include "freq_compensator.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Transfer Function Types for Bode Analysis ────────── */
typedef enum {
    TF_CONSTANT     = 0,
    TF_INTEGRATOR   = 1,
    TF_DIFFERENTIATOR = 2,
    TF_FIRST_ORDER_LAG  = 3,
    TF_FIRST_ORDER_LEAD = 4,
    TF_SECOND_ORDER_LAG = 5,
    TF_SECOND_ORDER_LEAD = 6,
    TF_LEAD_COMP    = 7,
    TF_LAG_COMP     = 8,
    TF_PID          = 9,
    TF_GENERAL      = 10
} TFElementType;

typedef struct {
    TFElementType type;
    double gain;
    double omega_break;  /* break frequency (rad/s) */
    double zeta;         /* damping for 2nd order */
    double alpha;        /* for lead/lag */
} BodeElement;

/* ─── Bode Integral Computation ───────────────────────── */

/**
 * bode_magnitude_slope - Estimate magnitude slope at frequency.
 *
 * d(log|G|)/d(log w) at omega, computed via central difference.
 *
 * @param tf      Transfer function
 * @param omega   Frequency of interest (rad/s)
 * @param delta   Small perturbation for numerical derivative
 * @return        Slope (dimensionless, e.g., -1 for -20 dB/dec)
 */
double bode_magnitude_slope(const TransferFunction *tf, double omega,
                             double delta);

/**
 * bode_gain_phase_consistency - Check Bode gain-phase relationship.
 *
 * Compares actual phase vs predicted phase from magnitude slope.
 * For minimum-phase systems, these should match.
 * Non-minimum-phase systems violate this relationship.
 *
 * @param tf     Transfer function
 * @param omega  Frequency (rad/s)
 * @param actual Phase computed from transfer function (rad)
 * @return       Difference (rad), near 0 for minimum-phase
 */
double bode_gain_phase_consistency(const TransferFunction *tf,
                                    double omega, double *actual);

/**
 * bode_sensitivity_integral - Compute Bode sensitivity integral numerically.
 *
 * ∫_0^∞ ln|S(jw)| dw (approximated over finite frequency range)
 *
 * @param loop_tf   Loop transfer function L(s)
 * @param w_start   Start frequency (rad/s)
 * @param w_end     End frequency (rad/s)
 * @param n_pts     Number of integration points
 * @return          Approximate integral value
 */
double bode_sensitivity_integral(const TransferFunction *loop_tf,
                                   double w_start, double w_end, int n_pts);

/**
 * bode_poisson_integral - Poisson integral for non-minimum-phase systems.
 *
 * RHP zeros impose additional phase constraints beyond the gain-phase
 * relationship. This computes the Poisson integral contribution.
 *
 * @param tf        Transfer function
 * @param omega     Frequency of interest (rad/s)
 * @param rhp_zeros Array of RHP zero locations (real)
 * @param n_rhp     Number of RHP zeros
 * @return          Phase penalty from RHP zeros (rad, negative)
 */
double bode_poisson_integral(const TransferFunction *tf, double omega,
                              const double *rhp_zeros, int n_rhp);

/* ─── Loop Analysis ───────────────────────────────────── */

/**
 * compute_loop_margins - Compute gain and phase margins of loop L(s).
 *
 * Phase margin: PM = 180 + arg(L(j*wc)) where |L(j*wc)| = 1
 * Gain margin:  GM = -20*log10(|L(j*w180)|) where arg(L(j*w180)) = -180
 *
 * @param L_fresp  Loop frequency response
 * @param n        Number of frequency points
 * @param pm       Output: phase margin (rad)
 * @param gm       Output: gain margin (dB)
 * @param wc       Output: crossover frequency (rad/s)
 * @param w180     Output: phase crossover frequency (rad/s)
 * @return         0 on success, -1 if margins undefined
 */
int compute_loop_margins(const FrequencyResponse *L_fresp, size_t n,
                          double *pm, double *gm, double *wc, double *w180);

/**
 * compute_loop_margins_from_tf - Compute margins from loop transfer function.
 *
 * @param loop_tf  Loop transfer function L(s)
 * @param pm       Output: phase margin (rad)
 * @param gm       Output: gain margin (dB)
 * @param wc       Output: crossover frequency (rad/s)
 * @return         0 on success
 */
int compute_loop_margins_from_tf(const TransferFunction *loop_tf,
                                   double *pm, double *gm, double *wc);

/**
 * compute_sensitivity_magnitudes - Compute |S(jw)| and |T(jw)|.
 *
 * S = 1/(1+L), T = L/(1+L)
 *
 * @param L_fresp  Loop frequency response
 * @param n        Number of points
 * @param S_mag    Output: |S(jw)| array (length n)
 * @param T_mag    Output: |T(jw)| array (length n)
 */
void compute_sensitivity_magnitudes(const FrequencyResponse *L_fresp,
                                     size_t n, double *S_mag, double *T_mag);

/* ─── Bandwidth Computation ───────────────────────────── */

/**
 * compute_bandwidth - Compute closed-loop bandwidth from loop.
 *
 * Bandwidth is frequency where |T(jw)| = 1/sqrt(2) ≈ -3 dB.
 *
 * @param T_fresp  Complementary sensitivity frequency response
 * @param n        Number of points
 * @return         Bandwidth (rad/s), or -1 if not found
 */
double compute_bandwidth(const FrequencyResponse *T_fresp, size_t n);

/**
 * compute_bandwidth_from_loop - Estimate bandwidth from loop crossover.
 *
 * Approximate: w_B ≈ w_c * (1.2 to 2.0), depending on phase margin.
 * More precise: w_B ≈ w_c * sqrt(1 + 2*zeta*sqrt(1+zeta^2))
 * where zeta ≈ PM/100 (approximate correlation).
 *
 * @param omega_c  Crossover frequency (rad/s)
 * @param PM       Phase margin (rad)
 * @return         Estimated bandwidth (rad/s)
 */
double compute_bandwidth_from_loop(double omega_c, double PM);

/* ─── Delay Margin ────────────────────────────────────── */

/**
 * compute_delay_margin - Compute maximum allowable time delay.
 *
 * delay_margin = PM / omega_c
 * This is the additional time delay that would reduce PM to zero.
 *
 * @param PM       Phase margin (rad)
 * @param omega_c  Crossover frequency (rad/s)
 * @return         Delay margin (seconds)
 */
double compute_delay_margin(double PM, double omega_c);

/* ─── Asymptotic Bode Plot Construction ───────────────── */

/**
 * bode_asymptote_construct - Build asymptotic Bode plot from TF.
 *
 * Constructs the piecewise-linear asymptotic magnitude and phase
 * approximation for rapid design iteration.
 *
 * @param tf            Transfer function
 * @param omegas        Frequency array (will be filled)
 * @param mag_asymp     Asymptotic magnitude (dB, will be filled)
 * @param phase_asymp   Asymptotic phase (deg, will be filled)
 * @param n_freqs       Number of frequency points
 * @param w_min         Minimum frequency (rad/s)
 * @param w_max         Maximum frequency (rad/s)
 */
void bode_asymptote_construct(const TransferFunction *tf,
                               double *omegas, double *mag_asymp,
                               double *phase_asymp, size_t n_freqs,
                               double w_min, double w_max);

/**
 * bode_find_crossover - Find gain crossover frequency from Bode data.
 *
 * @param mag_db   Magnitude array (dB)
 * @param omegas   Frequency array
 * @param n        Number of points
 * @return         Crossover frequency (rad/s), or -1 if not found
 */
double bode_find_crossover(const double *mag_db, const double *omegas, size_t n);

/**
 * bode_find_phase_crossover - Find frequency where phase crosses -180 deg.
 *
 * @param phase_deg  Phase array (degrees)
 * @param omegas     Frequency array
 * @param n          Number of points
 * @return           Phase crossover frequency, or -1 if not found
 */
double bode_find_phase_crossover(const double *phase_deg,
                                   const double *omegas, size_t n);

/* ─── Compensator Cascade Analysis ────────────────────── */

/**
 * bode_cascade_effect - Analyze effect of adding compensator to plant.
 *
 * Computes the combined frequency response and resulting margins.
 *
 * @param plant_tf    Plant transfer function
 * @param comp_tf     Compensator transfer function
 * @param omegas      Frequency array
 * @param n           Number of frequencies
 * @param bd          Output: Bode data for loop L = G*C
 * @return            0 on success
 */
int bode_cascade_effect(const TransferFunction *plant_tf,
                         const TransferFunction *comp_tf,
                         const double *omegas, size_t n,
                         BodeData *bd);

/* ─── Bode Plot Validation ────────────────────────────── */

/**
 * bode_validate_design - Validate compensator design against specs.
 *
 * Checks if achieved margins, bandwidth, and DC gain meet requirements.
 *
 * @param loop_tf  Loop transfer function L(s) = G(s)C(s)
 * @param req      Compensator requirements
 * @param omegas   Frequency array
 * @param n        Number of frequencies
 * @return         Score 0-1 (1 = all specs met)
 */
double bode_validate_design(const TransferFunction *loop_tf,
                             const CompensatorRequirements *req,
                             const double *omegas, size_t n);

/* ─── Optimization-based Compensator Design ──────────────── */

/**
 * compensator_constraint_optimize - Constraint-based compensator design.
 *
 * Automatically selects and optimizes compensator type (lead, lag,
 * lead-lag, or PID) based on the given requirements. Uses grid search
 * and/or Nelder-Mead optimization as appropriate.
 *
 * @param plant   Plant transfer function
 * @param req     Design requirements (constraints and targets)
 * @param result  Output: optimized compensator result (caller must free)
 * @return        0 on success
 */
int compensator_constraint_optimize(const TransferFunction *plant,
                                     const CompensatorRequirements *req,
                                     CompensatorResult *result);

#ifdef __cplusplus
}
#endif
#endif /* COMPENSATOR_BODE_H */
