/**
 * bode_systems.h — Canonical System Bode Analysis and Design Rules
 *
 * Provides pre-built transfer functions for canonical systems and
 * implements frequency-domain design rules derived from Bode plots.
 *
 * Knowledge Coverage:
 *   L1: SystemTemplate, DesignRule, LoopShapeSpec
 *   L2: Bode-based loop shaping principles
 *   L3: Transfer function templates for standard physical systems
 *   L4: Design rules: -20 dB/dec at crossover, high gain at low freq
 *   L5: System creation, design parameter computation
 *   L6: Canonical systems with pre-computed Bode characteristics
 *
 * Nine-School Coverage:
 *   MIT 6.302 — Loop shaping with Bode plots
 *   Stanford ENGR105 — Design rules and trade-offs
 *   Berkeley ME132 — Physical system frequency responses
 *   Caltech CDS 110 — Standard system templates
 *   ETH 151-0563 — Loop shaping design
 *   Cambridge 4F2 — Robust design using Bode
 *   清华 自动控制原理 — 典型系统伯德图分析
 *
 * References:
 *   Bode, H.W. (1945)
 *   Ogata, K. (2010), Ch.7-8
 *   Doyle, J.C., Francis, B.A., Tannenbaum, A.R. (1992), "Feedback Control Theory"
 */

#ifndef BODE_SYSTEMS_H
#define BODE_SYSTEMS_H

#include "bode_core.h"
#include "bode_asymptotic.h"
#include "bode_analysis.h"
#include "bode_stability.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: System Template Data Structures
 * ========================================================================== */

/**
 * SystemTypeEnum — Canonical system categories for Bode analysis.
 *
 * L6: Each canonical system type has characteristic Bode features
 * that guide control design.
 */
typedef enum {
    SYSTEM_FIRST_ORDER      = 0,   /**< First-order low-pass: K/(τs+1) */
    SYSTEM_SECOND_ORDER     = 1,   /**< Second-order: K/(s²/ωn² + 2ζs/ωn + 1) */
    SYSTEM_INTEGRATOR_DELAY = 2,   /**< Integrator + lag: K/(s(τs+1)) */
    SYSTEM_DC_MOTOR         = 3,   /**< DC motor: K/(s(Ls+R)(Js+B)) */
    SYSTEM_DOUBLE_INT       = 4,   /**< Double integrator: K/s² */
    SYSTEM_LEAD_LAG         = 5,   /**< Lead-lag: K(τ₁s+1)/(τ₂s+1) */
    SYSTEM_THIRD_ORDER      = 6,   /**< Third-order: K/((τ₁s+1)(τ₂s+1)(τ₃s+1)) */
    SYSTEM_FOPDT            = 7,   /**< First-order plus dead time: K e^{-θs}/(τs+1) */
    SYSTEM_SOPDT            = 8,   /**< Second-order plus dead time */
    SYSTEM_MASS_SPRING      = 9,   /**< Mass-spring-damper: 1/(ms²+cs+k) */
    SYSTEM_RLC_CIRCUIT      = 10,  /**< RLC circuit frequency responses */
    SYSTEM_PID_PLANT        = 11,  /**< Plant for PID tuning */
    SYSTEM_SERVO_TYPE1      = 12,  /**< Type-1 servo: K/(s(τs+1)) */
    SYSTEM_SERVO_TYPE2      = 13,  /**< Type-2 servo: K(s+a)/(s²(s+b)) */
} SystemTypeEnum;

/**
 * SystemTemplate — Parameterized canonical system specification.
 *
 * L6: Each system template captures a standard physical/control
 * configuration with its characteristic parameters.
 */
typedef struct {
    SystemTypeEnum type;     /**< System type identifier */
    double K;                /**< Gain */
    double tau1;             /**< Primary time constant (or τ) */
    double tau2;             /**< Secondary time constant */
    double tau3;             /**< Tertiary time constant */
    double wn;               /**< Natural frequency ωn (rad/s) */
    double zeta;             /**< Damping ratio ζ */
    double theta;            /**< Time delay θ (seconds) */
    double L;                /**< Inductance (H) for motor/RLC */
    double R;                /**< Resistance (Ω) */
    double J;                /**< Inertia (kg·m²) */
    double B;                /**< Viscous friction (N·m·s/rad) */
    double m;                /**< Mass (kg) */
    double c;                /**< Damping coefficient (N·s/m) */
    double k_spring;         /**< Spring constant (N/m) */
    double C;                /**< Capacitance (F) */
} SystemTemplate;

/**
 * DesignRule — Bode-based loop-shaping design rule.
 *
 * L4: These are the classical frequency-domain design rules derived
 * from Bode's fundamental contributions and decades of control practice.
 */
typedef struct {
    const char *name;        /**< Rule name */
    const char *description; /**< Rule description */
    const char *formula;     /**< Mathematical formula (as string) */
    int priority;            /**< Priority (1=highest) */
} DesignRule;

/**
 * LoopShapeSpec — Frequency-domain loop-shaping specification.
 *
 * L2: The classical approach to control design specifies constraints
 * on the open-loop Bode plot at key frequency regions.
 *
 * Three regions:
 *   Low frequency: High gain for tracking/disturbance rejection
 *   Crossover region: -20 dB/dec slope for stability
 *   High frequency: Steep roll-off for noise attenuation
 */
typedef struct {
    double low_freq_gain_min_db;    /**< Minimum gain at low freq */
    double crossover_freq_desired;  /**< Desired ω_gc (rad/s) */
    double crossover_slope_target;  /**< Target slope at crossover (typ. -20) */
    double high_freq_atten_db;      /**< Required attenuation at high freq */
    double high_freq_point;         /**< Frequency for attenuation spec */
    double low_freq_point;          /**< Frequency for low-freq gain spec */
    double phase_margin_target;     /**< Target phase margin (deg) */
    double gain_margin_target_db;   /**< Target gain margin (dB) */
} LoopShapeSpec;

/* ==========================================================================
 * L6: Canonical System Creation
 * ========================================================================== */

/**
 * Create a first-order system transfer function: G(s) = K / (τs + 1)
 *
 * Bode characteristics:
 *   - Corner frequency: ωc = 1/τ
 *   - Asymptote: flat → -20 dB/dec at ωc
 *   - Phase: 0° → -90° (centered at ωc)
 *   - Bandwidth: ω_bw = ωc (for DC-referenced, -3 dB)
 *
 * L6: First-order system — the simplest dynamic element.
 */
TransferFuncCoeff* system_first_order(double K, double tau);

/**
 * Create a second-order system: G(s) = K / (s²/ωn² + 2ζs/ωn + 1)
 *
 * Bode characteristics:
 *   - Corner frequency: ωn
 *   - Asymptote: flat → -40 dB/dec at ωn
 *   - Phase: 0° → -180°
 *   - Resonance for ζ < 0.707: M_r = 1/(2ζ√(1-ζ²)) at ω_r = ωn√(1-2ζ²)
 *
 * L6: Second-order system — models oscillation and resonance.
 */
TransferFuncCoeff* system_second_order(double K, double wn, double zeta);

/**
 * Create a Type-1 system: G(s) = K / (s(τs + 1))
 *
 * Classic integrator-plus-lag: models many servo mechanisms.
 *
 * Bode characteristics:
 *   - Low-frequency slope: -20 dB/dec (Type 1)
 *   - Corner: ωc = 1/τ
 *   - After corner: -40 dB/dec
 *   - Phase: -90° → -180°
 *   - Infinite DC gain (integrator)
 *
 * L6: Type-1 servo system.
 */
TransferFuncCoeff* system_servo_type1(double K, double tau);

/**
 * Create a DC motor transfer function: G(s) = K / (s(Js+B)(Ls+R))
 *
 * Simplified model: electrical + mechanical dynamics.
 * If L << R (typical), reduces to G(s) ≈ K' / (s(τ_m s + 1))
 *
 * Bode characteristics:
 *   - Low frequency: -20 dB/dec (integrator from inertia)
 *   - Electrical corner: ωe = R/L (usually high)
 *   - Mechanical corner: ωm = B/J (usually lower)
 *   - After both corners: -60 dB/dec
 *
 * L6: DC motor — the most common actuator in control systems.
 */
TransferFuncCoeff* system_dc_motor(double Kt, double Ke, double R, double L,
                                   double J, double B);

/**
 * Create a mass-spring-damper system: G(s) = 1 / (ms² + cs + k)
 *
 * Bode characteristics:
 *   - Natural frequency: ωn = √(k/m)
 *   - Damping ratio: ζ = c / (2√(km))
 *   - DC gain: 1/k
 *   - Resonance near ωn for low ζ
 *   - High-freq roll-off: -40 dB/dec
 *
 * L6: Mass-spring-damper — models vibration isolation, vehicle suspension.
 */
TransferFuncCoeff* system_mass_spring_damper(double m, double c, double k_spring);

/**
 * Create an RLC circuit transfer function (low-pass).
 *
 * RLC low-pass: G(s) = 1 / (LCs² + RCs + 1)
 *
 * Bode characteristics:
 *   - ωn = 1/√(LC)
 *   - ζ = R/(2√(L/C)) = R/(2Z₀)
 *   - Q = 1/(2ζ) = Z₀/R
 *
 * L6: RLC circuit — canonical electrical system.
 */
TransferFuncCoeff* system_rlc_lowpass(double R, double L, double C);

/**
 * Create an RLC band-pass filter.
 *
 * G(s) = RCs / (LCs² + RCs + 1)
 *
 * Bode characteristics: band-pass with center frequency ωn = 1/√(LC).
 */
TransferFuncCoeff* system_rlc_bandpass(double R, double L, double C);

/**
 * Create a lead compensator: G_c(s) = K · (ατs + 1) / (τs + 1)  with α > 1
 *
 * Provides phase lead (positive phase boost) near ωm = 1/(τ√α).
 *
 * L6: Lead compensator — adds phase margin at crossover.
 */
TransferFuncCoeff* system_lead_compensator(double K, double alpha, double tau);

/**
 * Create a lag compensator: G_c(s) = K · (τs + 1) / (βτs + 1)  with β > 1
 *
 * Provides low-frequency gain boost with minimal phase lag at crossover.
 *
 * L6: Lag compensator — improves steady-state accuracy.
 */
TransferFuncCoeff* system_lag_compensator(double K, double beta, double tau);

/**
 * Create a FOPDT model: G(s) = K e^{-θs} / (τs + 1)
 *
 * Uses a first-order Padé approximation for dead time:
 *   e^{-θs} ≈ (1 - θs/2) / (1 + θs/2)
 *
 * L6: First-order plus dead time — ubiquitous in process control.
 */
TransferFuncCoeff* system_fopdt_pade(double K, double tau, double theta);

/* ==========================================================================
 * L4: Bode Design Rules
 * ========================================================================== */

/**
 * Get all standard Bode-based frequency-domain design rules.
 *
 * Returns an array of well-established design rules derived from
 * Bode plot theory and practice.
 *
 * L4: These rules constitute the "grammar" of classical loop shaping.
 */
DesignRule* bode_design_rules(size_t *n_rules_out);

/**
 * Rule 1: Crossover Slope Rule (Bode, 1945)
 *   "The open-loop magnitude slope should be -20 dB/decade through
 *    the gain crossover frequency ω_gc to ensure adequate phase margin."
 *
 * This is the single most important Bode-based design guideline:
 *   slope = -20 dB/dec → PM ≈ 90° (ideal single integrator behavior)
 *   slope = -40 dB/dec → PM ≈ 0° → marginal stability risk
 *   slope = -60 dB/dec → guaranteed instability without compensation
 */
double rule_crossover_slope_target(void);

/**
 * Rule 2: Crossover Frequency Selection
 *   ω_gc should be less than the lowest RHP zero/½ the lowest RHP pole.
 *
 * The achievable bandwidth is limited by non-minimum-phase dynamics.
 */
double rule_max_crossover_frequency(const double *rhp_zeros, size_t n_rhp_z,
                                    const double *rhp_poles, size_t n_rhp_p);

/**
 * Rule 3: High-Frequency Roll-off
 *   Beyond crossover, slope should be steeper than -20 dB/dec for
 *   noise attenuation, but not so steep as to cause instability.
 *
 * Typical: -40 dB/dec or -60 dB/dec in the high-frequency region.
 */
double rule_high_freq_attenuation(double crossover_freq, double noise_freq,
                                  double noise_atten_db);

/**
 * Rule 4: Low-Frequency Gain
 *   The DC/low-frequency gain should be high enough to meet
 *   steady-state error specifications.
 *
 * For Type-0: K_p = DC gain → e_ss = 1/(1+K_p)
 * For Type-1: K_v = ω |L(jω)| at low ω
 */
double rule_low_freq_gain_for_error(double max_error, int system_type);

/**
 * Rule 5: Phase Margin Recommendation
 *   PM between 30° and 60° recommended.
 *   PM = 45° gives good damping (ζ ≈ 0.45).
 *   PM = 60° gives excellent damping (ζ ≈ 0.6).
 *
 * Too high PM → sluggish response.
 * Too low PM → oscillatory response.
 */
double rule_phase_margin_recommendation(double desired_damping);

/**
 * Rule 6: The "Waterbed Effect" — Bode Sensitivity Integral
 *
 *   ∫₀^∞ ln|S(jω)| dω = π · Σ(Re(p_i))
 *
 * For stable minimum-phase L(s): reducing sensitivity in one frequency
 * band inevitably increases it in another.
 *
 * L4: Bode Sensitivity Integral (Bode, 1945) — a fundamental limitation
 *     in feedback design.
 */
double rule_bode_integral_bound(const double *poles, size_t n_poles);

/**
 * Rule 7: Gain Margin as Robustness Indicator
 *   GM ≥ 6 dB for reasonable robustness
 *   GM ≥ 8 dB for high robustness
 *   GM ≤ 3 dB → fragile, sensitive to model errors
 */
double rule_min_gain_margin(void);

/* ==========================================================================
 * L5: System Analysis from Templates
 * ========================================================================== */

/**
 * Build a transfer function from a SystemTemplate specification.
 *
 * L6: Factory function for all supported canonical systems.
 */
TransferFuncCoeff* system_from_template(const SystemTemplate *tmpl);

/**
 * Compute the characteristic corner frequencies for a system.
 *
 * For a first-order system, corner = 1/τ.
 * For a second-order system, corner = ωn.
 * For a DC motor, corners = {B/J, R/L}.
 *
 * Returns a heap-allocated array; caller must free.
 */
double* system_corner_frequencies(const SystemTemplate *tmpl, size_t *n_corners);

/**
 * Create a BodePlot from a SystemTemplate.
 *
 * Automatically builds the transfer function, determines the frequency
 * range, and computes the Bode traces.
 *
 * L6: One-step Bode plot creation for canonical systems.
 */
BodePlot* bode_plot_from_template(const SystemTemplate *tmpl,
                                  size_t points_per_decade);

/**
 * Create a default LoopShapeSpec with reasonable targets.
 *
 * L5: Default loop shaping specification for general-purpose design.
 */
LoopShapeSpec loop_shape_spec_default(double crossover_desired);

/**
 * Evaluate whether a Bode plot satisfies a LoopShapeSpec.
 *
 * Checks: slope at crossover, phase margin, gain margin,
 * low-freq gain, high-freq attenuation.
 *
 * Returns the number of violated constraints.
 */
int loop_shape_check_spec(const BodePlot *plot, const LoopShapeSpec *spec,
                          int *checks_passed);

#ifdef __cplusplus
}
#endif

#endif /* BODE_SYSTEMS_H */
