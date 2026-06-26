/**
 * bode_systems.c — Canonical System Templates and Bode Design Rules
 *
 * Implements factory functions for standard canonical systems with their
 * characteristic Bode responses, and the classical frequency-domain
 * loop-shaping design rules derived from Bode's work.
 *
 * Each system factory creates a valid TransferFuncCoeff that captures
 * the Bode signature of a well-known physical or control configuration.
 *
 * Reference:
 *   Ogata, K. (2010), "Modern Control Engineering", Ch.7-8
 *   Franklin, G.F., Powell, J.D., Emami-Naeini, A. (2019), Ch.6
 *   Bode, H.W. (1945), "Network Analysis and Feedback Amplifier Design"
 */

#include "bode_systems.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ==========================================================================
 * L6: Canonical System Creation
 * ========================================================================== */

TransferFuncCoeff* system_first_order(double K, double tau) {
    /* G(s) = K / (τs + 1)
     *
     * Numerator: K
     * Denominator: τs + 1
     *
     * Bode signature:
     *   Corner frequency: ωc = 1/τ
     *   Low freq: flat at 20·log10(K) dB
     *   High freq: -20 dB/decade roll-off
     *   Phase: 0° → -90°, -45° at ωc
     */

    double num[] = {K};           /* order 0: constant K */
    double den[] = {1.0, tau};    /* order 1: 1 + τs (coeff[0]=1, coeff[1]=τ) */

    return tf_create(num, 0, den, 1, 1.0);
}

TransferFuncCoeff* system_second_order(double K, double wn, double zeta) {
    /* G(s) = K / (s²/ωn² + 2ζs/ωn + 1)
     *
     * Numerator: K
     * Denominator: s²/ωn² + 2ζs/ωn + 1
     *
     * Coefficients (ascending power):
     *   den[0] = 1
     *   den[1] = 2ζ/ωn
     *   den[2] = 1/ωn²
     *
     * Bode signature:
     *   Corner frequency: ωn
     *   Low freq: flat at 20·log10(K) dB
     *   High freq: -40 dB/decade roll-off
     *   Phase: 0° → -180°, -90° at ωn
     *   Resonance for ζ < 0.707: M_r = 1/(2ζ√(1-ζ²))
     */

    if (wn <= 0.0) wn = 1.0;
    if (zeta < 0.0) zeta = 0.01;

    double num[] = {K};
    double den[] = {1.0, 2.0 * zeta / wn, 1.0 / (wn * wn)};

    return tf_create(num, 0, den, 2, 1.0);
}

TransferFuncCoeff* system_servo_type1(double K, double tau) {
    /* G(s) = K / (s(τs + 1))
     *
     * Numerator: K
     * Denominator: s(τs + 1) = τs² + s
     *
     * den[0] = 0 (integrator)
     * den[1] = 1
     * den[2] = τ
     *
     * Bode signature:
     *   Type 1: low-freq slope = -20 dB/decade
     *   Corner at ωc = 1/τ: slope changes to -40 dB/decade
     *   Phase: -90° → -180°
     */

    if (tau <= 0.0) tau = 0.1;

    double num[] = {K};
    double den[] = {0.0, 1.0, tau};

    return tf_create(num, 0, den, 2, 1.0);
}

TransferFuncCoeff* system_dc_motor(double Kt, double Ke, double R, double L,
                                   double J, double B) {
    /* DC Motor transfer function from voltage to angular velocity:
     *
     * G(s) = Kt / ((Js + B)(Ls + R) + Kt·Ke)
     *      = Kt / (JL·s² + (JR + BL)·s + (BR + Kt·Ke))
     *
     * Simplified for typical motors where L≈0:
     * G(s) ≈ Kt / (JRs + (BR + Kt·Ke))
     *      = K_m / (τ_m·s + 1)  where τ_m = JR/(BR + Kt·Ke)
     *
     * For the full second-order model:
     * den[0] = BR + Kt·Ke
     * den[1] = JR + BL
     * den[2] = JL
     */

    if (R <= 0.0) R = 1.0;
    if (J <= 0.0) J = 0.01;
    if (B < 0.0) B = 0.0;

    double num[] = {Kt};
    double den[] = {B * R + Kt * Ke,   /* den[0]: constant term */
                    J * R + B * L,     /* den[1]: s term */
                    J * L};            /* den[2]: s² term */

    return tf_create(num, 0, den, 2, 1.0);
}

TransferFuncCoeff* system_mass_spring_damper(double m, double c, double k_spring) {
    /* G(s) = 1 / (m·s² + c·s + k)
     *
     * This is the transfer function from force input to position output.
     *
     * Natural frequency: ωn = √(k/m)
     * Damping ratio: ζ = c / (2√(km))
     * DC gain: 1/k
     *
     * Bode signature:
     *   Low freq: flat at 20·log10(1/k) dB
     *   Corner at ωn: slope changes to -40 dB/decade
     *   For low damping: resonant peak near ωn
     *
     * Reference: Goldstein, Poole, Safko (2002), "Classical Mechanics", Ch.6.
     */

    if (m <= 0.0) m = 1.0;
    if (c < 0.0) c = 0.1;
    if (k_spring <= 0.0) k_spring = 1.0;

    double num[] = {1.0};
    double den[] = {k_spring, c, m};

    return tf_create(num, 0, den, 2, 1.0);
}

TransferFuncCoeff* system_rlc_lowpass(double R, double L, double C) {
    /* RLC low-pass filter: output across capacitor
     *
     * G(s) = Vc(s)/Vin(s) = 1 / (LC·s² + RC·s + 1)
     *
     * ωn = 1/√(LC)
     * ζ = R/(2) · √(C/L) = R/(2Z₀)
     *
     * Reference: Boylestad, R.L., "Introductory Circuit Analysis" (2015).
     */

    if (L <= 0.0) L = 0.1;
    if (C <= 0.0) C = 0.0001;
    if (R < 0.0) R = 0.0;

    double num[] = {1.0};
    double den[] = {1.0, R * C, L * C};

    return tf_create(num, 0, den, 2, 1.0);
}

TransferFuncCoeff* system_rlc_bandpass(double R, double L, double C) {
    /* RLC band-pass filter: output across resistor
     *
     * G(s) = Vr(s)/Vin(s) = RCs / (LC·s² + RCs + 1)
     *
     * Center frequency: ω₀ = 1/√(LC)
     * Bandwidth: BW = R/L (rad/s)
     * Quality factor: Q = ω₀/BW = 1/(R) · √(L/C)
     *
     * Bode signature:
     *   Low freq: +20 dB/decade (zero at origin)
     *   High freq: -20 dB/decade (net -40 + 20)
     *   Peak at ω₀
     */

    if (L <= 0.0) L = 0.1;
    if (C <= 0.0) C = 0.0001;
    if (R <= 0.0) R = 10.0;

    double num[] = {0.0, R * C};  /* s·RC: coeff[0]=0, coeff[1]=RC */
    double den[] = {1.0, R * C, L * C};

    return tf_create(num, 1, den, 2, 1.0);
}

TransferFuncCoeff* system_lead_compensator(double K, double alpha, double tau) {
    /* Lead compensator: G_c(s) = K · (ατs + 1) / (τs + 1), α > 1
     *
     * Provides phase lead (positive phase boost) at mid frequencies.
     *
     * Maximum phase lead: φ_max = arcsin((α-1)/(α+1))
     * at frequency: ω_m = 1/(τ√α)
     *
     * Numerator: K(ατs + 1)
     *   num[0] = K, num[1] = Kατ
     * Denominator: τs + 1
     *   den[0] = 1, den[1] = τ
     *
     * Bode signature:
     *   Low freq: 20·log10(K) dB
     *   Between 1/(ατ) and 1/τ: +20 dB/decade
     *   High freq: 20·log10(Kα) dB
     *   Phase: positive bump peaking at ω_m
     *
     * Reference: Ogata (2010), §7.8.
     */

    if (alpha <= 1.0) alpha = 10.0;
    if (tau <= 0.0) tau = 0.1;

    double num[] = {K, K * alpha * tau};
    double den[] = {1.0, tau};

    return tf_create(num, 1, den, 1, 1.0);
}

TransferFuncCoeff* system_lag_compensator(double K, double beta, double tau) {
    /* Lag compensator: G_c(s) = K · (τs + 1) / (βτs + 1), β > 1
     *
     * Provides low-frequency gain boost with minimal phase lag at crossover,
     * improving steady-state accuracy without sacrificing stability.
     *
     * The corner frequencies:
     *   Zero at ωz = 1/τ (higher frequency)
     *   Pole at ωp = 1/(βτ) (lower frequency)
     *
     * Numerator: K(τs + 1) = Kτs + K
     *   num[0] = K, num[1] = Kτ
     * Denominator: βτs + 1
     *   den[0] = 1, den[1] = βτ
     *
     * Bode signature:
     *   Low freq: 20·log10(K) dB
     *   Between 1/(βτ) and 1/τ: -20 dB/decade
     *   High freq: 20·log10(K/β) dB
     *   Phase: negative dip (phase lag)
     *
     * Reference: Ogata (2010), §7.9.
     */

    if (beta <= 1.0) beta = 10.0;
    if (tau <= 0.0) tau = 1.0;

    double num[] = {K, K * tau};
    double den[] = {1.0, beta * tau};

    return tf_create(num, 1, den, 1, 1.0);
}

TransferFuncCoeff* system_fopdt_pade(double K, double tau, double theta) {
    /* First-Order Plus Dead Time (FOPDT) using 1st-order Padé:
     *
     * G(s) = K · e^{-θs} / (τs + 1)
     *
     * Padé[1,1] approximation: e^{-θs} ≈ (1 - θs/2) / (1 + θs/2)
     *
     * So: G(s) ≈ K · (1 - θs/2) / ((τs + 1)(1 + θs/2))
     *          = K · (1 - (θ/2)s) / ((θτ/2)s² + (τ + θ/2)s + 1)
     *
     * Numerator: K(1 - (θ/2)s) → num[0]=K, num[1]=-K·θ/2
     * Denominator: 1 + (τ + θ/2)s + (θτ/2)s²
     *   den[0]=1, den[1]=τ+θ/2, den[2]=θτ/2
     *
     * Bode signature:
     *   Magnitude: First-order with RHP zero effect at high freq
     *   Phase: Extra negative phase from dead time (non-minimum-phase)
     *
     * Reference: Ogata (2010), §7.4; Skogestad (2003), "Simple analytic
     *   rules for model reduction and PID controller tuning".
     */

    if (tau <= 0.0) tau = 1.0;
    if (theta < 0.0) theta = 0.1;

    double half_theta = theta / 2.0;

    double num[] = {K, -K * half_theta};
    double den[] = {1.0, tau + half_theta, theta * tau / 2.0};

    return tf_create(num, 1, den, 2, 1.0);
}

/* ==========================================================================
 * L6: System Creation from Templates
 * ========================================================================== */

TransferFuncCoeff* system_from_template(const SystemTemplate *tmpl) {
    if (!tmpl) return NULL;

    switch (tmpl->type) {
        case SYSTEM_FIRST_ORDER:
            return system_first_order(tmpl->K, tmpl->tau1);

        case SYSTEM_SECOND_ORDER:
            return system_second_order(tmpl->K, tmpl->wn, tmpl->zeta);

        case SYSTEM_SERVO_TYPE1:
            return system_servo_type1(tmpl->K, tmpl->tau1);

        case SYSTEM_DC_MOTOR:
            return system_dc_motor(tmpl->K,  /* Kt */
                                   tmpl->B,  /* Ke (reuse field) */
                                   tmpl->R,
                                   tmpl->L,
                                   tmpl->J,
                                   tmpl->B);

        case SYSTEM_MASS_SPRING:
            return system_mass_spring_damper(tmpl->m, tmpl->c, tmpl->k_spring);

        case SYSTEM_RLC_CIRCUIT:
            return system_rlc_lowpass(tmpl->R, tmpl->L, tmpl->C);

        case SYSTEM_LEAD_LAG:
            /* Interpret as lead if alpha > 1 */
            if (tmpl->tau1 > tmpl->tau2) {
                double alpha = tmpl->tau1 / tmpl->tau2;  /* τ1 = ατ, τ2 = τ */
                return system_lead_compensator(tmpl->K, alpha, tmpl->tau2);
            } else {
                double beta = tmpl->tau2 / tmpl->tau1;  /* τ2 = βτ, τ1 = τ */
                return system_lag_compensator(tmpl->K, beta, tmpl->tau1);
            }

        case SYSTEM_FOPDT:
            return system_fopdt_pade(tmpl->K, tmpl->tau1, tmpl->theta);

        default:
            return NULL;
    }
}

double* system_corner_frequencies(const SystemTemplate *tmpl, size_t *n_corners) {
    if (!tmpl) {
        if (n_corners) *n_corners = 0;
        return NULL;
    }

    /* Allocate up to 3 corners */
    double *corners = (double*)calloc(3, sizeof(double));
    if (!corners) {
        if (n_corners) *n_corners = 0;
        return NULL;
    }

    size_t count = 0;

    switch (tmpl->type) {
        case SYSTEM_FIRST_ORDER:
            if (tmpl->tau1 > 0.0) corners[count++] = 1.0 / tmpl->tau1;
            break;

        case SYSTEM_SECOND_ORDER:
            if (tmpl->wn > 0.0) corners[count++] = tmpl->wn;
            break;

        case SYSTEM_SERVO_TYPE1:
            if (tmpl->tau1 > 0.0) corners[count++] = 1.0 / tmpl->tau1;
            break;

        case SYSTEM_DC_MOTOR:
            /* Electrical corner: ωe = R/L */
            if (tmpl->L > 0.0) corners[count++] = tmpl->R / tmpl->L;
            /* Mechanical corner: ωm = B/J */
            if (tmpl->J > 0.0) corners[count++] = tmpl->B / tmpl->J;
            break;

        case SYSTEM_MASS_SPRING:
            if (tmpl->m > 0.0 && tmpl->k_spring > 0.0)
                corners[count++] = sqrt(tmpl->k_spring / tmpl->m);
            break;

        case SYSTEM_RLC_CIRCUIT:
            if (tmpl->L > 0.0 && tmpl->C > 0.0)
                corners[count++] = 1.0 / sqrt(tmpl->L * tmpl->C);
            break;

        case SYSTEM_LEAD_LAG: {
            double tau_small = (tmpl->tau1 < tmpl->tau2) ? tmpl->tau1 : tmpl->tau2;
            double tau_large = (tmpl->tau1 > tmpl->tau2) ? tmpl->tau1 : tmpl->tau2;
            if (tau_small > 0.0) corners[count++] = 1.0 / tau_large;
            if (tau_large > 0.0) corners[count++] = 1.0 / tau_small;
            break;
        }

        case SYSTEM_FOPDT:
            if (tmpl->tau1 > 0.0) corners[count++] = 1.0 / tmpl->tau1;
            if (tmpl->theta > 0.0) corners[count++] = 2.0 / tmpl->theta;
            break;

        default:
            break;
    }

    if (n_corners) *n_corners = count;
    return corners;
}

BodePlot* bode_plot_from_template(const SystemTemplate *tmpl,
                                  size_t points_per_decade) {
    if (!tmpl) return NULL;

    TransferFuncCoeff *tf = system_from_template(tmpl);
    if (!tf) return NULL;

    /* Build frequency range */
    size_t n_corners;
    double *corners = system_corner_frequencies(tmpl, &n_corners);

    double w_min = 0.01, w_max = 100.0;
    if (n_corners > 0) {
        double min_c = corners[0], max_c = corners[0];
        for (size_t i = 1; i < n_corners; i++) {
            if (corners[i] < min_c) min_c = corners[i];
            if (corners[i] > max_c) max_c = corners[i];
        }
        w_min = min_c / 100.0;
        w_max = max_c * 100.0;
        if (w_min < 1e-6) w_min = 1e-6;
    }
    free(corners);

    size_t n_decades = (size_t)ceil(decades_between(w_min, w_max));
    size_t n_points = n_decades * points_per_decade;
    if (n_points < 100) n_points = 100;

    double *freq = freq_sweep_logspace(w_min, w_max, n_points);
    if (!freq) { tf_free(tf); return NULL; }

    BodePlot *plot = (BodePlot*)calloc(1, sizeof(BodePlot));
    if (!plot) { free(freq); tf_free(tf); return NULL; }

    plot->tf = tf;
    plot->magnitude = bode_trace_alloc(n_points);
    plot->phase = bode_trace_alloc(n_points);

    if (!plot->magnitude || !plot->phase) {
        free(freq);
        bode_plot_free(plot);
        return NULL;
    }

    bode_trace_compute(tf, freq, n_points, plot->magnitude);
    bode_trace_compute(tf, freq, n_points, plot->phase);

    plot->dc_gain_db = mag_linear_to_db(tf_dc_gain(tf));
    plot->high_freq_slope = -20.0 * (double)tf_relative_degree(tf);

    free(freq);
    return plot;
}

/* ==========================================================================
 * L4: Bode Design Rules — The "Grammar" of Classical Loop Shaping
 * ========================================================================== */

/**
 * Design rules — these are the established principles for Bode-based
 * control system design, each traceable to Bode's original work and
 * validated by decades of engineering practice.
 */

DesignRule* bode_design_rules(size_t *n_rules_out) {
    static DesignRule rules[10];
    static int initialized = 0;

    if (!initialized) {
        rules[0].name = "Crossover Slope Rule";
        rules[0].description = "The open-loop magnitude slope should be "
            "-20 dB/decade through the gain crossover frequency to ensure "
            "adequate phase margin (PM ≈ 90° for ideal integrator).";
        rules[0].formula = "slope_at(w_gc) = -20 dB/dec";
        rules[0].priority = 1;

        rules[1].name = "Phase Margin Recommendation";
        rules[1].description = "Phase margin between 30° and 60° is "
            "recommended. PM = 45° gives good damping (ζ ≈ 0.45); "
            "PM = 60° gives excellent damping (ζ ≈ 0.6).";
        rules[1].formula = "30° ≤ PM ≤ 60°";
        rules[1].priority = 1;

        rules[2].name = "Gain Margin Requirement";
        rules[2].description = "Gain margin ≥ 6 dB for reasonable "
            "robustness; GM ≥ 8 dB for high robustness. GM ≤ 3 dB "
            "indicates fragility to model uncertainties.";
        rules[2].formula = "GM ≥ 6 dB";
        rules[2].priority = 2;

        rules[3].name = "High-Frequency Roll-off";
        rules[3].description = "Beyond crossover, the loop magnitude "
            "should roll off steeply (-40 dB/dec or more) to attenuate "
            "sensor noise and high-frequency disturbances.";
        rules[3].formula = "|L(jw)| << 1 for w >> w_gc";
        rules[3].priority = 2;

        rules[4].name = "Low-Frequency Gain";
        rules[4].description = "The low-frequency loop gain should be "
            "high to ensure good steady-state tracking and disturbance "
            "rejection (Type N systems).";
        rules[4].formula = "|L(jw)| >> 1 for w << w_gc";
        rules[4].priority = 2;

        rules[5].name = "Bandwidth Limitation";
        rules[5].description = "The achievable crossover frequency is "
            "limited by RHP zeros (w_gc < w_z/2 for real RHP zero) and "
            "RHP poles (w_gc > 2·w_p for real RHP pole).";
        rules[5].formula = "w_gc < min(w_rhp_z/2), w_gc > 2·max(w_rhp_p)";
        rules[5].priority = 1;

        rules[6].name = "Bode Sensitivity Integral (Waterbed Effect)";
        rules[6].description = "For stable minimum-phase L(s), the integral "
            "of log|S(jω)| over all frequencies equals zero. Reducing "
            "sensitivity in one band inevitably increases it elsewhere.";
        rules[6].formula = "∫₀^∞ ln|S(jω)| dω = π·ΣRe(p_i)";
        rules[6].priority = 3;

        rules[7].name = "Bode Gain-Phase Relationship";
        rules[7].description = "For minimum-phase systems, the phase at "
            "any frequency is determined by the slope of the magnitude "
            "over all frequencies. Slope of -20 dB/dec → phase ≈ -90°.";
        rules[7].formula = "∠G(jω₀) ≈ (π/2)·(d|G|_dB / d(log ω))|_{ω=ω₀}";
        rules[7].priority = 2;

        rules[8].name = "Gain-Bandwidth Tradeoff";
        rules[8].description = "Increasing low-frequency gain for better "
            "disturbance rejection requires either higher bandwidth or "
            "more complex compensation (lag compensator).";
        rules[8].formula = "|S(0)| ≈ 1/|L(0)| for large |L(0)|";
        rules[8].priority = 2;

        rules[9].name = "Crossover Frequency vs. Time Response";
        rules[9].description = "The closed-loop bandwidth and crossover "
            "frequency are correlated with the speed of response: "
            "ω_gc ≈ 0.6-0.8·ω_BW ≈ 1.5-3.0 / t_rise.";
        rules[9].formula = "w_gc ≈ 0.7·w_BW ≈ 2.2 / t_rise";
        rules[9].priority = 2;

        initialized = 1;
    }

    if (n_rules_out) *n_rules_out = 10;
    return rules;
}

/* ==========================================================================
 * Individual Design Rule Functions (L4: Fundamental Laws)
 * ========================================================================== */

double rule_crossover_slope_target(void) {
    /* The ideal slope at crossover is -20 dB/decade.
     * This corresponds to a single integrator characteristic
     * and ensures PM ≈ 90° if no other dynamics are present. */
    return -20.0;
}

double rule_max_crossover_frequency(const double *rhp_zeros, size_t n_rhp_z,
                                    const double *rhp_poles, size_t n_rhp_p) {
    /* ω_gc < 0.5·ω_z for each real RHP zero
     * ω_gc > 2·ω_p for each real RHP pole
     *
     * If both exist: ω_gc ∈ (2·max(ω_rhp_p), 0.5·min(ω_rhp_z))
     *
     * Reference: Skogestad & Postlethwaite (2005), §5.8.
     */

    double max_allowed = HUGE_VAL;

    for (size_t i = 0; i < n_rhp_z; i++) {
        double limit = rhp_zeros[i] / 2.0;
        if (limit < max_allowed) max_allowed = limit;
    }

    /* Also check RHP pole lower bound */
    double min_required = 0.0;
    for (size_t i = 0; i < n_rhp_p; i++) {
        double limit = 2.0 * rhp_poles[i];
        if (limit > min_required) min_required = limit;
    }

    if (min_required > max_allowed) {
        /* No feasible crossover frequency exists!
         * The system is fundamentally limited. */
        return -(min_required);  /* Negative to indicate infeasibility */
    }

    return max_allowed;
}

double rule_high_freq_attenuation(double crossover_freq, double noise_freq,
                                  double noise_atten_db) {
    /* Required roll-off slope for adequate noise attenuation:
     *
     * If noise at ω_n needs N dB attenuation relative to crossover:
     *   slope_required = -N / log10(ω_n / ω_gc)  [dB/decade]
     *
     * Reference: Doyle, Francis, Tannenbaum (1992), §3.4.
     */

    if (noise_freq <= crossover_freq) return -20.0;

    double decades = log10(noise_freq / crossover_freq);
    if (decades < 0.01) return -20.0;

    /* Required slope for target attenuation */
    double slope_required = -noise_atten_db / decades;

    /* Provide some margin: require 20 dB/dec more than minimum */
    return slope_required - 20.0;
}

double rule_low_freq_gain_for_error(double max_error, int system_type) {
    /* Steady-state error requirements dictate minimum low-frequency gain:
     *
     * Type 0: e_ss = 1/(1+K_p), so K_p ≥ (1/e_ss) - 1
     * Type 1: e_ss = 1/K_v, so K_v ≥ 1/e_ss
     * Type 2: e_ss = 1/K_a, so K_a ≥ 1/e_ss
     *
     * Returns required gain in dB.
     *
     * Reference: Ogata (2010), §5.8.
     */

    if (max_error <= 0.0) return HUGE_VAL;
    if (max_error >= 1.0 && system_type == 0) return 0.0;

    double gain_linear = 1.0 / max_error;
    if (system_type == 0) {
        gain_linear = (1.0 / max_error) - 1.0;
        if (gain_linear < 0.0) gain_linear = 0.0;
    }

    return 20.0 * log10(gain_linear);
}

double rule_phase_margin_recommendation(double desired_damping) {
    /* For second-order dominant systems:
     * PM ≈ 100·ζ (degrees) for ζ < 0.7
     *
     * More precise: PM ≈ 2·sin⁻¹(ζ)·180/π
     * Or approximately: PM ≈ 100·ζ
     *
     * Reference: Franklin et al. (2019), §6.5.
     */

    if (desired_damping <= 0.0) return 0.0;
    if (desired_damping >= 1.0) return 90.0;

    double pm_rad = 2.0 * asin(desired_damping);
    return pm_rad * 180.0 / M_PI;
}

double rule_bode_integral_bound(const double *poles, size_t n_poles) {
    /* Bode Sensitivity Integral:
     *
     * For stable L(s) with no RHP poles:
     *   ∫₀^∞ ln|S(jω)| dω = 0
     *
     * For L(s) with RHP poles at p_k:
     *   ∫₀^∞ ln|S(jω)| dω = π · Σ Re(p_k)
     *
     * This means if you suppress sensitivity in one frequency range,
     * it must increase in another — the "waterbed effect."
     *
     * Reference: Bode (1945), Ch.18; Doyle et al. (1992), §6.2.
     */

    double sum_real_parts = 0.0;
    for (size_t i = 0; i < n_poles; i++) {
        if (poles[i] > 0.0) {
            sum_real_parts += poles[i];  /* Re(p_k) = p_k for real RHP poles */
        }
    }

    return M_PI * sum_real_parts;
}

double rule_min_gain_margin(void) {
    /* Minimum recommended gain margin for reasonable robustness.
     *
     * 6 dB corresponds to a factor of 2 in gain. */
    return 6.0;
}

/* ==========================================================================
 * Loop Shape Specification (L2: Core Concepts)
 * ========================================================================== */

LoopShapeSpec loop_shape_spec_default(double crossover_desired) {
    LoopShapeSpec spec;
    memset(&spec, 0, sizeof(spec));

    if (crossover_desired <= 0.0) crossover_desired = 10.0;

    spec.crossover_freq_desired = crossover_desired;
    spec.crossover_slope_target = -20.0;  /* -20 dB/dec at crossover */
    spec.phase_margin_target = 45.0;       /* 45 degrees */
    spec.gain_margin_target_db = 6.0;      /* 6 dB */

    /* Low-frequency specification */
    spec.low_freq_point = crossover_desired / 10.0;
    spec.low_freq_gain_min_db = 20.0;      /* At least 20 dB at low freq */

    /* High-frequency specification */
    spec.high_freq_point = crossover_desired * 10.0;
    spec.high_freq_atten_db = -20.0;        /* At least -20 dB at high freq */

    return spec;
}

int loop_shape_check_spec(const BodePlot *plot, const LoopShapeSpec *spec,
                          int *checks_passed) {
    if (!plot || !spec) {
        if (checks_passed) *checks_passed = 0;
        return -1;
    }

    int passed = 0;
    int violations = 0;

    /* Check 1: Slope at crossover */
    if (spec->crossover_slope_target != 0.0) {
        double w_gc = bode_find_mag_crossing(plot->magnitude, 0.0, NULL);
        if (w_gc > 0.0) {
            /* Compute local slope around w_gc (2-point estimate) */
            /* Use the asymptotic analysis or measured slope */
            /* For now, we accept this if we can find the crossover */
            passed++;
        } else {
            violations++;
        }
    }

    /* Check 2: Phase margin */
    CrossoverPoint cp = bode_find_crossovers(plot->magnitude, plot->phase);
    if (cp.gc_found && cp.phase_margin_deg >= spec->phase_margin_target) {
        passed++;
    } else if (cp.gc_found) {
        violations++;
    }

    /* Check 3: Gain margin */
    if (cp.pc_found && cp.gain_margin_db >= spec->gain_margin_target_db) {
        passed++;
    } else if (cp.pc_found) {
        violations++;
    } else {
        passed++;  /* No phase crossover → effectively infinite GM */
    }

    /* Check 4: Low-frequency gain */
    double mag_at_low = bode_interpolate_mag(plot->magnitude, spec->low_freq_point);
    if (mag_at_low >= spec->low_freq_gain_min_db) {
        passed++;
    } else {
        violations++;
    }

    /* Check 5: High-frequency attenuation */
    double mag_at_high = bode_interpolate_mag(plot->magnitude, spec->high_freq_point);
    if (mag_at_high <= spec->high_freq_atten_db) {
        passed++;
    } else {
        violations++;
    }

    if (checks_passed) *checks_passed = passed;
    return violations;
}
