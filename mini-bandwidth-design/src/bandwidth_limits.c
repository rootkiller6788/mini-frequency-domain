/**
 * bandwidth_limits.c — Fundamental Bandwidth Limitations
 *
 * Implements the computation and verification of fundamental
 * bandwidth limitations: Bode integrals, RHP zero/pole constraints,
 * time delay bounds, and the waterbed effect.
 *
 * Knowledge Levels:
 *   L4: Bode sensitivity integral, gain-phase relation
 *   L4: RHP zero/pole limitations, time delay constraints
 *   L5: Numerical integral computation, limit analysis
 */
#include "bandwidth_limits.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===================================================================
 * L4: Bode Sensitivity Integral
 *
 * ∫₀^∞ ln|S(jω)| dω = π · Σ Re(p_rhp_i)
 *
 * For stable systems (no RHP poles), the integral is zero.
 * This means sensitivity reduction (ln|S| < 0) in one band
 * must be exactly balanced by sensitivity amplification (ln|S| > 0)
 * elsewhere — the "waterbed effect."
 *
 * We compute this numerically using trapezoidal integration on
 * a logarithmic frequency grid from ω_min to ω_max.
 * =================================================================== */

double bode_sensitivity_integral(
    const TransferFunction *L,
    double omega_min,
    double omega_max,
    int num_points)
{
    if (!L || num_points < 2 || omega_min <= 0 || omega_max <= omega_min) {
        return 0.0;
    }

    double integral = 0.0;
    double log_omega_min = log(omega_min);
    double log_omega_max = log(omega_max);
    double d_log_omega = (log_omega_max - log_omega_min) / (num_points - 1);

    /* Trapezoidal integration in linear ω:
     * ∫ₐᵇ f(ω) dω ≈ Σ (f(ω_i)+f(ω_{i+1}))/2 · Δω_i */
    for (int i = 1; i < num_points; i++) {
        double omega_i   = exp(log_omega_min + (i-1) * d_log_omega);
        double omega_ip1 = exp(log_omega_min + i * d_log_omega);
        double d_omega = omega_ip1 - omega_i;

        FrequencyResponse L_i = tf_evaluate(L, omega_i);
        double denom2_i = (1.0+L_i.real_part)*(1.0+L_i.real_part) + L_i.imag_part*L_i.imag_part;
        double S_mag_i = denom2_i > 1e-30 ? 1.0/sqrt(denom2_i) : 0.0;
        double f_i = log(S_mag_i < 1e-30 ? 1e-30 : S_mag_i);

        FrequencyResponse L_ip1 = tf_evaluate(L, omega_ip1);
        double denom2_ip1 = (1.0+L_ip1.real_part)*(1.0+L_ip1.real_part) + L_ip1.imag_part*L_ip1.imag_part;
        double S_mag_ip1 = denom2_ip1 > 1e-30 ? 1.0/sqrt(denom2_ip1) : 0.0;
        double f_ip1 = log(S_mag_ip1 < 1e-30 ? 1e-30 : S_mag_ip1);

        integral += 0.5 * (f_i + f_ip1) * d_omega;
    }

    return integral;
}

double bode_sensitivity_integral_theoretical(
    const double *rhp_poles, int num_rhp_poles)
{
    double sum = 0.0;
    for (int i = 0; i < num_rhp_poles; i++) {
        if (rhp_poles[i] > 0.0) {
            sum += rhp_poles[i];
        }
    }
    return M_PI * sum;
}

double bode_integral_verify(
    const TransferFunction *L,
    const double *rhp_poles, int num_rhp_poles,
    double omega_min, double omega_max, int num_points)
{
    double numerical = bode_sensitivity_integral(L, omega_min, omega_max, num_points);
    double theoretical = bode_sensitivity_integral_theoretical(rhp_poles, num_rhp_poles);

    if (fabs(theoretical) < 1e-10) {
        /* For stable systems, return the numerical value (should be near 0) */
        return numerical;
    }

    return fabs((numerical - theoretical) / theoretical);
}

/* ===================================================================
 * L4: Bode Gain-Phase Relation
 *
 * For a minimum-phase system, the phase at frequency ω₀ is related
 * to the gain slope by the Bode integral:
 *
 *   φ(ω₀) = (1/π) ∫_{-∞}^{∞} (dM/du) · ln|coth(|u|/2)| du
 *
 * where u = ln(ω/ω₀) and M(u) = ln|H(jω₀·e^u)|.
 *
 * The approximate form: φ(ω₀) ≈ (π/2) · d(log|H|)/d(log ω)
 * In degrees: φ ≈ 90° × (slope in decades)
 * =================================================================== */

void bode_phase_from_gain(
    const double *omega,
    const double *mag_dB,
    int n,
    double *phase_deg_out)
{
    if (!omega || !mag_dB || !phase_deg_out || n < 2) return;

    for (int i = 0; i < n; i++) {
        /* Compute slope at point i using central differences */
        double slope;
        if (i == 0) {
            /* Forward difference */
            double d_log_w = log10(omega[1]) - log10(omega[0]);
            slope = (d_log_w > 1e-12) ? (mag_dB[1] - mag_dB[0]) / d_log_w : 0.0;
        } else if (i == n - 1) {
            /* Backward difference */
            double d_log_w = log10(omega[i]) - log10(omega[i-1]);
            slope = (d_log_w > 1e-12) ? (mag_dB[i] - mag_dB[i-1]) / d_log_w : 0.0;
        } else {
            /* Central difference */
            double d_log_w = log10(omega[i+1]) - log10(omega[i-1]);
            slope = (d_log_w > 1e-12) ? (mag_dB[i+1] - mag_dB[i-1]) / d_log_w : 0.0;
        }

        /* Bode approximate: phase ≈ 90° × slope/(20 dB/dec)
         * slope is in dB/decade, so phase ≈ 90° × slope/20 */
        phase_deg_out[i] = 90.0 * slope / 20.0;

        /* Clamp to reasonable range */
        if (phase_deg_out[i] > 0.0) phase_deg_out[i] = 0.0;
        if (phase_deg_out[i] < -270.0) phase_deg_out[i] = -270.0;
    }
}

double minimum_phase_at_frequency(
    const TransferFunction *L, double omega)
{
    if (!L) return 0.0;

    /* Compute approximate minimum phase using the Bode relation.
     * For exact computation we'd need the full integral.
     *
     * We estimate the gain slope at frequency omega and apply
     * the approximate formula: φ ≈ 90° × slope/(20 dB/dec)
     */

    double h = omega * 0.01;
    if (h < 1e-6) h = 1e-6;

    double mag1 = tf_magnitude(L, omega - h);
    double mag2 = tf_magnitude(L, omega + h);

    if (mag1 < 1e-15 || mag2 < 1e-15) return 0.0;

    double log_w1 = log10(omega - h);
    double log_w2 = log10(omega + h);
    double dB1 = 20.0 * log10(mag1);
    double dB2 = 20.0 * log10(mag2);

    double slope = (dB2 - dB1) / (log_w2 - log_w1);
    return 90.0 * slope / 20.0;
}

/* ===================================================================
 * L4: RHP Zero Bandwidth Limitation
 *
 * A RHP zero at s = z (z > 0 for real zero) fundamentally limits
 * the maximum achievable closed-loop bandwidth.
 *
 * The problem: the RHP zero contributes phase lag without gain
 * reduction, so feedback beyond z/2 becomes destabilizing.
 *
 * Engineering rules (Skogestad & Postlethwaite, 2005):
 *   ω_B < z/2  for good performance (M_s < 2)
 *   ω_B < z    theoretical limit
 *
 * For complex RHP zero z = x+jy:
 *   ω_B < x/2  (approximately, real part dominates)
 * =================================================================== */

double rhp_zero_bandwidth_limit(double z, double Ms_max)
{
    if (z <= 0.0) return 1e10; /* no RHP zero → no BW limit from zeros */

    /* Based on the Poisson integral constraint and M_s bound:
     *   ω_B_max ≈ z / Ms_max   (simplified from Skogestad, 2005)
     *
     * More conservative: ω_B_max ≈ z / 2 for typical Ms ≤ 2
     */
    double limit = z / Ms_max;
    return limit;
}

double rhp_zero_sensitivity_bound(
    double z,
    const double *rhp_poles, int num_rhp_poles)
{
    if (z <= 0.0) return 1.0;

    /* M_s,min ≥ ∏ |(z + p̄_i) / (z - p_i)| for RHP poles p_i
     * For real RHP pole p (p > 0):
     *   |(z + p) / (z - p)| = (z + p) / |z - p|
     *
     * If no RHP poles, the product is 1 (no intrinsic constraint).
     */
    double product = 1.0;
    for (int i = 0; i < num_rhp_poles; i++) {
        double p = rhp_poles[i];
        if (p > 0.0) {
            /* For real RHP pole: conj(p) = p */
            double factor = (z + p) / fabs(z - p);
            product *= factor;
        }
    }
    return product;
}

double poisson_integral_rhp_zero(
    double z_real, double z_imag,
    const double *rhp_poles, int num_rhp_poles)
{
    /* The Poisson integral constraint from RHP zero z = x+jy (x>0):
     *   ∫₀^∞ ln|T(jω)| · (2x/(x² + (ω-y)²)) · dω/π = ln|B_p^{-1}(z)|
     *
     * where B_p(s) is the Blaschke product of RHP poles:
     *   B_p(s) = ∏ (s - p_i) / (s + p̄_i)
     *
     * B_p^{-1}(z) = ∏ (z + p̄_i) / (z - p_i)
     */

    double blaschke_inv = 1.0;
    for (int i = 0; i < num_rhp_poles; i++) {
        double p = rhp_poles[i];
        if (p > 0.0) {
            /* Real RHP pole case */
            double factor = (z_real + p) / fabs(z_real - p);
            if (z_imag != 0.0) {
                /* Complex case: |(z + conj(p)) / (z - p)| */
                /* For real p: conj(p) = p */
                double num_mag = sqrt((z_real + p)*(z_real + p) + z_imag*z_imag);
                double den_mag = sqrt((z_real - p)*(z_real - p) + z_imag*z_imag);
                factor = num_mag / den_mag;
            }
            blaschke_inv *= factor;
        }
    }

    return log(blaschke_inv > 1e-15 ? blaschke_inv : 1.0);
}

/* ===================================================================
 * L4: RHP Pole Bandwidth Requirement
 *
 * A RHP pole at s = p (p > 0 for real pole) demands high bandwidth
 * for stabilization. The feedback must be fast enough to "catch"
 * the unstable dynamics before they grow.
 *
 * Practical rules:
 *   ω_B > 2·p  for acceptable stabilization
 *   ω_B > p    theoretical minimum
 *
 * RHP poles arise in: inverted pendulums, magnetic levitation,
 * exothermic chemical reactors, fighter aircraft at high α.
 * =================================================================== */

double rhp_pole_bandwidth_requirement(double p)
{
    if (p <= 0.0) return 0.0; /* no RHP pole → no BW requirement */
    return 2.0 * p;
}

double rhp_pole_zero_conflict_index(double p, double z)
{
    if (p <= 0.0 || z <= 0.0) return 0.0;

    /* If RHP zero is closer to origin than RHP pole (z < p),
     * the system is extremely difficult to control:
     *   - Pole demands ω_B > 2p
     *   - Zero demands ω_B < z/2
     *   - This is feasible only if 2p < z/2 → z > 4p
     *
     * Conflict index: d = p/z
     *   d < 0.25: feasible (pole far from origin relative to zero)
     *   0.25 ≤ d < 0.5: difficult
     *   0.5 ≤ d < 1.0: very difficult
     *   d ≥ 1.0: infeasible (pole closer than zero)
     */
    return p / z;
}

/* ===================================================================
 * L4: Time Delay Bandwidth Limitation
 *
 * A time delay τ contributes phase lag -ωτ [rad] to the loop
 * transfer function, reducing phase margin:
 *
 *   φ_m = π + ∠L(jω_c) - ω_c·τ
 *
 * For a desired phase margin φ_m (rad), the maximum crossover
 * frequency is:
 *
 *   ω_c ≤ (π - φ_m) / τ
 *
 * Since ω_B ≈ ω_c for typical designs:
 *   ω_B_max ≈ (π - φ_m)/τ
 *
 * For φ_m = 60° = π/3: ω_B_max ≈ (π - π/3)/τ = 2π/(3τ) ≈ 2.09/τ
 * For φ_m = 45° = π/4: ω_B_max ≈ (3π/4)/τ ≈ 2.36/τ
 *
 * In practice, with modeling errors and other phase lags:
 *   ω_B_max ≈ 1/τ  (conservative rule)
 * =================================================================== */

double delay_bandwidth_limit(double tau, double phi_m_rad)
{
    if (tau <= 0.0) return 1e10;
    if (phi_m_rad <= 0.0 || phi_m_rad >= M_PI) return 0.0;
    return (M_PI - phi_m_rad) / tau;
}

double max_delay_for_bandwidth(double omega_B, double phi_m_rad)
{
    if (omega_B <= 0.0) return 1e10;
    if (phi_m_rad <= 0.0 || phi_m_rad >= M_PI) return 0.0;
    return (M_PI - phi_m_rad) / omega_B;
}

/* ===================================================================
 * L4: Waterbed Effect Analysis
 *
 * The Bode integral implies: if sensitivity is reduced (|S| < 1)
 * in one frequency band, it must be amplified (|S| > 1) elsewhere.
 *
 * Simplified waterbed: reducing S by ΔS_dB in [0, ω₁] creates
 * a peak M_s in [ω₁, ∞) satisfying approximately:
 *
 *   M_s ≈ (ΔS_dB_area) / (bandwidth of amplification)
 *
 * A more precise estimate (Skogestad, 2005):
 *   M_s ≥ 1 + (ω₁/ω₂) · (10^{ΔS_dB/20} - 1)
 * =================================================================== */

double waterbed_peak_estimate(
    double delta_S_dB,
    double omega_1,
    double omega_2)
{
    if (delta_S_dB <= 0.0 || omega_1 <= 0.0 || omega_2 <= 0.0) return 1.0;

    double delta_S_linear = pow(10.0, delta_S_dB / 20.0) - 1.0;
    double ratio = omega_1 / omega_2;
    return 1.0 + ratio * delta_S_linear;
}

double waterbed_max_reduction(
    double Ms_max, double omega_1, double omega_2)
{
    if (Ms_max <= 1.0 || omega_1 <= 0.0 || omega_2 <= 0.0) return 0.0;

    double max_linear = (Ms_max - 1.0) * (omega_2 / omega_1);
    if (max_linear <= 0.0) return 0.0;

    return 20.0 * log10(1.0 + max_linear);
}

/* ===================================================================
 * L5: Comprehensive Bandwidth Limit Analysis
 * =================================================================== */

BandwidthLimits bandwidth_limits_compute(
    const TransferFunction *G,
    const BandwidthSpec *spec)
{
    BandwidthLimits limits;
    memset(&limits, 0, sizeof(limits));

    if (!G || !spec) return limits;

    /* Lower bounds (minimum bandwidth required) */
    limits.omega_B_min_rhp_pole = rhp_pole_bandwidth_requirement(spec->rhp_pole_min);

    /* Upper bounds (maximum bandwidth allowed) */
    limits.omega_B_max_rhp_zero  = rhp_zero_bandwidth_limit(spec->rhp_zero_min, spec->Ms_max);
    limits.omega_B_max_delay     = delay_bandwidth_limit(spec->delay_max, spec->phase_margin_min * M_PI / 180.0);
    limits.omega_B_max_actuator  = spec->actuator_bw * 0.5;
    limits.omega_B_max_sensor    = spec->sensor_bw * 0.5;

    /* Sampling/Nyquist limit */
    if (spec->sample_time > 0.0) {
        limits.omega_B_max_sampling = M_PI / spec->sample_time * 0.5; /* quarter of Nyquist */
    } else {
        limits.omega_B_max_sampling = 1e10;
    }

    /* Noise attenuation limit */
    if (spec->noise_freq > 0.0 && spec->noise_atten_dB > 0.0) {
        limits.omega_B_max_noise = spec->noise_freq *
            pow(10.0, -spec->noise_atten_dB / 40.0);
    } else {
        limits.omega_B_max_noise = 1e10;
    }

    /* Aggregate limits */
    limits.omega_B_overall_min = limits.omega_B_min_rhp_pole;
    if (spec->omega_B_min > limits.omega_B_overall_min) {
        limits.omega_B_overall_min = spec->omega_B_min;
    }

    limits.omega_B_overall_max = limits.omega_B_max_rhp_zero;
    if (limits.omega_B_max_delay < limits.omega_B_overall_max)
        limits.omega_B_overall_max = limits.omega_B_max_delay;
    if (limits.omega_B_max_actuator < limits.omega_B_overall_max)
        limits.omega_B_overall_max = limits.omega_B_max_actuator;
    if (limits.omega_B_max_sensor < limits.omega_B_overall_max)
        limits.omega_B_overall_max = limits.omega_B_max_sensor;
    if (limits.omega_B_max_sampling < limits.omega_B_overall_max)
        limits.omega_B_overall_max = limits.omega_B_max_sampling;
    if (limits.omega_B_max_noise < limits.omega_B_overall_max)
        limits.omega_B_overall_max = limits.omega_B_max_noise;
    if (spec->omega_B_max < limits.omega_B_overall_max)
        limits.omega_B_overall_max = spec->omega_B_max;

    /* Feasibility */
    limits.is_feasible = (limits.omega_B_overall_min <= limits.omega_B_overall_max);

    /* Determine binding constraint */
    double tightest = limits.omega_B_overall_max;
    limits.binding_constraint = 0;

    if (limits.omega_B_max_rhp_zero <= tightest) {
        limits.binding_constraint = 1;
        snprintf(limits.binding_name, sizeof(limits.binding_name),
                 "RHP zero at %.4g rad/s", spec->rhp_zero_min);
        tightest = limits.omega_B_max_rhp_zero;
    }
    if (limits.omega_B_max_delay <= tightest) {
        limits.binding_constraint = 2;
        snprintf(limits.binding_name, sizeof(limits.binding_name),
                 "Time delay %.4g s", spec->delay_max);
        tightest = limits.omega_B_max_delay;
    }
    if (limits.omega_B_max_actuator <= tightest) {
        limits.binding_constraint = 3;
        snprintf(limits.binding_name, sizeof(limits.binding_name),
                 "Actuator BW %.4g rad/s", spec->actuator_bw);
        tightest = limits.omega_B_max_actuator;
    }
    if (limits.omega_B_max_sampling <= tightest) {
        limits.binding_constraint = 4;
        snprintf(limits.binding_name, sizeof(limits.binding_name),
                 "Sampling rate %.1f Hz", 1.0 / spec->sample_time);
        tightest = limits.omega_B_max_sampling;
    }

    return limits;
}

void achievable_bandwidth_envelope(
    const TransferFunction *G,
    const BandwidthSpec *spec,
    const double *omega, int n,
    double *magnitude_dB_out)
{
    if (!G || !omega || !magnitude_dB_out || n < 1) return;

    for (int i = 0; i < n; i++) {
        /* The achievable envelope is the minimum of:
         *   1. Plant magnitude at this frequency (can't amplify beyond plant)
         *   2. Actuator limit converted to magnitude form
         *   3. Robustness constraint: |T| < 1/|W_u|
         * We compute a simple upper bound.
         */
        double w = omega[i];
        double plant_mag = tf_magnitude(G, w);
        double env_mag = plant_mag;

        /* Beyond actuator bandwidth, roll off */
        if (w > spec->actuator_bw && spec->actuator_bw > 0) {
            double rolloff = spec->actuator_bw / w;
            env_mag *= rolloff * rolloff; /* -40 dB/dec beyond actuator BW */
        }

        /* Noise floor: minimum magnitude (~quantization) */
        double noise_floor_dB = -spec->noise_atten_dB;
        double env_dB = 20.0 * log10(env_mag > 1e-15 ? env_mag : 1e-15);
        if (env_dB < noise_floor_dB) env_dB = noise_floor_dB;

        magnitude_dB_out[i] = env_dB;
    }
}

void bandwidth_limits_print(const BandwidthLimits *limits)
{
    if (!limits) { printf("BandwidthLimits: NULL\n"); return; }

    printf("=== Bandwidth Limits Analysis ===\n");
    printf("Lower Bounds (minimum BW required):\n");
    printf("  RHP pole stabilization:  %.4g rad/s\n", limits->omega_B_min_rhp_pole);
    printf("\nUpper Bounds (maximum BW allowed):\n");
    printf("  RHP zero:                %.4g rad/s\n", limits->omega_B_max_rhp_zero);
    printf("  Time delay:              %.4g rad/s\n", limits->omega_B_max_delay);
    printf("  Actuator:                %.4g rad/s\n", limits->omega_B_max_actuator);
    printf("  Sensor:                  %.4g rad/s\n", limits->omega_B_max_sensor);
    printf("  Sampling (Nyquist/4):    %.4g rad/s\n", limits->omega_B_max_sampling);
    printf("  Noise attenuation:       %.4g rad/s\n", limits->omega_B_max_noise);
    printf("\nOverall feasible interval: [%.4g, %.4g] rad/s\n",
           limits->omega_B_overall_min, limits->omega_B_overall_max);
    printf("Feasible: %s\n", limits->is_feasible ? "YES" : "NO");
    if (limits->is_feasible) {
        printf("Binding constraint: %s\n", limits->binding_name);
    }
    printf("====================================\n");
}