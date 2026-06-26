/**
 * bandwidth_loop.h — Loop Transfer Bandwidth Analysis
 *
 * Relates the closed-loop bandwidth ω_B to the open-loop transfer
 * function L(s) = G(s)C(s). Provides the mathematical bridge between
 * loop shaping and bandwidth specification.
 *
 * Key relationship: For a stable closed-loop system,
 *   T(s) = L(s) / (1 + L(s))
 *   ω_B: |T(jω_B)| = |T(0)|/√2  →  |L(jω_B)/(1+L(jω_B))| = |T(0)|/√2
 *
 * For well-designed unity-feedback systems with T(0) ≈ 1:
 *   |L(jω_B)| ≈ 1  →  ω_B ≈ ω_c (crossover frequency)
 *
 * More precisely, the relationship depends on the loop shape.
 *
 * For first-order loop L(s) = ω_c / s:
 *   T(s) = ω_c / (s + ω_c)  →  ω_B = ω_c
 *
 * For second-order loop L(s) = ω_n² / [s(s + 2ζω_n)]:
 *   ω_B = ω_n · sqrt(1 - 2ζ² + sqrt(4ζ⁴ - 4ζ² + 2))
 *   For ζ = 0.707: ω_B ≈ ω_n ≈ 0.64 ω_c
 *
 * Reference:
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6
 *   - Ogata "Modern Control Engineering" (2010), Ch.10
 *   - Nise (2019), Ch.10
 *   - Astrom & Murray (2008), Ch.11
 *
 * Course Mapping:
 *   - MIT 6.302: Loop transfer and closed-loop response
 *   - Stanford ENGR105: Bandwidth-speed relationship
 *   - Berkeley ME132: Bandwidth from frequency response
 *   - Caltech CDS 110: Closed-loop bandwidth
 *   - Cambridge 3F2: Bandwidth in loop design
 *
 * Knowledge Levels:
 *   L1: Loop transfer L(s), closed-loop T(s), frequency response
 *   L2: Bandwidth-speed trade-off, bandwidth-noise trade-off
 *   L3: Complex evaluation, Bode magnitude arithmetic
 *   L5: Numerical bandwidth computation algorithms
 */
#ifndef BANDWIDTH_LOOP_H
#define BANDWIDTH_LOOP_H

#include "bandwidth_spec.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L1: Transfer Function Representation
 * =================================================================== */

/**
 * struct Polynomial — real-coefficient polynomial.
 * p(s) = c[0] + c[1]*s + c[2]*s² + ... + c[n-1]*s^{n-1}
 */
typedef struct {
    double *coeffs;
    int     degree;
    int     capacity;
} Polynomial;

/**
 * struct TransferFunction — rational transfer function in
 * pole-zero-gain form.
 *
 * G(s) = k * prod(s - z_i) / prod(s - p_i)
 */
typedef struct {
    double  *zeros;       /* array of zeros */
    int      num_zeros;   /* number of zeros */
    double  *poles;       /* array of poles */
    int      num_poles;   /* number of poles */
    double   gain;        /* static gain k */
    int      has_delay;   /* 1 if delay term present */
    double   delay;       /* time delay [s] */
    int      is_proper;   /* num_poles >= num_zeros */
    int      is_stable;   /* all poles in LHP */
} TransferFunction;

/**
 * struct FrequencyResponse — magnitude and phase at a single frequency.
 */
typedef struct {
    double   omega;        /* frequency [rad/s] */
    double   magnitude;    /* |G(jω)| */
    double   phase_deg;    /* ∠G(jω) [degrees] */
    double   real_part;    /* Re{G(jω)} */
    double   imag_part;    /* Im{G(jω)} */
    double   mag_dB;       /* 20·log10(|G(jω)|) */
} FrequencyResponse;

/* ===================================================================
 * L5: Bandwidth Computation API
 * =================================================================== */

/**
 * Compute the closed-loop frequency response T(jω) = L(jω)/(1+L(jω))
 * at a single frequency, given the open-loop response L(jω).
 */
FrequencyResponse closed_loop_response(
    const FrequencyResponse *L_resp);

/**
 * Compute the closed-loop bandwidth ω_B [rad/s] from loop transfer
 * function L(s) using bisection search on |T(jω)| = |T(0)|/√2.
 *
 * Searches in [omega_low, omega_high] with tolerance tol_abs.
 * Returns the bandwidth value. On failure, returns -1.0.
 */
double bandwidth_from_loop_tf(
    const TransferFunction *L,
    double omega_low,
    double omega_high,
    double tol_abs,
    BandwidthResult *result);

/**
 * Compute crossover frequency ω_c where |L(jω_c)| = 1 (0 dB).
 * Uses bisection search on |L(jω)| in [omega_low, omega_high].
 */
double crossover_frequency_from_loop_tf(
    const TransferFunction *L,
    double omega_low,
    double omega_high,
    double tol_abs);

/**
 * Compute phase margin at a given crossover frequency.
 * φ_m = 180° + ∠L(jω_c)
 */
double phase_margin_at_crossover(
    const TransferFunction *L,
    double omega_c);

/**
 * Compute gain margin: find the phase crossover frequency ω_pc
 * where ∠L(jω_pc) = -180°, then GM = -20·log10(|L(jω_pc)|).
 * Returns gain margin in dB.
 */
double gain_margin_from_loop_tf(
    const TransferFunction *L,
    double omega_low,
    double omega_high,
    double tol_abs);

/**
 * Evaluate the transfer function at a complex frequency s = jω.
 * Computes magnitude and phase.
 */
FrequencyResponse tf_evaluate(
    const TransferFunction *tf,
    double omega);

/**
 * Compute magnitude of transfer function at frequency ω.
 */
double tf_magnitude(const TransferFunction *tf, double omega);

/**
 * Compute phase of transfer function at frequency ω [degrees].
 */
double tf_phase(const TransferFunction *tf, double omega);

/* ===================================================================
 * L2: Bandwidth-Speed Relationships
 * =================================================================== */

/**
 * Estimate settling time from bandwidth and damping ratio.
 * t_s ≈ 4 / (ζ · ω_B)  for second-order dominant systems.
 *
 * Theorem: For a second-order system, if ω_B is the -3dB bandwidth,
 * the 2% settling time satisfies t_s · ω_B ≥ 4/ζ.
 */
double bandwidth_to_settling_time(double omega_B, double zeta);

/**
 * Estimate rise time from bandwidth.
 * t_r ≈ 1.8 / ω_B  for well-damped second-order systems.
 */
double bandwidth_to_rise_time(double omega_B);

/**
 * Estimate bandwidth required for a given settling time.
 * ω_B_min = 4 / (ζ · t_s_max)
 */
double settling_time_to_bandwidth(double t_s_max, double zeta);

/**
 * Estimate bandwidth required for a given rise time.
 * ω_B_min = 1.8 / t_r_max
 */
double rise_time_to_bandwidth(double t_r_max);

/**
 * Second-order bandwidth to natural frequency relationship.
 * ω_B = ω_n · sqrt(1 - 2ζ² + sqrt(4ζ⁴ - 4ζ² + 2))
 */
double bandwidth_from_second_order(double omega_n, double zeta);

/**
 * Inverse: natural frequency from bandwidth for second-order system.
 */
double second_order_omega_n_from_bandwidth(double omega_B, double zeta);

/**
 * Ratio ω_B / ω_c for a second-order system given damping ratio ζ.
 * This converts between open-loop crossover and closed-loop bandwidth.
 */
double bandwidth_crossover_ratio_second_order(double zeta);

/* ===================================================================
 * L5: Numerical Bandwidth Search
 * =================================================================== */

/**
 * Find -3 dB frequency by bisection on |T(jω)|.
 * Given the loop transfer function L, finds ω such that
 * |L(jω)/(1+L(jω))| = |T(0)|/√2.
 *
 * O(log((ω_high-ω_low)/tol)) complexity.
 */
double bisection_bandwidth_search(
    const TransferFunction *L,
    double omega_low,
    double omega_high,
    double tol_abs,
    int max_iterations);

/**
 * Find the frequency where |T(jω)| crosses a specified magnitude.
 * Generalization of bandwidth search for other thresholds.
 * Returns -1 if no crossing found.
 */
double find_crossing_frequency(
    const TransferFunction *L,
    double target_magnitude,
    double omega_low,
    double omega_high,
    double tol_abs);

/**
 * Apply Newton's method to find bandwidth (faster than bisection
 * when good initial guess available).
 * Requires derivative of |T(jω)| w.r.t. ω (computed numerically).
 */
double newton_bandwidth_search(
    const TransferFunction *L,
    double omega_initial,
    double tol_abs,
    int max_iterations);

/* ===================================================================
 * L3: Transfer Function Construction API
 * =================================================================== */

/**
 * Create a transfer function from poles, zeros, and gain.
 * The caller owns the returned pointer; free with tf_free().
 */
TransferFunction *tf_create(
    const double *zeros, int num_zeros,
    const double *poles, int num_poles,
    double gain);

/**
 * Create a transfer function with a time delay.
 */
TransferFunction *tf_create_with_delay(
    const double *zeros, int num_zeros,
    const double *poles, int num_poles,
    double gain, double delay);

/**
 * Create a standard first-order transfer function G(s) = k/(τs+1).
 */
TransferFunction *tf_create_first_order(double k, double tau);

/**
 * Create a standard second-order transfer function.
 * G(s) = k·ω_n² / (s² + 2ζω_n·s + ω_n²)
 */
TransferFunction *tf_create_second_order(double k, double omega_n, double zeta);

/**
 * Create an integrator: G(s) = k/s
 */
TransferFunction *tf_create_integrator(double k);

/**
 * Create a lead compensator: C(s) = k·(τs+1)/(ατs+1), α < 1.
 */
TransferFunction *tf_create_lead(double k, double tau, double alpha);

/**
 * Create a lag compensator: C(s) = k·(βτs+1)/(τs+1), β > 1.
 */
TransferFunction *tf_create_lag(double k, double tau, double beta);

/**
 * Series connection: G1(s)·G2(s).
 */
TransferFunction *tf_series(const TransferFunction *G1, const TransferFunction *G2);

/**
 * Parallel connection: G1(s) + G2(s).
 */
TransferFunction *tf_parallel(const TransferFunction *G1, const TransferFunction *G2);

/**
 * Feedback connection: G(s) / (1 + G(s)·H(s)).
 */
TransferFunction *tf_feedback(const TransferFunction *G, const TransferFunction *H);

/**
 * Deep copy of a transfer function.
 */
TransferFunction *tf_clone(const TransferFunction *tf);

/**
 * Free a transfer function and all its allocated memory.
 */
void tf_free(TransferFunction *tf);

/**
 * Compute the DC gain: lim_{s→0} G(s) = G(0).
 */
double tf_dc_gain(const TransferFunction *tf);

/**
 * Check if a transfer function is proper (num_poles >= num_zeros).
 */
int tf_is_proper(const TransferFunction *tf);

/**
 * Check if all poles are in the left half-plane (stable).
 */
int tf_is_stable_tf(const TransferFunction *tf);

/**
 * Print a transfer function in human-readable form.
 */
void tf_print(const TransferFunction *tf);

/* ===================================================================
 * L3: Polynomial Operations API
 * =================================================================== */

/**
 * Create a polynomial from coefficients.
 * p(s) = c[0] + c[1]*s + c[2]*s² + ... + c[n-1]*s^{n-1}
 */
Polynomial *poly_create(const double *coeffs, int degree);

/**
 * Evaluate polynomial at a real value x.
 * Uses Horner's method for O(n) complexity.
 */
double poly_evaluate(const Polynomial *p, double x);

/**
 * Evaluate polynomial at a complex frequency jω.
 * Returns real and imaginary parts via pointers.
 */
void poly_evaluate_complex(
    const Polynomial *p, double omega,
    double *real_out, double *imag_out);

/**
 * Multiply two polynomials: p3(s) = p1(s)·p2(s).
 */
Polynomial *poly_multiply(const Polynomial *p1, const Polynomial *p2);

/**
 * Add two polynomials: p3(s) = p1(s) + p2(s).
 */
Polynomial *poly_add(const Polynomial *p1, const Polynomial *p2);

/**
 * Derivative of polynomial: p'(s).
 */
Polynomial *poly_derivative(const Polynomial *p);

/**
 * Find real roots of quadratic a·s² + b·s + c = 0.
 * Returns number of real roots (0, 1, or 2).
 */
int poly_quadratic_roots(double a, double b, double c,
                         double *root1, double *root2);

/**
 * Clone a polynomial (deep copy).
 */
Polynomial *poly_clone(const Polynomial *p);

/**
 * Free a polynomial.
 */
void poly_free(Polynomial *p);

/**
 * Print a polynomial in human-readable form.
 */
void poly_print(const Polynomial *p);

/* ===================================================================
 * L5: Loop Transfer Analysis
 * =================================================================== */

/**
 * Compute the loop transfer L(s) = G(s)·C(s) from plant G and
 * compensator C. Returns L = tf_series(G, C).
 */
TransferFunction *loop_transfer_compute(
    const TransferFunction *G,
    const TransferFunction *C);

/**
 * Compute closed-loop transfer from loop L.
 * T(s) = L(s) / (1 + L(s))
 */
TransferFunction *closed_loop_from_loop(const TransferFunction *L);

/**
 * Compute sensitivity function from loop L.
 * S(s) = 1 / (1 + L(s))
 */
TransferFunction *sensitivity_from_loop(const TransferFunction *L);

/**
 * Compute the maximum sensitivity Ms = max_ω |S(jω)|
 * by frequency grid search.
 */
double compute_Ms_max(
    const TransferFunction *L,
    double omega_start,
    double omega_end,
    int num_points);

/**
 * Compute the maximum complementary sensitivity Mt = max_ω |T(jω)|.
 */
double compute_Mt_max(
    const TransferFunction *L,
    double omega_start,
    double omega_end,
    int num_points);

/**
 * Compute complete bandwidth result including margins and peaks.
 */
int bandwidth_result_compute(
    const TransferFunction *L,
    double omega_low,
    double omega_high,
    double tol,
    BandwidthResult *result);

#ifdef __cplusplus
}
#endif

#endif /* BANDWIDTH_LOOP_H */