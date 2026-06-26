/**
 * bandwidth_optimization.h — Bandwidth Optimization Methods
 *
 * Solves the bandwidth optimization problem: given plant G(s) and
 * specifications, find the compensator C(s) that maximizes performance
 * (or bandwidth) subject to stability and robustness constraints.
 *
 * Optimization formulations:
 *
 * 1. Max Bandwidth (L5):
 *    max ω_B   s.t.   φ_m ≥ φ_m_min,  M_s ≤ M_s_max
 *    Closed-loop stable, control effort ≤ u_max.
 *
 * 2. Mixed Sensitivity (H∞, L8):
 *    min || [W_p·S  W_u·KS  W_t·T]^T ||_∞
 *    where S = 1/(1+L), T = L/(1+L), KS = C/(1+L).
 *    The weights W_p, W_u, W_t shape S, control, and T respectively.
 *
 * 3. Loop Shape Optimization (L8):
 *    Given target loop shape L_target(s), find C(s) minimizing
 *    || L_target - G·C || in the gap metric sense.
 *
 * 4. IMC-Based (L5):
 *    For stable plants, factor G = G_+ · G_- (all-pass × min-phase).
 *    Optimal controller: C = Q/(1-G·Q) where Q ≈ G_-^{-1} · F,
 *    F = low-pass filter with adjustable bandwidth.
 *
 * Reference:
 *   - Zames, G. (1981), "Feedback and Optimal Sensitivity", IEEE TAC
 *   - Kwakernaak (1993), "Robust Control and H∞ Optimization"
 *   - Skogestad & Postlethwaite (2005), Ch.6-7
 *   - Zhou, Doyle, Glover (1996), Ch.14-17
 *   - Morari & Zafiriou (1989), "Robust Process Control", Ch.3
 *
 * Course Mapping:
 *   - Stanford ENGR210B: H∞ bandwidth optimization
 *   - MIT 6.245: Mixed-sensitivity optimization
 *   - ETH 151-0567: MPC bandwidth tuning
 *   - Caltech CDS 240: Optimal bandwidth design
 *   - Cambridge 4F2: IMC and bandwidth optimization
 *
 * Knowledge Levels:
 *   L5: Optimization algorithms, IMC design
 *   L8: H∞ mixed sensitivity, loop shape optimization
 */
#ifndef BANDWIDTH_OPTIMIZATION_H
#define BANDWIDTH_OPTIMIZATION_H

#include "bandwidth_spec.h"
#include "bandwidth_loop.h"
#include "bandwidth_limits.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L5: Optimization Problem Definition
 * =================================================================== */

/**
 * struct BwOptimProblem — bandwidth optimization problem definition.
 */
typedef struct {
    TransferFunction  *G;           /* plant model */
    BandwidthSpec      spec;        /* design specification */
    double             omega_B_initial; /* initial bandwidth guess */
    double             tol;         /* convergence tolerance */
    int                max_iters;   /* maximum iterations */
    int                method;      /* optimization method (enum) */
    /* Constraints */
    int                constrain_phase_margin;
    int                constrain_gain_margin;
    int                constrain_Ms;
    int                constrain_Mt;
    int                constrain_effort;
} BwOptimProblem;

/**
 * struct BwOptimResult — optimization result.
 */
typedef struct {
    TransferFunction  *C_opt;       /* optimal compensator */
    double             omega_B_opt; /* optimal bandwidth [rad/s] */
    double             objective;   /* final objective value */
    double             phase_margin;/* achieved phase margin */
    double             gain_margin; /* achieved gain margin */
    double             Ms_opt;      /* achieved sensitivity peak */
    double             Mt_opt;      /* achieved complementary peak */
    double             control_effort; /* RMS control effort */
    int                iterations;  /* iterations used */
    int                converged;   /* 1 if converged */
    int                feasible;    /* 1 if constraints satisfied */
    double             history[20]; /* objective history */
    int                history_len;
} BwOptimResult;

/* ===================================================================
 * L5: Maximum Bandwidth Optimization (Lead Compensator)
 * =================================================================== */

/**
 * Optimize bandwidth by designing a lead compensator:
 *   C(s) = k · (τs+1) / (ατs+1),  α < 1
 *
 * The lead compensator adds phase at the crossover frequency,
 * allowing higher bandwidth while maintaining phase margin.
 *
 * Algorithm (bisection on α):
 *   1. For each α in [0.05, 0.95]:
 *      a. Compute τ for maximum phase at target ω_c
 *      b. Adjust k for |L(jω_c)| = 1
 *      c. Check phase margin ≥ PM_min
 *   2. Select α giving maximum ω_c satisfying constraints.
 *
 * The maximum phase from a lead compensator:
 *   φ_max = arcsin((1-α)/(1+α))
 *   at frequency ω_max = 1/(τ√α)
 *
 * Given desired added phase φ_d at frequency ω_c:
 *   α = (1 - sin φ_d) / (1 + sin φ_d)
 *   τ = 1 / (ω_c √α)
 */
BwOptimResult bandwidth_optimize_lead(
    const BwOptimProblem *problem);

/**
 * Optimize bandwidth using a lead-lag compensator:
 *   C(s) = k · (τ_lead·s + 1)/(ατ_lead·s + 1) · (βτ_lag·s + 1)/(τ_lag·s + 1)
 *
 * The lead term adds phase at crossover (extends BW).
 * The lag term boosts low-frequency gain (improves tracking)
 * without affecting phase margin significantly.
 */
BwOptimResult bandwidth_optimize_lead_lag(
    const BwOptimProblem *problem);

/* ===================================================================
 * L5: IMC-Based Bandwidth Optimization (Morari & Zafiriou, 1989)
 * =================================================================== */

/**
 * Design an IMC controller for a stable plant.
 *
 * Procedure:
 *   1. Factor G = G_+ · G_- (all-pass × minimum-phase)
 *      where G_+ contains RHP zeros and delays
 *      and G_- is minimum-phase.
 *   2. IMC controller: Q = G_-^{-1} · F
 *      where F(s) = 1/(λs+1)^n  (low-pass filter)
 *      n is chosen so Q is proper (n ≥ rel degree of G_-).
 *   3. Classical feedback controller:
 *      C = Q / (1 - G·Q)
 *
 * The filter time constant λ directly determines closed-loop bandwidth:
 *   ω_B ≈ 1/λ  (for first-order filter)
 *   ω_B ≈ 1/λ  (for higher-order filters, approximately)
 *
 * Smaller λ → higher bandwidth, but more aggressive control.
 * λ is chosen to satisfy:
 *   - Actuator limits
 *   - Robust stability to plant-model mismatch
 *   - Noise amplification constraints
 *
 * Parameters:
 *   G:       stable plant transfer function
 *   lambda:  IMC filter time constant (BW = 1/lambda)
 *   n_filter: filter order (1 or 2 typically)
 *   C_out:   output classical feedback controller
 *
 * Returns the achieved bandwidth.
 */
double bandwidth_imc_design(
    const TransferFunction *G,
    double lambda,
    int n_filter,
    TransferFunction **C_out);

/**
 * Find the minimum λ (maximum bandwidth) for IMC design
 * satisfying robustness and actuator constraints.
 *
 * Uses bisection on λ in [λ_min, λ_max].
 */
BwOptimResult bandwidth_imc_optimize(
    const BwOptimProblem *problem);

/* ===================================================================
 * L8: H-infinity Mixed Sensitivity (Simplified)
 * =================================================================== */

/**
 * struct HinfWeight — H∞ weighting functions for mixed-sensitivity
 * optimization (simplified, SISO).
 *
 * The mixed-sensitivity problem:
 *   min_C || [W_p·S;  W_u·KS;  W_t·T] ||_∞
 *
 * Typical weight selections:
 *   W_p(s) = (s/M_s + ω_B) / (s + ω_B·A)   performance weight
 *     where A << 1 (allow small steady-state error)
 *     M_s limits sensitivity peak
 *     ω_B sets the bandwidth
 *   W_u(s) = const   or high-pass   control weight
 *   W_t(s) = (s + ω_B/M_t) / (A·s + ω_B)   complementary sensitivity weight
 */
typedef struct {
    double   Ms;            /* max sensitivity */
    double   Mt;            /* max complementary sensitivity */
    double   omega_B;       /* required bandwidth [rad/s] */
    double   A;             /* steady-state error allowance (A << 1) */
    double   Wu;            /* control weight constant */
    double   Wu_high_freq;  /* control weight at high frequency */
} HinfWeights;

/**
 * Solve the H∞ mixed-sensitivity problem using a simplified
 * loop-shifting + algebraic Riccati approach (SISO).
 *
 * This implements the Glover-McFarlane loop shaping design
 * procedure (LSDP), which combines classical loop shaping
 * with H∞ robust stabilization.
 *
 * Steps:
 *   1. Shape the plant with pre/post weights: G_s = W_2 · G · W_1
 *   2. Compute the maximum stability margin ε_max
 *   3. Synthesize the H∞ controller K_∞
 *   4. Final controller: C = W_1 · K_∞ · W_2
 *
 * Parameters:
 *   G:             plant
 *   W1, W2:        loop-shaping weights
 *   epsilon_out:    achieved stability margin
 *   C_out:          resulting controller
 *   Returns:        0 on success, -1 on failure
 */
int hinf_loop_shape_design(
    const TransferFunction *G,
    const HinfWeights *weights,
    double *epsilon_out,
    TransferFunction **C_out);

/* ===================================================================
 * L5: PID Bandwidth Tuning Methods
 * =================================================================== */

/**
 * struct PIDParams — PID controller parameters.
 */
typedef struct {
    double   Kp;            /* proportional gain */
    double   Ki;            /* integral gain */
    double   Kd;            /* derivative gain */
    double   N;             /* derivative filter coefficient (D-term = Kd*s/(1+s*N)) */
    double   b;             /* setpoint weight on proportional term */
    double   c;             /* setpoint weight on derivative term */
} PIDParams;

/**
 * Convert PID parameters to a transfer function:
 *   C(s) = Kp + Ki/s + Kd·s/(1 + s/N)
 */
TransferFunction *pid_to_transfer_function(const PIDParams *pid);

/**
 * Tune a PID controller for a specified bandwidth using the
 * "lambda tuning" method (Dahlin, 1968; Chien & Fruehauf, 1990).
 *
 * Given a first-order-plus-dead-time (FOPDT) plant:
 *   G(s) = k·e^{-θs} / (τs + 1)
 *
 * PI tuning for desired closed-loop time constant λ:
 *   Kp = τ / (k·(λ + θ))
 *   Ki = Kp / τ
 *
 * Returns the PID parameters achieving the desired bandwidth.
 */
PIDParams pid_lambda_tune_fopdt(
    double k, double tau, double theta,
    double lambda_target);

/**
 * Tune a PID controller for specified bandwidth using
 * Skogestad's SIMC method (2003).
 *
 * For FOPDT plant:
 *   Kp = τ / (k·(τ_c + θ))
 *   Ki = min(τ, 4·(τ_c + θ))
 *   where τ_c ≈ 1/ω_B is the desired closed-loop time constant.
 */
PIDParams pid_simc_tune(
    double k, double tau, double theta,
    double omega_B_target);

/**
 * Tune a PID using the AMIGO method (Astrom & Hagglund, 2004).
 * Designed for robustness (M_s ≤ 1.4).
 *
 * For FOPDT plant with relative dead time τ_d = θ/(θ+τ):
 *   Kp = (0.3·τ_d + 0.05) · τ/(k·θ)
 *   Ki = Kp / (0.2·τ_d² + 0.2·τ_d + 0.01) · θ
 */
PIDParams pid_amigo_tune(
    double k, double tau, double theta);

/**
 * Estimate the closed-loop bandwidth achievable with a given
 * PID controller on a FOPDT plant.
 *
 * Returns ω_B [rad/s].
 */
double pid_bandwidth_estimate(
    const PIDParams *pid,
    const TransferFunction *G);

/* ===================================================================
 * L5: Iterative Bandwidth Optimization
 * =================================================================== */

/**
 * Iteratively refine bandwidth by adjusting compensator parameters.
 *
 * Algorithm:
 *   1. Start with initial compensator C_0
 *   2. Compute bandwidth ω_B and assess margins
 *   3. If φ_m < φ_m_min: add lead (increase α or adjust τ)
 *   4. If M_s > M_s_max: reduce gain
 *   5. If ω_B < ω_B_min: increase gain or add lead
 *   6. If noise amplification too high: add lag or reduce BW
 *   7. Repeat until convergence or max iterations.
 *
 * Returns optimization result.
 */
BwOptimResult bandwidth_iterative_refine(
    const BwOptimProblem *problem,
    const TransferFunction *C_initial);

/**
 * Grid search over compensator parameter space to find the
 * maximum bandwidth satisfying all constraints.
 *
 * For lead compensator C(s) = k·(τs+1)/(ατs+1):
 *   Grid over (α, τ, k)
 *
 * For PID: grid over (Kp, Ki, Kd)
 */
BwOptimResult bandwidth_grid_search(
    const BwOptimProblem *problem,
    const double *param_ranges,
    int num_params,
    const int *num_grid_points);

/* ===================================================================
 * L8: Robust Bandwidth Optimization
 * =================================================================== */

/**
 * Compute the structured singular value (μ) bound for bandwidth
 * limitation due to uncertainty.
 *
 * For multiplicative uncertainty Δ with ||Δ||_∞ ≤ 1:
 *   Robust stability: ||W_u·T||_∞ < 1
 *   This constrains: |T(jω)| < 1/|W_u(jω)| for all ω
 *
 * For a given uncertainty weight W_u(s), compute the maximum
 * achievable bandwidth.
 */
double robust_bandwidth_limit(
    const TransferFunction *G,
    const TransferFunction *W_u);

/**
 * Optimize bandwidth considering structured uncertainty using
 * a simplified D-K iteration (μ-synthesis lite).
 *
 * Maximize bandwidth while ensuring:
 *   μ(M) < 1  for the structured singular value of the
 *   closed-loop system M with uncertainty Δ.
 */
BwOptimResult bandwidth_mu_synthesis_lite(
    const BwOptimProblem *problem,
    const TransferFunction **W_uncertainty,
    int num_uncertainty_blocks);

/* ===================================================================
 * L6: Canonical System Bandwidth Design (Integrated)
 * =================================================================== */

int bandwidth_design_dc_motor(
    double J, double b, double k_torque,
    double target_bandwidth,
    double phase_margin_min,
    TransferFunction **C_out,
    BandwidthResult *result_out);

int bandwidth_design_second_order(
    double k, double omega_n, double zeta,
    double target_bandwidth,
    TransferFunction **C_out,
    BandwidthResult *result_out);

int bandwidth_design_fopdt(
    double k, double tau, double theta,
    double target_bandwidth,
    TransferFunction **C_out,
    BandwidthResult *result_out);

int bandwidth_design_execute(
    const BandwidthSpec *spec,
    const TransferFunction *G,
    TransferFunction **C_out,
    BandwidthResult *result_out);

/* ===================================================================
 * Utility Functions
 * =================================================================== */

/**
 * Free an optimization result (frees C_opt).
 */
void bw_optim_result_free(BwOptimResult *result);

/**
 * Print optimization result summary.
 */
void bw_optim_result_print(const BwOptimResult *result);

/**
 * Compute the closed-loop bandwidth for a given plant and
 * PID controller, returning a full BandwidthResult.
 */
int pid_bandwidth_result(
    const TransferFunction *G,
    const PIDParams *pid,
    BandwidthResult *result);

#ifdef __cplusplus
}
#endif

#endif /* BANDWIDTH_OPTIMIZATION_H */