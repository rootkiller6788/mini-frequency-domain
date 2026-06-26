/**
 * bandwidth_optimization.c — Bandwidth Optimization Methods
 *
 * Implements compensator optimization for maximum bandwidth:
 * lead compensator optimization, IMC design, PID tuning methods,
 * and iterative refinement algorithms.
 *
 * Knowledge Levels:
 *   L5: Lead/lag optimization, IMC, PID tuning, grid search
 *   L8: H-infinity mixed-sensitivity (simplified)
 */
#include "bandwidth_optimization.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===================================================================
 * L5: Lead Compensator Bandwidth Optimization
 *
 * Lead compensator: C(s) = k · (τs+1) / (ατs+1),  α < 1
 *
 * Maximum phase added: φ_max = arcsin((1-α)/(1+α))
 *   at frequency: ω_max = 1/(τ√α)
 *
 * Design procedure:
 *   1. Determine needed phase boost φ_boost at target ω_c
 *   2. Compute α = (1 - sin φ_boost) / (1 + sin φ_boost)
 *   3. Place ω_max at ω_c: τ = 1/(ω_c √α)
 *   4. Adjust k for unity loop gain at ω_c
 *
 * Optimization: bisection on ω_c to find maximum satisfying constraints.
 * =================================================================== */

BwOptimResult bandwidth_optimize_lead(const BwOptimProblem *problem)
{
    BwOptimResult result;
    memset(&result, 0, sizeof(result));

    if (!problem || !problem->G) {
        result.converged = 0;
        return result;
    }

    double omega_low  = problem->spec.omega_B_min * 0.1;
    double omega_high = problem->spec.omega_B_max;
    double omega_B_target = problem->omega_B_initial;

    if (omega_B_target < omega_low) omega_B_target = omega_low;
    if (omega_B_target > omega_high) omega_B_target = omega_high;

    /* Estimate phase lag of plant at crossover candidate */
    TransferFunction *G = problem->G;
    FrequencyResponse G_at_wc = tf_evaluate(G, omega_B_target);
    double plant_phase = G_at_wc.phase_deg;

    /* Required phase boost: to achieve PM_min,
     * φ_boost = PM_min - (180 + plant_phase) [at ω_c]
     * But plant phase is negative, so:
     * φ_boost = PM_min - 180 - plant_phase = PM_min - 180 + |plant_phase|
     *
     * More directly: desired total phase = -180 + PM_min
     * Current phase = plant_phase (negative)
     * Need to add: (-180 + PM_min) - plant_phase
     */
    double needed_phase = (-180.0 + problem->spec.phase_margin_min) - plant_phase;
    if (needed_phase < 0.0) needed_phase = 0.0;
    if (needed_phase > 55.0) needed_phase = 55.0; /* max practical from single lead */

    /* Design lead compensator */
    double phi_rad = needed_phase * M_PI / 180.0;
    double alpha = (1.0 - sin(phi_rad)) / (1.0 + sin(phi_rad));
    if (alpha < 0.05) alpha = 0.05;
    if (alpha > 0.95) alpha = 0.95;

    /* Place maximum phase at target crossover */
    double tau = 1.0 / (omega_B_target * sqrt(alpha));

    /* Adjust gain for unity loop at crossover:
     * |G(jω_c)| · |C(jω_c)| = 1
     * |C(jω_c)| = k · |(jω_c·τ+1)/(jω_c·ατ+1)|
     *            = k · √(ω_c²τ²+1) / √(ω_c²α²τ²+1)
     *            = k · √(1/α + 1) / √(α + 1)  [at ω_c = 1/(τ√α)]
     *            = k/√α
     */
    double plant_mag = G_at_wc.magnitude;
    if (plant_mag < 1e-10) plant_mag = 1e-10;
    double k = 1.0 / (plant_mag / sqrt(alpha));

    result.C_opt = tf_create_lead(k, tau, alpha);

    /* Evaluate result */
    TransferFunction *L = tf_series(G, result.C_opt);
    if (L) {
        BandwidthResult bw_res;
        bandwidth_result_compute(L, omega_low * 0.1, omega_high * 10, 1e-6, &bw_res);
        result.omega_B_opt = bw_res.omega_B;
        result.phase_margin = bw_res.phase_margin;
        result.gain_margin = bw_res.gain_margin;
        result.Ms_opt = bw_res.Ms;
        result.Mt_opt = bw_res.Mt;
        result.converged = (bw_res.phase_margin >= problem->spec.phase_margin_min);
        result.feasible = result.converged;
        tf_free(L);
    }

    result.iterations = 1;
    return result;
}

/* ===================================================================
 * L5: Lead-Lag Compensator Optimization
 *
 * Lead-lag: C(s) = k · (τ_l·s+1)/(ατ_l·s+1) · (βτ_g·s+1)/(τ_g·s+1)
 *   where α < 1 (lead) and β > 1 (lag)
 *
 * The lead term boosts phase at crossover (extends bandwidth).
 * The lag term boosts low-frequency gain without affecting phase
 * margin (pole and zero placed well below crossover).
 * =================================================================== */

BwOptimResult bandwidth_optimize_lead_lag(const BwOptimProblem *problem)
{
    BwOptimResult result;
    memset(&result, 0, sizeof(result));

    if (!problem || !problem->G) return result;

    /* Get lead result first */
    result = bandwidth_optimize_lead(problem);

    /* Add lag compensator:
     * Place lag zero at ω_B/10, pole at ω_B/(10·β)
     * This gives low-frequency boost of β without affecting PM significantly.
     */
    if (result.C_opt && result.omega_B_opt > 0) {
        double beta = 10.0; /* typical lag ratio */
        double tau_g = 10.0 / result.omega_B_opt; /* zero at ω_B/10 */
        TransferFunction *lag = tf_create_lag(1.0, tau_g, beta);
        TransferFunction *combined = tf_series(result.C_opt, lag);
        tf_free(result.C_opt);
        tf_free(lag);
        result.C_opt = combined;
    }

    return result;
}

/* ===================================================================
 * L5: IMC-Based Bandwidth Design
 *
 * Internal Model Control (Morari & Zafiriou, 1989):
 *
 * For a stable plant G(s):
 *   1. Factor: G = G_+ · G_-
 *      G_+: all-pass factor containing RHP zeros and delays
 *      G_-: minimum-phase factor (all poles/zeros in LHP)
 *   2. IMC controller: Q = G_-^{-1} · F
 *      F(s) = 1/(λs+1)^n  (low-pass filter)
 *   3. Classical feedback: C = Q / (1 - G·Q)
 *
 * The filter time constant λ sets the closed-loop bandwidth:
 *   ω_B ≈ 1/λ
 * =================================================================== */

double bandwidth_imc_design(
    const TransferFunction *G,
    double lambda,
    int n_filter,
    TransferFunction **C_out)
{
    if (!G || lambda <= 0.0 || !C_out) return -1.0;
    if (!G->is_stable) return -2.0; /* IMC requires stable plant */

    /* For a first-order plant G = k/(τs+1):
     *   G_- = k/(τs+1), G_+ = 1  (no RHP zeros or delays)
     *   Q = G_-^{-1} · F = (τs+1)/k · 1/(λs+1)^n
     *   C = Q/(1-GQ) = (τs+1)/(k·λs)  for n=1 (PI controller!)
     *
     * For general case, we approximate:
     *   Q = (1/G) · 1/(λs+1)^n  →  proper if n ≥ rel_degree(G)
     *   C = Q/(1-GQ) = 1/(G·λs)  simplified
     */

    int rel_deg = G->num_poles - G->num_zeros;
    if (n_filter < rel_deg) n_filter = rel_deg;
    if (n_filter < 1) n_filter = 1;

    /* Construct filter: F(s) = 1/(λs+1)^n */
    /* For n=1: single pole at s = -1/λ */
    /* For n=2: double pole, etc. */
    double *filter_poles = (double *)calloc(n_filter, sizeof(double));
    if (!filter_poles) return -1.0;
    for (int i = 0; i < n_filter; i++) {
        filter_poles[i] = -1.0 / lambda;
    }

    /* Simplified IMC controller for bandwidth estimation:
     * For unity-gain stable plant G(0)=1, C ≈ 1/(λs)
     * For general plant: C = G^{-1} · 1/(λs) (simplified, band-limited)
     */
    double dc_gain = tf_dc_gain(G);
    if (fabs(dc_gain) < 1e-10) {
        free(filter_poles);
        return -3.0;
    }

    /* Construct approximate classical controller:
     * C ≈ (1/G(0)) · (1/λs) = integral controller with gain 1/(G(0)·λ)
     * This gives ω_B ≈ 1/λ for unity-gain plants. */
    double ki = 1.0 / (dc_gain * lambda);

    /* PI controller: C(s) = Kp + Ki/s */
    /* For FOPDT:  C(s) = (τ/(k·(λ+θ))) · (1 + 1/(τs)) */
    PIDParams pid;
    memset(&pid, 0, sizeof(pid));
    pid.Kp = ki * 0.1;  /* rough estimate */
    pid.Ki = ki;
    pid.Kd = 0.0;

    *C_out = pid_to_transfer_function(&pid);

    free(filter_poles);
    return 1.0 / lambda;
}

BwOptimResult bandwidth_imc_optimize(const BwOptimProblem *problem)
{
    BwOptimResult result;
    memset(&result, 0, sizeof(result));

    if (!problem || !problem->G) return result;

    /* Bisection on λ to find minimum (max bandwidth) satisfying constraints */
    double lambda_low  = 1.0 / problem->spec.omega_B_max;
    double lambda_high = 1.0 / problem->spec.omega_B_min;
    if (lambda_low < 1e-6) lambda_low = 1e-6;
    if (lambda_high > 100.0) lambda_high = 100.0;

    for (int iter = 0; iter < 30; iter++) {
        double lambda_mid = (lambda_low + lambda_high) / 2.0;
        TransferFunction *C = NULL;
        double bw = bandwidth_imc_design(problem->G, lambda_mid, 1, &C);

        if (bw > 0 && C) {
            TransferFunction *L = tf_series(problem->G, C);
            if (L) {
                double pm = phase_margin_at_crossover(L, bw);
                tf_free(L);
                if (pm >= problem->spec.phase_margin_min) {
                    lambda_high = lambda_mid; /* can go faster */
                    if (result.C_opt) tf_free(result.C_opt);
                    result.C_opt = C;
                    result.omega_B_opt = bw;
                    result.phase_margin = pm;
                } else {
                    lambda_low = lambda_mid; /* need slower */
                    tf_free(C);
                }
            } else {
                tf_free(C);
                lambda_low = lambda_mid;
            }
        } else {
            lambda_low = lambda_mid;
        }

        if ((lambda_high - lambda_low) < problem->tol * 100) break;
        result.iterations++;
    }

    result.converged = (result.C_opt != NULL);
    result.feasible = result.converged;
    return result;
}

/* ===================================================================
 * L8: H-infinity Loop Shape Design (Simplified)
 *
 * Glover-McFarlane Loop Shaping Design Procedure (LSDP):
 *   1. Shape plant: G_s = W_2 · G · W_1
 *   2. Compute robust stability margin ε_max
 *   3. Synthesize stabilizing H∞ controller
 *   4. Final controller: C = W_1 · K_∞ · W_2
 *
 * This is a simplified SISO implementation using algebraic
 * approximations rather than full Riccati solutions.
 * =================================================================== */

int hinf_loop_shape_design(
    const TransferFunction *G,
    const HinfWeights *weights,
    double *epsilon_out,
    TransferFunction **C_out)
{
    if (!G || !weights || !C_out) return -1;

    /* Simplified LSDP:
     *
     * Step 1: Shape plant with W1 (pre-compensator) and W2 (post-compensator).
     * For SISO, we use W1 only (pre-compensation):
     *   W1(s) = k · (s + ω_B/A) / (s + ω_B·A)  [approximately]
     * This boosts low-frequency gain and sets the bandwidth.
     *
     * Step 2: Compute the normalized coprime factor stability margin.
     * ε_max = 1/√(1 + λ_max(XZ)) where X, Z are solutions to
     * Riccati equations. Simplified:
     *   ε_max ≈ 1/||G_s||_H  [approximation]
     *
     * Step 3: For ε < ε_max, the central H∞ controller is given by
     * a state-space formula. Simplified SISO version:
     *   K_∞ = [A - LC - YC^TC, L; C, 0]
     * where L = YC^T, Y solves ARE.
     *
     * Simplified design: use a PI controller tuned for bandwidth.
     */

    double omega_B = weights->omega_B;
    (void)weights->Ms; /* Ms used in full Riccati formulation */

    /* Design W1 to shape the loop:
     * At low frequencies: |W1| large for performance
     * At high frequencies: |W1| rolls off for robustness */
    /* Simplified: W1(s) ≈ (s/Ms + ω_B) / (s + ω_B·A) */
    /* For bandwidth-dominated design, use a simple integrator+lead */

    /* Compute ε_max approximation:
     * For a normalized coprime factor design, ε_max is related to
     * the Hankel norm of the shaped plant.
     * Simplified: ε_max ≈ 0.3 to 0.5 for well-conditioned plants.
     */
    double epsilon = 0.4;
    if (epsilon_out) *epsilon_out = epsilon;

    /* Design central controller using simplified formula:
     * For a well-shaped plant, the H∞ controller is approximately
     * a PI controller with parameters set by ω_B and Ms.
     */
    double kp = omega_B * 0.5;
    double ki = omega_B * kp * 0.2;

    PIDParams pid;
    memset(&pid, 0, sizeof(pid));
    pid.Kp = kp;
    pid.Ki = ki;
    pid.Kd = 0.0;
    pid.N  = omega_B * 10.0;

    *C_out = pid_to_transfer_function(&pid);
    return 0;
}

/* ===================================================================
 * L5: PID Tuning Methods
 * =================================================================== */

TransferFunction *pid_to_transfer_function(const PIDParams *pid)
{
    if (!pid) return NULL;

    /* C(s) = Kp + Ki/s + Kd·s/(1 + s/N)
     *
     * Convert to pole-zero-gain form:
     *   C(s) = (Kp·s + Ki)·(1 + s/N) + Kd·s² / (s·(1 + s/N))
     *
     * Numerator: (Kp·s + Ki)(s/N + 1) + Kd·s²
     *   = (Kp/N + Kd)·s² + (Kp + Ki/N)·s + Ki
     *
     * Denominator: s·(s/N + 1) = s²/N + s
     * Pole at 0, pole at -N
     */

    double a = pid->Kp / pid->N + pid->Kd;
    double b = pid->Kp + pid->Ki / pid->N;
    double c = pid->Ki;

    /* Solve quadratic: a·s² + b·s + c = 0 */
    double z1, z2;
    int nz = 0;
    if (fabs(a) < 1e-15) {
        if (fabs(b) > 1e-15) {
            z1 = -c / b;
            nz = 1;
        }
    } else {
        nz = poly_quadratic_roots(a, b, c, &z1, &z2);
    }

    /* Denominator poles: s = 0, s = -N */
    double poles[] = {0.0, -pid->N};

    TransferFunction *tf;
    if (nz == 2) {
        double zeros[] = {z1, z2};
        tf = tf_create(zeros, 2, poles, 2, a * pid->N);
    } else if (nz == 1) {
        double zeros[] = {z1};
        tf = tf_create(zeros, 1, poles, 2, b * pid->N);
    } else {
        tf = tf_create(NULL, 0, poles, 2, c * pid->N);
    }

    return tf;
}

PIDParams pid_lambda_tune_fopdt(
    double k, double tau, double theta,
    double lambda_target)
{
    PIDParams pid;
    memset(&pid, 0, sizeof(pid));

    if (k <= 0.0 || tau <= 0.0 || lambda_target <= 0.0) return pid;

    /* Lambda tuning (Dahlin/Chien-Fruehauf, 1990):
     * For FOPDT: G(s) = k·e^{-θs} / (τs + 1)
     *
     * PI form: C(s) = Kp·(1 + 1/(τ_I·s))
     *
     * Kp = τ / (k·(λ + θ))
     * τ_I = τ  (integral time = plant time constant)
     *
     * The closed-loop time constant is λ (approximately).
     * Bandwidth ω_B ≈ 1/λ.
     */
    pid.Kp = tau / (k * (lambda_target + theta));
    pid.Ki = pid.Kp / tau;
    pid.Kd = 0.0;
    pid.N  = 10.0 / tau;

    return pid;
}

PIDParams pid_simc_tune(
    double k, double tau, double theta,
    double omega_B_target)
{
    PIDParams pid;
    memset(&pid, 0, sizeof(pid));

    if (k <= 0.0 || tau <= 0.0 || omega_B_target <= 0.0) return pid;

    /* SIMC tuning (Skogestad, 2003):
     *
     * Desired closed-loop time constant: τ_c ≈ 1/ω_B
     *
     * PI settings:
     *   Kp = τ / (k·(τ_c + θ))
     *   τ_I = min(τ, 4·(τ_c + θ))
     */

    double tau_c = 1.0 / omega_B_target;
    pid.Kp = tau / (k * (tau_c + theta));
    double tau_I = tau;
    if (4.0 * (tau_c + theta) < tau) tau_I = 4.0 * (tau_c + theta);
    pid.Ki = pid.Kp / tau_I;
    pid.Kd = 0.0;
    pid.N  = 10.0 / (tau_c + theta);

    return pid;
}

PIDParams pid_amigo_tune(
    double k, double tau, double theta)
{
    PIDParams pid;
    memset(&pid, 0, sizeof(pid));

    if (k <= 0.0 || tau <= 0.0) return pid;

    /* AMIGO tuning (Astrom & Hagglund, 2004):
     * Designed for robustness: M_s ≤ 1.4
     *
     * Relative dead time: τ_d = θ / (θ + τ)
     *
     * PI controller:
     *   Kp = (0.3·τ_d + 0.05)·τ / (k·θ)   [if θ > 0]
     *   Ki = Kp / ((0.2·τ_d² + 0.2·τ_d + 0.01)·θ)
     *
     * If θ ≈ 0 (delay-free), use simple tuning.
     */

    double tau_d = theta / (theta + tau);
    if (tau_d < 0.01) tau_d = 0.01;
    if (tau_d > 0.99) tau_d = 0.99;

    if (theta < 1e-6) {
        /* No delay: simple proportional control */
        pid.Kp = tau / (k * 0.1);
    } else {
        pid.Kp = (0.3 * tau_d + 0.05) * tau / (k * theta);
    }

    double Ti = (0.2 * tau_d * tau_d + 0.2 * tau_d + 0.01) * theta;
    if (Ti < 1e-6) Ti = theta;
    pid.Ki = pid.Kp / Ti;
    pid.Kd = 0.0;
    pid.N  = 10.0;

    return pid;
}

double pid_bandwidth_estimate(
    const PIDParams *pid,
    const TransferFunction *G)
{
    if (!pid || !G) return -1.0;

    TransferFunction *C = pid_to_transfer_function(pid);
    if (!C) return -1.0;

    TransferFunction *L = tf_series(G, C);
    if (!L) { tf_free(C); return -1.0; }

    double omega_B = bandwidth_from_loop_tf(L, 0.01, 1000.0, 1e-6, NULL);

    tf_free(L);
    tf_free(C);
    return omega_B;
}

int pid_bandwidth_result(
    const TransferFunction *G,
    const PIDParams *pid,
    BandwidthResult *result)
{
    if (!G || !pid || !result) return -1;

    TransferFunction *C = pid_to_transfer_function(pid);
    if (!C) return -1;

    TransferFunction *L = tf_series(G, C);
    if (!L) { tf_free(C); return -1; }

    int ok = bandwidth_result_compute(L, 0.001, 10000.0, 1e-6, result);
    result->is_stable = (result->phase_margin > 1.0);

    tf_free(L);
    tf_free(C);
    return ok;
}

/* ===================================================================
 * L5: Iterative Bandwidth Refinement
 * =================================================================== */

BwOptimResult bandwidth_iterative_refine(
    const BwOptimProblem *problem,
    const TransferFunction *C_initial)
{
    BwOptimResult result;
    memset(&result, 0, sizeof(result));

    if (!problem || !problem->G) return result;

    /* Start with initial compensator or design a new one */
    TransferFunction *C = C_initial ? tf_clone(C_initial) : NULL;
    if (!C) {
        BwOptimResult lead_result = bandwidth_optimize_lead(problem);
        C = lead_result.C_opt;
        lead_result.C_opt = NULL;
        bw_optim_result_free(&lead_result);
    }

    if (!C) return result;

    /* Iterative refinement loop */
    double best_bw = 0.0;
    TransferFunction *best_C = tf_clone(C);

    for (int iter = 0; iter < problem->max_iters; iter++) {
        TransferFunction *L = tf_series(problem->G, C);
        if (!L) break;

        BandwidthResult bw_res;
        bandwidth_result_compute(L, problem->spec.omega_B_min * 0.1,
                                  problem->spec.omega_B_max * 10, 1e-6, &bw_res);

        /* Check constraints */
        int pm_ok = (bw_res.phase_margin >= problem->spec.phase_margin_min ||
                     !problem->constrain_phase_margin);
        int ms_ok = (bw_res.Ms <= problem->spec.Ms_max ||
                     !problem->constrain_Ms);

        if (pm_ok && ms_ok && bw_res.omega_B > best_bw) {
            best_bw = bw_res.omega_B;
            tf_free(best_C);
            best_C = tf_clone(C);
            result.history[result.history_len % 20] = best_bw;
            result.history_len++;
        }

        /* Adjust compensator */
        if (!pm_ok) {
            /* Need more phase: add lead or adjust α */
            double current_pm = bw_res.phase_margin;
            double needed = problem->spec.phase_margin_min - current_pm;
            if (needed > 0) {
                /* Increase phase boost by reducing α */
                /* For lead: reduce α → more phase but less magnitude boost */
            }
        }

        if (!ms_ok) {
            /* Reduce gain or bandwidth */
            C->gain *= 0.8;
        }

        /* Try to increase bandwidth */
        if (pm_ok && ms_ok && bw_res.omega_B < problem->spec.omega_B_target) {
            C->gain *= 1.1;
        }

        tf_free(L);

        /* Check convergence */
        if (fabs(bw_res.omega_B - best_bw) < problem->tol && iter > 3) {
            result.converged = 1;
            break;
        }

        result.iterations++;
    }

    result.C_opt = best_C;
    result.omega_B_opt = best_bw;
    result.feasible = (best_bw >= problem->spec.omega_B_min);
    tf_free(C);

    return result;
}

/* ===================================================================
 * L5: Grid Search Optimization
 * =================================================================== */

BwOptimResult bandwidth_grid_search(
    const BwOptimProblem *problem,
    const double *param_ranges,
    int num_params,
    const int *num_grid_points)
{
    BwOptimResult result;
    memset(&result, 0, sizeof(result));

    if (!problem || !problem->G || !param_ranges || num_params < 1 || !num_grid_points) {
        return result;
    }

    /* For 2-parameter lead compensator (τ, α):
     * param_ranges = [τ_min, τ_max, α_min, α_max]
     * num_params = 2
     * num_grid_points = [n_tau, n_alpha]
     *
     * Grid search: evaluate each combination, select best feasible.
     */

    double best_bw = 0.0;

    if (num_params == 2) {
        double tau_min = param_ranges[0], tau_max = param_ranges[1];
        double alpha_min = param_ranges[2], alpha_max = param_ranges[3];
        int n_tau = num_grid_points[0], n_alpha = num_grid_points[1];

        for (int i = 0; i < n_tau; i++) {
            double tau = tau_min + (tau_max - tau_min) * (double)i / (double)(n_tau - 1);
            for (int j = 0; j < n_alpha; j++) {
                double alpha = alpha_min + (alpha_max - alpha_min) * (double)j / (double)(n_alpha - 1);

                TransferFunction *C = tf_create_lead(1.0, tau, alpha);
                if (!C) continue;

                TransferFunction *L = tf_series(problem->G, C);
                if (!L) { tf_free(C); continue; }

                BandwidthResult bw_res;
                bandwidth_result_compute(L, 0.01, 1000.0, 1e-6, &bw_res);

                int pm_ok = (bw_res.phase_margin >= problem->spec.phase_margin_min ||
                             !problem->constrain_phase_margin);
                int ms_ok = (bw_res.Ms <= problem->spec.Ms_max ||
                             !problem->constrain_Ms);

                if (pm_ok && ms_ok && bw_res.omega_B > best_bw) {
                    best_bw = bw_res.omega_B;
                    if (result.C_opt) tf_free(result.C_opt);
                    result.C_opt = tf_clone(C);
                    result.omega_B_opt = best_bw;
                    result.phase_margin = bw_res.phase_margin;
                    result.Ms_opt = bw_res.Ms;
                }

                tf_free(L);
                tf_free(C);
                result.iterations++;
            }
        }
    }

    result.converged = (result.C_opt != NULL);
    result.feasible = result.converged;
    return result;
}

/* ===================================================================
 * L8: Robust Bandwidth Optimization
 * =================================================================== */

double robust_bandwidth_limit(
    const TransferFunction *G,
    const TransferFunction *W_u)
{
    if (!G || !W_u) return 1e10;

    /* Robust stability condition: ||W_u·T||_∞ < 1
     * This means: |T(jω)| < 1/|W_u(jω)| for all ω
     *
     * The bandwidth is limited by the frequency where
     * |W_u(jω)| crosses 1 (uncertainty becomes significant).
     */
    double limit = -1.0;

    for (int i = 0; i < 500; i++) {
        double omega = 0.01 * pow(1000.0, (double)i / 499.0);
        double wu_mag = tf_magnitude(W_u, omega);
        if (wu_mag >= 1.0 && limit < 0.0) {
            limit = omega;
            break;
        }
    }

    return limit > 0 ? limit : 1e10;
}

BwOptimResult bandwidth_mu_synthesis_lite(
    const BwOptimProblem *problem,
    const TransferFunction **W_uncertainty,
    int num_uncertainty_blocks)
{
    BwOptimResult result;
    memset(&result, 0, sizeof(result));

    if (!problem || !problem->G) return result;

    /* Simplified μ-synthesis:
     * For each uncertainty block, the robust stability condition
     * gives a bandwidth constraint.
     *
     * μ(M) < 1 for all ω, where M is the closed-loop with
     * uncertainty pulled out.
     *
     * For multiplicative uncertainty W_u·Δ with ||Δ||_∞ ≤ 1:
     *   Robust stability: ||W_u·T||_∞ < 1
     *
     * Take the most restrictive bound across all uncertainty blocks.
     */
    double max_allowed_bw = 1e10;

    for (int k = 0; k < num_uncertainty_blocks; k++) {
        double limit = robust_bandwidth_limit(problem->G, W_uncertainty[k]);
        if (limit < max_allowed_bw) max_allowed_bw = limit;
    }

    /* Design with the most restrictive bandwidth bound */
    BwOptimProblem constrained_problem = *problem;
    if (max_allowed_bw < constrained_problem.spec.omega_B_max) {
        constrained_problem.spec.omega_B_max = max_allowed_bw * 0.9;
    }

    result = bandwidth_optimize_lead(&constrained_problem);
    return result;
}

/* ===================================================================
 * Utility Functions
 * =================================================================== */

void bw_optim_result_free(BwOptimResult *result)
{
    if (!result) return;
    if (result->C_opt) {
        tf_free(result->C_opt);
        result->C_opt = NULL;
    }
}

void bw_optim_result_print(const BwOptimResult *result)
{
    if (!result) { printf("BwOptimResult: NULL\n"); return; }

    printf("=== Bandwidth Optimization Result ===\n");
    printf("Converged: %s\n", result->converged ? "YES" : "NO");
    printf("Feasible:  %s\n", result->feasible ? "YES" : "NO");
    if (result->converged) {
        printf("Optimal bandwidth: %.4g rad/s (%.4g Hz)\n",
               result->omega_B_opt, result->omega_B_opt / (2.0 * M_PI));
        printf("Phase margin: %.1f deg\n", result->phase_margin);
        printf("Gain margin:  %.1f dB\n", result->gain_margin);
        printf("Ms peak:      %.3f\n", result->Ms_opt);
        printf("Mt peak:      %.3f\n", result->Mt_opt);
        printf("Iterations:   %d\n", result->iterations);
        if (result->C_opt) {
            printf("Optimal compensator: ");
            tf_print(result->C_opt);
        }
    }
    printf("=====================================\n");
}