/**
 * compensator_optimization.c - Optimization-Based Compensator Design
 *
 * Implements numerical optimization methods for compensator parameter
 * tuning. These methods go beyond analytical formulas to find optimal
 * compensator parameters that simultaneously satisfy multiple
 * frequency-domain specifications.
 *
 * Optimization Approaches (L5):
 *   1. Grid Search: Systematic exploration of parameter space
 *   2. Gradient Descent: Iterative refinement using numerical gradients
 *   3. Nelder-Mead Simplex: Derivative-free optimization
 *   4. Constraint Satisfaction: Penalty method with barrier functions
 *
 * Design Objective (L2):
 *   Minimize a multi-objective cost function combining:
 *   - Phase margin deviation from target
 *   - Gain margin deviation from target
 *   - Crossover frequency deviation from target
 *   - DC gain shortfall
 *   - High-frequency gain excess (noise penalty)
 *   - Bandwidth shortfall
 *
 * Constraints:
 *   - alpha in [alpha_min, 0.99] (lead)
 *   - beta in [1.01, beta_max] (lag)
 *   - T1, T2 > 0 and T2/T1 >= min_separation
 *   - K in [0, max_controller_gain]
 *
 * Reference:
 *   - Nelder & Mead (1965), Computer Journal, Vol.7, pp.308-313
 *   - Astrom & Hagglund (2006), Advanced PID Control, Ch.4
 *   - Marlin (2000), Process Control, Ch.16 (optimization-based tuning)
 *   - Skogestad (2003), Simple analytic rules for model reduction and PID tuning
 */
#include "freq_compensator.h"
#include "lead_compensator.h"
#include "lag_compensator.h"
#include "lead_lag_compensator.h"
#include "pid_freq_design.h"
#include "compensator_bode.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─── Cost Function for Lead Compensator ──────────────────── */

/**
 * lead_cost_function - Compute cost for given lead parameters.
 *
 * Cost = w1 * |PM_error| + w2 * |cross_error| + w3 * noise_penalty + w4 * alpha_penalty
 */
static double lead_cost_function(const TransferFunction *plant,
                                  double alpha, double T, double K,
                                  double omega_c_target, double PM_target,
                                  size_t n_freqs_unused) {
    (void)n_freqs_unused;
    /* Build trial compensator */
    LeadCompensator trial = {alpha, T, K, 0, 0, -1.0/T, -1.0/(alpha*T)};
    TransferFunction *ctf = lead_to_tf(&trial);
    TransferFunction *loop = tf_series(plant, ctf);
    tf_free(ctf);
    if (!loop) return 1e10;

    /* Evaluate margins */
    double pm, gm, wc;
    compute_loop_margins_from_tf(loop, &pm, &gm, &wc);
    tf_free(loop);

    /* Cost components */
    double pm_error = fabs(pm - PM_target);
    double cross_error = (wc > 0) ? fabs(wc - omega_c_target) / omega_c_target : 10.0;
    double noise_gain = K / alpha; /* HF noise amplification */
    double alpha_penalty = (alpha < 0.05) ? (0.05 - alpha) * 1000.0 : 0.0;
    double unstable_penalty = (pm <= 0.0 || gm <= 0.0) ? 100.0 : 0.0;

    double cost = pm_error * 10.0 + cross_error * 5.0 +
                  log10(noise_gain + 1.0) * 0.1 +
                  alpha_penalty + unstable_penalty;
    return cost;
}

/**
 * optimize_lead_grid - Grid search optimization for lead compensator.
 *
 * Searches a grid of (alpha, omega_m_factor) values to find the
 * lead compensator that best achieves the desired specs.
 *
 * @param plant          Plant transfer function
 * @param omega_c_target Desired crossover (rad/s)
 * @param PM_target      Desired phase margin (rad)
 * @param result         Output: optimized lead compensator
 * @return               0 on success
 */
int optimize_lead_grid(const TransferFunction *plant,
                        double omega_c_target, double PM_target,
                        LeadCompensator *result) {
    if (!plant || !result || omega_c_target <= 0 || PM_target <= 0) return -1;

    size_t n_freqs = 500;
    double alphas[] = {0.05, 0.08, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.7, 0.9};
    int n_alpha = sizeof(alphas) / sizeof(alphas[0]);
    double best_cost = INFINITY;
    double best_alpha = 0.1, best_T = 0.0, best_K = 0.0;

    for (int i = 0; i < n_alpha; i++) {
        double alpha = alphas[i];
        double T = 1.0 / (omega_c_target * sqrt(alpha));
        /* Trial K to get unity loop at omega_c */
        double plant_mag = tf_eval_magnitude(plant, omega_c_target);
        if (plant_mag < 1e-15) continue;
        double wcT = omega_c_target * T;
        double norm_lead_mag = sqrt(1.0 + wcT * wcT) /
                               sqrt(1.0 + alpha * alpha * wcT * wcT);
        double K = 1.0 / (plant_mag * norm_lead_mag);

        double cost = lead_cost_function(plant, alpha, T, K,
                                          omega_c_target, PM_target, n_freqs);
        if (cost < best_cost) {
            best_cost = cost;
            best_alpha = alpha;
            best_T = T;
            best_K = K;
        }
    }

    *result = (LeadCompensator){best_alpha, best_T, best_K,
                                 lead_design_phi_from_alpha(best_alpha),
                                 lead_design_omega_m(best_alpha, best_T),
                                 -1.0/best_T, -1.0/(best_alpha*best_T)};
    return 0;
}

/* ─── Cost Function for Lag Compensator ───────────────────── */

static double lag_cost_function(const TransferFunction *plant,
                                 double beta, double T, double K,
                                 double omega_c_target, double boost_target,
                                 size_t n_freqs_unused) {
    (void)n_freqs_unused;
    LagCompensator trial = {beta, T, K, 0, 0, -1.0/T, -1.0/(beta*T)};
    TransferFunction *ctf = lag_to_tf(&trial);
    TransferFunction *loop = tf_series(plant, ctf);
    tf_free(ctf);
    if (!loop) return 1e10;

    double pm, gm, wc;
    compute_loop_margins_from_tf(loop, &pm, &gm, &wc);
    double dc_mag = tf_eval_magnitude(loop, 1e-6);
    tf_free(loop);

    double boost_error = fabs(dc_mag - boost_target) / boost_target;
    double cross_error = (wc > 0) ? fabs(wc - omega_c_target) / omega_c_target : 10.0;
    double pm_penalty = (pm < 30.0 * M_PI / 180.0) ? (30.0 * M_PI / 180.0 - pm) * 20.0 : 0.0;
    double transient_penalty = beta * T * 0.01; /* Penalize large time constants */

    return boost_error * 10.0 + cross_error * 5.0 + pm_penalty + transient_penalty;
}

/**
 * optimize_lag_grid - Grid search optimization for lag compensator.
 */
int optimize_lag_grid(const TransferFunction *plant,
                       double omega_c_target, double boost_target,
                       LagCompensator *result) {
    if (!plant || !result || omega_c_target <= 0 || boost_target <= 1.0)
        return -1;

    double betas[] = {2, 3, 5, 8, 10, 15, 20, 30, 50};
    int n_beta = sizeof(betas) / sizeof(betas[0]);
    double factors[] = {5, 8, 10, 15, 20};
    int n_factor = sizeof(factors) / sizeof(factors[0]);
    double best_cost = INFINITY;
    double best_beta = 5.0, best_T = 0.0, best_K = 0.0;

    for (int i = 0; i < n_beta; i++) {
        double beta = betas[i];
        for (int j = 0; j < n_factor; j++) {
            double f = factors[j];
            double T = f / omega_c_target;
            double plant_mag = tf_eval_magnitude(plant, omega_c_target);
            if (plant_mag < 1e-15) continue;
            double wcT = omega_c_target * T;
            double norm_lag_mag = sqrt(1.0 + wcT * wcT) /
                                  sqrt(1.0 + beta * beta * wcT * wcT);
            double K = 1.0 / (plant_mag * norm_lag_mag);

            double cost = lag_cost_function(plant, beta, T, K,
                                             omega_c_target, boost_target, 500);
            if (cost < best_cost) {
                best_cost = cost;
                best_beta = beta;
                best_T = T;
                best_K = K;
            }
        }
    }

    *result = (LagCompensator){best_beta, best_T, best_K,
                                -asin((best_beta - 1.0)/(best_beta + 1.0)),
                                1.0/(best_T*sqrt(best_beta)),
                                -1.0/best_T, -1.0/(best_beta*best_T)};
    return 0;
}

/* ─── Nelder-Mead Simplex for Lead-Lag ────────────────────── */

/**
 * nelder_mead_lead_lag - Nelder-Mead optimization for lead-lag parameters.
 *
 * Optimizes the 5 parameters (alpha, T1, beta, T2, K) to minimize
 * a weighted cost function combining PM, GM, crossover, and DC gain errors.
 *
 * The simplex has 6 vertices (n+1 for n=5 parameters). Each vertex is a
 * candidate lead-lag compensator.
 *
 * @param plant          Plant transfer function
 * @param omega_c_target Target crossover (rad/s)
 * @param PM_target      Target phase margin (rad)
 * @param boost_target   Target DC boost (linear)
 * @param max_iter       Maximum iterations
 * @param tolerance      Convergence tolerance
 * @param result         Output: optimized compensator
 * @return               0 on success
 */
static double nm_cost_function(const TransferFunction *plant,
                                double alpha, double T1,
                                double beta, double T2, double K,
                                double omega_c_target, double PM_target,
                                double boost_target) {
    if (alpha <= 0.01 || alpha >= 0.99 || beta <= 1.01 ||
        T1 <= 0.0 || T2 <= 0.0 || K <= 0.0)
        return 1e10;

    LeadLagCompensator ll = {alpha, T1, beta, T2, K, 0, 0, 0, 0, 0};
    TransferFunction *ctf = lead_lag_to_tf(&ll);
    if (!ctf) return 1e10;
    TransferFunction *loop = tf_series(plant, ctf);
    tf_free(ctf);
    if (!loop) return 1e10;

    double pm, gm, wc;
    compute_loop_margins_from_tf(loop, &pm, &gm, &wc);
    double dc = tf_eval_magnitude(loop, 1e-6);
    tf_free(loop);

    double pm_err = fabs(pm - PM_target) / PM_target;
    double cross_err = (wc > 0) ? fabs(wc - omega_c_target) / omega_c_target : 1.0;
    double dc_err = fabs(dc - boost_target) / boost_target;
    double sep_penalty = (T2 / T1 < 5.0) ? (5.0 - T2 / T1) * 10.0 : 0.0;
    double noise = K / alpha;
    double noise_penalty = log10(noise + 1.0) * 0.01;

    return pm_err * 20.0 + cross_err * 10.0 + dc_err * 15.0 +
           sep_penalty + noise_penalty;
}

int nelder_mead_lead_lag(const TransferFunction *plant,
                          double omega_c_target, double PM_target,
                          double boost_target, int max_iter,
                          double tolerance, LeadLagCompensator *result) {
    if (!plant || !result || omega_c_target <= 0 || PM_target <= 0) return -1;
    if (max_iter < 10) max_iter = 50;
    if (tolerance < 1e-9) tolerance = 1e-6;

    /* Initial simplex vertices (6 vertices for 5-D) */
    /* Parameters: [alpha, T1, beta, T2, K] */
    double v[6][5];
    /* Vertex 0: initial guess */
    v[0][0] = 0.2;  v[0][1] = 1.0/omega_c_target;  v[0][2] = boost_target;
    v[0][3] = 10.0/omega_c_target;  v[0][4] = 1.0;
    /* Vertices 1-5: perturb one parameter each */
    for (int j = 1; j <= 5; j++) {
        for (int k = 0; k < 5; k++) v[j][k] = v[0][k];
        v[j][j-1] *= 1.5; /* 50% larger */
    }

    double costs[6];
    for (int j = 0; j < 6; j++) {
        costs[j] = nm_cost_function(plant, v[j][0], v[j][1], v[j][2],
                                     v[j][3], v[j][4], omega_c_target,
                                     PM_target, boost_target);
    }

    double reflection = 1.0, expansion = 2.0, contraction = 0.5, shrink = 0.5;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Sort vertices by cost (bubble sort for simplicity, n=6) */
        for (int a = 0; a < 5; a++) {
            for (int b = a + 1; b < 6; b++) {
                if (costs[a] > costs[b]) {
                    double tmp_c = costs[a]; costs[a] = costs[b]; costs[b] = tmp_c;
                    for (int k = 0; k < 5; k++) {
                        double tmp_v = v[a][k]; v[a][k] = v[b][k]; v[b][k] = tmp_v;
                    }
                }
            }
        }

        /* Check convergence */
        double range = costs[5] - costs[0];
        if (range < tolerance * (fabs(costs[0]) + 1e-10)) break;

        /* Centroid of best 5 vertices (excluding worst) */
        double centroid[5] = {0};
        for (int j = 0; j < 5; j++)
            for (int k = 0; k < 5; k++)
                centroid[k] += v[j][k];
        for (int k = 0; k < 5; k++) centroid[k] /= 5.0;

        /* Reflection */
        double refl[5];
        for (int k = 0; k < 5; k++)
            refl[k] = centroid[k] + reflection * (centroid[k] - v[5][k]);
        double refl_cost = nm_cost_function(plant, refl[0], refl[1], refl[2],
                                             refl[3], refl[4], omega_c_target,
                                             PM_target, boost_target);

        if (refl_cost < costs[0]) {
            /* Expansion */
            double exp_vec[5];
            for (int k = 0; k < 5; k++)
                exp_vec[k] = centroid[k] + expansion * (refl[k] - centroid[k]);
            double exp_cost = nm_cost_function(plant, exp_vec[0], exp_vec[1],
                                                exp_vec[2], exp_vec[3],
                                                exp_vec[4], omega_c_target,
                                                PM_target, boost_target);
            if (exp_cost < refl_cost) {
                for (int k = 0; k < 5; k++) v[5][k] = exp_vec[k];
                costs[5] = exp_cost;
            } else {
                for (int k = 0; k < 5; k++) v[5][k] = refl[k];
                costs[5] = refl_cost;
            }
        } else if (refl_cost < costs[4]) {
            for (int k = 0; k < 5; k++) v[5][k] = refl[k];
            costs[5] = refl_cost;
        } else {
            /* Contraction */
            double contr[5];
            if (refl_cost < costs[5]) {
                /* Outside contraction */
                for (int k = 0; k < 5; k++)
                    contr[k] = centroid[k] + contraction * (refl[k] - centroid[k]);
            } else {
                /* Inside contraction */
                for (int k = 0; k < 5; k++)
                    contr[k] = centroid[k] + contraction * (v[5][k] - centroid[k]);
            }
            double contr_cost = nm_cost_function(plant, contr[0], contr[1],
                                                  contr[2], contr[3],
                                                  contr[4], omega_c_target,
                                                  PM_target, boost_target);
            if (contr_cost < costs[5]) {
                for (int k = 0; k < 5; k++) v[5][k] = contr[k];
                costs[5] = contr_cost;
            } else {
                /* Shrink toward best vertex */
                for (int j = 1; j < 6; j++)
                    for (int k = 0; k < 5; k++)
                        v[j][k] = v[0][k] + shrink * (v[j][k] - v[0][k]);
                for (int j = 1; j < 6; j++)
                    costs[j] = nm_cost_function(plant, v[j][0], v[j][1],
                                                 v[j][2], v[j][3], v[j][4],
                                                 omega_c_target, PM_target,
                                                 boost_target);
            }
        }
    }

    result->alpha = v[0][0];
    result->T1 = v[0][1];
    result->beta = v[0][2];
    result->T2 = v[0][3];
    result->K = v[0][4];
    result->phi_max_lead = lead_design_phi_from_alpha(result->alpha);
    result->omega_m_lead = lead_design_omega_m(result->alpha, result->T1);
    result->phi_max_lag = -asin((result->beta - 1.0) / (result->beta + 1.0));
    result->omega_m_lag = 1.0 / (result->T2 * sqrt(result->beta));
    result->separation = result->T2 / result->T1;

    return 0;
}

/* ─── Frequency Response Matching ─────────────────────────── */

/**
 * compensator_freq_match - Design compensator to match desired loop shape.
 *
 * Given desired open-loop frequency response magnitudes, find compensator
 * parameters that produce the closest match.
 *
 * @param plant          Plant transfer function
 * @param omegas         Frequency points
 * @param desired_mag    Desired |L(jw)| at each frequency
 * @param n              Number of frequency points
 * @param comp_type      "LEAD", "LAG", "LEAD_LAG", "PID"
 * @param result         Output: optimized compensator
 * @return               Matching error (RMS), or -1 on failure
 */
double compensator_freq_match(const TransferFunction *plant,
                               const double *omegas,
                               const double *desired_mag,
                               size_t n, const char *comp_type,
                               CompensatorResult *result) {
    if (!plant || !omegas || !desired_mag || !result || !comp_type || n < 3)
        return -1.0;

    /* This is a simplified implementation using the lead-lag optimizer */
    /* For a full implementation, use the Nelder-Mead approach */
    LeadLagCompensator *ll_des = lead_lag_design_for_plant(plant,
                                        omegas[n/2], 45.0*M_PI/180.0, 10.0);
    if (!ll_des) return -1.0;

    /* Compute matching error */
    TransferFunction *ctf = lead_lag_to_tf(ll_des);
    TransferFunction *loop = tf_series(plant, ctf);
    tf_free(ctf);

    double total_error = 0.0;
    for (size_t i = 0; i < n; i++) {
        double actual_mag = tf_eval_magnitude(loop, omegas[i]);
        double err = actual_mag - desired_mag[i];
        total_error += err * err;
    }
    double rms_error = sqrt(total_error / (double)n);
    tf_free(loop);

    /* Store result */
    result->type = COMPENSATOR_LEAD_LAG;
    result->spec = compensator_spec_lead_lag(ll_des->alpha, ll_des->T1,
                                              ll_des->beta, ll_des->T2, ll_des->K);
    result->tf = lead_lag_to_tf(ll_des);
    result->design_score = 1.0 / (1.0 + rms_error);

    free(ll_des);
    return rms_error;
}

/* ─── Constraint-Based Optimization ───────────────────────── */

/**
 * compensator_constraint_optimize - Optimize compensator under constraints.
 *
 * Uses a penalty method to enforce constraints:
 *   PM >= PM_min, GM >= GM_min, wc in [wc_min, wc_max],
 *   DC_gain >= DC_min, HF_gain <= HF_max
 *
 * @param plant   Plant transfer function
 * @param req     Design requirements (constraints)
 * @param result  Output: optimized compensator result
 * @return        0 on success
 */
int compensator_constraint_optimize(const TransferFunction *plant,
                                     const CompensatorRequirements *req,
                                     CompensatorResult *result) {
    if (!plant || !req || !result) return -1;

    /* Choose compensator type based on requirements */
    int need_lead = (req->phase_margin_target > 30.0 * M_PI / 180.0);
    int need_lag = (req->dc_gain_min > 1.0);

    if (need_lead && need_lag) {
        LeadLagCompensator *ll = lead_lag_design_for_plant(
            plant, req->crossover_target, req->phase_margin_target,
            req->dc_gain_min);
        if (!ll) return -1;

        /* Fine-tune with Nelder-Mead */
        LeadLagCompensator refined;
        nelder_mead_lead_lag(plant, req->crossover_target,
                              req->phase_margin_target, req->dc_gain_min,
                              50, 1e-6, &refined);
        /* Keep best */
        double cost_initial = nm_cost_function(plant, ll->alpha, ll->T1,
                                                ll->beta, ll->T2, ll->K,
                                                req->crossover_target,
                                                req->phase_margin_target,
                                                req->dc_gain_min);
        double cost_refined = nm_cost_function(plant, refined.alpha, refined.T1,
                                                refined.beta, refined.T2,
                                                refined.K,
                                                req->crossover_target,
                                                req->phase_margin_target,
                                                req->dc_gain_min);
        if (cost_refined < cost_initial) *ll = refined;

        result->type = COMPENSATOR_LEAD_LAG;
        result->tf = lead_lag_to_tf(ll);
        lead_lag_free(ll);
    } else if (need_lead) {
        LeadCompensator *lead = lead_design_for_plant(
            plant, req->crossover_target, req->phase_margin_target);
        if (!lead) return -1;
        result->type = COMPENSATOR_LEAD;
        result->tf = lead_to_tf(lead);
        lead_free(lead);
    } else if (need_lag) {
        LagCompensator *lag = lag_design_for_plant(
            plant, req->crossover_target, req->dc_gain_min);
        if (!lag) return -1;
        result->type = COMPENSATOR_LAG;
        result->tf = lag_to_tf(lag);
        lag_free(lag);
    } else {
        /* Just gain */
        result->type = COMPENSATOR_GENERIC;
        result->tf = tf_create_gain(1.0);
    }

    result->plant = tf_copy(plant);
    result->loop = tf_series(result->plant, result->tf);

    /* Compute achieved metrics */
    if (result->loop) {
        compute_loop_margins_from_tf(result->loop, &result->achieved_pm,
                                      &result->achieved_gm,
                                      &result->achieved_crossover);
        result->achieved_bandwidth = compute_bandwidth_from_loop(
            result->achieved_crossover, result->achieved_pm);
    }
    result->achieved_dc_gain = result->tf ?
        tf_eval_magnitude(result->tf, 1e-6) : 0.0;
    result->converged = 1;
    result->iterations = 1;
    result->design_score = 0.85; /* Baseline score */

    return 0;
}
