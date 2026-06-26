/**
 * bandwidth_allocation.c — Bandwidth Allocation in Multiloop Systems
 *
 * Implements bandwidth distribution for cascade control,
 * multi-loop systems, and hierarchical architectures.
 *
 * Knowledge Levels:
 *   L2: Bandwidth separation, cascade design philosophy
 *   L5: Numerical allocation algorithms
 *   L6: Cascade system design (canonical problem)
 */
#include "bandwidth_allocation.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===================================================================
 * L2: Cascade Separation Ratio
 * =================================================================== */

double cascade_separation_ratio(double Ms_outer, double Mt_inner)
{
    if (Ms_outer <= 1.0) Ms_outer = 2.0;
    if (Mt_inner <= 1.0) Mt_inner = 1.5;

    /* Based on Skogestad (2005):
     * The outer loop sees the inner closed-loop as an element of the
     * plant. To approximate it as unity gain in the outer bandwidth
     * range, the inner loop bandwidth must be sufficiently high.
     *
     * ω_B_inner / ω_B_outer ≥ (1 + Ms_outer) * (1 - 1/Mt_inner)^{-1}
     *                    ≈ Ms_outer * Mt_inner / (Mt_inner - 1)
     */
    double ratio = Ms_outer * Mt_inner / (Mt_inner - 1.0);
    if (ratio < 3.0) ratio = 3.0;  /* minimum practical ratio */
    if (ratio > 10.0) ratio = 10.0; /* excessive separation */
    return ratio;
}

/* ===================================================================
 * L5: Geometric Bandwidth Allocation for Cascade
 * =================================================================== */

void cascade_allocate_bandwidth_geometric(
    CascadeConfig *config,
    double omega_B_outer,
    double ratio)
{
    if (!config || config->num_loops < 1) return;
    if (omega_B_outer <= 0.0) omega_B_outer = 1.0;
    if (ratio < 1.5) ratio = 3.0;

    /* Innermost loop (index 0) is fastest, outermost (index N-1) is slowest.
     * ω_B[k] = ω_B_outer * ratio^{N-1-k}
     */
    for (int k = 0; k < config->num_loops; k++) {
        double bw = omega_B_outer * pow(ratio, (double)(config->num_loops - 1 - k));
        config->loops[k].omega_B_target = bw;
        config->loops[k].separation_ratio = ratio;
    }
}

/* ===================================================================
 * L5: Disturbance-Oriented Bandwidth Allocation
 * =================================================================== */

void cascade_allocate_bandwidth_disturbance(
    CascadeConfig *config,
    const double *disturbance_entry_level,
    const double *disturbance_spectrum,
    int n_freqs,
    double total_bw_budget)
{
    if (!config || config->num_loops < 1) return;
    if (!disturbance_entry_level || !disturbance_spectrum || n_freqs < 1) return;
    if (total_bw_budget <= 0.0) total_bw_budget = 100.0;

    /* Strategy: allocate more bandwidth to loops where disturbances enter,
     * proportional to the disturbance energy at that level.
     *
     * Compute total disturbance energy per level */
    double *level_energy = (double *)calloc(config->num_loops, sizeof(double));
    double total_energy = 0.0;
    if (!level_energy) return;

    for (int k = 0; k < config->num_loops; k++) {
        for (int f = 0; f < n_freqs; f++) {
            level_energy[k] += disturbance_spectrum[f] * disturbance_entry_level[f * config->num_loops + k];
        }
        total_energy += level_energy[k];
    }

    if (total_energy < 1e-10) {
        /* Uniform allocation */
        for (int k = 0; k < config->num_loops; k++) {
            config->loops[k].omega_B_target = total_bw_budget / config->num_loops;
        }
        free(level_energy);
        return;
    }

    /* Allocate bandwidth proportional to disturbance energy */
    for (int k = 0; k < config->num_loops; k++) {
        double frac = level_energy[k] / total_energy;
        config->loops[k].omega_B_target = total_bw_budget * frac;
    }

    /* Ensure innermost loops are faster (monotonic bandwidth from inner to outer) */
    /* Sort bandwidths so inner > outer */
    for (int i = 0; i < config->num_loops - 1; i++) {
        if (config->loops[i].omega_B_target < config->loops[i+1].omega_B_target) {
            double tmp = config->loops[i].omega_B_target;
            config->loops[i].omega_B_target = config->loops[i+1].omega_B_target;
            config->loops[i+1].omega_B_target = tmp;
        }
    }

    free(level_energy);
}

/* ===================================================================
 * L5: Relative Gain Array (RGA) Computation
 *
 * RGA = G(0) .* (G(0)^{-1})^T
 *
 * For a 2×2 system:
 *   G = [g11 g12; g21 g22]
 *   λ = g11·g22 / (g11·g22 - g12·g21)
 *   RGA = [λ, 1-λ; 1-λ, λ]
 * =================================================================== */

int compute_rga(const double *G_ss, int n, double *rga_out)
{
    if (!G_ss || !rga_out || n < 1) return -1;

    if (n == 1) {
        rga_out[0] = 1.0;
        return 0;
    }

    if (n == 2) {
        double g11 = G_ss[0], g12 = G_ss[1];
        double g21 = G_ss[2], g22 = G_ss[3];
        double det = g11 * g22 - g12 * g21;
        if (fabs(det) < 1e-15) return -1;

        double lambda = g11 * g22 / det;
        rga_out[0] = lambda;     rga_out[1] = 1.0 - lambda;
        rga_out[2] = 1.0 - lambda; rga_out[3] = lambda;
        return 0;
    }

    /* For n > 2: compute inverse explicitly using Gaussian elimination */
    /* Augmented matrix [G_ss | I] */
    double *aug = (double *)calloc(n * (2*n), sizeof(double));
    if (!aug) return -1;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            aug[i * (2*n) + j] = G_ss[i * n + j];
        }
        aug[i * (2*n) + n + i] = 1.0;
    }

    /* Gaussian elimination with partial pivoting */
    for (int col = 0; col < n; col++) {
        /* Find pivot */
        int max_row = col;
        double max_val = fabs(aug[col * (2*n) + col]);
        for (int row = col + 1; row < n; row++) {
            double val = fabs(aug[row * (2*n) + col]);
            if (val > max_val) {
                max_val = val;
                max_row = row;
            }
        }
        if (max_val < 1e-15) {
            free(aug);
            return -1;
        }

        /* Swap rows */
        if (max_row != col) {
            for (int j = 0; j < 2*n; j++) {
                double tmp = aug[col * (2*n) + j];
                aug[col * (2*n) + j] = aug[max_row * (2*n) + j];
                aug[max_row * (2*n) + j] = tmp;
            }
        }

        /* Eliminate below */
        double pivot = aug[col * (2*n) + col];
        for (int row = 0; row < n; row++) {
            if (row == col) continue;
            double factor = aug[row * (2*n) + col] / pivot;
            for (int j = 0; j < 2*n; j++) {
                aug[row * (2*n) + j] -= factor * aug[col * (2*n) + j];
            }
        }

        /* Scale pivot row */
        for (int j = 0; j < 2*n; j++) {
            aug[col * (2*n) + j] /= pivot;
        }
    }

    /* Extract inverse and compute RGA = G .* (inv(G))^T */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double inv_transpose = aug[j * (2*n) + n + i]; /* (G^{-1})^T_{i,j} = G^{-1}_{j,i} */
            rga_out[i * n + j] = G_ss[i * n + j] * inv_transpose;
        }
    }

    free(aug);
    return 0;
}

/* ===================================================================
 * L5: RGA-Based Input-Output Pairing
 * =================================================================== */

void rga_pairing(const double *rga, int n, int *pairing)
{
    if (!rga || !pairing || n < 1) return;

    /* Greedy pairing: pair each output with the input that has the
     * RGA element closest to 1, avoiding negative RGA elements. */
    int *used_inputs = (int *)calloc(n, sizeof(int));
    if (!used_inputs) return;

    for (int out = 0; out < n; out++) {
        double best_rga = -1e10;
        int best_in = -1;

        for (int in = 0; in < n; in++) {
            if (used_inputs[in]) continue;
            double rga_val = rga[out * n + in];

            /* Prefer values close to 1. Penalize negative values heavily. */
            double score;
            if (rga_val < 0.0) {
                score = -1e9 + rga_val; /* negative: very bad */
            } else {
                score = -fabs(rga_val - 1.0); /* closer to 1 is better */
            }

            if (score > best_rga) {
                best_rga = score;
                best_in = in;
            }
        }

        if (best_in >= 0) {
            pairing[out] = best_in;
            used_inputs[best_in] = 1;
        }
    }

    free(used_inputs);
}

/* ===================================================================
 * L5: Interaction Bandwidth Ratio
 * =================================================================== */

double interaction_bandwidth_ratio(double lambda_ij)
{
    if (fabs(lambda_ij - 1.0) < 0.2) {
        /* Weak interaction: little separation needed */
        return 1.5;
    }
    if (fabs(lambda_ij) < 0.2) {
        /* Strong decoupling: loops are naturally separated */
        return 2.0;
    }
    if (lambda_ij > 5.0 || lambda_ij < -1.0) {
        /* Severe interaction: need significant separation or decoupling */
        return 10.0;
    }
    /* Moderate interaction */
    return 3.0 + fabs(lambda_ij) * 0.5;
}

/* ===================================================================
 * L5: MIMO Sequential Bandwidth Design
 * =================================================================== */

int mimo_sequential_bandwidth_design(
    MultiLoopConfig *config,
    const TransferFunction **G,
    const TransferFunction **C_initial)
{
    (void)C_initial; /* reserved for initial controller guess */
    if (!config || !G || config->n_loops < 1) return -1;

    /* Sequential loop closing (Mayne, 1979):
     * 1. Pair inputs and outputs based on RGA
     * 2. Sort loops by bandwidth (fastest first)
     * 3. Design controller for fastest loop with other loops open
     * 4. Close fastest loop, update "plant" for next loop
     * 5. Repeat for remaining loops
     *
     * For a full implementation, this requires transfer function
     * algebra for each step. Here we compute the bandwidth allocation
     * strategy.
     */

    /* Compute RGA from DC gains */
    int n = config->n_loops;
    double *G_dc = (double *)calloc(n * n, sizeof(double));
    if (!G_dc) return -1;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            int idx = i * n + j;
            if (G[idx]) {
                G_dc[idx] = tf_dc_gain(G[idx]);
            }
        }
    }

    if (compute_rga(G_dc, n, config->rga) != 0) {
        free(G_dc);
        return -1;
    }

    rga_pairing(config->rga, n, config->pairing);

    /* Determine bandwidth ordering: loops with larger RGA diagonal
     * elements should be closed first (fastest) */
    typedef struct { int index; double rga_diag; } LoopPriority;
    LoopPriority *priorities = (LoopPriority *)calloc(n, sizeof(LoopPriority));
    if (!priorities) { free(G_dc); return -1; }

    for (int i = 0; i < n; i++) {
        priorities[i].index = i;
        int j = config->pairing[i];
        priorities[i].rga_diag = config->rga[i * n + j];
    }

    /* Simple sort by |rga_diag - 1| (closer to 1 = easier to control = can be faster) */
    for (int i = 0; i < n - 1; i++) {
        for (int k = i + 1; k < n; k++) {
            double dist_i = fabs(priorities[i].rga_diag - 1.0);
            double dist_k = fabs(priorities[k].rga_diag - 1.0);
            if (dist_k < dist_i) {
                LoopPriority tmp = priorities[i];
                priorities[i] = priorities[k];
                priorities[k] = tmp;
            }
        }
    }

    /* Assign bandwidths: faster loops get more BW */
    for (int i = 0; i < n; i++) {
        int idx = priorities[i].index;
        config->bandwidths[idx] = config->target_bandwidths[idx] * pow(2.0, (double)(n - 1 - i));
    }

    free(priorities);
    free(G_dc);
    return 0;
}

/* ===================================================================
 * L6: Cascade Configuration Management
 * =================================================================== */

CascadeConfig *cascade_create(
    int num_loops,
    const TransferFunction **plants,
    const double *initial_bandwidths)
{
    if (num_loops < 1) return NULL;

    CascadeConfig *config = (CascadeConfig *)calloc(1, sizeof(CascadeConfig));
    if (!config) return NULL;

    config->num_loops = num_loops;
    config->loops = (CascadeLoop *)calloc(num_loops, sizeof(CascadeLoop));
    if (!config->loops) { free(config); return NULL; }

    for (int i = 0; i < num_loops; i++) {
        config->loops[i].plant = plants ? (TransferFunction *)plants[i] : NULL;
        config->loops[i].controller = NULL;
        config->loops[i].inner_loop = NULL;
        config->loops[i].omega_B = initial_bandwidths ? initial_bandwidths[i] : 1.0;
        config->loops[i].omega_B_target = initial_bandwidths ? initial_bandwidths[i] : 1.0;
        config->loops[i].separation_ratio = 3.0;
        config->loops[i].is_inner_most = (i == 0);
        config->loops[i].is_outer_most = (i == num_loops - 1);
    }

    config->stable_config = 0;
    return config;
}

int cascade_design_controllers(
    CascadeConfig *config,
    double phase_margin_target)
{
    if (!config || config->num_loops < 1) return -1;

    /* Design from innermost to outermost:
     * Inner loop: design to achieve target bandwidth with PM
     * Outer loop: inner loop closed is part of plant
     */
    for (int i = 0; i < config->num_loops; i++) {
        TransferFunction *plant = config->loops[i].plant;
        if (!plant) continue;

        double omega_B = config->loops[i].omega_B_target;
        /* Simple lead compensator for bandwidth achievement */
        /* φ_lead_max = arcsin((1-α)/(1+α)) ≈ desired phase boost */
        double phi_boost = phase_margin_target - 90.0; /* assume -90 from integrator */
        if (phi_boost < 5.0) phi_boost = 5.0;
        if (phi_boost > 55.0) phi_boost = 55.0;

        double alpha = (1.0 - sin(phi_boost * M_PI / 180.0)) /
                       (1.0 + sin(phi_boost * M_PI / 180.0));
        double tau = 1.0 / (omega_B * sqrt(alpha));

        config->loops[i].controller = tf_create_lead(1.0, tau, alpha);
    }

    return 0;
}

int cascade_verify_stability(const CascadeConfig *config)
{
    if (!config || config->num_loops < 1) return 0;

    for (int i = 0; i < config->num_loops; i++) {
        if (!config->loops[i].plant) continue;
        if (!config->loops[i].controller) continue;

        TransferFunction *L = tf_series(config->loops[i].plant,
                                         config->loops[i].controller);
        if (!L) return 0;
        double pm = phase_margin_at_crossover(L, config->loops[i].omega_B);
        tf_free(L);
        if (pm < 10.0) return 0;
    }
    return 1;
}

void cascade_frequency_response(
    const CascadeConfig *config,
    double omega,
    double *magnitude_T,
    double *phase_T,
    int *which_loop)
{
    if (!config || !magnitude_T || !phase_T) return;

    /* Evaluate the outermost loop closed-loop response */
    int outer = config->num_loops - 1;
    if (!config->loops[outer].plant || !config->loops[outer].controller) {
        *magnitude_T = 0.0;
        *phase_T = 0.0;
        if (which_loop) *which_loop = -1;
        return;
    }

    TransferFunction *L = tf_series(config->loops[outer].plant,
                                     config->loops[outer].controller);
    if (!L) {
        *magnitude_T = 0.0;
        *phase_T = 0.0;
        return;
    }

    FrequencyResponse L_resp = tf_evaluate(L, omega);
    FrequencyResponse T_resp = closed_loop_response(&L_resp);
    *magnitude_T = T_resp.magnitude;
    *phase_T = T_resp.phase_deg;
    if (which_loop) *which_loop = outer;
    tf_free(L);
}

void cascade_free(CascadeConfig *config)
{
    if (!config) return;
    if (config->loops) {
        for (int i = 0; i < config->num_loops; i++) {
            if (config->loops[i].controller) {
                tf_free(config->loops[i].controller);
            }
        }
        free(config->loops);
    }
    free(config);
}

/* ===================================================================
 * L5: Bandwidth Budgeting
 * =================================================================== */

BandwidthBudget bandwidth_budget_create(const BandwidthSpec *spec)
{
    BandwidthBudget budget;
    memset(&budget, 0, sizeof(budget));

    if (!spec) return budget;

    /* Estimate total available bandwidth from specification constraints */
    double min_bw, max_bw;
    bandwidth_spec_feasible_interval(spec, &min_bw, &max_bw);
    budget.total_available_bw = max_bw;

    /* Default allocation: performance gets the bulk */
    budget.tracking_allocation    = max_bw * 0.35;
    budget.disturbance_allocation  = max_bw * 0.30;
    budget.noise_margin           = max_bw * 0.15;
    budget.robustness_margin      = max_bw * 0.10;
    budget.actuator_margin        = max_bw * 0.10;
    budget.unallocated            = 0.0;
    budget.over_budget            = 0;

    return budget;
}

void bandwidth_budget_allocate(
    BandwidthBudget *budget,
    const double *weights)
{
    if (!budget || !weights) return;

    double total_weight = weights[0] + weights[1] + weights[2] + weights[3];
    if (total_weight < 1e-10) return;

    double available = budget->total_available_bw;

    budget->tracking_allocation    = available * weights[0] / total_weight;
    budget->disturbance_allocation  = available * weights[1] / total_weight;
    budget->noise_margin           = available * weights[2] / total_weight;
    budget->robustness_margin      = available * weights[3] / total_weight;
    budget->actuator_margin        = 0.0;

    double total = budget->tracking_allocation + budget->disturbance_allocation
                 + budget->noise_margin + budget->robustness_margin;
    budget->over_budget = (total > available * 1.01);
}

int bandwidth_budget_check(const BandwidthBudget *budget)
{
    if (!budget) return 0;
    return !budget->over_budget;
}

void bandwidth_budget_print(const BandwidthBudget *budget)
{
    if (!budget) { printf("BandwidthBudget: NULL\n"); return; }

    printf("=== Bandwidth Budget ===\n");
    printf("Total available:      %.4g rad/s\n", budget->total_available_bw);
    printf("Tracking:             %.4g rad/s (%.1f%%)\n",
           budget->tracking_allocation,
           100.0 * budget->tracking_allocation / (budget->total_available_bw + 1e-10));
    printf("Disturbance:          %.4g rad/s (%.1f%%)\n",
           budget->disturbance_allocation,
           100.0 * budget->disturbance_allocation / (budget->total_available_bw + 1e-10));
    printf("Noise margin:         %.4g rad/s (%.1f%%)\n",
           budget->noise_margin,
           100.0 * budget->noise_margin / (budget->total_available_bw + 1e-10));
    printf("Robustness margin:    %.4g rad/s (%.1f%%)\n",
           budget->robustness_margin,
           100.0 * budget->robustness_margin / (budget->total_available_bw + 1e-10));
    printf("Actuator margin:      %.4g rad/s (%.1f%%)\n",
           budget->actuator_margin,
           100.0 * budget->actuator_margin / (budget->total_available_bw + 1e-10));
    printf("Over budget: %s\n", budget->over_budget ? "YES ⚠️" : "NO");
    printf("========================\n");
}