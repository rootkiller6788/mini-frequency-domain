/**
 * bandwidth_allocation.h — Bandwidth Allocation in Multiloop Systems
 *
 * Covers bandwidth distribution strategies for cascade control,
 * multi-loop systems, and hierarchical control architectures.
 *
 * In cascade control, an inner loop (fast) and outer loop (slow)
 * must have well-separated bandwidths. Standard rule:
 *   ω_B_inner ≥ (3 to 5) · ω_B_outer
 *
 * This ensures:
 *   1. Inner loop dynamics appear as a "gain of 1" to the outer loop
 *      in the frequency range of interest.
 *   2. Interactions between loops are minimized.
 *   3. The outer loop design can treat the inner loop as an ideal
 *      transfer function (simplified model).
 *
 * In multiloop/multivariable systems (Bristol, 1966; Skogestad, 2005):
 *   - Relative Gain Array (RGA) guides pairing
 *   - Bandwidth separation reduces interaction
 *   - Decoupling can allow tighter bandwidths
 *
 * Bandwidth Budgeting (Stein, 2003):
 *   Total available bandwidth is constrained by RHP zeros, delays,
 *   and actuator limits. This budget must be allocated among:
 *   - Reference tracking bandwidth
 *   - Disturbance rejection bandwidth
 *   - Noise filtering bandwidth
 *   - Robustness margin (unused BW for uncertainty)
 *
 * Reference:
 *   - Bristol, E.H. (1966), "On a New Measure of Interaction for
 *     Multivariable Process Control", IEEE TAC 11(1):133-134
 *   - Skogestad & Postlethwaite (2005), Ch.10
 *   - Åström & Hägglund (2006), "Advanced PID Control", Ch.9
 *   - Seborg, Edgar, Mellichamp (2011), Ch.16
 *   - Stein, G. (2003), "Respect the Unstable"
 *
 * Course Mapping:
 *   - MIT 6.302: Cascade and multiloop design
 *   - Caltech CDS 212: Multivariable bandwidth allocation
 *   - Purdue ME 575: Cascade control in process industry
 *   - ETH 151-0563: Hierarchical bandwidth design
 *   - Cambridge 4F2: Multivariable frequency-domain design
 *
 * Knowledge Levels:
 *   L2: Bandwidth separation, cascade design philosophy
 *   L5: Numerical bandwidth allocation algorithms
 *   L6: Cascade system design (canonical problem)
 */
#ifndef BANDWIDTH_ALLOCATION_H
#define BANDWIDTH_ALLOCATION_H

#include "bandwidth_spec.h"
#include "bandwidth_loop.h"
#include "bandwidth_limits.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L1: Cascade Loop Configuration
 * =================================================================== */

/**
 * struct CascadeLoop — describes one loop in a cascade structure.
 */
typedef struct {
    TransferFunction *plant;      /* plant model for this loop */
    TransferFunction *controller; /* controller for this loop */
    TransferFunction *inner_loop; /* inner closed-loop (NULL for innermost) */
    double   omega_B;             /* bandwidth of this loop [rad/s] */
    double   omega_B_target;      /* target bandwidth */
    double   separation_ratio;    /* ω_B_this / ω_B_outer */
    int      is_inner_most;       /* 1 if this is the innermost loop */
    int      is_outer_most;       /* 1 if this is the outermost loop */
} CascadeLoop;

/**
 * struct CascadeConfig — complete cascade control configuration.
 *
 * Example: position (outer) → velocity (middle) → current (inner)
 * Three loops with bandwidth ratios typically 1:3:9 or 1:5:25.
 */
typedef struct {
    CascadeLoop *loops;
    int          num_loops;
    double       total_plant_delay;  /* total delay in the plant chain */
    double       total_rhp_zero;     /* innermost RHP zero (most limiting) */
    double       total_rhp_pole;     /* outermost RHP pole (most demanding) */
    int          stable_config;      /* 1 if all loops are stable */
} CascadeConfig;

/* ===================================================================
 * L2: Bandwidth Separation Rules
 * =================================================================== */

/**
 * Compute the recommended bandwidth separation ratio for cascade
 * control given the required closed-loop performance.
 *
 * Classical rule: inner loop should be 3-5× faster than outer.
 * More precisely (Skogestad, 2005):
 *   ω_B_inner ≥ ω_B_outer · (1 + M_s_outer) / (1 - 1/M_t_inner)
 *
 * Returns the recommended ratio ω_B_inner / ω_B_outer.
 */
double cascade_separation_ratio(
    double Ms_outer, double Mt_inner);

/**
 * Allocate bandwidths across a cascade of N loops.
 * Strategy: given total available bandwidth ω_B_max (limited by RHP zero,
 * delay, etc.), distribute it geometrically across loops.
 *
 * For N loops, using ratio r between adjacent loops:
 *   ω_B_k = ω_B_max / r^{N-k}   (k=1 is innermost, fastest)
 *   ω_B_N = ω_B_max              (outermost)
 *
 * So: ω_B_1 = ω_B_max · r^{N-1}, ..., ω_B_N = ω_B_max / r^{N-1}
 * Wait—the innermost is fastest, outermost is slowest.
 *
 * Actually: ω_B_inner(k) = ω_B_outer · r^{k}
 *   ω_B_1 (innermost) = ω_B_N (outermost) · r^{N-1}
 *   ω_B_N = ω_B_target (user-specified for outermost loop)
 *
 * Fills the omega_B_target field of each loop.
 */
void cascade_allocate_bandwidth_geometric(
    CascadeConfig *config,
    double omega_B_outer,   /* target bandwidth for outermost loop */
    double ratio);           /* separation ratio (typically 3-5) */

/**
 * Allocate bandwidths optimized for disturbance rejection.
 * Inner loops get more bandwidth if disturbances enter there.
 *
 * The disturbance attenuation at frequency ω is:
 *   |S_outer(jω) · S_inner(jω) · G_d(jω)|
 *
 * where G_d is the disturbance transfer function. Bandwidth is
 * allocated to minimize the weighted sensitivity across loops.
 */
void cascade_allocate_bandwidth_disturbance(
    CascadeConfig *config,
    const double *disturbance_entry_level,  /* which loop the disturbance enters */
    const double *disturbance_spectrum,     /* frequency content of disturbance */
    int n_freqs,
    double total_bw_budget);

/* ===================================================================
 * L5: Multiloop Bandwidth Design
 * =================================================================== */

/**
 * struct MultiLoopConfig — configuration for a multi-loop
 * (non-cascade, interacting) system.
 *
 * In a MIMO system with n inputs and n outputs, the bandwidth
 * of each loop interacts through off-diagonal elements.
 */
typedef struct {
    int          n_loops;            /* number of control loops */
    double      *bandwidths;         /* bandwidth of each loop */
    double      *target_bandwidths;  /* target for each loop */
    double      *interaction;        /* interaction matrix (n×n flattened) */
    double      *rga;                /* Relative Gain Array (n×n flattened) */
    int         *pairing;            /* input-output pairing (n entries) */
    int          decoupled;          /* 1 if decoupling is applied */
} MultiLoopConfig;

/**
 * Compute the Relative Gain Array (RGA) for a MIMO system.
 *
 * RGA = G(0) .* (G(0)^{-1})^T   (element-wise multiplication)
 *
 * The RGA guides input-output pairing:
 *   - Pair on RGA elements close to 1
 *   - Avoid negative RGA elements
 *   - Large RGA elements (>5) indicate severe interaction
 *
 * Parameters:
 *   G_ss: steady-state gain matrix (n×n, row-major)
 *   n:    number of inputs/outputs
 *   rga_out: output RGA matrix (n×n, row-major)
 *
 * Returns 0 on success, -1 if G is singular.
 */
int compute_rga(const double *G_ss, int n, double *rga_out);

/**
 * Automatically determine input-output pairing from RGA.
 * Uses the RGA pairing rules (pair on elements closest to 1,
 * avoid negative values).
 *
 * Fills pairing[i] = j meaning output i is paired with input j.
 */
void rga_pairing(const double *rga, int n, int *pairing);

/**
 * Compute the bandwidth separation needed between two interacting
 * loops given their RGA element λ_ij.
 *
 * For strong interaction (|λ| >> 1), the loops must be well-separated
 * in bandwidth or decoupling must be applied.
 *
 * Returns recommended minimum bandwidth ratio ω_fast/ω_slow.
 */
double interaction_bandwidth_ratio(double lambda_ij);

/**
 * Allocate bandwidths for a MIMO system using sequential
 * loop closing (Mayne, 1979).
 *
 * Sequential design: close the fastest loop first, then design
 * the next loop considering the closed fast loop as part of the
 * plant, and so on.
 *
 * Returns 0 on success.
 */
int mimo_sequential_bandwidth_design(
    MultiLoopConfig *config,
    const TransferFunction **G,  /* plant transfer matrix (flattened n×n) */
    const TransferFunction **C_initial); /* initial controller guesses */

/* ===================================================================
 * L6: Cascade Design Construction
 * =================================================================== */

/**
 * Create a cascade configuration with num_loops loops.
 * Returns a CascadeConfig that must be freed with cascade_free().
 */
CascadeConfig *cascade_create(
    int num_loops,
    const TransferFunction **plants,
    const double *initial_bandwidths);

/**
 * Design a cascade controller: for each loop from innermost to
 * outermost, design a PI/PID controller to achieve the target
 * bandwidth with adequate phase margin.
 *
 * Returns 0 on success, negative on failure.
 */
int cascade_design_controllers(
    CascadeConfig *config,
    double phase_margin_target);

/**
 * Verify cascade stability: check that each loop is stable
 * and that loop interactions do not cause instability.
 */
int cascade_verify_stability(const CascadeConfig *config);

/**
 * Simulate cascade step response in the frequency domain
 * (compute closed-loop frequency responses of all loops).
 */
void cascade_frequency_response(
    const CascadeConfig *config,
    double omega,
    double *magnitude_T,
    double *phase_T,
    int *which_loop);

/**
 * Free a cascade configuration.
 */
void cascade_free(CascadeConfig *config);

/* ===================================================================
 * L5: Bandwidth Budgeting
 * =================================================================== */

/**
 * struct BandwidthBudget — bandwidth allocation budget for a
 * complex control system.
 */
typedef struct {
    double   total_available_bw;   /* total bandwidth available [rad/s] */
    double   tracking_allocation;   /* BW allocated to reference tracking */
    double   disturbance_allocation;/* BW allocated to disturbance rejection */
    double   noise_margin;          /* BW reserved for noise filtering */
    double   robustness_margin;     /* BW reserved for robustness */
    double   actuator_margin;       /* BW reserved for actuator limits */
    double   unallocated;           /* remaining unallocated BW */
    int      over_budget;           /* 1 if allocations > available */
} BandwidthBudget;

/**
 * Create a bandwidth budget from a specification.
 */
BandwidthBudget bandwidth_budget_create(const BandwidthSpec *spec);

/**
 * Allocate budget proportionally across objectives based on
 * performance weights.
 */
void bandwidth_budget_allocate(
    BandwidthBudget *budget,
    const double *weights);

/**
 * Check if the budget is feasible and print warnings if over-budget.
 */
int bandwidth_budget_check(const BandwidthBudget *budget);

/**
 * Print a human-readable budget report.
 */
void bandwidth_budget_print(const BandwidthBudget *budget);

#ifdef __cplusplus
}
#endif

#endif /* BANDWIDTH_ALLOCATION_H */