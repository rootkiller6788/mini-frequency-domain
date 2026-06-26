/**
 * loop_shape_design.h - Loop Shape Design Procedure
 *
 * Defines the step-by-step methodology for designing loop transfer
 * functions L(s) = G(s)C(s) by placing poles and zeros to meet
 * performance specifications. Implements the classical loop shaping
 * design procedure as described by Bode, Horowitz, and modern texts.
 *
 * Design Philosophy (L2):
 *   1. Shape |L(jw)| to be large at low frequencies (performance)
 *   2. Cross 0 dB with adequate phase margin (stability)
 *   3. Roll off at high frequencies (robustness, noise)
 *
 * The loop shape is the single most important design choice in
 * classical feedback control (Doyle, Francis, Tannenbaum, 1992).
 *
 * Reference:
 *   - Bode (1945), Ch.18
 *   - Horowitz (1963), QFT loop shaping
 *   - Astrom & Murray (2008), Ch.11
 *   - Skogestad & Postlethwaite (2005), Ch.2, Ch.5
 *   - Doyle, Francis, Tannenbaum (1992), Ch.3-4
 *
 * Course Mapping:
 *   - MIT 6.302: Loop shaping design
 *   - Stanford ENGR105: Frequency-domain design
 *   - Cambridge 3F2: Classical loop shaping
 *   - ETH 151-0591: Design methodology
 *
 * Knowledge Levels:
 *   L2: Loop shaping design philosophy
 *   L5: Design procedure implementation
 *   L6: Canonical design problems
 */
#ifndef LOOP_SHAPE_DESIGN_H
#define LOOP_SHAPE_DESIGN_H

#include "loop_shape_spec.h"
#include "loop_transfer.h"
#include "sensitivity_analysis.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    DS_STEP_SPECIFY   = 0,
    DS_STEP_SHAPE_LF  = 1,
    DS_STEP_CROSSOVER = 2,
    DS_STEP_PHASE     = 3,
    DS_STEP_ROLLOFF   = 4,
    DS_STEP_VALIDATE  = 5,
    DS_STEP_REFINE    = 6,
    DS_STEP_COMPLETE  = 7,
} DesignStep;

typedef struct {
    DesignStep        current_step;
    LoopShapeSpec    *spec;
    TransferFunction *plant;
    TransferFunction *controller;
    TransferFunction *loop;
    FrequencyResponse *L_fresp;
    FrequencyResponse *S_fresp;
    FrequencyResponse *T_fresp;
    LoopShapeQuality  quality;
    int               converged;
    int               max_iterations;
    int               iteration;
    double            best_score;
} LoopShapeDesign;

LoopShapeDesign *loop_shape_design_create(const LoopShapeSpec *spec,
                                           const TransferFunction *plant);
void loop_shape_design_free(LoopShapeDesign *design);

int loop_shape_design_execute_step(LoopShapeDesign *design);
int loop_shape_design_run(LoopShapeDesign *design,
                           const double *omegas, size_t n_freqs);

int loop_shape_design_initial_controller(LoopShapeDesign *design);
int loop_shape_design_add_lead(LoopShapeDesign *design,
                                double phi_deg, double omega_target);
int loop_shape_design_add_lag(LoopShapeDesign *design,
                               double boost, double omega_corner);
int loop_shape_design_adjust_gain(LoopShapeDesign *design, double factor);
int loop_shape_design_add_integrator(LoopShapeDesign *design);
int loop_shape_design_add_rolloff_pole(LoopShapeDesign *design, double omega_p);

void loop_shape_design_print(const LoopShapeDesign *design);

/**
 * loop_shape_design_for_dc_motor - Pre-configured design for DC motor.
 *
 * Plant: G(s) = K / (s*(tau*s + 1))
 * Typical: K=100, tau=0.05, target BW=20 rad/s, PM>=50 deg.
 */
LoopShapeDesign *loop_shape_design_for_dc_motor(double K, double tau,
                                                  double target_bw,
                                                  double target_pm);

/**
 * loop_shape_design_for_flexible_structure - Pre-configured for flexible mode.
 *
 * Plant: G(s) = K * (s^2 + 2*z1*w1*s + w1^2) / (s^2*(s^2 + 2*z2*w2*s + w2^2))
 * with w1 < w2 (non-minimum phase zeros from flexible mode).
 */
LoopShapeDesign *loop_shape_design_for_flexible(double K,
                                                  double w1, double z1,
                                                  double w2, double z2,
                                                  double target_bw);

#ifdef __cplusplus
}
#endif
#endif

/* Utility functions from loop_shape_utils.c */
void generate_log_space(double *omegas, size_t n, double log_min, double log_max);
void compute_bode_data(const TransferFunction *tf, const double *omegas,
                        size_t n, double *mag_db, double *phase_deg);
double find_crossover_frequency(const double *mag_db, const double *omegas,
                                 size_t n);
void print_loop_shape_report(const LoopShapeDesign *design);
double estimate_bandwidth_from_crossover(double omega_c, double pm_deg);
double loop_shape_slope_at(const FrequencyResponse *L_fresp, double omega);
