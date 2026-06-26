/**
 * loop_shape_spec.h — Loop Shape Specification Types
 *
 * Defines the specification language for loop shaping: DC gain,
 * crossover frequency, roll-off rate, phase margin, and quality
 * evaluation metrics.
 *
 * A loop shape L(s) = G(s)C(s) is characterized on a Bode magnitude
 * plot by three regions:
 *   Low frequency:  |L| >> 1  (performance, disturbance rejection)
 *   Crossover:      |L| = 1  (bandwidth, speed of response)
 *   High frequency: |L| << 1  (robustness, noise attenuation)
 *
 * Reference:
 *   - Bode, H.W. "Network Analysis and Feedback Amplifier Design" (1945)
 *   - Doyle, Francis, Tannenbaum "Feedback Control Theory" (1992), Ch.3-4
 *   - Skogestad & Postlethwaite (2005), Ch.2, Ch.5
 *   - Astrom & Murray "Feedback Systems" (2008), Ch.11
 *   - Horowitz "Synthesis of Feedback Systems" (1963)
 *
 * Course Mapping:
 *   - MIT 6.302: Loop shaping design philosophy
 *   - Stanford ENGR105: Frequency-domain design specifications
 *   - Caltech CDS 110: Loop shape requirements
 *   - Cambridge 3F2: Loop gain specification
 *   - ETH 151-0591: Specification-driven design
 *
 * Knowledge Levels:
 *   L1: LoopShapeSpec type, shape regions (low/cross/high)
 *   L2: Performance-robustness trade-off formalized as specification
 *   L5: Specification validation and quality scoring
 */

#ifndef LOOP_SHAPE_SPEC_H
#define LOOP_SHAPE_SPEC_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L1: Design Objective Enumeration                                    */
/* ------------------------------------------------------------------ */

typedef enum {
    LOOP_OBJ_TRACKING       = 0,
    LOOP_OBJ_DISTURBANCE    = 1,
    LOOP_OBJ_NOISE          = 2,
    LOOP_OBJ_ROBUSTNESS     = 3,
    LOOP_OBJ_BALANCED       = 4,
    LOOP_OBJ_SETTLING_TIME  = 5,
    LOOP_OBJ_OVERSHOOT      = 6,
    LOOP_OBJ_CONTROL_EFFORT = 7,
} DesignObjective;

/* ------------------------------------------------------------------ */
/* L1: Loop Shape Specification                                        */
/* ------------------------------------------------------------------ */

/**
 * struct LoopShapeSpec — Frequency-domain loop shape specification.
 *
 * Specifies the desired shape of |L(jomega)| = |G(jomega)C(jomega)|.
 * The Bode magnitude plot is divided into three key regions:
 *
 *   log|L|
 *     |\                    <- Low-freq: high gain (performance)
 *     | \\                  <- Transition region
 *     |  \\                 <- Crossover at omega_c (|L|=1, 0 dB)
 *     |   \\\               <- High-freq: roll-off (robustness/noise)
 *     |_____\\\_________ log omega
 *       omega_L   omega_c
 *
 * Bode ideal loop: L(s) = (omega_c / s)^alpha,
 * phase margin = pi * (1 - alpha/2), constant across frequency.
 */
typedef struct {
    DesignObjective objective;
    double  dc_gain_min;
    double  omega_c;
    double  omega_c_tol;
    double  phase_margin_min;
    double  gain_margin_min;
    int     rolloff_order;
    double  rolloff_start;
    double  sensitivity_peak_max;
    double  complementary_peak_max;
    double  bandwidth_min;
    double  steady_state_error_max;
    double  control_effort_max;
    int     require_integral;
    int     require_rolloff;
    double  omega_min;
    double  omega_max;
} LoopShapeSpec;

/* ------------------------------------------------------------------ */
/* L2: Quality Evaluation                                              */
/* ------------------------------------------------------------------ */

/**
 * struct LoopShapeQuality — Quality metrics for a loop shape.
 *
 * Each metric is in [0, 1], 1 = perfect. The overall_score is a
 * weighted combination. worst_metric identifies the bottleneck
 * for iterative design refinement.
 */
typedef struct {
    double  dc_gain_actual;
    double  dc_gain_score;
    double  omega_c_actual;
    double  omega_c_score;
    double  phase_margin_actual;
    double  phase_margin_score;
    double  gain_margin_actual;
    double  gain_margin_score;
    double  rolloff_rate_actual;
    double  rolloff_score;
    double  ms_actual;
    double  ms_score;
    double  mt_actual;
    double  mt_score;
    double  bandwidth_actual;
    double  bandwidth_score;
    double  overall_score;
    double  worst_metric;
    int     worst_metric_index;
    int     all_satisfied;
} LoopShapeQuality;

/* ------------------------------------------------------------------ */
/* L5: Construction, Validation, Configuration                         */
/* ------------------------------------------------------------------ */

LoopShapeSpec *loop_shape_spec_create(void);
void loop_shape_spec_free(LoopShapeSpec *spec);
int loop_shape_spec_validate(const LoopShapeSpec *spec);
int loop_shape_spec_set_for_tracking(LoopShapeSpec *spec,
                                      double bandwidth, double overshoot_pct);
int loop_shape_spec_set_for_disturbance(LoopShapeSpec *spec,
                                         double dist_freq,
                                         double attenuation_dB);
int loop_shape_spec_set_for_noise(LoopShapeSpec *spec,
                                   double noise_start_freq,
                                   double attenuation_dB);
LoopShapeSpec *loop_shape_spec_copy(const LoopShapeSpec *spec);
void loop_shape_spec_print(const LoopShapeSpec *spec);
const char *loop_shape_spec_objective_name(DesignObjective obj);

/* Quality evaluation */
void loop_shape_quality_init(LoopShapeQuality *q);
int loop_shape_quality_compute(const double *L_mag, const double *L_phase,
                                const double *omegas, size_t n_freqs,
                                const LoopShapeSpec *spec,
                                LoopShapeQuality *quality);
void loop_shape_quality_print(const LoopShapeQuality *quality);
const char *loop_shape_quality_diagnose(const LoopShapeQuality *quality,
                                         char *buf, size_t bufsize);

#ifdef __cplusplus
}
#endif

#endif /* LOOP_SHAPE_SPEC_H */
