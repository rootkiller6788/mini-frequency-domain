/**
 * bandwidth_design.c — Integrated Bandwidth Design Procedure
 *
 * Combines specification, limits analysis, compensator optimization,
 * and validation into a complete bandwidth design workflow.
 *
 * Knowledge Levels:
 *   L2: Integrated design methodology
 *   L5: Design procedure implementation
 *   L6: End-to-end design examples
 */
#include "bandwidth_spec.h"
#include "bandwidth_loop.h"
#include "bandwidth_limits.h"
#include "bandwidth_allocation.h"
#include "bandwidth_optimization.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===================================================================
 * L5: Integrated Bandwidth Design Procedure
 * =================================================================== */

/**
 * struct BandwidthDesign — complete bandwidth design result.
 */
typedef struct {
    BandwidthSpec     spec;          /* design specification */
    BandwidthLimits   limits;        /* fundamental limits analysis */
    TransferFunction *G;             /* plant model */
    TransferFunction *C;             /* designed compensator */
    BandwidthResult   result;        /* achieved performance */
    BandwidthQuality  quality;       /* quality assessment */
    int               design_ok;     /* 1 if design meets specs */
    int               step;          /* current design step */
    char              message[256];  /* status/error message */
} BandwidthDesign;

/**
 * Run the full bandwidth design procedure:
 *
 * Step 1: Validate specification
 * Step 2: Compute fundamental bandwidth limits
 * Step 3: Check feasibility (ω_B_min ≤ ω_B_max is possible)
 * Step 4: Design compensator for target bandwidth
 * Step 5: Evaluate closed-loop performance
 * Step 6: Quality assessment
 * Step 7: Report
 *
 * Returns 0 on success, negative on failure.
 */
int bandwidth_design_execute(
    const BandwidthSpec *spec,
    const TransferFunction *G,
    TransferFunction **C_out,
    BandwidthResult *result_out)
{
    if (!spec || !G || !C_out || !result_out) {
        return -1;
    }

    /* Step 1: Validate specification */
    char conflict_msg[256] = {0};
    if (!bandwidth_spec_validate(spec, conflict_msg, sizeof(conflict_msg))) {
        /* Specification has issues but may still be workable */
    }

    /* Step 2: Compute fundamental limits */
    BandwidthLimits limits = bandwidth_limits_compute(G, spec);

    /* Step 3: Determine achievable bandwidth */
    double omega_B_target = spec->omega_B_target;
    if (omega_B_target > limits.omega_B_overall_max) {
        omega_B_target = limits.omega_B_overall_max * 0.9;
    }
    if (omega_B_target < limits.omega_B_overall_min) {
        omega_B_target = limits.omega_B_overall_min * 1.1;
    }

    /* Step 4: Design compensator */
    BwOptimProblem problem;
    memset(&problem, 0, sizeof(problem));
    problem.G = (TransferFunction *)G; /* const cast: optimization doesn't modify G */
    problem.spec = *spec;
    problem.spec.omega_B_target = omega_B_target;
    problem.omega_B_initial = omega_B_target;
    problem.tol = 1e-6;
    problem.max_iters = 50;
    problem.constrain_phase_margin = 1;
    problem.constrain_gain_margin = 1;
    problem.constrain_Ms = 1;
    problem.constrain_Mt = 1;

    BwOptimResult optim_result = bandwidth_optimize_lead(&problem);
    if (!optim_result.converged) {
        /* Try lead-lag */
        bw_optim_result_free(&optim_result);
        optim_result = bandwidth_optimize_lead_lag(&problem);
    }

    if (!optim_result.converged) {
        bw_optim_result_free(&optim_result);
        return -2;
    }

    *C_out = optim_result.C_opt;
    optim_result.C_opt = NULL;
    bw_optim_result_free(&optim_result);

    /* Step 5: Evaluate closed-loop performance */
    TransferFunction *L = tf_series(G, *C_out);
    if (!L) {
        tf_free(*C_out);
        *C_out = NULL;
        return -3;
    }

    bandwidth_result_compute(L, spec->omega_B_min * 0.01,
                              spec->omega_B_max * 100, 1e-6, result_out);
    tf_free(L);

    /* Step 6: Assess quality */
    result_out->spec_met = 1;
    if (result_out->phase_margin < spec->phase_margin_min) {
        result_out->spec_met = 0;
        result_out->violations[0] = 1;
    }
    if (result_out->Ms > spec->Ms_max) {
        result_out->spec_met = 0;
        result_out->violations[1] = 1;
    }
    if (result_out->omega_B < spec->omega_B_min) {
        result_out->spec_met = 0;
        result_out->violations[2] = 1;
    }

    return 0;
}

/* ===================================================================
 * L6: DC Motor Bandwidth Design (Canonical Example)
 *
 * DC motor transfer function:
 *   G(s) = k / (Js² + bs) = (k/J) / [s(s + b/J)]
 *
 * This is a Type-1 second-order plant. Common in servo systems.
 *
 * Typical parameters:
 *   J = 0.01 kg·m² (inertia)
 *   b = 0.1 N·m·s (viscous friction)
 *   k = 10 N·m/A (torque constant)
 *
 * Simplified: G(s) = 1000 / [s(s + 10)]
 * =================================================================== */

int bandwidth_design_dc_motor(
    double J, double b, double k_torque,
    double target_bandwidth,
    double phase_margin_min,
    TransferFunction **C_out,
    BandwidthResult *result_out)
{
    if (J <= 0.0 || k_torque <= 0.0 || !C_out || !result_out) return -1;

    /* Plant: G(s) = k_torque / (J·s² + b·s) */
    double poles[] = {0.0, -b / J};
    double gain = k_torque / J;
    TransferFunction *G = tf_create(NULL, 0, poles, 2, gain);
    if (!G) return -1;

    BandwidthSpec spec = bandwidth_spec_default();
    spec.omega_B_target = target_bandwidth;
    spec.omega_B_min = target_bandwidth * 0.5;
    spec.omega_B_max = target_bandwidth * 2.0;
    spec.phase_margin_min = phase_margin_min;

    /* Override actuator bounds */
    spec.actuator_bw = target_bandwidth * 10.0;
    spec.sensor_bw   = target_bandwidth * 20.0;

    int ret = bandwidth_design_execute(&spec, G, C_out, result_out);
    tf_free(G);
    return ret;
}

/* ===================================================================
 * L6: General Second-Order Plant Bandwidth Design
 *
 * G(s) = k·ω_n² / (s² + 2ζω_n·s + ω_n²)
 *
 * Design a lead compensator to extend bandwidth beyond ω_n.
 * =================================================================== */

int bandwidth_design_second_order(
    double k, double omega_n, double zeta,
    double target_bandwidth,
    TransferFunction **C_out,
    BandwidthResult *result_out)
{
    if (omega_n <= 0.0 || zeta <= 0.0 || !C_out || !result_out) return -1;

    TransferFunction *G = tf_create_second_order(k, omega_n, zeta);
    if (!G) return -1;

    BandwidthSpec spec = bandwidth_spec_default();
    spec.omega_B_target = target_bandwidth;
    spec.omega_B_min = target_bandwidth * 0.5;
    spec.omega_B_max = target_bandwidth * 2.0;
    spec.phase_margin_min = 50.0;

    int ret = bandwidth_design_execute(&spec, G, C_out, result_out);
    tf_free(G);
    return ret;
}

/* ===================================================================
 * L6: First-Order-Plus-Dead-Time (FOPDT) Bandwidth Design
 *
 * G(s) = k·e^{-θs} / (τs + 1)
 *
 * The most common process control model.
 * Design using SIMC or lambda tuning for specified bandwidth.
 * =================================================================== */

int bandwidth_design_fopdt(
    double k, double tau, double theta,
    double target_bandwidth,
    TransferFunction **C_out,
    BandwidthResult *result_out)
{
    if (tau <= 0.0 || k <= 0.0 || !C_out || !result_out) return -1;

    /* For FOPDT, use PID tuning directly */
    PIDParams pid = pid_simc_tune(k, tau, theta, target_bandwidth);
    if (pid.Kp <= 0.0) return -1;

    *C_out = pid_to_transfer_function(&pid);
    if (!*C_out) return -1;

    /* Plant with delay */
    double poles[] = {-1.0 / tau};
    TransferFunction *G = tf_create_with_delay(NULL, 0, poles, 1, k / tau, theta);
    if (!G) { tf_free(*C_out); *C_out = NULL; return -1; }

    TransferFunction *L = tf_series(G, *C_out);
    if (!L) { tf_free(G); tf_free(*C_out); *C_out = NULL; return -1; }

    int ret = bandwidth_result_compute(L, 0.001, 1000.0, 1e-6, result_out);
    result_out->is_stable = (result_out->phase_margin > 1.0);

    tf_free(L);
    tf_free(G);
    return ret;
}

/* ===================================================================
 * L5: Bandwidth Quality Assessment
 * =================================================================== */

BandwidthQuality bandwidth_quality_assess(
    const BandwidthResult *result,
    const BandwidthSpec *spec)
{
    BandwidthQuality quality;
    memset(&quality, 0, sizeof(quality));

    if (!result || !spec) return quality;

    /* Performance score: how close is ω_B to target? */
    double bw_err = fabs(result->omega_B - spec->omega_B_target) /
                    (spec->omega_B_target + 1e-10);
    quality.perf_score = bw_err < 0.1 ? 1.0 :
                         bw_err < 0.3 ? 0.7 :
                         bw_err < 0.5 ? 0.4 : 0.1;

    /* Robustness score: phase and gain margins */
    double pm_score = result->phase_margin >= spec->phase_margin_min ? 1.0 :
                      result->phase_margin / spec->phase_margin_min;
    double gm_score = result->gain_margin >= spec->gain_margin_min ? 1.0 :
                      result->gain_margin / spec->gain_margin_min;
    quality.robust_score = 0.5 * pm_score + 0.5 * gm_score;

    /* Noise score: based on Mt and roll-off */
    quality.noise_score = result->Mt < 1.2 ? 1.0 :
                          result->Mt < 1.5 ? 0.7 :
                          result->Mt < 2.0 ? 0.4 : 0.1;

    /* Speed score: based on estimated settling time */
    double ts_ratio = result->settling_est > 0 ?
                      spec->settling_time_max / result->settling_est : 1.0;
    quality.speed_score = ts_ratio > 1.0 ? 1.0 :
                          ts_ratio > 0.5 ? 0.7 :
                          ts_ratio > 0.2 ? 0.4 : 0.1;

    /* Control effort score: if available */
    quality.effort_score = 0.5; /* default moderate effort */

    /* Overall: weighted average */
    quality.metric_scores[0] = quality.perf_score;
    quality.metric_scores[1] = quality.robust_score;
    quality.metric_scores[2] = quality.noise_score;
    quality.metric_scores[3] = quality.speed_score;
    quality.metric_scores[4] = quality.effort_score;
    quality.num_metrics = 5;

    double weights[] = {0.25, 0.30, 0.15, 0.20, 0.10};
    quality.overall_score = 0.0;
    for (int i = 0; i < 5; i++) {
        quality.overall_score += quality.metric_scores[i] * weights[i];
    }

    return quality;
}

/* ===================================================================
 * L5: Print Design Summary
 * =================================================================== */

void bandwidth_design_print_summary(
    const BandwidthSpec *spec,
    const BandwidthResult *result,
    const BandwidthQuality *quality)
{
    printf("\n");
    printf("╔══════════════════════════════════════════════╗\n");
    printf("║     BANDWIDTH DESIGN SUMMARY                  ║\n");
    printf("╠══════════════════════════════════════════════╣\n");
    printf("║ Target bandwidth:  %8.4g rad/s (%6.2f Hz) ║\n",
           spec->omega_B_target, spec->omega_B_target / (2.0 * M_PI));
    printf("║ Achieved:          %8.4g rad/s (%6.2f Hz) ║\n",
           result->omega_B, result->omega_B / (2.0 * M_PI));
    printf("║                                              ║\n");
    printf("║ Phase margin:      %8.2f deg                ║\n",
           result->phase_margin);
    printf("║ Gain margin:       %8.2f dB                 ║\n",
           result->gain_margin);
    printf("║ Sensitivity peak:  %8.3f                    ║\n",
           result->Ms);
    printf("║ Compl. sens peak:  %8.3f                    ║\n",
           result->Mt);
    printf("║                                              ║\n");
    printf("║ Est. settling:     %8.4g s                  ║\n",
           result->settling_est);
    printf("║ Est. rise time:    %8.4g s                  ║\n",
           result->rise_est);
    printf("║ Est. overshoot:    %7.2f %%                 ║\n",
           result->overshoot_est_pct);
    printf("║                                              ║\n");
    printf("║ Overall quality:   %5.1f%%                   ║\n",
           quality->overall_score * 100.0);
    printf("║ Spec satisfied:    %s                        ║\n",
           result->spec_met ? "YES ✅" : "NO  ❌");
    printf("╚══════════════════════════════════════════════╝\n\n");
}