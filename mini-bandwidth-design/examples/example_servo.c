/**
 * example_servo.c — DC Servo Motor Bandwidth Design
 *
 * Demonstrates end-to-end bandwidth design for a DC servo motor.
 * Plant: G(s) = k_t / (J·s² + b·s) — Type-1 second-order.
 *
 * Typical servo parameters (Pittman GM9236):
 *   J = 0.01 kg·m² (rotor inertia)
 *   b = 0.1 N·m·s (viscous damping)
 *   k_t = 0.5 N·m/A (torque constant)
 *
 * Design goal: Achieve 20 rad/s bandwidth with 50° phase margin.
 * Compare lead compensator vs PID controller approaches.
 *
 * Reference:
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6 — DC motor example
 *   - Ogata (2010), Ch.10 — Lead compensator design
 *   - Nise (2019), Ch.9 — PID tuning for servo systems
 */
#include "bandwidth_spec.h"
#include "bandwidth_loop.h"
#include "bandwidth_limits.h"
#include "bandwidth_optimization.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void)
{
    printf("╔══════════════════════════════════════════════╗\n");
    printf("║  Example 1: DC Servo Motor Bandwidth Design  ║\n");
    printf("╚══════════════════════════════════════════════╝\n\n");

    /* DC motor parameters */
    double J = 0.01;
    double b = 0.1;
    double k_t = 0.5;

    printf("DC Motor Parameters:\n");
    printf("  Inertia J = %.3f kg·m²\n", J);
    printf("  Damping b = %.3f N·m·s\n", b);
    printf("  Torque constant k_t = %.3f N·m/A\n", k_t);
    printf("  Plant: G(s) = %.2f / [s·(s + %.1f)]\n\n",
           k_t / J, b / J);

    /* Plant transfer function */
    double poles[] = {0.0, -b/J};
    TransferFunction *G = tf_create(NULL, 0, poles, 2, k_t / J);

    printf("Plant DC behavior:\n");
    printf("  Type: 1 (one integrator → zero steady-state error to step)\n");
    FrequencyResponse G_1 = tf_evaluate(G, 1.0);
    printf("  |G(j·1)| = %.4f  ∠G(j·1) = %.1f°\n\n",
           G_1.magnitude, G_1.phase_deg);

    /* Compute fundamental limits */
    BandwidthSpec spec = bandwidth_spec_default();
    spec.omega_B_target = 20.0;
    spec.omega_B_min = 10.0;
    spec.omega_B_max = 50.0;
    spec.phase_margin_min = 50.0;
    spec.Ms_max = 1.8;

    BandwidthLimits limits = bandwidth_limits_compute(G, &spec);
    printf("Fundamental Bandwidth Limits:\n");
    bandwidth_limits_print(&limits);

    /* Option 1: Lead compensator */
    printf("\n─── Approach 1: Lead Compensator ───\n");
    BwOptimProblem problem;
    memset(&problem, 0, sizeof(problem));
    problem.G = G;
    problem.spec = spec;
    problem.omega_B_initial = 20.0;
    problem.tol = 1e-6;
    problem.max_iters = 50;
    problem.constrain_phase_margin = 1;

    BwOptimResult lead_result = bandwidth_optimize_lead(&problem);
    bw_optim_result_print(&lead_result);

    /* Evaluate lead design */
    if (lead_result.C_opt) {
        TransferFunction *L = tf_series(G, lead_result.C_opt);
        BandwidthResult bw_res;
        bandwidth_result_compute(L, 0.1, 1000.0, 1e-6, &bw_res);

        printf("Closed-loop performance with lead compensator:\n");
        printf("  Bandwidth: %.2f rad/s\n", bw_res.omega_B);
        printf("  Settling time (est): %.3f s\n", bw_res.settling_est);
        printf("  Rise time (est): %.3f s\n", bw_res.rise_est);
        printf("  Overshoot (est): %.1f%%\n\n", bw_res.overshoot_est_pct);

        tf_free(L);
    }

    /* Option 2: PID controller tuned for same bandwidth */
    printf("─── Approach 2: PID Controller (SIMC) ───\n");
    /* Approximate as FOPDT for PID tuning: G(s) ≈ (k_t/b)/[s·(J/b·s+1)]
     * At low frequencies: G(s) ≈ (k_t/b)/s ≈ first-order integrator */
    double k_equiv = k_t / b;
    double tau_equiv = J / b;
    double theta_equiv = 0.001; /* negligible delay for electrical time constant */

    PIDParams pid = pid_simc_tune(k_equiv, tau_equiv, theta_equiv, 20.0);
    printf("PID parameters (SIMC):\n");
    printf("  Kp = %.4f\n", pid.Kp);
    printf("  Ki = %.4f\n", pid.Ki);
    printf("  Kd = %.4f\n\n", pid.Kd);

    TransferFunction *C_pid = pid_to_transfer_function(&pid);
    TransferFunction *L_pid = tf_series(G, C_pid);
    BandwidthResult pid_bw_res;
    bandwidth_result_compute(L_pid, 0.1, 1000.0, 1e-6, &pid_bw_res);

    printf("PID closed-loop performance:\n");
    printf("  Bandwidth: %.2f rad/s\n", pid_bw_res.omega_B);
    printf("  Phase margin: %.1f deg\n", pid_bw_res.phase_margin);
    printf("  Settling time (est): %.3f s\n", pid_bw_res.settling_est);
    printf("  Overshoot (est): %.1f%%\n\n", pid_bw_res.overshoot_est_pct);

    /* Comparison summary */
    printf("═══════════════════════════════════════════\n");
    printf("  Design Comparison Summary:\n");
    printf("  Lead: BW = %.1f rad/s, PM = %.1f deg\n",
           lead_result.omega_B_opt, lead_result.phase_margin);
    printf("  PID:  BW = %.1f rad/s, PM = %.1f deg\n",
           pid_bw_res.omega_B, pid_bw_res.phase_margin);
    printf("═══════════════════════════════════════════\n");

    /* Cleanup */
    bw_optim_result_free(&lead_result);
    tf_free(G);
    tf_free(C_pid);
    tf_free(L_pid);

    return 0;
}