/**
 * example_servo_lead_lag.c - Position Servo with Lead-Lag Compensation
 *
 * Demonstrates lead-lag compensator design for a position servo system.
 * The servo transfer function (motor + gear + inertia):
 *   G(s) = 500 / (s * (s+5) * (s+20))
 *
 * This is a type-1 third-order system requiring both:
 *   - Phase margin improvement (lead action)
 *   - Low-frequency gain increase (lag action)
 *
 * Design Specifications:
 *   - Phase margin >= 45 degrees
 *   - Crossover frequency ≈ 10 rad/s
 *   - DC gain boost of at least 15 (reduce steady-state error)
 *
 * This example demonstrates the sequential lead-lag design procedure
 * as taught in classical control courses.
 *
 * Reference:
 *   - Ogata (2010), Example 9.5, pp. 610-618
 *   - Nise (2015), Example 11.4, pp. 670-678
 */
#include "freq_compensator.h"
#include "lead_compensator.h"
#include "lag_compensator.h"
#include "lead_lag_compensator.h"
#include "compensator_bode.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("============================================================\n");
    printf("  POSITION SERVO — LEAD-LAG COMPENSATION\n");
    printf("  Plant: G(s) = 500 / (s * (s+5) * (s+20))\n");
    printf("============================================================\n\n");

    /* Step 1: Create plant */
    printf("--- Step 1: Plant Model ---\n");
    double pr[] = {0.0, -5.0, -20.0}, pi[] = {0.0, 0.0, 0.0};
    TransferFunction *servo = tf_create_from_pz(pr, pi, 3, NULL, NULL, 0, 500.0);
    tf_print(servo);
    printf("\n");

    /* Step 2: Analyze uncompensated system */
    printf("--- Step 2: Uncompensated Analysis ---\n");
    size_t n = 500;
    double *omegas = (double *)malloc(n * sizeof(double));
    generate_log_space(omegas, n, 0.01, 500.0);

    double pm_raw, gm_raw, wc_raw;
    compute_loop_margins_from_tf(servo, &pm_raw, &gm_raw, &wc_raw);
    printf("  Phase Margin: %.2f deg\n", pm_raw * 180.0 / M_PI);
    printf("  Gain Margin: %.2f dB\n", gm_raw);
    printf("  Crossover: %.4f rad/s\n", wc_raw);
    printf("  DC Gain at w=0.01: %.4f (%.2f dB)\n",
           tf_eval_magnitude(servo, 0.01),
           20.0 * log10(tf_eval_magnitude(servo, 0.01)));
    printf("\n");

    /* Step 3: Design lead-lag compensator */
    printf("--- Step 3: Lead-Lag Compensator Design ---\n");
    double PM_target = 45.0 * M_PI / 180.0;
    double omega_c_target = 10.0;
    double boost_target = 15.0;

    LeadLagCompensator *ll = lead_lag_design_for_plant(
        servo, omega_c_target, PM_target, boost_target);
    if (!ll) {
        printf("ERROR: Lead-lag design failed.\n");
        free(omegas); tf_free(servo);
        return 1;
    }
    lead_lag_print(ll);

    /* Step 4: Analyze compensated loop */
    printf("--- Step 4: Compensated Analysis ---\n");
    TransferFunction *ctf = lead_lag_to_tf(ll);
    TransferFunction *loop = tf_series(servo, ctf);

    double pm, gm, wc;
    compute_loop_margins_from_tf(loop, &pm, &gm, &wc);

    printf("  Phase Margin: %.2f deg (target: %.2f deg)\n",
           pm * 180.0 / M_PI, PM_target * 180.0 / M_PI);
    printf("  Gain Margin:  %.2f dB\n", gm);
    printf("  Crossover:    %.4f rad/s (target: %.4f rad/s)\n", wc, omega_c_target);
    printf("  Bandwidth:    %.4f rad/s\n", compute_bandwidth_from_loop(wc, pm));
    printf("  Delay Margin: %.4f ms\n", compute_delay_margin(pm, wc) * 1000.0);

    /* Low-frequency and high-frequency characteristics */
    printf("\n  DC gain:      %.4f (target: >= %.4f)\n",
           tf_eval_magnitude(loop, 0.001), boost_target);
    printf("  HF gain at 500 rad/s: %.4f\n",
           tf_eval_magnitude(loop, 500.0));

    /* Step 5: Decompose and verify lead/lag portions */
    printf("\n--- Step 5: Decomposition Verification ---\n");
    LeadCompensator lead_part;
    LagCompensator lag_part;
    lead_lag_decompose(ll, &lead_part, &lag_part);

    printf("  Lead portion:\n");
    printf("    alpha=%.4f  T1=%.6f  phi_max=%.2f deg\n",
           lead_part.alpha, lead_part.T,
           lead_part.phi_max * 180.0 / M_PI);
    printf("    Phase at wc=%.2f: %.2f deg\n",
           omega_c_target,
           lead_design_phase_at_omega(&lead_part, omega_c_target) * 180.0 / M_PI);

    printf("  Lag portion:\n");
    printf("    beta=%.4f  T2=%.6f  DC boost=%.2f dB\n",
           lag_part.beta, lag_part.T,
           20.0 * log10(lag_part.beta));
    printf("    Phase at wc=%.2f: %.2f deg (penalty)\n",
           omega_c_target,
           lag_design_phase_at_omega(&lag_part, omega_c_target) * 180.0 / M_PI);

    printf("  Separation T2/T1 = %.2f (>=10 is good)\n",
           lead_lag_check_separation(ll));

    /* Step 6: Frequency sweep */
    printf("\n--- Step 6: Frequency Sweep ---\n");
    printf("%12s %10s %10s %10s\n", "omega", "|L|_dB", "phase_deg", "|S|");
    FrequencyResponse *fr = freqresp_alloc(n);
    tf_frequency_response(loop, omegas, n, fr);
    for (size_t i = 0; i < n; i += n/12) {
        double mag_db = 20.0 * log10(fr->magnitude[i]);
        double ph_deg = fr->phase[i] * 180.0 / M_PI;
        /* |S| = 1/|1+L| */
        double complex L = fr->real_part[i] + I * fr->imag_part[i];
        double Smag = cabs(1.0 / (1.0 + L));
        printf("%12.4f %10.2f %10.2f %10.4f\n",
               omegas[i], mag_db, ph_deg, Smag);
    }

    /* Cleanup */
    freqresp_free(fr);
    tf_free(ctf); tf_free(loop);
    lead_lag_free(ll);
    free(omegas);
    tf_free(servo);

    printf("\n============================================================\n");
    printf("  Servo Lead-Lag Compensation Complete.\n");
    printf("============================================================\n");
    return 0;
}
