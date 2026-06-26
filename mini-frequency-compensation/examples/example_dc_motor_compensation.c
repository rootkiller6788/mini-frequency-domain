/**
 * example_dc_motor_compensation.c - DC Motor Speed Control Compensation
 *
 * Demonstrates lead compensator design for a DC motor speed control system.
 * The DC motor transfer function (armature-controlled, voltage to speed):
 *   G(s) = K / (s * (tau*s + 1))
 *
 * Parameters (L6 - canonical DC motor from MIT 6.302):
 *   K  = 100 rad/s/V  (gain)
 *   tau = 0.05 s       (electrical/mechanical time constant)
 *
 * Design Specifications:
 *   - Phase margin >= 50 degrees
 *   - Crossover frequency ≈ 20 rad/s
 *   - Steady-state error to unit ramp < 0.01
 *
 * This example shows the complete workflow:
 *   1. Plant analysis (Bode plot, current margins)
 *   2. Lead compensator design
 *   3. Performance verification
 *   4. Comparison of uncompensated vs compensated system
 *
 * Reference:
 *   - Ogata (2010), Example 9.2, pp. 570-575
 *   - Franklin, Powell, Emami-Naeini (2019), Example 6.10, pp. 360-365
 */
#include "freq_compensator.h"
#include "lead_compensator.h"
#include "lag_compensator.h"
#include "compensator_bode.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("============================================================\n");
    printf("  DC MOTOR SPEED CONTROL — FREQUENCY COMPENSATION\n");
    printf("  Plant: G(s) = K / (s * (tau*s + 1))\n");
    printf("  K = 100, tau = 0.05\n");
    printf("============================================================\n\n");

    /* Step 1: Create plant model */
    /* G(s) = 100 / (s*(0.05s+1)) = 2000 / (s*(s+20)) */
    printf("--- Step 1: Plant Model ---\n");
    double pr[] = {0.0, -20.0}, pi[] = {0.0, 0.0};
    TransferFunction *motor = tf_create_from_pz(pr, pi, 2, NULL, NULL, 0, 2000.0);
    tf_print(motor);
    printf("\n");

    /* Step 2: Analyze uncompensated system */
    printf("--- Step 2: Uncompensated Analysis ---\n");
    size_t n = 500;
    double *omegas = (double *)malloc(n * sizeof(double));
    generate_log_space(omegas, n, 0.1, 1000.0);

    FrequencyResponse *fr = freqresp_alloc(n);
    tf_frequency_response(motor, omegas, n, fr);

    double pm, gm, wc, w180;
    compute_loop_margins(fr, n, &pm, &gm, &wc, &w180);
    printf("  Phase Margin: %.2f deg\n", pm * 180.0 / M_PI);
    printf("  Gain Margin: %.2f dB\n", gm);
    printf("  Crossover: %.4f rad/s\n", wc);
    printf("\n");

    /* Step 3: Design lead compensator */
    printf("--- Step 3: Lead Compensator Design ---\n");
    double PM_desired = 50.0 * M_PI / 180.0;
    double omega_c_target = 20.0;

    LeadCompensator *lead = lead_design_for_plant(motor, omega_c_target, PM_desired);
    if (!lead) {
        printf("ERROR: Lead design failed.\n");
        freqresp_free(fr); free(omegas); tf_free(motor);
        return 1;
    }
    lead_print(lead);

    /* Step 4: Analyze compensated system */
    printf("--- Step 4: Compensated Analysis ---\n");
    TransferFunction *comp = lead_to_tf(lead);
    TransferFunction *loop = tf_series(motor, comp);

    FrequencyResponse *fr_comp = freqresp_alloc(n);
    tf_frequency_response(loop, omegas, n, fr_comp);

    double pm_c, gm_c, wc_c, w180_c;
    compute_loop_margins(fr_comp, n, &pm_c, &gm_c, &wc_c, &w180_c);

    printf("  Phase Margin: %.2f deg  (was %.2f deg)  ΔPM = +%.2f deg\n",
           pm_c * 180.0 / M_PI, pm * 180.0 / M_PI,
           (pm_c - pm) * 180.0 / M_PI);
    printf("  Gain Margin:  %.2f dB   (was %.2f dB)\n", gm_c, gm);
    printf("  Crossover:    %.4f rad/s (target: %.4f rad/s)\n", wc_c, omega_c_target);
    printf("  Bandwidth:    %.4f rad/s\n", compute_bandwidth_from_loop(wc_c, pm_c));
    printf("  Delay Margin: %.4f ms\n", compute_delay_margin(pm_c, wc_c) * 1000.0);

    /* Step 5: Frequency response comparison */
    printf("\n--- Step 5: Bode Comparison ---\n");
    printf("%12s %12s %12s %12s %12s\n",
           "omega", "|G|_dB", "|C|_dB", "|L|_dB", "phase_L");
    for (size_t i = 0; i < n; i += n/15) {
        double w = omegas[i];
        double Gmag = fr->magnitude[i];
        double Cmag = tf_eval_magnitude(comp, w);
        double Lmag = fr_comp->magnitude[i];
        double Lphase = fr_comp->phase[i];
        printf("%12.4f %12.2f %12.2f %12.2f %12.2f\n",
               w, 20*log10(Gmag), 20*log10(Cmag),
               20*log10(Lmag), Lphase*180.0/M_PI);
    }

    /* Step 6: Steady-state error analysis */
    printf("\n--- Step 6: Steady-State Error ---\n");
    /* For a type-1 system, ess to ramp = 1/Kv where Kv = lim s->0 s*G(s)*C(s) */
    double Kv = motor->gain * lead->K;
    printf("  Velocity error constant Kv = %.4f\n", Kv);
    printf("  ess to unit ramp = %.6f\n", 1.0 / Kv);

    /* Cleanup */
    tf_free(comp); tf_free(loop);
    freqresp_free(fr); freqresp_free(fr_comp);
    free(omegas);
    lead_free(lead);
    tf_free(motor);

    printf("\n============================================================\n");
    printf("  DC Motor Compensation Complete.\n");
    printf("============================================================\n");
    return 0;
}
