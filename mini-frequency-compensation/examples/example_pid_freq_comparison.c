/**
 * example_pid_freq_comparison.c - PID Tuning Methods Comparison
 *
 * Compares three PID tuning methods on a common industrial process:
 *   G(s) = 2 * e^{-0.1s} / (s+1)^3
 *
 * Tuning methods compared:
 *   1. Ziegler-Nichols Ultimate Gain (frequency domain)
 *   2. Phase Margin Specification (PM = 50 deg, wc = 1 rad/s)
 *   3. ZN Less Overshoot variant
 *
 * For each method, the example computes:
 *   - PID parameters (Kp, Ki, Kd)
 *   - Achieved gain/phase margins
 *   - Crossover frequency and bandwidth
 *   - Maximum sensitivity Ms and complementary sensitivity Mt
 *   - Delay margin
 *
 * This demonstrates the tradeoffs between different tuning philosophies
 * in the frequency domain.
 *
 * Reference:
 *   - Astrom & Hagglund (2006), Ch.3-4
 *   - Vilanova & Visioli (2012)
 */
#include "freq_compensator.h"
#include "pid_freq_design.h"
#include "compensator_bode.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void analyze_pid(const char *label, PIDController *pid,
                         TransferFunction *plant,
                         const double *omegas, size_t n) {
    if (!pid) {
        printf("  %s: DESIGN FAILED\n", label);
        return;
    }

    printf("  === %s ===\n", label);
    printf("    Kp=%.6g  Ki=%.6g  Kd=%.6g\n", pid->Kp, pid->Ki, pid->Kd);
    printf("    Ti=%.6g  Td=%.6g\n", pid->Ti, pid->Td);

    TransferFunction *ctf = pid_to_tf(pid, 1);
    TransferFunction *loop = tf_series(plant, ctf);

    double pm, gm, wc;
    compute_loop_margins_from_tf(loop, &pm, &gm, &wc);

    printf("    Phase Margin: %.2f deg\n", pm * 180.0 / M_PI);
    printf("    Gain Margin:  %.2f dB\n", gm);
    printf("    Crossover:    %.4f rad/s\n", wc);
    printf("    Bandwidth:    %.4f rad/s\n", compute_bandwidth_from_loop(wc, pm));
    printf("    Delay Margin: %.4f ms\n", compute_delay_margin(pm, wc) * 1000.0);

    /* Compute Ms, Mt */
    FrequencyResponse *fr = freqresp_alloc(n);
    tf_frequency_response(loop, omegas, n, fr);
    double max_S = 0.0, max_T = 0.0;
    for (size_t i = 0; i < n; i++) {
        double complex L = fr->real_part[i] + I * fr->imag_part[i];
        double Smag = cabs(1.0 / (1.0 + L));
        double Tmag = cabs(L / (1.0 + L));
        if (Smag > max_S) max_S = Smag;
        if (Tmag > max_T) max_T = Tmag;
    }
    printf("    Max Sensitivity Ms:  %.4f\n", max_S);
    printf("    Max Comp Sens Mt:    %.4f\n", max_T);

    /* Steady-state: Kv for ramp tracking */
    /* Kv = lim s->0 s*G(s)*C(s) = G(0)*Ki */
    double G0 = tf_eval_magnitude(plant, 1e-6);
    double Kv = G0 * pid->Ki;
    printf("    Velocity constant Kv: %.4f\n", Kv);
    printf("    ess to unit ramp:     %.6f\n", 1.0 / (Kv > 1e-15 ? Kv : 1e-15));

    freqresp_free(fr);
    tf_free(ctf);
    tf_free(loop);
    printf("\n");
}

int main(void) {
    printf("============================================================\n");
    printf("  PID TUNING METHODS — FREQUENCY DOMAIN COMPARISON\n");
    printf("  Plant: G(s) = 2 / (s+1)^3  (third-order process)\n");
    printf("============================================================\n\n");

    /* Create plant: G(s) = 2/(s+1)^3 */
    /* Poles at s=-1 (triple pole) */
    double pr[] = {-1.0, -1.0, -1.0}, pi[] = {0.0, 0.0, 0.0};
    TransferFunction *plant = tf_create_from_pz(pr, pi, 3, NULL, NULL, 0, 2.0);
    if (!plant) {
        printf("ERROR: Plant creation failed.\n");
        return 1;
    }

    printf("--- Plant Analysis ---\n");
    tf_print(plant);

    double pm_raw, gm_raw, wc_raw;
    compute_loop_margins_from_tf(plant, &pm_raw, &gm_raw, &wc_raw);
    printf("  Uncompensated PM: %.2f deg, GM: %.2f dB, wc: %.4f\n",
           pm_raw * 180.0 / M_PI, gm_raw, wc_raw);
    printf("\n");

    /* Frequency vector for analysis */
    size_t n = 500;
    double *omegas = (double *)malloc(n * sizeof(double));
    generate_log_space(omegas, n, 0.01, 100.0);

    /* Method 1: Ziegler-Nichols Ultimate Gain */
    printf("--- Method 1: Ziegler-Nichols Frequency Response ---\n");
    double Ku, Tu;
    if (pid_zn_ultimate_gain(plant, &Ku, &Tu) == 0) {
        printf("  Ultimate Gain Ku: %.4f\n", Ku);
        printf("  Ultimate Period Tu: %.4f s\n", Tu);
        printf("  w_180: %.4f rad/s\n", 2.0 * M_PI / Tu);
    } else {
        printf("  WARNING: Could not find ultimate gain (plant may be always stable)\n");
    }
    printf("\n");

    PIDController *zn_classic  = pid_zn_classic(plant, "PID");
    PIDController *zn_less     = pid_zn_some_overshoot(plant, "PID");
    PIDController *zn_no       = pid_zn_no_overshoot(plant, "PID");
    PIDController *pm_pid      = pid_pm_design_auto(plant, 1.0, 50.0 * M_PI / 180.0);

    /* Analyze all methods */
    printf("--- Comparison of PID Tuning Methods ---\n\n");
    analyze_pid("ZN Classic (PID)", zn_classic, plant, omegas, n);
    analyze_pid("ZN Less Overshoot (PID)", zn_less, plant, omegas, n);
    analyze_pid("ZN No Overshoot (PID)", zn_no, plant, omegas, n);
    analyze_pid("Phase Margin Method (PM=50, wc=1.0)", pm_pid, plant, omegas, n);

    /* Comparison summary */
    printf("--- Summary ---\n");
    printf("  ZN Classic:       Aggressive, fastest response, may overshoot\n");
    printf("  ZN Less Overshoot: Moderate tuning, balanced performance\n");
    printf("  ZN No Overshoot:  Conservative, slow but no overshoot\n");
    printf("  PM Method:        Direct frequency spec, tunable to requirements\n");

    /* Cleanup */
    pid_free(zn_classic);
    pid_free(zn_less);
    pid_free(zn_no);
    pid_free(pm_pid);
    free(omegas);
    tf_free(plant);

    printf("\n============================================================\n");
    printf("  PID Frequency Comparison Complete.\n");
    printf("============================================================\n");
    return 0;
}
