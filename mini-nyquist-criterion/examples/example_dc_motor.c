/**
 * @file example_dc_motor.c
 * @brief DC Motor Stability Analysis using Nyquist Criterion.
 *
 * Demonstrates the complete Nyquist stability analysis pipeline on a
 * DC motor model: L(s) = K / (s * (J*s + B) * (L*s + R))
 *
 * Build: make examples && ./build/example_example_dc_motor
 */
#include <stdio.h>
#include "nyquist_core.h"
#include "nyquist_stability.h"
#include "nyquist_analysis.h"

int main(void) {
    printf("=== DC Motor Nyquist Stability Analysis ===

");

    /* DC Motor: L(s) = 100 / (s * (0.5s+1) * (0.1s+1))
     * Poles: 0, -2, -10. Gain K=100 */
    nyq_system_t motor;
    nyq_system_init(&motor);
    motor.gain = 100.0;
    nyq_system_add_pole(&motor, NYQ_CMPLX(0.0, 0.0), 1);
    nyq_system_add_pole(&motor, NYQ_CMPLX(-2.0, 0.0), 1);
    nyq_system_add_pole(&motor, NYQ_CMPLX(-10.0, 0.0), 1);

    printf("Plant model:
");
    nyq_system_print(&motor, stdout);

    /* Compute Nyquist plot */
    nyq_plot_t plot;
    nyq_plot_init(&plot, &motor);
    int n = nyq_plot_compute_auto(&plot, 1e-3, 1e3, 500);
    printf("
Nyquist plot: %d points computed
", n);

    /* Stability analysis */
    nyq_stability_result_t result;
    nyq_stability_criterion(&motor, &plot, &result);
    printf("
Stability Result:
");
    printf("  N (encirclements): %d
", result.N);
    printf("  P (open-loop RHP): %d
", result.P);
    printf("  Z (closed-loop RHP): %d
", result.Z);
    printf("  Stable: %s
", result.is_stable ? "YES" : "NO");

    nyq_plot_print(&plot, stdout);

    /* Analysis report */
    nyq_analysis_report(&motor, &plot, stdout);

    nyq_plot_free(&plot);
    return 0;
}
