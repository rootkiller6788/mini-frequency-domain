/**
 * @file example_dead_time.c
 * @brief Process Control with Dead Time: Nyquist stability analysis
 *        of a First-Order Plus Time Delay (FOPTD) system.
 *
 * L(s) = K * exp(-tau*s) / (T*s + 1)
 *
 * Demonstrates how time delay causes the Nyquist plot to spiral,
 * eventually encircling the critical point.
 */
#include <stdio.h>
#include "nyquist_core.h"
#include "nyquist_stability.h"
#include "nyquist_analysis.h"

int main(void) {
    printf("=== Dead Time Process Nyquist Analysis ===

");

    /* FOPTD: K=2, T=1s, tau=0.5s */
    nyq_system_t process;
    nyq_system_foptd(&process, 2.0, 1.0, 0.5);
    printf("FOPTD model (K=2, T=1s, tau=0.5s):
");
    nyq_system_print(&process, stdout);

    /* Nyquist analysis */
    nyq_plot_t plot;
    nyq_plot_init(&plot, &process);
    nyq_plot_compute_auto(&plot, 1e-3, 20.0, 500);
    printf("
Nyquist plot: %d points
", plot.num_points);

    nyq_stability_result_t result;
    nyq_stability_criterion(&process, &plot, &result);
    printf("Stable: %s (N=%d, P=%d, Z=%d)
",
           result.is_stable ? "YES" : "NO", result.N, result.P, result.Z);

    /* Margins */
    nyq_margins_t margins;
    nyq_compute_margins(&plot, &margins);
    if (margins.margins_valid) {
        printf("
Stability Margins:
");
        printf("  GM: %.2f dB
", margins.gain_margin_dB);
        printf("  PM: %.2f deg
", margins.phase_margin_deg);
        printf("  Delay margin: %.4f s
", margins.delay_margin);
        printf("  Modulus margin: %.4f
", margins.modulus_margin);
    }

    /* Compute delay margin */
    double tau_max;
    if (nyq_delay_margin(&plot, &tau_max) == 0)
        printf("  Current delay: 0.5s, Max tolerable: %.4f s
", tau_max);

    nyq_plot_free(&plot);
    return 0;
}
