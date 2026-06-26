/**
 * @file example_flexible_structure.c
 * @brief Flexible Structure Control: Nyquist analysis of a system with
 *        lightly damped resonant modes. Demonstrates robustness assessment.
 *
 * L(s) = K * wn^2 / (s * (s^2 + 2*zeta*wn*s + wn^2))
 * Represents a flexible robotic arm or satellite with structural resonance.
 */
#include <stdio.h>
#include "nyquist_core.h"
#include "nyquist_stability.h"
#include "nyquist_analysis.h"
#include "nyquist_design.h"

int main(void) {
    printf("=== Flexible Structure Nyquist Analysis ===

");

    /* Flexible mode: wn=20 rad/s, zeta=0.05 (very lightly damped) */
    nyq_system_t flex;
    nyq_system_init(&flex);
    flex.gain = 200.0;
    nyq_system_add_pole(&flex, NYQ_CMPLX(0.0, 0.0), 1);
    double wd = 20.0 * sqrt(1.0 - 0.05*0.05);
    nyq_system_add_pole(&flex, NYQ_CMPLX(-1.0, wd), 1);
    nyq_system_add_pole(&flex, NYQ_CMPLX(-1.0, -wd), 1);

    printf("Flexible structure model (zeta=0.05, wn=20):
");
    nyq_system_print(&flex, stdout);

    nyq_plot_t plot;
    nyq_plot_init(&plot, &flex);
    nyq_plot_compute_auto(&plot, 1e-2, 1e2, 500);

    nyq_stability_result_t result;
    nyq_stability_criterion(&flex, &plot, &result);
    printf("
Stable: %s
", result.is_stable ? "YES" : "NO");

    /* Robustness: check disk margin */
    double dm, ww;
    nyq_disk_margin(&plot, &dm, &ww);
    printf("Disk margin: %.4f at %.4f rad/s
", dm, ww);

    /* Check if lead compensator can improve margins */
    double Kc, zc, pc;
    nyq_design_lead(&flex, 45.0, 5.0, 5.0, &Kc, &zc, &pc);
    printf("Lead compensator: Kc=%.4f, zc=%.4f, pc=%.4f
", Kc, zc, pc);

    /* Verify lead design */
    double achieved_PM, achieved_wgc;
    nyq_verify_lead(&flex, Kc, zc, pc, &achieved_PM, &achieved_wgc);
    printf("Compensated: PM=%.1f deg, wgc=%.4f rad/s
", achieved_PM, achieved_wgc);

    nyq_plot_free(&plot);
    return 0;
}
