/**
 * example_dc_motor.c - DC Motor Speed Control via Loop Shaping
 *
 * Demonstrates loop shaping design for a DC motor:
 *   Plant: G(s) = K / (s * (tau*s + 1))
 *   K = 100, tau = 0.05 s
 *
 * Design targets: bandwidth 20 rad/s, phase margin >= 50 deg.
 *
 * Reference: Astrom & Murray (2008), Ch.11; Franklin et al. (2019), Ch.6.
 */
#include "loop_shape_design.h"
#include "loop_transfer.h"
#include "sensitivity_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("============================================================\n");
    printf("  Example: DC Motor Speed Control via Loop Shaping\n");
    printf("============================================================\n\n");

    double K = 100.0, tau = 0.05;
    double target_bw = 20.0, target_pm = 50.0;

    printf("Plant: G(s) = %.1f / (s * (%.2f*s + 1))\n", K, tau);
    printf("Target: bandwidth %.1f rad/s, PM >= %.1f deg\n\n", target_bw, target_pm);

    LoopShapeDesign *design = loop_shape_design_for_dc_motor(
        K, tau, target_bw, target_pm);

    double omegas[150];
    generate_log_space(omegas, 150, -2.0, 3.0);

    int ret = loop_shape_design_run(design, omegas, 150);

    print_loop_shape_report(design);

    printf("\nConclusion: ");
    if (ret == 0)
        printf("Design converged successfully.\n");
    else
        printf("Design did not fully converge within iteration limit.\n");

    loop_shape_design_free(design);
    return 0;
}
