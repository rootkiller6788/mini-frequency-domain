/**
 * example_flexible_beam.c - Flexible Beam Control via Loop Shaping
 *
 * Demonstrates loop shaping for a plant with a flexible mode
 * resonance, which imposes bandwidth limitations.
 *
 * Plant: G(s) = K * (s^2 + 2*z1*w1*s + w1^2)
 *                / (s^2 * (s^2 + 2*z2*w2*s + w2^2))
 *
 * With non-minimum-phase zeros from the flexible mode,
 * the achievable bandwidth is constrained by the RHP zero location.
 *
 * Reference: Skogestad & Postlethwaite (2005), Ch.5;
 *   Freudenberg & Looze (1985), IEEE TAC.
 */
#include "loop_shape_design.h"
#include "loop_transfer.h"
#include "sensitivity_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("============================================================\n");
    printf("  Example: Flexible Beam Control via Loop Shaping\n");
    printf("============================================================\n\n");

    double K = 1.0;
    double w1 = 10.0, z1 = 0.05;
    double w2 = 100.0, z2 = 0.02;
    double target_bw = 8.0;

    printf("Plant: Flexible beam with resonance at %.1f rad/s\n", w1);
    printf("Target bandwidth: %.1f rad/s\n\n", target_bw);

    LoopShapeDesign *design = loop_shape_design_for_flexible(
        K, w1, z1, w2, z2, target_bw);

    double omegas[200];
    generate_log_space(omegas, 200, -2.0, 3.0);

    (void)loop_shape_design_run(design, omegas, 200);

    print_loop_shape_report(design);

    /* Show sensitivity constraint from flexible mode zeros */
    if (design->loop != NULL) {
        FrequencyResponse *Lfr = freqresp_alloc(200);
        FrequencyResponse *Sfr = freqresp_alloc(200);
        FrequencyResponse *Tfr = freqresp_alloc(200);

        tf_frequency_response(design->loop, omegas, 200, Lfr);
        sensitivity_compute_S(Lfr, Sfr);
        sensitivity_compute_T(Lfr, Tfr);

        double Ms = sensitivity_peak(Sfr);
        double wB = complementary_bandwidth_find(Tfr);

        printf("\n--- Achieved Sensitivity Characteristics ---\n");
        printf("  Sensitivity peak Ms = %.3f\n", Ms);
        printf("  Closed-loop bandwidth = %.3f rad/s\n", wB);

        BodeIntegralResult bi;
        bode_integral_compute(Sfr, NULL, 0, &bi);
        bode_integral_print(&bi);

        freqresp_free(Lfr); freqresp_free(Sfr); freqresp_free(Tfr);
    }

    loop_shape_design_free(design);
    return 0;
}
