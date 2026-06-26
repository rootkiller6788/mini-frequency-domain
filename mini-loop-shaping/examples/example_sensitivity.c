/**
 * example_sensitivity.c - Sensitivity Analysis and Bode Integral Demo
 *
 * Demonstrates the Bode sensitivity integral (waterbed effect) and
 * Poisson integral constraints using a simple integrator plant.
 *
 * Shows that:
 *   - Sensitivity S = 1/(1+L) and complementary T = L/(1+L)
 *   - S + T = 1 at all frequencies
 *   - The Bode integral constrains the waterbed effect
 *   - RHP zeros impose minimum sensitivity peaks
 *
 * Reference: Doyle, Francis, Tannenbaum (1992), Ch.6;
 *   Freudenberg & Looze (1985), IEEE TAC.
 */
#include "loop_transfer.h"
#include "sensitivity_analysis.h"
#include "loop_shape_design.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("============================================================\n");
    printf("  Example: Sensitivity Analysis and Bode Integral\n");
    printf("============================================================\n\n");

    /* Simple plant: integrator with gain 5 */
    TransferFunction *L = tf_create_integrator(5.0);
    printf("Loop transfer: L(s) = 5/s\n\n");

    size_t n = 200;
    double omegas[200];
    generate_log_space(omegas, n, -3.0, 3.0);

    FrequencyResponse *Lfr = freqresp_alloc(n);
    FrequencyResponse *Sfr = freqresp_alloc(n);
    FrequencyResponse *Tfr = freqresp_alloc(n);

    tf_frequency_response(L, omegas, n, Lfr);
    sensitivity_compute_S(Lfr, Sfr);
    sensitivity_compute_T(Lfr, Tfr);

    /* Peak values */
    double Ms = sensitivity_peak(Sfr);
    double Mt = complementary_peak(Tfr);
    double wB = complementary_bandwidth_find(Tfr);

    printf("Sensitivity peak Ms = %.3f\n", Ms);
    printf("Complementary peak Mt = %.3f\n", Mt);
    printf("Closed-loop bandwidth (|T|=-3dB) = %.3f rad/s\n\n", wB);

    /* Verify S + T = 1 at sample frequencies */
    printf("Verifying S+T=1 at sample frequencies:\n");
    printf("  omega=%.2f: |S|=%.4f |T|=%.4f |S+T|approx=%.4f\n",
           0.01, Sfr->magnitude[5], Tfr->magnitude[5],
           fabs(Sfr->magnitude[5] + Tfr->magnitude[5]));

    /* Bode integral */
    BodeIntegralResult bi_result;
    bode_integral_compute(Sfr, NULL, 0, &bi_result);
    bode_integral_print(&bi_result);

    /* Demonstrate waterbed: push |S| down at low freq */
    printf("\n--- Waterbed Effect Demonstration ---\n");
    BodeIntegralResult before, after;
    waterbed_demonstrate(Sfr, 0.001, 0.1, 0.5, &before, &after);
    printf("Before push: +Area=%.4f -Area=%.4f integral=%.4f\n",
           before.positive_area, before.negative_area,
           before.integral_numerical);
    printf("After push:  +Area=%.4f -Area=%.4f\n",
           after.positive_area, after.negative_area);
    printf("(Pushing |S| down reduces negative_area, increases positive_area)\n");

    /* Poisson constraint for RHP zero */
    printf("\n--- Poisson RHP Zero Constraint ---\n");
    PoissonZeroConstraint pz;
    poisson_zero_constraint(Sfr, 0.5, 0.0, &pz);
    poisson_zero_print(&pz);
    printf("A RHP zero at s=%.1f forces Ms >= %.3f\n",
           pz.z_real, pz.min_sensitivity_peak);

    freqresp_free(Lfr); freqresp_free(Sfr); freqresp_free(Tfr);
    tf_free(L);

    return 0;
}
