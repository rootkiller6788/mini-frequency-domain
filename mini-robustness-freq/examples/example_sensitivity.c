/**
 * example_sensitivity.c — Sensitivity Functions & Waterbed Effect Demo
 *
 * Demonstrates the fundamental limitations imposed by the Bode
 * sensitivity integral (waterbed effect) through numerical
 * experiments on three systems:
 *
 *   1. L1(s) = ω_c/s (pure integrator) — no waterbed (pole excess=0)
 *   2. L2(s) = ω_c²/(s(s+2ω_c)) — mild waterbed (pole excess=2)
 *   3. L3(s) = ω_c³/(s(s+ω_c)²) — pronounced waterbed (pole excess=3)
 *
 * For each system, computes:
 *   - S(jω) and T(jω)
 *   - Bode integral value
 *   - Waterbed decomposition (reduction vs amplification areas)
 *   - Sensitivity trade-off visualization data
 *
 * Course Mapping:
 *   - MIT 6.302: Bode integral, fundamental limitations
 *   - Stanford ENGR210B: Sensitivity shaping constraints
 *   - Cambridge 4F2: Fundamental limitations
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

#include "../include/robustness_freq.h"
#include "../include/sensitivity_functions.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * Build L(s), S(s), T(s) for a given loop transfer function.
 */
static void build_system(double complex (*L_func)(double w, double wc),
                          double wc, int n_pts,
                          FreqResponse **L_out,
                          FreqResponse **S_out,
                          FreqResponse **T_out)
{
    FreqRange range = { -3.0, 3.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    FreqResponse *L = freqresponse_alloc(n);
    FreqResponse *S = freqresponse_alloc(n);
    FreqResponse *T = freqresponse_alloc(n);

    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        L->omega[i] = w;
        L->response[i] = L_func(w, wc);

        double complex one_plus_L = 1.0 + L->response[i];
        S->omega[i] = w;
        S->response[i] = 1.0 / one_plus_L;
        T->omega[i] = w;
        T->response[i] = L->response[i] / one_plus_L;
    }

    *L_out = L;
    *S_out = S;
    *T_out = T;
    free(omegas);
}

/* System 1: Pure integrator L = ω_c/s (pole excess = 1) */
static double complex L1_func(double w, double wc)
{
    return wc / (I * w);
}

/* System 2: Second-order L = ω_c²/(s(s+2ω_c)) (pole excess = 2) */
static double complex L2_func(double w, double wc)
{
    double complex s = I * w;
    return (wc * wc) / (s * (s + 2.0 * wc));
}

/* System 3: Third-order L = ω_c³/(s(s+ω_c)²) (pole excess = 3) */
static double complex L3_func(double w, double wc)
{
    double complex s = I * w;
    double complex den = s * (s + wc) * (s + wc);
    return (wc * wc * wc) / den;
}

/**
 * Print sensitivity analysis for one system.
 */
static void run_sensitivity_analysis(const char *name,
                                      double complex (*L_func)(double, double),
                                      double wc)
{
    printf("\n============================================================\n");
    printf("  %s\n", name);
    printf("  Crossover frequency ω_c = %.2f rad/s\n", wc);
    printf("============================================================\n");

    FreqResponse *L, *S, *T;
    build_system(L_func, wc, 500, &L, &S, &T);

    /* Compute Bode integral */
    BodeIntegralResult bode_result;
    compute_bode_integral(S, NULL, 0, &bode_result);

    printf("\n--- Bode Sensitivity Integral ---\n");
    printf("  ∫ ln|S| dω  = %+.6f\n", bode_result.bode_integral);
    printf("  Theoretical = %+.6f (for stable L with pole excess ≥ 2)\n",
           bode_result.theoretical_value);
    printf("  |Error|     = %.6f\n", bode_result.abs_error);

    /* Waterbed decomposition */
    WaterbedAnalysis wb;
    analyze_waterbed(S, &wb);

    printf("\n--- Waterbed Decomposition ---\n");
    printf("  Reduction area (|S|<1):    %+.6f\n", wb.area_reduction);
    printf("  Amplification area (|S|>1): %+.6f\n", wb.area_amplification);
    printf("  Net balance:               %+.6f\n", wb.net_balance);
    printf("  Waterbed balanced?         %s\n",
           wb.is_balanced ? "YES (within tolerance)" : "NO (check frequency range)");
    printf("  Crossover |S|=1 at ω ≈     %.4f rad/s\n", wb.omega_crossover);

    /* Sensitivity peaks */
    double max_S = 0.0, max_T = 0.0;
    double w_Ms = 0.0, w_Mt = 0.0;
    for (size_t i = 0; i < S->n; i++) {
        double magS = cabs(S->response[i]);
        double magT = cabs(T->response[i]);
        if (magS > max_S) { max_S = magS; w_Ms = S->omega[i]; }
        if (magT > max_T) { max_T = magT; w_Mt = T->omega[i]; }
    }

    printf("\n--- Peak Sensitivity ---\n");
    printf("  Ms = max|S| = %.4f at ω = %.4f rad/s\n", max_S, w_Ms);
    printf("  Mt = max|T| = %.4f at ω = %.4f rad/s\n", max_T, w_Mt);

    /* Phase margin estimate from Ms (circle criterion) */
    double pm_est_rad = 2.0 * asin(1.0 / (2.0 * max_S));
    printf("  PM estimate from Ms: %.1f deg (via circle criterion)\n",
           pm_est_rad * 180.0 / M_PI);

    /* Print sample points around crossover for understanding */
    printf("\n--- Frequency Response Samples (around ω_c) ---\n");
    printf("  %-12s  %-12s  %-12s  %-12s\n", "ω [rad/s]", "|L(jω)|", "|S(jω)|", "|T(jω)|");
    printf("  %-12s  %-12s  %-12s  %-12s\n", "----------", "----------", "----------", "----------");

    size_t n = S->n;
    int printed = 0;
    for (size_t i = 0; i < n && printed < 7; i++) {
        if (S->omega[i] >= 0.1 * wc && S->omega[i] <= 10.0 * wc) {
            double magL = cabs(L->response[i]);
            double magS = cabs(S->response[i]);
            double magT = cabs(T->response[i]);

            /* Only print a subset of points */
            if (i % (n / 15) == 0 || printed < 2 ||
                (S->omega[i] >= 0.5*wc && S->omega[i] <= 2.0*wc)) {
                printf("  %-12.4f  %-12.4f  %-12.4f  %-12.4f\n",
                       S->omega[i], magL, magS, magT);
                printed++;
            }
        }
    }

    freqresponse_free(L);
    freqresponse_free(S);
    freqresponse_free(T);
}

int main(void)
{
    printf("============================================================\n");
    printf("  SENSITIVITY FUNCTIONS & WATERBED EFFECT DEMONSTRATION    \n");
    printf("  mini-robustness-freq · Frequency Domain Robustness       \n");
    printf("============================================================\n");

    printf("\nThe Bode Sensitivity Integral (Bode, 1945) states that\n");
    printf("for any stable L(s) with relative degree ≥ 2:\n\n");
    printf("    ∫₀^∞ ln|S(jω)| dω = 0\n\n");
    printf("This is the WATERBED EFFECT:\n");
    printf("  • Sensitivity reduction at some frequencies (|S|<1)\n");
    printf("  • MUST be compensated by amplification elsewhere (|S|>1)\n");
    printf("  • The TOTAL AREA under ln|S| is exactly zero\n\n");
    printf("We demonstrate this on three systems with increasing\n");
    printf("pole excess (roll-off rate).\n");

    /* System 1: Pure integrator — Bode integral ≠ 0 (pole excess = 1) */
    run_sensitivity_analysis(
        "System 1: L(s) = ω_c/s (Integrator, pole excess = 1)",
        L1_func, 10.0);

    /* System 2: Second-order — Bode integral = 0 (pole excess = 2) */
    run_sensitivity_analysis(
        "System 2: L(s) = ω_c²/(s(s+2ω_c)) (pole excess = 2)",
        L2_func, 10.0);

    /* System 3: Third-order — Bode integral = 0 (pole excess = 3) */
    run_sensitivity_analysis(
        "System 3: L(s) = ω_c³/(s(s+ω_c)²) (pole excess = 3)",
        L3_func, 10.0);

    printf("\n============================================================\n");
    printf("  KEY INSIGHTS:\n");
    printf("  1. With pole excess ≥ 2, ∫ln|S| = 0 is an inviolable law.\n");
    printf("  2. To reduce sensitivity at low ω (|S|<1), you MUST\n");
    printf("     accept amplification at higher ω.\n");
    printf("  3. The taller and narrower the reduction, the taller\n");
    printf("     and broader the amplification must be.\n");
    printf("  4. This is why pushing bandwidth ↑ inevitably increases Ms.\n");
    printf("============================================================\n");

    return 0;
}
