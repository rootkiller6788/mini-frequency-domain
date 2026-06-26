/**
 * example_margins.c — End-to-End Robustness Margin Analysis
 *
 * Demonstrates complete robustness analysis for several benchmark
 * systems commonly studied in classical control courses.
 *
 * Systems analyzed:
 *   System A: Double integrator L(s) = k / s²  (e.g., satellite attitude)
 *   System B: DC motor L(s) = k / (s(τs+1))  (Type-I second order)
 *   System C: Flexible structure L(s) = k(s+a)/(s²(s+b))
 *
 * For each system, computes:
 *   - Gain/phase/delay/vector/disk margins
 *   - Peak sensitivity and complementary sensitivity
 *   - Stability classification
 *
 * Course Mapping:
 *   - MIT 6.302: Margin analysis for typical compensator designs
 *   - Stanford ENGR105: Gain/phase margin interpretation
 *   - ETH 151-0591: Robustness analysis in frequency domain
 *   - 清华 自动控制原理: 稳定裕度分析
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
 * Build frequency response for L(s) on log-spaced grid.
 *
 * @param tf_func    Function pointer: L(jω) = f(jω; params)
 * @param params     Array of up to 4 parameters [k, a, b, c]
 * @param log_min    log10 of minimum frequency
 * @param log_max    log10 of maximum frequency
 * @param n_pts      Number of frequency points
 * @return           Allocated FreqResponse (caller must free)
 */
typedef double complex (*tf_func_t)(double w, const double params[4]);

static FreqResponse *build_freq_response(tf_func_t f, const double params[4],
                                          double log_min, double log_max,
                                          int n_pts)
{
    FreqRange range = { log_min, log_max, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    FreqResponse *L = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        L->omega[i] = omegas[i];
        L->response[i] = f(omegas[i], params);
    }
    free(omegas);
    return L;
}

/* System A: Double integrator L(s) = k / s² */
static double complex tf_double_int(double w, const double p[4])
{
    double k = p[0];
    double complex s = I * w;
    return k / (s * s);
}

/* System B: DC motor L(s) = k / (s(τs+1)) */
static double complex tf_dc_motor(double w, const double p[4])
{
    double k = p[0], tau = p[1];
    double complex s = I * w;
    return k / (s * (tau * s + 1.0));
}

/* System C: Flexible structure L(s) = k(s+a)/(s²(s+b)) */
static double complex tf_flexible(double w, const double p[4])
{
    double k = p[0], a = p[1], b = p[2];
    double complex s = I * w;
    return k * (s + a) / (s * s * (s + b));
}

/**
 * Analyze one system and print results.
 */
static void analyze_system(const char *name, const char *description,
                            tf_func_t tf, const double params[4],
                            double log_min, double log_max, int n_pts,
                            int rhs_poles)
{
    printf("\n");
    printf("┌──────────────────────────────────────────────────────────┐\n");
    printf("│  %-54s │\n", name);
    printf("│  %-54s │\n", description);
    printf("└──────────────────────────────────────────────────────────┘\n");

    FreqResponse *L = build_freq_response(tf, params,
                                           log_min, log_max, n_pts);

    RobustnessReport report;
    robustness_analyze(L, &report);

    print_robustness_report(&report);

    /* Also compute sensitivity functions and show peaks */
    SensitivitySet *set = sensitivity_set_alloc(L->n);
    compute_sensitivity_set(L, set);

    SensitivityPeaks peaks;
    compute_sensitivity_peaks(set, &peaks);

    printf("\n--- Sensitivity Peaks ---\n");
    printf("  Ms  = %.4f at ω = %.4f rad/s\n", peaks.Ms, peaks.omega_Ms);
    printf("  Mt  = %.4f at ω = %.4f rad/s\n", peaks.Mt, peaks.omega_Mt);

    /* Compare with margin-based guarantees */
    double S_at_wc;
    compute_crossover_constraints(report.gm_pm.phase_margin_deg, &S_at_wc);
    printf("  |S(ω_c)| from PM: %.4f (analytical)\n", S_at_wc);

    /* Stability verdict with knowledge of open-loop RHP poles */
    const char *verdict = classify_stability_from_margins(&report, rhs_poles);
    printf("\n  >>> Final Verdict: %s <<<\n", verdict);

    sensitivity_set_free(set);
    freqresponse_free(L);
}

int main(void)
{
    printf("============================================================\n");
    printf("  ROBUSTNESS MARGIN ANALYSIS — BENCHMARK SYSTEMS           \n");
    printf("  mini-robustness-freq · Frequency Domain Robustness       \n");
    printf("============================================================\n");

    /* ── System A: Double Integrator ── */
    {
        double p[4] = { 4.0, 0.0, 0.0, 0.0 }; /* k=4 */
        analyze_system(
            "System A: Double Integrator",
            "L(s) = 4/s² — Satellite attitude (simplified)",
            tf_double_int, p, -2.0, 2.0, 500, 0
        );
    }

    /* ── System B: DC Motor ── */
    {
        /* Typical DC motor: k=10, τ=0.05s */
        double p[4] = { 10.0, 0.05, 0.0, 0.0 };
        analyze_system(
            "System B: DC Motor",
            "L(s) = 10/(s(0.05s+1)) — Armature-controlled DC motor",
            tf_dc_motor, p, -1.0, 3.0, 500, 0
        );
    }

    /* ── System C: DC Motor with reduced gain ── */
    {
        /* Lower gain for comparison: k=2, same time constant */
        double p[4] = { 2.0, 0.05, 0.0, 0.0 };
        analyze_system(
            "System C: DC Motor (Low Gain)",
            "L(s) = 2/(s(0.05s+1)) — Reduced gain → more robustness?",
            tf_dc_motor, p, -1.0, 3.0, 500, 0
        );
    }

    /* ── System D: Flexible Structure ── */
    {
        /* k=5, zero at 2 rad/s, pole at 10 rad/s */
        double p[4] = { 5.0, 2.0, 10.0, 0.0 };
        analyze_system(
            "System D: Flexible Structure",
            "L(s) = 5(s+2)/(s²(s+10)) — Flexible mode with non-minimum phase?",
            tf_flexible, p, -2.0, 2.0, 500, 0
        );
    }

    printf("\n============================================================\n");
    printf("  Analysis complete. Compare margins across systems.\n");
    printf("  Key insight: GM/PM alone can be misleading — \n");
    printf("  always check vector margin (Ms) and disk margin.\n");
    printf("============================================================\n");

    return 0;
}
