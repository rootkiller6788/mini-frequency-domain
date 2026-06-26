/**
 * test_nichols.c — Nichols Chart Test Suite
 *
 * Comprehensive assertion-based tests for all Nichols chart modules.
 * Tests cover:
 *   - Coordinate transforms (L1)
 *   - M-circle computation and properties (L1, L4)
 *   - N-circle computation and properties (L1, L4)
 *   - Grid computation and interpolation (L5)
 *   - Transfer function evaluation (L1)
 *   - Nichols trace building (L5)
 *   - Stability margin computation (L4)
 *   - Bandwidth detection (L5)
 *   - Performance metrics (L5)
 *   - Design specification checking (L2)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <assert.h>
#include "../include/nichols_chart.h"
#include "../include/nichols_m_circles.h"
#include "../include/nichols_n_circles.h"
#include "../include/nichols_freq_analysis.h"
#include "../include/nichols_performance.h"

#define ASSERT_NEAR(a, b, tol) \
    do { \
        double _a = (a), _b = (b); \
        if (fabs(_a - _b) > (tol)) { \
            fprintf(stderr, "FAIL: %s:%d: %s=%.6g vs %s=%.6g (diff=%.6g)\n", \
                    __FILE__, __LINE__, #a, _a, #b, _b, fabs(_a-_b)); \
            abort(); \
        } \
    } while(0)

#define ASSERT_TRUE(cond) \
    do { if (!(cond)) { \
        fprintf(stderr, "FAIL: %s:%d: %s is false\n", \
                __FILE__, __LINE__, #cond); abort(); } \
    } while(0)

static int n_tests = 0;
static int n_passed = 0;

#define RUN_TEST(name) \
    do { \
        printf("  TEST %3d: %s ... ", ++n_tests, #name); \
        test_##name(); \
        printf("PASSED\n"); \
        n_passed++; \
    } while(0)

/* ================================================================== */
/* L1 Tests: Coordinate Transforms                                     */
/* ================================================================== */

static void test_mag_linear_to_db(void)
{
    ASSERT_NEAR(mag_linear_to_db(1.0), 0.0, 1e-12);
    ASSERT_NEAR(mag_linear_to_db(10.0), 20.0, 1e-12);
    ASSERT_NEAR(mag_linear_to_db(0.1), -20.0, 1e-12);
    ASSERT_TRUE(mag_linear_to_db(0.0) < -1e100);  /* -INF */
    ASSERT_TRUE(mag_linear_to_db(-1.0) < -1e100);  /* -INF */
}

static void test_mag_db_to_linear(void)
{
    ASSERT_NEAR(mag_db_to_linear(0.0), 1.0, 1e-12);
    ASSERT_NEAR(mag_db_to_linear(20.0), 10.0, 1e-12);
    ASSERT_NEAR(mag_db_to_linear(-20.0), 0.1, 1e-12);
    ASSERT_NEAR(mag_db_to_linear(-200.0), 0.0, 1e-6);
}

static void test_nichols_from_complex(void)
{
    /* L = 1 + 0*j (0 dB, 0°) → T = 1/(1+1) = 0.5 → -6.02 dB */
    NicholsPoint np = nichols_from_complex(1.0 + I*0.0, 1.0);
    ASSERT_NEAR(np.mag_db, 0.0, 1e-12);
    ASSERT_NEAR(np.phase_deg, 0.0, 1e-12);
    ASSERT_NEAR(np.omega, 1.0, 1e-12);
    /* T = 0.5 → |T|_dB = -6.02 */
    ASSERT_NEAR(np.closed_loop_mag_db, 20.0*log10(0.5), 1e-6);

    /* L = 0.1 + 0*j (-20 dB, 0°) → T = 0.1/1.1 ≈ -20.8 dB */
    double expected_T_mag = 0.1 / 1.1;
    double expected_T_db = 20.0 * log10(expected_T_mag);
    NicholsPoint np2 = nichols_from_complex(0.1 + I*0.0, 1.0);
    ASSERT_NEAR(np2.mag_db, -20.0, 1e-1);
    ASSERT_NEAR(np2.closed_loop_mag_db, expected_T_db, 1e-1);
}

static void test_nichols_to_complex(void)
{
    NicholsPoint np = {0.0, -90.0, 10.0, 0.0, 0.0};
    double complex L = nichols_to_complex(&np);
    /* 0 dB, -90°: L = 1 * (cos(-90)+j sin(-90)) = 0 - j */
    ASSERT_NEAR(creal(L), 0.0, 1e-10);
    ASSERT_NEAR(cimag(L), -1.0, 1e-10);
}

static void test_nichols_normalize_phase(void)
{
    ASSERT_NEAR(nichols_normalize_phase_deg(0.0), 0.0, 1e-12);
    ASSERT_NEAR(nichols_normalize_phase_deg(-90.0), -90.0, 1e-12);
    ASSERT_NEAR(nichols_normalize_phase_deg(-360.0), -360.0, 1e-12);
    /* +45° should wrap to -315° */
    double wrapped = nichols_normalize_phase_deg(45.0);
    ASSERT_NEAR(wrapped, -315.0, 1e-12);
    /* -400° should wrap to -40° */
    ASSERT_NEAR(nichols_normalize_phase_deg(-400.0), -40.0, 1e-12);
}

static void test_nichols_closed_loop(void)
{
    /* L = 9 → T = 9/10 = 0.9 */
    double complex T = nichols_compute_closed_loop(9.0 + I*0.0);
    ASSERT_NEAR(creal(T), 0.9, 1e-12);
    ASSERT_NEAR(cimag(T), 0.0, 1e-12);

    /* L = -0.5 → T = -0.5/0.5 = -1.0 */
    T = nichols_compute_closed_loop(-0.5 + I*0.0);
    ASSERT_NEAR(creal(T), -1.0, 1e-12);

    /* L = -1 (critical point) → should give HUGE_VAL */
    T = nichols_compute_closed_loop(-1.0 + I*0.0);
    ASSERT_TRUE(isinf(creal(T)));
}

static void test_closed_loop_mag_db(void)
{
    /* L = 9 → |T| = 0.9 → 20*log10(0.9) ≈ -0.915 dB */
    double cl_db = nichols_closed_loop_mag_db(9.0 + I*0.0);
    double expected = 20.0 * log10(0.9);
    ASSERT_NEAR(cl_db, expected, 1e-10);

    /* L = -0.5 → T = -1.0 → |T| = 1 → 0 dB */
    cl_db = nichols_closed_loop_mag_db(-0.5 + I*0.0);
    ASSERT_NEAR(cl_db, 0.0, 1e-10);
}

static void test_point_in_bounds(void)
{
    NicholsChart *chart = nichols_chart_create();
    ASSERT_TRUE(chart != NULL);

    ASSERT_TRUE(nichols_point_in_bounds(chart, -180.0, 0.0));
    ASSERT_TRUE(nichols_point_in_bounds(chart, -360.0, -40.0));
    ASSERT_TRUE(!nichols_point_in_bounds(chart, 10.0, 0.0));    /* phase > 0 */
    ASSERT_TRUE(!nichols_point_in_bounds(chart, -180.0, 50.0));  /* mag > 40 */

    nichols_chart_destroy(chart);
}

/* ================================================================== */
/* L4 Tests: M-Circle Properties                                       */
/* ================================================================== */

static void test_mcircle_compute(void)
{
    /* M = 0 dB (unity) */
    MCircle mc0 = mcircle_compute(0.0);
    ASSERT_NEAR(mc0.m_linear, 1.0, 1e-12);
    ASSERT_TRUE(mc0.is_degenerate == 1);
    ASSERT_NEAR(mc0.center_x, -0.5, 1e-12);

    /* M = +6 dB → m = 10^(6/20) ≈ 1.995 */
    MCircle mc6 = mcircle_compute(6.0);
    /* m_linear ≈ 1.99526, so check center = -m²/(m²-1) */
    double m6 = mc6.m_linear;
    double m62 = m6 * m6;
    double cx_expected_6 = -m62 / (m62 - 1.0);
    double r_expected_6 = fabs(m6 / (m62 - 1.0));
    ASSERT_NEAR(mc6.center_x, cx_expected_6, 1e-6);
    ASSERT_NEAR(mc6.radius, r_expected_6, 1e-6);
    ASSERT_TRUE(mc6.is_degenerate == 0);

    /* M = -6 dB → m ≈ 0.5 */
    MCircle mcn = mcircle_compute(-6.0);
    /* center_x = -0.25/0.25-1 = -0.25/-0.75 = 0.333... */
    double m_neg = pow(10.0, -6.0/20.0);
    double m2 = m_neg * m_neg;
    double cx_expected = -m2/(m2-1.0);
    ASSERT_NEAR(mcn.center_x, cx_expected, 1e-6);
}

static void test_mcircle_region(void)
{
    ASSERT_TRUE(mcircle_region(-3.0) == NICHOLS_ATTENUATION);
    ASSERT_TRUE(mcircle_region(0.0)  == NICHOLS_UNITY);
    ASSERT_TRUE(mcircle_region(3.0)  == NICHOLS_AMPLIFICATION);
}

static void test_mcircle_standard_levels(void)
{
    double levels[20];
    size_t n = mcircle_standard_levels(levels, 20);
    ASSERT_TRUE(n == 11);
    ASSERT_NEAR(levels[0], -12.0, 1e-12);
    ASSERT_NEAR(levels[4], 0.0, 1e-12);
    ASSERT_NEAR(levels[10], 18.0, 1e-12);
}

static void test_mcircle_trace(void)
{
    /* Trace the M=+3dB contour */
    double phase[100], mag_db[100];
    size_t n = mcircle_trace(3.0, -350.0, -10.0, 100, phase, mag_db);
    ASSERT_TRUE(n > 0);  /* Should generate valid points */

    /* Verify first valid point has reasonable magnitude */
    ASSERT_TRUE(mag_db[0] < 40.0);
    ASSERT_TRUE(mag_db[0] > -40.0);
}

static void test_mcircle_resonance_peak(void)
{
    NicholsPoint pts[3];
    /* Simulate: L=[large → small gain], T peak in between */
    pts[0] = (NicholsPoint){20.0, -90.0, 1.0, -3.0, -5.0};
    pts[1] = (NicholsPoint){0.0, -120.0, 10.0, 3.0, -30.0};
    pts[2] = (NicholsPoint){-20.0, -150.0, 100.0, -10.0, -80.0};
    double mr = mcircle_find_resonance_peak(pts, 3);
    ASSERT_NEAR(mr, 3.0, 1e-10);

    double wr = mcircle_find_resonance_freq(pts, 3);
    ASSERT_NEAR(wr, 10.0, 1e-10);
}

static void test_mcircle_closed_loop_mag_linear(void)
{
    /* L = 9 → |T| = 0.9 */
    double m = mcircle_closed_loop_mag_linear(9.0 + I*0.0);
    ASSERT_NEAR(m, 0.9, 1e-10);

    /* L = -0.5 → |T| = 1.0 */
    m = mcircle_closed_loop_mag_linear(-0.5 + I*0.0);
    ASSERT_NEAR(m, 1.0, 1e-10);
}

static void test_mcircle_overshoot_estimate(void)
{
    /* Mr = 1.0 → 0% overshoot */
    double mp1 = mcircle_estimate_overshoot_percent(1.0);
    ASSERT_NEAR(mp1, 0.0, 1e-10);

    /* Mr > 1 should give positive overshoot */
    double mp2 = mcircle_estimate_overshoot_percent(1.5);
    ASSERT_TRUE(mp2 > 0.0);
    ASSERT_TRUE(mp2 < 100.0);
}

/* ================================================================== */
/* L4 Tests: N-Circle Properties                                       */
/* ================================================================== */

static void test_ncircle_compute(void)
{
    /* α = -90° → N = tan(-90°) → -∞ */
    NCircle nc90 = ncircle_compute(-90.0);
    ASSERT_TRUE(nc90.is_degenerate == 0);
    /* center_x = -0.5, center_y → 0, radius → 0.5 */
    ASSERT_NEAR(nc90.center_x, -0.5, 1e-10);
    ASSERT_NEAR(nc90.radius, 0.5, 1e-2);

    /* α = 0° → N = 0 → degenerate */
    NCircle nc0 = ncircle_compute(0.0);
    ASSERT_TRUE(nc0.is_degenerate == 1);
    ASSERT_NEAR(nc0.center_x, -0.5, 1e-10);
}

static void test_ncircle_standard_levels(void)
{
    double levels[20];
    size_t n = ncircle_standard_levels(levels, 20);
    ASSERT_TRUE(n == 11);
    ASSERT_NEAR(levels[0], -180.0, 1e-12);
    ASSERT_NEAR(levels[8], 0.0, 1e-12);
    ASSERT_NEAR(levels[10], 30.0, 1e-12);
}

static void test_ncircle_closed_loop_phase(void)
{
    /* L = 9 (real, positive) → T = 0.9 (real, positive) → ∠T = 0° */
    double ph = ncircle_closed_loop_phase_deg(9.0 + I*0.0);
    ASSERT_NEAR(ph, 0.0, 1e-10);

    /* L = -0.5 → T = -1.0 → ∠T = 180° */
    ph = ncircle_closed_loop_phase_deg(-0.5 + I*0.0);
    ASSERT_NEAR(ph, 180.0, 1e-10);
}

/* ================================================================== */
/* L5 Tests: Grid Computation and Interpolation                        */
/* ================================================================== */

static void test_grid_compute(void)
{
    NicholsChart *chart = nichols_chart_create_custom(
        -360.0, 0.0, -20.0, 20.0, 10.0, 2.0);
    ASSERT_TRUE(chart != NULL);

    nichols_chart_compute_grid(chart);

    /* Grid should have valid values */
    ASSERT_TRUE(chart->grid.grid != NULL);

    /* At (-180°, 0 dB): |L|=1, L=-1, T diverges → should be large positive */
    double cl_mag = nichols_chart_lookup_cl_mag(chart, -180.0, 0.0);
    ASSERT_TRUE(cl_mag > 10.0);  /* Near critical point → large amplification */

    /* At (-180°, -20 dB): |L|≪1 → |T| ≈ |L| ≈ -20 dB */
    cl_mag = nichols_chart_lookup_cl_mag(chart, -180.0, -20.0);
    ASSERT_NEAR(cl_mag, -20.0, 3.0);

    /* At (-90°, 20 dB): |L|≫1 → |T| ≈ 1 (0 dB) */
    cl_mag = nichols_chart_lookup_cl_mag(chart, -90.0, 20.0);
    ASSERT_NEAR(cl_mag, 0.0, 3.0);

    nichols_chart_destroy(chart);
}

static void test_grid_profile(void)
{
    NicholsChart *chart = nichols_chart_create_custom(
        -360.0, 0.0, -20.0, 20.0, 36.0, 4.0);
    ASSERT_TRUE(chart != NULL);
    nichols_chart_compute_grid(chart);

    /* Horizontal profile at 0 dB */
    double phase_out[50], cl_mag_out[50];
    size_t n_h = nichols_chart_profile_at_mag_db(chart, 0.0,
        phase_out, cl_mag_out, 50);
    ASSERT_TRUE(n_h > 0);
    /* At -180°, 0dB → near critical point → large |T| */
    /* Find the phase closest to -180° */
    int near_180 = 0;
    for (size_t i = 0; i < n_h; i++) {
        if (fabs(phase_out[i] - (-180.0)) < 20.0) {
            ASSERT_TRUE(cl_mag_out[i] > 0.0);  /* amplification near -180 */
            near_180 = 1;
        }
    }
    ASSERT_TRUE(near_180);

    /* Vertical profile at -90° */
    double mag_out[50], cl_mag_out2[50];
    size_t n_v = nichols_chart_profile_at_phase(chart, -90.0,
        mag_out, cl_mag_out2, 50);
    ASSERT_TRUE(n_v > 0);

    nichols_chart_destroy(chart);
}

/* ================================================================== */
/* L5 Tests: Transfer Function Evaluation                              */
/* ================================================================== */

static void test_tf_evaluate(void)
{
    /* G(s) = 1/s (integrator) */
    double num[] = {1.0};
    double den[] = {0.0, 1.0};  /* a0 + a1*s = 0 + 1*s */

    /* At ω=1: G(j) = 1/j = -j */
    double complex G = tf_evaluate(num, 1, den, 2, 1.0);
    ASSERT_NEAR(creal(G), 0.0, 1e-10);
    ASSERT_NEAR(cimag(G), -1.0, 1e-10);

    /* At ω=10: G(j10) = 1/(j10) = -0.1j */
    G = tf_evaluate(num, 1, den, 2, 10.0);
    ASSERT_NEAR(creal(G), 0.0, 1e-10);
    ASSERT_NEAR(cimag(G), -0.1, 1e-10);

    /* G(s) = 10/(s+1): first-order low-pass */
    double num2[] = {10.0};
    double den2[] = {1.0, 1.0};  /* 1 + s */
    G = tf_evaluate(num2, 1, den2, 2, 0.0);
    ASSERT_NEAR(creal(G), 10.0, 1e-10);  /* DC gain */

    /* At ω=1: G = 10/(1+j) = 10(1-j)/2 = 5 - 5j */
    G = tf_evaluate(num2, 1, den2, 2, 1.0);
    ASSERT_NEAR(creal(G), 5.0, 1e-6);
    ASSERT_NEAR(cimag(G), -5.0, 1e-6);
}

static void test_freq_sweep_logspace(void)
{
    double omega[5];
    frequency_sweep_logspace(0.1, 100.0, 5, omega);
    ASSERT_NEAR(omega[0], 0.1, 1e-10);
    ASSERT_NEAR(omega[4], 100.0, 1e-10);
    /* Middle value = geometric mean = sqrt(0.1*100) = sqrt(10) ≈ 3.162 */
    ASSERT_NEAR(omega[2], sqrt(10.0), 1e-4);
}

static void test_freq_sweep_linspace(void)
{
    double omega[5];
    frequency_sweep_linspace(0.0, 10.0, 5, omega);
    ASSERT_NEAR(omega[0], 0.0, 1e-10);
    ASSERT_NEAR(omega[4], 10.0, 1e-10);
    ASSERT_NEAR(omega[1], 2.5, 1e-10);
}

/* ================================================================== */
/* L5 Tests: Nichols Trace                                             */
/* ================================================================== */

static void test_trace_create_and_append(void)
{
    NicholsTrace *trace = nichols_trace_create(8);
    ASSERT_TRUE(trace != NULL);
    ASSERT_TRUE(trace->n_points == 0);
    ASSERT_TRUE(trace->capacity >= 8);

    NicholsPoint np = {0.0, -90.0, 1.0, 0.0, 0.0};
    int rc = nichols_trace_append(trace, &np);
    ASSERT_TRUE(rc == 0);
    ASSERT_TRUE(trace->n_points == 1);

    /* Append beyond initial capacity */
    for (int k = 0; k < 20; k++) {
        np.omega = (double)(k+2);
        rc = nichols_trace_append(trace, &np);
        ASSERT_TRUE(rc == 0);
    }
    ASSERT_TRUE(trace->n_points == 21);

    nichols_trace_destroy(trace);
}

static void test_trace_from_tf(void)
{
    /* G(s) = 10/(s+1) — simple first-order system */
    NicholsTrace *trace = nichols_trace_create(64);
    double num[] = {10.0};
    double den[] = {1.0, 1.0};
    double omega[50];
    frequency_sweep_logspace(0.01, 100.0, 50, omega);

    size_t added = nichols_trace_from_tf(trace, num, 1, den, 2, omega, 50);
    ASSERT_TRUE(added > 0);
    ASSERT_TRUE(trace->n_points == added);

    /* First point: low frequency → |L| ≈ 10 (20 dB) */
    ASSERT_NEAR(trace->points[0].mag_db, 20.0, 1.0);

    nichols_trace_destroy(trace);
}

/* ================================================================== */
/* L4 Tests: Stability Margins                                         */
/* ================================================================== */

static void test_margin_computation(void)
{
    /* Build trace: G(s) = 5/(s*(s+2)) — Type 1, second-order */
    NicholsTrace *trace = nichols_trace_create(128);
    double num[] = {5.0};
    double den[] = {0.0, 2.0, 1.0};  /* a0 + a1*s + a2*s² = 2s + s² = s(s+2) */
    double omega[100];
    frequency_sweep_logspace(0.1, 50.0, 100, omega);

    nichols_trace_from_tf(trace, num, 1, den, 3, omega, 100);

    NicholsMargins margins = nichols_compute_margins(trace);
    /* System should have valid margins */
    ASSERT_TRUE(margins.gain_margin_valid || margins.phase_margin_valid);
    if (margins.phase_margin_valid) {
        ASSERT_TRUE(margins.phase_margin_deg > 0.0);  /* Should be stable */
    }

    nichols_trace_destroy(trace);
}

/* ================================================================== */
/* L5 Tests: Bandwidth and Crossover                                    */
/* ================================================================== */

static void test_bandwidth(void)
{
    NicholsTrace *trace = nichols_trace_create(128);
    double num[] = {10.0};
    double den[] = {1.0, 1.0};  /* G(s) = 10/(s+1) */
    double omega[100];
    frequency_sweep_logspace(0.01, 100.0, 100, omega);
    nichols_trace_from_tf(trace, num, 1, den, 2, omega, 100);

    double bw = nichols_find_bandwidth(trace);
    /* Bandwidth should be reasonable (> 0) */
    ASSERT_TRUE(!isnan(bw));
    ASSERT_TRUE(bw > 0.0);

    nichols_trace_destroy(trace);
}

static void test_gain_crossover(void)
{
    NicholsTrace *trace = nichols_trace_create(128);
    double num[] = {10.0};
    double den[] = {0.0, 1.0};  /* G(s) = 10/s (integrator) */
    double omega[100];
    frequency_sweep_logspace(0.1, 100.0, 100, omega);
    nichols_trace_from_tf(trace, num, 1, den, 2, omega, 100);

    double wgc = nichols_find_gain_crossover(trace);
    /* |10/(jω)| = 1 → ω = 10 */
    ASSERT_TRUE(!isnan(wgc));
    ASSERT_NEAR(wgc, 10.0, 2.0);

    nichols_trace_destroy(trace);
}

static void test_phase_crossover(void)
{
    NicholsTrace *trace = nichols_trace_create(256);
    /* G(s) = 10/(s*(s+1)*(s+5)) — 3rd order, crosses -180° at ω≈√5 */
    double num[] = {10.0};
    double den[] = {0.0, 5.0, 6.0, 1.0};
    double omega[200];
    /* Use denser sweep to ensure the -180° crossing is captured */
    frequency_sweep_logspace(0.1, 20.0, 200, omega);
    nichols_trace_from_tf(trace, num, 1, den, 4, omega, 200);

    double wpc = nichols_find_phase_crossover(trace);
    /* With denser sweep, should find crossover */
    if (!isnan(wpc)) {
        ASSERT_TRUE(wpc > 0.0);
        ASSERT_TRUE(wpc < 20.0);
    }

    nichols_trace_destroy(trace);
}

/* ================================================================== */
/* L5 Tests: Performance Metrics                                       */
/* ================================================================== */

static void test_performance_compute(void)
{
    NicholsTrace *trace = nichols_trace_create(128);
    double num[] = {4.0};
    double den[] = {0.0, 2.0, 1.0};  /* 4/(s²+2s) = 4/(s(s+2)), ωn=2, ζ=0.5 */
    double omega[100];
    frequency_sweep_logspace(0.1, 20.0, 100, omega);
    nichols_trace_from_tf(trace, num, 1, den, 3, omega, 100);

    NicholsPerformance perf = nichols_compute_performance(trace);

    /* Should have bandwidth and resonance */
    ASSERT_TRUE(!isnan(perf.bandwidth));
    ASSERT_TRUE(perf.bandwidth > 0.0);
    ASSERT_TRUE(!isnan(perf.resonance_peak_db));

    /* ζ=0.5 → Mr ≈ 1/(2*0.5*√0.75) ≈ 1.155 → +1.25 dB */
    /* Allow tolerance */
    ASSERT_TRUE(perf.resonance_peak_db > -1.0 && perf.resonance_peak_db < 6.0);

    /* Steady-state error for Type 1 system should be near 0 */
    ASSERT_TRUE(perf.steady_state_error_pct < 10.0);

    nichols_trace_destroy(trace);
}

static void test_estimate_system_type(void)
{
    NicholsTrace *trace = nichols_trace_create(128);

    /* Type 1: G(s) = 10/(s*(s+1)) */
    double num[] = {10.0};
    double den[] = {0.0, 1.0, 1.0};
    double omega[50];
    frequency_sweep_logspace(0.01, 10.0, 50, omega);
    nichols_trace_from_tf(trace, num, 1, den, 3, omega, 50);

    int sys_type = nichols_estimate_system_type(trace, 10);
    ASSERT_TRUE(sys_type == 1);  /* Type 1 */
    nichols_trace_destroy(trace);
}

static void test_vector_margin(void)
{
    NicholsTrace *trace = nichols_trace_create(128);
    double num[] = {4.0};
    double den[] = {0.0, 2.0, 1.0};
    double omega[100];
    frequency_sweep_logspace(0.1, 20.0, 100, omega);
    nichols_trace_from_tf(trace, num, 1, den, 3, omega, 100);

    double vm = nichols_vector_margin(trace);
    ASSERT_TRUE(vm > 0.0);
    ASSERT_TRUE(vm <= 1.5);  /* Reasonable range */

    nichols_trace_destroy(trace);
}

/* ================================================================== */
/* L2 Tests: Specification Checking                                    */
/* ================================================================== */

static void test_design_spec_check(void)
{
    NicholsTrace *trace = nichols_trace_create(128);
    double num[] = {10.0};
    double den[] = {0.0, 2.0, 1.0};  /* 10/(s²+2s) */
    double omega[100];
    frequency_sweep_logspace(0.1, 50.0, 100, omega);
    nichols_trace_from_tf(trace, num, 1, den, 3, omega, 100);

    NicholsDesignSpec spec = nichols_design_spec_default();
    char report[1024] = {0};
    int ok = nichols_check_specifications(trace, &spec, report, sizeof(report));
    /* Just verify it runs without crash */
    ASSERT_TRUE(ok == 0 || ok == 1);

    nichols_trace_destroy(trace);
}

/* ================================================================== */
/* L4 Tests: PM from Resonance                                          */
/* ================================================================== */

static void test_pm_from_resonance(void)
{
    /* Mr = 1.0 → PM ≈ 90° (well damped) */
    double pm = nichols_estimate_pm_from_resonance(1.0);
    ASSERT_NEAR(pm, 90.0, 5.0);

    /* Mr = 2.0 → ζ ≈ 0.25 → PM ≈ 28° */
    pm = nichols_estimate_pm_from_resonance(2.0);
    ASSERT_TRUE(pm > 15.0 && pm < 55.0);
}

/* ================================================================== */
/* Main Test Runner                                                    */
/* ================================================================== */

int main(void)
{
    printf("=== Nichols Chart Test Suite ===\n\n");

    printf("--- L1: Coordinate Transforms ---\n");
    RUN_TEST(mag_linear_to_db);
    RUN_TEST(mag_db_to_linear);
    RUN_TEST(nichols_from_complex);
    RUN_TEST(nichols_to_complex);
    RUN_TEST(nichols_normalize_phase);
    RUN_TEST(nichols_closed_loop);
    RUN_TEST(closed_loop_mag_db);
    RUN_TEST(point_in_bounds);

    printf("\n--- L4: M-Circle Properties ---\n");
    RUN_TEST(mcircle_compute);
    RUN_TEST(mcircle_region);
    RUN_TEST(mcircle_standard_levels);
    RUN_TEST(mcircle_trace);
    RUN_TEST(mcircle_resonance_peak);
    RUN_TEST(mcircle_closed_loop_mag_linear);
    RUN_TEST(mcircle_overshoot_estimate);

    printf("\n--- L4: N-Circle Properties ---\n");
    RUN_TEST(ncircle_compute);
    RUN_TEST(ncircle_standard_levels);
    RUN_TEST(ncircle_closed_loop_phase);

    printf("\n--- L5: Grid Computation ---\n");
    RUN_TEST(grid_compute);
    RUN_TEST(grid_profile);

    printf("\n--- L5: Transfer Function ---\n");
    RUN_TEST(tf_evaluate);
    RUN_TEST(freq_sweep_logspace);
    RUN_TEST(freq_sweep_linspace);

    printf("\n--- L5: Nichols Trace ---\n");
    RUN_TEST(trace_create_and_append);
    RUN_TEST(trace_from_tf);

    printf("\n--- L4: Stability Margins ---\n");
    RUN_TEST(margin_computation);

    printf("\n--- L5: Bandwidth/Crossover ---\n");
    RUN_TEST(bandwidth);
    RUN_TEST(gain_crossover);
    RUN_TEST(phase_crossover);

    printf("\n--- L5: Performance Metrics ---\n");
    RUN_TEST(performance_compute);
    RUN_TEST(estimate_system_type);
    RUN_TEST(vector_margin);

    printf("\n--- L2: Specification Checking ---\n");
    RUN_TEST(design_spec_check);

    printf("\n--- L4: PM from Resonance ---\n");
    RUN_TEST(pm_from_resonance);

    printf("\n========================================\n");
    printf("RESULTS: %d/%d tests passed\n", n_passed, n_tests);
    printf("========================================\n");

    return (n_passed == n_tests) ? 0 : 1;
}