/**
 * test_bode.c — Comprehensive test suite for mini-bode-plot
 *
 * Tests all core APIs: complex arithmetic, TF construction/evaluation,
 * Bode trace computation, asymptotic approximation, bandwidth detection,
 * resonance analysis, crossover/margin computation, and stability criterion.
 */

#include "bode_core.h"
#include "bode_asymptotic.h"
#include "bode_analysis.h"
#include "bode_stability.h"
#include "bode_systems.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#define TOL 1e-9
#define TOL_DB 0.1

static int tests_run = 0;
static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { \
    tests_run++; \
    printf("  TEST %3d: %-55s ", tests_run, name); \
} while(0)

#define PASS() do { \
    printf("PASS\n"); \
    tests_passed++; \
} while(0)

#define FAIL(msg) do { \
    printf("FAIL — %s\n", msg); \
    tests_failed++; \
} while(0)

#define ASSERT_TRUE(cond, msg) do { \
    if (!(cond)) { FAIL(msg); return; } \
} while(0)

#define ASSERT_FALSE(cond, msg) do { \
    if (cond) { FAIL(msg); return; } \
} while(0)

#define ASSERT_DOUBLE_EQ(a, b, tol, msg) do { \
    if (fabs((a) - (b)) > (tol)) { \
        printf("FAIL — %s (%.6e vs %.6e)\n", msg, a, b); \
        tests_failed++; \
        return; \
    } \
} while(0)

#define ASSERT_DOUBLE_GT(a, b, msg) do { \
    if (!((a) > (b))) { \
        printf("FAIL — %s (%.6e not > %.6e)\n", msg, a, b); \
        tests_failed++; \
        return; \
    } \
} while(0)

/* ==========================================================================
   L3: Complex Arithmetic Tests
   ========================================================================== */

static void test_complex_add(void) {
    TEST("complex_add");
    ComplexNum a = {2.0, 3.0};
    ComplexNum b = {1.0, -1.0};
    ComplexNum c = complex_add(a, b);
    ASSERT_DOUBLE_EQ(c.re, 3.0, TOL, "real part");
    ASSERT_DOUBLE_EQ(c.im, 2.0, TOL, "imag part");
    PASS();
}

static void test_complex_mul(void) {
    TEST("complex_mul (2+3j)*(1-1j) = 5+j");
    ComplexNum a = {2.0, 3.0};
    ComplexNum b = {1.0, -1.0};
    ComplexNum c = complex_mul(a, b);
    ASSERT_DOUBLE_EQ(c.re, 5.0, TOL, "real part");
    ASSERT_DOUBLE_EQ(c.im, 1.0, TOL, "imag part");
    PASS();
}

static void test_complex_div(void) {
    TEST("complex_div (5+5j)/(1+1j) = 5");
    ComplexNum a = {5.0, 5.0};
    ComplexNum b = {1.0, 1.0};
    ComplexNum c = complex_div(a, b);
    ASSERT_DOUBLE_EQ(c.re, 5.0, TOL, "real part");
    ASSERT_DOUBLE_EQ(c.im, 0.0, TOL, "imag part");
    PASS();
}

static void test_complex_mag(void) {
    TEST("complex_mag |3+4j| = 5");
    ComplexNum z = {3.0, 4.0};
    double m = complex_mag(z);
    ASSERT_DOUBLE_EQ(m, 5.0, TOL, "magnitude");
    PASS();
}

static void test_complex_arg(void) {
    TEST("complex_arg 1+j → π/4");
    ComplexNum z = {1.0, 1.0};
    double arg = complex_arg(z);
    ASSERT_DOUBLE_EQ(arg, M_PI / 4.0, TOL, "argument");
    PASS();
}

static void test_complex_from_polar(void) {
    TEST("complex_from_polar magnitude 2, phase π/3");
    ComplexNum z = complex_from_polar(2.0, M_PI / 3.0);
    ASSERT_DOUBLE_EQ(z.re, 1.0, TOL, "real = 2*cos(π/3)");
    ASSERT_DOUBLE_EQ(z.im, sqrt(3.0), TOL, "imag = 2*sin(π/3)");
    PASS();
}

/* ==========================================================================
   L3: Coordinate Transform Tests
   ========================================================================== */

static void test_mag_linear_to_db(void) {
    TEST("mag_linear_to_db 1.0 → 0 dB");
    ASSERT_DOUBLE_EQ(mag_linear_to_db(1.0), 0.0, TOL_DB, "0dB at unity");
    PASS();
}

static void test_mag_db_roundtrip(void) {
    TEST("dB ↔ linear roundtrip");
    double orig = 3.5;
    double db = mag_linear_to_db(orig);
    double back = mag_db_to_linear(db);
    ASSERT_DOUBLE_EQ(orig, back, TOL, "roundtrip");
    PASS();
}

static void test_rad_deg_conversion(void) {
    TEST("rad→deg→rad roundtrip");
    double rad = 0.75;
    double deg = rad_to_deg(rad);
    double back = deg_to_rad(deg);
    ASSERT_DOUBLE_EQ(rad, back, TOL, "roundtrip");
    PASS();
}

static void test_decades_between(void) {
    TEST("decades_between 1 to 1000 = 3");
    ASSERT_DOUBLE_EQ(decades_between(1.0, 1000.0), 3.0, TOL, "3 decades");
    PASS();
}

/* ==========================================================================
   L1: Transfer Function Construction Tests
   ========================================================================== */

static void test_tf_alloc_free(void) {
    TEST("tf_alloc and tf_free");
    TransferFuncCoeff *tf = tf_alloc(1, 2);
    ASSERT_TRUE(tf != NULL, "allocation");
    ASSERT_TRUE(tf->num != NULL, "num alloc");
    ASSERT_TRUE(tf->den != NULL, "den alloc");
    ASSERT_TRUE(tf->num_order == 1, "num order");
    ASSERT_TRUE(tf->den_order == 2, "den order");
    tf_free(tf);
    PASS();
}

static void test_tf_system_type(void) {
    TEST("tf_system_type: Type 0, 1, 2");
    /* Type 0: G(s) = 1/(s+1) */
    double num0[] = {1.0};
    double den0[] = {1.0, 1.0};
    TransferFuncCoeff *tf0 = tf_create(num0, 0, den0, 1, 1.0);
    ASSERT_TRUE(tf_system_type(tf0) == 0, "Type 0");
    tf_free(tf0);

    /* Type 1: G(s) = 1/(s(s+1)) */
    double den1[] = {0.0, 1.0, 1.0};
    TransferFuncCoeff *tf1 = tf_create(num0, 0, den1, 2, 1.0);
    ASSERT_TRUE(tf_system_type(tf1) == 1, "Type 1");
    tf_free(tf1);

    /* Type 2: G(s) = 1/(s²(s+1)) */
    double den2[] = {0.0, 0.0, 1.0, 1.0};
    TransferFuncCoeff *tf2 = tf_create(num0, 0, den2, 3, 1.0);
    ASSERT_TRUE(tf_system_type(tf2) == 2, "Type 2");
    tf_free(tf2);
    PASS();
}

static void test_tf_dc_gain(void) {
    TEST("tf_dc_gain 10/(s+2) = 5");
    double num[] = {10.0};
    double den[] = {2.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 1, 1.0);
    ASSERT_DOUBLE_EQ(tf_dc_gain(tf), 5.0, TOL, "DC gain");
    tf_free(tf);
    PASS();
}

static void test_tf_relative_degree(void) {
    TEST("tf_relative_degree of 1/(s²+2s+1) = 2");
    double num[] = {1.0};
    double den[] = {1.0, 2.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 2, 1.0);
    ASSERT_TRUE(tf_relative_degree(tf) == 2, "rel degree");
    tf_free(tf);
    PASS();
}

/* ==========================================================================
   L5: Polynomial and TF Evaluation Tests
   ========================================================================== */

static void test_poly_evaluate_complex(void) {
    TEST("poly_evaluate_complex P(s)=s²+2s+3 at s=1+j");
    /* P(s) = 3 + 2s + 1·s², coeff ascending: [3, 2, 1] */
    double coeff[] = {3.0, 2.0, 1.0};
    ComplexNum s = {1.0, 1.0};
    ComplexNum val = poly_evaluate_complex(coeff, 2, s);
    /* P(1+j) = 3 + 2(1+j) + (1+j)² = 3 + 2 + 2j + (1 + 2j - 1) = 5 + 4j */
    ASSERT_DOUBLE_EQ(val.re, 5.0, TOL, "real part");
    ASSERT_DOUBLE_EQ(val.im, 4.0, TOL, "imag part");
    PASS();
}

static void test_tf_evaluate_freq(void) {
    TEST("tf_evaluate_freq 1/(s+1) at ω=0 → 1");
    double num[] = {1.0};
    double den[] = {1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 1, 1.0);

    int valid = 0;
    ComplexNum G = tf_evaluate_freq(tf, 0.0, &valid);
    ASSERT_TRUE(valid, "evaluation valid");
    ASSERT_DOUBLE_EQ(G.re, 1.0, TOL, "DC = 1");
    ASSERT_DOUBLE_EQ(G.im, 0.0, TOL, "DC phase = 0");
    tf_free(tf);
    PASS();
}

static void test_tf_evaluate_freq_at_corner(void) {
    TEST("tf_evaluate 1/(s+1) at ω=1 → |G|=1/√2");
    double num[] = {1.0};
    double den[] = {1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 1, 1.0);

    int valid = 0;
    ComplexNum G = tf_evaluate_freq(tf, 1.0, &valid);
    ASSERT_TRUE(valid, "evaluation valid");
    double mag = complex_mag(G);
    ASSERT_DOUBLE_EQ(mag, 1.0 / sqrt(2.0), TOL, "|G(j1)| = 1/√2");
    ASSERT_DOUBLE_EQ(complex_arg(G), -M_PI / 4.0, TOL, "∠G(j1) = -π/4");
    tf_free(tf);
    PASS();
}

/* ==========================================================================
   L5: Bode Trace Tests
   ========================================================================== */

static void test_bode_trace_alloc_free(void) {
    TEST("bode_trace_alloc and bode_trace_free");
    BodeTrace *trace = bode_trace_alloc(100);
    ASSERT_TRUE(trace != NULL, "alloc");
    ASSERT_TRUE(trace->capacity == 100, "capacity");
    bode_trace_free(trace);
    PASS();
}

static void test_bode_point_from_tf(void) {
    TEST("bode_point_from_tf 1/(s+1) at ω=1");
    double num[] = {1.0};
    double den[] = {1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 1, 1.0);

    BodePoint pt = bode_point_from_tf(tf, 1.0);
    ASSERT_DOUBLE_EQ(pt.freq_rad_s, 1.0, TOL, "freq");
    ASSERT_DOUBLE_EQ(pt.mag_db, -3.0102999566, TOL_DB, "-3dB");
    ASSERT_DOUBLE_EQ(pt.phase_deg, -45.0, TOL_DB, "-45°");
    tf_free(tf);
    PASS();
}

static void test_bode_plot_from_tf(void) {
    TEST("bode_plot_from_tf first-order system");
    double num[] = {2.0};
    double den[] = {1.0, 0.5};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 1, 1.0);

    BodePlot *plot = bode_plot_from_tf(tf);
    ASSERT_TRUE(plot != NULL, "plot creation");
    ASSERT_TRUE(plot->magnitude != NULL, "mag trace");
    ASSERT_TRUE(plot->phase != NULL, "phase trace");
    ASSERT_TRUE(plot->magnitude->n_points > 50, "enough points");

    bode_plot_free(plot);
    /* tf is stored by pointer in plot; tf_free would double-free */
    tf->num = NULL;
    tf->den = NULL;
    free(tf);
    PASS();
}

/* ==========================================================================
   L5: Frequency Sweep Tests
   ========================================================================== */

static void test_freq_sweep_logspace(void) {
    TEST("freq_sweep_logspace 0.01 to 100, 200 pts");
    double *freq = freq_sweep_logspace(0.01, 100.0, 200);
    ASSERT_TRUE(freq != NULL, "allocation");
    ASSERT_DOUBLE_EQ(freq[0], 0.01, TOL, "first point");
    ASSERT_DOUBLE_EQ(freq[199], 100.0, TOL, "last point");
    /* Check monotonic increase */
    for (int i = 1; i < 200; i++) {
        ASSERT_TRUE(freq[i] > freq[i-1], "monotonic increase");
    }
    free(freq);
    PASS();
}

static void test_freq_sweep_linspace(void) {
    TEST("freq_sweep_linspace 0 to 10, 11 pts");
    double *freq = freq_sweep_linspace(0.0, 10.0, 11);
    ASSERT_TRUE(freq != NULL, "allocation");
    ASSERT_DOUBLE_EQ(freq[0], 0.0, TOL, "first");
    ASSERT_DOUBLE_EQ(freq[10], 10.0, TOL, "last");
    ASSERT_DOUBLE_EQ(freq[5], 5.0, TOL, "middle");
    free(freq);
    PASS();
}

/* ==========================================================================
   L4: Asymptotic Analysis Tests
   ========================================================================== */

static void test_factor_gain(void) {
    TEST("factor_gain K=10 → 20 dB");
    AsymptoteFactor f = factor_gain(10.0);
    ASSERT_TRUE(f.type == FACTOR_GAIN_K, "type");
    ASSERT_DOUBLE_EQ(f.gain_db, 20.0, TOL_DB, "20 dB");
    PASS();
}

static void test_factor_real_pole(void) {
    TEST("factor_real_pole magnitude above corner");
    AsymptoteFactor f = factor_real_pole(10.0, 1);
    /* Below corner: 0 dB */
    double mag_below = factor_asymp_mag_contribution(&f, 0.1);
    ASSERT_DOUBLE_EQ(mag_below, 0.0, TOL_DB, "below corner");
    /* Well above corner: ~ -20 dB/dec (use ω=200 to be past transition) */
    double mag_above = factor_asymp_mag_contribution(&f, 200.0);
    ASSERT_DOUBLE_EQ(mag_above, -20.0 * log10(20.0), TOL_DB, "-26dB at ω=200");
    /* Phase at corner: -45° */
    double phase_at_corner = factor_phase_contribution(&f, 10.0);
    ASSERT_DOUBLE_EQ(phase_at_corner, -45.0, TOL_DB, "-45° at ωc");
    PASS();
}

static void test_asymptotic_decompose(void) {
    TEST("asymptotic_decompose 10/(s+2)(s+5)");
    double num[] = {10.0};
    double den[] = {10.0, 7.0, 1.0};  /* (s+2)(s+5) = s²+7s+10 */
    TransferFuncCoeff *tf = tf_create(num, 0, den, 2, 1.0);

    double poles[] = {-2.0, -5.0};
    double zeros[] = {};
    AsymptoticMagnitude *am = asymptotic_decompose(tf, zeros, 0, poles, 2);
    ASSERT_TRUE(am != NULL, "decomposition");
    /* Should have: gain + 2 poles = 3 factors */
    ASSERT_TRUE(am->n_factors == 3, "3 factors (gain + 2 poles)");
    ASSERT_TRUE(am->n_corners == 2, "2 corners");
    /* Verify sorted corners */
    ASSERT_TRUE(am->corners[0].freq_rad_s < am->corners[1].freq_rad_s, "sorted");

    asymptotic_magnitude_free(am);
    tf_free(tf);
    PASS();
}

static void test_asymptotic_build_segments(void) {
    TEST("asymptotic_build_segments for two-pole system");
    double num[] = {10.0};
    double den[] = {10.0, 7.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 2, 1.0);

    double poles[] = {-2.0, -5.0};
    double zeros[] = {};
    AsymptoticMagnitude *am = asymptotic_decompose(tf, zeros, 0, poles, 2);
    int rc = asymptotic_build_segments(am, 0.01, 200.0);
    ASSERT_TRUE(rc == 0, "build segments");
    ASSERT_TRUE(am->n_segments == 3, "3 segments (before, between, after)");

    asymptotic_magnitude_free(am);
    tf_free(tf);
    PASS();
}

static void test_asymptotic_phase_sweep(void) {
    TEST("asymptotic_phase_sweep");
    double num[] = {1.0};
    double den[] = {1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 1, 1.0);

    double poles[] = {-1.0};
    double zeros[] = {};
    AsymptoticMagnitude *am = asymptotic_decompose(tf, zeros, 0, poles, 1);

    double freq[3] = {0.01, 1.0, 100.0};
    AsymptoticPhase *phase = asymptotic_phase_sweep(am, freq, 3);
    ASSERT_TRUE(phase != NULL, "phase sweep");
    /* At ω=0.01 << 1: phase ≈ 0° */
    ASSERT_DOUBLE_GT(phase->phase_deg[0], -5.0, "near 0°");
    /* At ω=1: phase ≈ -45° */
    ASSERT_DOUBLE_GT(phase->phase_deg[1], -46.0, "near -45°");
    ASSERT_DOUBLE_GT(-44.0, phase->phase_deg[1], "near -45° lower");
    /* At ω=100 >> 1: phase ≈ -90° */
    ASSERT_DOUBLE_GT(-85.0, phase->phase_deg[2], "near -90°");

    asymptotic_phase_free(phase);
    asymptotic_magnitude_free(am);
    tf_free(tf);
    PASS();
}

/* ==========================================================================
   L5: Bandwidth and Resonance Tests
   ========================================================================== */

static void test_bode_find_bandwidth(void) {
    TEST("bode_find_bandwidth first-order system");
    double num[] = {1.0};
    double den[] = {1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 1, 1.0);

    BodePlot *plot = bode_plot_from_tf(tf);
    BandwidthMetrics bw = bode_find_bandwidth(plot->magnitude, -3.0);
    ASSERT_TRUE(bw.is_found, "bandwidth found");
    /* For 1/(s+1), -3dB at ω=1 */
    ASSERT_DOUBLE_EQ(bw.w_bw_rad_s, 1.0, TOL_DB, "ω_bw ≈ 1 rad/s");

    bode_plot_free(plot);
    tf->num = NULL; tf->den = NULL;
    free(tf);
    PASS();
}

static void test_damping_from_resonance_peak(void) {
    TEST("damping_from_resonance_peak M_r=2.0");
    /* M_r = 2.0 → ζ = 0.259 (approx) */
    double zeta = damping_from_resonance_peak(2.0);
    ASSERT_DOUBLE_GT(zeta, 0.2, "ζ > 0.2");
    ASSERT_DOUBLE_GT(0.3, zeta, "ζ < 0.3");
    PASS();
}

static void test_damping_from_phase_margin(void) {
    TEST("damping_from_phase_margin PM=45°");
    double zeta = damping_from_phase_margin(45.0);
    ASSERT_DOUBLE_GT(zeta, 0.3, "ζ > 0.3");
    ASSERT_DOUBLE_GT(0.5, zeta, "ζ < 0.5");
    PASS();
}

/* ==========================================================================
   L5: Crossover and Margin Tests
   ========================================================================== */

static void test_bode_find_crossovers(void) {
    TEST("bode_find_crossovers type-1 system");
    /* G(s) = 1/(s(s+1)) — Type 1 servo */
    double num[] = {1.0};
    double den[] = {0.0, 1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 2, 1.0);

    BodePlot *plot = bode_plot_from_tf(tf);
    CrossoverPoint cp = bode_find_crossovers(plot->magnitude, plot->phase);
    ASSERT_TRUE(cp.gc_found, "gain crossover found");
    ASSERT_TRUE(cp.w_gain_crossover > 0.0, "positive ω_gc");
    /* For 1/(s(s+1)), ω_gc ≈ 0.786 rad/s */
    ASSERT_DOUBLE_GT(cp.w_gain_crossover, 0.5, "ω_gc > 0.5");
    ASSERT_DOUBLE_GT(1.2, cp.w_gain_crossover, "ω_gc < 1.2");
    ASSERT_DOUBLE_GT(cp.phase_margin_deg, 0.0, "PM > 0");

    bode_plot_free(plot);
    tf->num = NULL; tf->den = NULL;
    free(tf);
    PASS();
}

static void test_bode_compute_margins(void) {
    TEST("bode_compute_margins type-1 system");
    double num[] = {1.0};
    double den[] = {0.0, 1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 2, 1.0);

    BodePlot *plot = bode_plot_from_tf(tf);
    StabilityMargins sm = bode_compute_margins(plot->magnitude, plot->phase);

    ASSERT_TRUE(sm.gc_found, "gc found");
    ASSERT_DOUBLE_GT(sm.pm_deg, 30.0, "PM > 30°");

    bode_plot_free(plot);
    tf->num = NULL; tf->den = NULL;
    free(tf);
    PASS();
}

/* ==========================================================================
   L4: Bode Stability Criterion Tests
   ========================================================================== */

static void test_bode_stability_stable(void) {
    TEST("bode_stability_minimum_phase stable system");
    double num[] = {1.0};
    double den[] = {0.0, 1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 2, 1.0);

    BodePlot *plot = bode_plot_from_tf(tf);
    BodeStabilityResult result = bode_stability_minimum_phase(
        plot->magnitude, plot->phase);

    ASSERT_TRUE(result.verdict == STABILITY_STABLE, "stable verdict");

    bode_plot_free(plot);
    tf->num = NULL; tf->den = NULL;
    free(tf);
    PASS();
}

static void test_tf_is_minimum_phase(void) {
    TEST("tf_is_minimum_phase all LHP poles");
    double poles[] = {-1.0, -2.0, -3.0};
    double zeros[] = {-0.5};
    int mp = tf_is_minimum_phase(poles, 3, zeros, 1);
    ASSERT_TRUE(mp, "minimum phase");
    PASS();
}

static void test_tf_is_not_minimum_phase(void) {
    TEST("tf_is_not_minimum_phase with RHP pole");
    double poles[] = {-1.0, 2.0};  /* RHP pole at +2 */
    double zeros[] = {};
    int mp = tf_is_minimum_phase(poles, 2, zeros, 0);
    ASSERT_FALSE(mp, "not minimum phase");
    PASS();
}

/* ==========================================================================
   L6: Canonical System Tests
   ========================================================================== */

static void test_system_first_order(void) {
    TEST("system_first_order K=5, τ=0.2");
    TransferFuncCoeff *tf = system_first_order(5.0, 0.2);
    ASSERT_TRUE(tf != NULL, "creation");
    ASSERT_TRUE(tf->den_order == 1, "order");
    ASSERT_DOUBLE_EQ(tf_dc_gain(tf), 5.0, TOL, "DC gain");
    tf_free(tf);
    PASS();
}

static void test_system_second_order(void) {
    TEST("system_second_order K=1, ωn=10, ζ=0.5");
    TransferFuncCoeff *tf = system_second_order(1.0, 10.0, 0.5);
    ASSERT_TRUE(tf != NULL, "creation");
    ASSERT_TRUE(tf->den_order == 2, "order");
    ASSERT_DOUBLE_EQ(tf_dc_gain(tf), 1.0, TOL, "DC gain");
    tf_free(tf);
    PASS();
}

static void test_system_servo_type1(void) {
    TEST("system_servo_type1 K=10, τ=0.1");
    TransferFuncCoeff *tf = system_servo_type1(10.0, 0.1);
    ASSERT_TRUE(tf != NULL, "creation");
    ASSERT_TRUE(tf_system_type(tf) == 1, "type 1");
    tf_free(tf);
    PASS();
}

static void test_system_dc_motor(void) {
    TEST("system_dc_motor typical parameters");
    TransferFuncCoeff *tf = system_dc_motor(0.05, 0.05, 2.0, 0.001, 0.01, 0.001);
    ASSERT_TRUE(tf != NULL, "creation");
    ASSERT_TRUE(tf->den_order == 2, "order");
    tf_free(tf);
    PASS();
}

static void test_system_mass_spring_damper(void) {
    TEST("system_mass_spring_damper m=1, c=0.5, k=10");
    TransferFuncCoeff *tf = system_mass_spring_damper(1.0, 0.5, 10.0);
    ASSERT_TRUE(tf != NULL, "creation");
    ASSERT_DOUBLE_EQ(tf_dc_gain(tf), 0.1, TOL, "DC gain 1/k");
    tf_free(tf);
    PASS();
}

static void test_system_rlc_lowpass(void) {
    TEST("system_rlc_lowpass R=10, L=0.1, C=0.001");
    TransferFuncCoeff *tf = system_rlc_lowpass(10.0, 0.1, 0.001);
    ASSERT_TRUE(tf != NULL, "creation");
    ASSERT_DOUBLE_EQ(tf_dc_gain(tf), 1.0, TOL, "DC gain = 1");
    tf_free(tf);
    PASS();
}

static void test_system_lead_compensator(void) {
    TEST("system_lead_compensator K=1, α=10, τ=0.1");
    TransferFuncCoeff *tf = system_lead_compensator(1.0, 10.0, 0.1);
    ASSERT_TRUE(tf != NULL, "creation");
    /* At high freq: gain = K*α = 10 → 20 dB */
    int valid = 1;
    ComplexNum G = tf_evaluate_freq(tf, 1000.0, &valid);
    double mag_high = complex_mag(G);
    ASSERT_DOUBLE_EQ(mag_high, 10.0, 0.1, "HF gain ≈ 10");
    tf_free(tf);
    PASS();
}

static void test_system_lag_compensator(void) {
    TEST("system_lag_compensator K=1, β=10, τ=1");
    TransferFuncCoeff *tf = system_lag_compensator(1.0, 10.0, 1.0);
    ASSERT_TRUE(tf != NULL, "creation");
    /* At low freq: gain = K = 1 → 0 dB */
    ASSERT_DOUBLE_EQ(tf_dc_gain(tf), 1.0, TOL, "DC gain");
    tf_free(tf);
    PASS();
}

static void test_system_fopdt_pade(void) {
    TEST("system_fopdt_pade K=2, τ=1, θ=0.5");
    TransferFuncCoeff *tf = system_fopdt_pade(2.0, 1.0, 0.5);
    ASSERT_TRUE(tf != NULL, "creation");
    ASSERT_DOUBLE_EQ(tf_dc_gain(tf), 2.0, TOL, "DC gain = K");
    /* Check that the Padé introduces a RHP zero (non-minimum-phase) */
    ASSERT_TRUE(tf->num[1] < 0.0, "RHP zero (num[1] negative)");
    tf_free(tf);
    PASS();
}

/* ==========================================================================
   L5: Roll-off Analysis Tests
   ========================================================================== */

static void test_rolloff_analysis(void) {
    TEST("bode_analyze_rolloff first-order system");
    double num[] = {1.0};
    double den[] = {1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 1, 1.0);

    BodePlot *plot = bode_plot_from_tf(tf);
    RolloffAnalysis ra = bode_analyze_rolloff(plot->magnitude, 10.0, 100.0);
    /* First-order → roll-off ≈ -20 dB/decade */
    ASSERT_DOUBLE_EQ(ra.rolloff_db_per_dec, -20.0, 3.0, "-20 dB/dec");
    ASSERT_TRUE(ra.is_linear_rolloff, "linear roll-off");
    ASSERT_TRUE(estimate_relative_degree_from_rolloff(ra.rolloff_db_per_dec) == 1, "rel deg = 1");

    bode_plot_free(plot);
    tf->num = NULL; tf->den = NULL;
    free(tf);
    PASS();
}

/* ==========================================================================
   L4: Bode Design Rules Tests
   ========================================================================== */

static void test_bode_design_rules(void) {
    TEST("bode_design_rules returns 10 rules");
    size_t n = 0;
    DesignRule *rules = bode_design_rules(&n);
    ASSERT_TRUE(rules != NULL, "rules not null");
    ASSERT_TRUE(n == 10, "10 design rules");
    PASS();
}

static void test_rule_phase_margin_recommendation(void) {
    TEST("rule_phase_margin_recommendation ζ=0.5 → PM≈52°");
    double pm = rule_phase_margin_recommendation(0.5);
    ASSERT_DOUBLE_GT(pm, 45.0, "PM > 45°");
    ASSERT_DOUBLE_GT(61.0, pm, "PM < 61°");
    PASS();
}

static void test_rule_low_freq_gain_for_error(void) {
    TEST("rule_low_freq_gain_for_error Type 1, 1% error");
    double gain = rule_low_freq_gain_for_error(0.01, 1);
    ASSERT_DOUBLE_EQ(gain, 40.0, TOL_DB, "40 dB for 1% error");
    PASS();
}

/* ==========================================================================
   L5: Interpolation Tests
   ========================================================================== */

static void test_bode_interpolation(void) {
    TEST("bode_interpolate_mag near corner");
    double num[] = {1.0};
    double den[] = {1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 1, 1.0);

    BodePlot *plot = bode_plot_from_tf(tf);
    /* Interpolate at ω=1 (corner frequency) */
    double mag_at_1 = bode_interpolate_mag(plot->magnitude, 1.0);
    ASSERT_DOUBLE_EQ(mag_at_1, -3.010299956, TOL_DB, "-3 dB at ω=1");

    bode_plot_free(plot);
    tf->num = NULL; tf->den = NULL;
    free(tf);
    PASS();
}

/* ==========================================================================
   L5: Robustness Tests
   ========================================================================== */

static void test_robustness_spec(void) {
    TEST("robustness_spec_default has GM≥6, PM≥45");
    RobustnessSpec spec = robustness_spec_default();
    ASSERT_DOUBLE_EQ(spec.min_gm_db, 6.0, TOL, "GM ≥ 6");
    ASSERT_DOUBLE_EQ(spec.min_pm_deg, 45.0, TOL, "PM ≥ 45");
    PASS();
}

static void test_bode_check_robustness(void) {
    TEST("bode_check_robustness stable system");
    double num[] = {1.0};
    double den[] = {0.0, 1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 2, 1.0);

    BodePlot *plot = bode_plot_from_tf(tf);
    StabilityMargins sm = bode_compute_margins(plot->magnitude, plot->phase);
    RobustnessSpec spec = robustness_spec_default();
    BodeRobustness rb = bode_check_robustness(&sm, &spec);

    /* For 1/(s(s+1)), PM ≈ 51.8° > 45° → PM OK */
    if (sm.pm_deg >= 45.0) {
        ASSERT_TRUE(rb.pm_ok, "PM OK");
    }

    bode_plot_free(plot);
    tf->num = NULL; tf->den = NULL;
    free(tf);
    PASS();
}

/* ==========================================================================
   L5: Loop Shape Specification Tests
   ========================================================================== */

static void test_loop_shape_spec(void) {
    TEST("loop_shape_spec_default creates valid spec");
    LoopShapeSpec spec = loop_shape_spec_default(10.0);
    ASSERT_DOUBLE_EQ(spec.crossover_freq_desired, 10.0, TOL, "crossover");
    ASSERT_DOUBLE_EQ(spec.crossover_slope_target, -20.0, TOL, "slope target");
    ASSERT_DOUBLE_EQ(spec.phase_margin_target, 45.0, TOL, "PM target");
    PASS();
}

/* ==========================================================================
   L5: Bode Performance Report Tests
   ========================================================================== */

static void test_bode_performance(void) {
    TEST("bode_compute_performance first-order system");
    double num[] = {2.0};
    double den[] = {1.0, 0.5};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 1, 1.0);

    BodePlot *plot = bode_plot_from_tf(tf);
    BodePerformance perf = bode_compute_performance(plot, tf);

    ASSERT_TRUE(perf.system_type == 0, "type 0");
    ASSERT_TRUE(perf.relative_degree == 1, "rel deg 1");
    ASSERT_TRUE(perf.bandwidth.is_found, "bandwidth found");

    bode_plot_free(plot);
    tf->num = NULL; tf->den = NULL;
    free(tf);
    PASS();
}

/* ==========================================================================
   L5: System Template Tests
   ========================================================================== */

static void test_system_from_template(void) {
    TEST("system_from_template first-order");
    SystemTemplate tmpl;
    memset(&tmpl, 0, sizeof(tmpl));
    tmpl.type = SYSTEM_FIRST_ORDER;
    tmpl.K = 3.0;
    tmpl.tau1 = 0.5;

    TransferFuncCoeff *tf = system_from_template(&tmpl);
    ASSERT_TRUE(tf != NULL, "created from template");
    ASSERT_DOUBLE_EQ(tf_dc_gain(tf), 3.0, TOL, "DC gain");
    tf_free(tf);
    PASS();
}

static void test_bode_plot_from_template(void) {
    TEST("bode_plot_from_template first-order");
    SystemTemplate tmpl;
    memset(&tmpl, 0, sizeof(tmpl));
    tmpl.type = SYSTEM_FIRST_ORDER;
    tmpl.K = 1.0;
    tmpl.tau1 = 1.0;

    BodePlot *plot = bode_plot_from_template(&tmpl, 50);
    ASSERT_TRUE(plot != NULL, "plot from template");
    ASSERT_TRUE(plot->magnitude->n_points > 50, "points");

    bode_plot_free(plot);
    PASS();
}

/* ==========================================================================
   L5: Vector Margin Tests
   ========================================================================== */

static void test_bode_vector_margin(void) {
    TEST("bode_vector_margin stable type-1");
    double num[] = {1.0};
    double den[] = {0.0, 1.0, 1.0};
    TransferFuncCoeff *tf = tf_create(num, 0, den, 2, 1.0);

    double *freq = freq_sweep_logspace(0.01, 100.0, 200);
    double vm = bode_vector_margin(tf, freq, 200);
    ASSERT_DOUBLE_GT(vm, 0.0, "vector margin positive");

    free(freq);
    tf_free(tf);
    PASS();
}

/* ==========================================================================
   Test Runner
   ========================================================================== */

int main(void) {
    printf("==============================================\n");
    printf("  mini-bode-plot Test Suite\n");
    printf("==============================================\n\n");

    /* L3: Complex Arithmetic */
    printf("[L3] Complex Arithmetic\n");
    test_complex_add();
    test_complex_mul();
    test_complex_div();
    test_complex_mag();
    test_complex_arg();
    test_complex_from_polar();

    /* L3: Coordinate Transforms */
    printf("\n[L3] Coordinate Transforms\n");
    test_mag_linear_to_db();
    test_mag_db_roundtrip();
    test_rad_deg_conversion();
    test_decades_between();

    /* L1: Transfer Function */
    printf("\n[L1] Transfer Function Construction\n");
    test_tf_alloc_free();
    test_tf_system_type();
    test_tf_dc_gain();
    test_tf_relative_degree();

    /* L5: Polynomial/TF Evaluation */
    printf("\n[L5] Polynomial and TF Evaluation\n");
    test_poly_evaluate_complex();
    test_tf_evaluate_freq();
    test_tf_evaluate_freq_at_corner();

    /* L5: Bode Trace */
    printf("\n[L5] Bode Trace Construction\n");
    test_bode_trace_alloc_free();
    test_bode_point_from_tf();
    test_bode_plot_from_tf();

    /* L5: Frequency Sweep */
    printf("\n[L5] Frequency Sweep Generation\n");
    test_freq_sweep_logspace();
    test_freq_sweep_linspace();

    /* L4: Asymptotic Analysis */
    printf("\n[L4] Asymptotic Approximation\n");
    test_factor_gain();
    test_factor_real_pole();
    test_asymptotic_decompose();
    test_asymptotic_build_segments();
    test_asymptotic_phase_sweep();

    /* L5: Bandwidth and Resonance */
    printf("\n[L5] Bandwidth and Resonance\n");
    test_bode_find_bandwidth();
    test_damping_from_resonance_peak();
    test_damping_from_phase_margin();

    /* L5: Crossover and Margins */
    printf("\n[L5] Crossover and Margin Detection\n");
    test_bode_find_crossovers();
    test_bode_compute_margins();

    /* L4: Stability Criterion */
    printf("\n[L4] Bode Stability Criterion\n");
    test_bode_stability_stable();
    test_tf_is_minimum_phase();
    test_tf_is_not_minimum_phase();

    /* L6: Canonical Systems */
    printf("\n[L6] Canonical System Construction\n");
    test_system_first_order();
    test_system_second_order();
    test_system_servo_type1();
    test_system_dc_motor();
    test_system_mass_spring_damper();
    test_system_rlc_lowpass();
    test_system_lead_compensator();
    test_system_lag_compensator();
    test_system_fopdt_pade();

    /* L5: Roll-off */
    printf("\n[L5] Roll-off Analysis\n");
    test_rolloff_analysis();

    /* L4: Design Rules */
    printf("\n[L4] Bode Design Rules\n");
    test_bode_design_rules();
    test_rule_phase_margin_recommendation();
    test_rule_low_freq_gain_for_error();

    /* L5: Interpolation */
    printf("\n[L5] Frequency-Domain Interpolation\n");
    test_bode_interpolation();

    /* L5: Robustness */
    printf("\n[L5] Robustness Assessment\n");
    test_robustness_spec();
    test_bode_check_robustness();

    /* L5: Loop Shaping */
    printf("\n[L5] Loop Shape Specifications\n");
    test_loop_shape_spec();

    /* L5: Performance */
    printf("\n[L5] Performance Analysis\n");
    test_bode_performance();

    /* L5: System Templates */
    printf("\n[L5] System Template Construction\n");
    test_system_from_template();
    test_bode_plot_from_template();

    /* L5: Vector Margin */
    printf("\n[L5] Vector Margin\n");
    test_bode_vector_margin();

    printf("\n==============================================\n");
    printf("  Results: %d passed, %d failed, %d total\n",
           tests_passed, tests_failed, tests_run);
    printf("==============================================\n");

    return (tests_failed > 0) ? 1 : 0;
}
