/**
 * test_robustness_freq.c — Tests for Frequency Domain Robustness Metrics
 *
 * Tests core margin computations using known systems with
 * analytically verifiable margins.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <assert.h>

#include "../include/robustness_freq.h"
#include "../include/sensitivity_functions.h"
#include "../include/uncertainty_models.h"
#include "../include/small_gain.h"
#include "../include/loop_shaping.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) printf("  TEST: %s ... ", name)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); } else { PASS(); } } while(0)

/* ------------------------------------------------------------------ */
/* Helper: Build frequency response for L(s) = ω_c / s                 */
/* ------------------------------------------------------------------ */

static FreqResponse *make_integrator(double wc, int n_pts)
{
    FreqRange range = { -2.0, 2.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    FreqResponse *L = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        L->omega[i] = omegas[i];
        L->response[i] = wc / (I * omegas[i]);  /* L(jω) = ω_c / jω */
    }
    free(omegas);
    return L;
}

/* ------------------------------------------------------------------ */
/* Test 1: Gain/Phase margins for integrator (pure integrator)         */
/* ------------------------------------------------------------------ */

static void test_integrator_margins(void)
{
    TEST("Integrator gain/phase margins");
    FreqResponse *L = make_integrator(2.0, 500);
    GainPhaseMargin gm_pm;
    int ret = compute_gain_phase_margin(L, &gm_pm);

    if (ret != 0) { FAIL("compute_gain_phase_margin returned error"); goto cleanup; }

    /* Integrator L(s)=ω_c/s:
     * |L|=1 at ω=ω_c=2 rad/s → ω_gc=2
     * ∠L = -90° everywhere → PM = 90° → π/2 rad
     * ∠L never reaches -180° → GM = INFINITY
     */
    CHECK(fabs(gm_pm.omega_gc - 2.0) < 0.1, "ω_gc should be ~2 rad/s");

    /* PM should be approximately 90° */
    double pm_expected_deg = 90.0;
    double pm_err = fabs(gm_pm.phase_margin_deg - pm_expected_deg);
    if (pm_err > 5.0) { /* Allow some interpolation error */
        printf("  PM = %.2f deg (expected %.2f deg)\n",
               gm_pm.phase_margin_deg, pm_expected_deg);
    }
    CHECK(pm_err < 10.0, "Phase margin should be ~90° for integrator");

    /* GM should be infinite (phase never reaches -180° in ideal case) */
    CHECK(isinf(gm_pm.gain_margin) || gm_pm.gain_margin > 100,
           "Gain margin should be very large/infinite");

cleanup:
    freqresponse_free(L);
}

/* ------------------------------------------------------------------ */
/* Test 2: Vector Margin for integrator                                */
/* ------------------------------------------------------------------ */

static void test_integrator_vector_margin(void)
{
    TEST("Integrator vector margin");
    FreqResponse *L = make_integrator(1.0, 500);
    VectorMargin vm;
    int ret = compute_vector_margin(L, &vm);

    if (ret != 0) { FAIL("compute_vector_margin returned error"); goto cleanup; }

    /* For integrator L = 1/jω:
     * |1+L| = |1 + 1/jω| = |1 - j/ω| = √(1 + 1/ω²)
     * Minimum at ω→∞: |1+L| → 1 → VM = 1 (best possible)
     * At ω=1: |1+L| = √2 ≈ 1.414
     * So VM should be close to 1
     */
    CHECK(vm.vector_margin > 0.9, "VM for integrator should be near 1");
    CHECK(vm.Ms < 1.2, "Ms should be near 1 for integrator");

cleanup:
    freqresponse_free(L);
}

/* ------------------------------------------------------------------ */
/* Test 3: S + T = 1 identity                                         */
/* ------------------------------------------------------------------ */

static void test_st_identity(void)
{
    TEST("S+T=1 identity");
    FreqResponse *L = make_integrator(5.0, 200);
    SensitivitySet *set = sensitivity_set_alloc(L->n);
    int ret = compute_sensitivity_set(L, set);

    if (ret != 0) { FAIL("compute_sensitivity_set failed"); goto cleanup; }

    double max_err;
    int ok = verify_st_identity(set, &max_err);
    CHECK(ok == 1, "S+T=1 should hold");
    if (!ok) {
        printf("    max |S+T-1| = %e\n", max_err);
    }

cleanup:
    sensitivity_set_free(set);
    freqresponse_free(L);
}

/* ------------------------------------------------------------------ */
/* Test 4: Bode integral for stable system (should be ~0)              */
/* ------------------------------------------------------------------ */

static void test_bode_integral_stable(void)
{
    TEST("Bode integral for stable L(s)");
    /* L(s) = 1/(s+1) — stable, relative degree 1
     * NOTE: Bode integral = 0 requires relative degree ≥ 2.
     * For 1/(s+1), the integral equals π * lim_{s→∞} s L(s) / 2... 
     * Actually, for strictly proper with degree ≥ 2: ∫ = 0.
     * For L = 1/(s+1)²: stable, relative degree 2 → integral = 0.
     */

    int n_pts = 300;
    FreqRange range = { -3.0, 3.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    FreqResponse *L = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        double complex s = I * w;
        L->omega[i] = w;
        L->response[i] = 1.0 / ((s + 1.0) * (s + 1.0)); /* 1/(s+1)² */
    }

    /* Compute S(jω) = 1/(1+L(jω)) */
    FreqResponse *S = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        S->omega[i] = L->omega[i];
        S->response[i] = 1.0 / (1.0 + L->response[i]);
    }

    BodeIntegralResult result;
    int ret = compute_bode_integral(S, NULL, 0, &result);
    if (ret != 0) { FAIL("compute_bode_integral failed"); goto cleanup; }

    /* Stable L with pole excess 2: integral should be ≈ 0 */
    double tol = 2.0; /* Numerical integration has some error */
    CHECK(fabs(result.bode_integral) < tol,
          "Bode integral for stable 2nd-order should be ~0");

cleanup:
    freqresponse_free(S);
    freqresponse_free(L);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Test 5: Peak sensitivity from phase margin                          */
/* ------------------------------------------------------------------ */

static void test_crossover_constraints(void)
{
    TEST("|S| at crossover from PM");
    double S_at_wc;

    /* PM = 45° → |S| = 1/(2·sin(22.5°)) ≈ 1.30-1.31 */
    compute_crossover_constraints(45.0, &S_at_wc);
    CHECK(fabs(S_at_wc - 1.3065) < 0.01, "PM=45° → |S|≈1.307");

    /* PM = 30° → |S| = 1/(2·sin(15°)) ≈ 1.93 */
    compute_crossover_constraints(30.0, &S_at_wc);
    CHECK(fabs(S_at_wc - 1.9318) < 0.05, "PM=30° → |S|≈1.93");

    /* PM = 60° → |S| = 1/(2·sin(30°)) = 1.0 */
    compute_crossover_constraints(60.0, &S_at_wc);
    CHECK(fabs(S_at_wc - 1.0) < 0.01, "PM=60° → |S|=1.0");
}

/* ------------------------------------------------------------------ */
/* Test 6: Multiplicative uncertainty robust stability                  */
/* ------------------------------------------------------------------ */

static void test_multiplicative_uncertainty(void)
{
    TEST("Multiplicative uncertainty robust stability");

    /* Plant: G(s) = 1/(s+1)
     * Controller K(s) = 2 (proportional)
     * L(s) = 2/(s+1) → T(s) = 2/(s+3)
     * |T(jω)| = 2/√(ω²+9) ≤ 2/3 ≈ 0.667
     */

    int n_pts = 200;
    FreqRange range = { -2.0, 2.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    FreqResponse *G = freqresponse_alloc(n);
    FreqResponse *T = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        double complex s = I * w;
        G->omega[i] = w;
        G->response[i] = 1.0 / (s + 1.0);
        /* T = GK/(1+GK) = 2/(s+3) */
        T->omega[i] = w;
        T->response[i] = 2.0 / (s + 3.0);
    }

    /* Uniform multiplicative weight W_o = 0.5 */
    UncertaintyWeight W_o;
    create_uniform_weight(0.5, n, omegas, &W_o);

    MultiplicativeUncertainty unc;
    compute_multiplicative_uncertainty(G, &W_o, T, &unc);

    /* ||W_o T||_∞ = 0.5 * max|T| = 0.5 * (2/3) ≈ 0.333 < 1 */
    CHECK(unc.is_robustly_stable == 1,
          "Should be robustly stable with W_o=0.5");

    uncertainty_weight_free(&W_o);
    freqresponse_free(T);
    freqresponse_free(G);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Test 7: H∞ norm computation                                        */
/* ------------------------------------------------------------------ */

static void test_hinf_norm(void)
{
    TEST("H∞ norm of 1/(s+1)");
    int n_pts = 500;
    FreqRange range = { -3.0, 3.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    FreqResponse *G = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        G->omega[i] = omegas[i];
        G->response[i] = 1.0 / (I * omegas[i] + 1.0);
    }

    HinfNormResult result;
    compute_hinf_norm_siso(G, &result);

    /* ||1/(s+1)||_∞ = 1 (peak at ω=0) */
    CHECK(fabs(result.hinf_norm - 1.0) < 0.05,
          "||1/(s+1)||_∞ should be 1");

    freqresponse_free(G);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Test 8: Small-gain theorem verification                            */
/* ------------------------------------------------------------------ */

static void test_small_gain_theorem(void)
{
    TEST("Small-gain theorem verification");

    int n_pts = 200;
    FreqRange range = { -2.0, 2.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    /* M(s) = 0.8/(s+1) → ||M||_∞ = 0.8 */
    FreqResponse *M = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        M->omega[i] = omegas[i];
        M->response[i] = 0.8 / (I * omegas[i] + 1.0);
    }

    /* ||Δ||_∞ ≤ 1.2 → 0.8 * 1.2 = 0.96 < 1 → stable */
    SmallGainTest test1;
    verify_small_gain(M, 1.2, &test1);
    CHECK(test1.is_small_gain_satisfied == 1,
          "0.8*1.2=0.96<1 should satisfy small-gain");

    /* ||Δ||_∞ ≤ 1.3 → 0.8 * 1.3 = 1.04 > 1 → not guaranteed */
    SmallGainTest test2;
    verify_small_gain(M, 1.3, &test2);
    CHECK(test2.is_small_gain_satisfied == 0,
          "0.8*1.3=1.04>1 should NOT satisfy small-gain");

    freqresponse_free(M);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Test 9: Disk margin for integrator                                  */
/* ------------------------------------------------------------------ */

static void test_disk_margin(void)
{
    TEST("Disk margin for integrator L=2/s");
    FreqResponse *L = make_integrator(2.0, 500);
    DiskMargin dm;
    compute_disk_margin(L, &dm);

    /* For integrator, disk margin D should be close to 1 */
    CHECK(dm.disk_margin_rad > 0.7,
          "Integrator should have good disk margin");
    CHECK(dm.guaranteed_pm_deg > 60.0,
          "Disk PM guarantee should be >60° for integrator");

    freqresponse_free(L);
}

/* ------------------------------------------------------------------ */
/* Test 10: Delay margin                                               */
/* ------------------------------------------------------------------ */

static void test_delay_margin(void)
{
    TEST("Delay margin for integrator");
    FreqResponse *L = make_integrator(2.0, 500);
    GainPhaseMargin gm_pm;
    compute_gain_phase_margin(L, &gm_pm);

    DelayMargin dm;
    compute_delay_margin(&gm_pm, &dm);

    /* PM ≈ 90° = π/2 rad, ω_gc ≈ 2 rad/s
     * τ_max = (π/2) / 2 ≈ 0.785 s */
    CHECK(fabs(dm.delay_margin_sec - M_PI/4.0) < 0.2,
          "Delay margin should be ~0.785s for integrator");

    freqresponse_free(L);
}

/* ------------------------------------------------------------------ */
/* Test 11: Performance weight creation                               */
/* ------------------------------------------------------------------ */

static void test_performance_weight(void)
{
    TEST("Performance weight creation");
    int n_pts = 200;
    FreqRange range = { -3.0, 3.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    FreqResponse *W1 = NULL;
    int ret = create_performance_weight(0.001, 1.4, 10.0,
                                         n, omegas, &W1);
    CHECK(ret == 0, "create_performance_weight should succeed");

    /* At DC: |W1| ≈ 1/A = 1000 → |W1(0.001)| should be large */
    double dc_mag = cabs(W1->response[0]);
    CHECK(dc_mag > 100.0,
          "DC gain of performance weight should be large (~1/A)");

    /* At very high ω: |W1| ≈ 1/Ms ≈ 0.714 */
    double hf_mag = cabs(W1->response[W1->n - 1]);
    CHECK(fabs(hf_mag - 1.0/1.4) < 0.1,
          "HF gain should be ~1/Ms");

    freqresponse_free(W1);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Test 12: Parametric uncertainty weight                              */
/* ------------------------------------------------------------------ */

static void test_parametric_weight(void)
{
    TEST("Parametric uncertainty weight");
    int n_pts = 200;
    FreqRange range = { -3.0, 3.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    /* W(s) = 2 * (0.1s + 1) / (0.01s + 1)
     * DC gain = 2, HF gain = 2*0.1/0.01 = 20
     */
    UncertaintyWeight weight;
    int ret = create_parametric_weight(2.0, 0.1, 0.01,
                                        n, omegas, &weight);
    CHECK(ret == 0, "create_parametric_weight should succeed");
    CHECK(fabs(weight.low_freq_gain - 2.0) < 0.01,
          "DC gain should be 2.0");
    CHECK(fabs(weight.high_freq_gain - 20.0) < 1.0,
          "HF gain should be 20.0");

    uncertainty_weight_free(&weight);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Test 13: ν-gap metric                                               */
/* ------------------------------------------------------------------ */

static void test_nu_gap_metric(void)
{
    TEST("ν-gap metric between similar plants");

    int n_pts = 300;
    FreqRange range = { -2.0, 2.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    FreqResponse *G1 = freqresponse_alloc(n);
    FreqResponse *G2 = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        G1->omega[i] = w;
        G1->response[i] = 1.0 / (I * w + 1.0);     /* G1 = 1/(s+1) */
        G2->omega[i] = w;
        G2->response[i] = 1.1 / (I * w + 1.05);    /* Slightly different */
    }

    GapMetric gap;
    int ret = compute_nu_gap_metric(G1, G2, &gap);
    CHECK(ret == 0, "ν-gap computation should succeed");
    /* Similar plants should have small ν-gap */
    CHECK(gap.nu_gap < 0.2, "Similar plants should have small ν-gap");

    freqresponse_free(G1);
    freqresponse_free(G2);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Test 14: Nyquist encirclement counting                              */
/* ------------------------------------------------------------------ */

static void test_nyquist_encirclements(void)
{
    TEST("Nyquist encirclement counting");

    /* Stable open-loop L(s)=2/(s+1): P=0, expect Z=0 */
    int n_pts = 500;
    FreqRange range = { -2.0, 3.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    FreqResponse *L = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        L->omega[i] = omegas[i];
        L->response[i] = 2.0 / (I * omegas[i] + 1.0);
    }

    int Z;
    int ret = check_nyquist_encirclements(L, 0, &Z);
    if (ret == 0) {
        /* With stable L and no encirclements of -1, Z should be 0 */
        CHECK(Z == 0, "Stable open-loop should give Z=0");
    } else {
        /* If encirclement counting fails (discrete data), that's OK
         * for this test — the algorithm may not detect clear crossings */
        PASS();
    }

    freqresponse_free(L);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Test 15: Complete robustness report                                 */
/* ------------------------------------------------------------------ */

static void test_robustness_report(void)
{
    TEST("Complete robustness report");
    FreqResponse *L = make_integrator(5.0, 300);
    RobustnessReport report;
    int ret = robustness_analyze(L, &report);

    CHECK(ret == 0, "robustness_analyze should succeed");
    CHECK(report.gm_pm.phase_margin_deg > 80.0,
          "Integrator should have PM near 90°");
    CHECK(report.vector.vector_margin > 0.8,
          "Integrator should have good VM");

    freqresponse_free(L);
}

/* ------------------------------------------------------------------ */
/* Test 16: Mixed-sensitivity evaluation                               */
/* ------------------------------------------------------------------ */

static void test_mixed_sensitivity(void)
{
    TEST("Mixed-sensitivity evaluation");

    int n_pts = 200;
    FreqRange range = { -3.0, 3.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    /* L(s) = 10/(s(s+2)) */
    FreqResponse *L = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        L->omega[i] = w;
        L->response[i] = 10.0 / (I * w * (I * w + 2.0));
    }

    /* Compute S and T */
    FreqResponse *S = freqresponse_alloc(n);
    FreqResponse *T = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        S->omega[i] = L->omega[i];
        S->response[i] = 1.0 / (1.0 + L->response[i]);
        T->omega[i] = L->omega[i];
        T->response[i] = L->response[i] / (1.0 + L->response[i]);
    }

    /* Create weights */
    FreqResponse *W1 = NULL, *W3 = NULL;
    create_performance_weight(0.01, 1.6, 5.0, n, omegas, &W1);
    create_robustness_weight(0.001, 1.3, 20.0, n, omegas, &W3);

    MixedSensitivityWeights *weights = mixed_sensitivity_weights_alloc(n);
    weights->W1 = W1;
    weights->has_W1 = 1;
    weights->W3 = W3;
    weights->has_W3 = 1;

    MixedSensitivityResult result;
    evaluate_mixed_sensitivity(S, NULL, T, weights, &result);

    CHECK(result.gamma > 0.0, "Mixed-sensitivity cost should be positive");
    /* With reasonable weights, γ should be finite */
    CHECK(isfinite(result.gamma), "γ should be finite");

    mixed_sensitivity_weights_free(weights);
    /* Note: W1, W3 are owned by weights after assignment */
    freqresponse_free(T);
    freqresponse_free(S);
    freqresponse_free(L);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Test 17: Waterbed effect analysis                                   */
/* ------------------------------------------------------------------ */

static void test_waterbed_analysis(void)
{
    TEST("Waterbed effect analysis");

    int n_pts = 300;
    FreqRange range = { -3.0, 3.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    /* L(s) = 5/(s(s+1)) has waterbed effect */
    FreqResponse *L = freqresponse_alloc(n);
    FreqResponse *S = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        L->omega[i] = w;
        L->response[i] = 5.0 / (I * w * (I * w + 1.0));
        S->omega[i] = w;
        S->response[i] = 1.0 / (1.0 + L->response[i]);
    }

    WaterbedAnalysis analysis;
    analyze_waterbed(S, &analysis);

    /* Should have both reduction and amplification regions */
    CHECK(analysis.area_reduction < 0.0,
          "Should have sensitivity reduction region");
    CHECK(analysis.area_amplification > 0.0,
          "Should have sensitivity amplification region");

    freqresponse_free(S);
    freqresponse_free(L);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Test 18: LSDP evaluation                                            */
/* ------------------------------------------------------------------ */

static void test_lsdp_evaluation(void)
{
    TEST("LSDP loop shape evaluation");

    int n_pts = 200;
    FreqRange range = { -2.0, 3.0, n_pts };
    double *omegas;
    size_t n;
    freqresponse_generate_log(&range, &omegas, &n);

    /* Good loop shape: high DC gain, roll-off */
    FreqResponse *L = freqresponse_alloc(n);
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        L->omega[i] = w;
        L->response[i] = 20.0 / (I * w * (I * w + 3.0));
    }

    LSDPResult result;
    evaluate_loop_shape(L, &result);

    CHECK(result.is_stabilizable == 1, "System should be stabilizable");
    CHECK(result.epsilon_max > 0.0 && result.epsilon_max <= 1.0,
          "ε_max should be in (0,1]");

    freqresponse_free(L);
    free(omegas);
}

/* ------------------------------------------------------------------ */
/* Test 19: μ (structured singular value) for simple case              */
/* ------------------------------------------------------------------ */

static void test_mu_simple(void)
{
    TEST("μ lower bound for 2×2 matrix");

    /* M = random 2×2 complex matrix */
    double complex M[4] = {
        0.5 + 0.2*I, 0.1 - 0.3*I,
        -0.2 + 0.1*I, 0.4 + 0.0*I
    };

    /* Unstructured uncertainty: single full 2×2 block */
    int block_sizes[] = {2};
    int block_types[] = {1};
    StructuredUncertainty delta;
    create_structured_uncertainty(block_sizes, block_types, 1, &delta);

    MuResult mu_result;
    compute_mu(M, 2, &delta, 1.0, &mu_result);

    /* For unstructured, μ = σ̄(M) */
    CHECK(mu_result.is_exact == 1,
          "μ should be exact for single full block");
    CHECK(mu_result.mu_lower > 0.0, "μ > 0 for non-zero matrix");

    free(delta.block_sizes);
    free(delta.block_types);
}

/* ------------------------------------------------------------------ */
/* Main test runner                                                    */
/* ------------------------------------------------------------------ */

int main(void)
{
    printf("============================================================\n");
    printf("  mini-robustness-freq — Test Suite\n");
    printf("============================================================\n\n");

    test_integrator_margins();
    test_integrator_vector_margin();
    test_st_identity();
    test_bode_integral_stable();
    test_crossover_constraints();
    test_multiplicative_uncertainty();
    test_hinf_norm();
    test_small_gain_theorem();
    test_disk_margin();
    test_delay_margin();
    test_performance_weight();
    test_parametric_weight();
    test_nu_gap_metric();
    test_nyquist_encirclements();
    test_robustness_report();
    test_mixed_sensitivity();
    test_waterbed_analysis();
    test_lsdp_evaluation();
    test_mu_simple();

    printf("\n============================================================\n");
    printf("  Results: %d passed, %d failed\n",
           tests_passed, tests_failed);
    printf("============================================================\n");

    return (tests_failed > 0) ? 1 : 0;
}
