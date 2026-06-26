/**
 * test_gain_phase_margin.c — Comprehensive Tests for mini-gain-phase-margin
 *
 * Tests cover: frequency response allocation, transfer function creation,
 * frequency response evaluation, gain/phase margin computation,
 * vector margin, stability assessment, disk margin, Bode stability,
 * Nyquist stability, lead/lag design, and robust margins.
 */
#include "gain_phase_margin.h"
#include "frequency_response.h"
#include "nyquist_margin.h"
#include "bode_stability.h"
#include "margin_optimization.h"
#include "robust_margins.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0;
static int tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)

/* ------------------------------------------------------------------ */
/* Core Margin Computation Tests                                       */
/* ------------------------------------------------------------------ */

static void test_freq_response_alloc(void) {
    TEST("freq_response_alloc");
    FrequencyResponse *fr = freq_response_alloc(100);
    if (!fr) { FAIL("allocation"); return; }
    assert(fr->n == 100);
    assert(fr->capacity == 100);
    assert(fr->omega != NULL);
    assert(fr->real_part != NULL);
    assert(fr->magnitude != NULL);
    freq_response_free(fr);
    PASS();
}

static void test_freq_response_mag_to_db(void) {
    TEST("freq_response_mag_to_db");
    assert(fabs(freq_response_mag_to_db(1.0) - 0.0) < 1e-10);
    assert(fabs(freq_response_mag_to_db(10.0) - 20.0) < 1e-10);
    assert(fabs(freq_response_mag_to_db(0.1) + 20.0) < 1e-10);
    assert(fabs(freq_response_mag_to_db(2.0) - 6.0205999) < 0.1);
    PASS();
}

static void test_tf_create_first_order(void) {
    TEST("tf_create_first_order");
    TransferFunction *tf = tf_create_first_order(1.0, 0.1);
    if (!tf) { FAIL("allocation"); return; }
    assert(tf->n_poles == 1);
    assert(tf->n_zeros == 0);
    assert(tf->is_proper == 1);
    assert(tf->is_strictly_proper == 1);
    /* Pole at s = -1/τ = -10 */
    assert(fabs(tf->poles_real[0] + 10.0) < 1e-10);
    tf_free(tf);
    PASS();
}

static void test_tf_create_second_order(void) {
    TEST("tf_create_second_order");
    TransferFunction *tf = tf_create_second_order(1.0, 10.0, 0.5);
    if (!tf) { FAIL("allocation"); return; }
    assert(tf->n_poles == 2);
    assert(tf->n_zeros == 0);
    assert(fabs(tf->gain - 100.0) < 1e-10);
    tf_free(tf);
    PASS();
}

static void test_tf_create_integrator(void) {
    TEST("tf_create_integrator");
    TransferFunction *tf = tf_create_integrator();
    if (!tf) { FAIL("allocation"); return; }
    assert(tf->n_poles == 1);
    assert(fabs(tf->poles_real[0] - 0.0) < 1e-15);
    assert(fabs(tf->gain - 1.0) < 1e-10);
    tf_free(tf);
    PASS();
}

static void test_tf_add_conjugate_pair(void) {
    TEST("tf_add_conjugate_pair");
    TransferFunction *tf = tf_alloc(4, 2);
    if (!tf) { FAIL("allocation"); return; }
    assert(tf_add_conjugate_pair(tf, -2.0, 5.0, 1) == 0);
    assert(tf->n_poles == 2);
    assert(fabs(tf->poles_real[0] + 2.0) < 1e-10);
    assert(fabs(tf->poles_imag[0] - 5.0) < 1e-10);
    assert(fabs(tf->poles_imag[1] + 5.0) < 1e-10);
    tf_free(tf);
    PASS();
}

/* ------------------------------------------------------------------ */
/* Frequency Response Evaluation                                       */
/* ------------------------------------------------------------------ */

static void test_eval_freq_response(void) {
    TEST("eval_freq_response");
    TransferFunction *tf = tf_create_first_order(1.0, 0.1);
    if (!tf) { FAIL("tf alloc"); return; }
    double omega[] = {0.1, 1.0, 10.0, 100.0};
    FrequencyResponse *fr = eval_frequency_response(tf, omega, 4);
    if (!fr) { FAIL("freq eval"); tf_free(tf); return; }
    /* At ω=0.1: |G| ≈ 0.995, near DC */
    assert(fr->magnitude[0] > 0.9 && fr->magnitude[0] < 1.1);
    /* At ω=10: |G| ≈ 1/√2 ≈ 0.707 (break frequency = 1/τ = 10) */
    assert(fr->magnitude[2] < 0.8);
    freq_response_free(fr);
    tf_free(tf);
    PASS();
}

static void test_freq_resp_series(void) {
    TEST("freq_resp_series");
    TransferFunction *tf1 = tf_create_first_order(1.0, 0.1);
    TransferFunction *tf2 = tf_create_first_order(2.0, 0.5);
    double omega[] = {1.0, 10.0};
    FrequencyResponse *G1 = eval_frequency_response(tf1, omega, 2);
    FrequencyResponse *G2 = eval_frequency_response(tf2, omega, 2);
    if (!G1 || !G2) { FAIL("eval"); goto cleanup_series; }
    FrequencyResponse *G = freq_response_series(G1, G2);
    if (!G) { FAIL("series"); goto cleanup_series; }
    /* |G1*G2| = |G1| * |G2| */
    assert(fabs(G->magnitude[0] - G1->magnitude[0] * G2->magnitude[0]) < 1e-10);
    freq_response_free(G);
cleanup_series:
    freq_response_free(G1);
    freq_response_free(G2);
    tf_free(tf1);
    tf_free(tf2);
    PASS();
}

/* ------------------------------------------------------------------ */
/* Gain and Phase Margin Tests                                         */
/* ------------------------------------------------------------------ */

static void test_compute_gain_margin(void) {
    TEST("compute_gain_margin");
    /* First-order system: G(s)=1/(s+1), infinite GM */
    TransferFunction *tf = tf_create_first_order(1.0, 1.0);
    if (!tf) { FAIL("tf"); return; }
    double *omega = generate_frequency_grid(0.01, 100.0, 200, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }
    FrequencyResponse *L = eval_frequency_response(tf, omega, 200);
    if (!L) { free(omega); tf_free(tf); return; }

    GainMargin gm;
    int ret = compute_gain_margin(L, &gm);
    assert(ret >= 0);
    /* First-order has no -180° crossing → infinite GM */
    assert(isinf(gm.gm_db) || gm.gm_db > 100.0);

    freq_response_free(L);
    free(omega);
    tf_free(tf);
    PASS();
}

static void test_compute_phase_margin(void) {
    TEST("compute_phase_margin");
    /* G(s)=10/(s+2): K=10, τ=0.5, pole at -2 */
    TransferFunction *tf = tf_alloc(1, 0);
    if (!tf) { FAIL("alloc"); return; }
    tf_set_gain(tf, 10.0);
    tf_add_pole(tf, -2.0, 0.0);
    double *omega = generate_frequency_grid(0.01, 1000.0, 500, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }
    FrequencyResponse *L = eval_frequency_response(tf, omega, 500);
    if (!L) { free(omega); tf_free(tf); return; }

    PhaseMargin pm;
    int ret = compute_phase_margin(L, &pm);
    assert(ret >= 0);
    /* This stable first-order system has PM > 0 */
    assert(pm.pm_deg > 0.0);

    freq_response_free(L);
    free(omega);
    tf_free(tf);
    PASS();
}

static void test_compute_stability_margins(void) {
    TEST("compute_stability_margins");
    /* G(s)=2/(s(s+1)): Type 1, should have finite GM and PM */
    TransferFunction *tf = tf_alloc(2, 0);
    if (!tf) { FAIL("alloc"); return; }
    tf_set_gain(tf, 2.0);
    tf_add_pole(tf, 0.0, 0.0);    /* integrator */
    tf_add_pole(tf, -1.0, 0.0);
    double *omega = generate_frequency_grid(0.01, 100.0, 500, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }
    FrequencyResponse *L = eval_frequency_response(tf, omega, 500);
    if (!L) { free(omega); tf_free(tf); return; }

    StabilityMargins sm;
    int ret = compute_stability_margins(L, &sm);
    assert(ret >= 0);
    /* Type-1 system with K=2 should be stable */
    assert(sm.is_stable == 1);
    assert(sm.pm.pm_deg > 0.0);

    freq_response_free(L);
    free(omega);
    tf_free(tf);
    PASS();
}

static void test_vector_margin(void) {
    TEST("vector_margin");
    TransferFunction *tf = tf_create_second_order(1.0, 5.0, 0.3);
    if (!tf) { FAIL("tf"); return; }
    double *omega = generate_frequency_grid(0.01, 1000.0, 300, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }
    FrequencyResponse *L = eval_frequency_response(tf, omega, 300);
    if (!L) { free(omega); tf_free(tf); return; }

    VectorMargin vm;
    int ret = compute_vector_margin(L, &vm);
    assert(ret >= 0);
    assert(vm.vm > 0.0);
    assert(vm.vm <= 1.0);  /* Vector margin <= 1 for stable systems */

    freq_response_free(L);
    free(omega);
    tf_free(tf);
    PASS();
}

/* ------------------------------------------------------------------ */
/* Margin Quality and Classification                                   */
/* ------------------------------------------------------------------ */

static void test_classify_margin_quality(void) {
    TEST("classify_margin_quality");
    assert(classify_margin_quality(12.0, 60.0) == MARGIN_QUALITY_EXCELLENT);
    assert(classify_margin_quality(8.0, 45.0) == MARGIN_QUALITY_GOOD);
    assert(classify_margin_quality(6.0, 30.0) == MARGIN_QUALITY_ADEQUATE);
    assert(classify_margin_quality(3.0, 15.0) == MARGIN_QUALITY_MARGINAL);
    assert(classify_margin_quality(1.0, 5.0) == MARGIN_QUALITY_POOR);
    assert(classify_margin_quality(-1.0, 10.0) == MARGIN_QUALITY_UNSTABLE);
    assert(classify_margin_quality(5.0, -5.0) == MARGIN_QUALITY_UNSTABLE);
    PASS();
}

static void test_margins_to_string(void) {
    TEST("margins_to_string");
    const char *s = margins_to_string(6.0, 45.0);
    assert(s != NULL);
    PASS();
}

/* ------------------------------------------------------------------ */
/* Disk Margin Tests                                                   */
/* ------------------------------------------------------------------ */

static void test_symmetric_disk_margin(void) {
    TEST("symmetric_disk_margin");
    TransferFunction *tf = tf_create_second_order(1.0, 10.0, 0.5);
    if (!tf) { FAIL("tf"); return; }
    double *omega = generate_frequency_grid(0.01, 1000.0, 300, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }
    FrequencyResponse *L = eval_frequency_response(tf, omega, 300);
    if (!L) { free(omega); tf_free(tf); return; }

    DiskMargin dm;
    int ret = compute_symmetric_disk_margin(L, &dm);
    assert(ret >= 0);
    assert(dm.radius > 0.0);
    assert(dm.radius <= 1.0);
    /* PM from disk should be non-negative for stable 2nd order */
    assert(dm.pm_deg >= 0.0);

    freq_response_free(L);
    free(omega);
    tf_free(tf);
    PASS();
}

static void test_nichols_margin(void) {
    TEST("nichols_margin");
    TransferFunction *tf = tf_create_second_order(1.0, 5.0, 0.4);
    if (!tf) { FAIL("tf"); return; }
    double *omega = generate_frequency_grid(0.01, 500.0, 300, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }
    FrequencyResponse *L = eval_frequency_response(tf, omega, 300);
    if (!L) { free(omega); tf_free(tf); return; }

    NicholsMargin nm;
    int ret = compute_nichols_margin(L, &nm);
    assert(ret >= 0);
    /* Should have finite Nichols margin values */
    PASS();

    freq_response_free(L);
    free(omega);
    tf_free(tf);
}

/* ------------------------------------------------------------------ */
/* Nyquist Stability Analysis                                          */
/* ------------------------------------------------------------------ */

static void test_nyquist_stability(void) {
    TEST("nyquist_stability");
    TransferFunction *tf = tf_create_second_order(1.0, 5.0, 0.5);
    if (!tf) { FAIL("tf"); return; }
    double *omega = generate_frequency_grid(0.01, 1000.0, 400, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }
    FrequencyResponse *L = eval_frequency_response(tf, omega, 400);
    if (!L) { free(omega); tf_free(tf); return; }

    NyquistAnalysis na;
    int ret = analyze_nyquist_stability(L, 0, &na);
    assert(ret >= 0);
    /* Stable minimum-phase system: N=0, Z=0 */
    assert(na.result == NYQUIST_STABLE);
    assert(na.encirclements == 0);
    assert(na.vector_margin > 0.0);

    nyquist_analysis_free(&na);
    freq_response_free(L);
    free(omega);
    tf_free(tf);
    PASS();
}

/* ------------------------------------------------------------------ */
/* Bode Stability Criterion                                            */
/* ------------------------------------------------------------------ */

static void test_bode_stability_criterion(void) {
    TEST("bode_stability_criterion");
    TransferFunction *tf = tf_create_second_order(1.0, 5.0, 0.7);
    if (!tf) { FAIL("tf"); return; }
    double *omega = generate_frequency_grid(0.01, 1000.0, 300, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }
    FrequencyResponse *L = eval_frequency_response(tf, omega, 300);
    if (!L) { free(omega); tf_free(tf); return; }

    BodeStability bs;
    int ret = apply_bode_stability_criterion(L, 1, 0, &bs);
    assert(ret >= 0);
    assert(bs.is_stable == 1);
    assert(bs.pm_deg_bode > 0.0);

    bode_stability_free(&bs);
    freq_response_free(L);
    free(omega);
    tf_free(tf);
    PASS();
}

static void test_gain_phase_relation(void) {
    TEST("gain_phase_relation");
    /* Use second-order system at a frequency well above break for clear slope */
    TransferFunction *tf = tf_create_second_order(1.0, 10.0, 0.5);
    if (!tf) { FAIL("tf"); return; }
    double *omega = generate_frequency_grid(0.01, 1000.0, 500, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }
    FrequencyResponse *L = eval_frequency_response(tf, omega, 500);
    if (!L) { free(omega); tf_free(tf); return; }

    /* Analyze at ω=100, well above natural frequency: slope should be ~ -40 dB/dec */
    GainPhaseRelation gpr;
    int ret = analyze_gain_phase_relation(L, 100.0, &gpr);
    assert(ret >= 0);
    /* Slope should be negative (decaying magnitude) */
    assert(gpr.slope_at_cross < -10.0);

    freq_response_free(L);
    free(omega);
    tf_free(tf);
    PASS();
}

/* ------------------------------------------------------------------ */
/* Lead/Lag Design Tests                                               */
/* ------------------------------------------------------------------ */

static void test_design_lead_for_pm(void) {
    TEST("design_lead_for_pm");
    TransferFunction *plant = tf_create_second_order(1.0, 5.0, 0.3);
    if (!plant) { FAIL("plant"); return; }

    LeadDesign ld;
    int ret = design_lead_for_pm(plant, 50.0, &ld);
    assert(ret >= 0);
    assert(ld.alpha >= 1.0);
    assert(ld.T > 0.0);

    tf_free(plant);
    PASS();
}

static void test_optimize_gain_for_pm(void) {
    TEST("optimize_gain_for_pm");
    TransferFunction *plant = tf_create_first_order(1.0, 0.1);
    if (!plant) { FAIL("plant"); return; }

    double K, achieved_pm;
    int ret = optimize_gain_for_pm(plant, 60.0, &K, &achieved_pm);
    assert(ret >= 0);
    assert(K > 0.0);
    assert(achieved_pm > 0.0);

    tf_free(plant);
    PASS();
}

/* ------------------------------------------------------------------ */
/* Robust Margins Tests                                                */
/* ------------------------------------------------------------------ */

static void test_chordal_distance(void) {
    TEST("chordal_distance");
    double complex p1 = 1.0 + I * 0.0;
    double complex p2 = 2.0 + I * 0.0;
    double kappa = compute_chordal_distance(p1, p2);
    assert(kappa >= 0.0 && kappa <= 1.0);
    PASS();
}

static void test_vinnicombe_gap(void) {
    TEST("vinnicombe_gap");
    TransferFunction *P1 = tf_create_first_order(1.0, 0.1);
    TransferFunction *P2 = tf_create_first_order(1.0, 0.12);
    if (!P1 || !P2) { FAIL("alloc"); goto cleanup_gap; }
    double *omega = generate_frequency_grid(0.01, 1000.0, 200, GRID_LOGARITHMIC);
    if (!omega) goto cleanup_gap;

    GapMetric gm;
    int ret = compute_vinnicombe_gap(P1, P2, omega, 200, &gm);
    assert(ret >= 0);
    assert(gm.nu_gap >= 0.0 && gm.nu_gap <= 1.0);
    /* Similar plants → small gap */
    assert(gm.nu_gap < 0.5);

    gap_metric_free(&gm);
    free(omega);
cleanup_gap:
    tf_free(P1);
    tf_free(P2);
    PASS();
}

static void test_aerospace_margins(void) {
    TEST("aerospace_margins");
    TransferFunction *tf = tf_create_second_order(1.0, 10.0, 0.6);
    if (!tf) { FAIL("tf"); return; }
    double *omega = generate_frequency_grid(0.01, 1000.0, 200, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }
    FrequencyResponse *L = eval_frequency_response(tf, omega, 200);
    if (!L) { free(omega); tf_free(tf); return; }

    StabilityMargins sm;
    compute_stability_margins(L, &sm);
    /* Check aerospace spec */
    int pass_primary = check_aerospace_margins(&sm, 1);
    /* Well-damped 2nd order should pass */
    assert(pass_primary == 1);

    freq_response_free(L);
    free(omega);
    tf_free(tf);
    PASS();
}

static void test_statistical_margins(void) {
    TEST("statistical_margins");
    TransferFunction *tf = tf_create_second_order(1.0, 5.0, 0.5);
    if (!tf) { FAIL("tf"); return; }
    double param_std[] = {0.1};
    StatisticalMargins sm;
    int ret = compute_statistical_margins(tf, param_std, 1, 50, &sm);
    assert(ret >= 0);
    assert(sm.n_samples == 50);
    assert(sm.prob_stable >= 0.0 && sm.prob_stable <= 1.0);

    tf_free(tf);
    PASS();
}

/* ------------------------------------------------------------------ */
/* Polynomial Operations                                               */
/* ------------------------------------------------------------------ */

static void test_poly_eval(void) {
    TEST("poly_eval");
    Polynomial *p = poly_alloc(3);
    assert(p != NULL);
    p->coeffs[0] = 1.0; /* 1 */
    p->coeffs[1] = 2.0; /* 2s */
    p->coeffs[2] = 3.0; /* 3s² */
    p->degree = 2;
    /* p(2) = 1 + 4 + 12 = 17 */
    assert(fabs(poly_eval(p, 2.0) - 17.0) < 1e-10);
    poly_free(p);
    PASS();
}

static void test_poly_add(void) {
    TEST("poly_add");
    Polynomial *a = poly_alloc(2);
    Polynomial *b = poly_alloc(2);
    a->coeffs[0] = 1.0; a->coeffs[1] = 1.0; a->degree = 1; /* 1+s */
    b->coeffs[0] = 2.0; b->coeffs[1] = 3.0; b->degree = 1; /* 2+3s */
    Polynomial *s = poly_add(a, b);
    assert(s != NULL);
    assert(fabs(poly_eval(s, 0.0) - 3.0) < 1e-10);
    assert(fabs(poly_eval(s, 1.0) - 7.0) < 1e-10);
    poly_free(a); poly_free(b); poly_free(s);
    PASS();
}

/* ------------------------------------------------------------------ */
/* Bode Diagram and Sensitivity                                        */
/* ------------------------------------------------------------------ */

static void test_bode_diagram(void) {
    TEST("bode_diagram");
    TransferFunction *tf = tf_create_first_order(1.0, 0.1);
    if (!tf) { FAIL("tf"); return; }
    double *omega = generate_frequency_grid(0.1, 100.0, 100, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }

    BodeDiagram bd;
    int ret = compute_bode_diagram(tf, omega, 100, &bd);
    assert(ret >= 0);
    assert(bd.n == 100);
    /* DC gain ≈ 0 dB for K=1 */
    assert(fabs(bd.mag_db_exact[0]) < 3.0);

    bode_diagram_free(&bd);
    free(omega);
    tf_free(tf);
    PASS();
}

static void test_bode_integral(void) {
    TEST("bode_integral");
    /* Simple first-order closed loop */
    TransferFunction *tf = tf_create_first_order(1.0, 0.1);
    if (!tf) { FAIL("tf"); return; }
    double *omega = generate_frequency_grid(0.01, 1000.0, 200, GRID_LOGARITHMIC);
    if (!omega) { tf_free(tf); return; }
    FrequencyResponse *L = eval_frequency_response(tf, omega, 200);
    if (!L) { free(omega); tf_free(tf); return; }

    FrequencyResponse *S = freq_response_alloc(200);
    if (S) {
        freq_response_sensitivity(L, S, NULL);

        BodeIntegral bi;
        int ret = compute_bode_integral(S, 0, NULL, &bi);
        assert(ret >= 0);
        /* Stable plant, no RHP poles → integral should be 0 */
        assert(fabs(bi.theoretical_value) < 1e-10);

        bode_integral_free(&bi);
        freq_response_free(S);
    }

    freq_response_free(L);
    free(omega);
    tf_free(tf);
    PASS();
}

/* ------------------------------------------------------------------ */
/* Margin Tradeoff Tests                                               */
/* ------------------------------------------------------------------ */

static void test_margin_tradeoff(void) {
    TEST("margin_tradeoff");
    TransferFunction *plant = tf_create_second_order(1.0, 10.0, 0.3);
    if (!plant) { FAIL("plant"); return; }

    MarginTradeoff mt;
    int ret = compute_margin_tradeoff(plant, 0.1, 10.0, 30, &mt);
    assert(ret >= 0);
    assert(mt.n_points == 30);
    assert(mt.max_achievable_pm > 0.0);

    margin_tradeoff_free(&mt);
    tf_free(plant);
    PASS();
}

static void test_fundamental_limits(void) {
    TEST("fundamental_limits");
    /* Minimum-phase plant: no fundamental Ms limit beyond 1 */
    TransferFunction *plant = tf_create_first_order(1.0, 0.1);
    if (!plant) { FAIL("plant"); return; }

    double ms_min = compute_min_peak_sensitivity(plant);
    assert(ms_min >= 1.0);

    double bw_limit = compute_bandwidth_limit(plant);
    assert(bw_limit > 0.0);

    tf_free(plant);
    PASS();
}

/* ------------------------------------------------------------------ */
/* Main Test Runner                                                    */
/* ------------------------------------------------------------------ */

int main(void) {
    printf("=== mini-gain-phase-margin Test Suite ===\n\n");

    test_freq_response_alloc();
    test_freq_response_mag_to_db();
    test_tf_create_first_order();
    test_tf_create_second_order();
    test_tf_create_integrator();
    test_tf_add_conjugate_pair();
    test_eval_freq_response();
    test_freq_resp_series();
    test_compute_gain_margin();
    test_compute_phase_margin();
    test_compute_stability_margins();
    test_vector_margin();
    test_classify_margin_quality();
    test_margins_to_string();
    test_symmetric_disk_margin();
    test_nichols_margin();
    test_nyquist_stability();
    test_bode_stability_criterion();
    test_gain_phase_relation();
    test_design_lead_for_pm();
    test_optimize_gain_for_pm();
    test_chordal_distance();
    test_vinnicombe_gap();
    test_aerospace_margins();
    test_statistical_margins();
    test_poly_eval();
    test_poly_add();
    test_bode_diagram();
    test_bode_integral();
    test_margin_tradeoff();
    test_fundamental_limits();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
