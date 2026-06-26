/**
 * test_loop_shaping.c - Tests for mini-loop-shaping module
 *
 * Tests cover: specification creation, polynomial operations,
 * transfer function construction, lead/lag design, sensitivity
 * analysis, Bode integral, and loop shape design procedure.
 */
#include "loop_shape_spec.h"
#include "loop_transfer.h"
#include "loop_shape_design.h"
#include "sensitivity_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0;
static int tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)

static void test_spec_create(void) {
    TEST("spec_create");
    LoopShapeSpec *s = loop_shape_spec_create();
    if (s == NULL) { FAIL("allocation"); return; }
    assert(s->omega_c == 10.0);
    assert(s->phase_margin_min == 45.0);
    assert(s->rolloff_order == 1);
    assert(loop_shape_spec_validate(s) == 0);
    loop_shape_spec_free(s);
    PASS();
}

static void test_spec_tracking(void) {
    TEST("spec_tracking");
    LoopShapeSpec *s = loop_shape_spec_create();
    loop_shape_spec_set_for_tracking(s, 20.0, 10.0);
    assert(s->omega_c > 0);
    assert(s->phase_margin_min > 0);
    loop_shape_spec_free(s);
    PASS();
}

static void test_poly_ops(void) {
    TEST("poly_ops");
    double c[] = {1.0, 2.0, 3.0};
    Polynomial *p = poly_create_from_array(c, 2);
    assert(p != NULL);
    assert(fabs(poly_eval(p, 1.0) - 6.0) < 1e-10);
    assert(poly_effective_degree(p) == 2);
    poly_free(p);
    PASS();
}

static void test_poly_add(void) {
    TEST("poly_add");
    double c1[] = {1.0, 1.0}, c2[] = {2.0, 3.0};
    Polynomial *a = poly_create_from_array(c1, 1);
    Polynomial *b = poly_create_from_array(c2, 1);
    Polynomial *s = poly_add(a, b);
    assert(s != NULL);
    assert(fabs(poly_eval(s, 0.0) - 3.0) < 1e-10);
    poly_free(a); poly_free(b); poly_free(s);
    PASS();
}

static void test_tf_create(void) {
    TEST("tf_create");
    TransferFunction *tf = tf_create_first_order(1.0, 0.1);
    assert(tf != NULL);
    assert(tf->is_stable == 1);
    assert(tf->is_strictly_proper == 1);
    double mag0 = tf_eval_magnitude(tf, 0.0);
    assert(fabs(mag0 - 1.0) < 0.1);
    tf_free(tf);
    PASS();
}

static void test_tf_series(void) {
    TEST("tf_series");
    TransferFunction *a = tf_create_first_order(2.0, 0.5);
    TransferFunction *b = tf_create_integrator(3.0);
    TransferFunction *c = tf_series(a, b);
    assert(c != NULL);
    assert(c->n_poles == 2);
    assert(fabs(c->gain - 12.0) < 1e-6);
    tf_free(a); tf_free(b); tf_free(c);
    PASS();
}

static void test_lead_design(void) {
    TEST("lead_design");
    LeadCompensator lead = lead_design(45.0, 10.0);
    assert(lead.T > 0.0);
    assert(lead.alpha < 1.0);
    assert(lead.alpha > 0.0);
    double phase = lead_phase_at(&lead, lead.omega_m);
    double phase_deg = phase * 180.0 / 3.14159265358979323846;
    assert(fabs(phase_deg - lead.phi_max_deg) < 2.0);
    PASS();
}

static void test_lag_design(void) {
    TEST("lag_design");
    LagCompensator lag = lag_design(10.0, 1.0);
    assert(lag.beta == 10.0);
    assert(lag.T > 0.0);
    assert(lag.low_freq_gain_boost == 10.0);
    PASS();
}

static void test_sensitivity_compute(void) {
    TEST("sensitivity_compute");
    TransferFunction *L = tf_create_integrator(5.0);
    double omegas[100];
    generate_log_space(omegas, 100, -2.0, 2.0);
    FrequencyResponse *Lfr = freqresp_alloc(100);
    FrequencyResponse *Sfr = freqresp_alloc(100);
    tf_frequency_response(L, omegas, 100, Lfr);
    sensitivity_compute_S(Lfr, Sfr);
    double Ms = sensitivity_peak(Sfr);
    assert(Ms > 0.5);
    freqresp_free(Lfr); freqresp_free(Sfr);
    tf_free(L);
    PASS();
}

static void test_bode_integral(void) {
    TEST("bode_integral");
    TransferFunction *L = tf_create_integrator(1.0);
    double omegas[200];
    generate_log_space(omegas, 200, -3.0, 3.0);
    FrequencyResponse *Lfr = freqresp_alloc(200);
    FrequencyResponse *Sfr = freqresp_alloc(200);
    tf_frequency_response(L, omegas, 200, Lfr);
    sensitivity_compute_S(Lfr, Sfr);
    BodeIntegralResult result;
    bode_integral_compute(Sfr, NULL, 0, &result);
    assert(result.is_stable_open_loop);
    freqresp_free(Lfr); freqresp_free(Sfr);
    tf_free(L);
    PASS();
}

static void test_loop_shape_design(void) {
    TEST("loop_shape_design");
    LoopShapeDesign *d = loop_shape_design_for_dc_motor(100.0, 0.05, 20.0, 50.0);
    assert(d != NULL);
    double omegas[100];
    generate_log_space(omegas, 100, -1.0, 3.0);
    int ret = loop_shape_design_run(d, omegas, 100);
    assert(ret == 0 || ret == 1);
    assert(d->iteration <= d->max_iterations);
    print_loop_shape_report(d);
    loop_shape_design_free(d);
    PASS();
}

int main(void) {
    printf("========================================\n");
    printf("  mini-loop-shaping Test Suite\n");
    printf("========================================\n\n");

    test_spec_create();
    test_spec_tracking();
    test_poly_ops();
    test_poly_add();
    test_tf_create();
    test_tf_series();
    test_lead_design();
    test_lag_design();
    test_sensitivity_compute();
    test_bode_integral();
    test_loop_shape_design();

    printf("\n========================================\n");
    printf("  RESULTS: %d/%d tests passed\n",
           tests_passed, tests_run);
    printf("========================================\n");

    return (tests_passed == tests_run) ? 0 : 1;
}
