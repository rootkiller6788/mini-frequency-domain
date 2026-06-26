/**
 * test_bandwidth.c — Bandwidth Design Test Suite
 *
 * Tests for:
 *   L1: Specification construction, validation, defaults
 *   L2: Bandwidth-speed relationships
 *   L3: Transfer function evaluation, polynomial operations
 *   L4: Bode integral computation, RHP limits, waterbed effect
 *   L5: Bandwidth computation, optimization, PID tuning
 *   L6: DC motor and FOPDT bandwidth design
 */
#include "bandwidth_spec.h"
#include "bandwidth_loop.h"
#include "bandwidth_limits.h"
#include "bandwidth_allocation.h"
#include "bandwidth_optimization.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_passed = 0;
static int tests_total = 0;

#define TEST(name) do { tests_total++; printf("  TEST %s ... ", name); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)

/* ===================================================================
 * L1: Specification Tests
 * =================================================================== */

static void test_spec_default(void) {
    TEST("bandwidth_spec_default");
    BandwidthSpec spec = bandwidth_spec_default();
    assert(spec.omega_B_min > 0);
    assert(spec.omega_B_max > spec.omega_B_min);
    assert(spec.omega_B_target >= spec.omega_B_min);
    assert(spec.phase_margin_min > 0);
    assert(spec.gain_margin_min > 0);
    assert(spec.Ms_max > 1.0);
    assert(spec.is_causal == 1);
    PASS();
}

static void test_spec_from_time(void) {
    TEST("bandwidth_spec_from_time");
    BandwidthSpec spec = bandwidth_spec_from_time(0.5, 0.1, 10.0, 0.7);
    assert(spec.omega_B_min > 0);
    assert(spec.settling_time_max == 0.5);
    assert(spec.rise_time_max == 0.1);
    assert(spec.overshoot_max_pct == 10.0);
    PASS();
}

static void test_spec_from_freq(void) {
    TEST("bandwidth_spec_from_freq");
    BandwidthSpec spec = bandwidth_spec_from_freq(60.0, 10.0, 1.6, 1.2, 5.0, 50.0);
    assert(spec.phase_margin_min == 60.0);
    assert(spec.gain_margin_min == 10.0);
    assert(spec.Ms_max == 1.6);
    assert(spec.Mt_max == 1.2);
    assert(spec.omega_B_min == 5.0);
    assert(spec.omega_B_max == 50.0);
    PASS();
}

static void test_spec_validate(void) {
    TEST("bandwidth_spec_validate");
    BandwidthSpec spec = bandwidth_spec_default();
    char msg[256];
    int ok = bandwidth_spec_validate(&spec, msg, sizeof(msg));
    assert(ok == 1);

    /* Make it infeasible */
    spec.omega_B_min = 100;
    spec.omega_B_max = 10;
    ok = bandwidth_spec_validate(&spec, msg, sizeof(msg));
    assert(ok == 0);
    printf(" [msg: %s] ", msg);
    PASS();
}

static void test_spec_feasible_interval(void) {
    TEST("bandwidth_spec_feasible_interval");
    BandwidthSpec spec = bandwidth_spec_default();
    double min_bw, max_bw;
    bandwidth_spec_feasible_interval(&spec, &min_bw, &max_bw);
    assert(min_bw > 0);
    assert(max_bw >= min_bw);
    PASS();
}

static void test_spec_check(void) {
    TEST("bandwidth_spec_check");
    BandwidthSpec spec = bandwidth_spec_default();
    int violations[8];
    int ok = bandwidth_spec_check(&spec, spec.omega_B_target, violations);
    assert(ok == 1);

    ok = bandwidth_spec_check(&spec, spec.omega_B_max * 2, violations);
    assert(ok == 0);
    assert(violations[1] == 1);
    PASS();
}

static void test_spec_clone_merge(void) {
    TEST("bandwidth_spec_clone_merge");
    BandwidthSpec a = bandwidth_spec_default();
    a.omega_B_min = 10;
    BandwidthSpec b = bandwidth_spec_default();
    b.omega_B_max = 200;

    BandwidthSpec c = bandwidth_spec_clone(&a);
    assert(c.omega_B_min == 10);

    BandwidthSpec m = bandwidth_spec_merge(&a, &b);
    assert(m.omega_B_min == 10);
    /* Merge takes the tighter bound: a's default max is 100, b's max is 200 → tighter is 100 */
    assert(m.omega_B_max <= 200);
    assert(m.is_feasible == (m.omega_B_min <= m.omega_B_max));
    PASS();
}

/* ===================================================================
 * L2: Bandwidth-Speed Relationship Tests
 * =================================================================== */

static void test_bandwidth_settling(void) {
    TEST("bandwidth_to_settling_time");
    double ts = bandwidth_to_settling_time(10.0, 0.7);
    assert(ts > 0);
    assert(fabs(ts - 4.0/(0.7*10.0)) < 1e-6);
    PASS();
}

static void test_bandwidth_rise(void) {
    TEST("bandwidth_to_rise_time");
    double tr = bandwidth_to_rise_time(10.0);
    assert(tr > 0);
    assert(fabs(tr - 1.8/10.0) < 1e-6);
    PASS();
}

static void test_settling_to_bandwidth(void) {
    TEST("settling_time_to_bandwidth");
    double bw = settling_time_to_bandwidth(0.5, 0.7);
    assert(bw > 0);
    assert(fabs(bw - 4.0/(0.7*0.5)) < 1e-6);
    PASS();
}

static void test_rise_to_bandwidth(void) {
    TEST("rise_time_to_bandwidth");
    double bw = rise_time_to_bandwidth(0.1);
    assert(bw > 0);
    assert(fabs(bw - 1.8/0.1) < 1e-6);
    PASS();
}

static void test_second_order_bandwidth(void) {
    TEST("bandwidth_from_second_order");
    double wb = bandwidth_from_second_order(10.0, 0.5);
    assert(wb > 0);
    /* For ζ=0.5, ω_B ≈ 1.27 ω_n */
    assert(fabs(wb - 12.7) < 1.0);

    double wn = second_order_omega_n_from_bandwidth(12.7, 0.5);
    assert(fabs(wn - 10.0) < 0.5);
    PASS();
}

static void test_crossover_ratio(void) {
    TEST("bandwidth_crossover_ratio_second_order");
    double ratio = bandwidth_crossover_ratio_second_order(0.5);
    assert(ratio > 0);
    /* For ζ=0.5, ω_B/ω_c ≈ 1.0 */
    assert(ratio > 0.5);
    PASS();
}

/* ===================================================================
 * L3: Transfer Function Tests
 * =================================================================== */

static void test_tf_create_first_order(void) {
    TEST("tf_create_first_order");
    TransferFunction *tf = tf_create_first_order(1.0, 0.1);
    assert(tf != NULL);
    assert(tf->num_poles == 1);
    assert(tf->is_stable == 1);
    assert(tf->is_proper == 1);
    tf_free(tf);
    PASS();
}

static void test_tf_create_second_order(void) {
    TEST("tf_create_second_order");
    TransferFunction *tf = tf_create_second_order(1.0, 10.0, 0.7);
    assert(tf != NULL);
    assert(tf->num_poles == 2);
    tf_free(tf);
    PASS();
}

static void test_tf_create_integrator(void) {
    TEST("tf_create_integrator");
    TransferFunction *tf = tf_create_integrator(5.0);
    assert(tf != NULL);
    assert(tf->num_poles == 1);
    assert(tf->poles[0] == 0.0);
    assert(tf->gain == 5.0);
    tf_free(tf);
    PASS();
}

static void test_tf_create_lead(void) {
    TEST("tf_create_lead");
    TransferFunction *tf = tf_create_lead(1.0, 0.1, 0.1);
    assert(tf != NULL);
    assert(tf->num_zeros == 1);
    assert(tf->num_poles == 1);
    /* Pole must be further left than zero (α<1 → 1/(ατ) > 1/τ → pole more negative) */
    assert(tf->poles[0] < tf->zeros[0]);
    tf_free(tf);
    PASS();
}

static void test_tf_create_lag(void) {
    TEST("tf_create_lag");
    TransferFunction *tf = tf_create_lag(1.0, 0.1, 10.0);
    assert(tf != NULL);
    assert(tf->num_zeros == 1);
    assert(tf->num_poles == 1);
    /* For lag: pole is further left (more negative) than zero since β>1:
     * zero = -1/(βτ), pole = -1/τ, so zero > pole (zero closer to origin) */
    assert(tf->zeros[0] > tf->poles[0]);
    tf_free(tf);
    PASS();
}

static void test_tf_series(void) {
    TEST("tf_series");
    TransferFunction *G1 = tf_create_first_order(2.0, 0.5);
    TransferFunction *G2 = tf_create_first_order(3.0, 0.2);
    TransferFunction *G = tf_series(G1, G2);
    assert(G != NULL);
    assert(G->num_poles == 2); /* 1+1=2 */
    assert(G->num_zeros == 0);
    double expected_gain = (2.0/0.5) * (3.0/0.2); /* 4 * 15 = 60 */
    assert(fabs(G->gain - expected_gain) < 1e-6);
    tf_free(G1);
    tf_free(G2);
    tf_free(G);
    PASS();
}

static void test_tf_evaluate_dc(void) {
    TEST("tf_evaluate at DC");
    TransferFunction *tf = tf_create_first_order(1.0, 0.1);
    double mag = tf_magnitude(tf, 1e-8);
    assert(fabs(mag - 1.0) < 1e-4);
    tf_free(tf);
    PASS();
}

static void test_tf_evaluate_high_freq(void) {
    TEST("tf_evaluate at high frequency");
    TransferFunction *tf = tf_create_first_order(1.0, 0.1);
    double mag = tf_magnitude(tf, 1e6);
    /* |1/(0.1*jω+1)| ≈ 1/(0.1*ω) ≈ 1e-5 */
    assert(mag < 1.0);
    assert(mag > 0.0);
    tf_free(tf);
    PASS();
}

static void test_tf_dc_gain(void) {
    TEST("tf_dc_gain");
    TransferFunction *tf = tf_create_first_order(2.0, 1.0);
    double dc = tf_dc_gain(tf);
    assert(fabs(dc - 2.0) < 1e-4);
    tf_free(tf);
    PASS();
}

static void test_tf_is_stable(void) {
    TEST("tf_is_stable_tf");
    TransferFunction *tf_stable = tf_create_first_order(1.0, 1.0);
    assert(tf_is_stable_tf(tf_stable) == 1);

    double rhp_pole[] = {1.0};
    TransferFunction *tf_unstable = tf_create(NULL, 0, rhp_pole, 1, 1.0);
    assert(tf_is_stable_tf(tf_unstable) == 0);

    tf_free(tf_stable);
    tf_free(tf_unstable);
    PASS();
}

static void test_tf_clone(void) {
    TEST("tf_clone");
    TransferFunction *tf = tf_create_first_order(3.0, 0.5);
    TransferFunction *clone = tf_clone(tf);
    assert(clone != NULL);
    assert(clone->num_poles == tf->num_poles);
    assert(clone->num_zeros == tf->num_zeros);
    assert(fabs(clone->gain - tf->gain) < 1e-10);
    tf_free(tf);
    tf_free(clone);
    PASS();
}

/* ===================================================================
 * L3: Polynomial Tests
 * =================================================================== */

static void test_poly_create_eval(void) {
    TEST("poly_create and poly_evaluate");
    double coeffs[] = {1.0, 2.0, 3.0}; /* 3·s² + 2·s + 1 */
    Polynomial *p = poly_create(coeffs, 2);
    assert(p != NULL);
    assert(p->degree == 2);

    double val = poly_evaluate(p, 2.0);
    /* 3*4 + 2*2 + 1 = 12+4+1 = 17 */
    assert(fabs(val - 17.0) < 1e-10);
    poly_free(p);
    PASS();
}

static void test_poly_multiply(void) {
    TEST("poly_multiply");
    double c1[] = {1.0, 1.0}; /* s + 1 */
    double c2[] = {1.0, 1.0}; /* s + 1 */
    Polynomial *p1 = poly_create(c1, 1);
    Polynomial *p2 = poly_create(c2, 1);
    Polynomial *p3 = poly_multiply(p1, p2);
    assert(p3 != NULL);
    assert(p3->degree == 2);
    /* (s+1)(s+1) = s² + 2s + 1 */
    assert(fabs(p3->coeffs[0] - 1.0) < 1e-10);
    assert(fabs(p3->coeffs[1] - 2.0) < 1e-10);
    assert(fabs(p3->coeffs[2] - 1.0) < 1e-10);
    poly_free(p1); poly_free(p2); poly_free(p3);
    PASS();
}

static void test_poly_add(void) {
    TEST("poly_add");
    double c1[] = {1.0, 2.0, 1.0}; /* s² + 2s + 1 */
    double c2[] = {0.0, 1.0};       /* s */
    Polynomial *p1 = poly_create(c1, 2);
    Polynomial *p2 = poly_create(c2, 1);
    Polynomial *p3 = poly_add(p1, p2);
    assert(p3 != NULL);
    /* s² + 3s + 1 */
    assert(fabs(p3->coeffs[0] - 1.0) < 1e-10);
    assert(fabs(p3->coeffs[1] - 3.0) < 1e-10);
    assert(fabs(p3->coeffs[2] - 1.0) < 1e-10);
    poly_free(p1); poly_free(p2); poly_free(p3);
    PASS();
}

static void test_poly_quadratic_roots(void) {
    TEST("poly_quadratic_roots");
    double r1, r2;
    int n = poly_quadratic_roots(1.0, -3.0, 2.0, &r1, &r2);
    assert(n == 2);
    /* Roots of s² - 3s + 2 = (s-1)(s-2) */
    assert((fabs(r1-1.0) < 1e-10 && fabs(r2-2.0) < 1e-10) ||
           (fabs(r1-2.0) < 1e-10 && fabs(r2-1.0) < 1e-10));

    /* Double root: s² - 2s + 1 = (s-1)² */
    n = poly_quadratic_roots(1.0, -2.0, 1.0, &r1, &r2);
    assert(n == 1);
    assert(fabs(r1 - 1.0) < 1e-10);

    /* No real roots: s² + s + 1 */
    n = poly_quadratic_roots(1.0, 1.0, 1.0, &r1, &r2);
    assert(n == 0);
    PASS();
}

static void test_poly_derivative(void) {
    TEST("poly_derivative");
    double c1[] = {5.0, 3.0, 2.0, 1.0}; /* s³ + 2s² + 3s + 5 */
    Polynomial *p1 = poly_create(c1, 3);
    Polynomial *pd = poly_derivative(p1);
    assert(pd != NULL);
    assert(pd->degree == 2);
    /* d/ds = 3s² + 4s + 3 */
    assert(fabs(pd->coeffs[0] - 3.0) < 1e-10);
    assert(fabs(pd->coeffs[1] - 4.0) < 1e-10);
    assert(fabs(pd->coeffs[2] - 3.0) < 1e-10);
    poly_free(p1); poly_free(pd);
    PASS();
}

/* ===================================================================
 * L4: Bandwidth Limits Tests
 * =================================================================== */

static void test_rhp_zero_limit(void) {
    TEST("rhp_zero_bandwidth_limit");
    double limit = rhp_zero_bandwidth_limit(10.0, 2.0);
    assert(limit > 0);
    /* ω_B_max ≈ z/Ms_max = 10/2 = 5 */
    assert(fabs(limit - 5.0) < 0.5);
    PASS();
}

static void test_rhp_zero_no_limit(void) {
    TEST("rhp_zero_bandwidth_limit (no RHP zero)");
    double limit = rhp_zero_bandwidth_limit(-1.0, 2.0);
    assert(limit > 1e9); /* negative = no RHP zero */
    PASS();
}

static void test_rhp_pole_requirement(void) {
    TEST("rhp_pole_bandwidth_requirement");
    double bw_min = rhp_pole_bandwidth_requirement(5.0);
    assert(bw_min > 0);
    assert(fabs(bw_min - 10.0) < 1e-10);
    PASS();
}

static void test_rhp_pole_zero_conflict(void) {
    TEST("rhp_pole_zero_conflict_index");
    double d1 = rhp_pole_zero_conflict_index(1.0, 10.0);
    assert(d1 < 0.25); /* feasible */
    double d2 = rhp_pole_zero_conflict_index(5.0, 10.0);
    assert(d2 > 0.25 && d2 < 0.75); /* moderate */
    double d3 = rhp_pole_zero_conflict_index(10.0, 5.0);
    assert(d3 > 1.0); /* infeasible */
    PASS();
}

static void test_delay_limit(void) {
    TEST("delay_bandwidth_limit");
    double limit = delay_bandwidth_limit(0.01, M_PI/3.0);
    assert(limit > 0);
    /* ω_B_max = (π - π/3)/0.01 ≈ 209.4 */
    assert(fabs(limit - 2.0*M_PI/(3.0*0.01)) < 1.0);
    PASS();
}

static void test_max_delay_for_bw(void) {
    TEST("max_delay_for_bandwidth");
    double tau_max = max_delay_for_bandwidth(100.0, M_PI/3.0);
    assert(tau_max > 0);
    assert(fabs(tau_max - 2.0*M_PI/(3.0*100.0)) < 1e-4);
    PASS();
}

static void test_waterbed_peak(void) {
    TEST("waterbed_peak_estimate");
    double Ms = waterbed_peak_estimate(10.0, 1.0, 10.0);
    assert(Ms > 1.0);
    /* For delta_S=10dB, ratio=0.1: Ms ≈ 1 + 0.1*(10^0.5 - 1) ≈ 1 + 0.1*2.16 ≈ 1.22 */
    assert(Ms > 1.1);
    PASS();
}

static void test_waterbed_max_reduction(void) {
    TEST("waterbed_max_reduction");
    double max_red = waterbed_max_reduction(2.0, 1.0, 10.0);
    assert(max_red > 0);
    PASS();
}

static void test_bandwidth_limits_compute(void) {
    TEST("bandwidth_limits_compute");
    double poles[] = {-1.0, -10.0};
    TransferFunction *G = tf_create(NULL, 0, poles, 2, 100.0);
    BandwidthSpec spec = bandwidth_spec_default();
    /* Relax noise constraint for feasibility */
    spec.noise_atten_dB = 0.0;
    spec.noise_freq = 1e6;

    BandwidthLimits limits = bandwidth_limits_compute(G, &spec);
    assert(limits.is_feasible == 1);
    assert(limits.omega_B_overall_min > 0);
    assert(limits.omega_B_overall_max > limits.omega_B_overall_min);

    tf_free(G);
    PASS();
}

static void test_bode_sensitivity_integral(void) {
    TEST("bode_sensitivity_integral");
    /* For a stable second-order system, the integral should be near zero */
    TransferFunction *L = tf_create_second_order(1.0, 10.0, 0.7);
    double integral = bode_sensitivity_integral(L, 0.1, 100.0, 500);
    assert(fabs(integral) < 1.0); /* should be small for stable system */

    double theoretical = bode_sensitivity_integral_theoretical(NULL, 0);
    assert(fabs(theoretical) < 1e-10);

    tf_free(L);
    PASS();
}

static void test_bode_phase_from_gain(void) {
    TEST("bode_phase_from_gain");
    #define N_PTS 100
    double omega[N_PTS], mag_dB[N_PTS], phase[N_PTS];
    for (int i = 0; i < N_PTS; i++) {
        omega[i] = 0.1 * pow(100.0, (double)i / (N_PTS-1));
        mag_dB[i] = -20.0 * log10(omega[i]); /* integrator: -20 dB/dec */
    }
    bode_phase_from_gain(omega, mag_dB, N_PTS, phase);
    /* Phase should be near -90° for integrator */
    for (int i = 1; i < N_PTS-1; i++) {
        assert(phase[i] < -80.0);
        assert(phase[i] > -100.0);
    }
    PASS();
}

/* ===================================================================
 * L5: Bandwidth Computation Tests
 * =================================================================== */

static void test_bandwidth_first_order(void) {
    TEST("bandwidth_from_loop_tf (first order)");
    /* L(s) = 10/s → T(s) = 10/(s+10) → ω_B = 10 */
    TransferFunction *L = tf_create_integrator(10.0);
    double wb = bandwidth_from_loop_tf(L, 0.01, 100.0, 1e-3, NULL);
    assert(fabs(wb - 10.0) < 0.5);
    tf_free(L);
    PASS();
}

static void test_bandwidth_second_order(void) {
    TEST("bandwidth_from_loop_tf (second order)");
    /* L(s) = 100/[s(s+10)] → closed-loop natural freq */
    TransferFunction *L = tf_create_second_order(1.0, 10.0, 0.5);
    double wb = bandwidth_from_loop_tf(L, 0.1, 100.0, 1e-3, NULL);
    assert(wb > 5.0);
    assert(wb < 20.0);
    tf_free(L);
    PASS();
}

static void test_crossover_frequency(void) {
    TEST("crossover_frequency_from_loop_tf");
    TransferFunction *L = tf_create_integrator(10.0);
    double wc = crossover_frequency_from_loop_tf(L, 0.1, 100.0, 1e-3);
    assert(fabs(wc - 10.0) < 0.5);
    tf_free(L);
    PASS();
}

static void test_phase_margin(void) {
    TEST("phase_margin_at_crossover");
    TransferFunction *L = tf_create_integrator(10.0);
    double pm = phase_margin_at_crossover(L, 10.0);
    /* Integrator gives -90° → PM = 90° */
    assert(fabs(pm - 90.0) < 1.0);
    tf_free(L);
    PASS();
}

static void test_gain_margin(void) {
    TEST("gain_margin_from_loop_tf");
    double poles[] = {-1.0};
    TransferFunction *L = tf_create(NULL, 0, poles, 1, 10.0);
    /* First-order, gain margin is infinite (no phase crossover) */
    double gm = gain_margin_from_loop_tf(L, 0.01, 100.0, 1e-3);
    assert(gm > 0); /* positive gain margin */
    tf_free(L);
    PASS();
}

static void test_bandwidth_result_compute(void) {
    TEST("bandwidth_result_compute");
    TransferFunction *L = tf_create_integrator(10.0);
    BandwidthResult result;
    int ok = bandwidth_result_compute(L, 0.1, 1000.0, 1e-3, &result);
    assert(ok == 0);
    assert(result.omega_B > 0);
    assert(result.omega_B_Hz > 0);
    assert(result.is_stable == 1);
    assert(result.phase_margin > 0);
    tf_free(L);
    PASS();
}

static void test_compute_Ms_Mt(void) {
    TEST("compute_Ms_max and compute_Mt_max");
    TransferFunction *L = tf_create_integrator(10.0);
    double Ms = compute_Ms_max(L, 0.1, 1000.0, 200);
    double Mt = compute_Mt_max(L, 0.1, 1000.0, 200);
    assert(Ms > 0);
    assert(Mt > 0);
    tf_free(L);
    PASS();
}

static void test_closed_loop_response(void) {
    TEST("closed_loop_response");
    FrequencyResponse L_resp;
    memset(&L_resp, 0, sizeof(L_resp));
    L_resp.omega = 1.0;
    L_resp.real_part = 0.0;
    L_resp.imag_part = -10.0; /* L = -10j at ω=1 */

    FrequencyResponse T = closed_loop_response(&L_resp);
    /* T = -10j / (1 - 10j) = -10j*(1+10j)/(1+100) = (-10j + 100)/101 */
    assert(fabs(T.real_part - 100.0/101.0) < 0.01);
    assert(fabs(T.imag_part + 10.0/101.0) < 0.01);
    PASS();
}

/* ===================================================================
 * L5: Optimization Tests
 * =================================================================== */

static void test_pid_to_tf(void) {
    TEST("pid_to_transfer_function");
    PIDParams pid;
    memset(&pid, 0, sizeof(pid));
    pid.Kp = 1.0;
    pid.Ki = 0.5;
    pid.Kd = 0.0;
    pid.N = 100.0;

    TransferFunction *C = pid_to_transfer_function(&pid);
    assert(C != NULL);
    /* PI controller: C = Kp + Ki/s = (Kp·s + Ki)/s */
    assert(C->num_poles >= 1);
    tf_free(C);
    PASS();
}

static void test_pid_lambda_tune(void) {
    TEST("pid_lambda_tune_fopdt");
    PIDParams pid = pid_lambda_tune_fopdt(1.0, 10.0, 0.5, 5.0);
    assert(pid.Kp > 0);
    assert(pid.Ki > 0);
    /* Kp = τ/(k·(λ+θ)) = 10/(1·(5+0.5)) = 10/5.5 ≈ 1.818 */
    assert(fabs(pid.Kp - 10.0/5.5) < 1e-6);
    PASS();
}

static void test_pid_simc_tune(void) {
    TEST("pid_simc_tune");
    PIDParams pid = pid_simc_tune(1.0, 10.0, 0.5, 1.0);
    assert(pid.Kp > 0);
    assert(pid.Ki > 0);
    /* τ_c = 1/1.0 = 1.0
     * Kp = 10/(1·(1+0.5)) = 10/1.5 ≈ 6.67 */
    assert(fabs(pid.Kp - 10.0/1.5) < 1e-3);
    PASS();
}

static void test_pid_amigo_tune(void) {
    TEST("pid_amigo_tune");
    PIDParams pid = pid_amigo_tune(1.0, 10.0, 1.0);
    assert(pid.Kp > 0);
    assert(pid.Ki > 0);
    PASS();
}

static void test_pid_bandwidth_estimate(void) {
    TEST("pid_bandwidth_estimate");
    TransferFunction *G = tf_create_first_order(1.0, 0.1);
    PIDParams pid = pid_simc_tune(1.0, 0.1, 0.01, 10.0);
    double wb = pid_bandwidth_estimate(&pid, G);
    assert(wb > 0);
    tf_free(G);
    PASS();
}

static void test_bandwidth_optimize_lead(void) {
    TEST("bandwidth_optimize_lead");
    /* Use a type-1 plant: G(s)=10/[s(s+5)] = integrator + pole */
    double poles[] = {0.0, -5.0};
    TransferFunction *G = tf_create(NULL, 0, poles, 2, 10.0);

    BwOptimProblem problem;
    memset(&problem, 0, sizeof(problem));
    problem.G = G;
    problem.spec = bandwidth_spec_default();
    problem.spec.omega_B_target = 10.0;
    problem.spec.phase_margin_min = 45.0;
    problem.omega_B_initial = 10.0;
    problem.tol = 1e-4;
    problem.max_iters = 50;
    problem.constrain_phase_margin = 1;

    BwOptimResult result = bandwidth_optimize_lead(&problem);
    /* Lead compensator should produce a usable result */
    assert(result.C_opt != NULL);
    assert(result.omega_B_opt > 0);

    bw_optim_result_free(&result);
    tf_free(G);
    PASS();
}

static void test_bandwidth_iterative_refine(void) {
    TEST("bandwidth_iterative_refine");
    /* Use a type-1 plant */
    double poles[] = {0.0, -5.0};
    TransferFunction *G = tf_create(NULL, 0, poles, 2, 10.0);

    BwOptimProblem problem;
    memset(&problem, 0, sizeof(problem));
    problem.G = G;
    problem.spec = bandwidth_spec_default();
    problem.spec.omega_B_target = 10.0;
    problem.omega_B_initial = 10.0;
    problem.tol = 1e-3;
    problem.max_iters = 20;
    problem.constrain_phase_margin = 1;
    problem.constrain_Ms = 1;

    BwOptimResult result = bandwidth_iterative_refine(&problem, NULL);
    assert(result.omega_B_opt > 0);

    bw_optim_result_free(&result);
    tf_free(G);
    PASS();
}

/* ===================================================================
 * L6: Canonical System Design Tests
 * =================================================================== */

static void test_bandwidth_design_dc_motor(void) {
    TEST("bandwidth_design_dc_motor");
    TransferFunction *C = NULL;
    BandwidthResult result;
    int ret = bandwidth_design_dc_motor(0.01, 0.1, 10.0, 20.0, 45.0, &C, &result);
    assert(ret == 0);
    assert(C != NULL);
    assert(result.omega_B > 0);
    assert(result.phase_margin > 0);
    tf_free(C);
    PASS();
}

static void test_bandwidth_design_fopdt(void) {
    TEST("bandwidth_design_fopdt");
    TransferFunction *C = NULL;
    BandwidthResult result;
    int ret = bandwidth_design_fopdt(1.0, 10.0, 0.5, 0.2, &C, &result);
    assert(ret == 0);
    assert(C != NULL);
    assert(result.omega_B > 0);
    tf_free(C);
    PASS();
}

/* ===================================================================
 * L5: Allocation Tests
 * =================================================================== */

static void test_rga_2x2(void) {
    TEST("compute_rga (2x2)");
    double G_ss[] = {2.0, 1.5, 1.2, 0.8}; /* 2x2 matrix */
    double rga[4];
    int ret = compute_rga(G_ss, 2, rga);
    assert(ret == 0);
    /* RGA row sums should equal 1 */
    assert(fabs(rga[0] + rga[1] - 1.0) < 1e-6);
    assert(fabs(rga[2] + rga[3] - 1.0) < 1e-6);
    /* Column sums should equal 1 */
    assert(fabs(rga[0] + rga[2] - 1.0) < 1e-6);
    assert(fabs(rga[1] + rga[3] - 1.0) < 1e-6);
    PASS();
}

static void test_rga_pairing(void) {
    TEST("rga_pairing");
    double rga[] = {0.8, 0.2, 0.2, 0.8}; /* 2x2, diagonal preferred */
    int pairing[2];
    rga_pairing(rga, 2, pairing);
    assert(pairing[0] == 0); /* output 0 → input 0 */
    assert(pairing[1] == 1); /* output 1 → input 1 */
    PASS();
}

static void test_cascade_create(void) {
    TEST("cascade_create");
    const TransferFunction *plants[] = {NULL, NULL};
    CascadeConfig *config = cascade_create(2, plants, NULL);
    assert(config != NULL);
    assert(config->num_loops == 2);
    assert(config->loops[0].is_inner_most == 1);
    assert(config->loops[1].is_outer_most == 1);
    cascade_free(config);
    PASS();
}

static void test_cascade_allocate_geometric(void) {
    TEST("cascade_allocate_bandwidth_geometric");
    TransferFunction *G1 = tf_create_first_order(1.0, 0.01);
    TransferFunction *G2 = tf_create_first_order(1.0, 0.1);
    const TransferFunction *plants[] = {G1, G2};
    CascadeConfig *config = cascade_create(2, plants, NULL);

    cascade_allocate_bandwidth_geometric(config, 10.0, 4.0);
    /* Inner (index 0) should be faster: ω_B_0 = 10 * 4^1 = 40 */
    assert(config->loops[0].omega_B_target >= config->loops[1].omega_B_target);

    cascade_free(config);
    tf_free(G1);
    tf_free(G2);
    PASS();
}

static void test_bandwidth_budget(void) {
    TEST("bandwidth_budget_create");
    BandwidthSpec spec = bandwidth_spec_default();
    BandwidthBudget budget = bandwidth_budget_create(&spec);
    assert(budget.total_available_bw > 0);
    assert(budget.tracking_allocation > 0);
    assert(budget.disturbance_allocation > 0);
    assert(budget.over_budget == 0);

    double weights[] = {0.5, 0.3, 0.1, 0.1};
    bandwidth_budget_allocate(&budget, weights);
    assert(budget.tracking_allocation > budget.noise_margin);
    PASS();
}

/* ===================================================================
 * L3: Edge Case Tests
 * =================================================================== */

static void test_null_pointers(void) {
    TEST("null pointer safety");
    assert(tf_create(NULL, 0, NULL, 0, 1.0) != NULL); /* constant gain */
    assert(tf_evaluate(NULL, 1.0).magnitude == 0.0);
    assert(tf_magnitude(NULL, 1.0) == 0.0);
    assert(tf_phase(NULL, 1.0) == 0.0);
    assert(tf_dc_gain(NULL) == 0.0);
    assert(tf_is_proper(NULL) == 0);
    assert(tf_is_stable_tf(NULL) == 0);
    /* cloning NULL should return NULL */
    assert(tf_clone(NULL) == NULL);
    /* free NULL should not crash */
    tf_free(NULL);
    poly_free(NULL);
    PASS();
}

static void test_invalid_params(void) {
    TEST("invalid parameter handling");
    assert(tf_create_first_order(1.0, -0.1) == NULL);
    assert(tf_create_first_order(1.0, 0.0) == NULL);
    assert(tf_create_second_order(1.0, -10.0, 0.7) == NULL);
    assert(tf_create_second_order(1.0, 0.0, 0.7) == NULL);
    assert(tf_create_lead(1.0, 0.1, 1.5) == NULL); /* alpha >= 1 */
    assert(tf_create_lead(1.0, 0.1, 0.0) == NULL); /* alpha <= 0 */
    assert(tf_create_lag(1.0, 0.1, 0.5) == NULL);   /* beta <= 1 */
    assert(rise_time_to_bandwidth(0.0) == -1.0);
    assert(rise_time_to_bandwidth(-1.0) == -1.0);
    assert(settling_time_to_bandwidth(0.0, 0.7) == -1.0);
    PASS();
}

/* ===================================================================
 * Test Runner
 * =================================================================== */

int main(void) {
    printf("╔══════════════════════════════════════════════╗\n");
    printf("║  mini-bandwidth-design — Test Suite          ║\n");
    printf("╚══════════════════════════════════════════════╝\n\n");

    printf("── L1: Specification Tests ──\n");
    test_spec_default();
    test_spec_from_time();
    test_spec_from_freq();
    test_spec_validate();
    test_spec_feasible_interval();
    test_spec_check();
    test_spec_clone_merge();

    printf("\n── L2: Bandwidth-Speed Relationship Tests ──\n");
    test_bandwidth_settling();
    test_bandwidth_rise();
    test_settling_to_bandwidth();
    test_rise_to_bandwidth();
    test_second_order_bandwidth();
    test_crossover_ratio();

    printf("\n── L3: Transfer Function & Polynomial Tests ──\n");
    test_tf_create_first_order();
    test_tf_create_second_order();
    test_tf_create_integrator();
    test_tf_create_lead();
    test_tf_create_lag();
    test_tf_series();
    test_tf_evaluate_dc();
    test_tf_evaluate_high_freq();
    test_tf_dc_gain();
    test_tf_is_stable();
    test_tf_clone();
    test_poly_create_eval();
    test_poly_multiply();
    test_poly_add();
    test_poly_quadratic_roots();
    test_poly_derivative();
    test_null_pointers();
    test_invalid_params();

    printf("\n── L4: Bandwidth Limits Tests ──\n");
    test_rhp_zero_limit();
    test_rhp_zero_no_limit();
    test_rhp_pole_requirement();
    test_rhp_pole_zero_conflict();
    test_delay_limit();
    test_max_delay_for_bw();
    test_waterbed_peak();
    test_waterbed_max_reduction();
    test_bandwidth_limits_compute();
    test_bode_sensitivity_integral();
    test_bode_phase_from_gain();

    printf("\n── L5: Algorithm Tests ──\n");
    test_bandwidth_first_order();
    test_bandwidth_second_order();
    test_crossover_frequency();
    test_phase_margin();
    test_gain_margin();
    test_bandwidth_result_compute();
    test_compute_Ms_Mt();
    test_closed_loop_response();
    test_pid_to_tf();
    test_pid_lambda_tune();
    test_pid_simc_tune();
    test_pid_amigo_tune();
    test_pid_bandwidth_estimate();
    test_bandwidth_optimize_lead();
    test_bandwidth_iterative_refine();
    test_rga_2x2();
    test_rga_pairing();
    test_cascade_create();
    test_cascade_allocate_geometric();
    test_bandwidth_budget();

    printf("\n── L6: Canonical System Tests ──\n");
    test_bandwidth_design_dc_motor();
    test_bandwidth_design_fopdt();

    printf("\n═══════════════════════════════════════════\n");
    printf("  Results: %d / %d tests passed\n", tests_passed, tests_total);
    printf("═══════════════════════════════════════════\n");

    return (tests_passed == tests_total) ? 0 : 1;
}