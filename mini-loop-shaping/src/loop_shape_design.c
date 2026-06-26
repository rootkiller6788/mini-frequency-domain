/**
 * loop_shape_design.c - Loop Shape Design Procedure
 *
 * Implements step-by-step loop shaping: specify requirements, start
 * with gain for crossover, add lead for phase margin, add lag for
 * low-frequency gain, add roll-off poles, validate and iterate.
 *
 * Reference: Bode(1945)Ch.18; Astrom&Murray(2008)Ch.11;
 *   Skogestad&Postlethwaite(2005)Ch.2.
 */
#include "loop_shape_design.h"
#include "loop_transfer.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

LoopShapeDesign *loop_shape_design_create(const LoopShapeSpec *spec,
                                           const TransferFunction *plant) {
    if (spec == NULL || plant == NULL) return NULL;
    LoopShapeDesign *d = (LoopShapeDesign *)malloc(sizeof(LoopShapeDesign));
    if (d == NULL) return NULL;
    memset(d, 0, sizeof(LoopShapeDesign));
    d->spec = loop_shape_spec_copy(spec);
    d->plant = tf_copy(plant);
    d->controller = tf_create_from_pz(NULL, NULL, 0, NULL, NULL, 0, 1.0);
    d->current_step = DS_STEP_SPECIFY;
    d->max_iterations = 20;
    d->best_score = 0.0;
    return d;
}

void loop_shape_design_free(LoopShapeDesign *d) {
    if (d == NULL) return;
    loop_shape_spec_free(d->spec); tf_free(d->plant);
    tf_free(d->controller); tf_free(d->loop);
    freqresp_free(d->L_fresp); freqresp_free(d->S_fresp);
    freqresp_free(d->T_fresp); free(d);
}

int loop_shape_design_adjust_gain(LoopShapeDesign *d, double factor) {
    if (d == NULL || d->controller == NULL) return -1;
    d->controller->gain *= factor; return 0;
}

int loop_shape_design_add_integrator(LoopShapeDesign *d) {
    if (d == NULL) return -1;
    TransferFunction *integ = tf_create_integrator(1.0);
    if (integ == NULL) return -1;
    TransferFunction *newC = tf_series(d->controller, integ);
    tf_free(integ);
    if (newC == NULL) return -1;
    tf_free(d->controller); d->controller = newC;
    return 0;
}

int loop_shape_design_add_lead(LoopShapeDesign *d,
                                double phi_deg, double omega_target) {
    if (d == NULL) return -1;
    LeadCompensator lead = lead_design(phi_deg, omega_target);
    if (lead.T <= 0.0) return -1;
    TransferFunction *ltf = lead_to_tf(&lead);
    if (ltf == NULL) return -1;
    TransferFunction *newC = tf_series(d->controller, ltf);
    tf_free(ltf);
    if (newC == NULL) return -1;
    tf_free(d->controller); d->controller = newC;
    return 0;
}

int loop_shape_design_add_lag(LoopShapeDesign *d,
                               double boost, double omega_corner) {
    if (d == NULL) return -1;
    LagCompensator lag = lag_design(boost, omega_corner);
    if (lag.T <= 0.0) return -1;
    TransferFunction *gtf = lag_to_tf(&lag);
    if (gtf == NULL) return -1;
    TransferFunction *newC = tf_series(d->controller, gtf);
    tf_free(gtf);
    if (newC == NULL) return -1;
    tf_free(d->controller); d->controller = newC;
    return 0;
}

int loop_shape_design_add_rolloff_pole(LoopShapeDesign *d, double omega_p) {
    if (d == NULL || omega_p <= 0.0) return -1;
    double pr[] = {-omega_p}, pi[] = {0.0};
    TransferFunction *pf = tf_create_from_pz(pr, pi, 1, NULL, NULL, 0, omega_p);
    if (pf == NULL) return -1;
    TransferFunction *newC = tf_series(d->controller, pf);
    tf_free(pf);
    if (newC == NULL) return -1;
    tf_free(d->controller); d->controller = newC;
    return 0;
}

int loop_shape_design_initial_controller(LoopShapeDesign *d) {
    if (d == NULL || d->spec == NULL) return -1;
    double wc = d->spec->omega_c;
    double pmag = tf_eval_magnitude(d->plant, wc);
    if (pmag < 1e-15) return -1;
    double K = 1.0 / pmag;
    tf_free(d->controller);
    d->controller = tf_create_from_pz(NULL, NULL, 0, NULL, NULL, 0, K);
    if (d->spec->require_integral) loop_shape_design_add_integrator(d);
    return 0;
}

int loop_shape_design_execute_step(LoopShapeDesign *d) {
    if (d == NULL) return -1;
    d->current_step = (DesignStep)((int)d->current_step + 1);
    if (d->current_step > DS_STEP_COMPLETE) d->current_step = DS_STEP_COMPLETE;
    return 0;
}

void loop_shape_design_print(const LoopShapeDesign *d) {
    if (d == NULL) { printf("Design: NULL\n"); return; }
    printf("==== LOOP SHAPE DESIGN ====\n");
    printf("  Step: %d  Iter: %d/%d  Converged: %s  Best: %.3f\n",
           d->current_step, d->iteration, d->max_iterations,
           d->converged?"YES":"NO", d->best_score);
    loop_shape_quality_print(&d->quality);
    printf("  Plant: "); tf_print(d->plant);
    printf("  Controller: "); tf_print(d->controller);
    printf("===========================\n");
}

LoopShapeDesign *loop_shape_design_for_dc_motor(double K, double tau,
                                                  double target_bw,
                                                  double target_pm) {
    double pr[] = {0.0, -1.0/tau}, pi[] = {0.0, 0.0};
    TransferFunction *plant = tf_create_from_pz(pr, pi, 2, NULL, NULL, 0, K/tau);
    if (!plant) return NULL;
    LoopShapeSpec *spec = loop_shape_spec_create();
    spec->omega_c = target_bw; spec->phase_margin_min = target_pm;
    spec->omega_max = target_bw*100; spec->omega_min = target_bw/100;
    spec->dc_gain_min = 1000; spec->rolloff_order = 1;
    LoopShapeDesign *d = loop_shape_design_create(spec, plant);
    loop_shape_spec_free(spec); tf_free(plant);
    return d;
}

int loop_shape_design_run(LoopShapeDesign *d,
                           const double *omegas, size_t n_freqs) {
    if (d == NULL || omegas == NULL || n_freqs < 3) return -1;
    d->L_fresp = freqresp_alloc(n_freqs);
    d->S_fresp = freqresp_alloc(n_freqs);
    d->T_fresp = freqresp_alloc(n_freqs);
    if (!d->L_fresp||!d->S_fresp||!d->T_fresp) return -1;
    for (size_t i = 0; i < n_freqs; i++) d->L_fresp->omega[i]=omegas[i];
    loop_shape_design_initial_controller(d);
    while (d->iteration < d->max_iterations && !d->converged) {
        tf_free(d->loop);
        d->loop = tf_series(d->plant, d->controller);
        tf_frequency_response(d->loop, omegas, n_freqs, d->L_fresp);
        double mag[n_freqs], phase[n_freqs];
        freqresp_to_mag_phase_arrays(d->L_fresp, mag, phase);
        loop_shape_quality_compute(mag, phase, omegas, n_freqs,
                                    d->spec, &d->quality);
        if (d->quality.overall_score > d->best_score)
            d->best_score = d->quality.overall_score;
        if (d->quality.all_satisfied) { d->converged=1; break; }
        if (d->quality.overall_score > 0.95) { d->converged=1; break; }
        if (d->quality.phase_margin_score < 0.8 &&
            d->quality.omega_c_actual > 0) {
            double pm_need = d->spec->phase_margin_min
                           - d->quality.phase_margin_actual;
            if (pm_need > 5.0)
                loop_shape_design_add_lead(d, fmin(pm_need+5.0, 60.0),
                                            d->quality.omega_c_actual);
        }
        if (d->quality.dc_gain_score < 0.8) {
            double boost_need = d->spec->dc_gain_min
                              / fmax(d->quality.dc_gain_actual, 1.0);
            if (boost_need > 2.0)
                loop_shape_design_add_lag(d, boost_need,
                                           d->quality.omega_c_actual*0.1);
        }
        d->iteration++;
    }
    if (d->loop) {
        sensitivity_compute_S(d->L_fresp, d->S_fresp);
        sensitivity_compute_T(d->L_fresp, d->T_fresp);
    }
    return d->converged ? 0 : 1;
}

LoopShapeDesign *loop_shape_design_for_flexible(double K,
                                                  double w1, double z1,
                                                  double w2, double z2,
                                                  double target_bw) {
    double im1 = (z1<1.0) ? w1*sqrt(1.0-z1*z1) : 0.0;
    double im2 = (z2<1.0) ? w2*sqrt(1.0-z2*z2) : 0.0;
    double zr[] = {-z1*w1, -z1*w1};
    double zi[] = {im1, -im1};
    double pr[] = {0.0, 0.0, -z2*w2, -z2*w2};
    double pi[] = {0.0, 0.0, im2, -im2};
    TransferFunction *plant = tf_create_from_pz(pr, pi, 4, zr, zi, 2, K);
    if (!plant) return NULL;
    LoopShapeSpec *spec = loop_shape_spec_create();
    spec->omega_c = target_bw; spec->phase_margin_min = 45.0;
    spec->omega_max = target_bw*100; spec->omega_min = target_bw/100;
    spec->rolloff_order = 2; spec->dc_gain_min = 1000;
    LoopShapeDesign *d = loop_shape_design_create(spec, plant);
    loop_shape_spec_free(spec); tf_free(plant);
    return d;
}
