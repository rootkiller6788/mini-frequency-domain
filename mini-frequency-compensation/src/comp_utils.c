/**
 * comp_utils.c - Polynomial, Frequency Response, and Utility Functions
 *
 * Implements polynomial algebra, frequency response data structures,
 * Bode data computation, compensator specification/result management,
 * and common utility functions used across the compensator module.
 *
 * Polynomial operations support transfer function algebra:
 *   - Creation, scaling, multiplication, addition
 *   - Evaluation at complex frequencies
 *
 * Frequency response data structures manage the storage and computation
 * of Bode plot data, margins, and related metrics.
 *
 * Reference:
 *   - Ogata (2010), Ch.3-5
 *   - Press et al. (2007), Numerical Recipes, Ch.5 (polynomial operations)
 *   - Astrom & Murray (2008), Ch.8-9
 */
#include "freq_compensator.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─── Polynomial Operations ───────────────────────────────── */

Polynomial *poly_create(int degree) {
    if (degree < 0) return NULL;
    Polynomial *p = (Polynomial *)malloc(sizeof(Polynomial));
    if (!p) return NULL;
    p->degree = degree;
    p->capacity = degree + 1;
    p->coeffs = (double *)calloc((size_t)(degree + 1), sizeof(double));
    if (!p->coeffs) { free(p); return NULL; }
    return p;
}

Polynomial *poly_create_from_array(const double *coeffs, int degree) {
    if (degree < 0 || coeffs == NULL) return NULL;
    Polynomial *p = poly_create(degree);
    if (!p) return NULL;
    memcpy(p->coeffs, coeffs, (size_t)(degree + 1) * sizeof(double));
    return p;
}

void poly_free(Polynomial *p) {
    if (p == NULL) return;
    free(p->coeffs);
    free(p);
}

Polynomial *poly_scale(const Polynomial *p, double factor) {
    if (p == NULL) return NULL;
    Polynomial *r = poly_create(p->degree);
    if (!r) return NULL;
    for (int i = 0; i <= p->degree; i++)
        r->coeffs[i] = p->coeffs[i] * factor;
    return r;
}

Polynomial *poly_add(const Polynomial *a, const Polynomial *b) {
    if (a == NULL || b == NULL) return NULL;
    int max_deg = (a->degree > b->degree) ? a->degree : b->degree;
    Polynomial *r = poly_create(max_deg);
    if (!r) return NULL;
    for (int i = 0; i <= max_deg; i++) {
        double va = (i <= a->degree) ? a->coeffs[i] : 0.0;
        double vb = (i <= b->degree) ? b->coeffs[i] : 0.0;
        r->coeffs[i] = va + vb;
    }
    /* Trim leading zeros */
    while (r->degree > 0 && fabs(r->coeffs[r->degree]) < 1e-15)
        r->degree--;
    return r;
}

Polynomial *poly_multiply(const Polynomial *a, const Polynomial *b) {
    if (a == NULL || b == NULL) return NULL;
    int deg = a->degree + b->degree;
    Polynomial *r = poly_create(deg);
    if (!r) return NULL;
    for (int i = 0; i <= a->degree; i++) {
        for (int j = 0; j <= b->degree; j++) {
            r->coeffs[i + j] += a->coeffs[i] * b->coeffs[j];
        }
    }
    return r;
}

double poly_eval(const Polynomial *p, double x) {
    if (p == NULL) return 0.0;
    /* Horner's method for numerical stability */
    double result = 0.0;
    for (int i = p->degree; i >= 0; i--)
        result = result * x + p->coeffs[i];
    return result;
}

void poly_print(const Polynomial *p, const char *var) {
    if (p == NULL) { printf("0\n"); return; }
    int first = 1;
    for (int i = p->degree; i >= 0; i--) {
        double c = p->coeffs[i];
        if (fabs(c) < 1e-15 && p->degree > 0) continue;
        if (!first) {
            printf(c >= 0 ? " + " : " - ");
        } else if (c < 0) {
            printf("-");
        }
        double ac = fabs(c);
        if (i == 0 || fabs(ac - 1.0) > 1e-12) {
            printf("%.4g", ac);
        }
        if (i > 0) {
            printf("%s", var);
            if (i > 1) printf("^%d", i);
        }
        first = 0;
    }
    if (first) printf("0");
    printf("\n");
}

/* ─── Frequency Response Utilities ────────────────────────── */

FrequencyResponse *freqresp_alloc(size_t n) {
    if (n == 0) return NULL;
    FrequencyResponse *fr = (FrequencyResponse *)malloc(sizeof(FrequencyResponse));
    if (!fr) return NULL;
    fr->n = n;
    fr->omega = (double *)calloc(n, sizeof(double));
    fr->magnitude = (double *)calloc(n, sizeof(double));
    fr->phase = (double *)calloc(n, sizeof(double));
    fr->real_part = (double *)calloc(n, sizeof(double));
    fr->imag_part = (double *)calloc(n, sizeof(double));
    if (!fr->omega || !fr->magnitude || !fr->phase ||
        !fr->real_part || !fr->imag_part) {
        freqresp_free(fr);
        return NULL;
    }
    return fr;
}

void freqresp_free(FrequencyResponse *fr) {
    if (fr == NULL) return;
    free(fr->omega);
    free(fr->magnitude);
    free(fr->phase);
    free(fr->real_part);
    free(fr->imag_part);
    free(fr);
}

int freqresp_compute_loop(const TransferFunction *plant,
                           const TransferFunction *controller,
                           const double *omegas, size_t n,
                           FrequencyResponse *L_fresp) {
    if (!plant || !controller || !omegas || !L_fresp || n == 0) return -1;
    TransferFunction *L = tf_series(plant, controller);
    if (!L) return -1;
    int ret = tf_frequency_response(L, omegas, n, L_fresp);
    tf_free(L);
    return ret;
}

void freqresp_to_mag_phase_arrays(const FrequencyResponse *fr,
                                   double *mag, double *phase) {
    if (!fr || !mag || !phase) return;
    for (size_t i = 0; i < fr->n; i++) {
        mag[i] = fr->magnitude[i];
        phase[i] = fr->phase[i];
    }
}

/* ─── Bode Data Management ────────────────────────────────── */

BodeData *bode_data_create(size_t n_freqs) {
    if (n_freqs == 0) return NULL;
    BodeData *bd = (BodeData *)malloc(sizeof(BodeData));
    if (!bd) return NULL;
    bd->n_freqs = n_freqs;
    bd->omega = (double *)malloc(n_freqs * sizeof(double));
    bd->mag_db = (double *)malloc(n_freqs * sizeof(double));
    bd->phase_deg = (double *)malloc(n_freqs * sizeof(double));
    bd->crossover_freq = -1.0;
    bd->phase_margin = 0.0;
    bd->gain_margin = 0.0;
    bd->gm_freq = -1.0;
    if (!bd->omega || !bd->mag_db || !bd->phase_deg) {
        bode_data_free(bd); return NULL;
    }
    return bd;
}

void bode_data_free(BodeData *bd) {
    if (bd == NULL) return;
    free(bd->omega);
    free(bd->mag_db);
    free(bd->phase_deg);
    free(bd);
}

int bode_data_compute(BodeData *bd, const FrequencyResponse *fr) {
    if (!bd || !fr || fr->n == 0) return -1;
    if (fr->n > bd->n_freqs) return -1;
    for (size_t i = 0; i < fr->n; i++) {
        bd->omega[i] = fr->omega[i];
        double mag = fr->magnitude[i];
        bd->mag_db[i] = (mag > 1e-15) ? 20.0 * log10(mag) : -300.0;
        bd->phase_deg[i] = fr->phase[i] * 180.0 / M_PI;
    }
    bode_data_find_margins(bd);
    return 0;
}

int bode_data_find_margins(BodeData *bd) {
    if (!bd || bd->n_freqs < 2) return -1;
    /* Find gain crossover: |L| = 1 (0 dB) */
    bd->crossover_freq = -1.0;
    for (size_t i = 1; i < bd->n_freqs; i++) {
        if (bd->mag_db[i - 1] * bd->mag_db[i] <= 0.0) {
            /* Interpolate */
            double m0 = bd->mag_db[i - 1], m1 = bd->mag_db[i];
            double w0 = bd->omega[i - 1], w1 = bd->omega[i];
            double frac = fabs(m0) / (fabs(m0) + fabs(m1) + 1e-15);
            bd->crossover_freq = w0 + frac * (w1 - w0);
            /* Linear interpolation of phase at crossover */
            double p0 = bd->phase_deg[i - 1], p1 = bd->phase_deg[i];
            double phase_at_wc = p0 + frac * (p1 - p0);
            bd->phase_margin = 180.0 + phase_at_wc;
            break;
        }
    }
    /* Find phase crossover: arg(L) = -180 deg */
    bd->gm_freq = -1.0;
    for (size_t i = 1; i < bd->n_freqs; i++) {
        double p0 = bd->phase_deg[i - 1], p1 = bd->phase_deg[i];
        if ((p0 + 180.0) * (p1 + 180.0) <= 0.0) {
            double w0 = bd->omega[i - 1], w1 = bd->omega[i];
            double frac = fabs(p0 + 180.0) / (fabs(p0 + 180.0) + fabs(p1 + 180.0) + 1e-15);
            bd->gm_freq = w0 + frac * (w1 - w0);
            double m0 = bd->mag_db[i - 1], m1 = bd->mag_db[i];
            double mag_at_w180 = m0 + frac * (m1 - m0);
            bd->gain_margin = -mag_at_w180;
            break;
        }
    }
    return 0;
}

void bode_data_print(const BodeData *bd) {
    if (!bd) { printf("BodeData: NULL\n"); return; }
    printf("==== BODE DATA ====\n");
    printf("  Points: %zu\n", bd->n_freqs);
    printf("  Crossover: %.4f rad/s (%.4f Hz)\n",
           bd->crossover_freq, bd->crossover_freq / (2.0 * M_PI));
    printf("  Phase Margin: %.2f deg\n", bd->phase_margin);
    printf("  Gain Margin: %.2f dB at %.4f rad/s\n",
           bd->gain_margin, bd->gm_freq);
    printf("===================\n");
}

/* ─── Compensator Specification ───────────────────────────── */

CompensatorSpec compensator_spec_lead(double alpha, double T, double K) {
    CompensatorSpec s;
    memset(&s, 0, sizeof(s));
    s.type = COMPENSATOR_LEAD;
    s.alpha = alpha;
    s.T_lead = T;
    s.K = K;
    s.phi_max = (alpha > 0 && alpha < 1) ?
                 asin((1.0 - alpha) / (1.0 + alpha)) : 0.0;
    return s;
}

CompensatorSpec compensator_spec_lag(double beta, double T, double K) {
    CompensatorSpec s;
    memset(&s, 0, sizeof(s));
    s.type = COMPENSATOR_LAG;
    s.beta = beta;
    s.T_lag = T;
    s.K = K;
    return s;
}

CompensatorSpec compensator_spec_lead_lag(double alpha, double T1,
                                           double beta, double T2, double K) {
    CompensatorSpec s;
    memset(&s, 0, sizeof(s));
    s.type = COMPENSATOR_LEAD_LAG;
    s.alpha = alpha;
    s.T1 = T1;
    s.beta = beta;
    s.T2 = T2;
    s.K = K;
    return s;
}

CompensatorSpec compensator_spec_pid(double Kp, double Ki, double Kd) {
    CompensatorSpec s;
    memset(&s, 0, sizeof(s));
    s.type = COMPENSATOR_PID_FREQ;
    s.Kp = Kp;
    s.Ki = Ki;
    s.Kd = Kd;
    return s;
}

CompensatorSpec compensator_spec_notch(double wn, double zeta_num,
                                        double zeta_den, double K) {
    CompensatorSpec s;
    memset(&s, 0, sizeof(s));
    s.type = COMPENSATOR_NOTCH;
    s.wn_notch = wn;
    s.zeta_num = zeta_num;
    s.zeta_den = zeta_den;
    s.K = K;
    return s;
}

/* ─── Compensator Result Management ───────────────────────── */

CompensatorResult *compensator_result_create(void) {
    CompensatorResult *r = (CompensatorResult *)malloc(sizeof(CompensatorResult));
    if (!r) return NULL;
    memset(r, 0, sizeof(CompensatorResult));
    r->type = COMPENSATOR_NONE;
    r->converged = 0;
    r->iterations = 0;
    r->design_score = 0.0;
    return r;
}

void compensator_result_free(CompensatorResult *r) {
    if (r == NULL) return;
    tf_free(r->tf);
    tf_free(r->plant);
    tf_free(r->loop);
    freqresp_free(r->L_fresp);
    freqresp_free(r->C_fresp);
    free(r);
}

void compensator_result_print(const CompensatorResult *r) {
    if (!r) { printf("CompensatorResult: NULL\n"); return; }
    const char *type_names[] = {"NONE","LEAD","LAG","LEAD-LAG","PID","NOTCH","GENERIC"};
    printf("==== COMPENSATOR RESULT ====\n");
    printf("  Type: %s\n", type_names[r->type]);
    printf("  Converged: %s  Iterations: %d\n",
           r->converged ? "YES" : "NO", r->iterations);
    printf("  Achieved PM: %.2f deg  GM: %.2f dB\n",
           r->achieved_pm * 180.0 / M_PI, r->achieved_gm);
    printf("  Crossover: %.4f rad/s  Bandwidth: %.4f rad/s\n",
           r->achieved_crossover, r->achieved_bandwidth);
    printf("  DC Gain: %.4f  Design Score: %.3f\n",
           r->achieved_dc_gain, r->design_score);
    if (r->tf) {
        printf("  Compensator TF: ");
        tf_print(r->tf);
    }
    printf("============================\n");
}

/* ─── Requirements Management ─────────────────────────────── */

CompensatorRequirements *compensator_requirements_create(void) {
    CompensatorRequirements *req = (CompensatorRequirements *)
                                    malloc(sizeof(CompensatorRequirements));
    if (!req) return NULL;
    memset(req, 0, sizeof(CompensatorRequirements));
    compensator_requirements_set_defaults(req);
    return req;
}

void compensator_requirements_free(CompensatorRequirements *req) {
    free(req);
}

void compensator_requirements_set_defaults(CompensatorRequirements *req) {
    if (!req) return;
    req->phase_margin_target = 45.0 * M_PI / 180.0;
    req->gain_margin_target = 6.0;
    req->crossover_target = 10.0;
    req->bandwidth_target = 15.0;
    req->dc_gain_min = 100.0;
    req->ess_max = 0.01;
    req->lf_gain_min = 40.0;
    req->hf_rolloff_min = -40.0;
    req->hf_gain_max = 0.0;
    req->alpha_min = 0.05;
    req->beta_max = 20.0;
    req->require_integrator = 1;
    req->max_controller_gain = 1000.0;
}

/* ─── Utility Functions ───────────────────────────────────── */

double rad2deg(double rad) { return rad * 180.0 / M_PI; }
double deg2rad(double deg) { return deg * M_PI / 180.0; }
double db2lin(double db)  { return pow(10.0, db / 20.0); }
double lin2db(double lin) { return 20.0 * log10(lin > 1e-15 ? lin : 1e-15); }

void generate_log_space(double *omegas, size_t n, double w_min, double w_max) {
    if (!omegas || n < 2 || w_min <= 0 || w_max <= w_min) return;
    double log_min = log10(w_min);
    double log_max = log10(w_max);
    double step = (log_max - log_min) / (double)(n - 1);
    for (size_t i = 0; i < n; i++)
        omegas[i] = pow(10.0, log_min + step * (double)i);
}
