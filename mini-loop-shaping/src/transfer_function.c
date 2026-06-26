/**
 * transfer_function.c - Transfer Function Construction and Algebra
 *
 * Implements rational TF creation, analysis, series/parallel/feedback
 * connections, and frequency response for loop shaping design.
 *
 * Reference: Ogata(2010)Ch.5-6; Franklin,Powell,Emami-Naeini(2019)Ch.3-5;
 *   Astrom & Murray(2008)Ch.8-9.
 */
#include "loop_transfer.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <complex.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

TransferFunction *tf_create_empty(void) {
    TransferFunction *tf = (TransferFunction *)malloc(sizeof(TransferFunction));
    if (tf == NULL) return NULL;
    memset(tf, 0, sizeof(TransferFunction));
    return tf;
}

TransferFunction *tf_create_from_pz(double *poles_real, double *poles_imag,
                                     int n_poles, double *zeros_real,
                                     double *zeros_imag, int n_zeros, double gain) {
    if (n_poles < 0 || n_zeros < 0) return NULL;
    TransferFunction *tf = tf_create_empty();
    if (tf == NULL) return NULL;
    tf->n_poles = n_poles; tf->n_zeros = n_zeros; tf->gain = gain;
    if (n_poles > 0) {
        tf->poles_real = (double *)malloc((size_t)n_poles * sizeof(double));
        tf->poles_imag = (double *)malloc((size_t)n_poles * sizeof(double));
        if (tf->poles_real == NULL || tf->poles_imag == NULL) { tf_free(tf); return NULL; }
        if (poles_real) memcpy(tf->poles_real, poles_real, (size_t)n_poles*sizeof(double));
        else memset(tf->poles_real, 0, (size_t)n_poles*sizeof(double));
        if (poles_imag) memcpy(tf->poles_imag, poles_imag, (size_t)n_poles*sizeof(double));
        else memset(tf->poles_imag, 0, (size_t)n_poles*sizeof(double));
    }
    if (n_zeros > 0) {
        tf->zeros_real = (double *)malloc((size_t)n_zeros * sizeof(double));
        tf->zeros_imag = (double *)malloc((size_t)n_zeros * sizeof(double));
        if (tf->zeros_real == NULL || tf->zeros_imag == NULL) { tf_free(tf); return NULL; }
        if (zeros_real) memcpy(tf->zeros_real, zeros_real, (size_t)n_zeros*sizeof(double));
        else memset(tf->zeros_real, 0, (size_t)n_zeros*sizeof(double));
        if (zeros_imag) memcpy(tf->zeros_imag, zeros_imag, (size_t)n_zeros*sizeof(double));
        else memset(tf->zeros_imag, 0, (size_t)n_zeros*sizeof(double));
    }
    tf_analyze_properties(tf);
    return tf;
}

TransferFunction *tf_create_integrator(double gain) {
    double pr[] = {0.0}, pi[] = {0.0};
    return tf_create_from_pz(pr, pi, 1, NULL, NULL, 0, gain);
}

TransferFunction *tf_create_first_order(double gain, double time_const) {
    if (time_const <= 0.0) return NULL;
    double pr[] = {-1.0 / time_const}, pi[] = {0.0};
    return tf_create_from_pz(pr, pi, 1, NULL, NULL, 0, gain / time_const);
}


TransferFunction *tf_create_second_order(double gain, double omega_n, double zeta) {
    if (omega_n <= 0.0) return NULL;
    double om2 = gain * omega_n * omega_n;
    if (zeta >= 1.0) {
        double s = zeta * omega_n, wd = omega_n * sqrt(zeta*zeta - 1.0);
        double pr[] = {-s + wd, -s - wd}, pi[] = {0.0, 0.0};
        return tf_create_from_pz(pr, pi, 2, NULL, NULL, 0, om2);
    } else {
        double s = zeta * omega_n, wd = omega_n * sqrt(1.0 - zeta*zeta);
        double pr[] = {-s, -s}, pi[] = {wd, -wd};
        return tf_create_from_pz(pr, pi, 2, NULL, NULL, 0, om2);
    }
}

TransferFunction *tf_create_pid(double Kp, double Ki, double Kd) {
    if (Kd != 0.0) {
        double disc = Kp*Kp - 4.0*Kd*Ki;
        double pr[] = {0.0}, pi[] = {0.0};
        if (disc >= 0.0) {
            double sq = sqrt(disc);
            double zr[] = {(-Kp+sq)/(2.0*Kd), (-Kp-sq)/(2.0*Kd)};
            double zi[] = {0.0, 0.0};
            return tf_create_from_pz(pr, pi, 1, zr, zi, 2, Kd);
        } else {
            double re = -Kp/(2.0*Kd), im = sqrt(-disc)/(2.0*Kd);
            double zr[] = {re, re}, zi[] = {im, -im};
            return tf_create_from_pz(pr, pi, 1, zr, zi, 2, Kd);
        }
    } else if (Ki != 0.0) {
        double zr[] = {-Ki/Kp}, zi[] = {0.0};
        double pr[] = {0.0}, pi[] = {0.0};
        return tf_create_from_pz(pr, pi, 1, zr, zi, 1, Kp);
    } else {
        return tf_create_from_pz(NULL, NULL, 0, NULL, NULL, 0, Kp);
    }
}

void tf_free(TransferFunction *tf) {
    if (tf == NULL) return;
    free(tf->poles_real); free(tf->poles_imag);
    free(tf->zeros_real); free(tf->zeros_imag);
    if (tf->num) poly_free(tf->num);
    if (tf->den) poly_free(tf->den);
    free(tf);
}

int tf_analyze_properties(TransferFunction *tf) {
    if (tf == NULL) return -1;
    tf->is_strictly_proper = (tf->n_poles > tf->n_zeros) ? 1 : 0;
    tf->is_stable = 1;
    for (int i = 0; i < tf->n_poles; i++)
        if (tf->poles_real[i] > 1e-12) { tf->is_stable = 0; break; }
    tf->is_minimum_phase = 1;
    for (int i = 0; i < tf->n_zeros; i++)
        if (tf->zeros_real[i] > 1e-12) { tf->is_minimum_phase = 0; break; }
    return 0;
}

double tf_eval_magnitude(const TransferFunction *tf, double omega) {
    if (tf == NULL) return 0.0;
    double complex val = tf->gain;
    for (int i = 0; i < tf->n_zeros; i++)
        val *= (I*omega - (tf->zeros_real[i] + I*tf->zeros_imag[i]));
    for (int i = 0; i < tf->n_poles; i++) {
        double complex d = I*omega - (tf->poles_real[i] + I*tf->poles_imag[i]);
        if (cabs(d) < 1e-15) return INFINITY;
        val /= d;
    }
    return cabs(val);
}

double tf_eval_phase(const TransferFunction *tf, double omega) {
    if (tf == NULL) return 0.0;
    double complex val = tf->gain;
    for (int i = 0; i < tf->n_zeros; i++)
        val *= (I*omega - (tf->zeros_real[i] + I*tf->zeros_imag[i]));
    for (int i = 0; i < tf->n_poles; i++)
        val /= (I*omega - (tf->poles_real[i] + I*tf->poles_imag[i]));
    return carg(val);
}

int tf_compute_poly_form(TransferFunction *tf) {
    if (tf == NULL) return -1;
    if (tf->poly_form_valid) return 0;
    if (tf->num) { poly_free(tf->num); tf->num = NULL; }
    if (tf->den) { poly_free(tf->den); tf->den = NULL; }
    if (tf->n_zeros == 0) {
        tf->num = poly_create(0);
        tf->num->coeffs[0] = tf->gain;
    } else {
        double c0[] = {-tf->zeros_real[0], 1.0};
        tf->num = poly_create_from_array(c0, 1);
        for (int i = 1; i < tf->n_zeros; i++) {
            double ci[] = {-tf->zeros_real[i], 1.0};
            Polynomial *f = poly_create_from_array(ci, 1);
            Polynomial *tmp = poly_multiply(tf->num, f);
            poly_free(f); poly_free(tf->num);
            tf->num = tmp;
        }
        Polynomial *sc = poly_scale(tf->num, tf->gain);
        poly_free(tf->num);
        tf->num = sc;
    }
    if (tf->n_poles == 0) {
        tf->den = poly_create(0);
        tf->den->coeffs[0] = 1.0;
    } else {
        double c0[] = {-tf->poles_real[0], 1.0};
        tf->den = poly_create_from_array(c0, 1);
        for (int i = 1; i < tf->n_poles; i++) {
            double ci[] = {-tf->poles_real[i], 1.0};
            Polynomial *f = poly_create_from_array(ci, 1);
            Polynomial *tmp = poly_multiply(tf->den, f);
            poly_free(f); poly_free(tf->den);
            tf->den = tmp;
        }
    }
    tf->poly_form_valid = 1;
    return 0;
}

int tf_frequency_response(const TransferFunction *tf, const double *omegas,
                           size_t n, FrequencyResponse *fresp) {
    if (tf == NULL || omegas == NULL || fresp == NULL || n == 0) return -1;
    if (fresp->n < n) return -1;
    for (size_t i = 0; i < n; i++) {
        double w = omegas[i];
        double complex val = tf->gain;
        for (int j = 0; j < tf->n_zeros; j++)
            val *= (I*w - (tf->zeros_real[j] + I*tf->zeros_imag[j]));
        for (int j = 0; j < tf->n_poles; j++)
            val /= (I*w - (tf->poles_real[j] + I*tf->poles_imag[j]));
        fresp->omega[i] = w;
        fresp->real_part[i] = creal(val);
        fresp->imag_part[i] = cimag(val);
        fresp->magnitude[i] = cabs(val);
        fresp->phase[i] = carg(val);
    }
    return 0;
}

TransferFunction *tf_series(const TransferFunction *a, const TransferFunction *b) {
    if (a == NULL || b == NULL) return NULL;
    int np = a->n_poles + b->n_poles, nz = a->n_zeros + b->n_zeros;
    double *pr = NULL, *pi = NULL, *zr = NULL, *zi = NULL;
    if (np > 0) {
        pr = (double *)malloc((size_t)np * sizeof(double));
        pi = (double *)malloc((size_t)np * sizeof(double));
        if (pr == NULL || pi == NULL) { free(pr); free(pi); return NULL; }
        if (a->n_poles > 0) {
            memcpy(pr, a->poles_real, (size_t)a->n_poles*sizeof(double));
            memcpy(pi, a->poles_imag, (size_t)a->n_poles*sizeof(double));
        }
        if (b->n_poles > 0) {
            memcpy(pr+a->n_poles, b->poles_real, (size_t)b->n_poles*sizeof(double));
            memcpy(pi+a->n_poles, b->poles_imag, (size_t)b->n_poles*sizeof(double));
        }
    }
    if (nz > 0) {
        zr = (double *)malloc((size_t)nz*sizeof(double));
        zi = (double *)malloc((size_t)nz*sizeof(double));
        if (!zr || !zi) { free(pr); free(pi); free(zr); free(zi); return NULL; }
        if (a->n_zeros > 0) {
            memcpy(zr, a->zeros_real, (size_t)a->n_zeros*sizeof(double));
            memcpy(zi, a->zeros_imag, (size_t)a->n_zeros*sizeof(double));
        }
        if (b->n_zeros > 0) {
            memcpy(zr+a->n_zeros, b->zeros_real, (size_t)b->n_zeros*sizeof(double));
            memcpy(zi+a->n_zeros, b->zeros_imag, (size_t)b->n_zeros*sizeof(double));
        }
    }
    TransferFunction *r = tf_create_from_pz(pr, pi, np, zr, zi, nz, a->gain*b->gain);
    free(pr); free(pi); free(zr); free(zi);
    return r;
}

TransferFunction *tf_parallel(const TransferFunction *a, const TransferFunction *b) {
    if (a == NULL || b == NULL) return NULL;
    TransferFunction *ac = (TransferFunction *)a, *bc = (TransferFunction *)b;
    if (tf_compute_poly_form(ac) || tf_compute_poly_form(bc)) return NULL;
    Polynomial *n1d2 = poly_multiply(ac->num, bc->den);
    Polynomial *n2d1 = poly_multiply(bc->num, ac->den);
    Polynomial *num = poly_add(n1d2, n2d1);
    Polynomial *den = poly_multiply(ac->den, bc->den);
    poly_free(n1d2); poly_free(n2d1);
    if (!num || !den) { poly_free(num); poly_free(den); return NULL; }
    TransferFunction *r = tf_create_empty();
    r->num = num; r->den = den; r->poly_form_valid = 1;
    return r;
}

TransferFunction *tf_feedback(const TransferFunction *G, const TransferFunction *H) {
    if (G == NULL) return NULL;
    TransferFunction *Gc = (TransferFunction *)G;
    if (tf_compute_poly_form(Gc)) return NULL;
    if (H == NULL) {
        Polynomial *cp = poly_add(Gc->den, Gc->num);
        if (!cp) return NULL;
        TransferFunction *r = tf_create_empty();
        r->num = (Polynomial *)malloc(sizeof(Polynomial));
        r->num->degree = Gc->num->degree;
        r->num->capacity = Gc->num->degree+1;
        r->num->coeffs = (double *)malloc((size_t)(Gc->num->degree+1)*sizeof(double));
        memcpy(r->num->coeffs, Gc->num->coeffs, (size_t)(Gc->num->degree+1)*sizeof(double));
        r->den = cp; r->poly_form_valid = 1;
        return r;
    }
    TransferFunction *GH = tf_series(G, H);
    if (!GH) return NULL;
    if (tf_compute_poly_form(GH)) { tf_free(GH); return NULL; }
    Polynomial *cp = poly_add(GH->den, GH->num);
    if (!cp) { tf_free(GH); return NULL; }
    Polynomial *num = poly_multiply(Gc->num, GH->den);
    tf_free(GH);
    TransferFunction *r = tf_create_empty();
    r->num = num; r->den = cp; r->poly_form_valid = 1;
    return r;
}

TransferFunction *tf_copy(const TransferFunction *tf) {
    if (!tf) return NULL;
    return tf_create_from_pz(tf->poles_real, tf->poles_imag, tf->n_poles,
                              tf->zeros_real, tf->zeros_imag, tf->n_zeros, tf->gain);
}

void tf_print(const TransferFunction *tf) {
    if (!tf) { printf("TF: NULL\n"); return; }
    printf("TF: nz=%d np=%d gain=%.4g proper=%s stable=%s minphase=%s\n",
           tf->n_zeros, tf->n_poles, tf->gain,
           tf->is_strictly_proper?"Y":"N", tf->is_stable?"Y":"N",
           tf->is_minimum_phase?"Y":"N");
    if (tf->poly_form_valid && tf->num && tf->den) {
        printf("  Num: "); poly_print(tf->num, "s");
        printf("  Den: "); poly_print(tf->den, "s");
    }
}

void tf_print_bode_summary(const FrequencyResponse *fresp) {
    if (!fresp || fresp->n == 0) return;
    printf("==== BODE SUMMARY (%zu pts) ====\n", fresp->n);
    printf("%12s %12s %10s\n", "omega", "mag(dB)", "phase(deg)");
    size_t step = fresp->n/20; if(step<1)step=1;
    for (size_t i = 0; i < fresp->n; i += step) {
        double db = 20.0*log10(fresp->magnitude[i]>1e-15?fresp->magnitude[i]:1e-15);
        double deg = fresp->phase[i]*180.0/M_PI;
        printf("%12.4f %12.2f %10.2f\n", fresp->omega[i], db, deg);
    }
    printf("================================\n");
}

FrequencyResponse *freqresp_alloc(size_t n) {
    if (n == 0) return NULL;
    FrequencyResponse *fr = (FrequencyResponse *)malloc(sizeof(FrequencyResponse));
    fr->n = n;
    fr->omega = (double *)calloc(n, sizeof(double));
    fr->magnitude = (double *)calloc(n, sizeof(double));
    fr->phase = (double *)calloc(n, sizeof(double));
    fr->real_part = (double *)calloc(n, sizeof(double));
    fr->imag_part = (double *)calloc(n, sizeof(double));
    return fr;
}

void freqresp_free(FrequencyResponse *fr) {
    if (!fr) return;
    free(fr->omega); free(fr->magnitude); free(fr->phase);
    free(fr->real_part); free(fr->imag_part);
    free(fr);
}

int freqresp_compute_loop(const TransferFunction *plant,
                           const TransferFunction *controller,
                           const double *omegas, size_t n,
                           FrequencyResponse *L_fresp) {
    if (!plant || !controller || !omegas || !L_fresp || n==0) return -1;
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
