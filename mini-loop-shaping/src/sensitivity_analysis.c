/**
 * sensitivity_analysis.c - Sensitivity Analysis Implementation
 *
 * Implements S(s)=1/(1+L), T(s)=L/(1+L), Gang of Four, sensitivity
 * peak computation, and bandwidth detection for loop shaping.
 *
 * Theory (L4):
 *   S(s) + T(s) = 1 (fundamental identity)
 *   |S| + |T| >= 1 at all frequencies (constraint from identity)
 *
 * Reference: Astrom & Murray (2008), Ch.11; Skogestad &
 *   Postlethwaite (2005), Ch.5; Doyle, Francis, Tannenbaum (1992).
 */
#include "sensitivity_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <complex.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int sensitivity_compute_S(const FrequencyResponse *L, FrequencyResponse *S_out) {
    if (L == NULL || S_out == NULL || L->n == 0) return -1;
    if (S_out->n < L->n) return -1;
    for (size_t i = 0; i < L->n; i++) {
        double complex Ljw = L->real_part[i] + I * L->imag_part[i];
        double complex one_plus_L = 1.0 + Ljw;
        double complex Sjw = 1.0 / one_plus_L;
        S_out->omega[i] = L->omega[i];
        S_out->real_part[i] = creal(Sjw);
        S_out->imag_part[i] = cimag(Sjw);
        S_out->magnitude[i] = cabs(Sjw);
        S_out->phase[i] = carg(Sjw);
    }
    return 0;
}

int sensitivity_compute_T(const FrequencyResponse *L, FrequencyResponse *T_out) {
    if (L == NULL || T_out == NULL || L->n == 0) return -1;
    if (T_out->n < L->n) return -1;
    for (size_t i = 0; i < L->n; i++) {
        double complex Ljw = L->real_part[i] + I * L->imag_part[i];
        double complex one_plus_L = 1.0 + Ljw;
        double complex Tjw = Ljw / one_plus_L;
        T_out->omega[i] = L->omega[i];
        T_out->real_part[i] = creal(Tjw);
        T_out->imag_part[i] = cimag(Tjw);
        T_out->magnitude[i] = cabs(Tjw);
        T_out->phase[i] = carg(Tjw);
    }
    return 0;
}

int sensitivity_compute_gang_of_four(const FrequencyResponse *L,
                                      const FrequencyResponse *G,
                                      const FrequencyResponse *C,
                                      SensitivityFunctionSet *gof) {
    if (L == NULL || gof == NULL) return -1;
    sensitivity_compute_S(L, gof->S);
    sensitivity_compute_T(L, gof->T);
    if (G != NULL && gof->SG != NULL) {
        gof->has_SG = 1;
        for (size_t i = 0; i < L->n; i++) {
            double complex Gjw = G->real_part[i] + I*G->imag_part[i];
            double complex Sjw = gof->S->real_part[i] + I*gof->S->imag_part[i];
            double complex SGjw = Gjw * Sjw;
            gof->SG->omega[i]=L->omega[i];
            gof->SG->magnitude[i]=cabs(SGjw);
            gof->SG->phase[i]=carg(SGjw);
            gof->SG->real_part[i]=creal(SGjw);
            gof->SG->imag_part[i]=cimag(SGjw);
        }
    }
    if (C != NULL && gof->KS != NULL) {
        gof->has_KS = 1;
        for (size_t i = 0; i < L->n; i++) {
            double complex Cjw = C->real_part[i] + I*C->imag_part[i];
            double complex Sjw = gof->S->real_part[i] + I*gof->S->imag_part[i];
            double complex KSjw = Cjw * Sjw;
            gof->KS->omega[i]=L->omega[i];
            gof->KS->magnitude[i]=cabs(KSjw);
            gof->KS->phase[i]=carg(KSjw);
            gof->KS->real_part[i]=creal(KSjw);
            gof->KS->imag_part[i]=cimag(KSjw);
        }
    }
    if (gof->Si != NULL) {
        gof->has_Si = 1;
        for (size_t i = 0; i < L->n; i++) {
            double complex one_plus_L = 1.0 + (L->real_part[i] + I*L->imag_part[i]);
            double complex Sijw = 1.0 / one_plus_L;
            gof->Si->omega[i]=L->omega[i];
            gof->Si->magnitude[i]=cabs(Sijw);
        }
    }
    return 0;
}

double sensitivity_peak(const FrequencyResponse *S) {
    if (S == NULL || S->n == 0) return -1.0;
    double Ms = 0.0;
    for (size_t i = 0; i < S->n; i++)
        if (S->magnitude[i] > Ms) Ms = S->magnitude[i];
    return Ms;
}

double complementary_peak(const FrequencyResponse *T) {
    if (T == NULL || T->n == 0) return -1.0;
    double Mt = 0.0;
    for (size_t i = 0; i < T->n; i++)
        if (T->magnitude[i] > Mt) Mt = T->magnitude[i];
    return Mt;
}

double sensitivity_bandwidth_find(const FrequencyResponse *S) {
    if (S == NULL || S->n < 2) return 0.0;
    double thresh = 1.0 / sqrt(2.0);
    for (size_t i = 0; i < S->n - 1; i++) {
        double m0 = S->magnitude[i], m1 = S->magnitude[i+1];
        if ((m0-thresh)*(m1-thresh) <= 0.0)
            return S->omega[i] + (thresh-m0)/(m1-m0)*(S->omega[i+1]-S->omega[i]);
    }
    return 0.0;
}

double complementary_bandwidth_find(const FrequencyResponse *T) {
    if (T == NULL || T->n < 2) return 0.0;
    double thresh = 1.0 / sqrt(2.0);
    for (size_t i = T->n - 1; i > 0; i--) {
        double m0 = T->magnitude[i-1], m1 = T->magnitude[i];
        if ((m0-thresh)*(m1-thresh) <= 0.0)
            return T->omega[i-1]+(thresh-m0)/(m1-m0)*(T->omega[i]-T->omega[i-1]);
    }
    return 0.0;
}

SensitivityFunctionSet *sensitivity_set_alloc(size_t n_freqs) {
    if (n_freqs == 0) return NULL;
    SensitivityFunctionSet *gof = (SensitivityFunctionSet *)malloc(
        sizeof(SensitivityFunctionSet));
    if (gof == NULL) return NULL;
    memset(gof, 0, sizeof(SensitivityFunctionSet));
    gof->n_freqs = n_freqs;
    gof->S = freqresp_alloc(n_freqs);
    gof->T = freqresp_alloc(n_freqs);
    gof->SG = freqresp_alloc(n_freqs);
    gof->KS = freqresp_alloc(n_freqs);
    gof->Si = freqresp_alloc(n_freqs);
    return gof;
}

void sensitivity_set_free(SensitivityFunctionSet *gof) {
    if (gof == NULL) return;
    freqresp_free(gof->S); freqresp_free(gof->T);
    freqresp_free(gof->SG); freqresp_free(gof->KS);
    freqresp_free(gof->Si);
    free(gof);
}

void sensitivity_set_print(const SensitivityFunctionSet *gof) {
    if (gof == NULL) { printf("GangOfFour: NULL\n"); return; }
    double Ms = sensitivity_peak(gof->S);
    double Mt = complementary_peak(gof->T);
    double wB = complementary_bandwidth_find(gof->T);
    printf("==== GANG OF FOUR ====\n");
    printf("  Ms=%.3f Mt=%.3f BW=%.3f rad/s\n", Ms, Mt, wB);
    printf("  |S(0)|=%.3f |T(0)|=%.3f\n",
           gof->S->magnitude[0], gof->T->magnitude[0]);
    printf("======================\n");
}
