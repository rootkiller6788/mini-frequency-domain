/**
 * frequency_response.c — Frequency Response Computation and Utilities
 *
 * Implements transfer function frequency evaluation, frequency grid
 * generation, asymptotic Bode computation, and polynomial operations.
 *
 * The core computation evaluates G(jω) = gain * Π(jω - z_k) / Π(jω - p_j)
 * using complex arithmetic on user-specified frequency grids.
 *
 * Reference:
 *   - Ogata (2010), Ch.8 — transfer functions
 *   - Franklin et al. (2019), Ch.6
 *   - Kuo & Golnaraghi (2017), Ch.8
 *
 * Complexity:
 *   - TF evaluation: O(n · (n_poles + n_zeros))
 *   - Polynomial operations: O(degree) for eval, O(d1·d2) for multiply
 *   - Grid generation: O(n)
 */

#include "frequency_response.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* Transfer Function Memory Management                                 */
/* ------------------------------------------------------------------ */

TransferFunction *tf_alloc(int max_poles, int max_zeros) {
    TransferFunction *tf = calloc(1, sizeof(TransferFunction));
    if (!tf) return NULL;
    if (max_poles > 0) {
        tf->poles_real = calloc((size_t)max_poles, sizeof(double));
        tf->poles_imag = calloc((size_t)max_poles, sizeof(double));
        if (!tf->poles_real || !tf->poles_imag) { tf_free(tf); return NULL; }
        tf->poles_capacity = max_poles;
    }
    if (max_zeros > 0) {
        tf->zeros_real = calloc((size_t)max_zeros, sizeof(double));
        tf->zeros_imag = calloc((size_t)max_zeros, sizeof(double));
        if (!tf->zeros_real || !tf->zeros_imag) { tf_free(tf); return NULL; }
        tf->zeros_capacity = max_zeros;
    }
    tf->gain = 1.0;
    tf->n_poles = 0;
    tf->n_zeros = 0;
    return tf;
}

void tf_free(TransferFunction *tf) {
    if (!tf) return;
    free(tf->poles_real);
    free(tf->poles_imag);
    free(tf->zeros_real);
    free(tf->zeros_imag);
    free(tf);
}

int tf_add_pole(TransferFunction *tf, double real, double imag) {
    if (!tf || tf->n_poles >= tf->poles_capacity) return -1;
    tf->poles_real[tf->n_poles] = real;
    tf->poles_imag[tf->n_poles] = imag;
    tf->n_poles++;
    tf->is_proper = (tf->n_poles >= tf->n_zeros) ? 1 : 0;
    tf->is_strictly_proper = (tf->n_poles > tf->n_zeros) ? 1 : 0;
    return 0;
}

int tf_add_zero(TransferFunction *tf, double real, double imag) {
    if (!tf || tf->n_zeros >= tf->zeros_capacity) return -1;
    tf->zeros_real[tf->n_zeros] = real;
    tf->zeros_imag[tf->n_zeros] = imag;
    tf->n_zeros++;
    tf->is_proper = (tf->n_poles >= tf->n_zeros) ? 1 : 0;
    tf->is_strictly_proper = (tf->n_poles > tf->n_zeros) ? 1 : 0;
    return 0;
}

int tf_add_conjugate_pair(TransferFunction *tf, double real, double imag_abs,
                          int is_pole) {
    if (!tf) return -1;
    int r1 = is_pole ? tf_add_pole(tf, real, imag_abs)
                     : tf_add_zero(tf, real, imag_abs);
    int r2 = is_pole ? tf_add_pole(tf, real, -imag_abs)
                     : tf_add_zero(tf, real, -imag_abs);
    return (r1 == 0 && r2 == 0) ? 0 : -1;
}

void tf_set_gain(TransferFunction *tf, double gain) {
    if (tf) tf->gain = gain;
}

void tf_set_delay(TransferFunction *tf, double delay) {
    if (tf) { tf->delay = delay; tf->has_delay = (fabs(delay) > 1e-15) ? 1 : 0; }
}

/* ------------------------------------------------------------------ */
/* Transfer Function Factory Functions                                 */
/* ------------------------------------------------------------------ */

TransferFunction *tf_create_first_order(double K, double tau) {
    if (tau <= 0.0) return NULL;
    TransferFunction *tf = tf_alloc(1, 0);
    if (!tf) return NULL;
    tf_set_gain(tf, K / tau); /* K/(τs+1) = (K/τ)/(s + 1/τ) */
    tf_add_pole(tf, -1.0 / tau, 0.0);
    return tf;
}

TransferFunction *tf_create_second_order(double K, double omega_n, double zeta) {
    if (omega_n <= 0.0) return NULL;
    TransferFunction *tf = tf_alloc(2, 0);
    if (!tf) return NULL;
    double wn2 = omega_n * omega_n;
    tf_set_gain(tf, K * wn2);
    if (zeta < 1.0) {
        double wd = omega_n * sqrt(1.0 - zeta * zeta);
        tf_add_conjugate_pair(tf, -zeta * omega_n, wd, 1);
    } else if (fabs(zeta - 1.0) < 1e-12) {
        tf_add_pole(tf, -omega_n, 0.0);
        tf_add_pole(tf, -omega_n, 0.0); /* repeated real pole */
    } else {
        double s1 = -omega_n * (zeta + sqrt(zeta * zeta - 1.0));
        double s2 = -omega_n * (zeta - sqrt(zeta * zeta - 1.0));
        tf_add_pole(tf, s1, 0.0);
        tf_add_pole(tf, s2, 0.0);
    }
    return tf;
}

TransferFunction *tf_create_integrator(void) {
    TransferFunction *tf = tf_alloc(1, 0);
    if (!tf) return NULL;
    tf_set_gain(tf, 1.0);
    tf_add_pole(tf, 0.0, 0.0);
    return tf;
}

TransferFunction *tf_create_lead(double K, double alpha, double T) {
    if (alpha <= 1.0 || T <= 0.0) return NULL;
    /* C(s) = K·(αTs+1)/(Ts+1) = K·α·(s + 1/(αT)) / (s + 1/T) */
    TransferFunction *tf = tf_alloc(1, 1);
    if (!tf) return NULL;
    tf_set_gain(tf, K * alpha);
    tf_add_zero(tf, -1.0 / (alpha * T), 0.0);
    tf_add_pole(tf, -1.0 / T, 0.0);
    return tf;
}

TransferFunction *tf_create_lag(double K, double beta, double T) {
    if (beta <= 1.0 || T <= 0.0) return NULL;
    /* C(s) = K·(Ts+1)/(βTs+1) = K·(s + 1/T) / (β·(s + 1/(βT))) */
    TransferFunction *tf = tf_alloc(1, 1);
    if (!tf) return NULL;
    tf_set_gain(tf, K / beta);
    tf_add_zero(tf, -1.0 / T, 0.0);
    tf_add_pole(tf, -1.0 / (beta * T), 0.0);
    return tf;
}

TransferFunction *tf_create_pade_delay(double tau) {
    /* 1st-order Padé: e^{-τs} ≈ (1 - τs/2)/(1 + τs/2) */
    TransferFunction *tf = tf_alloc(1, 1);
    if (!tf) return NULL;
    tf_set_gain(tf, -1.0); /* numerator: -(τ/2)s + 1 → zero at 2/τ,
                               denominator: (τ/2)s + 1 → pole at -2/τ */
    tf_add_zero(tf, 2.0 / tau, 0.0);
    tf_add_pole(tf, -2.0 / tau, 0.0);
    return tf;
}

/* ------------------------------------------------------------------ */
/* Frequency Grid Generation                                           */
/* ------------------------------------------------------------------ */

double *generate_frequency_grid(double omega_min, double omega_max,
                                int n, GridSpacing spacing) {
    if (omega_min <= 0.0 || omega_max <= omega_min || n < 2) return NULL;
    double *grid = calloc((size_t)n, sizeof(double));
    if (!grid) return NULL;

    switch (spacing) {
    case GRID_LOGARITHMIC: {
        double log_min = log10(omega_min);
        double log_max = log10(omega_max);
        double step = (log_max - log_min) / (double)(n - 1);
        for (int i = 0; i < n; i++) {
            grid[i] = pow(10.0, log_min + step * (double)i);
        }
        break;
    }
    case GRID_LINEAR: {
        double step = (omega_max - omega_min) / (double)(n - 1);
        for (int i = 0; i < n; i++) {
            grid[i] = omega_min + step * (double)i;
        }
        break;
    }
    case GRID_OCTAVE: {
        double log2_min = log2(omega_min);
        double log2_max = log2(omega_max);
        double step = (log2_max - log2_min) / (double)(n - 1);
        for (int i = 0; i < n; i++) {
            grid[i] = pow(2.0, log2_min + step * (double)i);
        }
        break;
    }
    case GRID_ADAPTIVE: {
        /* Fallback: log spacing with extra points near decade boundaries */
        double log_min = log10(omega_min);
        double log_max = log10(omega_max);
        int n_decades = (int)(log_max - log_min);
        int points_per_decade = (n_decades > 0) ? n / n_decades : n;
        if (points_per_decade < 5) points_per_decade = 5;
        int idx = 0;
        for (int dec = 0; dec < n_decades && idx < n; dec++) {
            double om_start = pow(10.0, log_min + (double)dec);
            int pts_here = points_per_decade;
            if (idx + pts_here > n) pts_here = n - idx;
            for (int j = 0; j < pts_here; j++) {
                grid[idx++] = om_start * pow(10.0, (double)j / (double)(pts_here - 1));
            }
        }
        while (idx < n) grid[idx++] = omega_max;
        break;
    }
    }
    return grid;
}

double *generate_frequency_grid_auto(const TransferFunction *tf, int n) {
    if (!tf || n < 10) return NULL;
    /* Find min and max break frequencies */
    double min_break = INFINITY, max_break = 0.0;
    int has_break = 0;
    for (int i = 0; i < tf->n_poles; i++) {
        double bf = hypot(tf->poles_real[i], tf->poles_imag[i]);
        if (bf > 1e-15) {
            if (bf < min_break) min_break = bf;
            if (bf > max_break) max_break = bf;
            has_break = 1;
        }
    }
    for (int i = 0; i < tf->n_zeros; i++) {
        double bf = hypot(tf->zeros_real[i], tf->zeros_imag[i]);
        if (bf > 1e-15) {
            if (bf < min_break) min_break = bf;
            if (bf > max_break) max_break = bf;
            has_break = 1;
        }
    }
    if (!has_break) { min_break = 1.0; max_break = 100.0; }
    /* Add ±2 decades margin */
    double omega_min = min_break / 100.0;
    double omega_max = max_break * 100.0;
    if (omega_min < 1e-6) omega_min = 1e-6;
    return generate_frequency_grid(omega_min, omega_max, n, GRID_LOGARITHMIC);
}

/* ------------------------------------------------------------------ */
/* Frequency Response Evaluation                                       */
/* ------------------------------------------------------------------ */

int eval_freq_resp_single(const TransferFunction *tf, double omega,
                          double *real_out, double *imag_out,
                          double *mag_out, double *phase_out) {
    if (!tf) return -1;
    double complex val = tf->gain;

    /* Poles: divide by (jω - p_k) */
    for (int i = 0; i < tf->n_poles; i++) {
        double complex denom = (0.0 + I * omega)
                             - (tf->poles_real[i] + I * tf->poles_imag[i]);
        val /= denom;
    }
    /* Zeros: multiply by (jω - z_k) */
    for (int i = 0; i < tf->n_zeros; i++) {
        double complex num = (0.0 + I * omega)
                           - (tf->zeros_real[i] + I * tf->zeros_imag[i]);
        val *= num;
    }
    /* Pure delay */
    if (tf->has_delay) {
        val *= cexp(-I * omega * tf->delay);
    }

    if (real_out)    *real_out  = creal(val);
    if (imag_out)    *imag_out  = cimag(val);
    if (mag_out)     *mag_out   = cabs(val);
    if (phase_out)   *phase_out = carg(val);
    return 0;
}

FrequencyResponse *eval_frequency_response(const TransferFunction *tf,
                                           const double *omega, int n) {
    if (!tf || !omega || n <= 0) return NULL;
    FrequencyResponse *fr = freq_response_alloc((size_t)n);
    if (!fr) return NULL;

    for (int k = 0; k < n; k++) {
        fr->omega[k] = omega[k];
        eval_freq_resp_single(tf, omega[k],
                              &fr->real_part[k], &fr->imag_part[k],
                              &fr->magnitude[k], &fr->phase[k]);
    }
    return fr;
}

/* ------------------------------------------------------------------ */
/* Asymptotic Bode Magnitude                                           */
/* ------------------------------------------------------------------ */

double *eval_asymptotic_bode(const TransferFunction *tf,
                             const double *omega, int n) {
    if (!tf || !omega || n <= 0) return NULL;
    double *mag_db = calloc((size_t)n, sizeof(double));
    if (!mag_db) return NULL;

    /* For each frequency, count slopes from poles and zeros below ω */
    for (int k = 0; k < n; k++) {
        double om = omega[k];
        /* DC gain magnitude */
        double dc_mag = fabs(tf->gain);
        /* For poles/zeros at origin, handle separately */
        int n_integrators = 0;
        for (int i = 0; i < tf->n_poles; i++) {
            if (fabs(tf->poles_real[i]) < 1e-15 && fabs(tf->poles_imag[i]) < 1e-15) {
                n_integrators++;
            }
        }
        /* Contribution from integrators: -20·n_int dB/dec slope */
        double total_db = 20.0 * log10(dc_mag);
        if (n_integrators > 0 && om > 1e-15) {
            total_db -= 20.0 * (double)n_integrators * log10(om);
        }

        /* Non-zero poles: -20 dB/dec per pole above break frequency */
        for (int i = 0; i < tf->n_poles; i++) {
            double bf = hypot(tf->poles_real[i], tf->poles_imag[i]);
            if (bf > 1e-15) {
                if (om >= bf) {
                    total_db -= 20.0 * log10(om / bf);
                }
            }
        }
        /* Non-zero zeros: +20 dB/dec per zero above break frequency */
        for (int i = 0; i < tf->n_zeros; i++) {
            double bf = hypot(tf->zeros_real[i], tf->zeros_imag[i]);
            if (bf > 1e-15) {
                if (om >= bf) {
                    total_db += 20.0 * log10(om / bf);
                }
            }
        }
        mag_db[k] = total_db;
    }
    return mag_db;
}

double *eval_exact_bode_magnitude(const TransferFunction *tf,
                                  const double *omega, int n) {
    if (!tf || !omega || n <= 0) return NULL;
    double *mag_db = calloc((size_t)n, sizeof(double));
    if (!mag_db) return NULL;

    for (int k = 0; k < n; k++) {
        double real, imag, mag;
        eval_freq_resp_single(tf, omega[k], &real, &imag, &mag, NULL);
        mag_db[k] = freq_response_mag_to_db(mag);
    }
    return mag_db;
}

/* ------------------------------------------------------------------ */
/* Polynomial Operations                                               */
/* ------------------------------------------------------------------ */

Polynomial *poly_alloc(int capacity) {
    Polynomial *p = calloc(1, sizeof(Polynomial));
    if (!p) return NULL;
    p->coeffs = calloc((size_t)capacity, sizeof(double));
    if (!p->coeffs) { free(p); return NULL; }
    p->capacity = capacity;
    p->degree = -1;
    return p;
}

void poly_free(Polynomial *p) {
    if (!p) return;
    free(p->coeffs);
    free(p);
}

double poly_eval(const Polynomial *p, double x) {
    if (!p || p->degree < 0) return 0.0;
    /* Horner's method: c_n·x^n + ... + c_0 = ((c_n·x + c_{n-1})·x + ...)·x + c_0 */
    double result = 0.0;
    for (int i = p->degree; i >= 0; i--) {
        result = result * x + p->coeffs[i];
    }
    return result;
}

void poly_eval_complex(const Polynomial *p, double real, double imag,
                       double *real_out, double *imag_out) {
    if (!p || p->degree < 0) {
        if (real_out) *real_out = 0.0;
        if (imag_out) *imag_out = 0.0;
        return;
    }
    double complex result = 0.0;
    double complex s = real + I * imag;
    for (int i = p->degree; i >= 0; i--) {
        result = result * s + p->coeffs[i];
    }
    if (real_out) *real_out = creal(result);
    if (imag_out) *imag_out = cimag(result);
}

Polynomial *poly_derivative(const Polynomial *p) {
    if (!p || p->degree < 1) {
        Polynomial *zero = poly_alloc(1);
        if (zero) { zero->coeffs[0] = 0.0; zero->degree = 0; }
        return zero;
    }
    Polynomial *dp = poly_alloc(p->degree);
    if (!dp) return NULL;
    for (int i = 1; i <= p->degree; i++) {
        dp->coeffs[i - 1] = p->coeffs[i] * (double)i;
    }
    dp->degree = p->degree - 1;
    return dp;
}

Polynomial *poly_add(const Polynomial *a, const Polynomial *b) {
    if (!a || !b) return NULL;
    int max_deg = (a->degree > b->degree) ? a->degree : b->degree;
    Polynomial *result = poly_alloc(max_deg + 1);
    if (!result) return NULL;
    for (int i = 0; i <= max_deg; i++) {
        double ca = (i <= a->degree) ? a->coeffs[i] : 0.0;
        double cb = (i <= b->degree) ? b->coeffs[i] : 0.0;
        result->coeffs[i] = ca + cb;
    }
    result->degree = max_deg;
    while (result->degree > 0 && fabs(result->coeffs[result->degree]) < 1e-15) {
        result->degree--;
    }
    return result;
}

Polynomial *poly_multiply(const Polynomial *a, const Polynomial *b) {
    if (!a || !b || a->degree < 0 || b->degree < 0) {
        Polynomial *zero = poly_alloc(1);
        if (zero) { zero->coeffs[0] = 0.0; zero->degree = 0; }
        return zero;
    }
    int new_deg = a->degree + b->degree;
    Polynomial *result = poly_alloc(new_deg + 1);
    if (!result) return NULL;
    for (int i = 0; i <= a->degree; i++) {
        for (int j = 0; j <= b->degree; j++) {
            result->coeffs[i + j] += a->coeffs[i] * b->coeffs[j];
        }
    }
    result->degree = new_deg;
    return result;
}

int tf_to_poly_ratio(const TransferFunction *tf,
                     Polynomial *num_out, Polynomial *den_out) {
    if (!tf || !num_out || !den_out) return -1;
    /* Build numerator: gain * Π(s - z_i) as polynomial */
    /* Start with constant polynomial = gain */
    for (int i = 0; i < num_out->capacity && i < 1; i++) {
        num_out->coeffs[0] = tf->gain;
        num_out->degree = 0;
    }
    /* Multiply by (s - z_i) for each zero */
    for (int i = 0; i < tf->n_zeros; i++) {
        /* (s - z) = -z + 1·s */
        Polynomial factor;
        double coeff[2];
        factor.coeffs = coeff;
        factor.capacity = 2;
        factor.degree = 1;
        factor.coeffs[0] = -tf->zeros_real[i];
        factor.coeffs[1] = 1.0;
        Polynomial *temp = poly_multiply(num_out, &factor);
        if (!temp) return -1;
        /* Copy result back */
        for (int j = 0; j <= temp->degree && j < num_out->capacity; j++) {
            num_out->coeffs[j] = temp->coeffs[j];
        }
        num_out->degree = temp->degree;
        poly_free(temp);
    }
    /* Build denominator: Π(s - p_j) */
    den_out->coeffs[0] = 1.0;
    den_out->degree = 0;
    for (int i = 0; i < tf->n_poles; i++) {
        Polynomial factor;
        double coeff[2];
        factor.coeffs = coeff;
        factor.capacity = 2;
        factor.degree = 1;
        factor.coeffs[0] = -tf->poles_real[i];
        factor.coeffs[1] = 1.0;
        Polynomial *temp = poly_multiply(den_out, &factor);
        if (!temp) return -1;
        for (int j = 0; j <= temp->degree && j < den_out->capacity; j++) {
            den_out->coeffs[j] = temp->coeffs[j];
        }
        den_out->degree = temp->degree;
        poly_free(temp);
    }
    return 0;
}

/* ------------------------------------------------------------------ */
/* Frequency Response Manipulation                                     */
/* ------------------------------------------------------------------ */

FrequencyResponse *freq_response_series(const FrequencyResponse *G1,
                                        const FrequencyResponse *G2) {
    if (!G1 || !G2 || G1->n != G2->n || G1->n == 0) return NULL;
    FrequencyResponse *G = freq_response_alloc(G1->n);
    if (!G) return NULL;
    for (size_t i = 0; i < G1->n; i++) {
        double complex g1 = G1->real_part[i] + I * G1->imag_part[i];
        double complex g2 = G2->real_part[i] + I * G2->imag_part[i];
        double complex g  = g1 * g2;
        G->omega[i]     = G1->omega[i];
        G->real_part[i] = creal(g);
        G->imag_part[i] = cimag(g);
        G->magnitude[i] = cabs(g);
        G->phase[i]     = carg(g);
    }
    return G;
}

FrequencyResponse *freq_response_feedback(const FrequencyResponse *G,
                                          const FrequencyResponse *H,
                                          int is_positive) {
    if (!G || G->n == 0) return NULL;
    FrequencyResponse *T = freq_response_alloc(G->n);
    if (!T) return NULL;
    double sign = is_positive ? -1.0 : 1.0;
    for (size_t i = 0; i < G->n; i++) {
        double complex Gjw = G->real_part[i] + I * G->imag_part[i];
        double complex Hjw = (H) ? (H->real_part[i] + I * H->imag_part[i]) : 1.0;
        double complex one_plus_GH = 1.0 + sign * Gjw * Hjw;
        double complex Tjw = Gjw / one_plus_GH;
        T->omega[i]     = G->omega[i];
        T->real_part[i] = creal(Tjw);
        T->imag_part[i] = cimag(Tjw);
        T->magnitude[i] = cabs(Tjw);
        T->phase[i]     = carg(Tjw);
    }
    return T;
}

int freq_response_sensitivity(const FrequencyResponse *L,
                              FrequencyResponse *S_out,
                              FrequencyResponse *T_out) {
    if (!L || L->n == 0) return -1;
    if (S_out) {
        if (S_out->n < L->n) return -1;
        for (size_t i = 0; i < L->n; i++) {
            double complex Ljw = L->real_part[i] + I * L->imag_part[i];
            double complex one_plus_L = 1.0 + Ljw;
            double complex Sjw = 1.0 / one_plus_L;
            S_out->omega[i]     = L->omega[i];
            S_out->real_part[i] = creal(Sjw);
            S_out->imag_part[i] = cimag(Sjw);
            S_out->magnitude[i] = cabs(Sjw);
            S_out->phase[i]     = carg(Sjw);
        }
    }
    if (T_out) {
        if (T_out->n < L->n) return -1;
        for (size_t i = 0; i < L->n; i++) {
            double complex Ljw = L->real_part[i] + I * L->imag_part[i];
            double complex one_plus_L = 1.0 + Ljw;
            double complex Tjw = Ljw / one_plus_L;
            T_out->omega[i]     = L->omega[i];
            T_out->real_part[i] = creal(Tjw);
            T_out->imag_part[i] = cimag(Tjw);
            T_out->magnitude[i] = cabs(Tjw);
            T_out->phase[i]     = carg(Tjw);
        }
    }
    return 0;
}

FrequencyResponse *freq_response_clone(const FrequencyResponse *src) {
    if (!src || src->n == 0) return NULL;
    FrequencyResponse *dst = freq_response_alloc(src->n);
    if (!dst) return NULL;
    memcpy(dst->omega,     src->omega,     src->n * sizeof(double));
    memcpy(dst->real_part, src->real_part, src->n * sizeof(double));
    memcpy(dst->imag_part, src->imag_part, src->n * sizeof(double));
    memcpy(dst->magnitude, src->magnitude, src->n * sizeof(double));
    memcpy(dst->phase,     src->phase,     src->n * sizeof(double));
    return dst;
}

FrequencyResponse *freq_response_trim(const FrequencyResponse *fr,
                                      double omega_min, double omega_max) {
    if (!fr || fr->n == 0) return NULL;
    /* Count points in range */
    int count = 0;
    for (size_t i = 0; i < fr->n; i++) {
        if (fr->omega[i] >= omega_min && fr->omega[i] <= omega_max) count++;
    }
    if (count < 1) return NULL;
    FrequencyResponse *out = freq_response_alloc((size_t)count);
    if (!out) return NULL;
    int idx = 0;
    for (size_t i = 0; i < fr->n; i++) {
        if (fr->omega[i] >= omega_min && fr->omega[i] <= omega_max) {
            out->omega[idx]     = fr->omega[i];
            out->real_part[idx] = fr->real_part[i];
            out->imag_part[idx] = fr->imag_part[i];
            out->magnitude[idx] = fr->magnitude[i];
            out->phase[idx]     = fr->phase[i];
            idx++;
        }
    }
    out->n = (size_t)count;
    return out;
}

FrequencyResponse *freq_response_resample(const FrequencyResponse *old,
                                          const double *new_omega, int n_new) {
    if (!old || !new_omega || n_new < 1 || old->n < 2) return NULL;
    FrequencyResponse *fr = freq_response_alloc((size_t)n_new);
    if (!fr) return NULL;

    for (int k = 0; k < n_new; k++) {
        fr->omega[k] = new_omega[k];
        /* Find bracketing indices in old grid */
        if (new_omega[k] <= old->omega[0]) {
            fr->real_part[k] = old->real_part[0];
            fr->imag_part[k] = old->imag_part[0];
            fr->magnitude[k] = old->magnitude[0];
            fr->phase[k]     = old->phase[0];
        } else if (new_omega[k] >= old->omega[old->n - 1]) {
            size_t last = old->n - 1;
            fr->real_part[k] = old->real_part[last];
            fr->imag_part[k] = old->imag_part[last];
            fr->magnitude[k] = old->magnitude[last];
            fr->phase[k]     = old->phase[last];
        } else {
            /* Binary search for bracket */
            size_t lo = 0, hi = old->n - 1;
            while (hi - lo > 1) {
                size_t mid = (lo + hi) / 2;
                if (old->omega[mid] <= new_omega[k]) lo = mid;
                else hi = mid;
            }
            /* Interpolate linearly */
            double t = (new_omega[k] - old->omega[lo])
                     / (old->omega[hi] - old->omega[lo]);
            fr->real_part[k] = old->real_part[lo]
                             + t * (old->real_part[hi] - old->real_part[lo]);
            fr->imag_part[k] = old->imag_part[lo]
                             + t * (old->imag_part[hi] - old->imag_part[lo]);
            fr->magnitude[k] = old->magnitude[lo]
                             + t * (old->magnitude[hi] - old->magnitude[lo]);
            /* Phase interpolation requires unwrapping */
            double phase_diff = old->phase[hi] - old->phase[lo];
            if (phase_diff > M_PI) phase_diff -= 2.0 * M_PI;
            if (phase_diff < -M_PI) phase_diff += 2.0 * M_PI;
            fr->phase[k] = old->phase[lo] + t * phase_diff;
        }
    }
    return fr;
}
