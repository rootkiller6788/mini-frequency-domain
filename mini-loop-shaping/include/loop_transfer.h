/**
 * loop_transfer.h — Loop Transfer Function Representation
 *
 * Provides rational transfer function representation via pole-zero-gain
 * form and polynomial coefficient form. Includes lead/lag compensator
 * design functions that are the core building blocks of loop shaping.
 *
 * A transfer function G(s) is represented as:
 *   G(s) = k * (s - z_1)(s - z_2)...(s - z_m) / ((s - p_1)(s - p_2)...(s - p_n))
 *
 * Complex poles/zeros must appear in conjugate pairs for real-coefficient TFs.
 *
 * Reference:
 *   - Ogata "Modern Control Engineering" (2010), Ch.6
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.5-6
 *   - Astrom & Murray (2008), Ch.8-9
 *   - Nise (2019), Ch.10
 *
 * Course Mapping:
 *   - MIT 6.302: Transfer function algebra
 *   - Stanford ENGR105: Compensator design
 *   - Berkeley ME132: Lead/lag compensators
 *   - Caltech CDS 110: Frequency-domain compensator design
 *   - Cambridge 3F2: Classical compensator design
 *
 * Knowledge Levels:
 *   L1: Transfer function types, pole-zero representation
 *   L3: Polynomial algebra, complex evaluation
 *   L5: Lead/lag compensator design algorithms
 */

#ifndef LOOP_TRANSFER_H
#define LOOP_TRANSFER_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L1: Polynomial Representation                                       */
/* ------------------------------------------------------------------ */

/**
 * struct Polynomial — Real-coefficient polynomial.
 *
 * p(s) = c[0] + c[1]*s + c[2]*s^2 + ... + c[n-1]*s^{n-1}
 * degree = n-1, where c[n-1] != 0 (or n=1 for constant).
 */
typedef struct {
    double *coeffs;
    int     degree;
    int     capacity;
} Polynomial;

/* ------------------------------------------------------------------ */
/* L1: Transfer Function Types                                         */
/* ------------------------------------------------------------------ */

/**
 * struct TransferFunction — Rational transfer function.
 *
 * G(s) = k * prod(s - zeros[i]) / prod(s - poles[j])
 *
 * Representation options:
 *   pz_form:  pole-zero-gain (primary, always available)
 *   tf_form:  numerator/denominator polynomial (derived)
 */
typedef struct {
    /* Pole-zero-gain form */
    double *poles_real;
    double *poles_imag;
    int     n_poles;
    double *zeros_real;
    double *zeros_imag;
    int     n_zeros;
    double  gain;

    /* Polynomial coefficient form (cached, computed on demand) */
    Polynomial *num;
    Polynomial *den;
    int         poly_form_valid;

    /* Metadata */
    int     is_strictly_proper;  /* n_poles > n_zeros */
    int     is_minimum_phase;    /* no RHP zeros */
    int     is_stable;           /* all poles have Re < 0 */
} TransferFunction;

/**
 * struct FrequencyResponse — Bode data for a transfer function.
 *
 * Stores magnitude and phase at discrete frequency points.
 * Magnitude is absolute (not dB). Phase is in radians.
 */
typedef struct {
    double *omega;
    double *magnitude;
    double *phase;
    double *real_part;
    double *imag_part;
    size_t  n;
} FrequencyResponse;

/* ------------------------------------------------------------------ */
/* L5: Lead/Lag Compensator Types                                      */
/* ------------------------------------------------------------------ */

/**
 * struct LeadCompensator — Phase-lead compensator.
 *
 * C_lead(s) = K_c * (T*s + 1) / (alpha*T*s + 1),  alpha < 1
 *           = K_c/alpha * (s + 1/T) / (s + 1/(alpha*T))
 *
 * Maximum phase lead phi_max occurs at omega_m = 1/(T*sqrt(alpha)):
 *   sin(phi_max) = (1 - alpha) / (1 + alpha)
 *   alpha = (1 - sin(phi_max)) / (1 + sin(phi_max))
 *
 * The lead compensator adds phase near the crossover frequency
 * to improve phase margin. The gain K_c adjusts crossover.
 */
typedef struct {
    double K_c;
    double T;
    double alpha;
    double phi_max_deg;
    double omega_m;
} LeadCompensator;

/**
 * struct LagCompensator — Phase-lag compensator.
 *
 * C_lag(s) = K_c * (T*s + 1) / (beta*T*s + 1),  beta > 1
 *          = K_c/beta * (s + 1/T) / (s + 1/(beta*T))
 *
 * The lag compensator increases low-frequency gain (improves
 * steady-state error) while keeping high-frequency gain near K_c/beta,
 * so phase margin is minimally affected near crossover.
 */
typedef struct {
    double K_c;
    double T;
    double beta;
    double low_freq_gain_boost;
} LagCompensator;

/**
 * struct LeadLagCompensator — Combined lead-lag compensator.
 *
 * C(s) = K_c * (T_lead*s + 1)/(alpha*T_lead*s + 1)
 *             * (T_lag*s + 1)/(beta*T_lag*s + 1)
 *
 * Lead part:  improves phase margin (alpha < 1)
 * Lag part:   improves low-frequency gain (beta > 1)
 */
typedef struct {
    double K_c;
    LeadCompensator lead;
    LagCompensator  lag;
} LeadLagCompensator;

/* ------------------------------------------------------------------ */
/* L3: Polynomial Operations                                           */
/* ------------------------------------------------------------------ */

Polynomial *poly_create(int degree);
Polynomial *poly_create_from_array(const double *coeffs, int degree);
void poly_free(Polynomial *p);
void poly_set_coeff(Polynomial *p, int index, double value);
double poly_get_coeff(const Polynomial *p, int index);
double poly_eval(const Polynomial *p, double x);
double poly_eval_derivative(const Polynomial *p, double x);
Polynomial *poly_add(const Polynomial *a, const Polynomial *b);
Polynomial *poly_multiply(const Polynomial *a, const Polynomial *b);
Polynomial *poly_scale(const Polynomial *p, double factor);
int poly_effective_degree(const Polynomial *p);
void poly_print(const Polynomial *p, const char *varname);
int poly_find_real_roots(const Polynomial *p, double *roots, int max_roots);

/* ------------------------------------------------------------------ */
/* L1/L3: Transfer Function Operations                                 */
/* ------------------------------------------------------------------ */

TransferFunction *tf_create_empty(void);
TransferFunction *tf_create_from_pz(double *poles_real, double *poles_imag,
                                     int n_poles, double *zeros_real,
                                     double *zeros_imag, int n_zeros,
                                     double gain);
TransferFunction *tf_create_integrator(double gain);
TransferFunction *tf_create_first_order(double gain, double time_const);
TransferFunction *tf_create_second_order(double gain, double omega_n,
                                          double zeta);
void tf_free(TransferFunction *tf);
int tf_compute_poly_form(TransferFunction *tf);
int tf_analyze_properties(TransferFunction *tf);
double tf_eval_magnitude(const TransferFunction *tf, double omega);
double tf_eval_phase(const TransferFunction *tf, double omega);
int tf_frequency_response(const TransferFunction *tf,
                           const double *omegas, size_t n,
                           FrequencyResponse *fresp);
TransferFunction *tf_series(const TransferFunction *a,
                             const TransferFunction *b);
TransferFunction *tf_feedback(const TransferFunction *G,
                               const TransferFunction *H);
TransferFunction *tf_parallel(const TransferFunction *a,
                               const TransferFunction *b);
TransferFunction *tf_copy(const TransferFunction *tf);
void tf_print(const TransferFunction *tf);
void tf_print_bode_summary(const FrequencyResponse *fresp);

/* ------------------------------------------------------------------ */
/* L5: Compensator Design for Loop Shaping                             */
/* ------------------------------------------------------------------ */

LeadCompensator lead_design(double phi_max_deg, double omega_target);
LagCompensator  lag_design(double low_freq_boost, double omega_corner);
LeadLagCompensator lead_lag_design(double phi_max_deg, double omega_target,
                                    double low_freq_boost, double omega_corner);
TransferFunction *lead_to_tf(const LeadCompensator *lead);
TransferFunction *lag_to_tf(const LagCompensator *lag);
TransferFunction *lead_lag_to_tf(const LeadLagCompensator *ll);
void lead_print(const LeadCompensator *lead);
void lag_print(const LagCompensator *lag);
void lead_lag_print(const LeadLagCompensator *ll);

/* Compute phase contributed by lead at frequency omega */
double lead_phase_at(const LeadCompensator *lead, double omega);

/* Compute approximate gain contributed by lag at frequency omega */
double lag_gain_at(const LagCompensator *lag, double omega);

/* ------------------------------------------------------------------ */
/* L5: Frequency Response Utilities                                    */
/* ------------------------------------------------------------------ */

FrequencyResponse *freqresp_alloc(size_t n);
void freqresp_free(FrequencyResponse *fresp);
int freqresp_compute_loop(const TransferFunction *plant,
                           const TransferFunction *controller,
                           const double *omegas, size_t n,
                           FrequencyResponse *L_fresp);

void freqresp_to_mag_phase_arrays(const FrequencyResponse *fresp,
                                   double *mag, double *phase);

#ifdef __cplusplus
}
#endif

#endif /* LOOP_TRANSFER_H */
