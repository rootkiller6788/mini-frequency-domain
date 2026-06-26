/**
 * frequency_response.h — Frequency Response Computation and Utilities
 *
 * Provides transfer function evaluation over frequency grids, asymptotic
 * Bode magnitude computation, and utilities for manipulating frequency
 * response data arrays. This is the computational foundation upon which
 * all margin analysis is built.
 *
 * Key Capabilities:
 *   - Transfer function representation (pole-zero-gain and polynomial)
 *   - Frequency response evaluation G(jω) on logarithmic grids
 *   - Asymptotic Bode magnitude approximation
 *   - Frequency grid generation (log-spaced, linear-spaced)
 *   - Frequency response interpolation and resampling
 *   - Complex arithmetic utilities for response data
 *
 * Reference:
 *   - Ogata (2010), Ch.10 — Bode diagram fundamentals
 *   - Franklin et al. (2019), Ch.6 — Frequency response methods
 *   - Skogestad & Postlethwaite (2005), Ch.2 — Frequency-dependent analysis
 *   - Kuo & Golnaraghi (2017), Ch.8 — Frequency-domain analysis
 *
 * Course Mapping:
 *   - MIT 6.302: Frequency response computation
 *   - Stanford ENGR105: Bode plot construction
 *   - Berkeley ME132: Frequency response of dynamic systems
 *   - Caltech CDS 101: Complex frequency response
 *   - Cambridge 3F2: Frequency response methods
 *   - Tsinghua 自动控制原理: 频率特性计算
 *
 * Knowledge Levels:
 *   L1: Transfer function types, frequency response definition
 *   L3: Complex evaluation, logarithmic scaling
 *   L5: Frequency grid generation, interpolation
 */

#ifndef FREQUENCY_RESPONSE_H
#define FREQUENCY_RESPONSE_H

#include "gain_phase_margin.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L1: Transfer Function Representation (Pole-Zero-Gain Form)          */
/* ------------------------------------------------------------------ */

/**
 * struct TransferFunction — Rational transfer function in PZ form.
 *
 * G(s) = gain * Π(s - zeros[i]) / Π(s - poles[j])
 *
 * Both real and complex conjugate pairs supported via separate
 * real/imag arrays. All real-coefficient TFs must have poles/zeros
 * in conjugate pairs.
 *
 * The struct supports both proper (n_poles >= n_zeros) and
 * strictly proper (n_poles > n_zeros) forms. Improper TFs
 * (n_zeros > n_poles) are flagged but not rejected.
 */
typedef struct {
    double *poles_real;      /* Real parts of poles [n_poles] */
    double *poles_imag;      /* Imag parts of poles [n_poles] */
    int     n_poles;         /* Number of poles */
    int     poles_capacity;  /* Allocated capacity */

    double *zeros_real;      /* Real parts of zeros [n_zeros] */
    double *zeros_imag;      /* Imag parts of zeros [n_zeros] */
    int     n_zeros;         /* Number of zeros */
    int     zeros_capacity;  /* Allocated capacity */

    double  gain;            /* Overall gain factor */
    int     is_proper;       /* n_poles >= n_zeros */
    int     is_strictly_proper; /* n_poles > n_zeros */
    int     is_stable;       /* All poles have negative real part */
    int     is_minimum_phase;   /* All zeros have negative real part */

    /* Derived: effective time delay */
    double  delay;           /* Pure time delay τ in e^{-sτ} */
    int     has_delay;       /* 1 if pure delay component exists */
} TransferFunction;

/**
 * struct Polynomial — Real-coefficient polynomial.
 *
 * p(s) = coeffs[0] + coeffs[1]*s + ... + coeffs[degree]*s^{degree}
 *
 * Used as alternative TF representation (numerator/denominator form).
 */
typedef struct {
    double *coeffs;          /* Coefficients in ascending order */
    int     degree;          /* Highest power with non-zero coefficient */
    int     capacity;        /* Allocated size */
} Polynomial;

/* ------------------------------------------------------------------ */
/* L5: Frequency Grid Generation                                       */
/* ------------------------------------------------------------------ */

/**
 * enum GridSpacing — Frequency grid spacing strategy.
 */
typedef enum {
    GRID_LOGARITHMIC = 0,   /* Base-10 logarithmic: decades */
    GRID_LINEAR      = 1,   /* Uniform spacing in rad/s */
    GRID_OCTAVE      = 2,   /* Base-2 logarithmic: octaves */
    GRID_ADAPTIVE    = 3    /* Adaptive: dense near features */
} GridSpacing;

/**
 * generate_frequency_grid — Create a frequency grid for analysis.
 *
 * Generates n points between omega_min and omega_max with specified
 * spacing. Log-spaced grids are standard for Bode analysis because
 * they provide equal resolution per decade.
 *
 * For log spacing: ω[k] = ω_min * 10^{k * log₁₀(ω_max/ω_min) / (n-1)}
 *
 * @param omega_min   Minimum frequency (rad/s), must be > 0
 * @param omega_max   Maximum frequency (rad/s), must be > omega_min
 * @param n           Number of points
 * @param spacing     Grid spacing strategy
 * @return            Allocated frequency array (caller must free),
 *                    NULL on error
 *
 * Complexity: O(n)
 */
double *generate_frequency_grid(double omega_min, double omega_max,
                                int n, GridSpacing spacing);

/**
 * generate_frequency_grid_auto — Auto-select range covering all features.
 *
 * Analyzes pole/zero locations to determine suitable frequency range
 * that covers all break frequencies. Adds ±2 decades margin.
 *
 * @param tf          Transfer function
 * @param n           Number of points
 * @return            Allocated frequency array, NULL on error
 */
double *generate_frequency_grid_auto(const TransferFunction *tf, int n);

/* ------------------------------------------------------------------ */
/* L5: Frequency Response Evaluation                                   */
/* ------------------------------------------------------------------ */

/**
 * eval_frequency_response — Evaluate G(jω) on a frequency grid.
 *
 * For each frequency ω in the grid, computes:
 *   G(jω) = gain * Π(jω - z_k) / Π(jω - p_j)
 *
 * using complex arithmetic. Handles pure delays via:
 *   G(jω) = e^{-j·ω·τ} * (pole-zero rational part)
 *
 * @param tf          Transfer function
 * @param omega       Frequency grid [n]
 * @param n           Number of points
 * @return            Allocated FrequencyResponse, NULL on error
 *
 * Complexity: O(n · (n_poles + n_zeros))
 */
FrequencyResponse *eval_frequency_response(const TransferFunction *tf,
                                           const double *omega, int n);

/**
 * eval_freq_resp_single — Evaluate G(jω) at a single frequency.
 *
 * @param tf          Transfer function
 * @param omega       Frequency (rad/s)
 * @param real_out    Output: Re[G(jω)]
 * @param imag_out    Output: Im[G(jω)]
 * @param mag_out     Output: |G(jω)|
 * @param phase_out   Output: ∠G(jω) in radians
 * @return            0 on success, -1 on error
 */
int eval_freq_resp_single(const TransferFunction *tf, double omega,
                          double *real_out, double *imag_out,
                          double *mag_out, double *phase_out);

/**
 * eval_asymptotic_bode — Compute asymptotic Bode magnitude.
 *
 * The asymptotic (straight-line) approximation uses:
 *   - 0 dB/dec constant factor
 *   - +20 dB/dec for each zero
 *   - -20 dB/dec for each pole
 *   - ±20 dB/dec at each break frequency ω = |pole| or ω = |zero|
 *
 * This is a piecewise-linear approximation useful for initial design
 * and educational visualization. Does not include resonance correction.
 *
 * @param tf          Transfer function
 * @param omega       Frequency grid
 * @param n           Number of points
 * @return            Allocated magnitude array in dB (caller must free)
 *
 * Complexity: O(n · (n_poles + n_zeros))
 */
double *eval_asymptotic_bode(const TransferFunction *tf,
                             const double *omega, int n);

/**
 * eval_exact_bode_magnitude — Precise Bode magnitude with resonance.
 *
 * @param tf          Transfer function
 * @param omega       Frequency grid
 * @param n           Number of points
 * @return            Allocated magnitude array in dB
 */
double *eval_exact_bode_magnitude(const TransferFunction *tf,
                                  const double *omega, int n);

/* ------------------------------------------------------------------ */
/* L1: Transfer Function Construction                                  */
/* ------------------------------------------------------------------ */

/**
 * tf_alloc — Allocate a transfer function structure.
 *
 * @param max_poles   Initial capacity for poles
 * @param max_zeros   Initial capacity for zeros
 * @return            Allocated structure, NULL on failure
 */
TransferFunction *tf_alloc(int max_poles, int max_zeros);

/**
 * tf_free — Free transfer function memory.
 *
 * @param tf          Transfer function to free (NULL-safe)
 */
void tf_free(TransferFunction *tf);

/**
 * tf_add_pole — Add a pole at s = real + j·imag.
 *
 * For real-coefficient TFs, complex poles must be added in
 * conjugate pairs via tf_add_pole_pair.
 *
 * @param tf          Transfer function
 * @param real        Real part
 * @param imag        Imaginary part
 * @return            0 on success, -1 if capacity exceeded
 */
int tf_add_pole(TransferFunction *tf, double real, double imag);

/**
 * tf_add_zero — Add a zero at s = real + j·imag.
 *
 * @param tf          Transfer function
 * @param real        Real part
 * @param imag        Imaginary part
 * @return            0 on success, -1 if capacity exceeded
 */
int tf_add_zero(TransferFunction *tf, double real, double imag);

/**
 * tf_add_conjugate_pair — Add complex conjugate pole or zero pair.
 *
 * @param tf          Transfer function
 * @param real        Real part (σ)
 * @param imag_abs    |ω| (imaginary part magnitude)
 * @param is_pole     1 for poles, 0 for zeros
 * @return            0 on success, -1 on capacity
 */
int tf_add_conjugate_pair(TransferFunction *tf, double real, double imag_abs,
                          int is_pole);

/**
 * tf_set_gain — Set overall gain factor.
 */
void tf_set_gain(TransferFunction *tf, double gain);

/**
 * tf_set_delay — Set pure time delay τ.
 */
void tf_set_delay(TransferFunction *tf, double delay);

/**
 * tf_create_first_order — Create 1st-order TF: K/(τs + 1).
 *
 * G(s) = K / (τs + 1), pole at s = -1/τ
 *
 * @param K           DC gain
 * @param tau         Time constant (seconds)
 * @return            Allocated TF
 */
TransferFunction *tf_create_first_order(double K, double tau);

/**
 * tf_create_second_order — Create 2nd-order TF: K·ωₙ²/(s² + 2ζωₙs + ωₙ²).
 *
 * @param K           DC gain
 * @param omega_n     Natural frequency (rad/s)
 * @param zeta        Damping ratio
 * @return            Allocated TF
 */
TransferFunction *tf_create_second_order(double K, double omega_n, double zeta);

/**
 * tf_create_integrator — Create pure integrator: 1/s.
 *
 * @return            Allocated TF
 */
TransferFunction *tf_create_integrator(void);

/**
 * tf_create_lead — Create lead compensator: K·(αTs+1)/(Ts+1), α>1.
 *
 * @param K           Overall gain
 * @param alpha       Lead ratio (> 1 for phase lead)
 * @param T           Time constant
 * @return            Allocated TF
 */
TransferFunction *tf_create_lead(double K, double alpha, double T);

/**
 * tf_create_lag — Create lag compensator: K·(Ts+1)/(βTs+1), β>1.
 *
 * @param K           Overall gain
 * @param beta        Lag ratio (> 1 for phase lag)
 * @param T           Time constant
 * @return            Allocated TF
 */
TransferFunction *tf_create_lag(double K, double beta, double T);

/**
 * tf_create_pade_delay — Padé approximation of pure delay e^{-τs}.
 *
 * Uses 1st-order Padé: e^{-τs} ≈ (1 - τs/2) / (1 + τs/2)
 *
 * @param tau         Time delay (seconds)
 * @return            Allocated TF
 */
TransferFunction *tf_create_pade_delay(double tau);

/* ------------------------------------------------------------------ */
/* L1: Polynomial Operations                                           */
/* ------------------------------------------------------------------ */

/**
 * poly_alloc — Allocate polynomial of given capacity.
 */
Polynomial *poly_alloc(int capacity);

/**
 * poly_free — Free polynomial.
 */
void poly_free(Polynomial *p);

/**
 * poly_eval — Evaluate polynomial p(s) at s = x.
 *
 * Uses Horner's method for numerical stability.
 *
 * p(x) = coeffs[0] + coeffs[1]·x + ... + coeffs[degree]·x^{degree}
 *
 * @return            p(x)
 */
double poly_eval(const Polynomial *p, double x);

/**
 * poly_eval_complex — Evaluate polynomial at complex s = real + j·imag.
 *
 * @param real_out    Output: Re[p(s)]
 * @param imag_out    Output: Im[p(s)]
 */
void poly_eval_complex(const Polynomial *p, double real, double imag,
                       double *real_out, double *imag_out);

/**
 * poly_derivative — Compute derivative polynomial p'(s).
 *
 * @return            Allocated derivative polynomial
 */
Polynomial *poly_derivative(const Polynomial *p);

/**
 * poly_add — Add two polynomials.
 */
Polynomial *poly_add(const Polynomial *a, const Polynomial *b);

/**
 * poly_multiply — Multiply two polynomials.
 */
Polynomial *poly_multiply(const Polynomial *a, const Polynomial *b);

/**
 * tf_to_poly_ratio — Convert PZ-gain TF to numerator/denominator polynomials.
 *
 * @param num_out     Output numerator polynomial
 * @param den_out     Output denominator polynomial
 * @return            0 on success
 */
int tf_to_poly_ratio(const TransferFunction *tf,
                     Polynomial *num_out, Polynomial *den_out);

/* ------------------------------------------------------------------ */
/* L5: Frequency Response Manipulation                                 */
/* ------------------------------------------------------------------ */

/**
 * freq_response_resample — Resample frequency response to new grid.
 *
 * Uses linear interpolation in log-magnitude and unwrapped phase.
 *
 * @param old         Original response
 * @param new_omega   New frequency grid
 * @param n_new       Number of new points
 * @return            New allocated FrequencyResponse
 */
FrequencyResponse *freq_response_resample(const FrequencyResponse *old,
                                          const double *new_omega, int n_new);

/**
 * freq_response_series — Series connection: G = G1 · G2.
 *
 * For each ω: |G| = |G1|·|G2|, ∠G = ∠G1 + ∠G2
 *
 * @param G1, G2      Input responses (must share same ω grid)
 * @return            Allocated combined response
 */
FrequencyResponse *freq_response_series(const FrequencyResponse *G1,
                                        const FrequencyResponse *G2);

/**
 * freq_response_feedback — Closed-loop: T = G/(1+G·H).
 *
 * @param G           Forward path
 * @param H           Feedback path (may be NULL for unity feedback)
 * @param is_positive 1 for positive feedback, 0 for negative
 * @return            Allocated closed-loop response
 */
FrequencyResponse *freq_response_feedback(const FrequencyResponse *G,
                                          const FrequencyResponse *H,
                                          int is_positive);

/**
 * freq_response_sensitivity — S = 1/(1+L), T = L/(1+L).
 *
 * @param L           Loop transfer L(jω) = G(jω)·C(jω)
 * @param S_out       Output sensitivity
 * @param T_out       Output complementary sensitivity
 * @return            0 on success, -1 on error
 */
int freq_response_sensitivity(const FrequencyResponse *L,
                              FrequencyResponse *S_out,
                              FrequencyResponse *T_out);

/**
 * freq_response_clone — Deep copy a frequency response.
 */
FrequencyResponse *freq_response_clone(const FrequencyResponse *src);

/**
 * freq_response_trim — Trim to sub-range [omega_min, omega_max].
 *
 * @param fr          Input response
 * @param omega_min   Lower bound
 * @param omega_max   Upper bound
 * @return            New allocated trimmed response
 */
FrequencyResponse *freq_response_trim(const FrequencyResponse *fr,
                                      double omega_min, double omega_max);

#ifdef __cplusplus
}
#endif

#endif /* FREQUENCY_RESPONSE_H */
