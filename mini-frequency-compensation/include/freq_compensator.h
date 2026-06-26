/**
 * freq_compensator.h - Frequency Domain Compensator Core Types
 *
 * Defines the fundamental data structures for frequency-domain
 * compensator design. A compensator C(s) is a transfer function
 * inserted in series with the plant G(s) to modify the loop
 * transfer function L(s) = G(s)C(s) such that closed-loop
 * specifications (stability margins, bandwidth, steady-state
 * error) are satisfied.
 *
 * Compensator Taxonomy (L1):
 *   Lead:     C(s) = K * (Ts+1) / (alpha*T*s+1),  alpha < 1
 *   Lag:      C(s) = K * (Ts+1) / (beta*T*s+1),   beta > 1
 *   Lead-Lag: C(s) = K * (T1*s+1)(T2*s+1) / ((alpha*T1*s+1)(beta*T2*s+1))
 *   PID-Freq: C(s) = Kp + Ki/s + Kd*s  (frequency-domain interpretation)
 *   Notch:    C(s) = K * (s^2 + 2*z1*wn*s + wn^2) / (s^2 + 2*z2*wn*s + wn^2)
 *
 * Design Objectives (L2):
 *   1. Phase margin improvement (lead compensator)
 *   2. Steady-state error reduction (lag compensator)
 *   3. Combined PM + SSE (lead-lag compensator)
 *   4. Disturbance rejection at specific frequency (notch)
 *
 * Reference:
 *   - Ogata (2010), Modern Control Engineering, Ch.9
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6
 *   - Astrom & Murray (2008), Feedback Systems, Ch.11
 *   - Nise (2015), Control Systems Engineering, Ch.11
 *   - Bode (1945), Network Analysis and Feedback Amplifier Design, Ch.18
 *
 * Course Mapping:
 *   - MIT 6.302: Compensator design via frequency response
 *   - Stanford ENGR105: Lead/lag compensation
 *   - Cambridge 3F2: Classical compensators
 *   - ETH 151-0591: Frequency-domain controller design
 *   - Berkeley ME132: Compensation techniques
 *   - Caltech CDS 110: Feedback compensator design
 */
#ifndef FREQ_COMPENSATOR_H
#define FREQ_COMPENSATOR_H

#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Compensator Type Enumeration ─────────────────────── */
typedef enum {
    COMPENSATOR_NONE     = 0,
    COMPENSATOR_LEAD     = 1,
    COMPENSATOR_LAG      = 2,
    COMPENSATOR_LEAD_LAG = 3,
    COMPENSATOR_PID_FREQ = 4,
    COMPENSATOR_NOTCH    = 5,
    COMPENSATOR_GENERIC  = 6
} CompensatorType;

/* ─── Complex Number for Frequency Response ────────────── */
typedef struct {
    double real;
    double imag;
} ComplexNum;

/* ─── Polynomial Representation ────────────────────────── */
typedef struct {
    int     degree;
    int     capacity;
    double *coeffs;  /* coeffs[0] = constant term, coeffs[degree] = highest */
} Polynomial;

/* ─── Transfer Function in Pole-Zero Form ──────────────── */
typedef struct {
    int     n_poles;
    int     n_zeros;
    double *poles_real;
    double *poles_imag;
    double *zeros_real;
    double *zeros_imag;
    double  gain;
    /* computed properties */
    int     is_stable;
    int     is_minimum_phase;
    int     is_strictly_proper;
    /* polynomial form (lazy evaluation) */
    int         poly_form_valid;
    Polynomial *num;
    Polynomial *den;
} TransferFunction;

/* ─── Frequency Response Data ──────────────────────────── */
typedef struct {
    size_t  n;
    double *omega;
    double *magnitude;
    double *phase;
    double *real_part;
    double *imag_part;
} FrequencyResponse;

/* ─── Bode Plot Data ───────────────────────────────────── */
typedef struct {
    size_t  n_freqs;
    double *omega;        /* rad/s */
    double *mag_db;       /* dB */
    double *phase_deg;    /* degrees */
    double  crossover_freq;
    double  phase_margin;
    double  gain_margin;
    double  gm_freq;      /* frequency where phase = -180 deg */
} BodeData;

/* ─── Compensator Specification ────────────────────────── */
typedef struct {
    CompensatorType type;
    /* Common parameters */
    double K;           /* DC gain */
    /* Lead parameters */
    double alpha;       /* 0 < alpha < 1, pole/zero ratio */
    double T_lead;      /* time constant */
    double phi_max;     /* maximum phase lead (rad) */
    /* Lag parameters */
    double beta;        /* beta > 1, zero/pole ratio */
    double T_lag;       /* time constant */
    /* Lead-Lag parameters */
    double T1;          /* lead time constant */
    double T2;          /* lag time constant */
    /* PID parameters */
    double Kp, Ki, Kd;
    /* Notch parameters */
    double wn_notch;    /* notch frequency */
    double zeta_num;    /* numerator damping */
    double zeta_den;    /* denominator damping */
} CompensatorSpec;

/* ─── Design Requirements ──────────────────────────────── */
typedef struct {
    /* Stability margins */
    double phase_margin_target;    /* rad */
    double gain_margin_target;     /* dB */
    /* Bandwidth */
    double crossover_target;       /* rad/s */
    double bandwidth_target;       /* rad/s */
    /* Steady-state */
    double dc_gain_min;            /* minimum |C(0)| */
    double ess_max;                /* max steady-state error for unit step */
    /* Frequency shaping */
    double lf_gain_min;            /* low-frequency gain floor (dB) */
    double hf_rolloff_min;         /* high-frequency rolloff (dB/dec) */
    double hf_gain_max;            /* high-frequency gain ceiling (dB) */
    /* Constraints */
    double alpha_min;              /* lead: minimum alpha (physical limit) */
    double beta_max;               /* lag: maximum beta (physical limit) */
    int    require_integrator;     /* need integrator (type >= 1) */
    double max_controller_gain;    /* for implementation */
} CompensatorRequirements;

/* ─── Design Result ────────────────────────────────────── */
typedef struct {
    CompensatorSpec    spec;
    CompensatorType    type;
    TransferFunction  *tf;         /* resulting compensator TF */
    TransferFunction  *plant;      /* plant used for design */
    TransferFunction  *loop;       /* L(s) = G(s)C(s) */
    FrequencyResponse *L_fresp;    /* loop frequency response */
    FrequencyResponse *C_fresp;    /* compensator frequency response */
    BodeData           bode_data;
    /* Achieved metrics */
    double achieved_pm;            /* rad */
    double achieved_gm;            /* dB */
    double achieved_crossover;     /* rad/s */
    double achieved_bandwidth;     /* rad/s */
    double achieved_dc_gain;
    double design_score;           /* 0-1 overall quality metric */
    int    converged;
    int    iterations;
} CompensatorResult;

/* ─── Core API ─────────────────────────────────────────── */

/* Transfer function creation and management */
TransferFunction *tf_create_empty(void);
TransferFunction *tf_create_from_pz(double *poles_real, double *poles_imag,
                                     int n_poles, double *zeros_real,
                                     double *zeros_imag, int n_zeros, double gain);
TransferFunction *tf_create_integrator(double gain);
TransferFunction *tf_create_first_order(double gain, double time_const);
TransferFunction *tf_create_second_order(double gain, double omega_n, double zeta);
TransferFunction *tf_create_gain(double K);
TransferFunction *tf_create_lead(double alpha, double T, double K);
TransferFunction *tf_create_lag(double beta, double T, double K);
TransferFunction *tf_create_lead_lag(double alpha, double T1,
                                      double beta, double T2, double K);
TransferFunction *tf_create_pid_freq(double Kp, double Ki, double Kd);
TransferFunction *tf_create_notch(double wn, double zeta_num,
                                   double zeta_den, double K);
void tf_free(TransferFunction *tf);
TransferFunction *tf_copy(const TransferFunction *tf);
TransferFunction *tf_series(const TransferFunction *a, const TransferFunction *b);
TransferFunction *tf_parallel(const TransferFunction *a, const TransferFunction *b);
TransferFunction *tf_feedback(const TransferFunction *G, const TransferFunction *H);
int tf_analyze_properties(TransferFunction *tf);
int tf_compute_poly_form(TransferFunction *tf);

/* Frequency response evaluation */
double tf_eval_magnitude(const TransferFunction *tf, double omega);
double tf_eval_phase(const TransferFunction *tf, double omega);
double complex tf_eval_complex(const TransferFunction *tf, double omega);
int tf_frequency_response(const TransferFunction *tf, const double *omegas,
                           size_t n, FrequencyResponse *fresp);

/* Compensator specification creation */
CompensatorSpec compensator_spec_lead(double alpha, double T, double K);
CompensatorSpec compensator_spec_lag(double beta, double T, double K);
CompensatorSpec compensator_spec_lead_lag(double alpha, double T1,
                                           double beta, double T2, double K);
CompensatorSpec compensator_spec_pid(double Kp, double Ki, double Kd);
CompensatorSpec compensator_spec_notch(double wn, double zeta_num,
                                        double zeta_den, double K);

/* Result management */
CompensatorResult *compensator_result_create(void);
void compensator_result_free(CompensatorResult *r);
void compensator_result_print(const CompensatorResult *r);

/* Requirements management */
CompensatorRequirements *compensator_requirements_create(void);
void compensator_requirements_free(CompensatorRequirements *req);
void compensator_requirements_set_defaults(CompensatorRequirements *req);

/* Frequency response utilities */
FrequencyResponse *freqresp_alloc(size_t n);
void freqresp_free(FrequencyResponse *fr);
int freqresp_compute_loop(const TransferFunction *plant,
                           const TransferFunction *controller,
                           const double *omegas, size_t n,
                           FrequencyResponse *L_fresp);
void freqresp_to_mag_phase_arrays(const FrequencyResponse *fr,
                                   double *mag, double *phase);

/* Bode data management */
BodeData *bode_data_create(size_t n_freqs);
void bode_data_free(BodeData *bd);
int bode_data_compute(BodeData *bd, const FrequencyResponse *fr);
int bode_data_find_margins(BodeData *bd);
void bode_data_print(const BodeData *bd);

/* Polynomial utilities */
Polynomial *poly_create(int degree);
Polynomial *poly_create_from_array(const double *coeffs, int degree);
void poly_free(Polynomial *p);
Polynomial *poly_scale(const Polynomial *p, double factor);
Polynomial *poly_multiply(const Polynomial *a, const Polynomial *b);
Polynomial *poly_add(const Polynomial *a, const Polynomial *b);
double poly_eval(const Polynomial *p, double x);
void poly_print(const Polynomial *p, const char *var);

/* Utility functions */
void tf_print(const TransferFunction *tf);
void tf_print_bode_summary(const FrequencyResponse *fresp);
double rad2deg(double rad);
double deg2rad(double deg);
double db2lin(double db);
double lin2db(double lin);

/* Log-space frequency vector */
void generate_log_space(double *omegas, size_t n, double w_min, double w_max);

#ifdef __cplusplus
}
#endif
#endif /* FREQ_COMPENSATOR_H */
