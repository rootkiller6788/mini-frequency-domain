/**
 * @file nyquist_core.h
 * @brief Nyquist Criterion - Core Definitions and Data Structures
 *
 * The Nyquist stability criterion, developed by Harry Nyquist in 1932 at Bell
 * Labs, is a frequency-domain method for determining closed-loop stability
 * from the open-loop frequency response. It is the most general stability
 * criterion in classical control: it applies to systems with time delays,
 * non-minimum-phase zeros, and unstable open-loop poles -- all cases where
 * Routh-Hurwitz and root locus may fail.
 *
 * The criterion: N = Z - P
 *   N = net number of clockwise encirclements of the critical point -1 + j0
 *       by the Nyquist plot of L(s) = G(s)H(s)
 *   Z = number of closed-loop poles in the right half-plane
 *   P = number of open-loop poles in the right half-plane
 *
 * A closed-loop system is stable iff Z = 0, i.e., N = -P.
 *
 * Reference:
 *   Nyquist, H. (1932). "Regeneration Theory." Bell System Tech. J., 11(1).
 *   Bode, H.W. (1945). "Network Analysis and Feedback Amplifier Design."
 *   Ogata, K. (2010). "Modern Control Engineering", 5th ed., Ch. 8.
 *   Astrom, K.J. & Murray, R.M. (2021). "Feedback Systems", 2nd ed., Ch. 10.
 *   Franklin, G.F., Powell, J.D. & Emami-Naeini, A. (2019). Ch. 6.
 *
 * MIT 6.302 - Feedback Systems: Nyquist Criterion
 * Stanford ENGR105 - Feedback Control Design
 * Caltech CDS 110 - Introduction to Control Systems
 * Cambridge 3F2 - Systems & Control
 */

#ifndef NYQUIST_CORE_H
#define NYQUIST_CORE_H

#include <complex.h>
#include <stddef.h>
#include <stdbool.h>
#include <stdio.h>
#ifndef _USE_MATH_DEFINES
#define _USE_MATH_DEFINES
#endif
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1 - Fundamental Constants
 * ========================================================================= */

#define NYQ_MAX_POLES          64
#define NYQ_MAX_ZEROS          64
#define NYQ_MAX_CONTOUR_PTS    4096
#define NYQ_MAX_PLOT_PTS       8192
#define NYQ_MAX_CROSSINGS      32
#define NYQ_WMIN_DEFAULT       1e-3
#define NYQ_WMAX_DEFAULT       1e4
#define NYQ_NUM_PTS_DEFAULT    2048
#define NYQ_CRITICAL_POINT_RE  (-1.0)
#define NYQ_CRITICAL_POINT_IM  ( 0.0)

/* =========================================================================
 * L1 - Portable Complex Number Type
 * ========================================================================= */

typedef struct {
    double re;
    double im;
} nyq_complex_t;

#define NYQ_CMPLX(r,i)  ((nyq_complex_t){(r),(i)})
#define NYQ_CABS(c)     sqrt((c).re*(c).re + (c).im*(c).im)
#define NYQ_CARG(c)     atan2((c).im, (c).re)

/* =========================================================================
 * L1 - Pole / Zero / System Representation
 * ========================================================================= */

typedef struct {
    nyq_complex_t  location;
    int            multiplicity;
    bool           is_pole;
} nyq_pole_zero_t;

typedef struct {
    double          gain;
    int             num_poles;
    int             num_zeros;
    nyq_pole_zero_t poles[NYQ_MAX_POLES];
    nyq_pole_zero_t zeros[NYQ_MAX_ZEROS];
    double          time_delay;
    bool            has_delay;
} nyq_system_t;

typedef struct {
    nyq_system_t    loop_gain;
    bool            negative_fb;
} nyq_closed_loop_t;

typedef enum {
    NYQ_CONTOUR_STANDARD = 0,
    NYQ_CONTOUR_RHP      = 1,
    NYQ_CONTOUR_CUSTOM   = 2
} nyq_contour_type_t;

typedef struct {
    nyq_complex_t  s;
    double         ds;
    int            segment;
} nyq_contour_point_t;

typedef struct {
    nyq_contour_type_t  type;
    int                 num_points;
    nyq_contour_point_t points[NYQ_MAX_CONTOUR_PTS];
    double              indent_radius;
    bool                has_indent;
    int                 num_indents;
    double              indent_locs[16];
} nyq_contour_t;

typedef struct {
    nyq_complex_t  L_re_im;
    double         omega;
    double         magnitude_dB;
    double         phase_deg;
    int            contour_idx;
} nyq_plot_point_t;

typedef struct {
    nyq_system_t      system;
    nyq_contour_t     contour;
    int               num_points;
    nyq_plot_point_t  points[NYQ_MAX_PLOT_PTS];
    int               num_real_crossings;
    struct {
        double  omega;
        double  real_value;
        bool    left_to_right;
    } real_crossings[NYQ_MAX_CROSSINGS];
    int               num_gain_crossings;
    double            gain_crossing_freqs[NYQ_MAX_CROSSINGS];
    int               num_phase_crossings;
    double            phase_crossing_freqs[NYQ_MAX_CROSSINGS];
    bool              is_computed;
    double            w_min;
    double            w_max;
} nyq_plot_t;

typedef struct {
    int     N;
    int     Z;
    int     P;
    bool    is_stable;
    int     clockwise_enc;
    int     counterclock_enc;
} nyq_stability_result_t;

typedef struct {
    double  gain_margin_dB;
    double  gain_margin_linear;
    double  phase_margin_deg;
    double  phase_margin_rad;
    double  phase_crossover_freq;
    double  gain_crossover_freq;
    double  modulus_margin;
    double  vector_margin;
    double  delay_margin;
    double  sensitivity_peak;
    bool    margins_valid;
} nyq_margins_t;

typedef enum {
    NYQ_SEG_POS_JW_AXIS       = 0,
    NYQ_SEG_INF_SEMICIRCLE    = 1,
    NYQ_SEG_NEG_JW_AXIS       = 2,
    NYQ_SEG_INDENT_POS        = 3,
    NYQ_SEG_INDENT_NEG        = 4,
    NYQ_SEG_ORIGIN_INDENT     = 5
} nyq_contour_segment_t;

/* L1 System Lifecycle */
void nyq_system_init(nyq_system_t *sys);
void nyq_system_clear(nyq_system_t *sys);
int  nyq_system_add_pole(nyq_system_t *sys, nyq_complex_t loc, int multiplicity);
int  nyq_system_add_zero(nyq_system_t *sys, nyq_complex_t loc, int multiplicity);
void nyq_system_set_gain(nyq_system_t *sys, double K);
void nyq_system_set_delay(nyq_system_t *sys, double tau);
int  nyq_system_validate(const nyq_system_t *sys);
void nyq_system_print(const nyq_system_t *sys, FILE *fp);
int  nyq_system_copy(nyq_system_t *dst, const nyq_system_t *src);
int  nyq_count_rhp_poles(const nyq_system_t *sys);
int  nyq_count_jw_poles(const nyq_system_t *sys, double *jw_values, int max_jw);
int  nyq_count_origin_poles(const nyq_system_t *sys);

/* L6 Canonical System Factories */
void nyq_system_second_order(nyq_system_t *sys, double zeta, double wn);
void nyq_system_type1_second_order(nyq_system_t *sys, double zeta, double wn);
void nyq_system_third_order(nyq_system_t *sys, double p1, double p2, double p3);
void nyq_system_nonminimum_phase(nyq_system_t *sys, double zero_rhp,
                                  double pole1, double pole2);
void nyq_system_foptd(nyq_system_t *sys, double K, double T, double tau);
void nyq_system_type1_servo(nyq_system_t *sys, double K, double T);
void nyq_system_conditionally_stable(nyq_system_t *sys, double K);

/* L2 Complex Arithmetic */
nyq_complex_t nyq_complex_add(nyq_complex_t a, nyq_complex_t b);
nyq_complex_t nyq_complex_sub(nyq_complex_t a, nyq_complex_t b);
nyq_complex_t nyq_complex_mul(nyq_complex_t a, nyq_complex_t b);
nyq_complex_t nyq_complex_div(nyq_complex_t a, nyq_complex_t b);
nyq_complex_t nyq_complex_neg(nyq_complex_t a);
nyq_complex_t nyq_complex_conj(nyq_complex_t a);
nyq_complex_t nyq_complex_inv(nyq_complex_t a);
double        nyq_complex_abs(nyq_complex_t c);
double        nyq_complex_arg(nyq_complex_t c);
nyq_complex_t nyq_complex_exp(nyq_complex_t c);
nyq_complex_t nyq_complex_log(nyq_complex_t c);
nyq_complex_t nyq_complex_pow_real(nyq_complex_t c, double power);
nyq_complex_t nyq_complex_from_polar(double r, double theta);

/* L3 Transfer Function Evaluation */
nyq_complex_t nyq_evaluate_L(const nyq_system_t *sys, nyq_complex_t s);
nyq_complex_t nyq_evaluate_closed_loop(const nyq_system_t *sys, nyq_complex_t s);
nyq_complex_t nyq_evaluate_sensitivity(const nyq_system_t *sys, nyq_complex_t s);
nyq_complex_t nyq_evaluate_complementary_sensitivity(const nyq_system_t *sys,
                                                      nyq_complex_t s);
nyq_complex_t nyq_evaluate_characteristic(const nyq_system_t *sys, nyq_complex_t s);
double        nyq_return_difference(const nyq_system_t *sys, nyq_complex_t s);

/* L3 Frequency Response */
void          nyq_frequency_response(const nyq_system_t *sys, double omega,
                                      double *mag_out, double *phase_deg_out);
nyq_complex_t nyq_freqresp_complex(const nyq_system_t *sys, double omega);

/* L5 Nyquist Contour Construction */
int  nyq_contour_create_standard(nyq_contour_t *contour,
                                  double w_min, double w_max, int num_pts,
                                  double indent_radius);
int  nyq_contour_create_rhp_region(nyq_contour_t *contour,
                                    double sigma_max, double w_max, int num_pts);
int  nyq_contour_create_custom(nyq_contour_t *contour,
                                const nyq_complex_t *s_points, int num_pts);
void nyq_contour_free(nyq_contour_t *contour);
int  nyq_contour_copy(nyq_contour_t *dst, const nyq_contour_t *src);

/* L5 Nyquist Plot Construction */
void   nyq_plot_init(nyq_plot_t *plot, const nyq_system_t *sys);
int    nyq_plot_compute(nyq_plot_t *plot, const nyq_contour_t *contour);
int    nyq_plot_compute_auto(nyq_plot_t *plot, double w_min, double w_max, int num_pts);
int    nyq_plot_add_point(nyq_plot_t *plot, nyq_complex_t L_val,
                           double omega, int contour_idx);
void   nyq_plot_finalize(nyq_plot_t *plot);
void   nyq_plot_free(nyq_plot_t *plot);
void   nyq_plot_print(const nyq_plot_t *plot, FILE *fp);
int    nyq_plot_real_axis_crossings(nyq_plot_t *plot,
                                     double *omegas, double *real_vals, int max_cross);
double nyq_plot_distance_to_critical(const nyq_plot_t *plot,
                                      double *distances, int max_pts);

#ifdef __cplusplus
}
#endif

#endif /* NYQUIST_CORE_H */
