/**
 * sensitivity_analysis.h - Sensitivity Analysis for Loop Shaping
 *
 * Provides S(s), T(s), Gang of Four, Bode sensitivity integral,
 * and Poisson integral constraints for loop shaping design.
 *
 * Core (L1):
 *   S(s) = 1 / (1 + L(s))         - sensitivity
 *   T(s) = L(s) / (1 + L(s))      - complementary sensitivity
 *   S(s) + T(s) = 1               - fundamental identity
 *
 * Gang of Four (L1):
 *   S = 1/(1+L), T = L/(1+L), SG = G/(1+L), KS = C/(1+L)
 *
 * Bode Integral (L4): For stable L(s),
 *   integral_0^inf ln|S(jw)| dw = 0
 *   Waterbed effect: reducing S in one band increases it elsewhere.
 *
 * Poisson Integral (L4): RHP zero z = x+jy imposes
 *   Ms >= prod |(z + conj(p_i))/(z - p_i)|
 *   Minimum sensitivity peak bound from RHP zero location.
 *
 * Reference:
 *   - Bode (1945), Ch.16-17
 *   - Doyle, Francis, Tannenbaum (1992), Ch.6
 *   - Skogestad & Postlethwaite (2005), Ch.5
 *   - Freudenberg & Looze (1985), IEEE TAC
 *
 * Course Mapping:
 *   - MIT 6.302: Sensitivity functions and fundamental limits
 *   - Cambridge 4F2: Bode integral, design trade-offs
 *   - ETH 151-0563: Robustness and performance limits
 *   - Caltech CDS 110: Fundamental limitations
 */

#ifndef SENSITIVITY_ANALYSIS_H
#define SENSITIVITY_ANALYSIS_H

#include "loop_transfer.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------- L1: Gang of Four ---------- */

typedef struct {
    FrequencyResponse *S;
    FrequencyResponse *T;
    FrequencyResponse *SG;
    FrequencyResponse *KS;
    FrequencyResponse *Si;
    size_t             n_freqs;
    int                has_SG;
    int                has_KS;
    int                has_Si;
} SensitivityFunctionSet;

/* ---------- L4: Bode Integral ---------- */

typedef struct {
    double  integral_numerical;
    double  integral_theoretical;
    double  error_abs;
    double  error_rel;
    int     is_stable_open_loop;
    double  sum_rhp_poles;
    double  positive_area;
    double  negative_area;
    int     waterbed_verified;
} BodeIntegralResult;

/* ---------- L4: Poisson Constraints ---------- */

typedef struct {
    double  z_real;
    double  z_imag;
    double  integral_numerical;
    double  integral_theoretical;
    double  min_sensitivity_peak;
    double  sensitivity_penalty;
} PoissonZeroConstraint;

typedef struct {
    double  p_real;
    double  p_imag;
    double  integral_numerical;
    double  integral_theoretical;
    double  min_sensitivity_peak;
} PoissonPoleConstraint;

/* ---------- L5: Computation Functions ---------- */

int sensitivity_compute_S(const FrequencyResponse *L, FrequencyResponse *S_out);
int sensitivity_compute_T(const FrequencyResponse *L, FrequencyResponse *T_out);
int sensitivity_compute_gang_of_four(const FrequencyResponse *L,
                                      const FrequencyResponse *G,
                                      const FrequencyResponse *C,
                                      SensitivityFunctionSet *gof);
double sensitivity_peak(const FrequencyResponse *S);
double complementary_peak(const FrequencyResponse *T);
double sensitivity_bandwidth_find(const FrequencyResponse *S);
double complementary_bandwidth_find(const FrequencyResponse *T);

int bode_integral_compute(const FrequencyResponse *S,
                           const double *rhp_poles, int n_rhp,
                           BodeIntegralResult *result);
int bode_integral_verify(const BodeIntegralResult *result, double tolerance);

int poisson_zero_constraint(const FrequencyResponse *S,
                             double z_real, double z_imag,
                             PoissonZeroConstraint *result);
int poisson_pole_constraint(const FrequencyResponse *S,
                             double p_real, double p_imag,
                             PoissonPoleConstraint *result);
double min_sensitivity_from_rhp_zero(double z_real, double z_imag,
                                      const double *rhp_poles_real,
                                      const double *rhp_poles_imag,
                                      int n_rhp_poles);

int waterbed_demonstrate(const FrequencyResponse *S,
                          double band_start, double band_end,
                          double push_factor,
                          BodeIntegralResult *before,
                          BodeIntegralResult *after);

SensitivityFunctionSet *sensitivity_set_alloc(size_t n_freqs);
void sensitivity_set_free(SensitivityFunctionSet *gof);
void sensitivity_set_print(const SensitivityFunctionSet *gof);
void bode_integral_print(const BodeIntegralResult *result);
void poisson_zero_print(const PoissonZeroConstraint *c);

#ifdef __cplusplus
}
#endif
#endif
