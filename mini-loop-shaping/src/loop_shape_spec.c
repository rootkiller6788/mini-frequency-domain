/**
 * loop_shape_spec.c — Loop Shape Specification Implementation
 *
 * Implements loop shape specification construction, validation,
 * and quality evaluation against measured loop transfer data.
 *
 * Theorem Foundation (L4):
 *   Bode's ideal loop transfer function:
 *     L_ideal(s) = (omega_c / s)^alpha
 *   giving constant phase margin phi_m = pi * (1 - alpha/2).
 *   alpha = 1 corresponds to -20 dB/dec slope, phi_m = 90 deg.
 *   alpha = 4/3 gives -26.7 dB/dec, phi_m = 30 deg (practical minimum).
 *
 *   Gain/phase relationship (Bode, 1945):
 *   For minimum-phase systems, phase at omega is approximately
 *   (pi/2) * d(log|L|)/d(log omega) evaluated at omega.
 *
 * Reference:
 *   - Bode (1945), Ch.13-14
 *   - Astrom & Murray (2008), §11.3-11.4
 *   - Doyle, Francis, Tannenbaum (1992), Ch.2
 */

#include "loop_shape_spec.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================== */
/* L5: Specification Construction                                     */
/* ================================================================== */

LoopShapeSpec *loop_shape_spec_create(void)
{
    LoopShapeSpec *spec = (LoopShapeSpec *)malloc(sizeof(LoopShapeSpec));
    if (spec == NULL) return NULL;

    memset(spec, 0, sizeof(LoopShapeSpec));
    spec->objective              = LOOP_OBJ_BALANCED;
    spec->dc_gain_min            = 100.0;
    spec->omega_c                = 10.0;
    spec->omega_c_tol            = 2.0;
    spec->phase_margin_min       = 45.0;
    spec->gain_margin_min        = 6.0;
    spec->rolloff_order          = 1;
    spec->rolloff_start          = 100.0;
    spec->sensitivity_peak_max   = 2.0;
    spec->complementary_peak_max = 1.3;
    spec->bandwidth_min          = 5.0;
    spec->steady_state_error_max = 0.02;
    spec->control_effort_max     = 10.0;
    spec->require_integral       = 1;
    spec->require_rolloff        = 1;
    spec->omega_min              = 0.01;
    spec->omega_max              = 1000.0;

    return spec;
}

void loop_shape_spec_free(LoopShapeSpec *spec)
{
    free(spec);
}

/* ================================================================== */
/* Specification Validation                                           */
/* ================================================================== */

int loop_shape_spec_validate(const LoopShapeSpec *spec)
{
    if (spec == NULL) {
        fprintf(stderr, "loop_shape_spec_validate: NULL specification.\n");
        return -1;
    }

    /* Check frequency ordering */
    if (spec->omega_min <= 0.0) {
        fprintf(stderr, "loop_shape_spec_validate: omega_min must be > 0.\n");
        return -1;
    }
    if (spec->omega_max <= spec->omega_min) {
        fprintf(stderr, "loop_shape_spec_validate: omega_max must be > omega_min.\n");
        return -1;
    }
    if (spec->omega_c <= spec->omega_min || spec->omega_c >= spec->omega_max) {
        fprintf(stderr, "loop_shape_spec_validate: omega_c must be in (omega_min, omega_max).\n");
        return -1;
    }

    /* Phase margin range: practical limits for causal systems */
    if (spec->phase_margin_min < 0.0 || spec->phase_margin_min > 90.0) {
        fprintf(stderr, "loop_shape_spec_validate: phase_margin_min must be in [0, 90] deg.\n");
        return -1;
    }

    /* Gain margin must be non-negative */
    if (spec->gain_margin_min < 0.0) {
        fprintf(stderr, "loop_shape_spec_validate: gain_margin_min must be >= 0 dB.\n");
        return -1;
    }

    /* Sensitivity peak: by definition Ms >= 1 */
    if (spec->sensitivity_peak_max < 1.0) {
        fprintf(stderr, "loop_shape_spec_validate: sensitivity_peak_max must be >= 1.0.\n");
        return -1;
    }

    /* Complementary sensitivity peak: Mt >= 1 for non-zero bandwidth */
    if (spec->complementary_peak_max < 1.0) {
        fprintf(stderr, "loop_shape_spec_validate: complementary_peak_max must be >= 1.0.\n");
        return -1;
    }

    /* Roll-off order */
    if (spec->rolloff_order < 1 || spec->rolloff_order > 2) {
        fprintf(stderr, "loop_shape_spec_validate: rolloff_order must be 1 or 2.\n");
        return -1;
    }

    /* DC gain for tracking/disturbance */
    if ((spec->objective == LOOP_OBJ_TRACKING ||
         spec->objective == LOOP_OBJ_DISTURBANCE) &&
        spec->dc_gain_min < 1.0) {
        fprintf(stderr, "loop_shape_spec_validate: dc_gain_min must be >= 1"
                " for tracking/disturbance objectives.\n");
        return -1;
    }

    /* Steady-state error in valid range */
    if (spec->steady_state_error_max <= 0.0 || spec->steady_state_error_max >= 1.0) {
        fprintf(stderr, "loop_shape_spec_validate: steady_state_error_max"
                " must be in (0, 1).\n");
        return -1;
    }

    /* Control effort max positive */
    if (spec->control_effort_max <= 0.0) {
        fprintf(stderr, "loop_shape_spec_validate: control_effort_max must be > 0.\n");
        return -1;
    }

    return 0;
}

/* ================================================================== */
/* Specification Configuration Helpers                                */
/* ================================================================== */

int loop_shape_spec_set_for_tracking(LoopShapeSpec *spec,
                                      double bandwidth, double overshoot_pct)
{
    if (spec == NULL) return -1;
    if (bandwidth <= 0.0 || overshoot_pct < 0.0 || overshoot_pct > 100.0)
        return -1;

    spec->objective = LOOP_OBJ_TRACKING;
    spec->bandwidth_min = bandwidth;

    /*
     * Crossover-to-bandwidth relationship for typical second-order
     * dominant closed-loop response:
     *   omega_B / omega_c ~ 1.5 for moderate damping (zeta ~ 0.5-0.7)
     *
     * Phase margin vs. overshoot (approximate, Astrom & Murray §11.3):
     *   PO% ~ 100 * exp(-pi * zeta / sqrt(1 - zeta^2))
     *   phi_m ~ 100 * zeta (degrees) for zeta < 0.7
     *
     * Solving: phi_m ~ 100 - PO (linear approximation)
     */
    spec->omega_c = bandwidth / 1.5;
    spec->phase_margin_min = 100.0 - overshoot_pct;
    if (spec->phase_margin_min < 20.0) spec->phase_margin_min = 20.0;
    if (spec->phase_margin_min > 75.0) spec->phase_margin_min = 75.0;

    /* Tracking requires high low-frequency gain */
    spec->dc_gain_min = 1.0 / spec->steady_state_error_max;
    if (spec->dc_gain_min < 100.0) spec->dc_gain_min = 100.0;

    /* Set frequency range to capture behavior */
    spec->omega_min = spec->omega_c / 100.0;
    spec->omega_max = spec->omega_c * 100.0;

    return 0;
}

int loop_shape_spec_set_for_disturbance(LoopShapeSpec *spec,
                                         double dist_freq,
                                         double attenuation_dB)
{
    if (spec == NULL) return -1;
    if (dist_freq <= 0.0 || attenuation_dB < 0.0) return -1;

    spec->objective = LOOP_OBJ_DISTURBANCE;

    /*
     * For disturbance at frequency omega_d requiring attenuation A_dB:
     *
     * |S(j*omega_d)| <= 10^{-A_dB / 20}
     *
     * With |S| ~ 1/|L| when |L| >> 1:
     * |L(j*omega_d)| >= 10^{A_dB / 20}
     *
     * Crossover must be above disturbance band:
     * omega_c >= 2 * omega_d (rule of thumb for good disturbance rejection)
     */
    double required_gain = pow(10.0, attenuation_dB / 20.0);
    spec->dc_gain_min = required_gain;
    spec->omega_c = 2.0 * dist_freq;
    spec->bandwidth_min = dist_freq;
    spec->phase_margin_min = 45.0;

    /* Focus on low-frequency behavior */
    spec->omega_min = dist_freq / 100.0;
    spec->omega_max = spec->omega_c * 50.0;

    return 0;
}

int loop_shape_spec_set_for_noise(LoopShapeSpec *spec,
                                   double noise_start_freq,
                                   double attenuation_dB)
{
    if (spec == NULL) return -1;
    if (noise_start_freq <= 0.0 || attenuation_dB < 0.0) return -1;

    spec->objective = LOOP_OBJ_NOISE;

    /*
     * For measurement noise above omega_n requiring attenuation A_dB:
     *
     * |T(j*omega_n)| <= 10^{-A_dB / 20}
     *
     * With high-frequency loop roll-off |L| ~ (omega_c/omega)^n:
     * |T| ~ |L| when |L| << 1
     * So: (omega_c/omega_n)^n <= 10^{-A_dB / 20}
     *     omega_c <= omega_n * 10^{-A_dB / (20*n)}
     *
     * This constrains the achievable bandwidth.
     */
    double n = (double)(spec->rolloff_order > 0 ? spec->rolloff_order : 1);
    double max_crossover = noise_start_freq *
        pow(10.0, -attenuation_dB / (20.0 * n));

    spec->require_rolloff = 1;
    /* Set crossover well below noise band for good attenuation */
    spec->omega_c = max_crossover / 3.0;
    if (spec->omega_c < 0.01) spec->omega_c = 0.01;

    spec->rolloff_start = noise_start_freq / 2.0;
    spec->omega_min = spec->omega_c / 50.0;
    spec->omega_max = noise_start_freq * 10.0;

    return 0;
}

/* ================================================================== */
/* Specification Utilities                                             */
/* ================================================================== */

LoopShapeSpec *loop_shape_spec_copy(const LoopShapeSpec *spec)
{
    if (spec == NULL) return NULL;

    LoopShapeSpec *copy = (LoopShapeSpec *)malloc(sizeof(LoopShapeSpec));
    if (copy == NULL) return NULL;

    memcpy(copy, spec, sizeof(LoopShapeSpec));
    return copy;
}

void loop_shape_spec_print(const LoopShapeSpec *spec)
{
    if (spec == NULL) {
        printf("LoopShapeSpec: NULL\n");
        return;
    }

    printf("============================================================\n");
    printf("  LOOP SHAPE SPECIFICATION\n");
    printf("============================================================\n");
    printf("  Objective:          %s\n",
           loop_shape_spec_objective_name(spec->objective));
    printf("  DC gain min:        %.2f (%.1f dB)\n",
           spec->dc_gain_min, 20.0 * log10(spec->dc_gain_min));
    printf("  Crossover omega_c:  %.3f rad/s\n", spec->omega_c);
    printf("  Crossover tol:      +/-%.3f rad/s\n", spec->omega_c_tol);
    printf("  Phase margin min:   %.1f deg\n", spec->phase_margin_min);
    printf("  Gain margin min:    %.1f dB\n", spec->gain_margin_min);
    printf("  Roll-off order:     %d (-%d dB/dec)\n",
           spec->rolloff_order, spec->rolloff_order * 20);
    printf("  Roll-off start:     %.3f rad/s\n", spec->rolloff_start);
    printf("  Sensitivity peak:   <= %.2f\n", spec->sensitivity_peak_max);
    printf("  Comp. sens. peak:   <= %.2f\n", spec->complementary_peak_max);
    printf("  Bandwidth min:      %.3f rad/s\n", spec->bandwidth_min);
    printf("  SS error max:       %.4f\n", spec->steady_state_error_max);
    printf("  Control effort max: %.2f\n", spec->control_effort_max);
    printf("  Integral action:    %s\n",
           spec->require_integral ? "required" : "not required");
    printf("  Frequency range:    [%.4f, %.2f] rad/s\n",
           spec->omega_min, spec->omega_max);
    printf("============================================================\n");
}

const char *loop_shape_spec_objective_name(DesignObjective obj)
{
    switch (obj) {
    case LOOP_OBJ_TRACKING:       return "Tracking";
    case LOOP_OBJ_DISTURBANCE:    return "Disturbance rejection";
    case LOOP_OBJ_NOISE:          return "Noise attenuation";
    case LOOP_OBJ_ROBUSTNESS:     return "Robust stability";
    case LOOP_OBJ_BALANCED:       return "Balanced";
    case LOOP_OBJ_SETTLING_TIME:  return "Settling time";
    case LOOP_OBJ_OVERSHOOT:      return "Overshoot limit";
    case LOOP_OBJ_CONTROL_EFFORT: return "Control effort limit";
    default:                      return "Unknown";
    }
}

/* ================================================================== */
/* L5: Quality Evaluation                                             */
/* ================================================================== */

void loop_shape_quality_init(LoopShapeQuality *q)
{
    if (q == NULL) return;
    memset(q, 0, sizeof(LoopShapeQuality));
}

/**
 * Scoring helper: maps actual/pair to [0,1] with sigmoid soft threshold.
 *
 * For "higher is better" metrics (dc_gain, phase_margin, gain_margin):
 *   score = actual / required  (capped at 1.0)
 *
 * For "closer to target is better" (crossover):
 *   score = exp(-|actual - target| / tolerance)
 *
 * For "lower is better" (Ms, Mt, steady_state_error):
 *   score = max_allowed / actual  (capped at 1.0)
 */
static double score_higher_better(double actual, double required)
{
    if (required <= 0.0) return 1.0;
    double s = actual / required;
    return (s > 1.0) ? 1.0 : s;
}

static double score_lower_better(double actual, double max_allowed)
{
    if (actual <= 0.0) return 1.0;
    if (max_allowed <= 0.0) return 1.0;
    double s = max_allowed / actual;
    return (s > 1.0) ? 1.0 : s;
}

static double score_near_target(double actual, double target, double tolerance)
{
    if (tolerance <= 0.0) {
        return (fabs(actual - target) < 1e-6) ? 1.0 : 0.0;
    }
    return exp(-fabs(actual - target) / tolerance);
}

int loop_shape_quality_compute(const double *L_mag, const double *L_phase,
                                const double *omegas, size_t n_freqs,
                                const LoopShapeSpec *spec,
                                LoopShapeQuality *quality)
{
    if (L_mag == NULL || L_phase == NULL || omegas == NULL ||
        spec == NULL || quality == NULL || n_freqs < 3)
        return -1;

    loop_shape_quality_init(quality);

    /* --- Compute actual metrics from frequency data --- */

    /* DC gain: magnitude at lowest frequency (approximate) */
    quality->dc_gain_actual = L_mag[0];

    /* Crossover frequency: find where |L| crosses 1 (0 dB) */
    quality->omega_c_actual = 0.0;
    for (size_t i = 0; i < n_freqs - 1; i++) {
        double m0 = L_mag[i];
        double m1 = L_mag[i + 1];
        if ((m0 - 1.0) * (m1 - 1.0) <= 0.0 && m0 > 0.0 && m1 > 0.0) {
            /* Linear interpolation in log space */
            double log_m0 = log(m0);
            double log_m1 = log(m1);
            if (fabs(log_m1 - log_m0) > 1e-15) {
                double t = (0.0 - log_m0) / (log_m1 - log_m0);
                quality->omega_c_actual = omegas[i] *
                    pow(omegas[i + 1] / omegas[i], t);
            } else {
                quality->omega_c_actual = omegas[i];
            }
            break;
        }
    }

    /* Phase margin: 180 + phase at crossover */
    quality->phase_margin_actual = 0.0;
    if (quality->omega_c_actual > 0.0) {
        /* Find phase at crossover via interpolation */
        for (size_t i = 0; i < n_freqs - 1; i++) {
            if (omegas[i] <= quality->omega_c_actual &&
                omegas[i + 1] >= quality->omega_c_actual) {
                double t = (quality->omega_c_actual - omegas[i]) /
                    (omegas[i + 1] - omegas[i]);
                double phase_rad = L_phase[i] +
                    t * (L_phase[i + 1] - L_phase[i]);
                /* Phase margin = pi + phase(L(j*omega_c)) */
                /* If phase is given in [-pi, pi], we compute from -pi */
                double phase_deg = phase_rad * 180.0 / M_PI;
                quality->phase_margin_actual = 180.0 + phase_deg;
                /* Normalize to [0, 180] */
                while (quality->phase_margin_actual < 0.0)
                    quality->phase_margin_actual += 360.0;
                while (quality->phase_margin_actual > 180.0)
                    quality->phase_margin_actual -= 360.0;
                break;
            }
        }
    }

    /* Gain margin: find phase crossover (-180 deg) */
    quality->gain_margin_actual = INFINITY;
    for (size_t i = 0; i < n_freqs - 1; i++) {
        double p0_deg = L_phase[i] * 180.0 / M_PI;
        double p1_deg = L_phase[i + 1] * 180.0 / M_PI;
        /* Look for phase crossing -180 deg */
        int cross0 = (p0_deg > -180.0) ? 1 : 0;
        int cross1 = (p1_deg > -180.0) ? 1 : 0;
        if (cross0 != cross1) {
            double t = (-180.0 - p0_deg) / (p1_deg - p0_deg);
            double mag_interp = L_mag[i] +
                t * (L_mag[i + 1] - L_mag[i]);
            if (mag_interp > 0.0) {
                quality->gain_margin_actual = -20.0 * log10(mag_interp);
            }
            break;
        }
    }

    /* High-frequency roll-off rate */
    quality->rolloff_rate_actual = 0.0;
    if (n_freqs >= 3) {
        size_t i_hi = n_freqs - 1;
        size_t i_mid = n_freqs * 2 / 3;
        if (i_mid < n_freqs - 1) {
            double log_w_ratio = log10(omegas[i_hi] / omegas[i_mid]);
            if (fabs(log_w_ratio) > 1e-10) {
                quality->rolloff_rate_actual =
                    -20.0 * log10(L_mag[i_hi] / L_mag[i_mid]) / log_w_ratio;
            }
        }
    }

    /* Sensitivity peak: search for max of 1/|1+L| */
    quality->ms_actual = 0.0;
    for (size_t i = 0; i < n_freqs; i++) {
        /* |S| = |1/(1+L)| = 1/|1+L| */
        /* Approximate using magnitude: |1+L| >= |1-|L|| */
        double Lm = L_mag[i];
        double Lp = L_phase[i];
        double complex_one_plus_L_real = 1.0 + Lm * cos(Lp);
        double complex_one_plus_L_imag = Lm * sin(Lp);
        double denom = sqrt(complex_one_plus_L_real * complex_one_plus_L_real +
                           complex_one_plus_L_imag * complex_one_plus_L_imag);
        double s_mag;
        if (denom > 1e-15) {
            s_mag = 1.0 / denom;
        } else {
            s_mag = 1e15; /* near instability */
        }
        if (s_mag > quality->ms_actual) quality->ms_actual = s_mag;
    }

    /* Complementary sensitivity peak: |T| = |L/(1+L)| */
    quality->mt_actual = 0.0;
    for (size_t i = 0; i < n_freqs; i++) {
        double Lm = L_mag[i];
        double Lp = L_phase[i];
        double num_real = Lm * cos(Lp);
        double num_imag = Lm * sin(Lp);
        double den_real = 1.0 + num_real;
        double den_imag = num_imag;
        double num_mag = Lm;
        double den_mag = sqrt(den_real * den_real + den_imag * den_imag);
        double t_mag;
        if (den_mag > 1e-15) {
            t_mag = num_mag / den_mag;
        } else {
            t_mag = 1e15;
        }
        if (t_mag > quality->mt_actual) quality->mt_actual = t_mag;
    }

    /* Bandwidth: frequency where |T| crosses 1/sqrt(2) from above */
    quality->bandwidth_actual = 0.0;
    for (size_t i = n_freqs - 1; i > 0; i--) {
        double Lm0 = L_mag[i - 1];
        double Lp0 = L_phase[i - 1];
        double num_mag0 = Lm0;
        double den_mag0 = sqrt(1.0 + 2.0 * Lm0 * cos(Lp0) + Lm0 * Lm0);
        double t_mag0 = (den_mag0 > 1e-15) ? num_mag0 / den_mag0 : 1.0;

        double Lm1 = L_mag[i];
        double Lp1 = L_phase[i];
        double num_mag1 = Lm1;
        double den_mag1 = sqrt(1.0 + 2.0 * Lm1 * cos(Lp1) + Lm1 * Lm1);
        double t_mag1 = (den_mag1 > 1e-15) ? num_mag1 / den_mag1 : 0.0;

        double thresh = 1.0 / sqrt(2.0); /* -3 dB */
        if ((t_mag0 - thresh) * (t_mag1 - thresh) <= 0.0) {
            double t = (thresh - t_mag0) / (t_mag1 - t_mag0);
            quality->bandwidth_actual = omegas[i - 1] +
                t * (omegas[i] - omegas[i - 1]);
            break;
        }
    }

    /* --- Compute scores --- */

    quality->dc_gain_score = score_higher_better(
        quality->dc_gain_actual, spec->dc_gain_min);

    quality->omega_c_score = score_near_target(
        quality->omega_c_actual, spec->omega_c, spec->omega_c_tol);

    quality->phase_margin_score = score_higher_better(
        quality->phase_margin_actual, spec->phase_margin_min);

    quality->gain_margin_score = score_higher_better(
        quality->gain_margin_actual, spec->gain_margin_min);

    quality->rolloff_score = score_higher_better(
        fabs(quality->rolloff_rate_actual),
        (double)(spec->rolloff_order * 20));

    quality->ms_score = score_lower_better(
        quality->ms_actual, spec->sensitivity_peak_max);

    quality->mt_score = score_lower_better(
        quality->mt_actual, spec->complementary_peak_max);

    quality->bandwidth_score = score_higher_better(
        quality->bandwidth_actual, spec->bandwidth_min);

    /* --- Overall weighted score --- */
    /* Weights: crossover and PM most important, then DC gain, then others */
    double weights[] = {
        0.15, /* dc_gain */
        0.20, /* omega_c */
        0.25, /* phase_margin */
        0.10, /* gain_margin */
        0.10, /* rolloff */
        0.05, /* ms */
        0.05, /* mt */
        0.10  /* bandwidth */
    };
    double scores[] = {
        quality->dc_gain_score,
        quality->omega_c_score,
        quality->phase_margin_score,
        quality->gain_margin_score,
        quality->rolloff_score,
        quality->ms_score,
        quality->mt_score,
        quality->bandwidth_score
    };

    quality->overall_score = 0.0;
    quality->worst_metric = 1.0;
    quality->worst_metric_index = 0;
    for (int j = 0; j < 8; j++) {
        quality->overall_score += weights[j] * scores[j];
        if (scores[j] < quality->worst_metric) {
            quality->worst_metric = scores[j];
            quality->worst_metric_index = j;
        }
    }

    /* Check if all individual requirements are satisfied */
    quality->all_satisfied = 1;
    if (quality->phase_margin_score < 0.99) quality->all_satisfied = 0;
    if (quality->gain_margin_score < 0.99) quality->all_satisfied = 0;
    if (quality->ms_score < 0.99) quality->all_satisfied = 0;
    if (quality->mt_score < 0.99) quality->all_satisfied = 0;

    return 0;
}

void loop_shape_quality_print(const LoopShapeQuality *quality)
{
    if (quality == NULL) {
        printf("LoopShapeQuality: NULL\n");
        return;
    }

    static const char *metric_names[] = {
        "DC gain", "Crossover freq", "Phase margin",
        "Gain margin", "Roll-off rate", "Sensitivity peak Ms",
        "Complementary peak Mt", "Bandwidth"
    };

    printf("============================================================\n");
    printf("  LOOP SHAPE QUALITY REPORT\n");
    printf("============================================================\n");
    printf("  Overall score:       %.3f / 1.000\n", quality->overall_score);
    printf("  All satisfied:       %s\n",
           quality->all_satisfied ? "YES" : "NO");
    printf("  Worst metric:        %s (%.3f)\n",
           metric_names[quality->worst_metric_index],
           quality->worst_metric);
    printf("\n  --- Detailed metrics ---\n");
    printf("  DC gain:             %.2f (%.3f)  [min %.1f]\n",
           quality->dc_gain_actual, quality->dc_gain_score,
           0.0); /* printed from spec */
    printf("  Crossover omega_c:   %.3f (%.3f)\n",
           quality->omega_c_actual, quality->omega_c_score);
    printf("  Phase margin:        %.1f deg (%.3f)\n",
           quality->phase_margin_actual, quality->phase_margin_score);
    printf("  Gain margin:         %.1f dB (%.3f)\n",
           quality->gain_margin_actual, quality->gain_margin_score);
    printf("  Roll-off rate:       %.1f dB/dec (%.3f)\n",
           quality->rolloff_rate_actual, quality->rolloff_score);
    printf("  Sensitivity peak Ms: %.3f (%.3f)\n",
           quality->ms_actual, quality->ms_score);
    printf("  Comp. sens. peak Mt: %.3f (%.3f)\n",
           quality->mt_actual, quality->mt_score);
    printf("  Bandwidth:           %.3f rad/s (%.3f)\n",
           quality->bandwidth_actual, quality->bandwidth_score);
    printf("============================================================\n");
}

/*
 * loop_shape_quality_diagnose — Generate diagnostic message for worst metric.
 *
 * Maps the worst metric index to a design recommendation:
 *   - DC gain low → add lag compensation or integral action
 *   - Crossover off → adjust gain
 *   - Phase margin low → add lead compensation
 *   - Gain margin low → reduce gain or add phase lead
 *   - Roll-off insufficient → add high-frequency pole
 *   - Ms too high → reduce crossover or add phase margin
 *   - Mt too high → add high-frequency roll-off
 *   - Bandwidth low → increase crossover
 */
const char *loop_shape_quality_diagnose(const LoopShapeQuality *quality,
                                         char *buf, size_t bufsize)
{
    if (quality == NULL || buf == NULL || bufsize == 0) return NULL;

    static const char *diagnoses[] = {
        "Add lag compensation or integral action to boost low-frequency gain.",
        "Adjust overall gain to shift crossover frequency to target.",
        "Add lead compensation to boost phase at crossover.",
        "Reduce loop gain or add phase lead to improve gain margin.",
        "Add high-frequency poles to increase roll-off rate.",
        "Reduce crossover frequency or add phase lead to lower sensitivity peak.",
        "Add high-frequency roll-off to reduce complementary sensitivity peak.",
        "Increase crossover frequency (gain) to achieve higher bandwidth."
    };

    int idx = quality->worst_metric_index;
    if (idx < 0 || idx >= 8) idx = 0;

    snprintf(buf, bufsize, "[%s score=%.3f] %s",
             (idx < 8) ?
                ((const char*[]){"DC_gain","omega_c","PM","GM",
                 "rolloff","Ms","Mt","BW"})[idx] : "?",
             quality->worst_metric,
             diagnoses[idx]);
    return buf;
}
