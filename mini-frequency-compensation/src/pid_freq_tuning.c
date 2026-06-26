/**
 * pid_freq_tuning.c - PID Controller Frequency-Domain Tuning
 *
 * Implements multiple frequency-domain methods for PID controller tuning:
 *   1. Ziegler-Nichols Ultimate Gain Method (frequency response based)
 *   2. Phase Margin Specification Method
 *   3. Gain Margin Specification Method
 *   4. Filtered PID for practical implementation
 *
 * Ziegler-Nichols Ultimate Gain Method (L5):
 *   - Find frequency w_180 where plant phase = -180 deg
 *   - Compute ultimate gain: Ku = 1/|G(j*w_180)|
 *   - Compute ultimate period: Tu = 2*pi/w_180
 *   - Apply tuning rules based on Ku and Tu
 *
 * The ZN method interprets the frequency response data to design
 * PID gains without step response testing. This makes it applicable
 * when open-loop step tests are impractical (e.g., unstable plants).
 *
 * Phase Margin PID Design (L5):
 *   At desired crossover frequency wc:
 *     PID must contribute: |C(j*wc)| = 1/|G(j*wc)|
 *                          arg(C(j*wc)) = PM - 180 - arg(G(j*wc))
 *   Solve for Kp, Ki, Kd that satisfy these constraints.
 *
 * Reference:
 *   - Ziegler & Nichols (1942), Trans. ASME, Vol.64, pp.759-768
 *   - Astrom & Hagglund (1995), PID Controllers: Theory, Design, and Tuning
 *   - Astrom & Hagglund (2006), Advanced PID Control, ISA
 *   - Ogata (2010), Ch.8.2, Ch.9.7
 *   - Vilanova & Visioli (2012), PID Control in the Third Millennium
 */
#include "pid_freq_design.h"
#include "compensator_bode.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─── Frequency-Domain PID Analysis ───────────────────────── */

double pid_freq_magnitude(const PIDController *pid, double omega) {
    if (pid == NULL) return 0.0;
    double Kd_w_minus_Ki_over_w = pid->Kd * omega - pid->Ki / omega;
    return sqrt(pid->Kp * pid->Kp + Kd_w_minus_Ki_over_w * Kd_w_minus_Ki_over_w);
}

double pid_freq_phase(const PIDController *pid, double omega) {
    if (pid == NULL) return 0.0;
    double Kd_w_minus_Ki_over_w = pid->Kd * omega - pid->Ki / omega;
    return atan2(Kd_w_minus_Ki_over_w, pid->Kp);
}

double complex pid_freq_complex(const PIDController *pid, double omega) {
    if (pid == NULL) return 0.0;
    return pid->Kp + I * (pid->Kd * omega - pid->Ki / omega);
}

double pid_freq_crossover(const PIDController *pid) {
    if (pid == NULL) return -1.0;
    /* Find w where |C(jw)| = 1 */
    /* |C|^2 = Kp^2 + (Kd*w - Ki/w)^2 = 1 */
    /* (Kd*w - Ki/w)^2 = 1 - Kp^2 */
    double rhs = 1.0 - pid->Kp * pid->Kp;
    if (rhs < 0.0) return -1.0; /* |Kp| > 1, no crossing */
    if (fabs(pid->Kd) < 1e-15) {
        /* |Ki/w| = sqrt(rhs) => w = |Ki|/sqrt(rhs) */
        if (rhs < 1e-15) return -1.0;
        return fabs(pid->Ki) / sqrt(rhs);
    }
    /* Kd*w^2 ± sqrt(rhs)*w - Ki = 0 */
    double a = pid->Kd;
    double b = (pid->Kd > 0 ? -sqrt(rhs) : sqrt(rhs));
    double c = -pid->Ki;
    double disc = b * b - 4.0 * a * c;
    if (disc < 0.0) return -1.0;
    double w1 = (-b + sqrt(disc)) / (2.0 * a);
    double w2 = (-b - sqrt(disc)) / (2.0 * a);
    if (w1 > 0.0) return w1;
    if (w2 > 0.0) return w2;
    return -1.0;
}

/* ─── Ziegler-Nichols Ultimate Gain Method ────────────────── */

/**
 * find_phase_crossing - Find frequency where phase crosses target (e.g., -180 deg).
 *
 * Uses binary search on log-spaced frequencies.
 */
static double find_phase_crossing(const TransferFunction *plant,
                                   double target_phase, double w_start,
                                   double w_end, int n_iter) {
    double phase_start = tf_eval_phase(plant, w_start);
    double phase_end = tf_eval_phase(plant, w_end);

    /* Normalize phases */
    while (phase_start > M_PI) phase_start -= 2.0 * M_PI;
    while (phase_start < -M_PI) phase_start += 2.0 * M_PI;
    while (phase_end > M_PI) phase_end -= 2.0 * M_PI;
    while (phase_end < -M_PI) phase_end += 2.0 * M_PI;

    if ((phase_start - target_phase) * (phase_end - target_phase) > 0.0)
        return -1.0; /* No crossing in range */

    for (int i = 0; i < n_iter; i++) {
        double w_mid = sqrt(w_start * w_end);
        double phase_mid = tf_eval_phase(plant, w_mid);
        while (phase_mid > M_PI) phase_mid -= 2.0 * M_PI;
        while (phase_mid < -M_PI) phase_mid += 2.0 * M_PI;

        if ((phase_start - target_phase) * (phase_mid - target_phase) <= 0.0) {
            w_end = w_mid;
            phase_end = phase_mid;
        } else {
            w_start = w_mid;
            phase_start = phase_mid;
        }
    }
    return (w_start + w_end) / 2.0;
}

int pid_zn_ultimate_gain(const TransferFunction *plant, double *Ku, double *Tu) {
    if (plant == NULL || Ku == NULL || Tu == NULL) return -1;

    /* Find frequency where arg(G) = -180 deg */
    double w180 = find_phase_crossing(plant, -M_PI, 0.001, 1000.0, 50);
    if (w180 < 0.0) {
        /* Try searching at higher frequencies */
        w180 = find_phase_crossing(plant, -M_PI, 0.1, 10000.0, 60);
    }
    if (w180 < 0.0) return -1;

    double mag_at_w180 = tf_eval_magnitude(plant, w180);
    if (mag_at_w180 < 1e-15) return -1;

    *Ku = 1.0 / mag_at_w180;
    *Tu = 2.0 * M_PI / w180;
    return 0;
}

PIDController *pid_zn_classic(const TransferFunction *plant, const char *type) {
    if (plant == NULL || type == NULL) return NULL;
    double Ku, Tu;
    if (pid_zn_ultimate_gain(plant, &Ku, &Tu) != 0) return NULL;

    PIDController *pid = (PIDController *)malloc(sizeof(PIDController));
    if (!pid) return NULL;
    memset(pid, 0, sizeof(PIDController));

    if (strcmp(type, "P") == 0) {
        pid->Kp = 0.5 * Ku;
        pid->Ki = 0.0;
        pid->Kd = 0.0;
    } else if (strcmp(type, "PI") == 0) {
        pid->Kp = 0.45 * Ku;
        pid->Ki = pid->Kp / (Tu / 1.2);
        pid->Kd = 0.0;
    } else if (strcmp(type, "PID") == 0) {
        pid->Kp = 0.6 * Ku;
        double Ti = Tu / 2.0;
        double Td = Tu / 8.0;
        pid->Ki = pid->Kp / Ti;
        pid->Kd = pid->Kp * Td;
    } else {
        free(pid);
        return NULL;
    }
    pid->Ti = (pid->Ki != 0.0) ? pid->Kp / pid->Ki : 0.0;
    pid->Td = (pid->Kp != 0.0) ? pid->Kd / pid->Kp : 0.0;
    pid->N = 0.0;
    pid->omega_180 = 2.0 * M_PI / Tu;
    pid->ultimate_gain = Ku;
    pid->ultimate_period = Tu;
    return pid;
}

PIDController *pid_zn_some_overshoot(const TransferFunction *plant,
                                       const char *type) {
    if (plant == NULL || type == NULL) return NULL;
    double Ku, Tu;
    if (pid_zn_ultimate_gain(plant, &Ku, &Tu) != 0) return NULL;

    PIDController *pid = (PIDController *)malloc(sizeof(PIDController));
    if (!pid) return NULL;
    memset(pid, 0, sizeof(PIDController));

    if (strcmp(type, "P") == 0) {
        pid->Kp = 0.35 * Ku;
    } else if (strcmp(type, "PI") == 0) {
        pid->Kp = 0.33 * Ku;
        pid->Ki = pid->Kp / (Tu / 2.0);
    } else if (strcmp(type, "PID") == 0) {
        pid->Kp = 0.33 * Ku;
        double Ti = Tu / 2.0;
        double Td = Tu / 3.0;
        pid->Ki = pid->Kp / Ti;
        pid->Kd = pid->Kp * Td;
    } else { free(pid); return NULL; }
    pid->Ti = (pid->Ki != 0.0) ? pid->Kp / pid->Ki : 0.0;
    pid->Td = (pid->Kp != 0.0) ? pid->Kd / pid->Kp : 0.0;
    pid->omega_180 = 2.0 * M_PI / Tu;
    pid->ultimate_gain = Ku;
    pid->ultimate_period = Tu;
    return pid;
}

PIDController *pid_zn_no_overshoot(const TransferFunction *plant,
                                     const char *type) {
    if (plant == NULL || type == NULL) return NULL;
    double Ku, Tu;
    if (pid_zn_ultimate_gain(plant, &Ku, &Tu) != 0) return NULL;

    PIDController *pid = (PIDController *)malloc(sizeof(PIDController));
    if (!pid) return NULL;
    memset(pid, 0, sizeof(PIDController));

    if (strcmp(type, "P") == 0) {
        pid->Kp = 0.2 * Ku;
    } else if (strcmp(type, "PI") == 0) {
        pid->Kp = 0.2 * Ku;
        pid->Ki = pid->Kp / (Tu / 2.0);
    } else if (strcmp(type, "PID") == 0) {
        pid->Kp = 0.2 * Ku;
        double Ti = Tu / 2.0;
        double Td = Tu / 3.0;
        pid->Ki = pid->Kp / Ti;
        pid->Kd = pid->Kp * Td;
    } else { free(pid); return NULL; }
    pid->Ti = (pid->Ki != 0.0) ? pid->Kp / pid->Ki : 0.0;
    pid->Td = (pid->Kp != 0.0) ? pid->Kd / pid->Kp : 0.0;
    pid->omega_180 = 2.0 * M_PI / Tu;
    pid->ultimate_gain = Ku;
    pid->ultimate_period = Tu;
    return pid;
}

/* ─── Phase Margin Based PID Design ───────────────────────── */

PIDController *pid_pm_design(const TransferFunction *plant,
                               double omega_c, double PM_desired,
                               double alpha, double beta) {
    if (plant == NULL || omega_c <= 0.0 || PM_desired <= 0.0) return NULL;
    if (alpha <= 0.0) alpha = 10.0;
    if (beta <= 0.0) beta = 0.2;

    /* Plant frequency response at desired crossover */
    double plant_mag = tf_eval_magnitude(plant, omega_c);
    double plant_phase = tf_eval_phase(plant, omega_c);

    if (plant_mag < 1e-15) return NULL;

    /* Required PID contribution */
    double C_mag = 1.0 / plant_mag;
    double C_phase = PM_desired - M_PI - plant_phase;

    /* C(jw) = Kp + Ki/(jw) + Kd*(jw) = Kp + j*(Kd*w - Ki/w) */
    /* |C| = sqrt(Kp^2 + (Kd*w - Ki/w)^2) = C_mag */
    /* arg(C) = atan2(Kd*w - Ki/w, Kp) = C_phase */

    double Kp = C_mag * cos(C_phase);
    double imag_part = C_mag * sin(C_phase);

    /* imag_part = Kd*wc - Ki/wc */
    /* Choose Ti = alpha/wc, so Ki = Kp*wc/alpha */
    double Ti = alpha / omega_c;
    double Ki = Kp / Ti;

    /* Then Kd*wc - Ki/wc = imag_part => Kd = (imag_part + Ki/wc)/wc */
    double Kd = (imag_part + Ki / omega_c) / omega_c;

    /* Optional: use beta to set derivative time constant */
    /* Td = beta/wc; Kd = Kp * Td */
    if (beta > 0.0) {
        double Td_target = beta / omega_c;
        double Kd_target = Kp * Td_target;
        /* Blend computed Kd with target Kd */
        Kd = 0.5 * (Kd + Kd_target);
    }

    /* Sanity checks */
    if (Kp < 0.0) Kp = fabs(Kp);
    if (Ki < 0.0) Ki = fabs(Ki);

    PIDController *pid = pid_create(Kp, Ki, Kd);
    return pid;
}

PIDController *pid_pm_design_auto(const TransferFunction *plant,
                                    double omega_c, double PM_desired) {
    /* Auto-select alpha and beta based on plant type */
    /* For typical servo: alpha = 10, beta = 0.15 */
    double alpha = 10.0;
    double beta = 0.15;

    /* Check if plant has integrator */
    int plant_type = 0;
    if (plant) {
        for (int i = 0; i < plant->n_poles; i++) {
            if (fabs(plant->poles_real[i]) < 1e-12 &&
                fabs(plant->poles_imag[i]) < 1e-12)
                plant_type = 1;
        }
    }
    /* For plants without integrator, use larger alpha */
    if (plant_type == 0) alpha = 15.0;

    return pid_pm_design(plant, omega_c, PM_desired, alpha, beta);
}

/* ─── Derivative Filter ───────────────────────────────────── */

void pid_set_filter(PIDController *pid, double N) {
    if (pid == NULL) return;
    pid->N = N;
}

double pid_freq_magnitude_filtered(const PIDController *pid, double omega) {
    if (pid == NULL) return 0.0;
    if (pid->N <= 0.0) return pid_freq_magnitude(pid, omega);
    /* Filtered PID: C(s) = Kp + Ki/s + Kd*s/(1+s/N) */
    /* C(jw) = Kp + Ki/(jw) + Kd*jw/(1+jw/N) */
    double complex filt = (I * omega) / (1.0 + I * omega / pid->N);
    double complex val = pid->Kp + pid->Ki / (I * omega) + pid->Kd * filt;
    return cabs(val);
}

double pid_freq_phase_filtered(const PIDController *pid, double omega) {
    if (pid == NULL) return 0.0;
    if (pid->N <= 0.0) return pid_freq_phase(pid, omega);
    double complex filt = (I * omega) / (1.0 + I * omega / pid->N);
    double complex val = pid->Kp + pid->Ki / (I * omega) + pid->Kd * filt;
    return carg(val);
}

/* ─── PID Construction and Utilities ──────────────────────── */

PIDController *pid_create(double Kp, double Ki, double Kd) {
    PIDController *pid = (PIDController *)malloc(sizeof(PIDController));
    if (!pid) return NULL;
    memset(pid, 0, sizeof(PIDController));
    pid->Kp = Kp;
    pid->Ki = Ki;
    pid->Kd = Kd;
    pid->Ti = (Ki != 0.0) ? Kp / Ki : 0.0;
    pid->Td = (Kp != 0.0) ? Kd / Kp : 0.0;
    pid->N = 0.0;
    return pid;
}

void pid_free(PIDController *pid) {
    free(pid);
}

PIDController *pid_copy(const PIDController *pid) {
    if (!pid) return NULL;
    PIDController *copy = pid_create(pid->Kp, pid->Ki, pid->Kd);
    if (copy) {
        copy->N = pid->N;
        copy->omega_180 = pid->omega_180;
        copy->ultimate_gain = pid->ultimate_gain;
        copy->ultimate_period = pid->ultimate_period;
    }
    return copy;
}

TransferFunction *pid_to_tf(const PIDController *pid, int ideal) {
    if (!pid) return NULL;
    if (ideal || pid->N <= 0.0)
        return tf_create_pid_freq(pid->Kp, pid->Ki, pid->Kd);
    /* Filtered PID: C(s) = Kp + Ki/s + Kd*s/(1+s/N) */
    /* = (Kp*s*(1+s/N) + Ki*(1+s/N) + Kd*s^2) / (s*(1+s/N)) */
    /* Numerator: (Kd + Kp/N)*s^2 + (Kp + Ki/N)*s + Ki */
    /* Denominator: s^2/N + s */
    double a2 = pid->Kd + pid->Kp / pid->N;
    double a1 = pid->Kp + pid->Ki / pid->N;
    double a0 = pid->Ki;
    double num_coeffs[] = {a0, a1, a2};
    double den_coeffs[] = {0.0, 1.0, 1.0 / pid->N};
    Polynomial *num = poly_create_from_array(num_coeffs, 2);
    Polynomial *den = poly_create_from_array(den_coeffs, 2);
    if (!num || !den) { poly_free(num); poly_free(den); return NULL; }
    TransferFunction *tf = tf_create_empty();
    if (!tf) { poly_free(num); poly_free(den); return NULL; }
    tf->num = num;
    tf->den = den;
    tf->poly_form_valid = 1;
    return tf;
}

void pid_print(const PIDController *pid) {
    if (!pid) { printf("PID: NULL\n"); return; }
    printf("==== PID CONTROLLER ====\n");
    printf("  Kp=%.6g  Ki=%.6g  Kd=%.6g\n", pid->Kp, pid->Ki, pid->Kd);
    printf("  Ti=%.6g  Td=%.6g  N=%.6g\n", pid->Ti, pid->Td, pid->N);
    if (pid->ultimate_gain > 0.0) {
        printf("  Ku=%.4f  Tu=%.4f  w180=%.4f\n",
               pid->ultimate_gain, pid->ultimate_period, pid->omega_180);
    }
    printf("  C(s) = %.6g + %.6g/s + %.6g s", pid->Kp, pid->Ki, pid->Kd);
    if (pid->N > 0.0) printf(" / (1 + s/%.4g)", pid->N);
    printf("\n========================\n");
}

void pid_print_freq_summary(const PIDController *pid) {
    if (!pid) return;
    printf("==== PID FREQUENCY SUMMARY ====\n");
    printf("  Kp=%.4g (flat magnitude)\n", pid->Kp);
    if (pid->Ki > 0.0) {
        double w_i = pid->Ki / pid->Kp;
        printf("  Ki action: -20 dB/dec below %.4f rad/s\n", w_i);
        printf("             -90 deg phase below %.4f rad/s\n", w_i / 10.0);
    }
    if (pid->Kd > 0.0) {
        double w_d = pid->Kp / pid->Kd;
        printf("  Kd action: +20 dB/dec above %.4f rad/s\n", w_d);
        printf("             +90 deg phase above %.4f rad/s\n", w_d * 10.0);
        if (pid->N > 0.0)
            printf("  Derivative filter: -20 dB/dec above %.4f rad/s\n", pid->N);
    }
    printf("  Mid-band phase: %+.2f deg\n",
           pid_freq_phase(pid, 1.0) * 180.0 / M_PI);
    printf("================================\n");
}

void pid_compare_methods(const TransferFunction *plant,
                          double omega_c, double PM_desired) {
    if (!plant) return;
    printf("==== PID METHOD COMPARISON ====\n");

    /* ZN Classic */
    PIDController *zn = pid_zn_classic(plant, "PID");
    if (zn) {
        printf("Ziegler-Nichols Classic:\n");
        printf("  Kp=%.4g Ki=%.4g Kd=%.4g\n", zn->Kp, zn->Ki, zn->Kd);
        pid_free(zn);
    }

    /* ZN No Overshoot */
    PIDController *zn_no = pid_zn_no_overshoot(plant, "PID");
    if (zn_no) {
        printf("Ziegler-Nichols No Overshoot:\n");
        printf("  Kp=%.4g Ki=%.4g Kd=%.4g\n", zn_no->Kp, zn_no->Ki, zn_no->Kd);
        pid_free(zn_no);
    }

    /* Phase Margin Method */
    PIDController *pm = pid_pm_design_auto(plant, omega_c, PM_desired);
    if (pm) {
        printf("Phase Margin (PM=%.1f deg, wc=%.2f):\n",
               PM_desired * 180.0 / M_PI, omega_c);
        printf("  Kp=%.4g Ki=%.4g Kd=%.4g\n", pm->Kp, pm->Ki, pm->Kd);
        pid_free(pm);
    }

    printf("===============================\n");
}

int pid_robustness_metrics(const PIDController *pid,
                            const TransferFunction *plant,
                            const double *omegas, size_t n,
                            double *Ms, double *Mt, double *delay_margin) {
    if (!pid || !plant || !omegas || n < 2) return -1;

    TransferFunction *c_tf = pid_to_tf(pid, 1);
    TransferFunction *loop = tf_series(plant, c_tf);
    tf_free(c_tf);
    if (!loop) return -1;

    double max_S = 0.0, max_T = 0.0;
    for (size_t i = 0; i < n; i++) {
        double complex L = tf_eval_complex(loop, omegas[i]);
        double complex S = 1.0 / (1.0 + L);
        double complex T_val = L / (1.0 + L);
        double Smag = cabs(S);
        double Tmag = cabs(T_val);
        if (Smag > max_S) max_S = Smag;
        if (Tmag > max_T) max_T = Tmag;
    }

    /* Find crossover for delay margin */
    double pm = 0.0, gm = 0.0, wc = 0.0;
    FrequencyResponse *L_fr = freqresp_alloc(n);
    if (L_fr) {
        tf_frequency_response(loop, omegas, n, L_fr);
        double w180;
        compute_loop_margins(L_fr, n, &pm, &gm, &wc, &w180);
        freqresp_free(L_fr);
    }

    if (Ms) *Ms = max_S;
    if (Mt) *Mt = max_T;
    if (delay_margin) *delay_margin = (wc > 1e-15) ? pm / wc : -1.0;

    tf_free(loop);
    return 0;
}
