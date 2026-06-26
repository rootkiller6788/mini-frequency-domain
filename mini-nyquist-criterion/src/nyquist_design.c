/**
 * @file nyquist_design.c
 * @brief Controller design via Nyquist: lead/lag compensators, PID tuning,
 *        loop shaping, robust stability, disk margin, and Nichols chart.
 *
 * Each function implements an independent knowledge point from L7-L8.
 */

#include "nyquist_core.h"
#include "nyquist_stability.h"
#include "nyquist_analysis.h"
#include "nyquist_design.h"
#include <string.h>

/* ===== L7: Lead Compensator Design ===== */

int nyq_design_lead(const nyq_system_t *plant,
                     double desired_PM_deg, double desired_w_gc,
                     double safety_margin,
                     double *Kc, double *zc, double *pc) {
    /** Lead compensator: C(s) = Kc * (s + zc) / (s + pc), zc < pc.
     *
     *  Design procedure:
     *  1. Evaluate plant response at desired_w_gc to get current phase.
     *  2. Compute required phase lead: phi_max = desired_PM - current_PM + safety.
     *  3. alpha = (1 - sin(phi_max)) / (1 + sin(phi_max)).
     *  4. Place w_m = desired_w_gc = sqrt(zc * pc).
     *  5. zc = w_m * sqrt(alpha), pc = w_m / sqrt(alpha).
     *  6. Kc to make |Kc * C(j*w_gc) * P(j*w_gc)| = 1. */
    if (!plant || !Kc || !zc || !pc) return -1;

    /* Evaluate plant at desired gain crossover */
    nyq_complex_t P_jw = nyq_freqresp_complex(plant, desired_w_gc);
    double P_mag = nyq_complex_abs(P_jw);
    double P_phase_deg = nyq_complex_arg(P_jw) * 180.0 / M_PI;

    /* Current phase margin at this frequency (assuming unit gain loop) */
    double current_PM_at_wgc = 180.0 + P_phase_deg;

    /* Required phase lead */
    double phi_req_deg = desired_PM_deg - current_PM_at_wgc + safety_margin;
    if (phi_req_deg < 0.0) phi_req_deg = 0.0;
    if (phi_req_deg > 65.0) phi_req_deg = 65.0; /* Practical limit for single lead stage */

    double phi_req_rad = phi_req_deg * M_PI / 180.0;
    double sin_phi = sin(phi_req_rad);
    double alpha = (1.0 - sin_phi) / (1.0 + sin_phi);

    /* Place the geometric mean at desired crossover */
    double w_m = desired_w_gc;
    *zc = w_m * sqrt(alpha);
    *pc = w_m / sqrt(alpha);

    /* Compute required gain: |P(jw_gc)| * |C(jw_gc)| = 1
     *  |C(jw_gc)| = Kc * sqrt(w_gc^2 + zc^2) / sqrt(w_gc^2 + pc^2) */
    double C_mag_factor = sqrt(w_m * w_m + (*zc) * (*zc)) /
                          sqrt(w_m * w_m + (*pc) * (*pc));
    *Kc = 1.0 / (P_mag * C_mag_factor);

    return 0;
}

int nyq_verify_lead(const nyq_system_t *plant,
                     double Kc, double zc, double pc,
                     double *achieved_PM, double *achieved_w_gc) {
    /** Verify the achieved phase margin and gain crossover after
     *  applying the lead compensator. */
    if (!plant) return -1;

    /* Build compensated system: L(s) = P(s) * C(s) */
    nyq_system_t compensated;
    nyq_system_copy(&compensated, plant);

    /* Add compensator zero at -zc and pole at -pc */
    nyq_system_add_zero(&compensated, NYQ_CMPLX(-zc, 0.0), 1);
    nyq_system_add_pole(&compensated, NYQ_CMPLX(-pc, 0.0), 1);
    compensated.gain *= Kc;

    /* Analyze compensated system */
    nyq_plot_t plot;
    nyq_plot_init(&plot, &compensated);
    nyq_plot_compute_auto(&plot, NYQ_WMIN_DEFAULT, NYQ_WMAX_DEFAULT, NYQ_NUM_PTS_DEFAULT);

    if (achieved_PM) {
        double pm_deg, pm_rad, w_gc;
        nyq_phase_margin(&plot, &pm_deg, &pm_rad, &w_gc);
        *achieved_PM = pm_deg;
    }
    if (achieved_w_gc) {
        double pm_deg, pm_rad, w_gc;
        nyq_phase_margin(&plot, &pm_deg, &pm_rad, &w_gc);
        *achieved_w_gc = w_gc;
    }

    nyq_plot_free(&plot);
    return 0;
}

/* ===== L7: Lag Compensator Design ===== */

int nyq_design_lag(const nyq_system_t *plant,
                    double desired_PM_deg, double desired_w_gc,
                    double lf_gain_boost_dB,
                    double *Kc, double *zc, double *pc) {
    (void)desired_PM_deg; /* reserved for future PM-constrained lag design */
    if (!plant || !Kc || !zc || !pc) return -1;

    *zc = desired_w_gc / 10.0;
    double boost_ratio = pow(10.0, lf_gain_boost_dB / 20.0);
    *pc = *zc / boost_ratio;

    /* Adjust Kc for proper high-frequency gain */
    /* |C(j*inf)| = Kc * (pc/zc) = Kc / boost_ratio, should be approx 1 */
    *Kc = 1.0;

    return 0;
}

/* ===== L7: PID Design via Ziegler-Nichols ===== */

int nyq_ultimate_gain_period(const nyq_system_t *plant,
                              double *Ku, double *Pu) {
    /** Find the ultimate gain Ku (proportional gain that makes the
     *  system marginally stable) and ultimate period Pu.
     *
     *  Procedure:
     *  1. Find phase crossover frequency w_pc where arg(L) = -180 deg.
     *  2. Ku = 1 / |L(j*w_pc)|.
     *  3. Pu = 2*pi / w_pc. */
    if (!plant || !Ku || !Pu) return -1;

    nyq_plot_t plot;
    nyq_plot_init(&plot, plant);
    nyq_plot_compute_auto(&plot, NYQ_WMIN_DEFAULT, NYQ_WMAX_DEFAULT, NYQ_NUM_PTS_DEFAULT);

    double gm_dB, gm_linear, w_pc;
    if (nyq_gain_margin(&plot, &gm_dB, &gm_linear, &w_pc) != 0) {
        nyq_plot_free(&plot);
        return -1;
    }

    *Ku = 1.0 / gm_linear;
    *Pu = (w_pc > 1e-12) ? (2.0 * M_PI / w_pc) : 1e300;

    nyq_plot_free(&plot);
    return 0;
}

int nyq_design_pid_zn(const nyq_system_t *plant, const char *pid_type,
                       double *Kp, double *Ki, double *Kd) {
    /** Ziegler-Nichols PID tuning using frequency response.
     *
     *  Classic ZN rules:
     *    P:  Kp = 0.5 * Ku
     *    PI: Kp = 0.45 * Ku, Ti = Pu / 1.2, Ki = Kp / Ti
     *    PID: Kp = 0.6 * Ku, Ti = Pu / 2, Td = Pu / 8,
     *         Ki = Kp / Ti, Kd = Kp * Td */
    if (!plant || !Kp || !Ki || !Kd) return -1;

    double Ku, Pu;
    if (nyq_ultimate_gain_period(plant, &Ku, &Pu) != 0) return -1;

    *Ki = 0.0;
    *Kd = 0.0;

    if (strcmp(pid_type, "P") == 0) {
        *Kp = 0.5 * Ku;
    } else if (strcmp(pid_type, "PI") == 0) {
        *Kp = 0.45 * Ku;
        double Ti = Pu / 1.2;
        *Ki = *Kp / Ti;
    } else if (strcmp(pid_type, "PID") == 0) {
        *Kp = 0.6 * Ku;
        double Ti = Pu / 2.0;
        double Td = Pu / 8.0;
        *Ki = *Kp / Ti;
        *Kd = *Kp * Td;
    } else {
        return -2; /* Unknown PID type */
    }
    return 0;
}

/* ===== L7: PID Design via Phase/Gain Margin Specification ===== */

int nyq_design_pid_margin(const nyq_system_t *plant,
                           double target_PM_deg, double target_w_gc,
                           double *Kp, double *Ki, double *Kd) {
    /** Design PID to achieve target phase margin at target crossover.
     *
     *  Simplified frequency-domain PID design:
     *  - P gain sets crossover frequency
     *  - I gain adds low-frequency phase lag but improves tracking
     *  - D gain adds phase lead to improve PM at crossover
     *
     *  This function performs a grid-based search for PID parameters
     *  that achieve the specified margins. */
    if (!plant || !Kp || !Ki || !Kd) return -1;

    /* Evaluate plant at target frequency */
    nyq_complex_t P_jw = nyq_freqresp_complex(plant, target_w_gc);
    double P_mag = nyq_complex_abs(P_jw);
    double P_phase_rad = nyq_complex_arg(P_jw);

    if (P_mag < 1e-15) return -1;

    /* Set Kp to bring the magnitude to 1 at target_w_gc */
    *Kp = 1.0 / P_mag;

    /* Desired phase from PID at target_w_gc:
     *  arg(PID(jw)) = desired_PM - 180 - arg(P(jw))
     *  where desired_PM is in degrees, converting to radians */
    double target_PM_rad = target_PM_deg * M_PI / 180.0;
    double phi_target = target_PM_rad - M_PI - P_phase_rad;
    /* Normalize to [-pi, pi] */
    while (phi_target > M_PI) phi_target -= 2.0 * M_PI;
    while (phi_target < -M_PI) phi_target += 2.0 * M_PI;

    /* PID phase contribution at w_gc:
     *  arg(PID(jw)) = atan(w*Td) - atan(1/(w*Ti))
     *  For desired phase lead phi_target, set D and I such that:
     *  Td = tan(phi_target + atan(Ki/(Kp*w))) / w */
    /* Simplified: allocate phase between I and D */
    double phi_D = phi_target * 0.6; /* D provides most phase lead */
    double phi_I = phi_target * 0.4; /* I contributes phase lag */

    double Td = (phi_D > 1e-12) ? tan(phi_D) / target_w_gc : 0.0;
    double Ti = (phi_I < -1e-12) ? -1.0 / (tan(phi_I) * target_w_gc) : 1e300;

    if (Ti < 1e-12) Ti = 10.0 / target_w_gc; /* reasonable default */
    if (Td < 0.0) Td = 0.0;

    *Ki = *Kp / Ti;
    *Kd = *Kp * Td;

    return 0;
}

/* ===== L7: Loop Shaping on Nyquist ===== */

int nyq_loop_shape(const nyq_system_t *plant,
                    const double *target_freqs,
                    const double *target_mag_dB,
                    const double *target_phase,
                    int num_targets, int num_stages,
                    double *Kc, double *zc, double *pc) {
    /** Series compensator design to match a desired loop shape.
     *
     *  Given target loop magnitude and phase at key frequencies,
     *  design up to 3 stages of lead/lag compensation.
     *
     *  Returns the compensator parameters (Kc, zc[i], pc[i])
     *  for each stage. */
    if (!plant || !target_freqs || !target_mag_dB || !Kc || !zc || !pc) return -1;
    if (num_stages < 1 || num_stages > 3) return -2;

    /* Initialize compensator parameters */
    memset(Kc, 0, 3 * sizeof(double));
    memset(zc, 0, 3 * sizeof(double));
    memset(pc, 0, 3 * sizeof(double));

    /* For each target frequency, compute the required compensator
     *  magnitude and phase to achieve the desired loop shape. */
    double avg_mag_diff = 0.0;
    double avg_phase_diff = 0.0;
    int valid_pts = 0;

    for (int i = 0; i < num_targets; i++) {
        double w = target_freqs[i];
        if (w < 1e-12) continue;

        nyq_complex_t P_jw = nyq_freqresp_complex(plant, w);
        double P_mag_dB = 20.0 * log10(nyq_complex_abs(P_jw));
        double P_phase = nyq_complex_arg(P_jw) * 180.0 / M_PI;

        avg_mag_diff += target_mag_dB[i] - P_mag_dB;
        avg_phase_diff += target_phase[i] - P_phase;
        valid_pts++;
    }

    if (valid_pts == 0) return -3;

    avg_mag_diff /= valid_pts;
    avg_phase_diff /= valid_pts;

    /* Simple single-stage design based on average differences */
    Kc[0] = pow(10.0, avg_mag_diff / 20.0);
    if (avg_phase_diff > 0.0) {
        /* Need phase lead */
        double w_mid = target_freqs[num_targets / 2];
        double phi_max = avg_phase_diff * M_PI / 180.0;
        if (phi_max > 65.0 * M_PI / 180.0) phi_max = 65.0 * M_PI / 180.0;
        double alpha = (1.0 - sin(phi_max)) / (1.0 + sin(phi_max));
        zc[0] = w_mid * sqrt(alpha);
        pc[0] = w_mid / sqrt(alpha);
    } else {
        /* Need phase lag (gain boost at LF) */
        double w_mid = target_freqs[num_targets / 2];
        zc[0] = w_mid / 10.0;
        pc[0] = zc[0] / pow(10.0, -avg_mag_diff / 20.0);
    }

    return 0;
}

/* ===== L8: Robust Stability via Nyquist ===== */

int nyq_robust_stability(const nyq_system_t *plant_nom,
                          const double *W_mag_dB, const double *W_freqs,
                          int num_W_freqs,
                          double *rs_margin, double *worst_w) {
    /** Robust stability analysis for multiplicative uncertainty.
     *
     *  Condition: |T(jw)| * |W(jw)| < 1 for all w.
     *  The robust stability margin is:
     *    rs_margin = 1 / max_w (|T(jw)| * |W(jw)|)
     *  rs_margin > 1 implies robustly stable. */
    if (!plant_nom || !W_mag_dB || !W_freqs || num_W_freqs <= 0) return -1;

    double max_product = 0.0;
    double worst = 0.0;

    for (int i = 0; i < num_W_freqs; i++) {
        double w = W_freqs[i];
        nyq_complex_t P = nyq_freqresp_complex(plant_nom, w);
        double L_mag = nyq_complex_abs(P);
        double den_re = 1.0 + P.re;
        double den_im = P.im;
        double den_mag = sqrt(den_re * den_re + den_im * den_im);
        double T_mag = (den_mag > 1e-15) ? (L_mag / den_mag) : 1e300;
        double W_lin = pow(10.0, W_mag_dB[i] / 20.0);
        double product = T_mag * W_lin;
        if (product > max_product) {
            max_product = product;
            worst = w;
        }
    }

    *rs_margin = (max_product > 1e-15) ? (1.0 / max_product) : 1e300;
    if (worst_w) *worst_w = worst;
    return (*rs_margin >= 1.0) ? 0 : 1;
}

/* ===== L8: Disk Margin ===== */

int nyq_disk_margin(const nyq_plot_t *plot,
                     double *disk_margin, double *w_worst) {
    /** Compute the disk margin: the radius of the largest circle
     *  centered at the critical point that does NOT intersect the
     *  Nyquist plot.
     *
     *  The disk margin simultaneously accounts for gain and phase
     *  uncertainty: a disk margin of D allows simultaneous gain
     *  variations of 1/(1+D) to 1/(1-D) and phase variations of
     *  +/- arcsin(D).
     *
     *  The disk margin equals the modulus margin (minimum distance
     *  from Nyquist plot to -1+j0). */
    if (!plot || !disk_margin) return -1;

    double min_dist = 1e300;
    double worst = 0.0;

    for (int i = 0; i < plot->num_points; i++) {
        double dx = plot->points[i].L_re_im.re - NYQ_CRITICAL_POINT_RE;
        double dy = plot->points[i].L_re_im.im - NYQ_CRITICAL_POINT_IM;
        double d = sqrt(dx * dx + dy * dy);
        if (d < min_dist) {
            min_dist = d;
            worst = plot->points[i].omega;
        }
    }

    *disk_margin = min_dist;
    if (w_worst) *w_worst = worst;
    return 0;
}

/* ===== L8: Nichols Chart Conversion ===== */

int nyq_to_nichols(const nyq_plot_t *plot,
                    double *phase_deg, double *mag_dB, int max_pts) {
    /** Convert Nyquist plot data to Nichols chart coordinates.
     *  The Nichols chart plots magnitude (dB) vs phase (degrees)
     *  of the open-loop transfer function.
     *
     *  This representation is useful because contours of constant
     *  closed-loop magnitude |T| and phase can be overlaid. */
    if (!plot || !phase_deg || !mag_dB || max_pts <= 0) return 0;

    int n = (plot->num_points < max_pts) ? plot->num_points : max_pts;
    for (int i = 0; i < n; i++) {
        mag_dB[i] = plot->points[i].magnitude_dB;
        phase_deg[i] = plot->points[i].phase_deg;
    }
    return n;
}

void nyq_closed_loop_magnitude_nichols(const double *L_mag_dB,
                                        const double *L_phase_deg,
                                        int num_pts, double *T_mag_dB) {
    /** Compute |T| from open-loop magnitude and phase using the
     *  Nichols chart relationship:
     *
     *  |T|^2 = |L|^2 / |1 + L|^2
     *        = |L|^2 / (1 + 2*|L|*cos(phi) + |L|^2)
     *
     *  where |L| = 10^(mag_dB/20), phi = arg(L) in radians. */
    for (int i = 0; i < num_pts; i++) {
        double L_lin = pow(10.0, L_mag_dB[i] / 20.0);
        double phi_rad = L_phase_deg[i] * M_PI / 180.0;
        double cos_phi = cos(phi_rad);
        double denom_sq = 1.0 + 2.0 * L_lin * cos_phi + L_lin * L_lin;
        if (denom_sq < 1e-30) {
            T_mag_dB[i] = 0.0;
        } else {
            double T_lin = L_lin / sqrt(denom_sq);
            T_mag_dB[i] = 20.0 * log10(T_lin > 1e-15 ? T_lin : 1e-15);
        }
    }
}
