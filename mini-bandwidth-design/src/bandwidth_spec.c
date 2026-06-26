/**
 * bandwidth_spec.c — Bandwidth Specification Implementation
 *
 * Implements bandwidth specification construction, validation,
 * consistency checking, and bandwidth constraint analysis.
 *
 * Knowledge Levels:
 *   L1: BandwidthSpec type construction and defaults
 *   L2: Performance-robustness trade-off encoded in constraints
 *   L5: Specification validation and feasibility analysis
 */
#include "bandwidth_spec.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===================================================================
 * L1: Default Specification
 * =================================================================== */

BandwidthSpec bandwidth_spec_default(void)
{
    BandwidthSpec spec;
    memset(&spec, 0, sizeof(spec));

    /* Sensible defaults for a typical motion control system */
    spec.omega_B_min    = 0.1;
    spec.omega_B_max    = 100.0;
    spec.omega_B_target = 10.0;
    spec.omega_c_min    = 0.1;
    spec.omega_c_max    = 100.0;

    spec.settling_time_max  = 1.0;    /* 1 second */
    spec.rise_time_max      = 0.3;    /* 300 ms */
    spec.overshoot_max_pct  = 20.0;   /* 20% */

    spec.phase_margin_min = 45.0;     /* 45 degrees */
    spec.gain_margin_min  = 6.0;      /* 6 dB */
    spec.Ms_max           = 2.0;      /* sensitivity peak */
    spec.Mt_max           = 1.5;      /* complementary sensitivity peak */
    spec.noise_atten_dB   = 20.0;     /* 20 dB noise attenuation */
    spec.noise_freq       = 200.0;    /* noise at 200 rad/s */

    spec.actuator_bw  = 500.0;        /* fast actuator */
    spec.sensor_bw    = 1000.0;       /* fast sensor */
    spec.delay_max    = 0.001;        /* 1 ms delay */
    spec.rhp_zero_min = -1.0;         /* negative = no RHP zero */
    spec.rhp_pole_min = -1.0;         /* negative = no RHP pole */

    spec.sample_time = 0.001;         /* 1 kHz sampling */

    spec.w_perf[0] = 1.0;   /* tracking weight */
    spec.w_perf[1] = 1.0;   /* disturbance weight */
    spec.w_perf[2] = 0.5;   /* noise weight */
    spec.w_perf[3] = 0.5;   /* control effort weight */
    spec.w_robust[0] = 1.0; /* stability weight */
    spec.w_robust[1] = 1.0; /* margin weight */
    spec.w_robust[2] = 0.8; /* uncertainty weight */

    spec.objective  = BW_OBJ_BALANCED;
    spec.metric     = BW_3DB;
    spec.is_causal  = 1;
    spec.is_feasible = 1;

    return spec;
}

/* ===================================================================
 * L1: Specification from Time-Domain Constraints
 * =================================================================== */

BandwidthSpec bandwidth_spec_from_time(
    double settling_time_max,
    double rise_time_max,
    double overshoot_max_pct,
    double damping_estimate)
{
    BandwidthSpec spec = bandwidth_spec_default();

    if (damping_estimate <= 0.0 || damping_estimate > 1.0) {
        damping_estimate = 0.7; /* typical well-damped design */
    }

    /* Settling time constraint (2% criterion):
     *   t_s ≈ 4/(ζ·ω_n)  →  ω_n ≥ 4/(ζ·t_s)
     *   For ω_B ≈ ω_n at moderate ζ:
     *   ω_B_min ≥ 4/(ζ·t_s_max)
     */
    if (settling_time_max > 0.0) {
        spec.omega_B_min = 4.0 / (damping_estimate * settling_time_max);
        spec.settling_time_max = settling_time_max;
    }

    /* Rise time constraint:
     *   t_r ≈ 1.8/ω_n  →  ω_B_min ≥ 1.8/t_r_max
     */
    if (rise_time_max > 0.0) {
        double bw_from_rise = 1.8 / rise_time_max;
        if (bw_from_rise > spec.omega_B_min) {
            spec.omega_B_min = bw_from_rise;
        }
        spec.rise_time_max = rise_time_max;
    }

    /* Overshoot constraint → minimum damping:
     *   ζ ≥ |ln(M_p/100)| / √(π² + ln²(M_p/100))
     *   Then: ω_B_min from settling time using this ζ
     */
    if (overshoot_max_pct > 0.0 && overshoot_max_pct < 100.0) {
        double ln_mp = log(overshoot_max_pct / 100.0);
        double zeta_min = fabs(ln_mp) / sqrt(M_PI * M_PI + ln_mp * ln_mp);
        /* Recompute bandwidth with tighter damping */
        if (settling_time_max > 0.0) {
            double bw_from_overshoot = 4.0 / (zeta_min * settling_time_max);
            if (bw_from_overshoot > spec.omega_B_min) {
                spec.omega_B_min = bw_from_overshoot;
            }
        }
        spec.overshoot_max_pct = overshoot_max_pct;
    }

    /* Update target and min crossover */
    spec.omega_B_target = spec.omega_B_min * 1.5; /* some margin */
    spec.omega_c_min    = spec.omega_B_min * 0.8;
    spec.omega_c_max    = spec.omega_B_max;

    return spec;
}

/* ===================================================================
 * L1: Specification from Frequency-Domain Constraints
 * =================================================================== */

BandwidthSpec bandwidth_spec_from_freq(
    double phase_margin_min,
    double gain_margin_min,
    double Ms_max,
    double Mt_max,
    double omega_B_min,
    double omega_B_max)
{
    BandwidthSpec spec = bandwidth_spec_default();

    if (phase_margin_min > 0.0) spec.phase_margin_min = phase_margin_min;
    if (gain_margin_min  > 0.0) spec.gain_margin_min  = gain_margin_min;
    if (Ms_max           > 0.0) spec.Ms_max           = Ms_max;
    if (Mt_max           > 0.0) spec.Mt_max           = Mt_max;
    if (omega_B_min      > 0.0) spec.omega_B_min      = omega_B_min;
    if (omega_B_max      > 0.0) spec.omega_B_max      = omega_B_max;

    /* Crossover frequencies track bandwidth bounds */
    spec.omega_c_min = spec.omega_B_min * 0.8;
    spec.omega_c_max = spec.omega_B_max;
    spec.omega_B_target = spec.omega_B_min;

    return spec;
}

/* ===================================================================
 * L5: Specification Validation
 * =================================================================== */

int bandwidth_spec_validate(
    const BandwidthSpec *spec,
    char *conflict_msg,
    size_t msg_len)
{
    if (!spec || !conflict_msg || msg_len == 0) return 0;
    conflict_msg[0] = '\0';
    int valid = 1;

    /* Check 1: min ≤ target ≤ max */
    if (spec->omega_B_min > spec->omega_B_max) {
        if (strlen(conflict_msg) < msg_len - 1) {
            snprintf(conflict_msg + strlen(conflict_msg),
                     msg_len - strlen(conflict_msg),
                     "omega_B_min > omega_B_max (%.4g > %.4g); ",
                     spec->omega_B_min, spec->omega_B_max);
        }
        valid = 0;
    }

    if (spec->omega_B_target < spec->omega_B_min ||
        spec->omega_B_target > spec->omega_B_max) {
        if (strlen(conflict_msg) < msg_len - 1) {
            snprintf(conflict_msg + strlen(conflict_msg),
                     msg_len - strlen(conflict_msg),
                     "omega_B_target out of bounds; ");
        }
        valid = 0;
    }

    /* Check 2: Phase margin consistent with Ms_max.
     *   M_s,max ≥ 1 / sin(φ_m/2)
     *   → φ_m_min ≤ 2·arcsin(1/M_s,max)
     */
    double phi_from_Ms = 2.0 * asin(1.0 / spec->Ms_max) * 180.0 / M_PI;
    if (spec->phase_margin_min > phi_from_Ms + 1.0) {
        if (strlen(conflict_msg) < msg_len - 1) {
            snprintf(conflict_msg + strlen(conflict_msg),
                     msg_len - strlen(conflict_msg),
                     "phase_margin_min incompatible with Ms_max; ");
        }
        /* Not necessarily invalid, but a warning */
    }

    /* Check 3: Phase margin must be positive */
    if (spec->phase_margin_min <= 0.0 || spec->phase_margin_min >= 90.0) {
        if (strlen(conflict_msg) < msg_len - 1) {
            snprintf(conflict_msg + strlen(conflict_msg),
                     msg_len - strlen(conflict_msg),
                     "phase_margin_min unreasonable (%.1f deg); ",
                     spec->phase_margin_min);
        }
        valid = 0;
    }

    /* Check 4: Gain margin must be positive */
    if (spec->gain_margin_min <= 0.0) {
        if (strlen(conflict_msg) < msg_len - 1) {
            snprintf(conflict_msg + strlen(conflict_msg),
                     msg_len - strlen(conflict_msg),
                     "gain_margin_min must be positive; ");
        }
        valid = 0;
    }

    /* Check 5: Ms_max must be > 1 */
    if (spec->Ms_max <= 1.0) {
        if (strlen(conflict_msg) < msg_len - 1) {
            snprintf(conflict_msg + strlen(conflict_msg),
                     msg_len - strlen(conflict_msg),
                     "Ms_max must be > 1 (fundamental limitation); ");
        }
        valid = 0;
    }

    /* Check 6: Actuator BW compat with target BW */
    if (spec->actuator_bw > 0 && spec->omega_B_target > spec->actuator_bw * 0.5) {
        if (strlen(conflict_msg) < msg_len - 1) {
            snprintf(conflict_msg + strlen(conflict_msg),
                     msg_len - strlen(conflict_msg),
                     "target BW near actuator limit; ");
        }
    }

    /* Check 7: Delay compat with target BW: ω_B · τ < π/3 */
    if (spec->delay_max > 0) {
        double max_bw_from_delay = (M_PI / 3.0) / spec->delay_max;
        if (spec->omega_B_min > max_bw_from_delay) {
            if (strlen(conflict_msg) < msg_len - 1) {
                snprintf(conflict_msg + strlen(conflict_msg),
                         msg_len - strlen(conflict_msg),
                         "delay incompatible with min BW; ");
            }
            valid = 0;
        }
    }

    /* Check 8: Sampling compat: 1/T_s > 2·ω_B (Nyquist) */
    if (spec->sample_time > 0) {
        double nyquist_limit = M_PI / spec->sample_time; /* ω_Nyquist = π/T_s */
        if (spec->omega_B_max > nyquist_limit) {
            if (strlen(conflict_msg) < msg_len - 1) {
                snprintf(conflict_msg + strlen(conflict_msg),
                         msg_len - strlen(conflict_msg),
                         "target BW violates Nyquist (fs=%.1f Hz); ",
                         1.0 / spec->sample_time);
            }
            valid = 0;
        }
    }

    /* Check 9: RHP zero compat: ω_B < |z|/2 */
    if (spec->rhp_zero_min > 0.0 &&
        spec->omega_B_min > spec->rhp_zero_min / 2.0) {
        if (strlen(conflict_msg) < msg_len - 1) {
            snprintf(conflict_msg + strlen(conflict_msg),
                     msg_len - strlen(conflict_msg),
                     "RHP zero limits max BW; ");
        }
        valid = 0;
    }

    /* Check 10: RHP pole compat: ω_B > 2·|p| */
    if (spec->rhp_pole_min > 0.0 &&
        spec->omega_B_max < 2.0 * spec->rhp_pole_min) {
        if (strlen(conflict_msg) < msg_len - 1) {
            snprintf(conflict_msg + strlen(conflict_msg),
                     msg_len - strlen(conflict_msg),
                     "RHP pole demands higher min BW; ");
        }
        valid = 0;
    }

    return valid;
}

/* ===================================================================
 * L5: Feasible Bandwidth Interval
 * =================================================================== */

void bandwidth_spec_feasible_interval(
    const BandwidthSpec *spec,
    double *omega_min_out,
    double *omega_max_out)
{
    if (!spec || !omega_min_out || !omega_max_out) return;

    double min_bw = spec->omega_B_min;
    double max_bw = spec->omega_B_max;

    /* RHP pole demands higher bandwidth */
    if (spec->rhp_pole_min > 0.0) {
        double min_from_rhp_pole = 2.0 * spec->rhp_pole_min;
        if (min_from_rhp_pole > min_bw) {
            min_bw = min_from_rhp_pole;
        }
    }

    /* RHP zero limits bandwidth */
    if (spec->rhp_zero_min > 0.0) {
        double max_from_rhp_zero = spec->rhp_zero_min / 2.0;
        if (max_from_rhp_zero < max_bw) {
            max_bw = max_from_rhp_zero;
        }
    }

    /* Time delay limits bandwidth */
    if (spec->delay_max > 0.0) {
        double max_from_delay = (M_PI / 3.0) / spec->delay_max;
        if (max_from_delay < max_bw) {
            max_bw = max_from_delay;
        }
    }

    /* Actuator BW limits bandwidth */
    if (spec->actuator_bw > 0 && spec->actuator_bw < max_bw) {
        max_bw = spec->actuator_bw * 0.5;
    }

    /* Sensor BW limits bandwidth */
    if (spec->sensor_bw > 0 && spec->sensor_bw < max_bw) {
        max_bw = spec->sensor_bw * 0.5;
    }

    /* Noise attenuation requirement limits bandwidth */
    if (spec->noise_freq > 0 && spec->noise_atten_dB > 0) {
        /* For -40 dB/dec roll-off beyond crossover */
        double max_from_noise = spec->noise_freq *
            pow(10.0, -spec->noise_atten_dB / 40.0);
        if (max_from_noise < max_bw) {
            max_bw = max_from_noise;
        }
    }

    *omega_min_out = min_bw;
    *omega_max_out = max_bw;
}

/* ===================================================================
 * L5: Specification Check
 * =================================================================== */

int bandwidth_spec_check(
    const BandwidthSpec *spec,
    double omega_B,
    int *violations)
{
    if (!spec) return 0;
    int ok = 1;
    if (violations) memset(violations, 0, 8 * sizeof(int));

    if (omega_B < spec->omega_B_min) {
        ok = 0;
        if (violations) violations[0] = 1;
    }
    if (omega_B > spec->omega_B_max) {
        ok = 0;
        if (violations) violations[1] = 1;
    }
    /* More detailed checks would require frequency response data */
    return ok;
}

/* ===================================================================
 * L1: Print Specification
 * =================================================================== */

void bandwidth_spec_print(const BandwidthSpec *spec)
{
    if (!spec) { printf("BandwidthSpec: NULL\n"); return; }

    printf("=== Bandwidth Specification ===\n");
    printf("Bandwidth Bounds:  [%.4g, %.4g] rad/s  target=%.4g\n",
           spec->omega_B_min, spec->omega_B_max, spec->omega_B_target);
    printf("Crossover Bounds:  [%.4g, %.4g] rad/s\n",
           spec->omega_c_min, spec->omega_c_max);
    printf("\nTime-Domain Constraints:\n");
    printf("  Settling time max: %.4g s\n", spec->settling_time_max);
    printf("  Rise time max:     %.4g s\n", spec->rise_time_max);
    printf("  Overshoot max:     %.1f %%\n", spec->overshoot_max_pct);
    printf("\nFrequency-Domain Constraints:\n");
    printf("  Phase margin min:  %.1f deg\n", spec->phase_margin_min);
    printf("  Gain margin min:   %.1f dB\n", spec->gain_margin_min);
    printf("  Ms max:            %.2f\n", spec->Ms_max);
    printf("  Mt max:            %.2f\n", spec->Mt_max);
    printf("  Noise atten:       %.1f dB @ %.4g rad/s\n",
           spec->noise_atten_dB, spec->noise_freq);
    printf("\nPlant Constraints:\n");
    printf("  Actuator BW:       %.4g rad/s\n", spec->actuator_bw);
    printf("  Sensor BW:         %.4g rad/s\n", spec->sensor_bw);
    printf("  Delay max:         %.6g s\n", spec->delay_max);
    printf("  RHP zero (nearest): %.4g\n", spec->rhp_zero_min);
    printf("  RHP pole (nearest): %.4g\n", spec->rhp_pole_min);
    printf("  Sample time:       %.6g s\n", spec->sample_time);
    printf("\nWeights:\n");
    printf("  Perf:  [%.2f %.2f %.2f %.2f]\n",
           spec->w_perf[0], spec->w_perf[1],
           spec->w_perf[2], spec->w_perf[3]);
    printf("  Robust:[%.2f %.2f %.2f]\n",
           spec->w_robust[0], spec->w_robust[1], spec->w_robust[2]);
    printf("Feasible: %s\n", spec->is_feasible ? "YES" : "NO");
    printf("================================\n");
}

/* ===================================================================
 * L1: Clone Specification
 * =================================================================== */

BandwidthSpec bandwidth_spec_clone(const BandwidthSpec *spec)
{
    BandwidthSpec clone;
    if (spec) {
        memcpy(&clone, spec, sizeof(BandwidthSpec));
    } else {
        clone = bandwidth_spec_default();
    }
    return clone;
}

/* ===================================================================
 * L1: Merge Specifications
 * =================================================================== */

BandwidthSpec bandwidth_spec_merge(
    const BandwidthSpec *a,
    const BandwidthSpec *b)
{
    BandwidthSpec merged;

    if (!a && !b) return bandwidth_spec_default();
    if (!a) return bandwidth_spec_clone(b);
    if (!b) return bandwidth_spec_clone(a);

    memcpy(&merged, a, sizeof(BandwidthSpec));

    /* Take the tighter bound in each dimension */
    if (b->omega_B_min    > merged.omega_B_min)    merged.omega_B_min    = b->omega_B_min;
    if (b->omega_B_max    < merged.omega_B_max)    merged.omega_B_max    = b->omega_B_max;
    if (b->omega_B_target > merged.omega_B_target) merged.omega_B_target = b->omega_B_target;
    if (b->phase_margin_min > merged.phase_margin_min) merged.phase_margin_min = b->phase_margin_min;
    if (b->gain_margin_min  > merged.gain_margin_min)  merged.gain_margin_min  = b->gain_margin_min;
    if (b->Ms_max           < merged.Ms_max)           merged.Ms_max           = b->Ms_max;
    if (b->Mt_max           < merged.Mt_max)           merged.Mt_max           = b->Mt_max;

    /* Settling time: take the tighter (smaller) */
    if (b->settling_time_max > 0 &&
        b->settling_time_max < merged.settling_time_max)
        merged.settling_time_max = b->settling_time_max;

    /* Rise time: take the tighter (smaller) */
    if (b->rise_time_max > 0 &&
        b->rise_time_max < merged.rise_time_max)
        merged.rise_time_max = b->rise_time_max;

    /* Overshoot: take the tighter (smaller) */
    if (b->overshoot_max_pct > 0 &&
        b->overshoot_max_pct < merged.overshoot_max_pct)
        merged.overshoot_max_pct = b->overshoot_max_pct;

    /* Re-evaluate feasibility */
    char msg[256];
    merged.is_feasible = bandwidth_spec_validate(&merged, msg, sizeof(msg));

    return merged;
}