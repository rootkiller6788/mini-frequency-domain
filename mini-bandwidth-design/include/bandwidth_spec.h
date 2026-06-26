/**
 * bandwidth_spec.h — Bandwidth Design Specification Types
 *
 * Defines the specification language for control system bandwidth design.
 * Bandwidth ω_B is the frequency where the closed-loop transfer function
 * magnitude drops to 1/√2 (-3 dB) of its DC value.
 *
 * Three fundamental regions of the loop transfer L(s) = G(s)C(s):
 *   Low frequency (ω << ω_c):  |L| >> 1 → good tracking, disturbance rejection
 *   Crossover (ω ≈ ω_c):      |L| ≈ 1 → stability margin critical
 *   High frequency (ω >> ω_c): |L| << 1 → noise attenuation, robustness
 *
 * Bandwidth design objective: choose ω_c (and hence ω_B) to balance
 * performance (high BW) against robustness, noise, and actuator limits.
 *
 * Reference:
 *   - Bode, H.W. "Network Analysis and Feedback Amplifier Design" (1945), Ch.18
 *   - Doyle, Francis, Tannenbaum "Feedback Control Theory" (1992), Ch.3-4, Ch.6
 *   - Astrom & Murray "Feedback Systems" (2008), Ch.11
 *   - Skogestad & Postlethwaite (2005), Ch.2, Ch.5
 *   - Horowitz "Synthesis of Feedback Systems" (1963)
 *   - Stein, G. "Respect the Unstable" (2003) — Bode Lecture
 *
 * Course Mapping:
 *   - MIT 6.302: Bandwidth and performance specification
 *   - Stanford ENGR105: Frequency-domain design objectives
 *   - Caltech CDS 110: Bandwidth in loop shaping
 *   - Cambridge 3F2: Bandwidth specification
 *   - ETH 151-0591: Specification-driven bandwidth design
 *
 * Knowledge Levels:
 *   L1: Bandwidth, crossover, gain/phase margin type definitions
 *   L2: Performance-robustness trade-off formalized
 *   L5: Specification validation and consistent checking
 */
#ifndef BANDWIDTH_SPEC_H
#define BANDWIDTH_SPEC_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L1: Core Bandwidth Definitions
 * =================================================================== */

/**
 * enum BandwidthMetric — bandwidth measurement standards.
 *
 * - BW_3DB:        |T(jω_B)| = |T(0)|/√2  (-3 dB from DC)
 * - BW_GAIN_CROSS: ω_c where |L(jω_c)| = 1 (open-loop crossover)
 * - BW_0DB_CLOSED: frequency where |T(jω)| = 1
 * - BW_SENS_PEAK:  frequency of sensitivity peak |S(jω)|_max
 * - BW_PHASE_45:   frequency where ∠T(jω) = -45°
 */
typedef enum {
    BW_3DB          = 0,
    BW_GAIN_CROSS   = 1,
    BW_0DB_CLOSED   = 2,
    BW_SENS_PEAK    = 3,
    BW_PHASE_45     = 4,
    BW_CUSTOM       = 5,
} BandwidthMetric;

/**
 * enum BandwidthObjective — primary bandwidth design objective.
 */
typedef enum {
    BW_OBJ_TRACKING       = 0,  /* min ω_B for tracking accuracy */
    BW_OBJ_DISTURBANCE    = 1,  /* min ω_B for disturbance rejection */
    BW_OBJ_NOISE_LIMIT    = 2,  /* max ω_B to limit sensor noise */
    BW_OBJ_ACTUATOR_LIMIT = 3,  /* max ω_B to respect actuator BW */
    BW_OBJ_ROBUSTNESS     = 4,  /* max ω_B for robust stability */
    BW_OBJ_BALANCED       = 5,  /* balanced performance/noise/robustness */
    BW_OBJ_SETTLING       = 6,  /* min ω_B from settling time formula */
    BW_OBJ_RISE_TIME      = 7,  /* min ω_B from rise time formula */
    BW_OBJ_OVERSHOOT      = 8,  /* max ω_B consistent with M_p constraint */
    BW_OBJ_CONTROL_EFFORT = 9,  /* min ω_B for control energy budget */
} BandwidthObjective;

/**
 * struct BandwidthSpec — complete bandwidth design specification.
 *
 * Collects all constraints that bound the achievable bandwidth
 * from above and below. The feasible bandwidth interval is
 * [min_bw, max_bw]. If min_bw > max_bw, the specification is
 * infeasible and requires redesign (plant change, sensor upgrade,
 * actuator upgrade, or relaxed requirements).
 */
typedef struct {
    /* L1: Frequency bounds [rad/s] */
    double   omega_B_min;        /* minimum required bandwidth */
    double   omega_B_max;        /* maximum allowed bandwidth */
    double   omega_B_target;     /* target/desired bandwidth */
    double   omega_c_min;        /* minimum crossover frequency */
    double   omega_c_max;        /* maximum crossover frequency */

    /* L1: Time-domain constraints converted to bandwidth */
    double   settling_time_max;  /* max allowed settling time [s] */
    double   rise_time_max;      /* max allowed rise time [s] */
    double   overshoot_max_pct;  /* max allowed overshoot [%] */

    /* L1: Frequency-domain constraints */
    double   phase_margin_min;   /* minimum phase margin [deg] */
    double   gain_margin_min;    /* minimum gain margin [dB] */
    double   Ms_max;             /* maximum sensitivity peak */
    double   Mt_max;             /* max complementary sensitivity peak */
    double   noise_atten_dB;     /* required noise attenuation [dB] */
    double   noise_freq;         /* sensor noise dominant freq [rad/s] */

    /* L1: Plant constraints */
    double   actuator_bw;        /* actuator bandwidth limit [rad/s] */
    double   sensor_bw;          /* sensor bandwidth limit [rad/s] */
    double   delay_max;          /* maximum time delay [s] */
    double   rhp_zero_min;       /* distance of nearest RHP zero from origin */
    double   rhp_pole_min;       /* distance of nearest RHP pole from origin */

    /* L1: Sampling constraint (digital implementation) */
    double   sample_time;        /* sampling period [s] */

    /* L2: Performance weights */
    double   w_perf[4];          /* performance weighting: tracking,dist,noise,effort */
    double   w_robust[3];        /* robustness weighting: stability,margin,uncertainty */

    /* L1: Flags */
    int      objective;          /* BandwidthObjective enum value */
    int      metric;             /* BandwidthMetric enum value */
    int      is_causal;          /* specification respects causality */
    int      is_feasible;        /* min_bw <= max_bw (computed) */
} BandwidthSpec;

/* ===================================================================
 * L1: Bandwidth Evaluation Result
 * =================================================================== */

/**
 * struct BandwidthResult — bandwidth computation result at a single
 * frequency or for a bandwidth specification.
 */
typedef struct {
    double   omega_B;            /* computed bandwidth [rad/s] */
    double   omega_B_Hz;         /* bandwidth in Hz */
    double   omega_c;            /* crossover frequency [rad/s] */
    double   phase_margin;       /* phase margin at crossover [deg] */
    double   gain_margin;        /* gain margin [dB] */
    double   Ms;                 /* sensitivity peak */
    double   Mt;                 /* complementary sensitivity peak */
    double   T_dc;               /* DC gain of complementary sensitivity */
    double   settling_est;       /* estimated settling time [s] */
    double   rise_est;           /* estimated rise time [s] */
    double   overshoot_est_pct;  /* estimated overshoot [%] */
    int      is_stable;          /* 1 if closed-loop is stable */
    int      spec_met;           /* 1 if specification is satisfied */
    int      violations[8];      /* violated constraint codes */
} BandwidthResult;

/* ===================================================================
 * L1: Bandwidth Quality Score
 * =================================================================== */

/**
 * struct BandwidthQuality — multi-metric quality assessment.
 * Scores are normalized 0..1 (higher = better).
 */
typedef struct {
    double   perf_score;         /* tracking + disturbance rejection */
    double   robust_score;       /* stability margins + uncertainty */
    double   noise_score;        /* noise attenuation */
    double   effort_score;       /* control usage efficiency */
    double   speed_score;        /* rise/settling time */
    double   overall_score;      /* weighted composite */
    double   metric_scores[8];   /* individual metric scores */
    int      num_metrics;        /* number of scored metrics */
    int      degrade_reason;     /* 0=no degradation, else reason code */
} BandwidthQuality;

/* ===================================================================
 * L5: Specification Construction and Validation API
 * =================================================================== */

BandwidthSpec bandwidth_spec_default(void);

BandwidthSpec bandwidth_spec_from_time(
    double settling_time_max,
    double rise_time_max,
    double overshoot_max_pct,
    double damping_estimate);

BandwidthSpec bandwidth_spec_from_freq(
    double phase_margin_min,
    double gain_margin_min,
    double Ms_max,
    double Mt_max,
    double omega_B_min,
    double omega_B_max);

int bandwidth_spec_validate(
    const BandwidthSpec *spec,
    char *conflict_msg,
    size_t msg_len);

void bandwidth_spec_feasible_interval(
    const BandwidthSpec *spec,
    double *omega_min_out,
    double *omega_max_out);

int bandwidth_spec_check(
    const BandwidthSpec *spec,
    double omega_B,
    int *violations);

void bandwidth_spec_print(const BandwidthSpec *spec);

BandwidthSpec bandwidth_spec_clone(const BandwidthSpec *spec);

BandwidthSpec bandwidth_spec_merge(
    const BandwidthSpec *a,
    const BandwidthSpec *b);

#ifdef __cplusplus
}
#endif

#endif /* BANDWIDTH_SPEC_H */