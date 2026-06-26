/**
 * nichols_performance.c — Performance Specifications from Nichols Chart
 *
 * Extracts closed-loop performance metrics and checks design
 * specifications using Nichols chart analysis.
 *
 * Knowledge Points:
 *   1. nichols_design_spec_default:        L2 default design specifications
 *   2. nichols_check_specifications:       L5 specification checking
 *   3. nichols_compute_performance:        L5 comprehensive performance report
 *   4. nichols_estimate_dc_gain:           L1 DC gain estimation
 *   5. nichols_estimate_steady_error:      L2 steady-state error from L(s)
 *   6. nichols_estimate_system_type:       L1 system type from low-ω slope
 *   7. nichols_estimate_pm_from_resonance: L4 phase margin from Mr
 *   8. nichols_is_adequately_damped:       L2 damping adequacy check
 *   9. nichols_vector_margin:              L1 vector margin computation
 *
 * Reference:
 *   - Nichols (1947), Ogata (2010), Franklin et al. (2019)
 */

#include "nichols_performance.h"
#include "nichols_m_circles.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <float.h>

/* ================================================================== */
/* L2: Default Design Specifications                                   */
/* ================================================================== */

/**
 * Create default design specifications.
 *
 * L2 Concept:
 *   These are conservative industrial values suitable for most
 *   servo and process control applications.
 *
 * Defaults:
 *   - Low frequency gain ≥ 20 dB (good tracking)
 *   - High frequency gain ≤ -20 dB (good noise rejection)
 *   - Phase margin ≥ 45° (adequate damping)
 *   - Gain margin ≥ 6 dB (factor of 2)
 *   - Resonance peak ≤ 3 dB (moderate overshoot)
 *   - Desired bandwidth: 10 rad/s
 */
NicholsDesignSpec nichols_design_spec_default(void)
{
    NicholsDesignSpec spec;
    spec.min_low_freq_gain_db  = 20.0;
    spec.max_high_freq_gain_db = -20.0;
    spec.min_phase_margin_deg  = 45.0;
    spec.min_gain_margin_db    = 6.0;
    spec.max_resonance_peak_db = 3.0;
    spec.desired_bandwidth     = 10.0;
    spec.low_freq_bound        = 0.1;
    spec.high_freq_bound       = 100.0;
    return spec;
}

/* ================================================================== */
/* L5: Specification Checking                                          */
/* ================================================================== */

/**
 * Check if a Nichols trace meets design specifications.
 *
 * L5 Algorithm:
 *   For each specification:
 *   1. Low-freq gain: check |L| at ω ≤ low_freq_bound
 *   2. High-freq gain: check |L| at ω ≥ high_freq_bound
 *   3. Phase margin: compute from Nichols trace
 *   4. Gain margin: compute from Nichols trace
 *   5. Resonance peak: compute from closed-loop response
 *   6. Write report if violations found.
 */
int nichols_check_specifications(
    const NicholsTrace *trace,
    const NicholsDesignSpec *spec,
    char *report, size_t report_size)
{
    if (!trace || !spec) return 0;

    /* Ensure closed-loop is computed */
    NicholsTrace *mt = (NicholsTrace*)trace;
    nichols_trace_compute_closed_loop(mt);

    int all_ok = 1;
    char buf[256];
    size_t offset = 0;

    #define APPEND(...) do { \
        if (report && offset < report_size) { \
            int w = snprintf(buf, sizeof(buf), __VA_ARGS__); \
            if (offset + (size_t)w < report_size) { \
                memcpy(report + offset, buf, (size_t)w); \
                offset += (size_t)w; \
            } \
        } \
    } while(0)

    /* Check low-frequency gain */
    int low_gain_ok = 0;
    for (size_t i = 0; i < trace->n_points; i++) {
        if (trace->points[i].omega <= spec->low_freq_bound &&
            trace->points[i].mag_db >= spec->min_low_freq_gain_db) {
            low_gain_ok = 1;
            break;
        }
    }
    if (!low_gain_ok) {
        APPEND("FAIL: Low-frequency gain < %.1f dB below ω=%.1f\n",
               spec->min_low_freq_gain_db, spec->low_freq_bound);
        all_ok = 0;
    }

    /* Check high-frequency gain */
    int high_gain_ok = 0;
    for (size_t i = 0; i < trace->n_points; i++) {
        if (trace->points[i].omega >= spec->high_freq_bound &&
            trace->points[i].mag_db <= spec->max_high_freq_gain_db) {
            high_gain_ok = 1;
            break;
        }
    }
    if (!high_gain_ok && trace->n_points > 0) {
        /* Check last few points for high-freq behavior */
        size_t start_i = (trace->n_points > 10) ? trace->n_points - 10 : 0;
        int hf_ok = 1;
        for (size_t i = start_i; i < trace->n_points; i++) {
            if (trace->points[i].omega >= spec->high_freq_bound &&
                trace->points[i].mag_db > spec->max_high_freq_gain_db) {
                hf_ok = 0;
                break;
            }
        }
        if (!hf_ok) {
            APPEND("FAIL: High-frequency gain > %.1f dB above ω=%.1f\n",
                   spec->max_high_freq_gain_db, spec->high_freq_bound);
            all_ok = 0;
        }
    }

    /* Check margins */
    NicholsMargins margins = nichols_compute_margins(trace);

    if (margins.phase_margin_valid) {
        if (margins.phase_margin_deg < spec->min_phase_margin_deg) {
            APPEND("FAIL: Phase margin %.1f° < %.1f° minimum\n",
                   margins.phase_margin_deg, spec->min_phase_margin_deg);
            all_ok = 0;
        }
    } else {
        APPEND("WARN: Could not compute phase margin\n");
    }

    if (margins.gain_margin_valid) {
        if (margins.gain_margin_db < spec->min_gain_margin_db) {
            APPEND("FAIL: Gain margin %.1f dB < %.1f dB minimum\n",
                   margins.gain_margin_db, spec->min_gain_margin_db);
            all_ok = 0;
        }
    } else {
        APPEND("WARN: Could not compute gain margin\n");
    }

    /* Check resonance peak */
    double mr = mcircle_find_resonance_peak(trace->points, trace->n_points);
    if (!isnan(mr) && mr > spec->max_resonance_peak_db) {
        APPEND("FAIL: Resonance peak %.1f dB > %.1f dB maximum\n",
               mr, spec->max_resonance_peak_db);
        all_ok = 0;
    }

    if (report && offset < report_size) {
        report[offset] = '\0';
    }

    #undef APPEND
    return all_ok;
}

/* ================================================================== */
/* L5: Comprehensive Performance Report                                */
/* ================================================================== */

/**
 * Compute all performance metrics from a Nichols trace.
 *
 * L5 Algorithm:
 *   Aggregates all analysis results into a single struct:
 *   - Resonance peak and frequency
 *   - Bandwidth
 *   - Gain and phase crossover frequencies
 *   - DC gain
 *   - Steady-state error estimate
 *   - Stability assessment
 *   - Overshoot prediction
 *   - Settling time estimate
 */
NicholsPerformance nichols_compute_performance(const NicholsTrace *trace)
{
    NicholsPerformance perf;
    memset(&perf, 0, sizeof(perf));

    if (!trace || trace->n_points == 0) return perf;

    /* Compute closed-loop first */
    NicholsTrace *mt = (NicholsTrace*)trace;
    nichols_trace_compute_closed_loop(mt);

    /* Resonance peak */
    perf.resonance_peak_db = mcircle_find_resonance_peak(
        trace->points, trace->n_points);
    if (!isnan(perf.resonance_peak_db) && perf.resonance_peak_db > -1e10) {
        perf.resonance_peak_linear = pow(10.0, perf.resonance_peak_db / 20.0);
    } else {
        perf.resonance_peak_linear = 1.0;
    }

    perf.resonance_freq = mcircle_find_resonance_freq(
        trace->points, trace->n_points);

    /* Bandwidth */
    perf.bandwidth = nichols_find_bandwidth(trace);

    /* Crossover frequencies */
    perf.gain_crossover  = nichols_find_gain_crossover(trace);
    perf.phase_crossover = nichols_find_phase_crossover(trace);

    /* DC gain */
    perf.dc_gain_db = nichols_estimate_dc_gain(trace);

    /* Steady-state error */
    perf.steady_state_error_pct = nichols_estimate_steady_error(trace);

    /* Stability */
    NicholsMargins margins = nichols_compute_margins(trace);
    perf.is_stable = (margins.phase_margin_valid && margins.phase_margin_deg > 0.0) ||
                     (margins.gain_margin_valid && margins.gain_margin_db > 0.0);

    /* Overshoot estimate */
    perf.estimated_overshoot_pct = mcircle_estimate_overshoot_percent(
        perf.resonance_peak_linear);

    /* Settling time estimate: ts ≈ 4/(ζω_n), ζ ≈ 1/(2Mr), ω_n ≈ ω_b for typical */
    if (!isnan(perf.bandwidth) && perf.resonance_peak_linear > 1.0) {
        double zeta = sqrt((perf.resonance_peak_linear - 1.0)
                          / (2.0 * perf.resonance_peak_linear));
        if (zeta > 0.01) {
            perf.estimated_settling_time = 4.0 / (zeta * perf.bandwidth);
        } else {
            perf.estimated_settling_time = HUGE_VAL;
        }
    } else {
        perf.estimated_settling_time = NAN;
    }

    return perf;
}

/**
 * Estimate DC gain: |T(0)| from lowest-frequency point.
 *
 * For an accurate DC gain, integrate low-frequency behavior.
 * This uses the trace point at the lowest frequency.
 */
double nichols_estimate_dc_gain(const NicholsTrace *trace)
{
    if (!trace || trace->n_points == 0) return NAN;

    /* Use the closed-loop magnitude at the lowest frequency */
    NicholsTrace *mt = (NicholsTrace*)trace;
    nichols_trace_compute_closed_loop(mt);

    return trace->points[0].closed_loop_mag_db;
}

/**
 * Estimate steady-state error for unity-feedback step response.
 *
 * L2 Concept:
 *   ess = 1/(1+Kp) where Kp = lim_{s→0} L(s).
 *   For type ≥ 1 systems, Kp → ∞, ess → 0.
 *
 * Kp is estimated from |L| at the lowest measured frequency.
 * If |L| is large at low ω, the system likely has an integrator.
 */
double nichols_estimate_steady_error(const NicholsTrace *trace)
{
    if (!trace || trace->n_points == 0) return 100.0;  /* infinite error if no data */

    /* Estimate Kp = |L| at low frequency */
    double low_mag_db = trace->points[0].mag_db;
    double Kp = pow(10.0, low_mag_db / 20.0);

    if (Kp < 1e-10) return 100.0;          /* Kp ≈ 0 → ess = 100% */
    return 100.0 / (1.0 + Kp);             /* ess in percent */
}

/**
 * Estimate system type from low-frequency slope.
 *
 * L1 Definition:
 *   Type = number of pure integrators (poles at s=0).
 *   Type 0: low-freq gain is constant → slope ≈ 0 dB/decade
 *   Type 1: low-freq slope ≈ -20 dB/decade
 *   Type 2: low-freq slope ≈ -40 dB/decade
 *
 * L5 Algorithm:
 *   Compute dB change over the first n_low_points frequency points.
 *   Divide by decade change in frequency.
 */
int nichols_estimate_system_type(const NicholsTrace *trace,
                                  size_t n_low_points)
{
    if (!trace || trace->n_points < 3 || n_low_points < 2) return 0;

    size_t n = (n_low_points < trace->n_points) ? n_low_points : trace->n_points;
    if (n < 2) return 0;

    size_t i0 = 0;
    size_t i1 = n - 1;

    double mag0 = trace->points[i0].mag_db;
    double mag1 = trace->points[i1].mag_db;
    double omega0 = trace->points[i0].omega;
    double omega1 = trace->points[i1].omega;

    if (omega0 < 1e-15 || omega1 < 1e-15) return 0;

    /* Slope in dB/decade */
    double decades = log10(omega1 / omega0);
    if (decades < 1e-15) return 0;

    double slope = (mag1 - mag0) / decades;  /* dB/decade */

    /* Classify */
    if (slope > -10.0 && slope < 10.0)      return 0;   /* Type 0 */
    if (slope > -30.0 && slope < -10.0)     return 1;   /* Type 1 */
    if (slope > -50.0 && slope < -30.0)     return 2;   /* Type 2 */
    return (slope < -50.0) ? 3 : 0;                       /* Type 3+ or noise */
}

/**
 * Estimate phase margin from resonance peak using second-order mapping.
 *
 * L4 Theorem:
 *   For a unity-feedback second-order system with |L(jω)| =
 *   ω_n² / |jω(jω+2ζω_n)|, the resonance peak and phase margin
 *   are both monotonic functions of ζ.
 *
 *   Mr = 1/(2ζ√(1-ζ²)) for ζ < 0.707
 *
 *   We invert this to estimate ζ from Mr, then compute PM:
 *     PM = tan⁻¹(2ζ / √(√(4ζ⁴+1) - 2ζ²))
 *     ≈ 100ζ degrees (engineering approximation for reasonable ζ)
 *
 * Complexity: O(1)
 */
double nichols_estimate_pm_from_resonance(double mr_linear)
{
    if (mr_linear <= 1.0) return 90.0;  /* perfectly damped */

    /* For Mr just above 1 */
    if (mr_linear < 1.01) return 75.0;  /* well-damped approximation */

    /* Estimate ζ from Mr: */
    /* Mr = 1/(2ζ√(1-ζ²)) → 4ζ²(1-ζ²) = 1/Mr² */
    /* 4ζ⁴ - 4ζ² + 1/Mr² = 0 */
    /* ζ² = (1 ± √(1-1/Mr²))/2 */
    /* Take the larger root (smaller ζ corresponds to larger Mr) */

    double mr2 = mr_linear * mr_linear;
    if (mr2 <= 1.0) return 90.0;

    double disc = 1.0 - 1.0 / mr2;
    if (disc < 0.0) disc = 0.0;

    /* ζ² = (1 - √(1-1/Mr²))/2   [the smaller ζ² root] */
    double zeta_sq = (1.0 - sqrt(disc)) / 2.0;
    if (zeta_sq < 0.0) zeta_sq = 0.0;
    double zeta = sqrt(zeta_sq);

    if (zeta >= 1.0) return 90.0;

    /* PM = tan⁻¹(2ζ / √(√(4ζ⁴+1) - 2ζ²)) */
    double zs = zeta_sq;
    double inner = sqrt(4.0 * zs * zs + 1.0) - 2.0 * zs;
    double denom = sqrt(inner);
    double pm_rad = atan2(2.0 * zeta, denom);
    return pm_rad * (180.0 / M_PI);
}

/**
 * Check if the system is adequately damped.
 *
 * L2 Concept:
 *   Adequate damping means sufficient margins:
 *   PM > 30° and GM > 6 dB.
 */
int nichols_is_adequately_damped(const NicholsPerformance *perf)
{
    if (!perf) return 0;
    /* We need a trace to compute margins; check via alternative:
     * Low resonance peak and adequate PM estimate */
    if (perf->resonance_peak_db > 3.0) return 0;
    double pm_est = nichols_estimate_pm_from_resonance(perf->resonance_peak_linear);
    return (pm_est > 30.0);
}

/**
 * Compute the vector margin VM = min_ω |1 + L(jω)|.
 *
 * L1 Definition:
 *   The vector margin is the minimum distance from the Nyquist
 *   curve to the -1 point. It is a combined stability metric.
 *   VM > 0.5 is generally recommended.
 *
 *   In Nichols coordinates:
 *   L = |L|exp(jφ) → |1+L|² = 1 + |L|² + 2|L|cosφ
 *
 * Complexity: O(n)
 */
double nichols_vector_margin(const NicholsTrace *trace)
{
    if (!trace || trace->n_points == 0) return NAN;

    double min_dist = HUGE_VAL;

    for (size_t i = 0; i < trace->n_points; i++) {
        double mag_lin = mag_db_to_linear(trace->points[i].mag_db);
        double phase_rad = trace->points[i].phase_deg * (M_PI / 180.0);
        double cos_phi = cos(phase_rad);

        double dist_sq = 1.0 + mag_lin * mag_lin + 2.0 * mag_lin * cos_phi;
        double dist = sqrt(dist_sq);

        if (dist < min_dist) {
            min_dist = dist;
        }
    }
    return min_dist;
}