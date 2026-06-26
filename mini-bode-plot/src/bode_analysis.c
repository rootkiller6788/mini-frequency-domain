/**
 * bode_analysis.c — Bode Plot Performance Analysis
 *
 * Implements bandwidth detection, resonance peak finding,
 * stability crossover and margin computation, roll-off analysis,
 * and complete performance characterization from Bode traces.
 *
 * Each function implements a specific frequency-domain analysis
 * metric from classical control theory.
 */

#include "bode_analysis.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ==========================================================================
 * Bandwidth Detection (L5: Computational Methods)
 * ========================================================================== */

double bode_find_passband_reference(const BodeTrace *mag_trace) {
    if (!mag_trace || mag_trace->n_points == 0) return -HUGE_VAL;

    /* For low-pass systems: use DC gain (lowest frequency point) */
    /* For band-pass: use maximum gain in passband */
    double ref = mag_trace->points[0].mag_db;

    /* Check if there's a clear resonance peak that defines passband */
    for (size_t i = 0; i < mag_trace->n_points; i++) {
        if (mag_trace->points[i].mag_db > ref) {
            ref = mag_trace->points[i].mag_db;
        }
    }

    return ref;
}

BandwidthMetrics bode_find_bandwidth(const BodeTrace *mag_trace, double threshold_db) {
    BandwidthMetrics bw;
    memset(&bw, 0, sizeof(bw));
    bw.is_found = 0;
    bw.mag_threshold_db = threshold_db;

    if (!mag_trace || mag_trace->n_points < 2) return bw;

    /* Determine reference level */
    bw.dc_gain_db = bode_find_passband_reference(mag_trace);
    double target_db = bw.dc_gain_db + threshold_db;  /* threshold_db is negative, e.g. -3 */

    bw.mag_at_bw_db = target_db;

    /* Find first crossing below target (search from low to high frequency)
     * For low-pass systems, magnitude monotonically decreases after passband.
     * Skip the first few points that may be above target. */

    int found = 0;
    double w_lo = 0.0, mag_lo = 0.0;
    double w_hi = 0.0, mag_hi = 0.0;

    for (size_t i = 1; i < mag_trace->n_points; i++) {
        double m_prev = mag_trace->points[i-1].mag_db;
        double m_curr = mag_trace->points[i].mag_db;
        double w_prev = mag_trace->points[i-1].freq_rad_s;
        double w_curr = mag_trace->points[i].freq_rad_s;

        /* Detect crossing: was above target, now below */
        if (m_prev >= target_db && m_curr <= target_db) {
            w_lo = w_prev;
            mag_lo = m_prev;
            w_hi = w_curr;
            mag_hi = m_curr;
            found = 1;
            break;
        }
    }

    if (found) {
        /* Logarithmic interpolation for accurate crossing frequency */
        /* Linear interpolation in log10(ω) vs magnitude space */
        if (fabs(mag_lo - mag_hi) > 1e-12) {
            double alpha = (target_db - mag_lo) / (mag_hi - mag_lo);
            double log_w = log10(w_lo) + alpha * (log10(w_hi) - log10(w_lo));
            bw.w_bw_rad_s = pow(10.0, log_w);
        } else {
            bw.w_bw_rad_s = sqrt(w_lo * w_hi);  /* geometric mean */
        }
        bw.f_bw_hz = bw.w_bw_rad_s / (2.0 * M_PI);
        bw.is_found = 1;
    }

    return bw;
}

/* ==========================================================================
 * Resonance Peak Detection (L5: Computational Methods)
 * ========================================================================== */

double damping_from_resonance_peak(double M_r_linear) {
    /* For a standard second-order system:
     * M_r = 1 / (2ζ√(1-ζ²))
     *
     * Solving for ζ:
     * 2ζ√(1-ζ²) = 1/M_r
     * 4ζ²(1-ζ²) = 1/M_r²
     * 4ζ⁴ - 4ζ² + 1/M_r² = 0
     * ζ² = (1 ± √(1 - 1/M_r²)) / 2
     *
     * The smaller root (minus) gives ζ < 0.707.
     *
     * Reference: Ogata (2010), §7.5.
     */
    if (M_r_linear <= 1.0) return 0.707;  /* No resonance → ζ ≥ 0.707 */

    double discriminant = 1.0 - 1.0 / (M_r_linear * M_r_linear);
    if (discriminant < 0.0) return 0.0;

    double zeta_sq = (1.0 - sqrt(discriminant)) / 2.0;
    return sqrt(zeta_sq);
}

double damping_from_phase_margin(double phase_margin_deg) {
    /* Approximate relationship for second-order systems:
     * ζ ≈ PM_deg / 100
     *
     * More accurate (Franklin, 2019):
     * ζ ≈ sin(PM_rad) / 2, or equivalently:
     * ζ ≈ PM_deg / 100  (for PM between 0° and 60°)
     *
     * Reference: Franklin, Powell, Emami-Naeini (2019), §6.5.
     */
    if (phase_margin_deg <= 0.0) return 0.0;
    if (phase_margin_deg >= 90.0) return 1.0;

    /* Use the more accurate formula */
    double pm_rad = phase_margin_deg * M_PI / 180.0;
    double zeta = sin(pm_rad) / (2.0 * sqrt(cos(pm_rad)));
    /* Clamp to reasonable range */
    if (zeta < 0.0) zeta = 0.0;
    if (zeta > 1.0) zeta = 1.0;
    return zeta;
}

ResonanceInfo bode_find_resonance(const BodeTrace *mag_trace, double min_peak_db) {
    ResonanceInfo ri;
    memset(&ri, 0, sizeof(ri));
    ri.is_resonant = 0;
    ri.is_anti_resonant = 0;

    if (!mag_trace || mag_trace->n_points < 3) return ri;

    double passband_ref = bode_find_passband_reference(mag_trace);
    double peak_mag_db = passband_ref;
    double peak_freq = 0.0;
    double dip_mag_db = passband_ref;

    /* Find local maxima using three-point peak detection.
     * A peak exists when mag[i] > mag[i-1] and mag[i] > mag[i+1]. */
    for (size_t i = 1; i < mag_trace->n_points - 1; i++) {
        double m_prev = mag_trace->points[i-1].mag_db;
        double m_curr = mag_trace->points[i].mag_db;
        double m_next = mag_trace->points[i+1].mag_db;

        /* Local maximum */
        if (m_curr > m_prev && m_curr > m_next) {
            if (m_curr > peak_mag_db) {
                peak_mag_db = m_curr;
                peak_freq = mag_trace->points[i].freq_rad_s;
            }
        }

        /* Local minimum (anti-resonance) */
        if (m_curr < m_prev && m_curr < m_next) {
            if (m_curr < dip_mag_db) {
                dip_mag_db = m_curr;
            }
        }
    }

    /* Determine if resonance is significant */
    double peak_above_ref = peak_mag_db - passband_ref;
    if (peak_above_ref > min_peak_db) {
        ri.is_resonant = 1;
        ri.w_r_rad_s = peak_freq;
        ri.M_r_db = peak_above_ref;
        ri.M_r_linear = mag_db_to_linear(peak_above_ref);
        ri.damping_est = damping_from_resonance_peak(ri.M_r_linear);
        ri.Q_factor = ri.M_r_linear;
    }

    /* Check for anti-resonance (dip below passband) */
    double dip_below_ref = passband_ref - dip_mag_db;
    if (dip_below_ref > min_peak_db) {
        ri.is_anti_resonant = 1;
        /* Q_factor for anti-resonance represents depth of notch */
    }

    return ri;
}

/* ==========================================================================
 * Crossover and Margin Detection (L5: Computational Methods)
 * ========================================================================== */

CrossoverPoint bode_find_crossovers(const BodeTrace *mag_trace,
                                    const BodeTrace *phase_trace) {
    CrossoverPoint cp;
    memset(&cp, 0, sizeof(cp));
    cp.gc_found = 0;
    cp.pc_found = 0;
    cp.w_gain_crossover = 0.0;
    cp.w_phase_crossover = 0.0;
    cp.gain_margin_db = 0.0;
    cp.phase_margin_deg = 0.0;

    if (!mag_trace || !phase_trace) return cp;
    if (mag_trace->n_points < 2) return cp;

    /* Find gain crossover: where |G| crosses 0 dB */
    for (size_t i = 1; i < mag_trace->n_points; i++) {
        double m_prev = mag_trace->points[i-1].mag_db;
        double m_curr = mag_trace->points[i].mag_db;
        double w_prev = mag_trace->points[i-1].freq_rad_s;
        double w_curr = mag_trace->points[i].freq_rad_s;

        /* Detect downward crossing through 0 dB */
        if (m_prev > 0.0 && m_curr < 0.0) {
            /* Log interpolation */
            if (fabs(m_prev - m_curr) > 1e-12) {
                double alpha = (0.0 - m_prev) / (m_curr - m_prev);
                double log_w = log10(w_prev) + alpha * (log10(w_curr) - log10(w_prev));
                cp.w_gain_crossover = pow(10.0, log_w);
            } else {
                cp.w_gain_crossover = sqrt(w_prev * w_curr);
            }
            cp.gc_found = 1;
            break;
        }

        /* Also detect upward crossing (for non-minimum-phase) */
        if (m_prev < 0.0 && m_curr > 0.0) {
            if (fabs(m_prev - m_curr) > 1e-12) {
                double alpha = (0.0 - m_prev) / (m_curr - m_prev);
                double log_w = log10(w_prev) + alpha * (log10(w_curr) - log10(w_prev));
                cp.w_gain_crossover = pow(10.0, log_w);
            } else {
                cp.w_gain_crossover = sqrt(w_prev * w_curr);
            }
            cp.gc_found = 1;
            break;
        }
    }

    /* Find phase crossover: where ∠G crosses -180° */
    for (size_t i = 1; i < phase_trace->n_points; i++) {
        double p_prev = phase_trace->points[i-1].phase_deg;
        double p_curr = phase_trace->points[i].phase_deg;
        double w_prev = phase_trace->points[i-1].freq_rad_s;
        double w_curr = phase_trace->points[i].freq_rad_s;

        /* Normalize phase to [-360, 0] for stable systems */
        /* Detect crossing through -180° (or -540°, etc.) */
        double target = -180.0;

        /* Check if -180° lies between p_prev and p_curr */
        if ((p_prev > target && p_curr < target) ||
            (p_prev < target && p_curr > target)) {
            /* Log interpolation */
            if (fabs(p_prev - p_curr) > 1e-9) {
                double alpha = (target - p_prev) / (p_curr - p_prev);
                double log_w = log10(w_prev) + alpha * (log10(w_curr) - log10(w_prev));
                cp.w_phase_crossover = pow(10.0, log_w);
            } else {
                cp.w_phase_crossover = sqrt(w_prev * w_curr);
            }
            cp.pc_found = 1;
            break;
        }
    }

    /* Compute gain margin if phase crossover found */
    if (cp.pc_found) {
        double mag_at_pc = bode_interpolate_mag(mag_trace, cp.w_phase_crossover);
        cp.gain_margin_db = -mag_at_pc;  /* GM = -|G(jω_pc)|_dB */
    }

    /* Compute phase margin if gain crossover found */
    if (cp.gc_found) {
        double phase_at_gc = bode_interpolate_phase(phase_trace, cp.w_gain_crossover);
        /* Normalize phase for margin computation */
        /* Phase margin = 180° + ∠G(jω_gc) */
        /* For systems with integrators, ∠G starts at -90° and decreases */
        /* We need to handle phase wrapping */
        cp.phase_margin_deg = 180.0 + phase_at_gc;
        /* Adjust if wrapped */
        while (cp.phase_margin_deg > 360.0) cp.phase_margin_deg -= 360.0;
        while (cp.phase_margin_deg < -360.0) cp.phase_margin_deg += 360.0;
    }

    return cp;
}

double bode_gain_margin(const BodeTrace *mag_trace, const BodeTrace *phase_trace) {
    CrossoverPoint cp = bode_find_crossovers(mag_trace, phase_trace);
    return cp.gain_margin_db;
}

double bode_phase_margin(const BodeTrace *mag_trace, const BodeTrace *phase_trace) {
    CrossoverPoint cp = bode_find_crossovers(mag_trace, phase_trace);
    return cp.phase_margin_deg;
}

/* ==========================================================================
 * Roll-off Analysis (L5: Computational Methods)
 * ========================================================================== */

RolloffAnalysis bode_analyze_rolloff(const BodeTrace *mag_trace,
                                     double w_range_start, double w_range_end) {
    RolloffAnalysis ra;
    memset(&ra, 0, sizeof(ra));
    ra.is_linear_rolloff = 0;

    if (!mag_trace || mag_trace->n_points < 2) return ra;

    if (w_range_start <= 0.0 || w_range_end <= w_range_start) {
        /* Default: use the upper half of the frequency range */
        size_t mid = mag_trace->n_points / 2;
        w_range_start = mag_trace->points[mid].freq_rad_s;
        w_range_end = mag_trace->points[mag_trace->n_points - 1].freq_rad_s;
    }

    ra.w_range_start = w_range_start;
    ra.w_range_end = w_range_end;

    /* Linear regression on (log10(ω), mag_db) data in the roll-off range */
    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_x2 = 0.0;
    size_t n = 0;

    for (size_t i = 0; i < mag_trace->n_points; i++) {
        double w = mag_trace->points[i].freq_rad_s;
        if (w >= w_range_start && w <= w_range_end) {
            double x = log10(w);
            double y = mag_trace->points[i].mag_db;
            sum_x += x;
            sum_y += y;
            sum_xy += x * y;
            sum_x2 += x * x;
            n++;
        }
    }

    if (n >= 3) {
        double denom = (double)n * sum_x2 - sum_x * sum_x;
        if (fabs(denom) > 1e-15) {
            double slope = ((double)n * sum_xy - sum_x * sum_y) / denom;
            ra.rolloff_db_per_dec = slope;
            ra.rolloff_db_per_oct = slope * log10(2.0);  /* dB/octave = dB/decade * log10(2) */

            /* Compute R² to assess linearity */
            double y_mean = sum_y / (double)n;
            double ss_res = 0.0, ss_tot = 0.0;
            for (size_t i = 0; i < mag_trace->n_points; i++) {
                double w = mag_trace->points[i].freq_rad_s;
                if (w >= w_range_start && w <= w_range_end) {
                    double x = log10(w);
                    double y = mag_trace->points[i].mag_db;
                    double y_pred = slope * (x - sum_x/(double)n) + y_mean;
                    ss_res += (y - y_pred) * (y - y_pred);
                    ss_tot += (y - y_mean) * (y - y_mean);
                }
            }
            if (ss_tot > 1e-15) {
                ra.r_squared = 1.0 - ss_res / ss_tot;
            } else {
                ra.r_squared = 1.0;
            }

            /* Check if roll-off is reasonably linear (R² > 0.9) */
            ra.is_linear_rolloff = (ra.r_squared > 0.9);
        }
    }

    return ra;
}

int estimate_relative_degree_from_rolloff(double rolloff_db_per_dec) {
    /* relative_degree = |rolloff_dB_per_decade| / 20 */
    return (int)round(fabs(rolloff_db_per_dec) / 20.0);
}

/* ==========================================================================
 * Frequency-Domain Interpolation (L5: Computational Methods)
 * ========================================================================== */

double bode_interpolate_mag(const BodeTrace *trace, double w_target) {
    if (!trace || trace->n_points == 0) return 0.0;

    /* Find bracketing points in frequency */
    if (w_target <= trace->points[0].freq_rad_s) {
        return trace->points[0].mag_db;
    }
    if (w_target >= trace->points[trace->n_points - 1].freq_rad_s) {
        return trace->points[trace->n_points - 1].mag_db;
    }

    for (size_t i = 1; i < trace->n_points; i++) {
        double w_prev = trace->points[i-1].freq_rad_s;
        double w_curr = trace->points[i].freq_rad_s;

        if (w_target >= w_prev && w_target <= w_curr) {
            double m_prev = trace->points[i-1].mag_db;
            double m_curr = trace->points[i].mag_db;
            /* Log-linear interpolation */
            double alpha = log10(w_target / w_prev) / log10(w_curr / w_prev);
            return m_prev + alpha * (m_curr - m_prev);
        }
    }

    return trace->points[trace->n_points - 1].mag_db;
}

double bode_interpolate_phase(const BodeTrace *trace, double w_target) {
    if (!trace || trace->n_points == 0) return 0.0;

    if (w_target <= trace->points[0].freq_rad_s) {
        return trace->points[0].phase_deg;
    }
    if (w_target >= trace->points[trace->n_points - 1].freq_rad_s) {
        return trace->points[trace->n_points - 1].phase_deg;
    }

    for (size_t i = 1; i < trace->n_points; i++) {
        double w_prev = trace->points[i-1].freq_rad_s;
        double w_curr = trace->points[i].freq_rad_s;

        if (w_target >= w_prev && w_target <= w_curr) {
            double p_prev = trace->points[i-1].phase_deg;
            double p_curr = trace->points[i].phase_deg;
            /* Log-linear interpolation for phase */
            double alpha = log10(w_target / w_prev) / log10(w_curr / w_prev);
            return p_prev + alpha * (p_curr - p_prev);
        }
    }

    return trace->points[trace->n_points - 1].phase_deg;
}

double bode_find_mag_crossing(const BodeTrace *trace, double target_db, int *found) {
    if (found) *found = 0;
    if (!trace || trace->n_points < 2) return 0.0;

    for (size_t i = 1; i < trace->n_points; i++) {
        double m_prev = trace->points[i-1].mag_db;
        double m_curr = trace->points[i].mag_db;
        double w_prev = trace->points[i-1].freq_rad_s;
        double w_curr = trace->points[i].freq_rad_s;

        if ((m_prev >= target_db && m_curr <= target_db) ||
            (m_prev <= target_db && m_curr >= target_db)) {
            if (fabs(m_prev - m_curr) > 1e-12) {
                double alpha = (target_db - m_prev) / (m_curr - m_prev);
                double log_w = log10(w_prev) + alpha * (log10(w_curr) - log10(w_prev));
                if (found) *found = 1;
                return pow(10.0, log_w);
            } else {
                if (found) *found = 1;
                return sqrt(w_prev * w_curr);
            }
        }
    }

    return 0.0;
}

double bode_find_phase_crossing(const BodeTrace *trace, double target_deg, int *found) {
    if (found) *found = 0;
    if (!trace || trace->n_points < 2) return 0.0;

    for (size_t i = 1; i < trace->n_points; i++) {
        double p_prev = trace->points[i-1].phase_deg;
        double p_curr = trace->points[i].phase_deg;
        double w_prev = trace->points[i-1].freq_rad_s;
        double w_curr = trace->points[i].freq_rad_s;

        if ((p_prev >= target_deg && p_curr <= target_deg) ||
            (p_prev <= target_deg && p_curr >= target_deg)) {
            if (fabs(p_prev - p_curr) > 1e-9) {
                double alpha = (target_deg - p_prev) / (p_curr - p_prev);
                double log_w = log10(w_prev) + alpha * (log10(w_curr) - log10(w_prev));
                if (found) *found = 1;
                return pow(10.0, log_w);
            } else {
                if (found) *found = 1;
                return sqrt(w_prev * w_curr);
            }
        }
    }

    return 0.0;
}

/* ==========================================================================
 * Complete Performance Analysis (L6: Canonical System Analysis)
 * ========================================================================== */

BodePerformance bode_compute_performance(const BodePlot *plot,
                                         const TransferFuncCoeff *tf) {
    BodePerformance perf;
    memset(&perf, 0, sizeof(perf));

    if (!plot || !plot->magnitude || !plot->phase) return perf;

    /* Bandwidth */
    perf.bandwidth = bode_find_bandwidth(plot->magnitude, -3.0);

    /* Resonance */
    perf.resonance = bode_find_resonance(plot->magnitude, 1.0);

    /* Crossovers and margins */
    perf.crossover = bode_find_crossovers(plot->magnitude, plot->phase);

    /* Roll-off */
    perf.rolloff = bode_analyze_rolloff(plot->magnitude, 0.0, 0.0);

    /* System characteristics from TF */
    if (tf) {
        perf.dc_gain_db = mag_linear_to_db(tf_dc_gain(tf));
        perf.system_type = tf_system_type(tf);
        perf.relative_degree = tf_relative_degree(tf);

        /* Phase at DC (lowest frequency point) */
        if (plot->phase->n_points > 0) {
            perf.phase_at_dc_deg = plot->phase->points[0].phase_deg;
        }
    }

    return perf;
}

void bode_performance_report(const BodePerformance *perf) {
    if (!perf) return;

    printf("==============================================\n");
    printf("  Bode Plot Performance Analysis Report\n");
    printf("==============================================\n\n");

    printf("--- System Characteristics ---\n");
    printf("  System Type:        %d (free integrators)\n", perf->system_type);
    printf("  Relative Degree:    %d (pole excess)\n", perf->relative_degree);
    printf("  DC Gain:            %.2f dB\n", perf->dc_gain_db);
    printf("  Phase at DC:        %.1f deg\n", perf->phase_at_dc_deg);
    printf("\n");

    printf("--- Bandwidth ---\n");
    if (perf->bandwidth.is_found) {
        printf("  -3 dB Bandwidth:    %.4f rad/s (%.4f Hz)\n",
               perf->bandwidth.w_bw_rad_s, perf->bandwidth.f_bw_hz);
    } else {
        printf("  Bandwidth:          NOT FOUND in frequency range\n");
    }
    printf("\n");

    printf("--- Resonance ---\n");
    if (perf->resonance.is_resonant) {
        printf("  Resonant Frequency: %.4f rad/s\n", perf->resonance.w_r_rad_s);
        printf("  Resonant Peak:      %.2f dB (%.3f linear)\n",
               perf->resonance.M_r_db, perf->resonance.M_r_linear);
        printf("  Est. Damping (M_r): %.4f\n", perf->resonance.damping_est);
        printf("  Q Factor:           %.3f\n", perf->resonance.Q_factor);
    } else {
        printf("  Resonance:          NONE (well-damped or not detectable)\n");
    }
    if (perf->resonance.is_anti_resonant) {
        printf("  Anti-resonance:     DETECTED\n");
    }
    printf("\n");

    printf("--- Stability Margins ---\n");
    if (perf->crossover.gc_found) {
        printf("  Gain Crossover ω_gc: %.4f rad/s\n", perf->crossover.w_gain_crossover);
        printf("  Phase Margin:        %.2f deg\n", perf->crossover.phase_margin_deg);
    } else {
        printf("  Gain Crossover:      NOT FOUND\n");
    }
    if (perf->crossover.pc_found) {
        printf("  Phase Crossover ω_pc: %.4f rad/s\n", perf->crossover.w_phase_crossover);
        printf("  Gain Margin:          %.2f dB\n", perf->crossover.gain_margin_db);
    } else {
        printf("  Phase Crossover:      NOT FOUND\n");
    }
    printf("\n");

    printf("--- Roll-off Analysis ---\n");
    printf("  Roll-off Rate:      %.2f dB/dec (%.2f dB/oct)\n",
           perf->rolloff.rolloff_db_per_dec, perf->rolloff.rolloff_db_per_oct);
    printf("  Linearity (R²):     %.4f\n", perf->rolloff.r_squared);
    printf("  Linear Roll-off:    %s\n",
           perf->rolloff.is_linear_rolloff ? "YES" : "NO");
    printf("\n");

    printf("==============================================\n");
}
