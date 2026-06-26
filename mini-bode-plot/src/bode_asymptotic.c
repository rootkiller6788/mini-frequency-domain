/**
 * bode_asymptotic.c — Asymptotic Bode Plot Approximation
 *
 * Implements Bode's superposition principle for piecewise-linear asymptotic
 * magnitude construction, elementary factor decomposition, phase templates,
 * and corner frequency analysis.
 *
 * Theorem (Bode's Superposition Principle, 1945):
 *   The asymptotic Bode magnitude plot of G(s) = G1(s)·G2(s)·...·Gn(s)
 *   in dB is the sum of the individual asymptotic magnitude plots:
 *     |G(jω)|_dB,asymp = Σ_i |Gi(jω)|_dB,asymp
 *
 *   This follows from 20·log10(|G1·G2|) = 20·log10(|G1|) + 20·log10(|G2|).
 */

#include "bode_asymptotic.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ==========================================================================
 * Elementary Factor Construction (L2: Core Concepts)
 * ========================================================================== */

AsymptoteFactor factor_gain(double K) {
    AsymptoteFactor f;
    memset(&f, 0, sizeof(f));
    f.type = FACTOR_GAIN_K;
    f.corner_freq = 0.0;
    f.damping = 0.0;
    f.multiplicity = 1;
    f.gain_db = (K > 0) ? 20.0 * log10(K) : -HUGE_VAL;
    f.delay_seconds = 0.0;
    return f;
}

AsymptoteFactor factor_free_integrator(int n) {
    AsymptoteFactor f;
    memset(&f, 0, sizeof(f));
    f.type = FACTOR_S;
    /* Corner at ω=1 rad/s for the integrator factor perspective */
    f.corner_freq = 1.0;
    f.damping = 0.0;
    f.multiplicity = abs(n);
    f.gain_db = 0.0;
    f.delay_seconds = 0.0;
    return f;
}

AsymptoteFactor factor_real_zero(double w_z, int multiplicity) {
    AsymptoteFactor f;
    memset(&f, 0, sizeof(f));
    f.type = FACTOR_REAL_ZERO;
    f.corner_freq = (w_z > 0.0) ? w_z : 1.0;
    f.damping = 0.0;
    f.multiplicity = (multiplicity > 0) ? multiplicity : 1;
    f.gain_db = 0.0;
    f.delay_seconds = 0.0;
    return f;
}

AsymptoteFactor factor_real_pole(double w_p, int multiplicity) {
    AsymptoteFactor f;
    memset(&f, 0, sizeof(f));
    f.type = FACTOR_REAL_POLE;
    f.corner_freq = (w_p > 0.0) ? w_p : 1.0;
    f.damping = 0.0;
    f.multiplicity = (multiplicity > 0) ? multiplicity : 1;
    f.gain_db = 0.0;
    f.delay_seconds = 0.0;
    return f;
}

AsymptoteFactor factor_complex_zero(double wn, double zeta, int multiplicity) {
    AsymptoteFactor f;
    memset(&f, 0, sizeof(f));
    f.type = FACTOR_COMPLEX_ZERO;
    f.corner_freq = (wn > 0.0) ? wn : 1.0;
    f.damping = (zeta >= 0.0) ? zeta : 0.0;
    f.multiplicity = (multiplicity > 0) ? multiplicity : 1;
    f.gain_db = 0.0;
    f.delay_seconds = 0.0;
    return f;
}

AsymptoteFactor factor_complex_pole(double wn, double zeta, int multiplicity) {
    AsymptoteFactor f;
    memset(&f, 0, sizeof(f));
    f.type = FACTOR_COMPLEX_POLE;
    f.corner_freq = (wn > 0.0) ? wn : 1.0;
    f.damping = (zeta >= 0.0) ? zeta : 0.0;
    f.multiplicity = (multiplicity > 0) ? multiplicity : 1;
    f.gain_db = 0.0;
    f.delay_seconds = 0.0;
    return f;
}

AsymptoteFactor factor_time_delay(double T_seconds) {
    AsymptoteFactor f;
    memset(&f, 0, sizeof(f));
    f.type = FACTOR_TIME_DELAY;
    f.corner_freq = HUGE_VAL;  /* No corner in magnitude */
    f.damping = 0.0;
    f.multiplicity = 1;
    f.gain_db = 0.0;  /* |e^{-jωT}| = 1 → 0 dB */
    f.delay_seconds = (T_seconds >= 0.0) ? T_seconds : 0.0;
    return f;
}

/* ==========================================================================
 * Factor Contribution Evaluation (L5: Computational Methods)
 * ========================================================================== */

double factor_slope_contribution(const AsymptoteFactor *factor, double omega) {
    if (!factor || omega <= 0.0) return 0.0;

    double wc = factor->corner_freq;
    int m = factor->multiplicity;

    switch (factor->type) {
        case FACTOR_GAIN_K:
            return 0.0;  /* Gain does not change slope */

        case FACTOR_S:
            /* s^n: slope = 20n dB/dec at all frequencies */
            /* For integrators: type is stored as positive multiplicity,
             * but the sign is negative (integrator). We use corner_freq==1
             * as reference. If ω << 1, the integrator still contributes -20n dB/dec. */
            return -20.0 * (double)m;

        case FACTOR_REAL_ZERO:
            /* Below corner: 0, Above: +20m dB/dec.
             * Smooth transition modeled as: 20m * (ω²/(ω²+ωc²)) */
            {
                double ratio_sq = (omega * omega) / (wc * wc);
                return 20.0 * (double)m * ratio_sq / (1.0 + ratio_sq);
            }

        case FACTOR_REAL_POLE:
            {
                double ratio_sq = (omega * omega) / (wc * wc);
                return -20.0 * (double)m * ratio_sq / (1.0 + ratio_sq);
            }

        case FACTOR_COMPLEX_ZERO:
            {
                double ratio_sq = (omega * omega) / (wc * wc);
                return 40.0 * (double)m * ratio_sq / (1.0 + ratio_sq);
            }

        case FACTOR_COMPLEX_POLE:
            {
                double ratio_sq = (omega * omega) / (wc * wc);
                return -40.0 * (double)m * ratio_sq / (1.0 + ratio_sq);
            }

        case FACTOR_TIME_DELAY:
            return 0.0;  /* Time delay does not affect magnitude */

        default:
            return 0.0;
    }
}

double factor_phase_contribution(const AsymptoteFactor *factor, double omega) {
    if (!factor || omega <= 0.0) return 0.0;

    double wc = factor->corner_freq;
    int m = factor->multiplicity;

    switch (factor->type) {
        case FACTOR_GAIN_K:
            /* K > 0: 0°; K < 0: ±180° */
            return (factor->gain_db > -HUGE_VAL) ? 0.0 : 180.0;

        case FACTOR_S:
            /* s^n: phase = n * 90° (constant) */
            /* For integrators (1/s^n): phase = -n * 90° */
            return -90.0 * (double)m;

        case FACTOR_REAL_ZERO:
            /* Phase = atan(ω/ωz) * 180/π, per multiplicity */
            return (double)m * atan(omega / wc) * 180.0 / M_PI;

        case FACTOR_REAL_POLE:
            /* Phase = -atan(ω/ωp) * 180/π, per multiplicity */
            return -(double)m * atan(omega / wc) * 180.0 / M_PI;

        case FACTOR_COMPLEX_ZERO:
            /* Phase = atan2(2ζω/ωn, 1 - (ω/ωn)²) * 180/π */
            {
                double r = omega / wc;
                double phase = atan2(2.0 * factor->damping * r, 1.0 - r * r);
                return (double)m * phase * 180.0 / M_PI;
            }

        case FACTOR_COMPLEX_POLE:
            /* Phase = -atan2(2ζω/ωn, 1 - (ω/ωn)²) * 180/π */
            {
                double r = omega / wc;
                double phase = atan2(2.0 * factor->damping * r, 1.0 - r * r);
                return -(double)m * phase * 180.0 / M_PI;
            }

        case FACTOR_TIME_DELAY:
            /* Phase = -ωT * 180/π degrees (linear in ω) */
            return -omega * factor->delay_seconds * 180.0 / M_PI;

        default:
            return 0.0;
    }
}

double factor_asymp_mag_contribution(const AsymptoteFactor *factor, double omega) {
    if (!factor || omega <= 0.0) return 0.0;

    double wc = factor->corner_freq;
    int m = factor->multiplicity;

    switch (factor->type) {
        case FACTOR_GAIN_K:
            return factor->gain_db;

        case FACTOR_S:
            /* |(jω)^n|_dB = 20n * log10(ω) */
            return -20.0 * (double)m * log10(omega);

        case FACTOR_REAL_ZERO:
            if (omega < wc / 10.0) return 0.0;
            if (omega > wc * 10.0) return 20.0 * (double)m * log10(omega / wc);
            /* Transition region: linear in log10(ω) */
            return 20.0 * (double)m * log10(omega / wc) * 0.5;

        case FACTOR_REAL_POLE:
            if (omega < wc / 10.0) return 0.0;
            if (omega > wc * 10.0) return -20.0 * (double)m * log10(omega / wc);
            return -20.0 * (double)m * log10(omega / wc) * 0.5;

        case FACTOR_COMPLEX_ZERO:
            if (omega < wc / 10.0) return 0.0;
            if (omega > wc * 10.0) return 40.0 * (double)m * log10(omega / wc);
            return 40.0 * (double)m * log10(omega / wc) * 0.5;

        case FACTOR_COMPLEX_POLE:
            if (omega < wc / 10.0) return 0.0;
            if (omega > wc * 10.0) return -40.0 * (double)m * log10(omega / wc);
            return -40.0 * (double)m * log10(omega / wc) * 0.5;

        case FACTOR_TIME_DELAY:
            return 0.0;  /* |e^{-jωT}| = 1 */

        default:
            return 0.0;
    }
}

/* ==========================================================================
 * Asymptotic Decomposition (L4: Bode's Theorems)
 * ========================================================================== */

/**
 * Comparison function for qsort: sort corners by frequency ascending.
 */
static int compare_corners(const void *a, const void *b) {
    const AsymptoticCorner *ca = (const AsymptoticCorner*)a;
    const AsymptoticCorner *cb = (const AsymptoticCorner*)b;
    if (ca->freq_rad_s < cb->freq_rad_s) return -1;
    if (ca->freq_rad_s > cb->freq_rad_s) return 1;
    return 0;
}

AsymptoticMagnitude* asymptotic_decompose(const TransferFuncCoeff *tf,
                                          const double *zeros, size_t n_zeros,
                                          const double *poles, size_t n_poles) {
    if (!tf) return NULL;

    AsymptoticMagnitude *asymp = (AsymptoticMagnitude*)calloc(1, sizeof(AsymptoticMagnitude));
    if (!asymp) return NULL;

    /* Count factors: gain + integrators (from system type) + zeros + poles */
    int sys_type = tf_system_type(tf);
    size_t n_factors = 1  /* gain */
                     + (sys_type > 0 ? 1u : 0u)  /* integrators */
                     + n_zeros
                     + n_poles;
    /* For each complex pair, it counts as one factor */
    /* For simplicity, assume all given poles/zeros are already unique factors */

    asymp->factors = (AsymptoteFactor*)calloc(n_factors, sizeof(AsymptoteFactor));
    if (!asymp->factors) { free(asymp); return NULL; }

    size_t fi = 0;

    /* 1. Gain factor */
    asymp->factors[fi++] = factor_gain(tf->gain);

    /* 2. Free integrators if system type > 0 */
    if (sys_type > 0) {
        asymp->factors[fi++] = factor_free_integrator(sys_type);
    }

    /* 3. Zeros */
    for (size_t i = 0; i < n_zeros; i++) {
        double w = fabs(zeros[i]);
        /* If zero is at origin (w≈0), skip — handled by type */
        if (w < 1e-12) continue;
        asymp->factors[fi++] = factor_real_zero(w, 1);
    }

    /* 4. Poles */
    for (size_t i = 0; i < n_poles; i++) {
        double w = fabs(poles[i]);
        if (w < 1e-12) continue;  /* Origin poles handled by type */
        asymp->factors[fi++] = factor_real_pole(w, 1);
    }

    asymp->n_factors = fi;

    /* Build corner list */
    asymp->n_corners = 0;
    for (size_t i = 1/*skip gain*/; i < asymp->n_factors; i++) {
        if (asymp->factors[i].corner_freq > 0.0 &&
            asymp->factors[i].corner_freq < HUGE_VAL) {
            asymp->n_corners++;
        }
    }

    if (asymp->n_corners > 0) {
        asymp->corners = (AsymptoticCorner*)calloc(asymp->n_corners, sizeof(AsymptoticCorner));
        if (!asymp->corners) { asymptotic_magnitude_free(asymp); return NULL; }

        size_t ci = 0;
        for (size_t i = 1; i < asymp->n_factors; i++) {
            AsymptoteFactor *f = &asymp->factors[i];
            if (f->corner_freq > 0.0 && f->corner_freq < HUGE_VAL) {
                asymp->corners[ci].freq_rad_s = f->corner_freq;
                asymp->corners[ci].freq_log10 = log10(f->corner_freq);
                asymp->corners[ci].src_type = f->type;
                asymp->corners[ci].damping = f->damping;
                asymp->corners[ci].multiplicity = f->multiplicity;

                /* Determine slope change at this corner */
                switch (f->type) {
                    case FACTOR_REAL_ZERO:
                        asymp->corners[ci].slope_change_db_dec = 20.0 * (double)f->multiplicity;
                        break;
                    case FACTOR_REAL_POLE:
                        asymp->corners[ci].slope_change_db_dec = -20.0 * (double)f->multiplicity;
                        break;
                    case FACTOR_COMPLEX_ZERO:
                        asymp->corners[ci].slope_change_db_dec = 40.0 * (double)f->multiplicity;
                        break;
                    case FACTOR_COMPLEX_POLE:
                        asymp->corners[ci].slope_change_db_dec = -40.0 * (double)f->multiplicity;
                        break;
                    default:
                        asymp->corners[ci].slope_change_db_dec = 0.0;
                        break;
                }
                ci++;
            }
        }

        /* Sort corners by frequency */
        qsort(asymp->corners, asymp->n_corners, sizeof(AsymptoticCorner), compare_corners);
    }

    return asymp;
}

double asymptotic_magnitude_at(const AsymptoticMagnitude *asymp, double omega) {
    if (!asymp || omega <= 0.0) return -HUGE_VAL;

    double mag_db = 0.0;
    for (size_t i = 0; i < asymp->n_factors; i++) {
        mag_db += factor_asymp_mag_contribution(&asymp->factors[i], omega);
    }
    return mag_db;
}

int asymptotic_build_segments(AsymptoticMagnitude *asymp, double w_min, double w_max) {
    if (!asymp || asymp->n_corners == 0 || w_min >= w_max) return -1;

    /* Number of segments = n_corners + 1 (before first, between, after last) */
    size_t n_seg = asymp->n_corners + 1;
    asymp->segments = (BodeSlopeSegment*)calloc(n_seg, sizeof(BodeSlopeSegment));
    if (!asymp->segments) return -2;
    asymp->n_segments = n_seg;

    /* Compute initial slope: determined by integrators */
    int sys_type_contrib = 0;
    double current_slope = 0.0;
    double current_mag = 0.0;

    /* Find integrator factor if present */
    for (size_t i = 0; i < asymp->n_factors; i++) {
        if (asymp->factors[i].type == FACTOR_S) {
            sys_type_contrib = asymp->factors[i].multiplicity;
            current_slope = -20.0 * (double)sys_type_contrib;
            break;
        }
    }

    /* Add gain contribution */
    for (size_t i = 0; i < asymp->n_factors; i++) {
        if (asymp->factors[i].type == FACTOR_GAIN_K) {
            current_mag = asymp->factors[i].gain_db;
            break;
        }
    }

    /* Adjust magnitude at w_min based on integrator slope */
    if (sys_type_contrib > 0) {
        current_mag = current_mag - 20.0 * (double)sys_type_contrib * log10(w_min);
    }

    double w_prev = w_min;
    double mag_prev = current_mag;

    for (size_t i = 0; i < asymp->n_corners; i++) {
        double w_c = asymp->corners[i].freq_rad_s;

        /* Skip corners outside our range */
        if (w_c < w_min) {
            current_slope += asymp->corners[i].slope_change_db_dec;
            continue;
        }
        if (w_c > w_max) break;

        /* Segment from w_prev to w_c (sequential indexing) */
        if (i >= n_seg) break;

        asymp->segments[i].w_start = w_prev;
        asymp->segments[i].w_end = w_c;
        asymp->segments[i].slope_db_per_dec = current_slope;
        asymp->segments[i].mag_at_start_db = mag_prev;

        double mag_at_c = mag_prev + current_slope * log10(w_c / w_prev);
        asymp->segments[i].mag_at_end_db = mag_at_c;

        /* Update for next segment */
        current_slope += asymp->corners[i].slope_change_db_dec;
        w_prev = w_c;
        mag_prev = mag_at_c;
    }

    /* Final segment: w_prev to w_max */
    size_t last = n_seg - 1;
    asymp->segments[last].w_start = w_prev;
    asymp->segments[last].w_end = w_max;
    asymp->segments[last].slope_db_per_dec = current_slope;
    asymp->segments[last].mag_at_start_db = mag_prev;
    asymp->segments[last].mag_at_end_db = mag_prev + current_slope * log10(w_max / w_prev);

    return 0;
}

AsymptoticPhase* asymptotic_phase_sweep(const AsymptoticMagnitude *asymp,
                                        const double *freq_sweep, size_t n_points) {
    if (!asymp || !freq_sweep || n_points == 0) return NULL;

    AsymptoticPhase *phase = (AsymptoticPhase*)calloc(1, sizeof(AsymptoticPhase));
    if (!phase) return NULL;

    phase->freq = (double*)malloc(n_points * sizeof(double));
    phase->phase_deg = (double*)malloc(n_points * sizeof(double));
    if (!phase->freq || !phase->phase_deg) {
        asymptotic_phase_free(phase);
        return NULL;
    }

    phase->n_points = n_points;
    memcpy(phase->freq, freq_sweep, n_points * sizeof(double));

    for (size_t i = 0; i < n_points; i++) {
        double omega = freq_sweep[i];
        double total_phase = 0.0;
        for (size_t j = 0; j < asymp->n_factors; j++) {
            total_phase += factor_phase_contribution(&asymp->factors[j], omega);
        }
        phase->phase_deg[i] = total_phase;
    }

    return phase;
}

AsymptoticBode* asymptotic_bode_build(const TransferFuncCoeff *tf,
                                      const double *zeros, size_t n_zeros,
                                      const double *poles, size_t n_poles,
                                      const double *freq_sweep, size_t n_points) {
    if (!tf) return NULL;

    AsymptoticBode *abode = (AsymptoticBode*)calloc(1, sizeof(AsymptoticBode));
    if (!abode) return NULL;

    abode->tf = (TransferFuncCoeff*)tf;

    abode->mag = asymptotic_decompose(tf, zeros, n_zeros, poles, n_poles);
    if (!abode->mag) { free(abode); return NULL; }

    if (freq_sweep && n_points > 0) {
        double w_min = freq_sweep[0];
        double w_max = freq_sweep[n_points - 1];

        asymptotic_build_segments(abode->mag, w_min, w_max);

        abode->phase = asymptotic_phase_sweep(abode->mag, freq_sweep, n_points);
    }

    return abode;
}

/* ==========================================================================
 * Memory Management
 * ========================================================================== */

void asymptotic_bode_free(AsymptoticBode *abode) {
    if (!abode) return;
    asymptotic_magnitude_free(abode->mag);
    asymptotic_phase_free(abode->phase);
    free(abode);
}

void asymptotic_magnitude_free(AsymptoticMagnitude *asymp) {
    if (!asymp) return;
    free(asymp->factors);
    free(asymp->corners);
    free(asymp->segments);
    free(asymp);
}

void asymptotic_phase_free(AsymptoticPhase *phase) {
    if (!phase) return;
    free(phase->freq);
    free(phase->phase_deg);
    free(phase);
}

/* ==========================================================================
 * Corner Frequency and Slope Analysis (L5: Computational Methods)
 * ========================================================================== */

/**
 * Comparison function for qsort: sort doubles ascending.
 */
static int compare_doubles(const void *a, const void *b) {
    double da = *(const double*)a;
    double db = *(const double*)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

double* extract_corner_frequencies(const double *poles, size_t n_poles,
                                   const double *zeros, size_t n_zeros,
                                   size_t *n_corners_out) {
    size_t max_corners = n_poles + n_zeros;
    if (max_corners == 0) {
        if (n_corners_out) *n_corners_out = 0;
        return NULL;
    }

    double *corners = (double*)malloc(max_corners * sizeof(double));
    if (!corners) return NULL;

    size_t count = 0;
    for (size_t i = 0; i < n_poles; i++) {
        double w = fabs(poles[i]);
        if (w > 1e-12) {
            corners[count++] = w;
        }
    }
    for (size_t i = 0; i < n_zeros; i++) {
        double w = fabs(zeros[i]);
        if (w > 1e-12) {
            /* Avoid duplicate entries from both lists */
            int dup = 0;
            for (size_t j = 0; j < count; j++) {
                if (fabs(corners[j] - w) < 1e-9) { dup = 1; break; }
            }
            if (!dup) {
                corners[count++] = w;
            }
        }
    }

    qsort(corners, count, sizeof(double), compare_doubles);

    if (n_corners_out) *n_corners_out = count;
    return corners;
}

double asymptotic_slope_at(const AsymptoticMagnitude *asymp, double omega) {
    if (!asymp || omega <= 0.0) return 0.0;

    double slope = 0.0;
    for (size_t i = 0; i < asymp->n_factors; i++) {
        slope += factor_slope_contribution(&asymp->factors[i], omega);
    }
    return slope;
}

double low_freq_asymptote_slope(const AsymptoticMagnitude *asymp) {
    if (!asymp) return 0.0;

    /* At very low frequencies, only integrators and gain matter */
    double slope = 0.0;
    for (size_t i = 0; i < asymp->n_factors; i++) {
        if (asymp->factors[i].type == FACTOR_S) {
            slope += -20.0 * (double)asymp->factors[i].multiplicity;
        }
    }
    return slope;
}

double high_freq_asymptote_slope(const AsymptoticMagnitude *asymp) {
    if (!asymp) return 0.0;

    /* At very high frequencies, all dynamic factors contribute.
     * Total = -20 * (n_poles - n_zeros) overall.
     *
     * Count from factors: gain=0, s^n=-20n, real zero=+20/ea, real pole=-20/ea,
     *   complex zero=+40/ea, complex pole=-40/ea, delay=0
     */
    double slope = 0.0;
    for (size_t i = 0; i < asymp->n_factors; i++) {
        switch (asymp->factors[i].type) {
            case FACTOR_S:
                slope += -20.0 * (double)asymp->factors[i].multiplicity;
                break;
            case FACTOR_REAL_ZERO:
                slope += 20.0 * (double)asymp->factors[i].multiplicity;
                break;
            case FACTOR_REAL_POLE:
                slope += -20.0 * (double)asymp->factors[i].multiplicity;
                break;
            case FACTOR_COMPLEX_ZERO:
                slope += 40.0 * (double)asymp->factors[i].multiplicity;
                break;
            case FACTOR_COMPLEX_POLE:
                slope += -40.0 * (double)asymp->factors[i].multiplicity;
                break;
            default:
                break;
        }
    }
    return slope;
}

double asymptotic_max_error(const BodeTrace *exact_mag,
                            const AsymptoticMagnitude *asymp,
                            const double *freq, size_t n_points) {
    if (!exact_mag || !asymp || !freq || n_points == 0) return 0.0;

    double max_err = 0.0;
    for (size_t i = 0; i < n_points; i++) {
        double asymp_mag = asymptotic_magnitude_at(asymp, freq[i]);
        double exact_m = exact_mag->points[i].mag_db;
        double err = fabs(exact_m - asymp_mag);
        if (err > max_err) max_err = err;
    }
    return max_err;
}
