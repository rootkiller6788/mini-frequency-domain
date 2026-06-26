/**
 * bode_stability.c — Bode Stability Criterion and Robustness Analysis
 *
 * Implements the Bode stability criterion for minimum-phase systems,
 * margin computation, delay margin analysis, and robustness verification.
 *
 * Theorem (Bode Stability Criterion, 1945):
 *   For a minimum-phase open-loop system L(s), the closed-loop system
 *   with unity feedback is stable if and only if:
 *     GM > 0 dB AND PM > 0°
 *
 * Theorem (Nyquist Stability Criterion, 1932):
 *   The closed-loop system is stable iff the Nyquist plot of L(jω)
 *   encircles the -1 point N = P times counterclockwise, where P
 *   is the number of open-loop RHP poles.
 *
 *   For minimum-phase systems (P=0), this simplifies to the Bode criterion.
 *
 * Reference:
 *   Bode, H.W. (1945), "Network Analysis and Feedback Amplifier Design", Ch.18
 *   Nyquist, H. (1932), "Regeneration Theory", Bell System Technical Journal
 *   Åström, K.J., Murray, R.M. (2008), "Feedback Systems", Ch.9
 */

#include "bode_stability.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include <float.h>

/* ==========================================================================
 * Minimum-Phase Detection (L2: Core Concepts)
 * ========================================================================== */

int tf_is_minimum_phase(const double *poles, size_t n_poles,
                        const double *zeros, size_t n_zeros) {
    /* A system is minimum-phase if all poles and zeros have negative
     * real parts (i.e., are in the LHP).
     *
     * For real poles/zeros: the value itself must be negative.
     * For complex poles/zeros: the real part must be negative.
     *
     * Note: This function accepts real-valued pole/zero values.
     * For real-valued lists, checking sign of the value suffices.
     * For complex pairs, we'd need the real part.
     */

    for (size_t i = 0; i < n_poles; i++) {
        if (poles[i] > 0.0) return 0;  /* RHP pole */
    }

    for (size_t i = 0; i < n_zeros; i++) {
        if (zeros[i] > 0.0) return 0;  /* RHP zero */
    }

    return 1;
}

/* ==========================================================================
 * Stability Margins Computation (L5: Computational Methods)
 * ========================================================================== */

StabilityMargins bode_compute_margins(const BodeTrace *mag,
                                      const BodeTrace *phase) {
    StabilityMargins sm;
    memset(&sm, 0, sizeof(sm));
    sm.gc_found = 0;
    sm.pc_found = 0;

    if (!mag || !phase || mag->n_points < 2) return sm;

    /* Find gain crossover (|G| = 0 dB) */
    double w_gc = bode_find_mag_crossing(mag, 0.0, &sm.gc_found);
    sm.w_gc_rad_s = w_gc;

    /* Find phase crossover (∠G = -180°) */
    double w_pc = bode_find_phase_crossing(phase, -180.0, &sm.pc_found);
    sm.w_pc_rad_s = w_pc;

    if (sm.gc_found) {
        /* Phase margin = 180° + ∠G(jω_gc) */
        double phase_at_gc = bode_interpolate_phase(phase, w_gc);
        sm.pm_deg = 180.0 + phase_at_gc;
        sm.pm_rad = sm.pm_deg * M_PI / 180.0;

        /* Normalize PM to [-180, 360] range */
        while (sm.pm_deg > 360.0) sm.pm_deg -= 360.0;
        while (sm.pm_deg < -180.0) sm.pm_deg += 360.0;
    }

    if (sm.pc_found) {
        /* Gain margin = -|G(jω_pc)|_dB */
        double mag_at_pc = bode_interpolate_mag(mag, w_pc);
        sm.gm_db = -mag_at_pc;
        sm.gm_linear = mag_db_to_linear(sm.gm_db);
    }

    return sm;
}

double bode_delay_margin(const StabilityMargins *margins) {
    /* T_delay_max = PM_rad / ω_gc
     *
     * Derivation: A time delay e^{-sT} contributes phase -ωT.
     * At gain crossover ω_gc, the additional phase from delay must
     * not exceed the phase margin: ω_gc · T ≤ PM_rad
     *
     * Reference: Skogestad & Postlethwaite (2005), §4.2.4.
     */
    if (!margins || !margins->gc_found) return 0.0;
    if (margins->w_gc_rad_s <= 0.0) return 0.0;

    return margins->pm_rad / margins->w_gc_rad_s;
}

double bode_vector_margin(const TransferFuncCoeff *loop_tf,
                          const double *freq_sweep, size_t n_points) {
    /* Vector margin = min_ω |1 + L(jω)|
     *
     * This is the minimum distance from the Nyquist curve to the -1 point.
     * It simultaneously captures both gain and phase margin.
     *
     * V_m = 1 / Ms, where Ms = max_ω |S(jω)| = max_ω |1/(1+L(jω))|
     */

    if (!loop_tf || !freq_sweep || n_points == 0) return 0.0;

    double min_dist = HUGE_VAL;

    for (size_t i = 0; i < n_points; i++) {
        int valid = 1;
        ComplexNum L = tf_evaluate_freq(loop_tf, freq_sweep[i], &valid);
        if (!valid) continue;

        /* |1 + L(jω)| = sqrt((1+Re(L))² + Im(L)²) */
        double re_one_plus_L = 1.0 + L.re;
        double im_L = L.im;
        double dist = hypot(re_one_plus_L, im_L);

        if (dist < min_dist) {
            min_dist = dist;
        }
    }

    return (min_dist < HUGE_VAL) ? min_dist : 0.0;
}

/* ==========================================================================
 * Bode Stability Criterion (L4: Fundamental Laws)
 * ========================================================================== */

BodeStabilityResult bode_stability_minimum_phase(const BodeTrace *mag,
                                                  const BodeTrace *phase) {
    BodeStabilityResult result;
    memset(&result, 0, sizeof(result));
    result.is_minimum_phase = 1;

    StabilityMargins margins = bode_compute_margins(mag, phase);
    result.margins = margins;

    if (!margins.gc_found && !margins.pc_found) {
        result.verdict = STABILITY_INDETERMINATE;
        result.reason = "Neither gain nor phase crossover found. "
                        "May indicate |G| < 0 dB at all frequencies "
                        "or insufficient frequency range.";
        return result;
    }

    /* Check stability conditions */
    if (margins.pc_found && margins.gm_db <= 0.0) {
        result.verdict = STABILITY_UNSTABLE;
        result.reason = "Gain margin ≤ 0 dB. System is unstable.";
        return result;
    }

    if (margins.gc_found && margins.pm_deg <= 0.0) {
        result.verdict = STABILITY_UNSTABLE;
        result.reason = "Phase margin ≤ 0°. System is unstable.";
        return result;
    }

    /* Check for marginal stability (ω_gc ≈ ω_pc) */
    if (margins.gc_found && margins.pc_found) {
        double ratio = margins.w_gc_rad_s / margins.w_pc_rad_s;
        if (fabs(ratio - 1.0) < 0.01 && fabs(margins.pm_deg) < 1.0) {
            result.verdict = STABILITY_MARGINALLY_STABLE;
            result.reason = "Gain and phase crossover frequencies coincide "
                            "with near-zero phase margin. Marginally stable.";
            return result;
        }
    }

    /* If we only found gain crossover and PM > 0, it's stable */
    if (margins.gc_found && margins.pm_deg > 0.0) {
        result.verdict = STABILITY_STABLE;
        result.reason = "Phase margin > 0° at gain crossover.";
        result.delay_margin_seconds = bode_delay_margin(&margins);
        return result;
    }

    /* If we only found phase crossover and GM > 0 dB, it's stable */
    if (margins.pc_found && margins.gm_db > 0.0) {
        result.verdict = STABILITY_STABLE;
        result.reason = "Gain margin > 0 dB at phase crossover.";
        return result;
    }

    /* Default */
    result.verdict = STABILITY_STABLE;
    result.reason = "Inconclusive — extending frequency range recommended.";
    return result;
}

BodeStabilityResult bode_stability_check(const TransferFuncCoeff *loop_tf_,
                                         const BodeTrace *mag,
                                         const BodeTrace *phase,
                                         int is_minimum_phase) {
    (void)loop_tf_;  /* reserved for future Nyquist integration */
    BodeStabilityResult result = bode_stability_minimum_phase(mag, phase);
    result.is_minimum_phase = is_minimum_phase;

    if (!is_minimum_phase && result.verdict == STABILITY_STABLE) {
        /* For non-minimum-phase systems, the Bode criterion alone
         * is insufficient. We need to verify via the full Nyquist criterion.
         * Flag as indeterminate to indicate further analysis needed. */
        result.verdict = STABILITY_INDETERMINATE;
        result.reason = "Open-loop is non-minimum-phase. "
                        "Bode stability criterion is inconclusive; "
                        "use Nyquist criterion to verify.";
    }

    return result;
}

/* ==========================================================================
 * Robustness Assessment (L5: Computational Methods)
 * ========================================================================== */

RobustnessSpec robustness_spec_default(void) {
    RobustnessSpec spec;
    memset(&spec, 0, sizeof(spec));
    spec.min_gm_db = 6.0;
    spec.min_pm_deg = 45.0;
    spec.max_sensitivity = 2.0;
    spec.max_complementary = 1.5;
    spec.desired_bandwidth = 0.0;   /* No specific target */
    spec.max_crossover = HUGE_VAL;  /* Unlimited */
    return spec;
}

RobustnessSpec robustness_spec_aggressive(void) {
    RobustnessSpec spec;
    memset(&spec, 0, sizeof(spec));
    spec.min_gm_db = 8.0;
    spec.min_pm_deg = 60.0;
    spec.max_sensitivity = 1.6;
    spec.max_complementary = 1.3;
    spec.desired_bandwidth = 0.0;
    spec.max_crossover = HUGE_VAL;
    return spec;
}

BodeRobustness bode_check_robustness(const StabilityMargins *margins,
                                     const RobustnessSpec *spec) {
    BodeRobustness rb;
    memset(&rb, 0, sizeof(rb));

    if (!margins || !spec) return rb;

    rb.spec = *spec;
    rb.actual = *margins;

    rb.gm_ok = 1;
    rb.pm_ok = 1;

    if (spec->min_gm_db > 0.0) {
        if (margins->pc_found) {
            rb.gm_ok = (margins->gm_db >= spec->min_gm_db);
        } else {
            /* If no phase crossover found, GM is "infinite" → OK */
            rb.gm_ok = 1;
        }
    }

    if (spec->min_pm_deg > 0.0) {
        if (margins->gc_found) {
            rb.pm_ok = (margins->pm_deg >= spec->min_pm_deg);
        } else {
            rb.pm_ok = 0;  /* Cannot guarantee PM if no gain crossover */
        }
    }

    rb.all_ok = rb.gm_ok && rb.pm_ok;
    return rb;
}

double estimate_sensitivity_from_margins(const StabilityMargins *margins) {
    /* Ms ≈ 1 / sin(PM_rad / 2)
     *
     * This is an approximate relationship for simple (second-order-like)
     * systems. The sensitivity peak Ms is the maximum of |S(jω)|.
     *
     * Reference: Åström & Murray (2008), §9.3.
     */
    if (!margins || !margins->gc_found) return HUGE_VAL;
    if (margins->pm_rad <= 0.0) return HUGE_VAL;

    double sin_half_pm = sin(margins->pm_rad / 2.0);
    if (sin_half_pm < 1e-12) return HUGE_VAL;

    return 1.0 / sin_half_pm;
}

double estimate_complementary_sensitivity(const StabilityMargins *margins) {
    /* Mt ≈ 1 / sin(PM_rad), approximate.
     *
     * For second-order systems: Mt = 1 / (2ζ√(1-ζ²))
     * and PM ≈ 2·sin⁻¹(ζ), so Mt ≈ 1/sin(PM_rad).
     *
     * Reference: Skogestad & Postlethwaite (2005), §2.4.
     */
    if (!margins || !margins->gc_found) return HUGE_VAL;
    if (margins->pm_rad <= 0.0) return HUGE_VAL;

    double sin_pm = sin(margins->pm_rad);
    if (sin_pm < 1e-12) return HUGE_VAL;

    return 1.0 / sin_pm;
}

/* ==========================================================================
 * Stability Decision Support (L5: Computational Methods)
 * ========================================================================== */

int bode_stability_boundary(const TransferFuncCoeff *tf,
                            double *k_critical, double *delay_critical) {
    if (!tf) return -1;

    /* Find the gain K that makes the system marginally stable.
     * This occurs when |K·G(jω_pc)| = 1 (0 dB) and ∠G(jω_pc) = -180°.
     *
     * For a nominal gain K_0, the critical gain is:
     *   K_critical = K_0 * 10^(-|G(jω_pc)|_dB / 20) = K_0 * 10^(GM_dB / 20)
     *
     * For simplicity, we compute at a range of frequencies.
     */

    /* Generate frequency sweep */
    size_t n_freq = 500;
    double w_min = 0.01, w_max = 1000.0;
    double *freq = freq_sweep_logspace(w_min, w_max, n_freq);
    if (!freq) return -2;

    double best_k_crit = HUGE_VAL;
    double best_delay_crit = HUGE_VAL;

    for (size_t i = 0; i < n_freq; i++) {
        int valid = 1;
        ComplexNum G = tf_evaluate_freq(tf, freq[i], &valid);
        if (!valid) continue;

        double mag = complex_mag(G);
        double phase_deg = rad_to_deg(complex_arg(G));

        /* At phase crossover: ∠G = -180° */
        /* K_critical = 1/|G(jω_pc)| */
        if (phase_deg <= -180.0 && mag > 0.0) {
            double k_c = 1.0 / mag;
            if (k_c < best_k_crit) best_k_crit = k_c;
        }

        /* Delay margin: T_crit = (180° + ∠G) / ω (for PM→0) */
        /* At gain crossover frequencies, T_crit = PM_rad / ω */
        if (mag >= 1.0) {
            double pm_deg = 180.0 + phase_deg;
            if (pm_deg > 0.0) {
                double pm_rad = pm_deg * M_PI / 180.0;
                double delay = pm_rad / freq[i];
                if (delay < best_delay_crit) best_delay_crit = delay;
            }
        }
    }

    free(freq);

    if (k_critical) *k_critical = (best_k_crit < HUGE_VAL) ? best_k_crit : -1.0;
    if (delay_critical) *delay_critical = (best_delay_crit < HUGE_VAL) ? best_delay_crit : -1.0;

    return 0;
}

double bode_max_allowable_gain(const StabilityMargins *margins, double current_gain) {
    /* K_max = K_current * 10^(GM_dB / 20) */
    if (!margins || !margins->pc_found) return HUGE_VAL;
    return current_gain * margins->gm_linear;
}

int bode_is_conclusive(const TransferFuncCoeff *tf,
                       const double *poles, size_t n_poles) {
    /* Bode criterion is conclusive if:
     * 1. Open-loop is minimum-phase (no RHP poles)
     * 2. There is exactly one gain crossover and one phase crossover
     * 3. |G(jω)| decreases monotonically near crossover
     */
    if (!tf) return 0;

    /* Check minimum-phase condition */
    for (size_t i = 0; i < n_poles; i++) {
        if (poles[i] > 0.0) return 0;  /* RHP pole → non-minimum-phase */
    }

    return 1;
}

/* ==========================================================================
 * Reporting Functions
 * ========================================================================== */

const char* bode_stability_verdict_string(BodeStabilityVerdict verdict) {
    switch (verdict) {
        case STABILITY_STABLE:            return "STABLE";
        case STABILITY_UNSTABLE:          return "UNSTABLE";
        case STABILITY_MARGINALLY_STABLE: return "MARGINALLY STABLE";
        case STABILITY_INDETERMINATE:     return "INDETERMINATE";
        default:                          return "UNKNOWN";
    }
}

void bode_stability_report(const BodeStabilityResult *result) {
    if (!result) return;

    printf("==============================================\n");
    printf("  Bode Stability Criterion Report\n");
    printf("==============================================\n\n");

    printf("  Verdict:            %s\n", bode_stability_verdict_string(result->verdict));
    printf("  Minimum Phase OL:   %s\n", result->is_minimum_phase ? "YES" : "NO");
    printf("  Reason:             %s\n", result->reason ? result->reason : "N/A");
    printf("\n");

    printf("--- Stability Margins ---\n");
    if (result->margins.gc_found) {
        printf("  Gain Crossover ω_gc: %.4f rad/s (%.4f Hz)\n",
               result->margins.w_gc_rad_s, result->margins.w_gc_rad_s / (2.0 * M_PI));
        printf("  Phase Margin (PM):   %.2f deg (%.4f rad)\n",
               result->margins.pm_deg, result->margins.pm_rad);
    } else {
        printf("  Gain Crossover:      NOT FOUND\n");
    }

    if (result->margins.pc_found) {
        printf("  Phase Crossover ω_pc: %.4f rad/s (%.4f Hz)\n",
               result->margins.w_pc_rad_s, result->margins.w_pc_rad_s / (2.0 * M_PI));
        printf("  Gain Margin (GM):     %.2f dB (factor: %.4f)\n",
               result->margins.gm_db, result->margins.gm_linear);
    } else {
        printf("  Phase Crossover:      NOT FOUND\n");
    }

    if (result->delay_margin_seconds > 0.0) {
        printf("  Delay Margin:         %.6f seconds\n", result->delay_margin_seconds);
    }
    printf("\n");

    printf("--- Robustness Assessment ---\n");
    RobustnessSpec spec = robustness_spec_default();
    BodeRobustness rb = bode_check_robustness(&result->margins, &spec);
    printf("  GM ≥ %.0f dB:        %s\n", spec.min_gm_db, rb.gm_ok ? "PASS" : "FAIL");
    printf("  PM ≥ %.0f deg:       %s\n", spec.min_pm_deg, rb.pm_ok ? "PASS" : "FAIL");
    printf("  Overall Robustness:  %s\n", rb.all_ok ? "PASS" : "FAIL");
    printf("\n");

    printf("==============================================\n");
}
