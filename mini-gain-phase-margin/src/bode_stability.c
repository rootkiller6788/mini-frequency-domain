/**
 * bode_stability.c — Bode Stability Criterion and Gain-Phase Relation
 *
 * Implements Bode stability criterion application, Bode diagram
 * computation (exact + asymptotic), gain-phase relation analysis,
 * conditional stability detection, and margin sensitivity.
 *
 * Key Theorems Implemented (L4):
 *   - Bode stability criterion for minimum-phase systems
 *   - Bode gain-phase relation (slope → phase prediction)
 *   - Conditional stability detection and characterization
 *   - Margin sensitivity to parameter variations
 *
 * Reference:
 *   - Bode (1945) "Network Analysis and Feedback Amplifier Design"
 *   - Ogata (2010), Ch.10
 *   - Franklin et al. (2019), Ch.6
 *   - Astrom & Murray (2008), Ch.9
 */

#include "bode_stability.h"
#include "frequency_response.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* Bode Diagram Computation                                            */
/* ------------------------------------------------------------------ */

int compute_bode_diagram(const TransferFunction *plant,
                         const double *omega, int n,
                         BodeDiagram *bd) {
    if (!plant || !omega || n < 2 || !bd) return -1;
    memset(bd, 0, sizeof(BodeDiagram));

    bd->omega = calloc((size_t)n, sizeof(double));
    bd->mag_db_exact = calloc((size_t)n, sizeof(double));
    bd->mag_db_asymptotic = calloc((size_t)n, sizeof(double));
    bd->phase_deg_exact = calloc((size_t)n, sizeof(double));
    bd->phase_deg_asymptotic = calloc((size_t)n, sizeof(double));

    if (!bd->omega || !bd->mag_db_exact || !bd->mag_db_asymptotic
        || !bd->phase_deg_exact || !bd->phase_deg_asymptotic) {
        bode_diagram_free(bd);
        return -1;
    }
    bd->n = (size_t)n;

    /* Exact computation */
    for (int i = 0; i < n; i++) {
        bd->omega[i] = omega[i];
        double real, imag, mag, phase;
        eval_freq_resp_single(plant, omega[i], &real, &imag, &mag, &phase);
        bd->mag_db_exact[i] = freq_response_mag_to_db(mag);
        bd->phase_deg_exact[i] = phase * 180.0 / M_PI;
    }

    /* Asymptotic computation */
    double *mag_asymp = eval_asymptotic_bode(plant, omega, n);
    if (mag_asymp) {
        memcpy(bd->mag_db_asymptotic, mag_asymp, (size_t)n * sizeof(double));
        free(mag_asymp);
    }

    /* Asymptotic phase: piecewise constant approximation.
     * DC gain determines low-frequency asymptote. */
    /* Compute DC gain considering integrators */
    int n_int = 0;
    for (int i = 0; i < plant->n_poles; i++) {
        if (fabs(plant->poles_real[i]) < 1e-15
            && fabs(plant->poles_imag[i]) < 1e-15) {
            n_int++;
        }
    }
    /* Count non-zero poles and zeros for phase contributions */
    for (int i = 0; i < n; i++) {
        double om = omega[i];
        int total_phase_deg = -90 * n_int; /* Integrator contribution */
        for (int j = 0; j < plant->n_poles; j++) {
            double bf = hypot(plant->poles_real[j], plant->poles_imag[j]);
            if (bf > 1e-15) {
                if (om < bf / 10.0) total_phase_deg += 0;
                else if (om > bf * 10.0) total_phase_deg -= 90;
                else total_phase_deg -= 45; /* Transition region */
            }
        }
        for (int j = 0; j < plant->n_zeros; j++) {
            double bf = hypot(plant->zeros_real[j], plant->zeros_imag[j]);
            if (bf > 1e-15) {
                if (om < bf / 10.0) total_phase_deg += 0;
                else if (om > bf * 10.0) total_phase_deg += 90;
                else total_phase_deg += 45;
            }
        }
        bd->phase_deg_asymptotic[i] = (double)total_phase_deg;
    }

    return 0;
}

void bode_diagram_free(BodeDiagram *bd) {
    if (!bd) return;
    free(bd->omega);
    free(bd->mag_db_exact);
    free(bd->mag_db_asymptotic);
    free(bd->phase_deg_exact);
    free(bd->phase_deg_asymptotic);
    free(bd->breakpoints);
    free(bd->segments);
    memset(bd, 0, sizeof(BodeDiagram));
}

/* ------------------------------------------------------------------ */
/* Bode Asymptote Computation                                          */
/* ------------------------------------------------------------------ */

static int compare_dbl(const void *a, const void *b) {
    double da = *(const double*)a;
    double db = *(const double*)b;
    return (da > db) ? 1 : (da < db) ? -1 : 0;
}

int compute_bode_asymptotes(const TransferFunction *plant,
                            double omega_min, double omega_max,
                            BodeDiagram *bd) {
    if (!plant || !bd || omega_min <= 0.0 || omega_max <= omega_min) return -1;

    /* Collect all break frequencies */
    int total_breaks = plant->n_poles + plant->n_zeros;
    if (total_breaks == 0) return -1;

    double *breaks = calloc((size_t)total_breaks, sizeof(double));
    if (!breaks) return -1;

    int nb = 0;
    for (int i = 0; i < plant->n_poles; i++) {
        double bf = hypot(plant->poles_real[i], plant->poles_imag[i]);
        if (bf > 1e-15) breaks[nb++] = bf;
    }
    for (int i = 0; i < plant->n_zeros; i++) {
        double bf = hypot(plant->zeros_real[i], plant->zeros_imag[i]);
        if (bf > 1e-15) breaks[nb++] = bf;
    }

    /* Sort break frequencies */
    qsort(breaks, (size_t)nb, sizeof(double), compare_dbl);

    /* Build asymptote segments */
    int n_seg = nb + 1;
    BodeAsymptote *segs = calloc((size_t)n_seg, sizeof(BodeAsymptote));
    if (!segs) { free(breaks); return -1; }

    /* Count integrators for initial slope */
    int n_int = 0;
    for (int i = 0; i < plant->n_poles; i++) {
        if (fabs(plant->poles_real[i]) < 1e-15
            && fabs(plant->poles_imag[i]) < 1e-15) n_int++;
    }

    double current_slope = -20.0 * (double)n_int;
    /* DC gain at ω = 1 rad/s baseline */
    double dc_mag_db = 20.0 * log10(fabs(plant->gain));
    /* Account for integrators: at ω=1, contribution is 0 dB for integrators
       since 20·log₁₀(1/|jω|) = 0 at ω=1 */
    double mag_start = dc_mag_db;

    double om_prev = omega_min;
    for (int s = 0; s < n_seg; s++) {
        segs[s].omega_start = om_prev;
        if (s < nb) {
            segs[s].omega_end = breaks[s];
        } else {
            segs[s].omega_end = omega_max;
        }
        segs[s].slope_db_per_dec = current_slope;
        segs[s].mag_at_start = mag_start;

        /* Update for next segment */
        if (s < nb) {
            double om_break = breaks[s];
            /* Determine slope change at this break */
            for (int i = 0; i < plant->n_poles; i++) {
                double bf = hypot(plant->poles_real[i], plant->poles_imag[i]);
                if (fabs(bf - om_break) < 1e-10) current_slope -= 20.0;
            }
            for (int i = 0; i < plant->n_zeros; i++) {
                double bf = hypot(plant->zeros_real[i], plant->zeros_imag[i]);
                if (fabs(bf - om_break) < 1e-10) current_slope += 20.0;
            }
            mag_start = segs[s].mag_at_start
                      + current_slope * log10(om_break / om_prev);
            om_prev = om_break;
        }
    }

    bd->segments = segs;
    bd->n_segments = n_seg;
    bd->breakpoints = breaks;
    bd->n_breakpoints = nb;

    return 0;
}

/* ------------------------------------------------------------------ */
/* Bode Stability Criterion                                            */
/* ------------------------------------------------------------------ */

int apply_bode_stability_criterion(const FrequencyResponse *L,
                                   int is_min_phase, int n_open_rhp,
                                   BodeStability *bs) {
    if (!L || !bs || L->n < 2) return -1;
    memset(bs, 0, sizeof(BodeStability));

    bs->is_minimum_phase = is_min_phase;
    (void)n_open_rhp;  /* Used for non-minimum-phase case */

    /* Find gain crossovers */
    int gc_idx[64], ngc = 0;
    find_gain_crossovers(L, gc_idx, 64, &ngc);
    bs->n_gain_crossings = ngc;

    if (ngc > 0) {
        bs->gain_cross_omega = calloc((size_t)ngc, sizeof(double));
        if (bs->gain_cross_omega) {
            for (int i = 0; i < ngc; i++) {
                interpolate_crossover(L, gc_idx[i], 0,
                                      &bs->gain_cross_omega[i]);
            }
        }
    }

    /* Find phase crossovers */
    int pc_idx[64], npc = 0;
    find_phase_crossovers(L, pc_idx, 64, &npc);
    bs->n_phase_crossings = npc;

    if (npc > 0) {
        bs->phase_cross_omega = calloc((size_t)npc, sizeof(double));
        if (bs->phase_cross_omega) {
            for (int i = 0; i < npc; i++) {
                interpolate_crossover(L, pc_idx[i], 1,
                                      &bs->phase_cross_omega[i]);
            }
        }
    }

    /* Compute GM and PM from Bode */
    GainMargin gm;
    PhaseMargin pm;
    compute_gain_margin(L, &gm);
    compute_phase_margin(L, &pm);
    bs->gm_db_bode  = gm.gm_db;
    bs->pm_deg_bode = pm.pm_deg;

    /* Conditional stability */
    bs->is_conditional = detect_conditional_stability(L);
    if (bs->is_conditional && gm.gm_linear < INFINITY && gm.gm_linear > 0.0) {
        bs->gain_increase_limit = (1.0 / gm.gm_linear);
        bs->gain_decrease_limit = gm.gm_linear;
    }

    /* Bode stability verdict */
    if (is_min_phase) {
        if (ngc == 1 && pm.pm_deg > 0.0) {
            bs->is_stable = 1;
            bs->verdict = "Stable (Bode criterion: PM > 0 at unique crossover)";
        } else if (bs->is_conditional) {
            /* Conditionally stable: check if nominal gain is in stable range */
            if (pm.pm_deg > 0.0 && gm.gm_db > 0.0) {
                bs->is_stable = 1;
                bs->verdict = "Conditionally stable at nominal gain";
            } else {
                bs->is_stable = 0;
                bs->verdict = "Conditionally unstable at nominal gain";
            }
        } else if (pm.pm_deg <= 0.0) {
            bs->is_stable = 0;
            bs->verdict = "Unstable (Bode: PM ≤ 0)";
        } else {
            bs->is_stable = 1;
            bs->verdict = "Stable";
        }
    } else {
        /* Non-minimum phase: Bode criterion alone insufficient */
        bs->is_stable = (pm.pm_deg > 0.0 && gm.gm_db > 0.0) ? 1 : 0;
        if (!bs->is_stable) {
            bs->verdict = "Likely unstable (non-minimum phase, margins negative)";
        } else {
            bs->verdict = "Possibly stable (non-minimum phase, use Nyquist to confirm)";
        }
    }

    return 0;
}

void bode_stability_free(BodeStability *bs) {
    if (!bs) return;
    free(bs->gain_cross_omega);
    free(bs->phase_cross_omega);
    memset(bs, 0, sizeof(BodeStability));
}

int detect_conditional_stability(const FrequencyResponse *L) {
    if (!L || L->n < 2) return 0;
    int gc_idx[64], ngc = 0;
    find_gain_crossovers(L, gc_idx, 64, &ngc);
    /* Conditional stability: 3+ gain crossovers */
    return (ngc >= 3) ? 1 : 0;
}

/* ------------------------------------------------------------------ */
/* Gain-Phase Relation Analysis                                        */
/* ------------------------------------------------------------------ */

int analyze_gain_phase_relation(const FrequencyResponse *L,
                                double omega_c, GainPhaseRelation *gpr) {
    if (!L || !gpr || L->n < 3) return -1;
    memset(gpr, 0, sizeof(GainPhaseRelation));

    gpr->omega_c = omega_c;

    /* Local slope at ω_c */
    gpr->slope_at_cross = compute_local_slope(L, omega_c);

    /* Find actual phase at ω_c by interpolation */
    double phase_act = 0.0;
    for (size_t i = 0; i < L->n - 1; i++) {
        if (L->omega[i] <= omega_c && L->omega[i + 1] >= omega_c) {
            double t = (omega_c - L->omega[i])
                     / (L->omega[i + 1] - L->omega[i]);
            phase_act = L->phase[i] + t * (L->phase[i + 1] - L->phase[i]);
            break;
        }
    }
    gpr->actual_phase = phase_act * 180.0 / M_PI;

    /* Predict phase from slope */
    double n = gpr->slope_at_cross / 20.0;
    double predicted_phase = n * 90.0;
    gpr->predicted_phase = predicted_phase;
    gpr->phase_discrepancy = gpr->actual_phase - gpr->predicted_phase;

    gpr->pm_from_slope = 180.0 + predicted_phase;
    gpr->pm_actual = 180.0 - fabs(gpr->actual_phase);
    gpr->slope_valid = (fabs(gpr->phase_discrepancy) < 30.0) ? 1 : 0;

    return 0;
}

double compute_local_slope(const FrequencyResponse *L, double omega_target) {
    if (!L || L->n < 3) return 0.0;

    /* Find index nearest to omega_target */
    size_t idx = 0;
    double min_dist = INFINITY;
    for (size_t i = 0; i < L->n; i++) {
        double d = fabs(L->omega[i] - omega_target);
        if (d < min_dist) { min_dist = d; idx = i; }
    }

    if (idx == 0 || idx >= L->n - 1) {
        /* Use one-sided difference */
        if (idx == 0 && L->n >= 2) {
            double d_log_om = log10(L->omega[1]) - log10(L->omega[0]);
            double d_mag = freq_response_mag_to_db(L->magnitude[1])
                         - freq_response_mag_to_db(L->magnitude[0]);
            return (d_log_om > 0) ? d_mag / d_log_om : 0.0;
        }
        return 0.0;
    }

    /* Centered difference in log₁₀(ω) */
    double log_lo = log10(L->omega[idx - 1]);
    double log_hi = log10(L->omega[idx + 1]);
    double mag_lo = freq_response_mag_to_db(L->magnitude[idx - 1]);
    double mag_hi = freq_response_mag_to_db(L->magnitude[idx + 1]);

    double d_log = log_hi - log_lo;
    if (d_log < 1e-15) return 0.0;

    return (mag_hi - mag_lo) / d_log;
}

double compute_phase_from_slope(double slope_db_per_dec,
                                int is_min_phase, int n_rhp_zeros) {
    double n = slope_db_per_dec / 20.0;
    double phase = n * 90.0;
    if (!is_min_phase) {
        /* RHP zeros add extra phase lag */
        phase -= 90.0 * (double)n_rhp_zeros;
    }
    return phase;
}

/* ------------------------------------------------------------------ */
/* Margin Sensitivity                                                  */
/* ------------------------------------------------------------------ */

int compute_margin_sensitivity(const TransferFunction *plant_nominal,
                               int param_index, int is_pole,
                               double *d_gm_db_dp, double *d_pm_deg_dp) {
    if (!plant_nominal || !d_gm_db_dp || !d_pm_deg_dp) return -1;

    /* Finite-difference approximation */
    double epsilon = 1e-6;
    TransferFunction *perturbed = tf_alloc(plant_nominal->poles_capacity,
                                            plant_nominal->zeros_capacity);
    if (!perturbed) return -1;

    /* Copy nominal */
    perturbed->gain = plant_nominal->gain;
    perturbed->delay = plant_nominal->delay;
    perturbed->has_delay = plant_nominal->has_delay;
    for (int i = 0; i < plant_nominal->n_poles; i++) {
        tf_add_pole(perturbed, plant_nominal->poles_real[i],
                    plant_nominal->poles_imag[i]);
    }
    for (int i = 0; i < plant_nominal->n_zeros; i++) {
        tf_add_zero(perturbed, plant_nominal->zeros_real[i],
                    plant_nominal->zeros_imag[i]);
    }

    /* Apply perturbation */
    if (is_pole == 1 && param_index < perturbed->n_poles) {
        perturbed->poles_real[param_index] += epsilon;
    } else if (is_pole == 0 && param_index < perturbed->n_zeros) {
        perturbed->zeros_real[param_index] += epsilon;
    } else if (is_pole < 0) {
        perturbed->gain += epsilon;
    }

    /* Evaluate margins for nominal and perturbed */
    int n_freq = 200;
    double *omega = generate_frequency_grid(0.01, 1000.0, n_freq, GRID_LOGARITHMIC);
    if (!omega) { tf_free(perturbed); return -1; }

    FrequencyResponse *L_nom = eval_frequency_response(plant_nominal, omega, n_freq);
    FrequencyResponse *L_pert = eval_frequency_response(perturbed, omega, n_freq);

    if (L_nom && L_pert) {
        StabilityMargins sm_nom, sm_pert;
        compute_stability_margins(L_nom, &sm_nom);
        compute_stability_margins(L_pert, &sm_pert);

        *d_gm_db_dp  = (sm_pert.gm.gm_db - sm_nom.gm.gm_db) / epsilon;
        *d_pm_deg_dp = (sm_pert.pm.pm_deg - sm_nom.pm.pm_deg) / epsilon;
    } else {
        *d_gm_db_dp  = 0.0;
        *d_pm_deg_dp = 0.0;
    }

    freq_response_free(L_nom);
    freq_response_free(L_pert);
    tf_free(perturbed);
    free(omega);
    return 0;
}

int find_most_sensitive_parameter(const TransferFunction *plant,
                                  int *param_type, int *param_index,
                                  double *sensitivity) {
    if (!plant || !param_type || !param_index || !sensitivity) return -1;

    double max_sens = 0.0;
    int max_type = 0, max_idx = 0;

    /* Check gain sensitivity */
    double d_gm, d_pm;
    compute_margin_sensitivity(plant, 0, -1, &d_gm, &d_pm);
    double sens_gain = sqrt(d_gm * d_gm + d_pm * d_pm);
    if (sens_gain > max_sens) { max_sens = sens_gain; max_type = -1; max_idx = 0; }

    /* Check each pole */
    for (int i = 0; i < plant->n_poles; i++) {
        compute_margin_sensitivity(plant, i, 1, &d_gm, &d_pm);
        double sens = sqrt(d_gm * d_gm + d_pm * d_pm);
        if (sens > max_sens) { max_sens = sens; max_type = 1; max_idx = i; }
    }

    /* Check each zero */
    for (int i = 0; i < plant->n_zeros; i++) {
        compute_margin_sensitivity(plant, i, 0, &d_gm, &d_pm);
        double sens = sqrt(d_gm * d_gm + d_pm * d_pm);
        if (sens > max_sens) { max_sens = sens; max_type = 0; max_idx = i; }
    }

    *param_type  = max_type;
    *param_index = max_idx;
    *sensitivity = max_sens;
    return 0;
}
