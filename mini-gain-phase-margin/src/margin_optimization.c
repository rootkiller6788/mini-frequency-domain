/**
 * margin_optimization.c — Margin Optimization and Tradeoff Analysis
 *
 * Implements lead/lag compensator design for target margins,
 * margin tradeoff computation, bandwidth-margin analysis,
 * and fundamental limit computations.
 *
 * Design Philosophy (L5):
 *   - Lead compensator: adds phase at crossover → improves PM
 *   - Lag compensator: adds low-frequency gain → improves GM
 *   - Lead-lag: combines both for simultaneous GM and PM improvement
 *   - Gain optimization: simple P-control for PM target
 *
 * Fundamental Limits (L4):
 *   - Bode gain-phase relation bounds achievable PM
 *   - RHP zeros limit achievable bandwidth
 *   - Sensitivity peak has a hard lower bound for non-minimum-phase plants
 *
 * Reference:
 *   - Ogata (2010), §10.7-10.8
 *   - Franklin et al. (2019), §6.7
 *   - Astrom & Murray (2008), Ch.11
 *   - Skogestad & Postlethwaite (2005), §5.6-5.8
 */

#include "margin_optimization.h"
#include "bode_stability.h"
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
/* Lead Compensator Design for Phase Margin                            */
/* ------------------------------------------------------------------ */

int design_lead_for_pm(const TransferFunction *plant,
                       double target_pm, LeadDesign *ld) {
    if (!plant || !ld || target_pm <= 0.0 || target_pm >= 180.0) return -1;
    memset(ld, 0, sizeof(LeadDesign));

    /* Step 1: Evaluate plant phase at a range of frequencies */
    int n_freq = 1000;
    double *omega = generate_frequency_grid(0.01, 1000.0, n_freq, GRID_LOGARITHMIC);
    if (!omega) return -1;

    FrequencyResponse *G = eval_frequency_response(plant, omega, n_freq);
    if (!G) { free(omega); return -1; }

    /* Step 2: Find gain crossover for unity-gain plant */
    double omega_c_plant = 1.0;
    double pm_plant = 0.0;
    for (int i = 0; i < n_freq - 1; i++) {
        if ((G->magnitude[i] - 1.0) * (G->magnitude[i + 1] - 1.0) <= 0.0) {
            double t = fabs(G->magnitude[i] - 1.0)
                     / (fabs(G->magnitude[i] - 1.0) + fabs(G->magnitude[i + 1] - 1.0));
            omega_c_plant = G->omega[i] + t * (G->omega[i + 1] - G->omega[i]);
            double phase_at_c = G->phase[i] + t * (G->phase[i + 1] - G->phase[i]);
            pm_plant = 180.0 + phase_at_c * 180.0 / M_PI;
            break;
        }
    }

    /* Step 3: Determine needed phase boost */
    double safety = 5.0; /* Safety margin for lead center frequency shift */
    double phi_needed = target_pm - pm_plant + safety;
    if (phi_needed <= 0.0) {
        /* PM already achieved without lead — just set */
        ld->K = 1.0;
        ld->alpha = 1.0;
        ld->T = 1.0;
        ld->phi_max_deg = 0.0;
        ld->omega_max = omega_c_plant;
        ld->achieved_pm_deg = pm_plant;
        ld->achieved_gm_db = 0.0;
        ld->achieved_omega_c = omega_c_plant;
        freq_response_free(G);
        free(omega);
        return 0;
    }
    if (phi_needed > 65.0) {
        /* Single lead stage max ~65°, need multiple leads */
        phi_needed = 65.0;
    }

    /* Step 4: Compute lead parameters */
    double phi_rad = phi_needed * M_PI / 180.0;
    ld->alpha = (1.0 + sin(phi_rad)) / (1.0 - sin(phi_rad));
    ld->phi_max_deg = phi_needed;

    /* Lead max phase occurs at ω_max = 1/(T·√α). Place ω_max at ω_c_plant */
    ld->omega_max = omega_c_plant;
    ld->T = 1.0 / (omega_c_plant * sqrt(ld->alpha));

    /* Step 5: Adjust gain so that |L(jω_c)| = 1 at new crossover */
    /* Magnitude of lead at ω_max: |C(jω_max)| = √α */
    /* So plant * lead at ω_c_plant has magnitude |G(jω_c)| * √α * K */
    double G_mag_at_wc = 0.0;
    for (int i = 0; i < n_freq - 1; i++) {
        if (G->omega[i] <= omega_c_plant && G->omega[i + 1] >= omega_c_plant) {
            double t = (omega_c_plant - G->omega[i])
                     / (G->omega[i + 1] - G->omega[i]);
            G_mag_at_wc = G->magnitude[i] + t * (G->magnitude[i + 1] - G->magnitude[i]);
            break;
        }
    }
    if (G_mag_at_wc < 1e-10) G_mag_at_wc = 1e-10;
    ld->K = 1.0 / (G_mag_at_wc * sqrt(ld->alpha));

    /* Step 6: Verify with compensated system */
    TransferFunction *lead_tf = tf_create_lead(ld->K, ld->alpha, ld->T);
    if (lead_tf) {
        /* Build compensated loop: L = G * C */
        FrequencyResponse *C_resp = eval_frequency_response(lead_tf, omega, n_freq);
        if (C_resp) {
            FrequencyResponse *L_comp = freq_response_series(G, C_resp);
            if (L_comp) {
                StabilityMargins sm;
                compute_stability_margins(L_comp, &sm);
                ld->achieved_pm_deg = sm.pm.pm_deg;
                ld->achieved_gm_db  = sm.gm.gm_db;
                ld->achieved_omega_c = sm.pm.omega_gain_cross;
                freq_response_free(L_comp);
            }
            freq_response_free(C_resp);
        }
        tf_free(lead_tf);
    }

    freq_response_free(G);
    free(omega);
    return 0;
}

/* ------------------------------------------------------------------ */
/* Lag Compensator Design for Gain Margin                              */
/* ------------------------------------------------------------------ */

int design_lag_for_gm(const TransferFunction *plant,
                      double gm_deficit, LagDesign *ld) {
    if (!plant || !ld || gm_deficit <= 0.0) return -1;
    memset(ld, 0, sizeof(LagDesign));

    /* Lag gives β low-frequency gain boost.
     * β = 10^(gm_deficit/20)
     * Place corner 1/T at least one decade below crossover. */
    ld->beta = pow(10.0, gm_deficit / 20.0);
    ld->low_freq_boost_db = gm_deficit;
    ld->high_freq_gain_db = 0.0;

    /* Find approximate crossover */
    int n_freq = 500;
    double *omega = generate_frequency_grid(0.01, 1000.0, n_freq, GRID_LOGARITHMIC);
    if (!omega) return -1;

    FrequencyResponse *G = eval_frequency_response(plant, omega, n_freq);
    double omega_c = 1.0;
    if (G) {
        for (int i = 0; i < n_freq - 1; i++) {
            if ((G->magnitude[i] - 1.0) * (G->magnitude[i + 1] - 1.0) <= 0.0) {
                double t = fabs(G->magnitude[i] - 1.0)
                         / (fabs(G->magnitude[i] - 1.0) + fabs(G->magnitude[i + 1] - 1.0));
                omega_c = G->omega[i] + t * (G->omega[i + 1] - G->omega[i]);
                break;
            }
        }
        freq_response_free(G);
    }

    /* Place lag corner 1/T at ω_c / 10 (one decade below crossover) */
    ld->T = 10.0 / omega_c;
    ld->K = 1.0;

    /* Verify */
    TransferFunction *lag_tf = tf_create_lag(ld->K, ld->beta, ld->T);
    if (lag_tf) {
        /* Quick margin check */
        double *omega2 = generate_frequency_grid(0.01, 1000.0, 200, GRID_LOGARITHMIC);
        if (omega2) {
            FrequencyResponse *G2 = eval_frequency_response(plant, omega2, 200);
            FrequencyResponse *C2 = eval_frequency_response(lag_tf, omega2, 200);
            if (G2 && C2) {
                FrequencyResponse *L2 = freq_response_series(G2, C2);
                if (L2) {
                    StabilityMargins sm;
                    compute_stability_margins(L2, &sm);
                    ld->achieved_pm_deg = sm.pm.pm_deg;
                    ld->achieved_gm_db  = sm.gm.gm_db;
                    freq_response_free(L2);
                }
                freq_response_free(C2);
            }
            freq_response_free(G2);
            free(omega2);
        }
        tf_free(lag_tf);
    }

    free(omega);
    return 0;
}

/* ------------------------------------------------------------------ */
/* Lead-Lag Combined Design                                            */
/* ------------------------------------------------------------------ */

int design_leadlag_for_margins(const TransferFunction *plant,
                               double target_pm, double target_gm,
                               LeadLagDesign *lld) {
    if (!plant || !lld) return -1;
    memset(lld, 0, sizeof(LeadLagDesign));

    /* Sequential: lead first for PM, then lag for GM */
    LeadDesign lead;
    design_lead_for_pm(plant, target_pm, &lead);
    lld->alpha = lead.alpha;
    lld->T_lead = lead.T;
    lld->phi_max_deg = lead.phi_max_deg;
    lld->omega_max_lead = lead.omega_max;

    /* Now find GM deficit and design lag */
    int n_freq = 500;
    double *omega = generate_frequency_grid(0.01, 1000.0, n_freq, GRID_LOGARITHMIC);
    if (!omega) return -1;

    FrequencyResponse *G = eval_frequency_response(plant, omega, n_freq);
    TransferFunction *lead_tf = tf_create_lead(lead.K, lead.alpha, lead.T);
    if (G && lead_tf) {
        FrequencyResponse *C_lead = eval_frequency_response(lead_tf, omega, n_freq);
        if (C_lead) {
            FrequencyResponse *L_lead = freq_response_series(G, C_lead);
            if (L_lead) {
                StabilityMargins sm;
                compute_stability_margins(L_lead, &sm);
                double gm_deficit = target_gm - sm.gm.gm_db;
                if (gm_deficit > 0.0) {
                    LagDesign lag;
                    design_lag_for_gm(plant, gm_deficit, &lag);
                    lld->beta = lag.beta;
                    lld->T_lag = lag.T;
                    lld->low_freq_boost_db = lag.low_freq_boost_db;
                } else {
                    lld->beta = 1.0;
                    lld->T_lag = 1.0;
                    lld->low_freq_boost_db = 0.0;
                }
                lld->K = lead.K;
                lld->achieved_pm_deg = sm.pm.pm_deg;
                lld->achieved_gm_db  = sm.gm.gm_db;
                lld->achieved_omega_c = sm.pm.omega_gain_cross;
                freq_response_free(L_lead);
            }
            freq_response_free(C_lead);
        }
        tf_free(lead_tf);
    }
    if (G) freq_response_free(G);
    free(omega);
    return 0;
}

/* ------------------------------------------------------------------ */
/* Gain Optimization for Phase Margin                                  */
/* ------------------------------------------------------------------ */

int optimize_gain_for_pm(const TransferFunction *plant,
                         double target_pm, double *K_out, double *achieved_pm) {
    if (!plant || !K_out || !achieved_pm || target_pm <= 0.0) return -1;

    int n_freq = 500;
    double *omega = generate_frequency_grid(0.01, 1000.0, n_freq, GRID_LOGARITHMIC);
    if (!omega) return -1;

    FrequencyResponse *G = eval_frequency_response(plant, omega, n_freq);
    if (!G) { free(omega); return -1; }

    /* Bisection search for K that gives target PM */
    double K_low = 0.001, K_high = 1000.0;
    double pm_low = 0.0, pm_high = 0.0;

    /* Evaluate PM at K_low */
    {
        FrequencyResponse *L = freq_response_alloc((size_t)n_freq);
        if (L) {
            for (int i = 0; i < n_freq; i++) {
                double complex g = G->real_part[i] + I * G->imag_part[i];
                double complex l = K_low * g;
                L->omega[i] = omega[i];
                L->real_part[i] = creal(l);
                L->imag_part[i] = cimag(l);
                L->magnitude[i] = cabs(l);
                L->phase[i] = carg(l);
            }
            PhaseMargin pm;
            compute_phase_margin(L, &pm);
            pm_low = pm.pm_deg;
            freq_response_free(L);
        }
    }

    /* Evaluate PM at K_high */
    {
        FrequencyResponse *L = freq_response_alloc((size_t)n_freq);
        if (L) {
            for (int i = 0; i < n_freq; i++) {
                double complex g = G->real_part[i] + I * G->imag_part[i];
                double complex l = K_high * g;
                L->omega[i] = omega[i];
                L->real_part[i] = creal(l);
                L->imag_part[i] = cimag(l);
                L->magnitude[i] = cabs(l);
                L->phase[i] = carg(l);
            }
            PhaseMargin pm;
            compute_phase_margin(L, &pm);
            pm_high = pm.pm_deg;
            freq_response_free(L);
        }
    }

    /* Bisection */
    for (int iter = 0; iter < 30; iter++) {
        double K_mid = (K_low + K_high) / 2.0;
        FrequencyResponse *L = freq_response_alloc((size_t)n_freq);
        if (!L) break;
        for (int i = 0; i < n_freq; i++) {
            double complex g = G->real_part[i] + I * G->imag_part[i];
            double complex l = K_mid * g;
            L->omega[i] = omega[i];
            L->real_part[i] = creal(l);
            L->imag_part[i] = cimag(l);
            L->magnitude[i] = cabs(l);
            L->phase[i] = carg(l);
        }
        PhaseMargin pm;
        compute_phase_margin(L, &pm);
        freq_response_free(L);

        if (pm.pm_deg > target_pm) {
            pm_low = pm.pm_deg;
            K_low = K_mid;
        } else {
            pm_high = pm.pm_deg;
            K_high = K_mid;
        }
        if (fabs(pm.pm_deg - target_pm) < 0.5) break;
    }

    *K_out = (K_low + K_high) / 2.0;
    *achieved_pm = (pm_low + pm_high) / 2.0;

    freq_response_free(G);
    free(omega);
    return 0;
}

/* ------------------------------------------------------------------ */
/* Margin Tradeoff                                                     */
/* ------------------------------------------------------------------ */

int compute_margin_tradeoff(const TransferFunction *plant,
                            double K_min, double K_max, int n_K,
                            MarginTradeoff *mt) {
    if (!plant || !mt || n_K < 2 || K_min <= 0.0 || K_max <= K_min) return -1;
    memset(mt, 0, sizeof(MarginTradeoff));

    mt->gm_db  = calloc((size_t)n_K, sizeof(double));
    mt->pm_deg = calloc((size_t)n_K, sizeof(double));
    if (!mt->gm_db || !mt->pm_deg) {
        margin_tradeoff_free(mt);
        return -1;
    }
    mt->n_points = n_K;

    int n_freq = 300;
    double *omega = generate_frequency_grid(0.01, 1000.0, n_freq, GRID_LOGARITHMIC);
    if (!omega) return -1;

    FrequencyResponse *G = eval_frequency_response(plant, omega, n_freq);
    if (!G) { free(omega); return -1; }

    mt->max_achievable_gm = -INFINITY;
    mt->max_achievable_pm = -INFINITY;

    for (int k = 0; k < n_K; k++) {
        double K = K_min * pow(K_max / K_min, (double)k / (double)(n_K - 1));
        FrequencyResponse *L = freq_response_alloc((size_t)n_freq);
        if (!L) continue;
        for (int i = 0; i < n_freq; i++) {
            double complex g = G->real_part[i] + I * G->imag_part[i];
            double complex l = K * g;
            L->omega[i] = omega[i];
            L->real_part[i] = creal(l);
            L->imag_part[i] = cimag(l);
            L->magnitude[i] = cabs(l);
            L->phase[i] = carg(l);
        }
        StabilityMargins sm;
        compute_stability_margins(L, &sm);
        mt->gm_db[k]  = (sm.gm.gm_db > 100.0) ? 100.0 : sm.gm.gm_db;
        mt->pm_deg[k] = (sm.pm.pm_deg > 180.0) ? 180.0 : sm.pm.pm_deg;

        if (sm.gm.gm_db > mt->max_achievable_gm) mt->max_achievable_gm = sm.gm.gm_db;
        if (sm.pm.pm_deg > mt->max_achievable_pm) mt->max_achievable_pm = sm.pm.pm_deg;

        /* Track Pareto optimal: best PM among points with good GM */
        if (sm.gm.gm_db >= 6.0 && sm.pm.pm_deg > mt->pareto_pm_deg) {
            mt->pareto_gm_db = sm.gm.gm_db;
            mt->pareto_pm_deg = sm.pm.pm_deg;
        }

        freq_response_free(L);
    }

    freq_response_free(G);
    free(omega);
    return 0;
}

void margin_tradeoff_free(MarginTradeoff *mt) {
    if (!mt) return;
    free(mt->gm_db);
    free(mt->pm_deg);
    memset(mt, 0, sizeof(MarginTradeoff));
}

/* ------------------------------------------------------------------ */
/* Bandwidth-Margin Tradeoff                                           */
/* ------------------------------------------------------------------ */

int compute_bandwidth_margin_tradeoff(const TransferFunction *plant,
                                      BandwidthMarginTradeoff *bmt) {
    if (!plant || !bmt) return -1;
    memset(bmt, 0, sizeof(BandwidthMarginTradeoff));

    int n_K = 50;
    bmt->omega_c  = calloc((size_t)n_K, sizeof(double));
    bmt->pm_deg   = calloc((size_t)n_K, sizeof(double));
    bmt->gm_db    = calloc((size_t)n_K, sizeof(double));
    if (!bmt->omega_c || !bmt->pm_deg || !bmt->gm_db) {
        bandwidth_margin_tradeoff_free(bmt);
        return -1;
    }
    bmt->n_points = n_K;

    int n_freq = 500;
    double *omega = generate_frequency_grid(0.01, 10000.0, n_freq, GRID_LOGARITHMIC);
    if (!omega) return -1;

    FrequencyResponse *G = eval_frequency_response(plant, omega, n_freq);
    if (!G) { free(omega); return -1; }

    double K_min = 0.01, K_max = 1000.0;
    bmt->max_bandwidth = 0.0;
    bmt->bandwidth_at_45pm = 0.0;

    for (int k = 0; k < n_K; k++) {
        double K = K_min * pow(K_max / K_min, (double)k / (double)(n_K - 1));
        FrequencyResponse *L = freq_response_alloc((size_t)n_freq);
        if (!L) continue;
        for (int i = 0; i < n_freq; i++) {
            double complex g = G->real_part[i] + I * G->imag_part[i];
            double complex l = K * g;
            L->omega[i] = omega[i];
            L->real_part[i] = creal(l);
            L->imag_part[i] = cimag(l);
            L->magnitude[i] = cabs(l);
            L->phase[i] = carg(l);
        }
        StabilityMargins sm;
        compute_stability_margins(L, &sm);
        bmt->omega_c[k] = sm.pm.omega_gain_cross;
        bmt->pm_deg[k]  = sm.pm.pm_deg;
        bmt->gm_db[k]   = sm.gm.gm_db;

        if (sm.pm.pm_deg >= 0.0 && sm.pm.omega_gain_cross > bmt->max_bandwidth) {
            bmt->max_bandwidth = sm.pm.omega_gain_cross;
        }
        if (sm.pm.pm_deg >= 45.0 && sm.pm.omega_gain_cross > bmt->bandwidth_at_45pm) {
            bmt->bandwidth_at_45pm = sm.pm.omega_gain_cross;
        }
        freq_response_free(L);
    }

    freq_response_free(G);
    free(omega);
    return 0;
}

void bandwidth_margin_tradeoff_free(BandwidthMarginTradeoff *bmt) {
    if (!bmt) return;
    free(bmt->omega_c);
    free(bmt->pm_deg);
    free(bmt->gm_db);
    memset(bmt, 0, sizeof(BandwidthMarginTradeoff));
}

/* ------------------------------------------------------------------ */
/* Fundamental Limit Computations                                      */
/* ------------------------------------------------------------------ */

double compute_min_peak_sensitivity(const TransferFunction *plant) {
    if (!plant) return 1.0;
    /* Ms_min ≥ max_{p_i ∈ RHP} Π_j |(z_j + p_i)/(z_j - p_i)| */
    double ms_min = 1.0;
    for (int i = 0; i < plant->n_poles; i++) {
        if (plant->poles_real[i] > 1e-12) {
            double pi_val = plant->poles_real[i];
            double prod = 1.0;
            for (int j = 0; j < plant->n_zeros; j++) {
                if (plant->zeros_real[j] > 1e-12) {
                    double zj = plant->zeros_real[j];
                    prod *= fabs((zj + pi_val) / (zj - pi_val));
                }
            }
            if (prod > ms_min) ms_min = prod;
        }
    }
    return ms_min;
}

double compute_bandwidth_limit(const TransferFunction *plant) {
    if (!plant) return INFINITY;
    double min_rhp_zero = INFINITY;
    for (int i = 0; i < plant->n_zeros; i++) {
        if (plant->zeros_real[i] > 1e-12) {
            if (plant->zeros_real[i] < min_rhp_zero) {
                min_rhp_zero = plant->zeros_real[i];
            }
        }
    }
    if (min_rhp_zero < INFINITY) {
        return min_rhp_zero / 2.0; /* ω_B ≤ z/2 for adequate margins */
    }
    return INFINITY;
}

double compute_min_pm_possible(const TransferFunction *plant, double omega_c) {
    if (!plant || omega_c <= 0.0) return 0.0;
    /* Bode gain-phase: slope at ω_c determines phase
     * For slope -n·20 dB/dec: PM ≈ 90° - n·90° in radians → PM ≈ π/2 - n·π/2
     * This gives the minimum possible PM at ω_c if the slope is fixed. */
    double slope = compute_local_slope(NULL, omega_c);
    /* We can't use NULL FrequencyResponse — need actual evaluation */
    int n_freq = 3;
    double omega_arr[3] = {omega_c * 0.9, omega_c, omega_c * 1.11};
    FrequencyResponse *G = eval_frequency_response(plant, omega_arr, n_freq);
    if (!G) return 0.0;

    slope = compute_local_slope(G, omega_c);
    freq_response_free(G);

    /* Phase predicted from slope: ∠G ≈ n·90° where n = slope/(20 dB/dec) */
    double n_slope = slope / 20.0;
    double predicted_phase = n_slope * 90.0;
    double pm_min = 180.0 + predicted_phase;
    if (pm_min < 0.0) pm_min = 0.0;
    if (pm_min > 180.0) pm_min = 180.0;

    return pm_min;
}
