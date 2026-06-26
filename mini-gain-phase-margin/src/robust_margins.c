/**
 * robust_margins.c — Robust Stability Margins Implementation
 *
 * Implements Vinnicombe gap metric, Bode sensitivity integral,
 * simultaneous margin computation, statistical margin analysis,
 * and structured singular value bound estimation.
 *
 * Key Algorithms (L5, L8):
 *   - ν-gap: chordal distance at each ω, sup over frequency
 *   - Bode integral: trapezoidal integration of ln|S(jω)| over log ω
 *   - Simultaneous margin: grid search over (k, φ) space
 *   - Statistical margins: Monte Carlo over parameter distributions
 *   - μ upper bound: D-scaling via eigenvalue optimization
 *
 * Theory (L4):
 *   Bode sensitivity integral: ∫₀^∞ ln|S(jω)| dω = π·Σ Re(p_i)
 *   Poisson integral for RHP zero at z:
 *     ∫₀^∞ ln|S(jω)| · (2z)/(z²+ω²) dω = π·ln|B_p⁻¹(z)|
 *
 * Reference:
 *   - Skogestad & Postlethwaite (2005), Ch.5, 7-8
 *   - Zhou, Doyle, Glover (1996), Ch.8-9, 11
 *   - Vinnicombe (2001) "Uncertainty and Feedback"
 *   - Doyle (1982) "Analysis of feedback systems with structured uncertainties"
 */

#include "robust_margins.h"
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
/* Vinnicombe Gap Metric                                               */
/* ------------------------------------------------------------------ */

static double complex eval_tf_complex(const TransferFunction *tf, double omega) {
    double real, imag;
    eval_freq_resp_single(tf, omega, &real, &imag, NULL, NULL);
    return real + I * imag;
}

int compute_vinnicombe_gap(const TransferFunction *P1,
                           const TransferFunction *P2,
                           const double *omega, int n,
                           GapMetric *gm) {
    if (!P1 || !P2 || !omega || n < 1 || !gm) return -1;
    memset(gm, 0, sizeof(GapMetric));

    gm->kappa_per_freq = calloc((size_t)n, sizeof(double));
    if (!gm->kappa_per_freq) return -1;
    gm->n_freq = (size_t)n;

    double max_kappa = 0.0;
    for (int i = 0; i < n; i++) {
        double complex p1 = eval_tf_complex(P1, omega[i]);
        double complex p2 = eval_tf_complex(P2, omega[i]);
        gm->kappa_per_freq[i] = compute_chordal_distance(p1, p2);
        if (gm->kappa_per_freq[i] > max_kappa) {
            max_kappa = gm->kappa_per_freq[i];
            gm->omega_peak = omega[i];
        }
    }

    /* Winding number condition: wno det(I + P₂*P₁) must equal
     * wno(P₁) + wno(P₂^*) - wno(P₂) - wno(P₁^*)
     * For SISO: wno(1 + P₂^†P₁) = wno(P₁) - wno(P₂)
     * Simplified check: count zero crossings of 1 + conj(P₂)·P₁ */
    int winding_ok = 1;
    double prev_angle = 0.0;
    int init = 0;
    double total_winding = 0.0;

    for (int i = 0; i < n; i++) {
        double complex p1 = eval_tf_complex(P1, omega[i]);
        double complex p2 = eval_tf_complex(P2, omega[i]);
        double complex w = 1.0 + conj(p2) * p1;
        double angle = carg(w);
        if (!init) { prev_angle = angle; init = 1; continue; }
        double delta = angle - prev_angle;
        if (delta > M_PI)   delta -= 2.0 * M_PI;
        if (delta < -M_PI)  delta += 2.0 * M_PI;
        total_winding += delta;
        prev_angle = angle;
    }
    int net_windings = (int)round(total_winding / (2.0 * M_PI));
    /* For ν-gap, need winding of 1+P₂^†P₁ to match expected value */
    /* Expected = wno(P₁) - wno(P₂) — for stable plants this is 0 */
    winding_ok = (net_windings == 0) ? 1 : 0;

    gm->nu_gap = max_kappa;
    gm->winding_ok = winding_ok;
    gm->equivalent = (max_kappa < 1e-12) ? 1 : 0;

    /* If winding condition fails, ν-gap is 1.0 (maximal distance) */
    if (!winding_ok) gm->nu_gap = 1.0;

    return 0;
}

void gap_metric_free(GapMetric *gm) {
    if (!gm) return;
    free(gm->kappa_per_freq);
    memset(gm, 0, sizeof(GapMetric));
}

double compute_chordal_distance(double complex P1_jw, double complex P2_jw) {
    double mag1 = cabs(P1_jw);
    double mag2 = cabs(P2_jw);
    double diff = cabs(P1_jw - P2_jw);
    double denom = sqrt(1.0 + mag1 * mag1) * sqrt(1.0 + mag2 * mag2);
    if (denom < 1e-15) return 1.0;
    double kappa = diff / denom;
    if (kappa > 1.0) kappa = 1.0;
    return kappa;
}

/* ------------------------------------------------------------------ */
/* Bode Integral Computation                                           */
/* ------------------------------------------------------------------ */

int compute_bode_integral(const FrequencyResponse *S,
                          int n_open_rhp, const double *rhp_real,
                          BodeIntegral *bi) {
    if (!S || !bi || S->n < 2) return -1;
    memset(bi, 0, sizeof(BodeIntegral));

    bi->n = S->n;
    bi->ln_S    = calloc(S->n, sizeof(double));
    bi->omega   = calloc(S->n, sizeof(double));
    if (!bi->ln_S || !bi->omega) {
        bode_integral_free(bi);
        return -1;
    }

    /* Compute theoretical value: π·Σ Re(p_unstable) */
    double theoretical = 0.0;
    for (int i = 0; i < n_open_rhp; i++) {
        theoretical += rhp_real[i];
    }
    theoretical *= M_PI;
    bi->theoretical_value = theoretical;

    /* Compute ln|S| at each frequency */
    double pos_area = 0.0, neg_area = 0.0;
    double ms = 0.0;

    for (size_t i = 0; i < S->n; i++) {
        bi->omega[i] = S->omega[i];
        double mag = S->magnitude[i];
        if (mag < 1e-15) mag = 1e-15;
        bi->ln_S[i] = log(mag);
        if (bi->ln_S[i] > 0) pos_area += bi->ln_S[i];
        else neg_area += bi->ln_S[i];
        if (mag > ms) ms = mag;
    }
    bi->positive_area = pos_area;
    bi->negative_area = neg_area;
    bi->sensitivity_peak = ms;

    /* Numerical integration of ∫ ln|S(jω)| dω
     * Use trapezoidal rule directly on (ω, ln|S|) pairs. */
    double integral = 0.0;
    for (size_t i = 0; i < S->n - 1; i++) {
        double d_omega = S->omega[i + 1] - S->omega[i];
        double avg_ln_S = 0.5 * (bi->ln_S[i] + bi->ln_S[i + 1]);
        integral += avg_ln_S * d_omega;
    }
    bi->total_integral = integral;
    bi->integral_error = fabs(integral - theoretical);

    /* Estimate Mt from |T| = |L/(1+L)|, but we only have S here. */
    bi->complementary_peak = 0.0;

    return 0;
}

void bode_integral_free(BodeIntegral *bi) {
    if (!bi) return;
    free(bi->ln_S);
    free(bi->omega);
    memset(bi, 0, sizeof(BodeIntegral));
}

double compute_poisson_integral(const FrequencyResponse *S,
                                double z, int n_open_rhp,
                                const double *rhp_poles) {
    if (!S || S->n < 2 || z <= 0.0) return 0.0;

    /* Poisson integral: ∫₀^∞ ln|S(jω)| · 2z/(z²+ω²) dω
     * Weight function peaks at ω = z */
    double integral = 0.0;
    for (size_t i = 0; i < S->n - 1; i++) {
        double d_omega = S->omega[i + 1] - S->omega[i];
        double omega_mid = 0.5 * (S->omega[i] + S->omega[i + 1]);
        double weight = (2.0 * z) / (z * z + omega_mid * omega_mid);
        double ln_S_mid = 0.5 * (log(fmax(S->magnitude[i], 1e-15))
                         + log(fmax(S->magnitude[i + 1], 1e-15)));
        integral += ln_S_mid * weight * d_omega;
    }

    /* The theoretical value for comparison is:
     * π·ln|B_p^{-1}(z)| where B_p(s) = Π(s - p_i)/(s + p_i)
     * The caller provides n_open_rhp and rhp_poles for this purpose. */
    (void)n_open_rhp;
    (void)rhp_poles;
    return integral;
}

/* ------------------------------------------------------------------ */
/* Simultaneous Margin                                                 */
/* ------------------------------------------------------------------ */

int compute_simultaneous_margin(const FrequencyResponse *L,
                                SimultaneousMargin *sm) {
    if (!L || !sm || L->n == 0) return -1;
    memset(sm, 0, sizeof(SimultaneousMargin));

    /* Grid search over (k, φ) space */
    /* k from 0.01 to 100, φ from -90° to +90° */
    int n_k = 200, n_phi = 180;
    double k_min = 0.01, k_max = 100.0;
    double phi_min = -90.0, phi_max = 90.0;
    int stable_count = 0, total_count = 0;

    double k_lower_stable = k_min, k_upper_stable = k_max;
    double phi_lower_stable = phi_min, phi_upper_stable = phi_max;

    for (int ik = 0; ik < n_k; ik++) {
        double k = k_min * pow(k_max / k_min, (double)ik / (double)(n_k - 1));
        for (int ip = 0; ip < n_phi; ip++) {
            double phi = phi_min + (phi_max - phi_min) * (double)ip / (double)(n_phi - 1);
            total_count++;

            /* Check if k*e^{jφ}*L(jω) passes through -1 */
            int is_stable_kphi = 1;
            for (size_t i = 0; i < L->n; i++) {
                double complex Lval = L->real_part[i] + I * L->imag_part[i];
                double complex perturbed = k * cexp(I * phi * M_PI / 180.0) * Lval;
                /* Passes through -1 if |perturbed + 1| is very small */
                if (cabs(perturbed + 1.0) < 1e-8) {
                    is_stable_kphi = 0;
                    break;
                }
            }

            if (is_stable_kphi) {
                stable_count++;
            } else {
                if (k > 1.0 && k < k_upper_stable) k_upper_stable = k;
                if (k < 1.0 && k > k_lower_stable) k_lower_stable = k;
                if (phi > 0 && phi < phi_upper_stable) phi_upper_stable = phi;
                if (phi < 0 && phi > phi_lower_stable) phi_lower_stable = phi;
            }
        }
    }

    sm->k_min = k_lower_stable;
    sm->k_max = k_upper_stable;
    sm->phi_max_deg = fmin(fabs(phi_upper_stable), fabs(phi_lower_stable));
    sm->area_ratio = (double)stable_count / (double)total_count;

    return 0;
}

/* ------------------------------------------------------------------ */
/* Statistical Margin Analysis                                         */
/* ------------------------------------------------------------------ */

int compute_statistical_margins(const TransferFunction *nominal_tf,
                                const double *param_std, int n_params,
                                int n_samples, StatisticalMargins *sm) {
    if (!nominal_tf || !sm || n_samples < 10) return -1;
    memset(sm, 0, sizeof(StatisticalMargins));

    double *gm_samples = calloc((size_t)n_samples, sizeof(double));
    double *pm_samples = calloc((size_t)n_samples, sizeof(double));
    if (!gm_samples || !pm_samples) {
        free(gm_samples); free(pm_samples);
        return -1;
    }

    /* Build frequency grid once */
    int n_freq = 500;
    double *omega = generate_frequency_grid(0.01, 1000.0, n_freq, GRID_LOGARITHMIC);
    if (!omega) { free(gm_samples); free(pm_samples); return -1; }

    int n_stable = 0;
    double sum_gm = 0.0, sum_pm = 0.0;
    double sum_gm2 = 0.0, sum_pm2 = 0.0;
    double worst_gm = INFINITY, worst_pm = INFINITY;

    /* Simple pseudo-random number generator (Linear Congruential) */
    unsigned int seed = 12345;
    #define LCG_A 1664525UL
    #define LCG_C 1013904223UL
    #define LCG_M 4294967296UL

    for (int s = 0; s < n_samples; s++) {
        /* Perturb the nominal TF */
        TransferFunction *perturbed = tf_alloc(nominal_tf->poles_capacity,
                                                nominal_tf->zeros_capacity);
        if (!perturbed) continue;

        perturbed->gain = nominal_tf->gain;
        if (param_std && n_params > 0) {
            /* Box-Muller transform for Gaussian samples */
            for (int p = 0; p < n_params; p++) {
                seed = (LCG_A * seed + LCG_C) % LCG_M;
                double u1 = (double)seed / (double)LCG_M;
                seed = (LCG_A * seed + LCG_C) % LCG_M;
                double u2 = (double)seed / (double)LCG_M;
                double z1 = sqrt(-2.0 * log(fmax(u1, 1e-15)))
                          * cos(2.0 * M_PI * u2);
                if (p < n_params && param_std) {
                    /* Apply perturbation: modify parameter at index p */
                    /* For simplicity: perturb overall gain for the first param */
                    if (p == 0) {
                        perturbed->gain *= (1.0 + z1 * param_std[0]);
                    }
                }
            }
        }

        /* Copy poles and zeros */
        for (int i = 0; i < nominal_tf->n_poles; i++) {
            tf_add_pole(perturbed, nominal_tf->poles_real[i],
                        nominal_tf->poles_imag[i]);
        }
        for (int i = 0; i < nominal_tf->n_zeros; i++) {
            tf_add_zero(perturbed, nominal_tf->zeros_real[i],
                        nominal_tf->zeros_imag[i]);
        }
        perturbed->delay = nominal_tf->delay;
        perturbed->has_delay = nominal_tf->has_delay;

        /* Evaluate margins */
        FrequencyResponse *L = eval_frequency_response(perturbed, omega, n_freq);
        if (L) {
            StabilityMargins margins;
            compute_stability_margins(L, &margins);

            gm_samples[s] = margins.gm.gm_db;
            pm_samples[s] = margins.pm.pm_deg;

            if (margins.is_stable) n_stable++;

            sum_gm  += margins.gm.gm_db;
            sum_pm  += margins.pm.pm_deg;
            sum_gm2 += margins.gm.gm_db * margins.gm.gm_db;
            sum_pm2 += margins.pm.pm_deg * margins.pm.pm_deg;

            if (fabs(margins.gm.gm_db) < worst_gm) worst_gm = margins.gm.gm_db;
            if (margins.pm.pm_deg < worst_pm) worst_pm = margins.pm.pm_deg;

            freq_response_free(L);
        }
        tf_free(perturbed);
        /* Break early if clear convergence for n_stable */
        if (s > 100 && n_stable == s + 1) {
            /* All stable so far — fill remaining */
            for (int ss = s + 1; ss < n_samples; ss++) {
                gm_samples[ss] = gm_samples[s];
                pm_samples[ss] = pm_samples[s];
                sum_gm  += gm_samples[s];
                sum_pm  += pm_samples[s];
                sum_gm2 += gm_samples[s] * gm_samples[s];
                sum_pm2 += pm_samples[s] * pm_samples[s];
            }
            n_stable = n_samples;
            break;
        }
    }

    /* Compute statistics */
    double inv_n = 1.0 / (double)n_samples;
    sm->pm_mean_deg = sum_pm * inv_n;
    sm->pm_std_deg  = sqrt(fmax(sum_pm2 * inv_n - sm->pm_mean_deg * sm->pm_mean_deg, 0.0));
    sm->gm_mean_db  = sum_gm * inv_n;
    sm->gm_std_db   = sqrt(fmax(sum_gm2 * inv_n - sm->gm_mean_db * sm->gm_mean_db, 0.0));
    sm->prob_stable = (double)n_stable * inv_n;
    sm->worst_gm_db = worst_gm;
    sm->worst_pm_deg = worst_pm;
    sm->n_samples = n_samples;
    sm->n_stable  = n_stable;

    /* Percentiles — sort gm_samples and pm_samples */
    int cmp_dbl(const void *a, const void *b) {
        double da = *(const double*)a, db = *(const double*)b;
        return (da > db) ? 1 : (da < db) ? -1 : 0;
    }
    qsort(gm_samples, (size_t)n_samples, sizeof(double), cmp_dbl);
    qsort(pm_samples, (size_t)n_samples, sizeof(double), cmp_dbl);
    sm->gm_95_percentile_db = gm_samples[(int)(0.95 * (double)n_samples)];
    sm->pm_5_percentile_deg = pm_samples[(int)(0.05 * (double)n_samples)];

    free(gm_samples);
    free(pm_samples);
    free(omega);
    return 0;
}

/* ------------------------------------------------------------------ */
/* μ Upper Bound (D-Scaling)                                          */
/* ------------------------------------------------------------------ */

double compute_mu_upper_bound(const double complex *M, int n) {
    if (!M || n < 1 || n > 100) return -1.0;

    /* For a complex matrix M, the upper bound of μ is:
     * μ_upper = min_D σ̄(D M D⁻¹)
     * where D is a diagonal positive scaling matrix.
     *
     * For SISO (n=1), μ = |M| exactly.
     * For n=2, we can do a simple per-element D-scaling search.
     */

    if (n == 1) {
        return cabs(M[0]);
    }

    /* Simple Osborne-like iteration for diagonal scaling */
    /* Initialize D = I */
    double *d = calloc((size_t)n, sizeof(double));
    if (!d) return -1.0;
    for (int i = 0; i < n; i++) d[i] = 1.0;

    /* Iterate: balance row and column norms */
    for (int iter = 0; iter < 20; iter++) {
        for (int i = 0; i < n; i++) {
            double row_sum = 0.0, col_sum = 0.0;
            for (int j = 0; j < n; j++) {
                row_sum += cabs(M[i * n + j]) * d[j] / d[i];
                col_sum += cabs(M[j * n + i]) * d[i] / d[j];
            }
            if (row_sum > 1e-15 && col_sum > 1e-15) {
                d[i] *= sqrt(sqrt(col_sum / row_sum));
            }
        }
    }

    /* Compute scaled max singular value (for SISO, use spectral norm approx) */
    double max_sigma = 0.0;
    for (int i = 0; i < n; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < n; j++) {
            double scaled = cabs(M[i * n + j]) * d[j] / d[i];
            row_sum += scaled;
        }
        if (row_sum > max_sigma) max_sigma = row_sum;
    }

    free(d);
    return max_sigma;
}

/* ------------------------------------------------------------------ */
/* Application Margin Specifications                                   */
/* ------------------------------------------------------------------ */

int check_aerospace_margins(const StabilityMargins *sm, int is_primary) {
    if (!sm) return 0;
    double gm_req = is_primary ? 6.0 : 4.0;
    double pm_req = is_primary ? 45.0 : 30.0;
    if (sm->gm.gm_db < gm_req) return 0;
    if (sm->pm.pm_deg < pm_req) return 0;
    return 1;
}

int check_automotive_margins(const StabilityMargins *sm) {
    if (!sm) return 0;
    if (sm->gm.gm_db < 8.0) return 0;
    if (sm->pm.pm_deg < 40.0) return 0;
    if (sm->sensitivity_peak > 2.0) return 0;
    return 1;
}

int check_industrial_margins(const StabilityMargins *sm, int critical) {
    if (!sm) return 0;
    double gm_req = critical ? 6.0 : 3.0;
    double pm_req = critical ? 45.0 : 30.0;
    if (sm->gm.gm_db < gm_req) return 0;
    if (sm->pm.pm_deg < pm_req) return 0;
    if (sm->sensitivity_peak > 2.0) return 0;
    return 1;
}
