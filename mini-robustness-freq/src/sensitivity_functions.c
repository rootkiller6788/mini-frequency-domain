/**
 * sensitivity_functions.c — Sensitivity Functions Implementation
 *
 * Implements the computation of sensitivity S(s), complementary
 * sensitivity T(s), the Bode sensitivity integrals (waterbed effect),
 * and fundamental limitation analysis.
 *
 * Theorem Foundations (L4):
 *   - S + T = 1 (algebraic identity from negative feedback)
 *   - Bode Sensitivity Integral (Bode, 1945):
 *     ∫_0^∞ ln|S(jω)| dω = π · Σ_k Re(p_k)
 *   - Second Bode Integral (weighted):
 *     ∫_0^∞ ω^k ln|S(jω)| dω = (-1)^k π/(k+1) · Σ Re(p_i^{k+1})
 *   - Freudenberg-Looze Poisson integral constraints (1985)
 *
 * Algorithmic Approach (L5):
 *   - Direct complex arithmetic for S and T at each frequency
 *   - Trapezoidal integration on log-spaced grid
 *   - Extrapolation to ω=0 and ω→∞ using asymptotic forms
 */

#include "sensitivity_functions.h"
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
/* Sensitivity set management                                         */
/* ------------------------------------------------------------------ */

SensitivitySet *sensitivity_set_alloc(size_t n_freqs)
{
    if (n_freqs == 0) return NULL;

    SensitivitySet *set = (SensitivitySet *)malloc(sizeof(SensitivitySet));
    if (set == NULL) return NULL;

    memset(set, 0, sizeof(SensitivitySet));
    set->n_freqs = n_freqs;

    set->L  = freqresponse_alloc(n_freqs);
    set->S  = freqresponse_alloc(n_freqs);
    set->T  = freqresponse_alloc(n_freqs);
    set->Si = freqresponse_alloc(n_freqs);
    set->KS = freqresponse_alloc(n_freqs);

    if (!set->L || !set->S || !set->T || !set->Si || !set->KS) {
        sensitivity_set_free(set);
        return NULL;
    }

    return set;
}

void sensitivity_set_free(SensitivitySet *set)
{
    if (set == NULL) return;
    freqresponse_free(set->L);
    freqresponse_free(set->S);
    freqresponse_free(set->T);
    freqresponse_free(set->Si);
    freqresponse_free(set->KS);
    free(set);
}

/* ------------------------------------------------------------------ */
/* L5: Compute S and T from L                                         */
/* ------------------------------------------------------------------ */

int compute_sensitivity_set(const FreqResponse *L, SensitivitySet *set_out)
{
    if (L == NULL || set_out == NULL || L->n != set_out->n_freqs)
        return -1;

    /* Copy L and omega */
    for (size_t i = 0; i < L->n; i++) {
        set_out->L->omega[i] = L->omega[i];
        set_out->L->response[i] = L->response[i];
        set_out->S->omega[i] = L->omega[i];
        set_out->T->omega[i] = L->omega[i];
    }
    set_out->L->n = L->n;

    /* Compute S = 1/(1+L), T = L/(1+L) at each frequency */
    for (size_t i = 0; i < L->n; i++) {
        double complex one_plus_L = 1.0 + L->response[i];

        if (cabs(one_plus_L) < 1e-15) {
            /* Near pole of S: set to large finite value */
            set_out->S->response[i]  = 1e15 + 0.0 * I;
            set_out->T->response[i]  = 1.0 + 0.0 * I;
        } else {
            set_out->S->response[i]  = 1.0 / one_plus_L;
            set_out->T->response[i]  = L->response[i] / one_plus_L;
        }
    }
    set_out->S->n = L->n;
    set_out->T->n = L->n;

    /* Si, KS remain unset (require separate K(jω)) */
    set_out->Si->n = 0;
    set_out->KS->n = 0;

    return 0;
}

/* ------------------------------------------------------------------ */
/* L2: Verify S + T = 1 identity                                      */
/* ------------------------------------------------------------------ */

int verify_st_identity(const SensitivitySet *set, double *max_error)
{
    if (set == NULL || max_error == NULL) return -1;
    if (set->S->n == 0 || set->T->n == 0) return -1;

    double max_err = 0.0;
    const double tol = 1e-12;

    for (size_t i = 0; i < set->S->n; i++) {
        double complex sum = set->S->response[i] + set->T->response[i];
        double error = cabs(sum - 1.0);

        if (error > max_err) {
            max_err = error;
        }
    }

    *max_error = max_err;
    return (max_err < tol) ? 1 : 0;
}

/* ------------------------------------------------------------------ */
/* L5: Peak sensitivity computation                                   */
/* ------------------------------------------------------------------ */

int compute_sensitivity_peaks(const SensitivitySet *set,
                               SensitivityPeaks *peaks)
{
    if (set == NULL || peaks == NULL) return -1;

    memset(peaks, 0, sizeof(SensitivityPeaks));

    double max_S = 0.0, max_T = 0.0, max_KS = 0.0;

    /* Scan S */
    if (set->S->n > 0) {
        for (size_t i = 0; i < set->S->n; i++) {
            double mag = cabs(set->S->response[i]);
            if (mag > max_S) {
                max_S = mag;
                peaks->omega_Ms = set->S->omega[i];
            }
        }
    }

    /* Scan T */
    if (set->T->n > 0) {
        for (size_t i = 0; i < set->T->n; i++) {
            double mag = cabs(set->T->response[i]);
            if (mag > max_T) {
                max_T = mag;
                peaks->omega_Mt = set->T->omega[i];
            }
        }
    }

    /* Scan KS */
    if (set->KS->n > 0) {
        for (size_t i = 0; i < set->KS->n; i++) {
            double mag = cabs(set->KS->response[i]);
            if (mag > max_KS) {
                max_KS = mag;
                peaks->omega_Mks = set->KS->omega[i];
            }
        }
    }

    peaks->Ms  = max_S;
    peaks->Mt  = max_T;
    peaks->Mks = max_KS;

    return 0;
}

/* ------------------------------------------------------------------ */
/* L4: Bode Sensitivity Integral (First Integral)                     */
/* ------------------------------------------------------------------ */

/**
 * The Bode integral theorem states that for a stable open-loop L(s)
 * with relative degree (pole excess) ≥ 2:
 *
 *   ∫_0^∞ ln|S(jω)| dω = 0
 *
 * More generally, if L(s) has unstable poles {p_k}:
 *   ∫_0^∞ ln|S(jω)| dω = π · Σ_k Re(p_k)
 *
 * This imposes the "waterbed effect": sensitivity reduction (|S|<1)
 * at some frequencies must be compensated by sensitivity amplification
 * (|S|>1) at other frequencies.
 *
 * Numerical computation uses trapezoidal integration on a log-spaced
 * grid with asymptotic extrapolation at both ends.
 */

int compute_bode_integral(const FreqResponse *S,
                           const double complex *rhs_poles, int n_rhs,
                           BodeIntegralResult *result)
{
    if (S == NULL || result == NULL || S->n < 3) return -1;

    memset(result, 0, sizeof(BodeIntegralResult));

    /* Compute theoretical value: π · Σ Re(p_k) */
    double theoretical = 0.0;
    if (rhs_poles != NULL && n_rhs > 0) {
        for (int k = 0; k < n_rhs; k++) {
            theoretical += creal(rhs_poles[k]);
        }
        theoretical *= M_PI;
    }
    result->theoretical_value = theoretical;

    /* Numerical integration: ∫_0^∞ ln|S(jω)| dω
     *
     * Use change of variable: x = ln(ω), then dω = e^x dx,
     * ∫_{-∞}^{∞} ln|S(je^x)| · e^x dx
     *
     * Better: integrate in ω with trapezoidal on log-spaced grid.
     * Since we have log-spaced ω, use:
     *   ∫_0^∞ f(ω) dω ≈ Σ_i f(ω_i) · Δω_i
     *
     * With trapezoidal on available grid:
     *   integral ≈ Σ_{i=1}^{n-1} (f_i + f_{i-1})/2 * (ω_i - ω_{i-1})
     */

    double integral = 0.0;
    int valid_points = 0;

    for (size_t i = 1; i < S->n; i++) {
        double mag_S_i   = cabs(S->response[i]);
        double mag_S_im1 = cabs(S->response[i-1]);

        if (mag_S_i <= 0.0 || mag_S_im1 <= 0.0) continue;

        double f_i   = log(mag_S_i);
        double f_im1 = log(mag_S_im1);
        double dw    = S->omega[i] - S->omega[i-1];

        integral += 0.5 * (f_i + f_im1) * dw;
        valid_points++;
    }

    /* Extrapolation to ω=0:
     * For stable L with integral action, S(0) ≈ 0 → ln|S(0)| → -∞.
     * But |S(0)| ~ k·ω for integrator, so ln|S| ~ ln ω.
     * ∫_0^{ω_min} ln ω dω = ω_min(ln ω_min - 1)
     *
     * Approximate with the observed slope near ω_min.
     */
    double w0 = S->omega[0];
    if (w0 > 1e-15 && valid_points > 1) {
        double f0 = log(cabs(S->response[0]));
        /* Assume S ~ a·ω near 0, so ln|S| ~ ln a + ln ω */
        double tail = w0 * (f0 - 1.0);
        integral += tail;
    }

    /* Extrapolation to ω→∞:
     * For proper L with pole excess ≥ 2, |S(ω)| → 1.
     * ln|S(ω)| → 0, so the integral converges rapidly.
     * Estimate tail using last observed decay of |ln|S||.
     */
    double w_end = S->omega[S->n - 1];
    double f_end = log(cabs(S->response[S->n - 1]));
    double f_prev = log(cabs(S->response[S->n - 2]));
    double slope = (f_end - f_prev) / (w_end - S->omega[S->n - 2]);

    /* Exponential decay: f(ω) ≈ f_end * exp(slope*(ω-w_end)/f_end) */
    if (fabs(f_end) > 1e-10 && slope < 0) {
        double tail = f_end * f_end / (-slope);
        integral += tail;
    }

    /* Finite-range truncation error estimate */
    result->truncation_error = fabs(f_end * w_end * 0.01);

    result->bode_integral = integral;
    result->abs_error = fabs(integral - theoretical);
    result->converged = (valid_points > (int)(S->n / 4)) ? 1 : 0;

    return 0;
}

/* ------------------------------------------------------------------ */
/* L4: Weighted Bode Integral (Second Integral, k=1)                  */
/* ------------------------------------------------------------------ */

int compute_weighted_bode_integral(const FreqResponse *S,
                                    const double complex *rhs_poles,
                                    int n_rhs, BodeIntegralResult *result)
{
    if (S == NULL || result == NULL || S->n < 3) return -1;

    memset(result, 0, sizeof(BodeIntegralResult));

    /* Theoretical: (-π/2) · Σ Re(p_i^2) */
    double theoretical = 0.0;
    if (rhs_poles != NULL && n_rhs > 0) {
        for (int k = 0; k < n_rhs; k++) {
            double complex p2 = rhs_poles[k] * rhs_poles[k];
            theoretical += creal(p2);
        }
        theoretical *= -M_PI / 2.0;
    }
    result->theoretical_value = theoretical;

    /* Numerical: ∫ ω · ln|S(jω)| dω */
    double integral = 0.0;
    int valid_points = 0;

    for (size_t i = 1; i < S->n; i++) {
        double mag_S_i   = cabs(S->response[i]);
        double mag_S_im1 = cabs(S->response[i-1]);

        if (mag_S_i <= 0.0 || mag_S_im1 <= 0.0) continue;

        double f_i   = S->omega[i]   * log(mag_S_i);
        double f_im1 = S->omega[i-1] * log(mag_S_im1);
        double dw    = S->omega[i] - S->omega[i-1];

        integral += 0.5 * (f_i + f_im1) * dw;
        valid_points++;
    }

    result->bode_integral = integral;
    result->abs_error = fabs(integral - theoretical);
    result->converged = (valid_points > (int)(S->n / 4)) ? 1 : 0;
    result->truncation_error = 0.0;

    return 0;
}

/* ------------------------------------------------------------------ */
/* L2: Waterbed Effect Analysis                                       */
/* ------------------------------------------------------------------ */

int analyze_waterbed(const FreqResponse *S, WaterbedAnalysis *analysis)
{
    if (S == NULL || analysis == NULL || S->n < 3) return -1;

    memset(analysis, 0, sizeof(WaterbedAnalysis));

    double area_red = 0.0;  /* Where |S| < 1: ln|S| < 0 */
    double area_amp = 0.0;  /* Where |S| > 1: ln|S| > 0 */
    double omega_c = 0.0;
    int found_cross = 0;

    for (size_t i = 1; i < S->n; i++) {
        double mag_i   = cabs(S->response[i]);
        double mag_im1 = cabs(S->response[i-1]);

        if (mag_i <= 0.0 || mag_im1 <= 0.0) continue;

        double f_i   = log(mag_i);
        double f_im1 = log(mag_im1);
        double dw    = S->omega[i] - S->omega[i-1];
        double area_segment = 0.5 * (f_i + f_im1) * dw;

        if (f_i < 0.0 && f_im1 < 0.0) {
            area_red += area_segment;  /* Both points in reduction region */
        } else if (f_i > 0.0 && f_im1 > 0.0) {
            area_amp += area_segment;  /* Both points in amplification region */
        } else {
            /* Crosses |S|=1: split the segment */
            /* Find crossing point where |S| = 1 → ln|S| = 0 */
            double t = f_im1 / (f_im1 - f_i);  /* Fraction to zero crossing */
            double w_cross = S->omega[i-1] + t * dw;

            if (!found_cross || w_cross > omega_c) {
                omega_c = w_cross;
                found_cross = 1;
            }

            /* Below crossing (reduction) + above crossing (amplification) */
            double area_to_cross = 0.5 * f_im1 * t * dw;
            double area_after_cross = 0.5 * f_i * (1.0 - t) * dw;

            if (f_im1 < 0.0) {
                area_red += area_to_cross;
                area_amp += area_after_cross;
            } else {
                area_amp += area_to_cross;
                area_red += area_after_cross;
            }
        }
    }

    analysis->area_reduction    = area_red;
    analysis->area_amplification = area_amp;
    analysis->omega_crossover   = omega_c;
    analysis->net_balance       = area_red + area_amp;
    analysis->is_balanced       = (fabs(analysis->net_balance) < 0.01) ? 1 : 0;

    return 0;
}

/* ------------------------------------------------------------------ */
/* L2: Crossover constraints                                          */
/* ------------------------------------------------------------------ */

int compute_crossover_constraints(double pm_deg, double *S_at_wc)
{
    if (S_at_wc == NULL) return -1;

    double pm_rad = pm_deg * M_PI / 180.0;

    /* At ω_c: L(jω_c) = e^{j(φ_m - π)} since ∠L = -π + PM
     * S(jω_c) = 1/(1 + L) = 1/(1 + e^{j(φ_m-π)})
     *          = 1/(1 - cos(φ_m) - j sin(φ_m))
     * |S(jω_c)| = 1/√((1-cos(φ_m))² + sin²(φ_m))
     *           = 1/√(2 - 2cos(φ_m)) = 1/√(4sin²(φ_m/2))
     *           = 1/(2|sin(φ_m/2)|)
     */

    double sin_half = sin(0.5 * pm_rad);
    if (fabs(sin_half) < 1e-10) {
        *S_at_wc = INFINITY;
    } else {
        *S_at_wc = 1.0 / (2.0 * fabs(sin_half));
    }

    return 0;
}

/* ------------------------------------------------------------------ */
/* Bandwidth-Sensitivity Trade-off                                    */
/* ------------------------------------------------------------------ */

int compute_bandwidth_sensitivity_tradeoff(double Ms_max,
                                            double phase_margin_min_deg,
                                            double *achievable_bandwidth_ratio)
{
    if (achievable_bandwidth_ratio == NULL) return -1;
    if (Ms_max <= 1.0) return -1;

    /* For a given Ms constraint, the achievable bandwidth relative
     * to the gain crossover frequency is bounded by:
     *   ω_B / ω_c ≤ (Ms + 1) / (Ms - 1)  approximately
     *
     * This comes from the circle criterion applied to the
     * sensitivity constraint |S| ≤ Ms.
     *
     * With phase margin φ_m constraint:
     *   Ms ≥ 1 / sin(φ_m/2) → φ_m ≥ 2 arcsin(1/Ms)
     */

    double pm_rad_min = phase_margin_min_deg * M_PI / 180.0;
    double Ms_from_pm = 1.0 / sin(0.5 * pm_rad_min);

    /* Use the more restrictive Ms */
    double Ms_effective = (Ms_max < Ms_from_pm) ? Ms_max : Ms_from_pm;

    *achievable_bandwidth_ratio = (Ms_effective + 1.0) / (Ms_effective - 1.0);

    return 0;
}

/* ------------------------------------------------------------------ */
/* Reporting                                                          */
/* ------------------------------------------------------------------ */

void print_sensitivity_report(const SensitivitySet *set,
                               const SensitivityPeaks *peaks)
{
    if (set == NULL || peaks == NULL) {
        printf("No sensitivity data available.\n");
        return;
    }

    printf("============================================================\n");
    printf("          SENSITIVITY FUNCTIONS ANALYSIS REPORT             \n");
    printf("============================================================\n");

    printf("\n--- Peak Values ---\n");
    printf("  Ms  = ||S||_∞  = %.4f  at ω = %.4f rad/s\n",
           peaks->Ms, peaks->omega_Ms);
    printf("  Mt  = ||T||_∞  = %.4f  at ω = %.4f rad/s\n",
           peaks->Mt, peaks->omega_Mt);
    if (peaks->Mks > 0.0) {
        printf("  Mks = ||KS||_∞ = %.4f  at ω = %.4f rad/s\n",
               peaks->Mks, peaks->omega_Mks);
    }

    printf("\n--- Robustness Interpretation ---\n");
    if (peaks->Ms < 1.4) {
        printf("  Ms < 1.4  → GOOD robustness (GM > 3.5, PM > 45°)\n");
    } else if (peaks->Ms < 2.0) {
        printf("  Ms < 2.0  → ADEQUATE robustness (GM > 2, PM > 30°)\n");
    } else if (peaks->Ms < 6.0) {
        printf("  Ms < 6.0  → POOR robustness, redesign recommended\n");
    } else {
        printf("  Ms ≥ 6.0  → FRAGILE, near instability\n");
    }

    if (peaks->Mt < 1.3) {
        printf("  Mt < 1.3  → No significant closed-loop peaking\n");
    } else if (peaks->Mt < 2.0) {
        printf("  Mt < 2.0  → Moderate peaking, acceptable\n");
    } else {
        printf("  Mt ≥ 2.0  → Large peaking, may indicate resonance\n");
    }

    printf("\n--- S+T=1 Verification ---\n");
    double max_err;
    int ok = verify_st_identity(set, &max_err);
    printf("  Identity holds: %s (max deviation = %.2e)\n",
           ok ? "YES" : "NO", max_err);

    printf("============================================================\n");
}
