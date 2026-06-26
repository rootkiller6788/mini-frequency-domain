/**
 * lead_design.c - Lead Compensator Design Implementation
 *
 * Implements the complete lead compensator design methodology based on
 * Bode plot frequency-domain techniques. A lead compensator improves
 * phase margin by adding positive phase (lead) at the crossover frequency.
 *
 * Core Theory (L4 - Maximum Phase Lead):
 *   C(s) = K * (Ts+1) / (alpha*T*s+1), alpha < 1
 *
 * The phase contribution at frequency w:
 *   phi(w) = atan(w*T) - atan(alpha*w*T)
 *
 * Maximum phase lead phi_max occurs at omega_m = 1/(T*sqrt(alpha)):
 *   sin(phi_max) = (1 - alpha) / (1 + alpha)
 *
 * The magnitude at omega_m:
 *   |C(j*omega_m)| = 1/sqrt(alpha) = 10*log10(1/alpha) dB
 *
 * Design Algorithm (L5):
 *   1. Determine current phase margin from plant
 *   2. Compute required additional phase lead
 *   3. Calculate alpha from required phase lead
 *   4. Place omega_m = omega_c (desired crossover)
 *   5. Compute T = 1/(omega_c * sqrt(alpha))
 *   6. Adjust gain K for unity loop at crossover
 *
 * Practical Considerations (L6):
 *   - Maximum practical phase lead per stage: ~55-60 degrees
 *   - alpha < 0.05 is difficult to implement (high noise amplification)
 *   - Multiple lead stages can be cascaded for more phase lead
 *   - Noise amplification at HF: gain at infinity = K/alpha
 *
 * Reference:
 *   - Ogata (2010), Ch.9.2-9.3, pp. 560-585
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6.3, pp. 348-370
 *   - Astrom & Murray (2008), Ch.11.3, pp. 299-312
 *   - Nise (2015), Ch.11.2-11.3, pp. 605-632
 */
#include "lead_compensator.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─── Theoretical Design Functions ────────────────────────── */

double lead_design_alpha_from_phi(double phi_required) {
    /* Theorem: sin(phi_max) = (1-alpha)/(1+alpha) */
    if (phi_required <= 0.0 || phi_required >= M_PI / 2.0) return -1.0;
    double s = sin(phi_required);
    double alpha = (1.0 - s) / (1.0 + s);
    /* Clamp to practical range */
    if (alpha < 0.02) alpha = 0.02;
    if (alpha > 0.95) alpha = 0.95;
    return alpha;
}

double lead_design_phi_from_alpha(double alpha) {
    if (alpha <= 0.0 || alpha >= 1.0) return -1.0;
    return asin((1.0 - alpha) / (1.0 + alpha));
}

double lead_design_omega_m(double alpha, double T) {
    if (alpha <= 0.0 || T <= 0.0) return -1.0;
    return 1.0 / (T * sqrt(alpha));
}

double lead_design_T(double alpha, double omega_target) {
    if (alpha <= 0.0 || omega_target <= 0.0) return -1.0;
    return 1.0 / (omega_target * sqrt(alpha));
}

double lead_design_mag_at_omega(const LeadCompensator *lead, double omega) {
    if (lead == NULL) return 0.0;
    double wT = omega * lead->T;
    double num = sqrt(1.0 + wT * wT);
    double den = sqrt(1.0 + lead->alpha * lead->alpha * wT * wT);
    if (den < 1e-15) return INFINITY;
    return lead->K * num / den;
}

double lead_design_phase_at_omega(const LeadCompensator *lead, double omega) {
    if (lead == NULL) return 0.0;
    double wT = omega * lead->T;
    return atan(wT) - atan(lead->alpha * wT);
}

double lead_design_gain_for_crossover(const TransferFunction *plant,
                                       double omega_crossover,
                                       double alpha, double T_lead) {
    if (plant == NULL || omega_crossover <= 0.0) return -1.0;
    double plant_mag = tf_eval_magnitude(plant, omega_crossover);
    if (plant_mag < 1e-15) return -1.0;
    /* |C_norm(j*wc)| with K=1 */
    double wcT = omega_crossover * T_lead;
    double norm_lead_mag = sqrt(1.0 + wcT * wcT) /
                           sqrt(1.0 + alpha * alpha * wcT * wcT);
    double K = 1.0 / (plant_mag * norm_lead_mag);
    return K;
}

/* ─── Complete Lead Design ────────────────────────────────── */

LeadCompensator *lead_design_full(const TransferFunction *plant,
                                   double PM_current, double PM_desired,
                                   double omega_c, double safety_margin) {
    if (plant == NULL || omega_c <= 0.0) return NULL;

    /* Step 1: Required phase lead */
    double phi_required = PM_desired - PM_current + safety_margin;
    if (phi_required <= 0.0) {
        /* No phase lead needed, just a gain controller */
        LeadCompensator *lead = lead_create(0.9, 0.01, 1.0);
        return lead;
    }
    if (phi_required > 1.2) {
        /* Too much phase required for single stage (1.2 rad ≈ 69 deg) */
        phi_required = 1.2;
    }

    /* Step 2: Compute alpha */
    double alpha = lead_design_alpha_from_phi(phi_required);
    if (alpha < 0.0) return NULL;

    /* Step 3: Place omega_m at crossover, compute T */
    double T = lead_design_T(alpha, omega_c);

    /* Step 4: Compute K for unity loop gain at crossover */
    double K = lead_design_gain_for_crossover(plant, omega_c, alpha, T);
    if (K < 0.0) K = 1.0;

    LeadCompensator *lead = lead_create(alpha, T, K);
    return lead;
}

LeadCompensator *lead_design_for_plant(const TransferFunction *plant,
                                        double omega_c, double PM_desired) {
    if (plant == NULL) return NULL;

    /* Compute current phase at desired crossover */
    double current_phase = tf_eval_phase(plant, omega_c);
    double PM_current = M_PI + current_phase; /* arg(L) = arg(G) since C not added yet */

    /* Normalize to [-pi, pi] */
    while (PM_current > M_PI) PM_current -= 2.0 * M_PI;
    while (PM_current < -M_PI) PM_current += 2.0 * M_PI;

    double safety = 5.0 * M_PI / 180.0; /* 5 deg safety margin */
    return lead_design_full(plant, PM_current, PM_desired, omega_c, safety);
}

/* ─── Multi-Stage Lead Design ─────────────────────────────── */

LeadCompensator *lead_design_multi_stage(double phi_required, double omega_c,
                                          int n_stages, double K_total) {
    if (n_stages < 1 || n_stages > 5 || phi_required <= 0.0 ||
        omega_c <= 0.0) return NULL;

    /* Each stage provides phi_required/n_stages phase lead */
    double phi_per_stage = phi_required / (double)n_stages;
    double alpha = lead_design_alpha_from_phi(phi_per_stage);
    if (alpha < 0.0) return NULL;

    /* All stages share same T (centered at omega_c) */
    double T = lead_design_T(alpha, omega_c);

    /* Distribute gain equally */
    double K_per_stage = pow(K_total, 1.0 / (double)n_stages);

    LeadCompensator *stages = (LeadCompensator *)
                               malloc((size_t)n_stages * sizeof(LeadCompensator));
    if (!stages) return NULL;

    for (int i = 0; i < n_stages; i++) {
        stages[i].alpha = alpha;
        stages[i].T = T;
        stages[i].K = K_per_stage;
        stages[i].phi_max = phi_per_stage;
        stages[i].omega_m = omega_c;
        stages[i].z = -1.0 / T;
        stages[i].p = -1.0 / (alpha * T);
    }
    return stages;
}

/* ─── Lead Compensator Construction ───────────────────────── */

LeadCompensator *lead_create(double alpha, double T, double K) {
    if (alpha <= 0.0 || alpha >= 1.0 || T <= 0.0) return NULL;
    LeadCompensator *lead = (LeadCompensator *)malloc(sizeof(LeadCompensator));
    if (!lead) return NULL;
    lead->alpha = alpha;
    lead->T = T;
    lead->K = K;
    lead->phi_max = lead_design_phi_from_alpha(alpha);
    lead->omega_m = lead_design_omega_m(alpha, T);
    lead->z = -1.0 / T;
    lead->p = -1.0 / (alpha * T);
    return lead;
}

void lead_free(LeadCompensator *lead) {
    free(lead);
}

LeadCompensator *lead_copy(const LeadCompensator *lead) {
    if (!lead) return NULL;
    return lead_create(lead->alpha, lead->T, lead->K);
}

TransferFunction *lead_to_tf(const LeadCompensator *lead) {
    if (!lead) return NULL;
    return tf_create_lead(lead->alpha, lead->T, lead->K);
}

void lead_print(const LeadCompensator *lead) {
    if (!lead) { printf("Lead: NULL\n"); return; }
    printf("==== LEAD COMPENSATOR ====\n");
    printf("  C(s) = %.6g * (%.6g*s + 1) / (%.6g*s + 1)\n",
           lead->K, lead->T, lead->alpha * lead->T);
    printf("  alpha=%.4f  T=%.6g  K=%.6g\n", lead->alpha, lead->T, lead->K);
    printf("  phi_max=%.2f deg  omega_m=%.4f rad/s\n",
           lead->phi_max * 180.0 / M_PI, lead->omega_m);
    printf("  Zero at s=%.4f  Pole at s=%.4f\n", lead->z, lead->p);
    printf("  DC gain=%.4f  HF gain=%.4f\n", lead->K, lead->K / lead->alpha);
    printf("==========================\n");
}

int lead_validate(const LeadCompensator *lead) {
    if (!lead) return -1;
    if (lead->alpha <= 0.0 || lead->alpha >= 1.0) return -1;
    if (lead->T <= 0.0) return -2;
    if (lead->K <= 0.0) return -3;
    return 0;
}

double lead_estimate_noise_gain(const LeadCompensator *lead) {
    if (!lead) return -1.0;
    return lead->K / lead->alpha;
}

double lead_sensitivity_check(const LeadCompensator *lead) {
    if (!lead || lead->alpha <= 0.0 || lead->alpha >= 1.0) return 0.0;
    /* d(phi_max)/d(alpha) = -2 / ((1+alpha)^2 * cos(phi_max)) */
    double cos_phi = cos(lead->phi_max);
    if (fabs(cos_phi) < 1e-12) return INFINITY;
    double dphi_dalpha = -2.0 / ((1.0 + lead->alpha) * (1.0 + lead->alpha) * cos_phi);
    return dphi_dalpha;
}
