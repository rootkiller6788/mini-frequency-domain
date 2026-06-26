/**
 * lead_lag_design.c - Lead-Lag Compensator Design Implementation
 *
 * Implements the combined lead-lag compensator design. The lead-lag
 * compensator addresses both phase margin (via lead action) and
 * steady-state error (via lag action) simultaneously.
 *
 * Transfer function:
 *   C(s) = K * (T1*s+1)(T2*s+1) / ((alpha*T1*s+1)(beta*T2*s+1))
 *   with alpha < 1, beta > 1, T1 << T2
 *
 * Frequency-Domain Design Philosophy (L2):
 *   - Low frequencies: lag network dominates, providing DC boost of beta
 *   - Mid frequencies: lead network dominates at crossover, providing phase lead
 *   - High frequencies: lead pole provides roll-off (1/alpha attenuation)
 *   - The transition regions must be well separated (T2/T1 >= 10)
 *
 * Design Methods:
 *   1. Sequential (Separate): design lead first, then lag, combine
 *   2. Simultaneous (Iterative): optimize all parameters together
 *
 * The sequential method is simpler and works well when frequency
 * separation is adequate. The simultaneous method can achieve better
 * performance when lead and lag interact strongly.
 *
 * Reference:
 *   - Ogata (2010), Ch.9.6, pp. 610-635
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6.5, pp. 385-400
 *   - Nise (2015), Ch.11.6, pp. 660-680
 *   - Astrom & Murray (2008), Ch.11.4, pp. 318-325
 */
#include "lead_lag_compensator.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─── Sequential (Separate) Design ────────────────────────── */

LeadLagCompensator *lead_lag_design_separate(const TransferFunction *plant,
                                               double PM_desired, double omega_c,
                                               double boost_desired,
                                               double safety_margin,
                                               double max_phase_lag) {
    if (plant == NULL || omega_c <= 0.0 || PM_desired <= 0.0) return NULL;

    /* Step 1: Design lead portion */
    double current_phase = tf_eval_phase(plant, omega_c);
    double PM_current = M_PI + current_phase;
    while (PM_current > M_PI) PM_current -= 2.0 * M_PI;
    while (PM_current < -M_PI) PM_current += 2.0 * M_PI;

    double phi_needed = PM_desired - PM_current + safety_margin;
    /* Also account for expected lag phase penalty */
    double expected_lag_penalty = fabs(lag_design_phase_at_crossover(
                                        boost_desired, omega_c,
                                        10.0 / omega_c));
    phi_needed += expected_lag_penalty;

    if (phi_needed > 1.2) phi_needed = 1.2; /* Cap at ~69 deg */
    if (phi_needed <= 0.0) phi_needed = 0.1;

    double alpha = lead_design_alpha_from_phi(phi_needed);
    if (alpha < 0.0) return NULL;
    double T1 = lead_design_T(alpha, omega_c);

    /* Step 2: Design lag portion */
    double beta = boost_desired;
    double factor = 10.0;
    double T2 = 0.0;
    int max_iter = 20;
    for (int i = 0; i < max_iter; i++) {
        T2 = factor / omega_c;
        double lag_phase = fabs(lag_design_phase_at_crossover(beta, omega_c, T2));
        if (lag_phase <= max_phase_lag || factor > 100.0) break;
        factor *= 1.5;
    }
    /* Ensure separation: T2/T1 >= 10 */
    if (T2 / T1 < 10.0) {
        T2 = 10.0 * T1;
        /* Recalculate beta to maintain boost */
        /* If T2 is too small relative to T1, lag may not work as intended */
    }

    /* Step 3: Combined gain */
    double K = 1.0;
    double plant_mag = tf_eval_magnitude(plant, omega_c);
    if (plant_mag > 1e-15) {
        double lead_mag = sqrt(1.0 + (omega_c * T1) * (omega_c * T1)) /
                          sqrt(1.0 + (alpha * omega_c * T1) * (alpha * omega_c * T1));
        double lag_mag = sqrt(1.0 + (omega_c * T2) * (omega_c * T2)) /
                         sqrt(1.0 + (beta * omega_c * T2) * (beta * omega_c * T2));
        double total_norm_mag = lead_mag * lag_mag;
        if (total_norm_mag > 1e-15)
            K = 1.0 / (plant_mag * total_norm_mag);
    }

    return lead_lag_create(alpha, T1, beta, T2, K);
}

/* ─── Simultaneous (Iterative) Design ─────────────────────── */

LeadLagCompensator *lead_lag_design_simultaneous(const TransferFunction *plant,
                                                   double PM_desired,
                                                   double omega_c,
                                                   double boost_desired,
                                                   int max_iter,
                                                   double tolerance) {
    if (plant == NULL || omega_c <= 0.0 || PM_desired <= 0.0) return NULL;
    if (max_iter < 5) max_iter = 5;
    if (max_iter > 100) max_iter = 100;
    if (tolerance < 1e-9) tolerance = 1e-6;

    /* Start with sequential design as initial guess */
    LeadLagCompensator *ll = lead_lag_design_separate(
        plant, PM_desired, omega_c, boost_desired,
        5.0 * M_PI / 180.0, 5.0 * M_PI / 180.0);
    if (!ll) return NULL;

    double best_score = 0.0;
    LeadLagCompensator best = *ll;

    /* Simple iterative refinement: perturb T1, T2, alpha, beta */
    for (int iter = 0; iter < max_iter; iter++) {
        TransferFunction *ll_tf = lead_lag_to_tf(ll);
        TransferFunction *loop = tf_series(plant, ll_tf);
        tf_free(ll_tf);

        /* Evaluate loop at omega_c */
        double Lmag = tf_eval_magnitude(loop, omega_c);
        double Lphase = tf_eval_phase(loop, omega_c);
        double pm = M_PI + Lphase;
        double dc_mag = tf_eval_magnitude(loop, 1e-6); /* approx DC */

        /* Score: PM close to desired + crossover close to 1 + DC gain good */
        double pm_score = 1.0 - fmin(fabs(pm - PM_desired) / PM_desired, 1.0);
        double cross_score = 1.0 - fmin(fabs(Lmag - 1.0), 1.0);
        double dc_score = fmin(dc_mag / boost_desired, 1.0);
        double score = (pm_score + cross_score + dc_score) / 3.0;

        tf_free(loop);

        if (score > best_score) {
            best_score = score;
            best = *ll;
            if (score > 1.0 - tolerance) break;
        }

        /* Adjust parameters based on error */
        if (pm < PM_desired) {
            /* Need more phase lead: decrease alpha */
            ll->alpha *= 0.95;
        } else if (pm > PM_desired + 0.05) {
            ll->alpha *= 1.05;
        }
        if (Lmag < 0.95) {
            ll->K *= 1.1;
        } else if (Lmag > 1.05) {
            ll->K *= 0.9;
        }
        if (dc_mag < boost_desired * 0.9) {
            ll->beta *= 1.1;
        }

        /* Keep parameters in valid range */
        if (ll->alpha < 0.05) ll->alpha = 0.05;
        if (ll->alpha > 0.9) ll->alpha = 0.9;
        if (ll->beta < 1.5) ll->beta = 1.5;
        if (ll->beta > 100.0) ll->beta = 100.0;
        if (ll->T2 / ll->T1 < 5.0) ll->T2 = 5.0 * ll->T1;
    }

    /* Restore best */
    *ll = best;
    return ll;
}

LeadLagCompensator *lead_lag_design_for_plant(const TransferFunction *plant,
                                                double omega_c,
                                                double PM_desired,
                                                double boost_desired) {
    if (plant == NULL || omega_c <= 0.0) return NULL;
    return lead_lag_design_separate(plant, PM_desired, omega_c,
                                     boost_desired, 5.0 * M_PI / 180.0,
                                     5.0 * M_PI / 180.0);
}

/* ─── Lead-Lag Analysis ───────────────────────────────────── */

double lead_lag_mag_at_omega(const LeadLagCompensator *ll, double omega) {
    if (ll == NULL) return 0.0;
    double wT1 = omega * ll->T1;
    double wT2 = omega * ll->T2;
    double num = sqrt(1.0 + wT1 * wT1) * sqrt(1.0 + wT2 * wT2);
    double den = sqrt(1.0 + ll->alpha * ll->alpha * wT1 * wT1) *
                 sqrt(1.0 + ll->beta * ll->beta * wT2 * wT2);
    if (den < 1e-15) return INFINITY;
    return ll->K * num / den;
}

double lead_lag_phase_at_omega(const LeadLagCompensator *ll, double omega) {
    if (ll == NULL) return 0.0;
    double wT1 = omega * ll->T1;
    double wT2 = omega * ll->T2;
    return atan(wT1) + atan(wT2) -
           atan(ll->alpha * wT1) - atan(ll->beta * wT2);
}

double lead_lag_dc_gain(const LeadLagCompensator *ll) {
    if (ll == NULL) return 0.0;
    return ll->K;
}

double lead_lag_hf_gain(const LeadLagCompensator *ll) {
    if (ll == NULL) return 0.0;
    /* HF: C(j*inf) = K / alpha (lag = 1, lead = 1/alpha) */
    return ll->K / ll->alpha;
}

double lead_lag_check_separation(const LeadLagCompensator *ll) {
    if (ll == NULL || ll->T1 <= 0.0) return -1.0;
    return ll->T2 / ll->T1;
}

double lead_lag_phase_at_crossover(const LeadLagCompensator *ll, double omega_c) {
    return lead_lag_phase_at_omega(ll, omega_c);
}

/* ─── Lead-Lag Construction ───────────────────────────────── */

LeadLagCompensator *lead_lag_create(double alpha, double T1,
                                      double beta, double T2, double K) {
    if (alpha <= 0.0 || alpha >= 1.0 || beta <= 1.0 ||
        T1 <= 0.0 || T2 <= 0.0) return NULL;

    LeadLagCompensator *ll = (LeadLagCompensator *)
                              malloc(sizeof(LeadLagCompensator));
    if (!ll) return NULL;
    ll->alpha = alpha;
    ll->T1 = T1;
    ll->beta = beta;
    ll->T2 = T2;
    ll->K = K;
    ll->phi_max_lead = lead_design_phi_from_alpha(alpha);
    ll->omega_m_lead = lead_design_omega_m(alpha, T1);
    ll->phi_max_lag = -asin((beta - 1.0) / (beta + 1.0));
    ll->omega_m_lag = (T2 > 0.0) ? 1.0 / (T2 * sqrt(beta)) : -1.0;
    ll->separation = (T1 > 0.0) ? T2 / T1 : -1.0;
    return ll;
}

void lead_lag_free(LeadLagCompensator *ll) {
    free(ll);
}

LeadLagCompensator *lead_lag_copy(const LeadLagCompensator *ll) {
    if (!ll) return NULL;
    return lead_lag_create(ll->alpha, ll->T1, ll->beta, ll->T2, ll->K);
}

TransferFunction *lead_lag_to_tf(const LeadLagCompensator *ll) {
    if (!ll) return NULL;
    return tf_create_lead_lag(ll->alpha, ll->T1, ll->beta, ll->T2, ll->K);
}

void lead_lag_print(const LeadLagCompensator *ll) {
    if (!ll) { printf("LeadLag: NULL\n"); return; }
    printf("==== LEAD-LAG COMPENSATOR ====\n");
    printf("  C(s) = %.6g * (%.6g s+1)(%.6g s+1) / ((%.6g s+1)(%.6g s+1))\n",
           ll->K, ll->T1, ll->T2, ll->alpha * ll->T1, ll->beta * ll->T2);
    printf("  LEAD: alpha=%.4f T1=%.6g  phi_max=%.2f deg  w_m=%.4f\n",
           ll->alpha, ll->T1, ll->phi_max_lead * 180.0 / M_PI, ll->omega_m_lead);
    printf("  LAG:  beta=%.4f  T2=%.6g  phi_max=%.2f deg  w_m=%.4f\n",
           ll->beta, ll->T2, ll->phi_max_lag * 180.0 / M_PI, ll->omega_m_lag);
    printf("  Gain K=%.6g  Separation T2/T1=%.2f\n",
           ll->K, ll->separation);
    printf("  DC gain=%.4f  HF gain=%.4f\n",
           lead_lag_dc_gain(ll), lead_lag_hf_gain(ll));
    printf("==============================\n");
}

int lead_lag_validate(const LeadLagCompensator *ll) {
    if (!ll) return -1;
    if (ll->alpha <= 0.0 || ll->alpha >= 1.0) return -2;
    if (ll->beta <= 1.0) return -3;
    if (ll->T1 <= 0.0) return -4;
    if (ll->T2 <= 0.0) return -5;
    if (ll->T2 / ll->T1 < 2.0) return -6; /* Minimal separation */
    return 0;
}

int lead_lag_decompose(const LeadLagCompensator *ll,
                        LeadCompensator *lead, LagCompensator *lag) {
    if (!ll || !lead || !lag) return -1;
    *lead = (LeadCompensator){ll->alpha, ll->T1, 1.0,
                               ll->phi_max_lead, ll->omega_m_lead,
                               -1.0/ll->T1, -1.0/(ll->alpha*ll->T1)};
    *lag = (LagCompensator){ll->beta, ll->T2, 1.0,
                              ll->phi_max_lag, ll->omega_m_lag,
                              -1.0/ll->T2, -1.0/(ll->beta*ll->T2)};
    return 0;
}
