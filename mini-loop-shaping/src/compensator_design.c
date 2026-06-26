/**
 * compensator_design.c — Lead/Lag Compensator Design for Loop Shaping
 *
 * Implements lead, lag, and lead-lag compensator design for modifying
 * the loop transfer function L(s) = G(s)C(s) in frequency-domain design.
 *
 * Theorem Foundation (L4):
 *   Lead compensator C(s) = Kc*(Ts+1)/(alpha*Ts+1), alpha < 1:
 *     phi_max at omega_m = 1/(T*sqrt(alpha)):
 *       sin(phi_max) = (1-alpha)/(1+alpha)
 *   Lag compensator C(s) = Kc*(Ts+1)/(beta*Ts+1), beta > 1:
 *     Low-freq gain boost = beta; high-freq gain = Kc/beta.
 *   Bode gain-phase relation (Bode, 1945): For minimum-phase systems,
 *     phase(w) ~ (pi/2) * d(log|G|)/d(log w) at w.
 *
 * Reference: Franklin,Powell,Emami-Naeini(2019)Ch.6; Ogata(2010)Ch.7;
 *   Astrom & Murray(2008)Ch.9; Bode(1945)Ch.13-14.
 */
#include "loop_transfer.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

LeadCompensator lead_design(double phi_max_deg, double omega_target)
{
    LeadCompensator lead;
    memset(&lead, 0, sizeof(LeadCompensator));
    if (phi_max_deg <= 0.0 || phi_max_deg >= 90.0 || omega_target <= 0.0) {
        fprintf(stderr, "lead_design: invalid params (phi=%.1f, w=%.3f)\n",
                phi_max_deg, omega_target);
        return lead;
    }
    double phi_rad = phi_max_deg * M_PI / 180.0;
    lead.alpha = (1.0 - sin(phi_rad)) / (1.0 + sin(phi_rad));
    if (lead.alpha < 0.05) lead.alpha = 0.05;
    if (lead.alpha > 0.9) lead.alpha = 0.9;
    lead.T = 1.0 / (omega_target * sqrt(lead.alpha));
    lead.omega_m = omega_target;
    lead.phi_max_deg = asin((1.0 - lead.alpha) / (1.0 + lead.alpha))
                       * 180.0 / M_PI;
    lead.K_c = 1.0 / sqrt(lead.alpha);
    return lead;
}

double lead_phase_at(const LeadCompensator *lead, double omega)
{
    if (lead == NULL || lead->T <= 0.0) return 0.0;
    double wT = omega * lead->T;
    return atan(wT) - atan(wT * lead->alpha);
}

double lead_magnitude_at(const LeadCompensator *lead, double omega)
{
    if (lead == NULL) return 1.0;
    double wT = omega * lead->T;
    double num = sqrt(wT * wT + 1.0);
    double den = sqrt(wT * wT * lead->alpha * lead->alpha + 1.0);
    if (den < 1e-15) return INFINITY;
    return lead->K_c * num / den;
}

LagCompensator lag_design(double low_freq_boost, double omega_corner)
{
    LagCompensator lag;
    memset(&lag, 0, sizeof(LagCompensator));
    if (low_freq_boost <= 1.0 || omega_corner <= 0.0) {
        fprintf(stderr, "lag_design: invalid params (boost=%.1f, wc=%.3f)\n",
                low_freq_boost, omega_corner);
        return lag;
    }
    lag.beta = low_freq_boost;
    lag.T = lag.beta / omega_corner;
    lag.low_freq_gain_boost = low_freq_boost;
    lag.K_c = 1.0;
    return lag;
}

double lag_gain_at(const LagCompensator *lag, double omega)
{
    if (lag == NULL) return 1.0;
    double wT = omega * lag->T;
    double num = sqrt(wT * wT + 1.0);
    double den = sqrt(wT * wT * lag->beta * lag->beta + 1.0);
    if (den < 1e-15) return INFINITY;
    return fabs(lag->K_c) * num / den;
}

double lag_phase_at(const LagCompensator *lag, double omega)
{
    if (lag == NULL) return 0.0;
    double wT = omega * lag->T;
    return atan(wT) - atan(wT * lag->beta);
}

LeadLagCompensator lead_lag_design(double phi_max_deg, double omega_target,
                                    double low_freq_boost, double omega_corner)
{
    LeadLagCompensator ll;
    memset(&ll, 0, sizeof(LeadLagCompensator));
    ll.lead = lead_design(phi_max_deg, omega_target);
    ll.lag = lag_design(low_freq_boost, omega_corner);
    ll.K_c = ll.lead.K_c * ll.lag.K_c;
    return ll;
}

TransferFunction *lead_to_tf(const LeadCompensator *lead)
{
    if (lead == NULL || lead->T <= 0.0) return NULL;
    double zr[] = {-1.0 / lead->T};
    double zi[] = {0.0};
    double pr[] = {-1.0 / (lead->alpha * lead->T)};
    double pi[] = {0.0};
    return tf_create_from_pz(pr, pi, 1, zr, zi, 1, lead->K_c / lead->alpha);
}

TransferFunction *lag_to_tf(const LagCompensator *lag)
{
    if (lag == NULL || lag->T <= 0.0) return NULL;
    double zr[] = {-1.0 / lag->T};
    double zi[] = {0.0};
    double pr[] = {-1.0 / (lag->beta * lag->T)};
    double pi[] = {0.0};
    return tf_create_from_pz(pr, pi, 1, zr, zi, 1, lag->K_c / lag->beta);
}

TransferFunction *lead_lag_to_tf(const LeadLagCompensator *ll)
{
    if (ll == NULL) return NULL;
    TransferFunction *ltf = lead_to_tf(&ll->lead);
    TransferFunction *gtf = lag_to_tf(&ll->lag);
    if (ltf == NULL || gtf == NULL) { tf_free(ltf); tf_free(gtf); return NULL; }
    TransferFunction *result = tf_series(ltf, gtf);
    result->gain *= ll->K_c;
    tf_free(ltf); tf_free(gtf);
    return result;
}

void lead_print(const LeadCompensator *lead)
{
    if (lead == NULL) { printf("Lead: NULL\n"); return; }
    printf("Lead: Kc=%.4f T=%.6f a=%.6f pmax=%.2fdeg@%.4fr/s\n",
           lead->K_c, lead->T, lead->alpha,
           lead->phi_max_deg, lead->omega_m);
    printf("  zero=%.4f pole=%.4f |C(jwm)|=%.2fdB\n",
           -1.0/lead->T, -1.0/(lead->alpha*lead->T),
           20.0*log10(lead_magnitude_at(lead, lead->omega_m)));
}

void lag_print(const LagCompensator *lag)
{
    if (lag == NULL) { printf("Lag: NULL\n"); return; }
    printf("Lag: Kc=%.4f T=%.6f b=%.6f boost=%.1f(%.1fdB)\n",
           lag->K_c, lag->T, lag->beta,
           lag->low_freq_gain_boost,
           20.0*log10(lag->low_freq_gain_boost));
}

void lead_lag_print(const LeadLagCompensator *ll)
{
    if (ll == NULL) { printf("LeadLag: NULL\n"); return; }
    printf("LeadLag: Kc=%.4f\n", ll->K_c);
    printf("  [Ld] pmax=%.1fdeg@%.3f a=%.4f T=%.4f\n",
           ll->lead.phi_max_deg, ll->lead.omega_m,
           ll->lead.alpha, ll->lead.T);
    printf("  [Lg] boost=%.1f(%.1fdB) b=%.4f T=%.4f\n",
           ll->lag.low_freq_gain_boost,
           20.0*log10(ll->lag.low_freq_gain_boost),
           ll->lag.beta, ll->lag.T);
}

/**
 * double_lead_design — Cascaded double lead for >60 deg phase boost.
 * Splits required phase between two identical lead networks.
 */
LeadCompensator double_lead_design(double phi_max_deg, double omega_target,
                                    LeadCompensator *lead1_out,
                                    LeadCompensator *lead2_out)
{
    LeadCompensator empty; memset(&empty, 0, sizeof(LeadCompensator));
    if (lead1_out == NULL || lead2_out == NULL) return empty;
    double phi_each = phi_max_deg / 2.0;
    if (phi_each > 60.0) phi_each = 60.0;
    *lead1_out = lead_design(phi_each, omega_target);
    *lead2_out = lead_design(phi_each, omega_target);
    empty.K_c = lead1_out->K_c * lead2_out->K_c;
    empty.phi_max_deg = phi_max_deg;
    empty.omega_m = omega_target;
    return empty;
}
