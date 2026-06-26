/**
 * lead_lag_compensator.h - Lead-Lag Compensator Design
 *
 * A lead-lag compensator combines lead (phase margin improvement) and
 * lag (steady-state error reduction) in a single transfer function:
 *
 *   C(s) = K * (T1*s + 1)(T2*s + 1) / ((alpha*T1*s + 1)(beta*T2*s + 1))
 *
 * where: alpha < 1 (lead part), beta > 1 (lag part), T1 < T2 (lag slower).
 *
 * The lead-lag compensator is the most general single-stage classical
 * compensator, providing:
 *   1. Phase margin improvement (lead action at mid frequencies)
 *   2. Steady-state error reduction (lag action at low frequencies)
 *   3. Bandwidth control (combined shaping)
 *
 * Frequency Partitioning (L2 Design Strategy):
 *   - Low freq (w < 1/(beta*T2)): |C| ≈ K*beta    (lag boost active)
 *   - Low-mid (1/(beta*T2) < w < 1/T2): lag transition, -20 dB/dec
 *   - Mid (1/T2 < w < 1/T1): |C| ≈ K               (flat region)
 *   - Mid-high (1/T1 < w < 1/(alpha*T1)): lead active, +20 dB/dec
 *   - High freq (w > 1/(alpha*T1)): |C| ≈ K/alpha  (lead level)
 *
 * Design Procedure (L5):
 *   1. Design lead portion first (determine alpha, T1, K for PM)
 *   2. Design lag portion second (determine beta, T2 for SSE)
 *   3. Ensure T2 >> T1 to separate frequency ranges (> 10x typically)
 *   4. Combine and adjust overall gain for crossover
 *
 * Analogy (L3): This is like a "focused boost/cut" audio equalizer,
 * where lead-lag shapes the Bode plot across specific frequency bands.
 *
 * Reference:
 *   - Ogata (2010), Ch.9.6
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6.5
 *   - Astrom & Murray (2008), Ch.11.4
 *   - Nise (2015), Ch.11.6
 *   - Bode (1945), Ch.18 (general network synthesis)
 *
 * Course Mapping:
 *   - MIT 6.302: Combined lead-lag design
 *   - Stanford ENGR105: Lead-lag compensation
 *   - Cambridge 3F2: Advanced compensator networks
 *   - ETH 151-0591: Kombinierte Kompensation
 *   - Berkeley ME132: Lead-lag implementation
 *   - Caltech CDS 110: General compensator design
 */
#ifndef LEAD_LAG_COMPENSATOR_H
#define LEAD_LAG_COMPENSATOR_H

#include "freq_compensator.h"
#include "lead_compensator.h"
#include "lag_compensator.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Lead-Lag Compensator Structure ──────────────────── */
typedef struct {
    /* Lead portion */
    double alpha;       /* 0 < alpha < 1 */
    double T1;          /* Lead time constant */
    /* Lag portion */
    double beta;        /* beta > 1 */
    double T2;          /* Lag time constant (T2 > T1 typically) */
    /* Common */
    double K;           /* Overall gain */
    /* Computed */
    double phi_max_lead;   /* Maximum phase lead (rad) */
    double omega_m_lead;   /* Frequency of max lead (rad/s) */
    double phi_max_lag;    /* Maximum phase lag (rad) */
    double omega_m_lag;    /* Frequency of max lag (rad/s) */
    double separation;     /* T2/T1 separation ratio */
} LeadLagCompensator;

/* ─── Lead-Lag Design Methods ─────────────────────────── */

/**
 * lead_lag_design_separate - Design lead and lag independently then combine.
 *
 * First designs a lead compensator for phase margin, then designs a
 * lag compensator for DC gain. Ensures sufficient frequency separation.
 *
 * @param plant              Plant transfer function
 * @param PM_desired         Desired phase margin (rad)
 * @param omega_c            Desired crossover frequency (rad/s)
 * @param boost_desired      Required DC gain increase (>1)
 * @param safety_margin      Extra phase for lead design (rad)
 * @param max_phase_lag      Max allowable phase lag from lag network (rad)
 * @return                   Lead-lag compensator (caller must free)
 */
LeadLagCompensator *lead_lag_design_separate(const TransferFunction *plant,
                                               double PM_desired, double omega_c,
                                               double boost_desired,
                                               double safety_margin,
                                               double max_phase_lag);

/**
 * lead_lag_design_simultaneous - Simultaneous optimization of lead-lag.
 *
 * Uses iterative refinement to find optimal alpha, T1, beta, T2, K
 * that simultaneously satisfy PM and DC gain requirements.
 *
 * @param plant           Plant transfer function
 * @param PM_desired      Desired phase margin (rad)
 * @param omega_c         Desired crossover (rad/s)
 * @param boost_desired   Desired DC gain boost
 * @param max_iter        Maximum iterations (typically 20-50)
 * @param tolerance       Convergence tolerance
 * @return                Lead-lag compensator
 */
LeadLagCompensator *lead_lag_design_simultaneous(const TransferFunction *plant,
                                                   double PM_desired,
                                                   double omega_c,
                                                   double boost_desired,
                                                   int max_iter,
                                                   double tolerance);

/**
 * lead_lag_design_for_plant - Simplified lead-lag design.
 *
 * @param plant         Plant transfer function
 * @param omega_c       Desired crossover (rad/s)
 * @param PM_desired    Desired phase margin (rad)
 * @param boost_desired Desired DC gain boost
 * @return              Lead-lag compensator
 */
LeadLagCompensator *lead_lag_design_for_plant(const TransferFunction *plant,
                                                double omega_c,
                                                double PM_desired,
                                                double boost_desired);

/* ─── Lead-Lag Analysis ───────────────────────────────── */

/**
 * lead_lag_mag_at_omega - Magnitude of lead-lag compensator at omega.
 *
 * |C(jw)| = K * sqrt(1+(w*T1)^2)*sqrt(1+(w*T2)^2)
 *          / (sqrt(1+(alpha*w*T1)^2)*sqrt(1+(beta*w*T2)^2))
 *
 * @param ll     Lead-lag compensator
 * @param omega  Frequency (rad/s)
 * @return       Magnitude (linear)
 */
double lead_lag_mag_at_omega(const LeadLagCompensator *ll, double omega);

/**
 * lead_lag_phase_at_omega - Phase contribution at omega.
 *
 * arg(C(jw)) = atan(w*T1) + atan(w*T2) - atan(alpha*w*T1) - atan(beta*w*T2)
 *
 * @param ll     Lead-lag compensator
 * @param omega  Frequency (rad/s)
 * @return       Phase (rad)
 */
double lead_lag_phase_at_omega(const LeadLagCompensator *ll, double omega);

/**
 * lead_lag_dc_gain - DC gain of lead-lag compensator.
 *
 * C(0) = K (lead and lag both have unity DC gain)
 *
 * @param ll  Lead-lag compensator
 * @return    DC gain (linear)
 */
double lead_lag_dc_gain(const LeadLagCompensator *ll);

/**
 * lead_lag_hf_gain - High-frequency gain of lead-lag compensator.
 *
 * C(j*inf) = K / alpha (lag contributes unity at HF, lead contributes 1/alpha)
 *
 * @param ll  Lead-lag compensator
 * @return    HF gain (linear)
 */
double lead_lag_hf_gain(const LeadLagCompensator *ll);

/**
 * lead_lag_check_separation - Verify frequency separation is adequate.
 *
 * Good design requires T2/T1 >= 10 to avoid interaction between
 * lead and lag portions.
 *
 * @param ll  Lead-lag compensator
 * @return    Separation T2/T1, or -1 if invalid
 */
double lead_lag_check_separation(const LeadLagCompensator *ll);

/**
 * lead_lag_phase_at_crossover - Phase contribution at crossover.
 *
 * Ideally positive (from lead dominating) at crossover.
 *
 * @param ll       Lead-lag compensator
 * @param omega_c  Crossover frequency (rad/s)
 * @return         Phase at crossover (rad)
 */
double lead_lag_phase_at_crossover(const LeadLagCompensator *ll, double omega_c);

/* ─── Lead-Lag Construction ───────────────────────────── */
LeadLagCompensator *lead_lag_create(double alpha, double T1,
                                      double beta, double T2, double K);
void lead_lag_free(LeadLagCompensator *ll);
LeadLagCompensator *lead_lag_copy(const LeadLagCompensator *ll);
TransferFunction *lead_lag_to_tf(const LeadLagCompensator *ll);
void lead_lag_print(const LeadLagCompensator *ll);

/**
 * lead_lag_validate - Validate lead-lag parameters.
 *
 * Checks: alpha in (0,1), beta > 1, T1>0, T2>0, separation adequate
 *
 * @return 0 if valid, negative error codes otherwise
 */
int lead_lag_validate(const LeadLagCompensator *ll);

/**
 * lead_lag_decompose - Split lead-lag into separate lead and lag.
 *
 * @param ll    Lead-lag compensator
 * @param lead  Output lead portion (must be pre-allocated)
 * @param lag   Output lag portion (must be pre-allocated)
 * @return      0 on success
 */
int lead_lag_decompose(const LeadLagCompensator *ll,
                        LeadCompensator *lead, LagCompensator *lag);

#ifdef __cplusplus
}
#endif
#endif /* LEAD_LAG_COMPENSATOR_H */
