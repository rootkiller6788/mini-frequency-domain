/**
 * margin_optimization.h — Margin Optimization and Tradeoff Analysis
 *
 * Provides algorithms for tuning compensators to achieve desired
 * gain and phase margins, and for analyzing fundamental tradeoffs
 * between margins, bandwidth, and performance.
 *
 * Key Concepts (L2, L5):
 *   - Margin maximization: find compensator that maximizes GM or PM
 *   - Bandwidth-margin tradeoff: higher bandwidth → lower PM
 *   - Lead compensator margin tuning: tune α and T for target PM
 *   - Lag compensator GM improvement: low-frequency gain for GM
 *   - Iterative margin shaping: sequential lead/lag design
 *   - Multi-objective: GM, PM, bandwidth, sensitivity peak simultaneously
 *
 * Reference:
 *   - Astrom & Murray (2008), Ch.11 — fundamental limitations
 *   - Skogestad & Postlethwaite (2005), Ch.5 — limits on performance
 *   - Franklin et al. (2019), Ch.6 — compensator design for margins
 *   - Goodwin, Graebe, Salgado (2001), Ch.18 — tradeoffs
 *
 * Course Mapping:
 *   - MIT 6.302: Compensator design, fundamental limits
 *   - Stanford ENGR105: Loop shaping and tradeoffs
 *   - Berkeley ME132: Frequency domain design
 *   - Caltech CDS 110: Performance tradeoffs
 *   - ETH 151-0591: Reglerentwurf im Frequenzbereich
 *
 * Knowledge Levels:
 *   L2: Fundamental tradeoffs, design constraints
 *   L4: Bode integrals, fundamental performance limits
 *   L5: Optimization algorithms for margin tuning
 *   L6: Canonical compensator designs
 */

#ifndef MARGIN_OPTIMIZATION_H
#define MARGIN_OPTIMIZATION_H

#include "gain_phase_margin.h"
#include "frequency_response.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* L2: Tradeoff Curve Structures                                       */
/* ------------------------------------------------------------------ */

/**
 * struct MarginTradeoff — GM vs PM tradeoff data.
 *
 * For a fixed plant, different compensators produce different
 * (GM, PM) pairs. The Pareto front represents the best achievable
 * margins — you cannot improve one without degrading the other.
 */
typedef struct {
    double *gm_db;             /* Gain margin points (dB) */
    double *pm_deg;            /* Phase margin points (degrees) */
    int     n_points;          /* Number of (GM, PM) pairs evaluated */
    double  pareto_gm_db;      /* GM of a representative Pareto-optimal point */
    double  pareto_pm_deg;     /* PM of a representative Pareto-optimal point */
    double  max_achievable_gm; /* Maximum GM achievable with any compensator */
    double  max_achievable_pm; /* Maximum PM achievable with any compensator */
} MarginTradeoff;

/**
 * struct BandwidthMarginTradeoff — Crossover frequency vs margin.
 *
 * There is an inherent tradeoff: increasing crossover frequency (ω_c)
 * for faster response reduces phase margin (due to additional phase lag
 * at higher frequencies). This structure captures that tradeoff.
 */
typedef struct {
    double *omega_c;           /* Crossover frequencies (rad/s) */
    double *pm_deg;            /* Phase margins at each ω_c */
    double *gm_db;             /* Gain margins at each ω_c */
    int     n_points;          /* Number of evaluated points */
    double  max_bandwidth;     /* Maximum achievable ω_c (PM ≥ 0°) */
    double  bandwidth_at_45pm; /* ω_c at which PM = 45° */
} BandwidthMarginTradeoff;

/* ------------------------------------------------------------------ */
/* L5: Lead Compensator Margin Design                                  */
/* ------------------------------------------------------------------ */

/**
 * struct LeadDesign — Lead compensator margin design result.
 *
 * Lead compensator: C(s) = K·(αTs+1)/(Ts+1), α > 1
 * Provides phase lead φ_max at ω_max:
 *   sin(φ_max) = (α-1)/(α+1),  ω_max = 1/(T√α)
 *   α = (1+sin φ_max)/(1-sin φ_max)
 */
typedef struct {
    double K;                  /* Overall gain */
    double alpha;              /* Lead ratio (α > 1) */
    double T;                  /* Time constant (seconds) */
    double phi_max_deg;        /* Maximum phase lead (degrees) */
    double omega_max;          /* Frequency of max phase lead (rad/s) */
    double achieved_pm_deg;    /* Achieved phase margin */
    double achieved_gm_db;     /* Achieved gain margin */
    double achieved_omega_c;   /* Achieved gain crossover */
} LeadDesign;

/**
 * struct LagDesign — Lag compensator margin design result.
 *
 * Lag compensator: C(s) = K·(Ts+1)/(βTs+1), β > 1
 * Provides low-frequency gain boost = β while adding phase lag
 * at high frequencies. Must place corner frequencies well below ω_c.
 */
typedef struct {
    double K;                  /* Overall gain */
    double beta;               /* Lag ratio (β > 1) */
    double T;                  /* Time constant (seconds) */
    double low_freq_boost_db;  /* Low-frequency gain increase = 20·log₁₀(β) */
    double high_freq_gain_db;  /* High-frequency gain = 0 dB */
    double achieved_pm_deg;    /* Achieved phase margin (mostly unchanged) */
    double achieved_gm_db;     /* Achieved gain margin (improved) */
} LagDesign;

/**
 * struct LeadLagDesign — Combined lead-lag compensator for margins.
 *
 * C(s) = K·(αT₁s+1)/(T₁s+1) · (T₂s+1)/(βT₂s+1), α>1, β>1
 *
 * Lead portion adds phase margin, lag portion adds gain margin
 * at low frequencies without affecting PM at crossover.
 */
typedef struct {
    double K;                  /* Overall gain */
    double alpha;              /* Lead ratio */
    double T_lead;             /* Lead time constant */
    double beta;               /* Lag ratio */
    double T_lag;              /* Lag time constant */
    double phi_max_deg;        /* Maximum phase lead */
    double omega_max_lead;     /* Frequency of max phase lead */
    double low_freq_boost_db;  /* Low-frequency gain lift */
    double achieved_pm_deg;    /* Final phase margin */
    double achieved_gm_db;     /* Final gain margin */
    double achieved_omega_c;   /* Final gain crossover */
} LeadLagDesign;

/* ------------------------------------------------------------------ */
/* L5: Margin Optimization Functions                                   */
/* ------------------------------------------------------------------ */

/**
 * design_lead_for_pm — Design lead compensator for target phase margin.
 *
 * Given a plant TF and desired PM, computes the optimal lead
 * compensator parameters. Uses the analytical formula:
 *   α = (1+sin φ_max)/(1-sin φ_max)
 *   T = 1/(ω_c_target · √α)
 * where φ_max = PM_target - PM_plant(ω_c_target) + 5° safety margin.
 *
 * @param plant       Plant transfer function
 * @param target_pm   Desired phase margin (degrees)
 * @param ld          Output lead design
 * @return            0 on success, -1 if target unreachable
 *
 * Reference: Ogata (2010), §10.7; Franklin et al. (2019), §6.7
 */
int design_lead_for_pm(const TransferFunction *plant,
                       double target_pm, LeadDesign *ld);

/**
 * design_lag_for_gm — Design lag compensator for gain margin improvement.
 *
 * Places lag corner 1/T at least one decade below gain crossover
 * to avoid adding significant phase lag at ω_c.
 *
 * @param plant       Plant transfer function
 * @param gm_deficit  How much GM improvement is needed (dB)
 * @param ld          Output lag design
 * @return            0 on success, -1 if deficit unreachable
 */
int design_lag_for_gm(const TransferFunction *plant,
                      double gm_deficit, LagDesign *ld);

/**
 * design_leadlag_for_margins — Design combined lead-lag for both GM and PM.
 *
 * Sequential design: lead first (for PM), lag second (for GM).
 *
 * @param plant       Plant transfer function
 * @param target_pm   Target phase margin (degrees)
 * @param target_gm   Target gain margin (dB)
 * @param lld         Output lead-lag design
 * @return            0 on success
 */
int design_leadlag_for_margins(const TransferFunction *plant,
                               double target_pm, double target_gm,
                               LeadLagDesign *lld);

/**
 * optimize_gain_for_pm — Find the gain K that achieves target PM.
 *
 * Adjusts only the compensator gain (no dynamics) to hit a
 * specified phase margin. Uses bisection search on |L(jω_c)|.
 *
 * @param plant       Plant transfer function
 * @param target_pm   Desired phase margin (degrees)
 * @param K_out       Output optimal gain
 * @param achieved_pm Output actual achieved PM
 * @return            0 on success
 */
int optimize_gain_for_pm(const TransferFunction *plant,
                         double target_pm, double *K_out, double *achieved_pm);

/**
 * compute_margin_tradeoff — Compute GM vs PM tradeoff curve.
 *
 * Evaluates (GM, PM) for a range of compensator gains and records
 * the Pareto front.
 *
 * @param plant       Plant transfer function
 * @param K_min       Minimum gain
 * @param K_max       Maximum gain
 * @param n_K         Number of gain values
 * @param mt          Output tradeoff data
 * @return            0 on success
 */
int compute_margin_tradeoff(const TransferFunction *plant,
                            double K_min, double K_max, int n_K,
                            MarginTradeoff *mt);

/**
 * margin_tradeoff_free — Free MarginTradeoff internal arrays.
 */
void margin_tradeoff_free(MarginTradeoff *mt);

/**
 * compute_bandwidth_margin_tradeoff — Bandwidth vs PM tradeoff.
 *
 * Varies both gain and lead compensator zero position to map
 * the achievable (ω_c, PM) region.
 *
 * @param plant       Plant transfer function
 * @param bmt         Output tradeoff data
 * @return            0 on success
 */
int compute_bandwidth_margin_tradeoff(const TransferFunction *plant,
                                      BandwidthMarginTradeoff *bmt);

/**
 * bandwidth_margin_tradeoff_free — Free tradeoff data.
 */
void bandwidth_margin_tradeoff_free(BandwidthMarginTradeoff *bmt);

/* ------------------------------------------------------------------ */
/* L2: Fundamental Limit Checks                                        */
/* ------------------------------------------------------------------ */

/**
 * compute_min_peak_sensitivity — Minimum achievable Ms for given plant.
 *
 * For a plant with RHP poles p_i and RHP zeros z_j, the minimum
 * achievable sensitivity peak is lower-bounded:
 *   Ms_min ≥ max_i Π_j |(z_j + p_i)/(z_j - p_i)|
 *
 * This is a fundamental limitation — no controller can achieve
 * Ms below this bound.
 *
 * @param plant       Plant transfer function
 * @return            Lower bound on Ms (≥ 1.0)
 *
 * Reference: Skogestad & Postlethwaite (2005), §5.6
 */
double compute_min_peak_sensitivity(const TransferFunction *plant);

/**
 * compute_bandwidth_limit — Upper bound on achievable bandwidth.
 *
 * For a plant with RHP zero at z > 0:
 *   ω_B ≤ z/2   (for adequate margins)
 *
 * @param plant       Plant transfer function
 * @return            Upper bound on achievable bandwidth (rad/s)
 */
double compute_bandwidth_limit(const TransferFunction *plant);

/**
 * compute_min_pm_possible — Minimum achievable PM for given bandwidth target.
 *
 * Using Bode's gain-phase relation:
 *   PM ≥ (π/2) · (d(log|L|)/d(log ω))|_ω_c   (in radians)
 *
 * The slope at crossover fundamentally bounds the achievable PM:
 *   -20 dB/dec → PM ≥ ~90°
 *   -30 dB/dec → PM ≥ ~60°
 *   -40 dB/dec → PM ≥ ~30°
 *
 * @param plant       Plant transfer function
 * @param omega_c     Target crossover frequency
 * @return            Lower bound on phase margin (degrees)
 */
double compute_min_pm_possible(const TransferFunction *plant, double omega_c);

#ifdef __cplusplus
}
#endif

#endif /* MARGIN_OPTIMIZATION_H */
