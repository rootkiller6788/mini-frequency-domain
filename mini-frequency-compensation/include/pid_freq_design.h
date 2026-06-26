/**
 * pid_freq_design.h - PID Controller Design via Frequency Domain Methods
 *
 * PID controller transfer function:
 *   C(s) = Kp + Ki/s + Kd*s = Kp * (1 + 1/(Ti*s) + Td*s)
 *
 * In frequency domain: C(jw) = Kp + Ki/(jw) + Kd*(jw)
 *   Magnitude: |C(jw)| = sqrt(Kp^2 + (Kd*w - Ki/w)^2)
 *   Phase:     arg(C(jw)) = atan2(Kd*w - Ki/w, Kp)
 *
 * PID as Frequency Compensator (L2):
 *   - P term: flat magnitude, zero phase (pure gain)
 *   - I term: -20 dB/dec magnitude, -90° phase (lag)
 *   - D term: +20 dB/dec magnitude, +90° phase (lead)
 *   - Combined: shapeable magnitude and phase in different frequency ranges
 *
 * Frequency-Domain Tuning Methods (L5):
 *   1. Ziegler-Nichols Frequency Response (ultimate gain method)
 *   2. Phase Margin Specification Method
 *   3. Gain Margin Specification Method
 *   4. Bode's Ideal Transfer Function Method
 *   5. Direct Synthesis via Frequency Response
 *
 * The frequency response view reveals that:
 *   - Integral action provides high gain at low frequencies (tracking)
 *   - Derivative action provides phase lead at crossover (stability)
 *   - Proportional action sets the overall gain level
 *
 * Reference:
 *   - Ziegler & Nichols (1942), Optimum Settings for Automatic Controllers
 *   - Astrom & Hagglund (2006), Advanced PID Control, Ch.3-4
 *   - Ogata (2010), Ch.9.7
 *   - Franklin, Powell, Emami-Naeini (2019), Ch.6.7
 *   - Vilanova & Visioli (2012), PID Control in the Third Millennium
 *
 * Course Mapping:
 *   - MIT 6.302: PID frequency domain design
 *   - Stanford ENGR105: PID tuning methods
 *   - Cambridge 3F2: PID as compensator
 *   - ETH 151-0591: PID Reglerentwurf im Frequenzbereich
 *   - Berkeley ME132: Frequency response PID tuning
 *   - Caltech CDS 110: PID frequency analysis
 */
#ifndef PID_FREQ_DESIGN_H
#define PID_FREQ_DESIGN_H

#include "freq_compensator.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── PID Controller Structure ────────────────────────── */
typedef struct {
    double Kp;          /* Proportional gain */
    double Ki;          /* Integral gain */
    double Kd;          /* Derivative gain */
    double Ti;          /* Integral time constant = Kp/Ki (if Ki != 0) */
    double Td;          /* Derivative time constant = Kd/Kp (if Kp != 0) */
    double N;           /* Derivative filter coefficient (for realizable PID) */
    /* Computed characteristics */
    double omega_180;   /* Frequency where phase = -180 deg */
    double ultimate_gain; /* Ku = 1/|G(j*w_180)| */
    double ultimate_period; /* Tu = 2*pi/w_180 */
} PIDController;

/* ─── Frequency-Domain PID Analysis ───────────────────── */

/**
 * pid_freq_magnitude - Magnitude of PID at frequency omega.
 *
 * |C(jw)| = sqrt(Kp^2 + (Kd*w - Ki/w)^2)
 *
 * @param pid    PID controller
 * @param omega  Frequency (rad/s)
 * @return       Magnitude (linear)
 */
double pid_freq_magnitude(const PIDController *pid, double omega);

/**
 * pid_freq_phase - Phase of PID at frequency omega.
 *
 * arg(C(jw)) = atan2(Kd*w - Ki/w, Kp)
 *
 * @param pid    PID controller
 * @param omega  Frequency (rad/s)
 * @return       Phase (rad)
 */
double pid_freq_phase(const PIDController *pid, double omega);

/**
 * pid_freq_complex - Complex frequency response.
 *
 * C(jw) = Kp + Ki/(jw) + Kd*(jw) = Kp + j*(Kd*w - Ki/w)
 *
 * @param pid    PID controller
 * @param omega  Frequency (rad/s)
 * @return       Complex response (double complex)
 */
double complex pid_freq_complex(const PIDController *pid, double omega);

/**
 * pid_freq_crossover - Find frequency where |C(jw)| = 1.
 *
 * Used to determine the contribution of the PID controller to
 * the overall loop crossover.
 *
 * @param pid  PID controller
 * @return     Frequency where |C| = 1, or -1 if none found
 */
double pid_freq_crossover(const PIDController *pid);

/* ─── Ziegler-Nichols Frequency Domain Method ──────────── */

/**
 * pid_zn_ultimate_gain - Compute ultimate gain and period from plant.
 *
 * The ultimate gain Ku is the gain that brings the system to the
 * stability limit (sustained oscillations) under proportional control.
 * Ku = 1/|G(j*w_180)| where w_180 is the frequency where arg(G) = -180°.
 *
 * @param plant   Plant transfer function
 * @param Ku      Output: ultimate gain
 * @param Tu      Output: ultimate period
 * @return        0 on success, -1 if plant is always stable
 */
int pid_zn_ultimate_gain(const TransferFunction *plant, double *Ku, double *Tu);

/**
 * pid_zn_classic - Classic Ziegler-Nichols tuning from frequency response.
 *
 * P:    Kp = 0.5*Ku
 * PI:   Kp = 0.45*Ku,  Ti = Tu/1.2  → Ki = Kp/Ti
 * PID:  Kp = 0.6*Ku,   Ti = Tu/2, Td = Tu/8 → Ki = Kp/Ti, Kd = Kp*Td
 *
 * @param plant  Plant transfer function
 * @param type   "P", "PI", or "PID"
 * @return       Tuned PID controller, or NULL on failure
 */
PIDController *pid_zn_classic(const TransferFunction *plant, const char *type);

/**
 * pid_zn_some_overshoot - ZN tuning with some overshoot (less aggressive).
 *
 * P:    Kp = 0.35*Ku
 * PI:   Kp = 0.33*Ku,  Ti = Tu/2.0
 * PID:  Kp = 0.33*Ku,  Ti = Tu/2.0, Td = Tu/3.0
 *
 * @param plant  Plant transfer function
 * @param type   "P", "PI", or "PID"
 * @return       Tuned PID controller
 */
PIDController *pid_zn_some_overshoot(const TransferFunction *plant,
                                       const char *type);

/**
 * pid_zn_no_overshoot - ZN tuning with no overshoot (conservative).
 *
 * P:    Kp = 0.2*Ku
 * PI:   Kp = 0.2*Ku,  Ti = Tu/2.0
 * PID:  Kp = 0.2*Ku,  Ti = Tu/2.0, Td = Tu/3.0
 *
 * @param plant  Plant transfer function
 * @param type   "P", "PI", or "PID"
 * @return       Tuned PID controller
 */
PIDController *pid_zn_no_overshoot(const TransferFunction *plant,
                                     const char *type);

/* ─── Phase Margin Based PID Design ───────────────────── */

/**
 * pid_pm_design - Design PID to achieve specified phase margin.
 *
 * Algorithm (L5):
 *   1. At desired crossover wc, measure |G(j*wc)| and arg(G(j*wc))
 *   2. PID must contribute: gain = 1/|G|, phase = PM_desired - 180 - arg(G)
 *   3. Solve: Kp = (1/|G|)*cos(phi_PID)
 *              Kd*wc - Ki/wc = (1/|G|)*sin(phi_PID)
 *   4. Choose Ti and Td with constraints: Ti = alpha/wc, Td = beta/wc
 *   5. Ki = Kp/Ti, Kd = Kp*Td
 *
 * @param plant       Plant transfer function
 * @param omega_c     Desired crossover frequency (rad/s)
 * @param PM_desired  Desired phase margin (rad)
 * @param alpha       Integral time constant factor (typical: 5-20)
 * @param beta        Derivative time constant factor (typical: 0.1-0.5)
 * @return            PID controller
 */
PIDController *pid_pm_design(const TransferFunction *plant,
                               double omega_c, double PM_desired,
                               double alpha, double beta);

/**
 * pid_pm_design_auto - Automatic phase-margin PID design.
 *
 * Automatically selects alpha and beta based on plant characteristics.
 *
 * @param plant       Plant transfer function
 * @param omega_c     Desired crossover (rad/s)
 * @param PM_desired  Desired phase margin (rad)
 * @return            PID controller
 */
PIDController *pid_pm_design_auto(const TransferFunction *plant,
                                    double omega_c, double PM_desired);

/* ─── PID with Derivative Filter ──────────────────────── */

/**
 * pid_set_filter - Set derivative filter coefficient.
 *
 * Realizable PID: C(s) = Kp + Ki/s + Kd*s/(1 + (s/N))
 * Where N is the filter cutoff in rad/s (typically N ≈ 10/Td to 20/Td).
 *
 * @param pid  PID controller
 * @param N    Filter cutoff (rad/s)
 */
void pid_set_filter(PIDController *pid, double N);

/**
 * pid_freq_magnitude_filtered - Magnitude of filtered PID.
 *
 * @param pid    PID with N set
 * @param omega  Frequency (rad/s)
 * @return       Magnitude (linear)
 */
double pid_freq_magnitude_filtered(const PIDController *pid, double omega);

/**
 * pid_freq_phase_filtered - Phase of filtered PID.
 *
 * @param pid    PID with N set
 * @param omega  Frequency (rad/s)
 * @return       Phase (rad)
 */
double pid_freq_phase_filtered(const PIDController *pid, double omega);

/* ─── PID Construction and Utilities ──────────────────── */
PIDController *pid_create(double Kp, double Ki, double Kd);
void pid_free(PIDController *pid);
PIDController *pid_copy(const PIDController *pid);
TransferFunction *pid_to_tf(const PIDController *pid, int ideal);
void pid_print(const PIDController *pid);

/**
 * pid_print_freq_summary - Print frequency-domain summary of PID.
 *
 * Shows: corner frequencies, phase lead/lag regions, gain characteristics.
 */
void pid_print_freq_summary(const PIDController *pid);

/**
 * pid_compare_methods - Compare ZN, PM, and GM design results.
 *
 * @param plant       Plant transfer function
 * @param omega_c     Target crossover (for PM method)
 * @param PM_desired  Target phase margin (for PM method)
 */
void pid_compare_methods(const TransferFunction *plant,
                          double omega_c, double PM_desired);

/**
 * pid_robustness_metrics - Compute frequency-domain robustness metrics.
 *
 * Computes: Ms (max sensitivity), Mt (max complementary sensitivity),
 * delay margin, and modulus margin.
 *
 * @param pid         PID controller
 * @param plant       Plant transfer function
 * @param omegas      Frequency array
 * @param n           Number of frequencies
 * @param Ms          Output: maximum sensitivity
 * @param Mt          Output: maximum complementary sensitivity
 * @param delay_margin Output: delay margin (seconds)
 * @return            0 on success
 */
int pid_robustness_metrics(const PIDController *pid,
                            const TransferFunction *plant,
                            const double *omegas, size_t n,
                            double *Ms, double *Mt, double *delay_margin);

#ifdef __cplusplus
}
#endif
#endif /* PID_FREQ_DESIGN_H */
