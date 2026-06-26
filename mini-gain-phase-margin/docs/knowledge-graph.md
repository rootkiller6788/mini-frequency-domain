# Knowledge Graph — mini-gain-phase-margin

## L1: Definitions — COMPLETE

| # | Term | C Struct | Lean Definition |
|---|------|---------|-----------------|
| 1 | Gain Margin (GM) | `GainMargin` | `GainMargin` |
| 2 | Phase Margin (PM) | `PhaseMargin` | `PhaseMargin` |
| 3 | Gain Crossover ω_gc | `PhaseMargin.omega_gain_cross` | `GainCrossover` |
| 4 | Phase Crossover ω_pc | `GainMargin.omega_phase_cross` | `PhaseCrossover` |
| 5 | Stability Margins | `StabilityMargins` | `StabilityMargins` |
| 6 | Delay Margin | `DelayMargin` | `DelayMargin` |
| 7 | Vector Margin | `VectorMargin` | `VectorMargin` |
| 8 | Sensitivity Peak Ms | `StabilityMargins.sensitivity_peak` | `SensitivityComplementary` |
| 9 | Complementary Sensitivity Mt | `StabilityMargins.compl_sens_peak` | `SensitivityComplementary` |
| 10 | Frequency Response | `FrequencyResponse` | — |
| 11 | Transfer Function (PZ) | `TransferFunction` | — |
| 12 | Polynomial | `Polynomial` | — |
| 13 | Disk Margin | `DiskMargin` | — |
| 14 | Nichols Margin | `NicholsMargin` | `NicholsPoint` |
| 15 | Return Difference | `ReturnDifference` | — |
| 16 | MIMO Margins | `MIMOMargins` | — |
| 17 | Simultaneous Margin | `SimultaneousMargin` | — |
| 18 | μ (Structured Singular Value) | `MuBound` | — |
| 19 | ν-gap Metric | `GapMetric` | — |
| 20 | Bode Integral | `BodeIntegral` | — |
| 21 | Statistical Margins | `StatisticalMargins` | — |
| 22 | Bode Diagram | `BodeDiagram` | — |
| 23 | Bode Stability | `BodeStability` | — |
| 24 | Nyquist Analysis | `NyquistAnalysis` | — |
| 25 | Margin Quality | `MarginQuality` enum | `MarginQuality` induct |

## L2: Core Concepts — COMPLETE

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Relative Stability | `classify_margin_quality()`, `classify_stability_type()` |
| 2 | Robustness via Margins | `compute_sensitivity_peak_from_margins()` |
| 3 | Bandwidth-Margin Tradeoff | `BandwidthMarginTradeoff`, `compute_bandwidth_margin_tradeoff()` |
| 4 | GM-PM Tradeoff | `MarginTradeoff`, `compute_margin_tradeoff()` |
| 5 | Conditional Stability | `detect_conditional_stability()` |
| 6 | Minimum / Non-Minimum Phase | `TransferFunction.is_minimum_phase` |
| 7 | Bode Waterbed Effect | `BodeIntegral`, `compute_bode_integral()` |
| 8 | Adequacy Standards | `gm_adequate`, `pm_adequate`, margin specs |
| 9 | Gain-Phase Coupling | `SimultaneousMargin`, `compute_simultaneous_margin()` |
| 10 | Robust vs Nominal Stability | `MuBound`, `check_aerospace_margins()` |

## L3: Mathematical Structures — COMPLETE

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Complex Frequency Response | `FrequencyResponse` with real/imag/mag/phase arrays |
| 2 | dB / Log Scale | `freq_response_mag_to_db()`, `generate_frequency_grid(GRID_LOGARITHMIC)` |
| 3 | Polynomial Algebra | `Polynomial`, `poly_add/multiply/eval/derivative` |
| 4 | Pole-Zero-Gain Form | `TransferFunction` (PZ representation) |
| 5 | Argument / Winding Number | `count_encirclements()` |
| 6 | Conformal Mapping (Nyquist) | `NyquistAnalysis`, `compute_inverse_nyquist_margins()` |
| 7 | Singular Values | `ReturnDifference`, `compute_mu_upper_bound()` |
| 8 | Chordal Distance | `compute_chordal_distance()` |
| 9 | Nichols Plane | `NicholsMargin` (dB vs degrees mapping) |
| 10 | Linear Fractional Transform | Embedded in μ-bound and gap computations |

## L4: Fundamental Laws — COMPLETE

| # | Theorem | C Verification | Lean Statement |
|---|---------|---------------|----------------|
| 1 | Bode Stability Criterion | `apply_bode_stability_criterion()` | `bode_criterion_min_phase` |
| 2 | Nyquist Stability Criterion | `analyze_nyquist_stability()` | — |
| 3 | Bode Gain-Phase Relation | `analyze_gain_phase_relation()`, `compute_phase_from_slope()` | — |
| 4 | Bode Sensitivity Integral | `compute_bode_integral()` | — |
| 5 | Poisson Integral (RHP Zero) | `compute_poisson_integral()` | — |
| 6 | Small Gain Theorem | — | `small_gain_theorem_Nat` |
| 7 | Margin Adequacy Theorem | `classify_margin_quality()` thresholds | `adequacy_implies_not_unstable` |
| 8 | Sensitivity Identity S+T=1 | `freq_response_sensitivity()` | `sensitivity_identity_holds` |
| 9 | Disk Margin → GM/PM Guarantee | `compute_symmetric_disk_margin()` | — |
| 10 | Robust Stability (μ<1) | `MuBound.robustly_stable` | `check_robust_stability` |
| 11 | Aerospace Spec → Stable | `check_aerospace_margins()` | `aerospace_spec_implies_stable` |

## L5: Computational Methods — COMPLETE

| # | Algorithm | Function |
|---|-----------|----------|
| 1 | Crossover Frequency Detection | `find_gain_crossovers()`, `find_phase_crossovers()` |
| 2 | Crossover Interpolation | `interpolate_crossover()` |
| 3 | GM/PM from Frequency Response | `compute_gain_margin()`, `compute_phase_margin()` |
| 4 | All Margins (Single Pass) | `compute_stability_margins()` |
| 5 | Vector Margin (Min Distance) | `compute_vector_margin()` |
| 6 | Delay Margin | `compute_delay_margin()` |
| 7 | Disk Margin | `compute_symmetric_disk_margin()`, `compute_asymmetric_disk_margin()` |
| 8 | Nichols Margin | `compute_nichols_margin()` |
| 9 | Nyquist Encirclement Count | `count_encirclements()`, `analyze_nyquist_stability()` |
| 10 | Lead Compensator for PM | `design_lead_for_pm()` |
| 11 | Lag Compensator for GM | `design_lag_for_gm()` |
| 12 | Lead-Lag for Both | `design_leadlag_for_margins()` |
| 13 | Gain Opt for PM | `optimize_gain_for_pm()` |
| 14 | ν-gap Computation | `compute_vinnicombe_gap()` |
| 15 | Bode Integral | `compute_bode_integral()` |
| 16 | Poisson Integral | `compute_poisson_integral()` |
| 17 | μ Upper Bound | `compute_mu_upper_bound()` |
| 18 | Simultaneous Margin Grid | `compute_simultaneous_margin()` |
| 19 | Statistical (Monte Carlo) | `compute_statistical_margins()` |
| 20 | Frequency Grid Generation | `generate_frequency_grid()`, `generate_frequency_grid_auto()` |
| 21 | TF Frequency Evaluation | `eval_frequency_response()`, `eval_freq_resp_single()` |
| 22 | Asymptotic Bode | `eval_asymptotic_bode()` |
| 23 | Bode Diagram | `compute_bode_diagram()` |
| 24 | Margin Sensitivity | `compute_margin_sensitivity()` |
| 25 | Freq Response Manipulation | `freq_response_series/feedback/resample/clone` |

## L6: Canonical Systems — COMPLETE

| # | System | Example |
|---|--------|---------|
| 1 | DC Motor Speed Control | `example_dc_motor_margins.c` |
| 2 | Servo Position Control | `example_servo_margins.c` |
| 3 | Aerospace Actuator with Uncertainty | `example_robust_margins.c` |

## L7: Applications — Complete

| # | Application | Evidence |
|---|-------------|----------|
| 1 | Aerospace GNC (MIL-F-9490) | `check_aerospace_margins()` + robust example |
| 2 | Automotive EPS/ESC | `check_automotive_margins()` |
| 3 | Industrial Process Control (ISA) | `check_industrial_margins()` |

## L8: Advanced Topics — Partial+

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Structured Singular Value μ | `MuBound`, `compute_mu_upper_bound()` |
| 2 | ν-gap (Vinnicombe Gap) | `GapMetric`, `compute_vinnicombe_gap()` |
| 3 | Simultaneous Gain/Phase Margin | `SimultaneousMargin`, `compute_simultaneous_margin()` |
| 4 | Statistical (Probabilistic) Margins | `StatisticalMargins`, Monte Carlo |
| 5 | Bode/Poisson Integral Constraints | `BodeIntegral`, `compute_poisson_integral()` |

## L9: Research Frontiers — Partial

| # | Topic | Documentation |
|---|-------|--------------|
| 1 | Learning-Based Margin Adaptation | Documented in gap-report |
| 2 | Safety-Critical Margin Verification | Documented in coverage-report |
| 3 | CPS / Cyber-Physical Margins | Noted in README |
