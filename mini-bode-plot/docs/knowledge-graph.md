# Knowledge Graph — mini-bode-plot

## L1: Definitions

| Item | C Struct | Lean Structure | Status |
|------|----------|---------------|--------|
| BodePoint | `BodePoint` in `bode_core.h` | `BodePoint` in `bode_formalization.lean` | ✅ |
| BodeTrace | `BodeTrace` in `bode_core.h` | `BodeTrace` in `bode_formalization.lean` | ✅ |
| BodePlot | `BodePlot` in `bode_core.h` | — | ✅ |
| FrequencyRange | `FrequencyRange` in `bode_core.h` | `Frequency` in `bode_formalization.lean` | ✅ |
| ComplexNum | `ComplexNum` in `bode_core.h` | — | ✅ |
| TransferFuncCoeff | `TransferFuncCoeff` in `bode_core.h` | `TransferFunction` in `bode_formalization.lean` | ✅ |
| BodeSlopeSegment | `BodeSlopeSegment` in `bode_core.h` | `AsymptoticSegment` in `bode_formalization.lean` | ✅ |
| AsymptoteFactor | `AsymptoteFactor` in `bode_asymptotic.h` | — | ✅ |
| AsymptoticMagnitude | `AsymptoticMagnitude` in `bode_asymptotic.h` | `AsymptoticMagnitude` in `bode_formalization.lean` | ✅ |
| AsymptoticPhase | `AsymptoticPhase` in `bode_asymptotic.h` | — | ✅ |
| BandwidthMetrics | `BandwidthMetrics` in `bode_analysis.h` | — | ✅ |
| ResonanceInfo | `ResonanceInfo` in `bode_analysis.h` | `ResonancePeak` in `bode_formalization.lean` | ✅ |
| CrossoverPoint | `CrossoverPoint` in `bode_analysis.h` | — | ✅ |
| StabilityMargins | `StabilityMargins` in `bode_stability.h` | `StabilityMargins` in `bode_formalization.lean` | ✅ |
| RobustnessSpec | `RobustnessSpec` in `bode_stability.h` | `RobustnessSpec` in `bode_formalization.lean` | ✅ |
| SystemTemplate | `SystemTemplate` in `bode_systems.h` | — | ✅ |
| DesignRule | `DesignRule` in `bode_systems.h` | — | ✅ |
| LoopShapeSpec | `LoopShapeSpec` in `bode_systems.h` | — | ✅ |

## L2: Core Concepts

| Concept | Implementation | Status |
|---------|---------------|--------|
| Magnitude response (dB) | `mag_linear_to_db`, `mag_db_to_linear` in `bode_core.c` | ✅ |
| Phase response (degrees) | `rad_to_deg`, `complex_arg` in `bode_core.c` | ✅ |
| Frequency response G(jω) | `tf_evaluate_freq` in `bode_core.c` | ✅ |
| Asymptotic approximation | `asymptotic_decompose`, `asymptotic_build_segments` in `bode_asymptotic.c` | ✅ |
| Bandwidth concept | `bode_find_bandwidth` in `bode_analysis.c` | ✅ |
| Resonance concept | `bode_find_resonance` in `bode_analysis.c` | ✅ |
| Stability margins (GM, PM) | `bode_compute_margins` in `bode_stability.c` | ✅ |
| System type | `tf_system_type` in `bode_core.c` | ✅ |
| Relative degree | `tf_relative_degree` in `bode_core.c` | ✅ |
| Minimum phase | `tf_is_minimum_phase` in `bode_stability.c` | ✅ |
| Loop shaping principles | `loop_shape_spec_default` in `bode_systems.c` | ✅ |
| DC gain | `tf_dc_gain` in `bode_core.c` | ✅ |
| Corner frequency | `extract_corner_frequencies` in `bode_asymptotic.c` | ✅ |
| Roll-off rate | `bode_analyze_rolloff` in `bode_analysis.c` | ✅ |

## L3: Mathematical Structures

| Structure | Implementation | Status |
|-----------|---------------|--------|
| Complex plane (s = jω) | `ComplexNum` + `complex_*` operations | ✅ |
| Logarithmic frequency axis | `safe_log10`, `decades_between` | ✅ |
| dB conversion | `20*log10(|G|)` in `mag_linear_to_db` | ✅ |
| Polynomial evaluation (Horner) | `poly_evaluate_complex` in `bode_core.c` | ✅ |
| Rational function evaluation | `tf_evaluate_complex` in `bode_core.c` | ✅ |
| Coefficient arrays (ascending power) | `TransferFuncCoeff.num/.den` | ✅ |
| Frequency sweep (logspace) | `freq_sweep_logspace` in `bode_core.c` | ✅ |
| Linear algebra (regression for roll-off) | `bode_analyze_rolloff` in `bode_analysis.c` | ✅ |

## L4: Fundamental Laws

| Law/Theorem | Code | Lean Statement | Status |
|-------------|------|---------------|--------|
| Bode Superposition Principle | `asymptotic_decompose` + factor summation | `AsymptoticMagnitude` structure | ✅ |
| Bode Gain-Phase Relationship | `factor_phase_contribution` (45°/dec rule) | Theorem structure in Lean | ✅ |
| Bode Stability Criterion | `bode_stability_minimum_phase` in `bode_stability.c` | `bode_stable` def + theorems | ✅ |
| Asymptotic Slope Rule | `asymptotic_slope_at` in `bode_asymptotic.c` | `countElementsBelow` monotonicity | ✅ |
| Bode Sensitivity Integral | `rule_bode_integral_bound` in `bode_systems.c` | Theorem structure in Lean | ✅ |
| Resonance-Damping Relationship | `damping_from_resonance_peak` in `bode_analysis.c` | `ResonancePeak` structure | ✅ |
| Phase Margin-Damping Relationship | `damping_from_phase_margin` in `bode_analysis.c` | — | ✅ |
| Crossover Slope Rule (-20 dB/dec) | `rule_crossover_slope_target` in `bode_systems.c` | — | ✅ |
| Waterbed Effect | `rule_bode_integral_bound` | Theorem structure | ✅ |
| High-Frequency Roll-off Limit | `high_freq_asymptote_slope` in `bode_asymptotic.c` | Theorem structure | ✅ |
| Corner Frequency Additivity | `factor_asymp_mag_contribution` | `count_append` theorem | ✅ |

## L5: Algorithms/Methods

| Algorithm | Function | Complexity | Status |
|-----------|----------|------------|--------|
| Complex arithmetic | `complex_add/mul/div/mag/arg` | O(1) | ✅ |
| Coordinate transforms | `mag_linear_to_db`, `rad_to_deg`, etc. | O(1) | ✅ |
| Polynomial evaluation (Horner) | `poly_evaluate_complex` | O(n) | ✅ |
| TF frequency evaluation | `tf_evaluate_freq` | O(m+n) | ✅ |
| Log frequency sweep | `freq_sweep_logspace` | O(N) | ✅ |
| Octave/decade sweeps | `freq_sweep_octave/decade` | O(N) | ✅ |
| Bode trace computation | `bode_trace_compute` | O(N·(m+n)) | ✅ |
| Asymptotic decomposition | `asymptotic_decompose` | O(n_factors) | ✅ |
| Segment construction | `asymptotic_build_segments` | O(n log n) | ✅ |
| Phase template | `asymptotic_phase_sweep` | O(N·n_factors) | ✅ |
| Bandwidth detection | `bode_find_bandwidth` | O(N) | ✅ |
| Resonance peak finding | `bode_find_resonance` | O(N) | ✅ |
| Crossover detection | `bode_find_crossovers` | O(N) | ✅ |
| Margin computation | `bode_compute_margins` | O(N) | ✅ |
| Roll-off analysis (regression) | `bode_analyze_rolloff` | O(N) | ✅ |
| Frequency interpolation | `bode_interpolate_mag/phase` | O(N) | ✅ |
| Vector margin computation | `bode_vector_margin` | O(N) | ✅ |
| Delay margin computation | `bode_delay_margin` | O(1) | ✅ |
| Robustness verification | `bode_check_robustness` | O(1) | ✅ |
| System template factories | `system_*` in `bode_systems.c` | O(1) each | ✅ |
| Design rule evaluation | `rule_*` functions | O(1) each | ✅ |
| Loop shape checking | `loop_shape_check_spec` | O(N) | ✅ |
| Performance aggregation | `bode_compute_performance` | O(4·N) | ✅ |
| Bode plot from template | `bode_plot_from_template` | O(N·order) | ✅ |

## L6: Canonical Systems

| System | Factory Function | Example | Status |
|--------|-----------------|---------|--------|
| First-Order System | `system_first_order` | — | ✅ |
| Second-Order System | `system_second_order` | — | ✅ |
| Type-1 Servo | `system_servo_type1` | — | ✅ |
| DC Motor | `system_dc_motor` | `example_dc_motor.c` | ✅ |
| Mass-Spring-Damper | `system_mass_spring_damper` | `example_mass_spring.c` | ✅ |
| RLC Low-Pass | `system_rlc_lowpass` | `example_rlc_circuit.c` | ✅ |
| RLC Band-Pass | `system_rlc_bandpass` | `example_rlc_circuit.c` | ✅ |
| Lead Compensator | `system_lead_compensator` | — | ✅ |
| Lag Compensator | `system_lag_compensator` | — | ✅ |
| FOPDT (Padé) | `system_fopdt_pade` | — | ✅ |

## L7: Applications

| Application | Keyword | File | Status |
|-------------|---------|------|--------|
| DC Motor Speed Control | DC motor | `example_dc_motor.c` | ✅ |
| RLC Filter Design | NASA (L7 keyword) | `example_rlc_circuit.c` | ✅ |
| Vehicle Suspension Analysis | Toyota (L7 keyword) | `example_mass_spring.c` | ✅ |

## L8: Advanced Topics

| Topic | Implementation | Status |
|-------|---------------|--------|
| Robustness specification verification | `bode_check_robustness` in `bode_stability.c` | ✅ |
| Vector margin (simultaneous GM+PM) | `bode_vector_margin` in `bode_stability.c` | ✅ |
| Bode integral bound computation | `rule_bode_integral_bound` in `bode_systems.c` | ✅ |
| Stability boundary tracing | `bode_stability_boundary` in `bode_stability.c` | ✅ |
| Robustness monotonicity (Lean) | `robustness_monotonic` in `bode_formalization.lean` | ✅ |

## L9: Research Frontiers

| Topic | Documentation | Status |
|-------|--------------|--------|
| Non-minimum-phase Bode analysis | `bode_stability_check` handles NMP flag | ⬜ Partial |
| Digital Bode (z-domain) | Documented in course-alignment.md | ⬜ Partial |
| Data-driven Bode from measurements | Not implemented | ⬜ Missing |
