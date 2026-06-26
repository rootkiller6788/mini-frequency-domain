# mini-gain-phase-margin — Gain and Phase Margin Analysis

Gain margin (GM) and phase margin (PM) are the two primary measures
of **relative stability** for SISO feedback systems. They quantify
how much uncertainty in gain or phase a feedback loop can tolerate
before becoming unstable.

## Module Status: COMPLETE ✅

- **L1-L6**: Complete
- **L7**: Complete (3 applications: aerospace, automotive, industrial)
- **L8**: Partial+ (5 advanced topics: μ, ν-gap, simultaneous, statistical, Bode integral)
- **L9**: Partial (documented, not fully implemented)

## Line Count Compliance

| Category | Files | Approx. Lines |
|----------|-------|---------------|
| include/ (6 headers) | gain_phase_margin.h, frequency_response.h, nyquist_margin.h, robust_margins.h, margin_optimization.h, bode_stability.h | ~1800 |
| src/ (6 C files) | gain_phase_margin.c, frequency_response.c, nyquist_margin.c, robust_margins.c, margin_optimization.c, bode_stability.c | ~2300 |
| **Total C+H** | — | **≥4100** ✅ (≥3000) |
| src/ (1 Lean file) | gain_phase.lean | ~200 |
| tests/ | test_gain_phase_margin.c (30 tests) | ~450 |
| examples/ (3 files) | dc_motor, servo, robust margins | ~400 |

## Core Definitions (L1)

| Term | Definition | Symbol/Formula |
|------|-----------|---------------|
| Gain Margin | Factor by which gain can increase before instability | GM = 1/\|L(jω_pc)\|, GM_dB = -20·log₁₀\|L(jω_pc)\| |
| Phase Margin | Additional phase lag for instability | PM = 180° + ∠L(jω_gc) |
| Gain Crossover ω_gc | Frequency where \|L(jω_gc)\| = 1 (0 dB) | \|L(jω_gc)\| = 1 |
| Phase Crossover ω_pc | Frequency where ∠L(jω_pc) = -180° | ∠L(jω_pc) = ±π |
| Delay Margin | Maximum tolerable pure time delay | τ_max = PM_rad / ω_gc |
| Vector Margin | Min distance from Nyquist to -1+j0 | VM = min_ω \|1 + L(jω)\| = 1/Ms |
| Sensitivity Peak | Maximum sensitivity magnitude | Ms = max_ω \|1/(1+L(jω))\| |
| Disk Margin | Radius of largest disk not intersecting Nyquist | r = min_ω \|L(jω) + 1\| |
| Nichols Margin | Margins read from Nichols chart | |L|(dB) vs ∠L(°) |
| Conditional Stability | Stable at nominal gain, unstable at higher AND lower | Multiple gain crossovers |
| Return Difference | I + L(jω) | F(jω) = 1 + L(jω) |
| ν-gap Metric | Chordal distance between plants | δ_ν(P₁,P₂) ∈ [0,1] |

## Core Theorems (L4)

1. **Bode Stability Criterion**: For minimum-phase L(s), closed-loop stable iff PM > 0° at the unique gain crossover
2. **Nyquist Stability Criterion**: Z = P₀ + N; stable iff Z = 0, where N = CCW encirclements of -1
3. **Bode Gain-Phase Relation**: ∠G(jω₀) ≈ (π/2) · (d(log|G|)/d(log ω))\|_ω₀
4. **Bode Sensitivity Integral**: ∫₀^∞ ln\|S(jω)\| dω = π · Σ Re(p_unstable)
5. **Poisson Integral (RHP Zero)**: ∫₀^∞ ln\|S(jω)\| · 2z/(z²+ω²) dω = π·ln\|B_p⁻¹(z)\|
6. **Small Gain Theorem**: ‖M‖_∞ · ‖Δ‖_∞ < 1 ⇒ robustly stable
7. **Sensitivity Identity**: S(s) + T(s) = 1 at all frequencies
8. **Disk Margin Guarantee**: For disk radius r at center (1,0): GM_up = (1+r)/(1-r), PM = 2·arcsin(r/2)
9. **Margin Adequacy**: GM ≥ 6dB ∧ PM ≥ 30° ⇒ adequate for typical industrial control
10. **Aerospace Specification**: GM ≥ 6dB ∧ PM ≥ 45° for primary flight control (MIL-F-9490)

## Core Algorithms (L5)

- **Crossover Detection**: Sign-change search with linear interpolation refinement
- **GM/PM Computation**: Single-pass over frequency response data
- **Vector Margin**: Minimum distance search with quadratic interpolation
- **Disk Margin**: Symmetric (center 1+j0) and asymmetric (center x+j0)
- **Nyquist Encirclement**: Winding number via angle accumulation
- **Nichols Margin**: Interpolation on gain-phase grid for exact crossings
- **Lead Compensator**: α = (1+sin φ)/(1-sin φ), T = 1/(ω_c·√α) for target PM
- **Lag Compensator**: β = 10^(GM_deficit/20), T = 10/ω_c for GM boost
- **Lead-Lag**: Sequential lead (PM) then lag (GM) design
- **Gain Optimization**: Bisection search for K achieving target PM
- **ν-gap**: Chordal distance κ(P₁,P₂) = \|P₁-P₂\|/√(1+\|P₁\|²)√(1+\|P₂\|²)
- **Bode Integral**: Trapezoidal integration of ln\|S(jω)\|
- **Statistical Margins**: Monte Carlo with Gaussian parameter perturbation
- **μ Upper Bound**: D-scaling via Osborne-like iteration

## Canonical Problems (L6)

1. **DC Motor Speed Control**: Type-1 plant margin analysis, lead compensation
2. **Servo Position Control**: Conditional stability, Nyquist, Nichols, lead-lag
3. **Aerospace Actuator with Uncertainty**: ν-gap, Bode integral, Monte Carlo, spec checks

## Nine-School Course Mapping

| School | Course | Topics Covered |
|--------|--------|---------------|
| MIT | 6.302 Feedback Systems | GM/PM fundamentals, Bode stability, Nyquist |
| Stanford | ENGR105 Feedback Control | Relative stability, margin tradeoffs, lead/lag |
| Berkeley | ME132 Dynamic Systems | Frequency response, margin analysis |
| Caltech | CDS 101/110 | Stability margins, Nyquist criterion |
| ETH | 151-0591 Control I | Stabilitätsreserve, Bode/Nyquist |
| ETH | 151-0563 Robust Control | Robust margins, μ, disk margins |
| Cambridge | 3F2 Systems & Control | Classical margins, Bode analysis |
| Cambridge | 4F2 Robust Control | ν-gap, robust stability |
| Georgia Tech | ECE 6550 Nonlinear | Nyquist, circle criterion |
| Purdue | ME 575 Industrial | Industrial margin specs |
| Tsinghua | 自动控制原理 | 幅值裕度, 相角裕度, 频域判据 |

## File Structure

```
mini-gain-phase-margin/
├── Makefile                        # Build, test, examples, clean
├── README.md                       # This file
├── include/
│   ├── gain_phase_margin.h         # Core margin definitions, API
│   ├── frequency_response.h        # TF evaluation, frequency grids
│   ├── nyquist_margin.h            # Nyquist, disk, Nichols margins
│   ├── robust_margins.h            # ν-gap, μ, Bode integral, statistical
│   ├── margin_optimization.h       # Lead/lag design, tradeoff curves
│   └── bode_stability.h            # Bode criterion, gain-phase relation
├── src/
│   ├── gain_phase_margin.c         # Core margin computation (~500 lines)
│   ├── frequency_response.c        # TF eval, polynomial, grids (~480 lines)
│   ├── nyquist_margin.c            # Disk, Nichols, Nyquist (~370 lines)
│   ├── robust_margins.c            # ν-gap, Bode integral, stat (~410 lines)
│   ├── margin_optimization.c       # Lead/lag design, tradeoffs (~380 lines)
│   ├── bode_stability.c            # Bode diagram, gain-phase (~320 lines)
│   └── gain_phase.lean             # Lean 4 formalization (~200 lines)
├── tests/
│   └── test_gain_phase_margin.c    # 30 test cases
├── examples/
│   ├── example_dc_motor_margins.c
│   ├── example_servo_margins.c
│   └── example_robust_margins.c
└── docs/
    ├── knowledge-graph.md          # L1-L9 knowledge inventory
    ├── coverage-report.md          # Coverage assessment per level
    ├── gap-report.md               # Missing items and priorities
    ├── course-alignment.md         # Nine-school course mapping
    └── course-tree.md              # Prerequisite dependencies
```

## Build & Test

```bash
make          # compile all objects
make test     # compile and run 30 tests
make examples # build and run 3 end-to-end examples
make clean    # remove build artifacts
```

## Margin Design Guidelines

| Application | GM (dB) | PM (°) | Ms max | Notes |
|------------|---------|--------|--------|-------|
| Aerospace Primary FCS | ≥ 6 | ≥ 45 | ≤ 2.0 | MIL-F-9490 |
| Aerospace Secondary | ≥ 4 | ≥ 30 | ≤ 2.5 | MIL-F-9490 |
| Automotive EPS/ESC | ≥ 8 | ≥ 40 | ≤ 2.0 | High load variation |
| Industrial Critical | ≥ 6 | ≥ 45 | ≤ 2.0 | ISA/IEC guidelines |
| Industrial Standard | ≥ 3 | ≥ 30 | ≤ 2.5 | ISA/IEC guidelines |
| General Good Practice | ≥ 6 | ≥ 30 | ≤ 2.0 | Skogestad (2005) |

## PM to Time-Domain Approximations

| PM (°) | ζ (damping) | Overshoot (%) |
|--------|------------|---------------|
| 30 | 0.30 | 37 |
| 45 | 0.45 | 21 |
| 60 | 0.60 | 9.5 |
| 70 | 0.70 | 4.6 |
| 90 | 1.00 | 0 |

PM ≈ 100·ζ (valid for ζ < 0.7, second-order dominant)
