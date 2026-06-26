# mini-loop-shaping — Loop Shaping Design in Frequency Domain

Loop shaping is the art of designing the loop transfer function  
L(s) = G(s)C(s) to meet performance and robustness specifications
by shaping its frequency response |L(jω)|.

## Module Status: COMPLETE

- **L1-L6**: Complete
- **L7**: Partial+ (3 applications: DC motor, flexible beam, sensitivity analysis)
- **L8**: Partial (Youla parameterization, LTR, gap metric, H∞ loop shaping)
- **L9**: Partial (documented, not fully implemented)

## Line Count Compliance

| Category | Lines |
|----------|-------|
| include/ (5 headers) | 772 |
| src/ (9 C files) | 2345 |
| **Total C+H** | **3117** ✅ (≥3000) |
| src/ (1 Lean file) | 143 |
| tests/ | ~150 |
| examples/ (3 files) | ~200 |

## Core Definitions (L1)

| Term | Definition |
|------|-----------|
| Loop transfer | L(s) = G(s)C(s) |
| Sensitivity | S(s) = 1/(1+L(s)) |
| Complementary sensitivity | T(s) = L(s)/(1+L(s)) |
| Gain crossover | ω_c where \|L(jω_c)\| = 1 |
| Phase margin | φ_m = π + ∠L(jω_c) |
| Bandwidth | ω_B where \|T(jω_B)\| = 1/√2 |
| Sensitivity peak | M_s = max_ω \|S(jω)\| |
| Gang of Four | S, T, SG, KS |

## Core Theorems (L4)

1. **Sensitivity identity**: S(s) + T(s) = 1
2. **Bode sensitivity integral**: ∫₀^∞ ln\|S(jω)\| dω = π·Σ Re(p_i)
3. **Poisson integral (RHP zero)**: Ms ≥ \|B_p^{-1}(z)\|
4. **Bode gain-phase relation**: φ(ω) ≈ (π/2)·d(log\|G\|)/d(log ω)

## Core Algorithms (L5)

- Lead compensator design: α = (1-sin φ_max)/(1+sin φ_max)
- Lag compensator design: β = low-freq boost
- Mixed lead-lag design
- Loop shape quality scoring (8 metrics, weighted)
- Iterative loop shaping refinement

## Canonical Problems (L6)

1. DC motor speed control (Type-1 plant with lag)
2. Flexible beam vibration control (non-minimum phase zeros)
3. Sensitivity/waterbed trade-off visualization

## Nine-School Course Mapping

| School | Course | Topics Covered |
|--------|--------|---------------|
| MIT | 6.302 | Loop shaping philosophy |
| Stanford | ENGR105 | Frequency-domain design |
| Berkeley | ME132 | Lead/lag compensators |
| Caltech | CDS 110 | Loop shape requirements |
| ETH | 151-0591/151-0563 | Mixed sensitivity, H∞ |
| Cambridge | 3F2/4F2 | Classical loop shaping, Bode integral |
| Georgia Tech | AE 6530 | Frequency-domain GNC |
| Purdue | ME 575 | Industrial loop shaping |
| Tsinghua | 自动控制原理 | 频域校正设计 |

## File Structure

```
mini-loop-shaping/
├── Makefile
├── README.md
├── include/
│   ├── loop_shape_spec.h         # Specs, quality metrics
│   ├── loop_transfer.h           # TF, polynomials, lead/lag
│   ├── sensitivity_analysis.h    # S, T, Bode integral, Poisson
│   ├── loop_shape_design.h       # Design procedure
│   └── loop_shape_advanced.h     # Youla, LTR, gap metric
├── src/
│   ├── loop_shape_spec.c         # Spec implementation (681 lines)
│   ├── loop_transfer.c           # Polynomial operations (238 lines)
│   ├── transfer_function.c       # TF construction/algebra (356 lines)
│   ├── compensator_design.c      # Lead/lag design (193 lines)
│   ├── sensitivity_analysis.c    # S/T computation (173 lines)
│   ├── bode_integral.c           # Bode/Poisson integrals (128 lines)
│   ├── loop_shape_design.c       # Design procedure (210 lines)
│   ├── loop_shape_advanced.c     # Advanced methods (194 lines)
│   ├── loop_shape_utils.c        # Utilities (129 lines)
│   └── loop_shape.lean           # Lean 4 formalization (143 lines)
├── tests/
│   └── test_loop_shaping.c       # 11 test cases
├── examples/
│   ├── example_dc_motor.c
│   ├── example_flexible_beam.c
│   └── example_sensitivity.c
└── docs/
    ├── knowledge-graph.md
    ├── coverage-report.md
    ├── gap-report.md
    ├── course-alignment.md
    └── course-tree.md
```

## Build & Test

```bash
make          # compile all
make test     # run test suite
make examples # build and run examples
make clean    # remove build artifacts
```
