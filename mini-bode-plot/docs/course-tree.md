# Course Tree — mini-bode-plot

## Prerequisites

This module depends on the following prior knowledge:

```
mini-control-mathematics (L0)
  ├── Complex numbers and complex plane
  ├── Logarithmic scales and dB conversion
  ├── Polynomial algebra (coefficient arrays)
  └── Trigonometry (atan2, phase unwrapping)

mini-system-modeling (L1)
  ├── Transfer function representation
  ├── Pole-zero structure
  └── System order and type concepts

mini-time-domain-analysis (L2)
  └── Time-response to frequency-response intuition
```

## Dependency Graph

```
mini-bode-plot
│
├── bode_core.h/c ─────── Complex arithmetic, TF Eval, Sweeps
│   └── requires: math.h (M_PI, sin, cos, atan2, log10, pow)
│
├── bode_asymptotic.h/c ─ Factor decomposition, Segments, Phase templates
│   └── requires: bode_core.h
│
├── bode_analysis.h/c ──── Bandwidth, Resonance, Crossover, Roll-off
│   └── requires: bode_core.h, bode_asymptotic.h
│
├── bode_stability.h/c ─── Stability criterion, Margins, Robustness
│   └── requires: bode_core.h, bode_analysis.h
│
├── bode_systems.h/c ───── Canonical systems, Design rules
│   └── requires: bode_core.h, bode_asymptotic.h, bode_analysis.h, bode_stability.h
│
└── bode_formalization.lean ──── Formal definitions and theorems
    └── requires: Lean 4 core (Nat, Int, List)
```

## Hierarchical Knowledge Flow

1. **Complex Numbers** → Transfer function evaluation
2. **TF Evaluation** → BodeTrace/BodePlot construction
3. **Bode Traces** → Asymptotic approximation
4. **Asymptotic + Exact** → Bandwidth, resonance detection
5. **Phase + Magnitude traces** → Stability margins
6. **Margins** → Stability criterion + Robustness
7. **System templates** → Examples + Design
8. **All structures** → Lean 4 formalization

## Postrequisites (modules that depend on this)

```
mini-frequency-compensation
mini-gain-phase-margin
mini-nyquist-criterion
mini-loop-shaping
mini-bandwidth-design
mini-robustness-freq
```

All frequency-domain modules build on Bode plot fundamentals.

## Test Dependencies

```
test_bode.c
  ├── bode_core.h    → Complex, TF, Sweep tests
  ├── bode_asymptotic.h → Asymptotic tests
  ├── bode_analysis.h   → Bandwidth, Resonance, Crossover tests
  ├── bode_stability.h  → Stability, Margin, Robustness tests
  └── bode_systems.h    → System template, Design rule tests
```
