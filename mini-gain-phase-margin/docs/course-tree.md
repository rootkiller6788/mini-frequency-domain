# Course Tree — mini-gain-phase-margin

## Prerequisites (Knowledge Dependencies)

```
mini-control-mathematics (L1-L3 foundation)
  ├── Complex variables, Laplace transform
  ├── Polynomial algebra
  └── Logarithmic/deciBel scaling
        ↓
mini-system-modeling (L1 TF construction)
  ├── Transfer functions, pole-zero representation
  ├── Block diagram algebra
  └── Feedback interconnection
        ↓
mini-frequency-domain / mini-bode-plot (L3-L5 frequency response)
  ├── Frequency response evaluation G(jω)
  ├── Bode magnitude and phase
  └── Asymptotic approximations
        ↓
mini-frequency-domain / mini-nyquist-criterion (L4 Nyquist theory)
  ├── Nyquist contour and mapping
  ├── Argument principle
  └── Encirclement counting
        ↓
★ mini-gain-phase-margin ← THIS MODULE
  ├── Gain margin from phase crossover
  ├── Phase margin from gain crossover
  ├── Delay margin, vector margin
  ├── Disk margins (symmetric/asymmetric)
  ├── Nichols chart margins
  ├── Bode stability criterion
  ├── Gain-phase relation
  ├── Lead/lag design for margins
  ├── Robust margins (μ, ν-gap, statistical)
  └── Application margin specifications
```

## Downstream Dependencies

```
★ mini-gain-phase-margin
        ↓
mini-classical-compensator (L5 compensator design)
  ├── Lead/lag/lead-lag for margin targets
  ├── PID tuning via margins
  └── Loop shaping for robustness
        ↓
mini-loop-shaping (L5 advanced loop design)
  ├── H∞ loop shaping
  ├── Mixed sensitivity design
  └── Quantitative feedback theory (QFT)
        ↓
mini-robustness-freq (L7-L8 robust control)
  ├── μ-synthesis
  ├── Structured uncertainty modeling
  └── Robust performance verification
```

## Knowledge Level Dependencies Within Module

```
L1 (Definitions)
├── GM, PM structures → L2-L5 all margin computation
├── FrequencyResponse → L5 evaluation
├── TransferFunction → L5 all algorithms
└── MarginQuality enum → L2 classification
    ↓
L2 (Core Concepts)
├── Relative stability → L4 Bode/Nyquist criteria
├── Tradeoff curves → L5 margin optimization
└── Conditional stability → L4 detection
    ↓
L3 (Math Structures)
├── Complex arithmetic → L5 freq response evaluation
├── Polynomial algebra → L5 TF manipulation
└── Log scaling → L5 Bode diagrams
    ↓
L4 (Fundamental Laws)
├── Bode criterion → L5 stability assessment
├── Nyquist criterion → L5 encirclement counting
├── Bode integral → L8 integral constraints
└── Small gain → L8 robust stability
    ↓
L5 (Algorithms)
├── Crossover detection → L4 margin computation
├── Lead/lag design → L6 compensator design
├── Disk margin → L8 robust analysis
└── Statistical → L8 probabilistic margins
    ↓
L6 (Canonical Systems)
├── DC motor → L7 industrial applications
├── Servo → L7 aerospace applications
└── Flexible transmission → L8 robust analysis
    ↓
L7-L9 (Applications → Research)
└── Application specs → Research frontiers
```

## Cross-Module Knowledge Flow

```
mini-control-mathematics
    │
    ├→ mini-system-modeling
    │       │
    │       ├→ mini-time-domain-analysis
    │       │       │
    │       │       └→ mini-root-locus-method
    │       │
    │       └→ mini-frequency-domain
    │               │
    │               ├→ mini-bode-plot
    │               ├→ mini-nyquist-criterion
    │               ├→ ★ mini-gain-phase-margin ★
    │               ├→ mini-nichols-chart
    │               ├→ mini-loop-shaping
    │               ├→ mini-bandwidth-design
    │               ├→ mini-robustness-freq
    │               └→ mini-frequency-compensation
    │
    └→ mini-classical-compensator
            │
            └→ (uses all frequency-domain modules)
```

## Required Mathematical Background

| Topic | Used In | Level |
|-------|---------|-------|
| Complex numbers (C) | Frequency response evaluation | L3 |
| Euler's formula (e^{jω}) | Phase/delay computation | L3 |
| Logarithms (log₁₀) | dB conversion, Bode plots | L3 |
| Polynomial algebra | Transfer function operations | L3 |
| Trigonometric functions | Phase margin, disk margin | L3 |
| Numerical integration | Bode integral, Poisson integral | L5 |
| Root-finding (bisection) | Gain optimization, crossover refinement | L5 |
| Conformal mapping | Nyquist criterion, inverse Nyquist | L3-L4 |
| Singular value decomposition | μ analysis, return difference | L8 |
| Probability/statistics | Monte Carlo margins | L8 |
| Optimization (D-scaling) | μ upper bound | L8 |
