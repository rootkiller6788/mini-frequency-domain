# Course Tree — mini-bandwidth-design

## Prerequisite Knowledge

This module builds upon the following prerequisite concepts:

```
mini-bandwidth-design
├── mini-control-mathematics (0)
│   ├── Complex variables (Laplace transform, jω-evaluation)
│   ├── Linear algebra (matrix inverse for RGA)
│   └── Numerical methods (bisection, Newton, integration)
├── mini-system-modeling (1)
│   ├── Transfer function models (poles, zeros, gain, delay)
│   ├── DC motor model
│   └── FOPDT process model
├── mini-time-domain-analysis (2)
│   ├── Settling time, rise time, overshoot
│   └── Second-order system response
├── mini-root-locus-method (3)
│   ├── Pole movement with gain
│   └── RHP pole/zero implications
├── mini-frequency-domain (4)
│   ├── Bode plot construction
│   ├── Gain and phase margins
│   └── Sensitivity and complementary sensitivity
└── mini-classical-compensator (5)
    ├── Lead compensator design
    ├── Lag compensator design
    └── PID controller structure
```

## Knowledge Dependency Graph (L1-L9 within module)

```
L1 Definitions
├── Bandwidth, crossover, phase/gain margin
├── Sensitivity, complementary sensitivity
├── BandwidthSpec, BandwidthResult types
└── CascadeConfig, PIDParams types
    │
    ▼
L2 Core Concepts
├── BW-performance trade-off
├── BW-robustness trade-off
├── Cascade bandwidth separation
└── Bandwidth budgeting
    │
    ▼
L3 Mathematical Structures
├── Complex frequency response evaluation
├── Polynomial algebra (Horner, multiply, add)
├── Rational TF (pole-zero-gain representation)
└── Logarithmic frequency scaling
    │
    ▼
L4 Fundamental Laws
├── Bode sensitivity integral (∫ ln|S| dω = 0)
├── Bode gain-phase relation
├── RHP zero bandwidth limitation (ω_B < z/2)
├── RHP pole bandwidth requirement (ω_B > 2p)
├── Time delay bandwidth limit (ω_B·τ < π/3)
└── Waterbed effect (Poisson integral constraint)
    │
    ▼
L5 Computational Methods
├── Bisection bandwidth search
├── Newton bandwidth search
├── Crossover frequency search
├── Ms/Mt peak grid search
├── Lead compensator optimization
├── IMC bandwidth design
├── PID tuning (lambda, SIMC, AMIGO)
├── RGA computation and pairing
├── Cascade geometric allocation
├── Bandwidth budget allocation
├── Grid search optimization
└── Iterative refinement
    │
    ▼
L6 Canonical Systems
├── DC servo motor bandwidth design
├── Second-order plant bandwidth design
├── FOPDT process bandwidth design
└── Cascade control design
    │
    ▼
L7 Applications
├── Servo motor bandwidth (lead vs PID)
├── Cascade bandwidth allocation (3 ratios)
└── Waterbed trade-off analysis
    │
    ▼
L8 Advanced Topics
├── H∞ mixed-sensitivity (simplified LSDP)
└── Robust BW optimization (μ-synthesis lite)
    │
    ▼
L9 Research Frontiers (PARTIAL)
├── Sampled-data bandwidth design (documented)
├── Learning-based bandwidth tuning (documented)
└── Safety-critical BW adaptation (documented)
```

## Downstream Modules (that depend on this module)

This module provides bandwidth design capabilities to:
- `mini-loop-shaping` — Loop transfer function design with BW constraints
- `mini-gain-phase-margin` — Margin analysis for bandwidth verification
- `mini-robustness-freq` — Robust stability under BW constraints
- `mini-nichols-chart` — Nichols-based bandwidth optimization
- `mini-frequency-compensation` — Compensator design for bandwidth
