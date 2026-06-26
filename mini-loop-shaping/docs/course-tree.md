# Course Dependency Tree — mini-loop-shaping

## Prerequisites

### From mini-control-mathematics:
- Complex numbers, Laplace transform
- Transfer function algebra
- Frequency response basics

### From mini-system-modeling:
- LTI system models
- Transfer function derivation from ODE
- DC motor, flexible structure models

### From mini-frequency-domain (siblings):
- mini-bode-plot: Bode magnitude/phase plots
- mini-nyquist-criterion: Stability from Nyquist
- mini-gain-phase-margin: Margins computation
- mini-robustness-freq: Mixed sensitivity, LSDP

## What This Module Provides

### Direct dependencies satisfied:
- mini-classical-compensator: Lead/lag design foundations
- mini-state-space-theory: LTR (loop transfer recovery)
- mini-automation-application-systems: DC motor, flexible beam control

### Knowledge flow:
```
mini-control-mathematics
    |
    v
mini-system-modeling
    |
    v
mini-frequency-domain/
    ├── mini-bode-plot
    ├── mini-nyquist-criterion
    ├── mini-gain-phase-margin
    ├── mini-loop-shaping  <-- YOU ARE HERE
    │     |
    │     v
    ├── mini-classical-compensator
    ├── mini-state-space-theory (LTR)
    └── mini-automation-application-systems
```

## Learning Path

1. Understand L(s), S(s), T(s) definitions (L1)
2. Grasp loop shaping philosophy (L2)
3. Learn compensator design (L5)
4. Apply Bode integral constraints (L4)
5. Practice with canonical examples (L6)
6. Explore advanced topics (L8)
7. Review research frontiers (L9)
