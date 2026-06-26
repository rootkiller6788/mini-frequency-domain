# Course Tree — mini-robustness-freq

## Prerequisites Dependencies

```
                    ┌─────────────────────────────────┐
                    │  mini-robustness-freq           │
                    │  Frequency Domain Robustness     │
                    └──────────────┬──────────────────┘
                                   │
            ┌──────────────────────┼──────────────────────┐
            │                      │                      │
            ▼                      ▼                      ▼
   ┌────────────────┐   ┌─────────────────┐   ┌──────────────────┐
   │ mini-nyquist-  │   │ mini-gain-phase-│   │ mini-loop-       │
   │ criterion      │   │ margin          │   │ shaping          │
   └───────┬────────┘   └────────┬────────┘   └────────┬─────────┘
           │                     │                      │
           └─────────────────────┼──────────────────────┘
                                 │
                                 ▼
                    ┌─────────────────────────┐
                    │ mini-bode-plot          │
                    │ Frequency response data  │
                    └────────────┬────────────┘
                                 │
                                 ▼
                    ┌─────────────────────────┐
                    │ 1. mini-system-modeling │
                    │ Transfer functions       │
                    └────────────┬────────────┘
                                 │
                                 ▼
                    ┌─────────────────────────┐
                    │ 0. mini-control-        │
                    │    mathematics          │
                    │ Complex analysis,       │
                    │ Linear algebra          │
                    └─────────────────────────┘
```

## Downward Dependencies (What depends on this module)

```
   ┌──────────────────────────────────────┐
   │  mini-robustness-freq               │
   └──────────────────┬───────────────────┘
                      │
        ┌─────────────┼─────────────┐
        ▼             ▼             ▼
   ┌─────────┐  ┌──────────┐  ┌──────────┐
   │ 5. mini-│  │ 6. mini- │  │ 10. mini-│
   │ classical│  │ state-   │  │ automation│
   │ compens.│  │ space    │  │ app sys   │
   └─────────┘  └──────────┘  └──────────┘
   (Robustness  (H∞ state-    (Real-world
    in design)   space synth)   applications)
```

## Internal Knowledge Dependencies

```
L1: Definitions ──────────────► L2: Core Concepts
                                      │
                                      ▼
L3: Math Structures ◄────────── L4: Fundamental Laws
        │                              │
        └──────────┬───────────────────┘
                   ▼
            L5: Computational Methods
                   │
                   ▼
            L6: Canonical Systems ──► L7: Applications
                   │                       │
                   └───────────┬───────────┘
                               ▼
                        L8: Advanced Topics
                               │
                               ▼
                        L9: Research Frontiers
```

## Topic Dependency Graph

1. **Complex Numbers** → Frequency Response → Margins → Robustness Conditions
2. **Transfer Functions** → L(s) = G(s)K(s) → S(s), T(s) → S+T=1 → Bode Integral
3. **Singular Values** → H∞ Norm → μ Analysis → Structured Robust Stability
4. **Uncertainty Description** → Robust Stability Condition → Mixed Sensitivity → Loop Shaping
5. **Small-Gain** → μ Upper Bound → D-K Iteration → μ-Synthesis

## Learning Path

1. Start with **L1**: Understand GM, PM, VM, DM definitions
2. Move to **L2**: S+T=1, waterbed effect trade-offs
3. Study **L3**: Complex frequency response, singular values
4. Master **L4**: Bode integral, Nyquist, Small-gain
5. Apply **L5**: Compute margins, H∞ norm, μ bounds
6. Practice **L6**: Benchmark systems (double integrator, DC motor, Boeing 747)
7. Explore **L7**: Aerospace and industrial applications
8. Advance to **L8**: μ-analysis, LSDP, ν-gap
9. Survey **L9**: Research frontiers in robust control
