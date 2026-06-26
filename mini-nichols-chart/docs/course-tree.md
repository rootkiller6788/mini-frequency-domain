# Course Tree — mini-nichols-chart

## Prerequisites (must know before)

### From mini-control-mathematics (0)
- Complex numbers, complex arithmetic
- Logarithms, decibel scale
- Trigonometry (phase angles)

### From mini-system-modeling (1)
- Transfer function concept
- Frequency response G(jω)
- Pole/zero analysis

### From mini-time-domain-analysis (2)
- Step response, overshoot, settling time
- Relationship between frequency and time domain

### From mini-root-locus-method (3)
- Closed-loop poles from open-loop gain
- Stability as function of gain

### From mini-frequency-domain (4)
- Bode plot (magnitude and phase)
- Nyquist criterion
- Gain and phase margins

## This Module

### mini-nichols-chart
- Nichols chart definition and construction
- M-circles (constant closed-loop magnitude)
- N-circles (constant closed-loop phase)
- Complex mapping L → L/(1+L)
- Frequency response on Nichols plane
- Performance metrics from Nichols chart
- Design specifications and verification

## What Depends on This

### mini-classical-compensator (5)
- Lead/lag design on Nichols chart
- Gain adjustment for stability margins
- Compensator verification

### mini-loop-shaping (4 sub-module)
- H∞ loop shaping on Nichols plane
- Frequency-domain design optimization

## Dependency Graph

```
[0] Control Math ──┐
[1] Sys Modeling ──┤
[2] Time Domain ───┤
[3] Root Locus ────┤
[4] Freq Domain ───┼──→ [Nichols Chart] ──→ [5] Classical Compensator
                   │                        ──→ [10] Application Systems
Bode/Nyquist ──────┘
```

## Knowledge Dependencies

| Knowledge | Prerequisite Modules |
|-----------|---------------------|
| Complex mapping L→T | 0 (complex numbers), 1 (transfer functions) |
| M-circle equation | 0 (algebra), 4 (Bode magnitude) |
| N-circle equation | 0 (trigonometry), 4 (Bode phase) |
| Stability margins | 4 (Nyquist, gain/phase margin) |
| Performance metrics | 2 (step response), 4 (bandwidth) |
| Design on Nichols | 5 (compensator structure) |