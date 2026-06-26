# Knowledge Graph — mini-nichols-chart

## L1: Definitions — COMPLETE

### Core Data Types
- **NicholsPoint**: Open-loop mag (dB), phase (deg), omega, closed-loop mag/phase
- **NicholsGrid**: Uniform rectangular grid on (phase, mag) plane
- **NicholsChart**: Grid + M-circle levels + N-circle levels
- **MCircle**: m_db, m_linear, center_x, radius, is_degenerate
- **NCircle**: phase_deg, n_value, center_x, center_y, radius, is_degenerate
- **NicholsTrace**: Array of NicholsPoints representing frequency sweep
- **NicholsMargins**: Gain margin, phase margin, crossover frequencies
- **NicholsPerformance**: Resonance peak, bandwidth, DC gain, steady error, etc.
- **NicholsDesignSpec**: Low/high freq gain bounds, margin mins, resonance max

### Coordinate Definitions
- dB conversion: `dB = 20*log10(|L|)`, inverse: `|L| = 10^(dB/20)`
- Phase normalization: wrap to [-360°, 0°]
- Closed-loop: `T = L/(1+L)`
- Closed-loop magnitude: `|T|_dB = 20*log10(|L/(1+L)|)`
- Closed-loop phase: `∠T_deg = atan2(Im(T), Re(T))*180/π`

### M-Circle Definition
- Locus of open-loop L such that `|L/(1+L)| = M`
- M_db convention: +6dB = 2x, -6dB = 0.5x in linear scale

### N-Circle Definition
- Locus of open-loop L such that `∠(L/(1+L)) = α`
- N = tan(α)

### Performance Metrics
- Resonance peak Mr, resonance frequency ωr
- -3dB bandwidth ωb
- Gain crossover ωc, phase crossover ωpc
- Vector margin VM = min|1+L|
- System type (number of integrators)

---

## L2: Core Concepts — COMPLETE

### Open-Loop to Closed-Loop Mapping
- High gain (|L|≫1): |T|≈1 (0dB) → good tracking
- Low gain (|L|≪1): |T|≈|L| → good noise rejection
- Critical region near (-180°, 0dB) → dangerous amplification

### Resonance Peak and Overshoot
- Mr magnitude correlates with step response overshoot
- Second-order: Mr = 1/(2ζ√(1-ζ²)) for ζ < 0.707
- Empirical: Mp% ≈ 100·exp(-πζ/√(1-ζ²))

### Design Specification Regions
- Low-frequency: high open-loop gain for tracking
- Mid-frequency: shaped near crossover for stability
- High-frequency: low open-loop gain for noise rejection

### Amplification / Attenuation Classification
- M > 0 dB: amplification region (|T| > 1)
- M = 0 dB: unity boundary
- M < 0 dB: attenuation region (|T| < 1)

### Damping Adequacy
- PM > 30°, GM > 6dB = adequately damped
- Resonance peak Mr < 3 dB = reasonably damped

---

## L3: Mathematical Structures — COMPLETE

### Complex Mapping (Cayley Transform)
- f(L) = L/(1+L) maps Re(L) > -1/2 to |T| < 1
- Möbius transformation family
- Conformal (angle-preserving) in the complex plane

### Circle Geometry
- M-circles: coaxial family, centers on real axis, limit points 0 and -1
- N-circles: coaxial family passing through (0,0) and (-1,0)
- Orthogonality: M-circles and N-circles are orthogonal (conformal grid)
- Apollonian circle families

### Logarithmic Coordinates
- dB scale: logarithmic compression of magnitude
- Linear phase axis: uniform angular coordinate
- Bilinear interpolation on rectangular grid

### Möbius Transform Properties
- Maps circles/lines to circles/lines
- Preserves cross-ratio
- Group property: composition of two such transforms is also one

---

## L4: Fundamental Laws — COMPLETE

### M-Circle Theorem
- Derivation: |L/(1+L)| = M → (m²-1)(x²+y²) + 2m²x + m² = 0
- For M≠1: center = (-M²/(M²-1), 0), radius = |M/(M²-1)|
- For M=1: x = -1/2 (degenerate vertical line)

### N-Circle Theorem
- Derivation: ∠(L/(1+L)) = α → N(x²+x+y²) = y
- For N≠0: center = (-1/2, 1/(2N)), radius = (1/2)√(1+1/N²)
- For N=0: degenerate to points (0,0) and (-1,0)

### Nyquist Criterion on Nichols Chart
- GM = -|L(jωpc)|_dB at ∠L = -180°
- PM = 180° + ∠L(jωgc) at |L| = 0dB
- System stable iff GM > 0 and PM > 0

### Resonance Peak & Damping
- Mr = 1/(2ζ√(1-ζ²)) for 2nd-order, ζ < 0.707
- PM from Mr: inverse relationship via ζ

### Cayley Transform Limit
- The Nichols chart critical point (-180°, 0dB) corresponds to L = -1
- As L → -1, |T| → ∞ (instability)

---

## L5: Computational Methods — COMPLETE

### Chart Generation
1. **Grid computation**: For each (phase_i, mag_j), compute |T|_dB
2. **Bilinear interpolation**: O(1) lookup from grid
3. **Horizontal profile**: |T| vs phase at constant open-loop gain
4. **Vertical profile**: |T| vs magnitude at constant open-loop phase

### M-Circle Computation
5. **M-circle parameters**: m_linear = 10^(m_db/20), center, radius
6. **M-circle trace**: Sweep phase, compute |L| from M-circle equation
7. **Resonance peak**: Scan |T| over frequency sweep, find maximum
8. **Overshoot estimation**: From Mr to Mp% via 2nd-order model

### N-Circle Computation
9. **N-circle parameters**: N = tan(α), center, radius
10. **N-circle trace**: Sweep phase, compute |L| from N-circle equation
11. **Phase crossover**: Find ω where ∠T = target phase

### Frequency Analysis
12. **TF evaluation**: Horner's method, O(m+n) per frequency
13. **Logarithmic sweep**: ω_k = ω_min·10^(kΔ/(n-1))
14. **Nichols trace**: Build trace from TF over frequency sweep
15. **Margin computation**: Interpolate gain/phase crossovers
16. **Bandwidth detection**: Find -3dB point from |T| response

### Performance
17. **System type**: Slope analysis at low frequencies
18. **Vector margin**: min_ω |1+L(jω)|
19. **Specification checking**: Verify against design bounds

---

## L6: Canonical Systems — COMPLETE

### DC Motor (example_dc_motor.c)
- Transfer function: L(s) = K_m / ((τ_e s+1)(τ_m s+1))
- Time constants: electrical τ_e, mechanical τ_m
- Analysis: DC gain, bandwidth, resonance, margins
- Application: Servo actuators (Bass), robotic joints (Toyota)

### Position Servomechanism (example_servo.c)
- Transfer function: L(s) = K / (s(τs+1))
- Type 1 system (one integrator, zero position error)
- Gain sweep from K=0.5 to K=20.0
- Optimal: K≈2 gives PM≈65°, ω≈14 rad/s, Mp≈5%
- Application: CNC positioning, radar tracking (Boeing 747, Apollo-era NASA)

### FOPDT Process (example_process_control.c)
- Transfer function: L(s) = K e^(-θs) / (τs+1)
- Dead time via Pade approximation: e^(-θs) ≈ (1-θs/2)/(1+θs/2)
- Effect of θ on stability margins
- Application: Chemical processes, refineries (ISO)

---

## L7: Applications — PARTIAL+ (3 of 5)

### Implemented in examples:
1. **DC Motor Servo** (Bass) — DC motor control, actuator analysis
2. **Position Servo** (Toyota, Boeing 747) — CNC and aerospace positioning
3. **Process Control** (ISO, supplier chain) — FOPDT dead time analysis

### Documented but not fully implemented:
4. **Aircraft Pitch Control** — Boeing 747 pitch axis Nichols analysis
5. **Power Electronics** — DC-DC converter control loop on Nichols chart

---

## L8: Advanced Topics — PARTIAL

### Documented:
1. **MIMO Nichols Chart** — Multi-loop Nichols analysis for MIMO systems
2. **QFT Templates** — Quantitative Feedback Theory template generation on Nichols plane

---

## L9: Research Frontiers — PARTIAL

### Documented:
1. **Digital Nichols Chart** — Sampled-data and discrete-time Nichols charts
2. **Optimization on Nichols Plane** — H∞ loop shaping as Nichols contour optimization