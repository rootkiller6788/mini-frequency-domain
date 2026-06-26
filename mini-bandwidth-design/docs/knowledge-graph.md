# Knowledge Graph — mini-bandwidth-design

## L1: Definitions — COMPLETE

| Term | Definition | Code Location |
|------|-----------|---------------|
| Bandwidth ω_B | Frequency where |T(jω_B)| = |T(0)|/√2 | `bandwidth_spec.h:69` |
| Crossover frequency ω_c | Frequency where |L(jω_c)| = 1 | `bandwidth_loop.h:95` |
| Phase margin φ_m | 180° + ∠L(jω_c) | `bandwidth_loop.h:99` |
| Gain margin GM | -20·log₁₀(|L(jω_pc)|) | `bandwidth_loop.h:105` |
| Sensitivity S(s) | 1/(1+L(s)) | `bandwidth_loop.h:175` |
| Complementary sens. T(s) | L(s)/(1+L(s)) | `bandwidth_loop.h:169` |
| Loop transfer L(s) | G(s)·C(s) | `bandwidth_loop.h:163` |
| BandwidthSpec | Specification type for bandwidth design | `bandwidth_spec.h:112` |
| BandwidthResult | Evaluation result type | `bandwidth_spec.h:143` |
| CascadeConfig | Cascade control configuration | `bandwidth_allocation.h:33` |
| PIDParams | PID controller parameters | `bandwidth_optimization.h:108` |

## L2: Core Concepts — COMPLETE

- **Bandwidth-performance trade-off**: Higher BW → faster response, more noise
- **Bandwidth-robustness trade-off**: Higher BW → lower stability margins
- **Bandwidth-separation in cascade**: Inner loop 3-5× faster than outer
- **Loop shaping in BW design**: Shape |L(jω)| to meet BW specification
- **Specification-driven design**: Translate time/freq requirements to ω_B bounds
- **Performance-robustness-noise trade-off**: Three-way balance formalized
- **Bandwidth budgeting**: Allocating total available BW across objectives

## L3: Mathematical Structures — COMPLETE

- **Complex frequency response**: G(jω) evaluation via pole-zero computation
- **Polynomial algebra**: Horner evaluation, multiplication, addition, derivative
- **Rational transfer functions**: Pole-zero-gain representation
- **dB and log-scale**: Magnitude in dB, frequency on log scale
- **Bode magnitude arithmetic**: Series → add dB, cascaded system analysis

## L4: Fundamental Laws — COMPLETE

| Theorem/Law | Statement | Verification |
|-------------|-----------|-------------|
| Bode Sensitivity Integral | ∫₀^∞ ln|S(jω)| dω = π·Σ Re(p_rhp) | `bandwidth_limits.c` |
| Bode Gain-Phase Relation | φ(ω) ≈ 90° · d(log|L|)/d(log ω) | `bandwidth_limits.c` |
| RHP Zero BW Limit | ω_B < z/2 (practical) | `bandwidth_limits.c` |
| RHP Pole BW Requirement | ω_B > 2·p (practical) | `bandwidth_limits.c` |
| Time Delay BW Limit | ω_B · τ < π/3 | `bandwidth_limits.c` |
| Waterbed Effect | ΔS in one band → peak in another | `bandwidth_limits.c` |
| Poisson Integral | RHP zero constraint on |T(jω)| | `bandwidth_limits.c` |

## L5: Computational Methods — COMPLETE

| Algorithm | Description | Complexity |
|-----------|-------------|------------|
| Bisection bandwidth search | Find ω where |T(jω)| = |T(0)|/√2 | O(log(Δω/ε)) |
| Newton bandwidth search | Faster convergence near root | O(log(1/ε)) per iter |
| Crossover frequency search | Find ω where |L(jω)| = 1 | O(log(Δω/ε)) |
| Gain margin computation | Phase crossover + magnitude | O(N_grid) |
| Phase margin computation | φ_m = 180° + ∠L(jω_c) | O(1) |
| Ms/Mt peak search | Grid search max |S(jω)| and |T(jω)| | O(N) |
| Lead compensator design | α = (1-sin φ)/(1+sin φ) | O(1) |
| Lead-lag optimization | Sequential lead then lag | O(1) |
| IMC bandwidth design | C = Q/(1-GQ), Q = G⁻¹₋·F | O(n) |
| PID lambda tuning | Kp=τ/(k(λ+θ)), Ki=Kp/τ | O(1) |
| PID SIMC tuning | Skogestad IMC-based | O(1) |
| PID AMIGO tuning | Robust to M_s ≤ 1.4 | O(1) |
| RGA computation | G(0) .* (G⁻¹)^T via Gaussian elim | O(n³) |
| RGA pairing | Greedy closest-to-1 | O(n²) |
| Cascade geometric allocation | ω_B_k = ω_B_N · r^{N-k} | O(N) |
| Bandwidth budget allocation | Weighted proportional | O(1) |
| Grid search optimization | Exhaustive parameter scan | O(N_params^D) |
| Iterative refinement | Heuristic adjust-and-check | O(max_iters) |
| H∞ loop shape design | Simplified LSDP | O(n³) approx |
| μ-synthesis lite | Robust BW under uncertainty | O(N_uncertain) |

## L6: Canonical Systems — COMPLETE

| System | Plant Model | Design Method |
|--------|------------|---------------|
| DC servo motor | G(s) = k_t/(Js²+bs) | Lead compensator + PID |
| Second-order plant | G(s) = kω_n²/(s²+2ζω_ns+ω_n²) | Lead compensator optimization |
| FOPDT process | G(s) = ke^{-θs}/(τs+1) | SIMC/lambda PID tuning |
| Cascade control | Inner (fast) + outer (slow) | Geometric BW allocation |

## L7: Applications — COMPLETE (3 applications)

1. **DC Servo motor bandwidth design** — `examples/example_servo.c`
   - Compares lead vs PID approaches for 20 rad/s target
   - Includes time-domain performance estimation
2. **Cascade control bandwidth allocation** — `examples/example_cascade.c`
   - Two-loop cascade: current (inner) + position (outer)
   - Demonstrates separation ratio effects
3. **Waterbed trade-off analysis** — `examples/example_waterbed.c`
   - Bode integral numerical verification
   - RHP zero/pole conflict analysis
   - Time delay bandwidth limitation

## L8: Advanced Topics — COMPLETE (2 topics)

1. **H∞ mixed-sensitivity** — `src/bandwidth_optimization.c` (Simplified LSDP)
2. **Robust bandwidth optimization (μ-synthesis lite)** — `src/bandwidth_optimization.c`
3. **Youla parameterization** — Documented in header comments for future extension

## L9: Research Frontiers — PARTIAL

- **Safety-critical bandwidth adaptation**: Documented concept
- **Learning-based bandwidth tuning**: Documented as future work
- **CPS bandwidth co-design**: Noted in course-alignment.md
