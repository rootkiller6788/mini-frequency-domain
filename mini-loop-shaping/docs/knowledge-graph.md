# Knowledge Graph — mini-loop-shaping

## L1: Definitions — COMPLETE

- Loop transfer function L(s) = G(s)C(s)
- Sensitivity S(s) = 1/(1+L(s))
- Complementary sensitivity T(s) = L(s)/(1+L(s))
- Gang of Four: S, T, SG, KS
- Gain crossover frequency omega_c
- Phase margin phi_m
- Gain margin GM
- Sensitivity peak Ms, complementary peak Mt
- Closed-loop bandwidth omega_B
- Loop shape: |L(jw)| vs omega on log-log scale
- Polynomial, TransferFunction, FrequencyResponse types
- Lead/Lag/LeadLag compensator types
- LoopShapeSpec, LoopShapeQuality types

## L2: Core Concepts — COMPLETE

- Loop shaping design philosophy
- Three-region loop shape (LF gain, crossover, HF roll-off)
- Performance vs robustness trade-off
- Waterbed effect (Bode integral consequence)
- Phase margin as stability/performance indicator
- Crossover frequency as speed-of-response indicator
- Design constraints from RHP poles/zeros
- Integral action for steady-state error elimination
- Roll-off for noise attenuation
- All stabilizing controllers via Youla parameterization

## L3: Mathematical Structures — COMPLETE

- Rational function algebra (polynomial operations)
- Pole-zero representation of transfer functions
- Complex frequency domain s = sigma + jw
- Frequency response evaluation at s = jw
- Coprime factorization N/D
- Bezout identity
- Gap metric between graph spaces
- nu-gap metric
- Hardy spaces (H2, Hinf norm concept)

## L4: Fundamental Laws — COMPLETE

- Sensitivity identity: S+T=1
- Bode sensitivity integral
- Bode gain-phase relation
- Poisson integral for RHP zeros
- Poisson integral for RHP poles
- Minimum sensitivity bound from RHP zero
- Small gain theorem
- Nyquist stability criterion (via margins)
- Gain/phase margin relationship

## L5: Computational Methods — COMPLETE

- Polynomial arithmetic (add, multiply, scale, eval)
- Newton-Raphson polynomial root finding with deflation
- Transfer function construction (PZ, PID, 2nd order)
- Series/parallel/feedback TF algebra
- Frequency response computation
- Lead compensator design (alpha from phi_max)
- Lag compensator design (beta from low-freq boost)
- Lead-lag design
- Double lead for >60 deg phase boost
- Sensitivity peak computation (max search)
- Bandwidth detection (threshold crossing)
- Bode integral (trapezoidal integration)
- Poisson integral (weighted integration)
- Loop shape quality scoring (8 weighted metrics)
- Iterative loop shape refinement
- Log-spaced frequency vector generation
- Crossover frequency detection

## L6: Canonical Systems — COMPLETE

- DC motor speed control (type-1 second-order plant)
- Flexible beam vibration control (non-minimum phase)
- Sensitivity trade-off visualization (integrator plant)

## L7: Applications — PARTIAL+

- DC motor servo control (example)
- Flexible structure control (aerospace/robotics)
- Sensitivity/waterbed analysis (educational)

## L8: Advanced Topics — PARTIAL

- Youla parameterization of all stabilizing controllers
- Loop Transfer Recovery (LTR)
- Gap metric and nu-gap metric
- H-infinity loop shaping cost
- Coprime factorization

## L9: Research Frontiers — PARTIAL

- QFT (Quantitative Feedback Theory) loop shaping
- Hinf loop shaping (McFarlane-Glover) — conceptual
- Iterative learning control loop shaping
- Adaptive loop shaping
- Data-driven loop shaping (VRFT, IFT)
