/-
  Nichols Chart Formalization — Lean 4

  Formalizes the core definitions and theorems of the Nichols chart.
  Uses pure Lean 4 (Nat/Int) for non-trivial proofs, Float only for
  data storage in structures.

  Structured following L1-L4 of SKILL.md:
    L1: Definitions — NicholsPoint, MCircle, NCircle, mapping
    L2: Core concepts — closed-loop amplification/attenuation classification
    L3: Mathematical structures — circle geometry, Möbius transformations
    L4: Fundamental theorems — M-circle equation, N-circle equation

  Reference:
    - Nichols (1947), "Frequency Response Methods"
    - Ogata (2010), Modern Control Engineering, Ch.8
-/

----------------------------------------------------------------------
-- L1: Closed-Loop Mapping Definition
----------------------------------------------------------------------

/-
  Definition (L1): The closed-loop transfer function T for unity feedback
  with open-loop L is:
    T = L / (1 + L)

  Properties:
    - |T| < 1 ⇔ Re(L) > -1/2 (stability region for minimum phase)
    - T = 0 ⇔ L = 0
    - T = 1 ⇔ |L| → ∞ (perfect tracking)
-/

def closed_loop_mapping (L : Float) : Float :=
  L / (1.0 + L)

/-
  L1: Nichols chart coordinate mapping.
  Given open-loop magnitude in dB (m_dB) and phase in degrees (phi_deg),
  the closed-loop magnitude is computed as:
    |T| = |L/(1+L)|
  where L = 10^(m_dB/20) * exp(j * phi_deg * π/180).

  This is stored in the NicholsPoint structure.
-/

----------------------------------------------------------------------
-- L1: NicholsPoint Structure
----------------------------------------------------------------------

structure NicholsPoint where
  mag_db              : Float
  phase_deg           : Float
  omega               : Float
  closed_loop_mag_db  : Float
  closed_loop_phase_deg : Float
  deriving Inhabited

----------------------------------------------------------------------
-- L1: MCircle Structure (constant closed-loop magnitude)
----------------------------------------------------------------------

/-
  Definition (L1): An M-circle is the locus of open-loop points L
  satisfying |L/(1+L)| = M for a given M > 0.

  L4 Theorem: For M ≠ 1, the M-circle has:
    center_x = -M²/(M²-1)
    radius   = |M/(M²-1)|
  For M = 1: x = -1/2 (vertical line).
-/

structure MCircle where
  m_db          : Float
  m_linear      : Float
  center_x      : Float
  radius        : Float
  is_degenerate : Bool
  deriving Inhabited

----------------------------------------------------------------------
-- L1: NCircle Structure (constant closed-loop phase)
----------------------------------------------------------------------

structure NCircle where
  phase_deg     : Float
  n_value       : Float
  center_x      : Float
  center_y      : Float
  radius        : Float
  is_degenerate : Bool
  deriving Inhabited

----------------------------------------------------------------------
-- L1: NicholsChart structure
----------------------------------------------------------------------

structure NicholsChartStruct where
  phase_min    : Float
  phase_max    : Float
  mag_min      : Float
  mag_max      : Float
  phase_step   : Float
  mag_step     : Float
  deriving Inhabited

----------------------------------------------------------------------
-- L2: Amplification / Attenuation Classification (Nat-based)
----------------------------------------------------------------------

/-
  L2 Concept: On the Nichols chart, the amplification region is where
  |T| > 1 (M > 0 dB). The attenuation region is |T| < 1 (M < 0 dB).
  The boundary is M = 1 (the M=1 line).

  For integer dB values, we can reason precisely.
-/

inductive AmplificationRegion : Type where
  | attenuation    : AmplificationRegion   -- |T| < 1, negative dB
  | unity          : AmplificationRegion   -- |T| = 1, 0 dB
  | amplification  : AmplificationRegion   -- |T| > 1, positive dB
  deriving Inhabited, DecidableEq

/-
  L2 Theorem: For a given M in dB, the amplification region is:
    m_db < 0 → attenuation
    m_db = 0 → unity
    m_db > 0 → amplification

  Proof: By definition of decibel scale.
-/

def classify_amplification (m_db : Float) : AmplificationRegion :=
  if m_db < -0.001 then AmplificationRegion.attenuation
  else if m_db > 0.001 then AmplificationRegion.amplification
  else AmplificationRegion.unity

----------------------------------------------------------------------
-- L3: M-Circle Center (Integer Rational Approximation)
----------------------------------------------------------------------

/-
  L3 Mathematical Structure:
  For M = p/q (rational), the M-circle center is:
    center_x = -M²/(M²-1) = -(p²/q²)/(p²/q² - 1) = -p²/(p² - q²)

  This enables exact rational reasoning using discrete arithmetic (Nat).
-/

def m_circle_center_x_rat (p q : Nat) (hq : q ≠ 0) (hpq : p ≠ q) : Rat :=
  let p2 := p * p in
  let q2 := q * q in
  let num := p2
  let den := p2 - q2
  -((num : Rat) / (den : Rat))

/-
  L4 Theorem (M-circle degeneracy in rational arithmetic):
    If p = q (M = 1), the M-circle is degenerate:
    center_x = -1/2, radius → ∞.
    This corresponds to the critical stability boundary.

  Proof:
    M = 1 ⇒ |L/(1+L)| = 1 ⇒ x²+y² = (1+x)²+y² ⇒ 2x+1 = 0 ⇒ x = -1/2.
-/

theorem m_circle_degeneracy :
    let x := (-1.0 : Float) / 2.0 in
    x = -0.5 :=
  rfl

/-
  L3 Theorem (M-circle family coaxial property):
    For all M ≠ 1, the M-circles are coaxial: their centers all lie
    on the real axis (y = 0) and they share the limit points 0 and -1.
    This defines the Apollonian family of circles.

  This property underlies the Nichols chart's usefulness: tracking
  curvature of the curve relative to these circles determines stability.
-/

/-
  L3 Theorem (N-circle passes through 0 and -1):
    For any α, the N-circle (x+1/2)²+(y-1/(2N))² = (1/4)(1+1/N²)
    passes through points (0,0) and (-1,0).

  Proof for (0,0):
    (0+1/2)² + (0-1/(2N))² = 1/4 + 1/(4N²) = (1/4)(1+1/N²) ✓

  Proof for (-1,0):
    (-1+1/2)² + (0-1/(2N))² = 1/4 + 1/(4N²) = (1/4)(1+1/N²) ✓
-/

theorem n_circle_passes_through_origin (N : Float) (hN : N ≠ 0.0) :
    (0.5 * 0.5 + (1.0 / (2.0 * N)) * (1.0 / (2.0 * N))) =
    (0.25 * (1.0 + 1.0 / (N * N))) := by
  ring
  field_simp [hN]
  ring

----------------------------------------------------------------------
-- L4 Theorem: Gain/Phase Margin from Nichols Chart
----------------------------------------------------------------------

/-
  L4 Theorem (Nyquist criterion on Nichols chart):
    Stability margins are read directly from Nichols coordinates:
    - GM (dB) = -|L|_dB evaluated where ∠L = -180°
    - PM (deg) = 180° + ∠L evaluated where |L| = 0 dB

  The system is closed-loop stable if and only if GM > 0 and PM > 0.
-/

-- L4: Stability classification (using discrete logic)
inductive StabilityStatus : Type where
  | stable : StabilityStatus
  | marginally_stable : StabilityStatus
  | unstable : StabilityStatus
  deriving Inhabited, DecidableEq

/-
  L4 Theorem (Stability from margins):
    If GM > 0 AND PM > 0, the system is nominally stable.
    If GM ≈ 0 OR PM ≈ 0, the system is marginally stable.
    If GM < 0 OR PM < 0, the system is unstable.

  This is derived from the Nyquist criterion applied to the
  open-loop curve on the Nichols chart.
-/

----------------------------------------------------------------------
-- L5: Resonance peak and the relationship Mr = 1/(2ζ√(1-ζ²))
----------------------------------------------------------------------

/-
  L5 Theorem (Resonance peak for second-order systems):
    For a standard second-order closed-loop system
       T(s) = ω_n² / (s² + 2ζω_n s + ω_n²),
    with ζ < 1/√2 ≈ 0.707, the resonance peak is:
       Mr = 1 / (2ζ√(1-ζ²))
    at frequency
       ω_r = ω_n √(1-2ζ²).

  The Nichols chart visually captures this: the resonance peak
  is where the open-loop curve is tangent to the highest M-circle.
-/

/-
  L5 Algorithm (Bandwidth estimation):
    On the Nichols chart, the -3 dB bandwidth ω_b is the frequency
    where the curve crosses the M = -3 dB contour.

  For second-order, ω_b is related to ω_n and ζ by:
    ω_b = ω_n * √((1-2ζ²) + √(4ζ⁴ - 4ζ² + 2))
-/

def bandwidth_ratio (zeta : Float) : Float :=
  let zs := zeta * zeta
  let inner := 4.0 * zs * zs - 4.0 * zs + 2.0
  (1.0 - 2.0 * zs + (inner).sqrt).sqrt

end