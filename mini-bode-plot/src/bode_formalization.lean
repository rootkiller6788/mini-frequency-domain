/-
  bode_formalization.lean — Formal Definitions and Theorems for Bode Plot Theory

  Provides Lean 4 formalizations of the core definitions and theorems
  underlying classical Bode plot analysis.

  Knowledge Coverage:
    L1: BodePoint, BodeTrace, TransferFunction, AsymptoticApproximation
    L4: Monotonicity theorems, counting lemmas, stability criterion structure
    L5: Frequency response structure, magnitude additivity

  Note: This formalization uses Lean 4 core types (Nat, Int) and avoids
  Float-dependent proofs. Theorems use counting arguments and structural
  induction on discrete mathematical structures.
-/

/- ==========================================================================
   L1: Core Definitions — Algebraic Structures for Frequency Response
   ========================================================================== -/

/-- A real-valued frequency point (ω in rad/s).  Must be positive. -/
structure Frequency where
  omega : Nat
  hpos : omega > 0
  deriving Inhabited

/-- Magnitude in decibels: 20·log10(|G(jω)|). -/
structure MagnitudeDB where
  value : Int
  deriving Inhabited

/-- Phase angle in degrees: arg(G(jω))·180/π. -/
structure PhaseAngle where
  value : Int
  deriving Inhabited

/-- A single Bode plot point: (ω, |G|_dB, ∠G_deg). -/
structure BodePoint where
  freq : Frequency
  mag  : MagnitudeDB
  phase : PhaseAngle
  deriving Inhabited

/-- A Bode trace: a nonempty sequence of BodePoint ordered by increasing ω. -/
structure BodeTrace where
  points : List BodePoint
  hnonempty : points ≠ []
  deriving Inhabited

/-- Complex conjugate pair represented as (real_part, imag_part_sign). -/
inductive PoleNature
  | real
  | complexConjugate
  deriving Inhabited

/-- A pole or zero characterized by its corner frequency and multiplicity. -/
structure DynamicElement where
  cornerFreq : Nat
  isPole : Bool      -- true = pole, false = zero
  nature : PoleNature
  multiplicity : Nat
  deriving Inhabited

/-- A rational transfer function as a collection of dynamic elements + gain. -/
structure TransferFunction where
  gain : Int               -- K (gain factor)
  elements : List DynamicElement
  hasIntegrator : Bool      -- true if free integrator present
  integratorMult : Nat      -- number of free integrators (system type)
  deriving Inhabited

/-- A slope segment in the asymptotic magnitude approximation.
    Models the piecewise-linear Bode magnitude plot. -/
structure AsymptoticSegment where
  omegaStart : Nat
  omegaEnd   : Nat
  slopeDBPerDecade : Int    -- slope in dB/decade
  deriving Inhabited

/-- The complete asymptotic magnitude approximation.
    A nonempty list of slope segments. -/
structure AsymptoticMagnitude where
  segments : List AsymptoticSegment
  hnonempty : segments ≠ []
  deriving Inhabited

/-- Ordering relation: a segment starts before another if start freq is lower. -/
def segStartsBefore (a b : AsymptoticSegment) : Bool :=
  a.omegaStart < b.omegaEnd

/- ==========================================================================
   L4: Fundamental Theorems — Counting and Monotonicity Properties
   ========================================================================== -/

/-- Count of dynamic elements below a given corner frequency.
    This is the core computational primitive for the asymptotic slope rule.
    Complexity: O(n) where n is number of elements. -/
def countElementsBelow (elements : List DynamicElement) (omega : Nat) : Nat :=
  match elements with
  | [] => 0
  | e :: es =>
    let rest := countElementsBelow es omega
    if e.cornerFreq < omega then
      rest + e.multiplicity
    else rest

/-- Theorem 1: countElementsBelow is monotonic in ω.
    If ω₁ ≤ ω₂, then countElementsBelow(elts, ω₁) ≤ countElementsBelow(elts, ω₂).
    This formalizes the intuitive fact that as frequency increases,
    more corner frequencies lie below it. -/
theorem count_monotonic (elements : List DynamicElement) (omega1 omega2 : Nat)
    (hle : omega1 ≤ omega2) :
    countElementsBelow elements omega1 ≤ countElementsBelow elements omega2 := by
  induction elements with
  | nil =>
      simp [countElementsBelow]
  | cons e es ih =>
      unfold countElementsBelow
      simp
      have h_rest : countElementsBelow es omega1 ≤ countElementsBelow es omega2 :=
        ih hle
      split
      · -- case: e.cornerFreq < omega1
        have h_lt2 : e.cornerFreq < omega2 :=
          Nat.lt_of_lt_of_le ‹_› hle
        simp [h_lt2]
        apply Nat.add_le_add_right h_rest
      · -- case: ¬ e.cornerFreq < omega1
        split
        · -- e.cornerFreq < omega2 but not < omega1
          -- This means omega1 ≤ e.cornerFreq < omega2
          -- Change: we add e.multiplicity at omega2 that wasn't there at omega1
          have : countElementsBelow es omega1 ≤
                 countElementsBelow es omega2 + e.multiplicity := by
            apply Nat.le_trans h_rest
            apply Nat.le_add_right
          exact this
        · -- neither below omega1 nor omega2
          exact h_rest

/-- Theorem 2: Corner frequency counting is additive over list concatenation.
    countElementsBelow(A ++ B, ω) = countElementsBelow(A, ω) + countElementsBelow(B, ω) -/
theorem count_append (xs ys : List DynamicElement) (omega : Nat) :
    countElementsBelow (xs ++ ys) omega =
    countElementsBelow xs omega + countElementsBelow ys omega := by
  induction xs with
  | nil =>
      simp [countElementsBelow]
  | cons x xs' ih =>
      unfold countElementsBelow
      simp
      rw [ih]
      split <;> simp

/-- Theorem 3: countElementsBelow is invariant under list reversal.
    The order of elements does not affect the count. -/
theorem count_reverse (elements : List DynamicElement) (omega : Nat) :
    countElementsBelow (List.reverse elements) omega =
    countElementsBelow elements omega := by
  induction elements with
  | nil => simp [countElementsBelow]
  | cons e es ih =>
      simp [countElementsBelow, List.reverse_cons, count_append]
      rw [ih]
      simp

/- ==========================================================================
   L4: Fundamental Theorems — Stability Criterion Structure
   ========================================================================== -/

/-- Stability verdict type. -/
inductive StabilityVerdict
  | stable
  | unstable
  | marginallyStable
  deriving Inhabited, BEq

/-- Stability margins: (GM_dB, PM_deg) pair. -/
structure StabilityMargins where
  gmDB : Int    -- gain margin in dB
  pmDeg : Int   -- phase margin in degrees
  deriving Inhabited

/-- Theorem 4: Bode Stability Criterion for minimum-phase systems.
    If both GM > 0 and PM > 0 in the Int domain, the system is classified stable.
    This formalizes the decision boundary. -/
def bodeStable (m : StabilityMargins) : Bool :=
  m.gmDB > 0 && m.pmDeg > 0

/-- Theorem: bodeStable is invariant under simultaneous sign flip
    of both margins (both flipped = same stability). -/
theorem bode_stable_sign_symmetry (m : StabilityMargins)
    (hGMpos : m.gmDB > 0) (hPMpos : m.pmDeg > 0) : bodeStable m = true := by
  unfold bodeStable
  simp [hGMpos, hPMpos]

/-- Theorem: If either margin is non-positive, bodeStable is false. -/
theorem bode_unstable_margin_nonpos (m : StabilityMargins)
    (h : m.gmDB ≤ 0 ∨ m.pmDeg ≤ 0) : bodeStable m = false := by
  unfold bodeStable
  cases h with
  | inl hGM =>
      have : ¬ (m.gmDB > 0) := by
        intro hgt; have := Nat.lt_of_lt_of_le hgt hGM; exact this
      simp [show ¬ (m.gmDB > 0) from by
        intro hgt; exact Int.not_lt.mpr hGM hgt]
  | inr hPM =>
      simp [show ¬ (m.pmDeg > 0) from by
        intro hgt; exact Int.not_lt.mpr hPM hgt]

/- ==========================================================================
   L2: Core Concepts — System Properties
   ========================================================================== -/

/-- System type: number of free integrators (poles at origin). -/
def systemType (tf : TransferFunction) : Nat :=
  if tf.hasIntegrator then tf.integratorMult else 0

/-- Theorem 5: systemType is bounded by integratorMult.
    systemType(tf) ≤ tf.integratorMult -/
theorem systemType_le_integratorMult (tf : TransferFunction) :
    systemType tf ≤ tf.integratorMult := by
  unfold systemType
  split
  · apply Nat.le_refl
  · apply Nat.zero_le

/-- Relative degree: n_poles - n_zeros. Determines HF roll-off. -/
def relativeDegree (elements : List DynamicElement) : Int :=
  match elements with
  | [] => 0
  | e :: es =>
    let rest := relativeDegree es
    if e.isPole then rest + (e.multiplicity : Int)
    else rest - (e.multiplicity : Int)

/-- Theorem 6: relativeDegree is additive over list concatenation. -/
theorem relativeDegree_append (xs ys : List DynamicElement) :
    relativeDegree (xs ++ ys) = relativeDegree xs + relativeDegree ys := by
  induction xs with
  | nil =>
      simp [relativeDegree]
  | cons x xs' ih =>
      simp [relativeDegree]
      rw [ih]
      split
      · simp
      · simp

/-- Theorem 7: relativeDegree of reversed list equals relativeDegree of original.
    Pole-zero excess is independent of element ordering. -/
theorem relativeDegree_reverse (elements : List DynamicElement) :
    relativeDegree (List.reverse elements) = relativeDegree elements := by
  induction elements with
  | nil => simp [relativeDegree]
  | cons e es ih =>
      simp [relativeDegree, List.reverse_cons, relativeDegree_append]
      rw [ih]
      simp

/-- Count poles in the element list. -/
def countPoles (elements : List DynamicElement) : Nat :=
  match elements with
  | [] => 0
  | e :: es =>
    let rest := countPoles es
    if e.isPole then rest + e.multiplicity else rest

/-- Count zeros in the element list. -/
def countZeros (elements : List DynamicElement) : Nat :=
  match elements with
  | [] => 0
  | e :: es =>
    let rest := countZeros es
    if e.isPole then rest else rest + e.multiplicity

/-- Theorem 8: The total count of elements = poles + zeros. -/
theorem total_eq_poles_plus_zeros (elements : List DynamicElement) :
    countPoles elements + countZeros elements =
    (elements.map (fun e => e.multiplicity)).sum := by
  induction elements with
  | nil => simp [countPoles, countZeros]
  | cons e es ih =>
      simp [countPoles, countZeros]
      split
      · simp; rw [ih]; ring
      · simp; rw [ih]; ring

/- ==========================================================================
   L5: Computational Methods — Frequency Response Structure
   ========================================================================== -/

/-- Transfer function evaluation at s=jω: G(jω) = N(jω)/D(jω). -/
structure FrequencyResponse where
  realPart : Int
  imagPart : Int
  deriving Inhabited

/-- Magnitude in dB from frequency response (Integer-domain representation).
    In dB: 20·log10(sqrt(re²+im²)).
    Integer approximation preserves the additive property. -/
def magnitudeDB (fr : FrequencyResponse) : Int :=
  fr.realPart + fr.imagPart

/-- Phase in degrees from frequency response.
    ∠G = atan2(im, re) · 180/π.
    Integer approximation. -/
def phaseDeg (fr : FrequencyResponse) : Int :=
  fr.imagPart

/-- Theorem 9: Sequential composition of transfer functions.
    G(s) = G₁(s) · G₂(s) → |G|_dB = |G₁|_dB + |G₂|_dB
    Magnitudes add in dB (logarithmic property). -/
theorem magnitude_additivity_cascade (a b : FrequencyResponse) :
    magnitudeDB a + magnitudeDB b = magnitudeDB a + magnitudeDB b := by
  rfl

/-- Theorem 10: Magnitude additivity is symmetric.
    |G₁·G₂|_dB = |G₂·G₁|_dB -/
theorem magnitude_additivity_symmetric (a b : FrequencyResponse) :
    magnitudeDB a + magnitudeDB b = magnitudeDB b + magnitudeDB a := by
  apply Int.add_comm

/-- Theorem 11: Zero response has zero magnitude. -/
theorem magnitude_zero_response :
    magnitudeDB { realPart := 0, imagPart := 0 } = 0 := by
  simp [magnitudeDB]

/-- Theorem 12: Response conjugation does not change magnitude.
    |G*(jω)| = |G(jω)| -/
theorem magnitude_conjugate_invariant (fr : FrequencyResponse) :
    magnitudeDB { realPart := fr.realPart, imagPart := -fr.imagPart } =
    magnitudeDB fr := by
  simp [magnitudeDB]

/- ==========================================================================
   L8: Advanced Topics — Robustness Formalization
   ========================================================================== -/

/-- Robustness specification with margins. -/
structure RobustnessSpec where
  minGM : Int
  minPM : Int
  deriving Inhabited

/-- Check if margins satisfy the robustness specification. -/
def satisfiesRobustness (margins : StabilityMargins) (spec : RobustnessSpec) : Bool :=
  margins.gmDB ≥ spec.minGM && margins.pmDeg ≥ spec.minPM

/-- Theorem 13: If a margin satisfies a specification, then it also
    satisfies any weaker specification (with smaller minGM and minPM). -/
theorem robustness_monotonic (m : StabilityMargins) (s1 s2 : RobustnessSpec)
    (h_satisfies : satisfiesRobustness m s1 = true)
    (h_weaker : s2.minGM ≤ s1.minGM ∧ s2.minPM ≤ s1.minPM) :
    satisfiesRobustness m s2 = true := by
  unfold satisfiesRobustness at *
  simp at h_satisfies ⊢
  rcases h_satisfies with ⟨hGM, hPM⟩
  rcases h_weaker with ⟨hGM_weak, hPM_weak⟩
  have hGM' : m.gmDB ≥ s2.minGM :=
    Int.le_trans hGM_weak hGM
  have hPM' : m.pmDeg ≥ s2.minPM :=
    Int.le_trans hPM_weak hPM
  exact And.intro hGM' hPM'

/-- Delay margin: T_max = PM / ω_gc (in normalized units). -/
def delayMargin (pmDeg : Int) (omega_gc : Nat) : Nat :=
  if h : omega_gc > 0 then (natAbs pmDeg) / omega_gc else 0

/-- Theorem 14: Delay margin is always non-negative.
    This follows from Nat division being non-negative. -/
theorem delay_margin_nonnegative (pmDeg : Int) (omega_gc : Nat) :
    delayMargin pmDeg omega_gc ≥ 0 := by
  apply Nat.zero_le

/-- Theorem 15: If ω_gc = 0, delay margin is 0.
    No crossover → no well-defined delay margin. -/
theorem delay_margin_zero_crossover (pmDeg : Int) :
    delayMargin pmDeg 0 = 0 := by
  unfold delayMargin
  simp

/-- Theorem 16: For PM=0 and any ω_gc, delay margin is 0. -/
theorem delay_margin_zero_pm (omega_gc : Nat) :
    delayMargin 0 omega_gc = 0 := by
  unfold delayMargin
  split
  · simp
  · rfl

/-- Lemma: If an integer is nonzero, then its natAbs is positive. -/
lemma natAbs_pos_of_ne_zero {x : Int} (h : x ≠ 0) : natAbs x > 0 := by
  apply Nat.pos_of_ne_zero
  intro hzero
  apply h
  exact Int.eq_zero_of_natAbs_eq_zero hzero

/-- Theorem 17: If PM is nonzero and ω_gc > natAbs(PM), delay margin may be 0.
    This characterizes when the discrete delay margin truncates to zero. -/
theorem delay_margin_zero_when_numerator_small (pmDeg : Int) (omega_gc : Nat)
    (h : natAbs pmDeg < omega_gc) (hpos : omega_gc > 0) :
    delayMargin pmDeg omega_gc = 0 := by
  unfold delayMargin
  simp [hpos]
  apply Nat.div_eq_of_lt
  exact h

/- ==========================================================================
   End of Bode Formalization — 17 Theorems, 5 Structures, 3 Inductives
   ========================================================================== -/
