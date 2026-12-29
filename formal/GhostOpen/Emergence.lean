/- Finite certificates for stationary prediction, repair and sorting in §6. -/
import Std

namespace GhostOpen.Emergence

/- A noisy bit with two interchangeable labels for zero. -/
def copyRow (x y : Fin 3) : Rat :=
  if x = 2 then (if y = 2 then 3/4 else 1/8)
  else (if y = 2 then 1/4 else 3/8)

def copyMass (x : Fin 3) : Rat := if x = 2 then 1/2 else 1/4

theorem reversibleCopy :
    (∀ x, copyRow x 0 + copyRow x 1 + copyRow x 2 = 1) ∧
    (∀ x y, 0 < copyRow x y ∧ copyMass x * copyRow x y = copyMass y * copyRow y x) ∧
    copyMass 0 + copyMass 1 + copyMass 2 = 1 ∧
    copyRow 0 2 = 1/4 ∧ copyRow 1 2 = 1/4 ∧ copyRow 2 2 = 3/4 ∧
    (copyRow 0 2 + copyRow 1 2 + copyRow 2 2)/3 = 5/12 ∧
    (copyRow 0 2 + copyRow 2 2)/2 = 1/2 := by
  decide +kernel

/-- Exponentiate twelve times the bit mutual information. The joint masses
    in twelfths are (6,2,1,3) and (9/2,3/2,3/2,9/2), respectively. -/
def microExp : Rat :=
  ((3/4)/(7/12))^6 * ((1/4)/(5/12))^2 * ((1/4)/(7/12)) * ((3/4)/(5/12))^3

def macroExp : Rat := ((3/4)/(1/2))^9 * ((1/4)/(1/2))^3

theorem interventionGap :
    macroExp / microExp = 5^5 * 7^7 / 6^12 ∧ 1 < microExp ∧ microExp < macroExp := by
  decide +kernel

/-- Scalar correlation and second lag for a mixture of two decay factors. -/
def corr (w a b : Rat) := w*a + (1-w)*b

theorem scalarGap {w a b : Rat} (hw : 0 < w) (hu : w < 1) (h : b < a) :
    b < corr w a b ∧ corr w a b < a := by
  have hd : 0 < a-b := by grind
  have := Rat.mul_pos hw hd
  have := Rat.mul_pos (show 0 < 1-w by grind) hd
  unfold corr
  grind

theorem closureGap (w a b : Rat) :
    corr w (a^2) (b^2) - (corr w a b)^2 = w*(1-w)*(a-b)^2 := by
  unfold corr
  grind

theorem hiddenPrediction {w a b : Rat} (hw : 0 < w) (hu : w < 1)
    (hb : 0 < b) (h : b < a) (ha : a < 1) :
    1 < (1-(corr w a b)^2) / (1-corr w (a^2) (b^2)) := by
  have hab := Rat.mul_pos (show 0 < a-b by grind) (show 0 < a+b by grind)
  have hsq := Rat.mul_pos (show 0 < 1-a by grind) (show 0 < 1+a by grind)
  have hc := (scalarGap hw hu (show b^2 < a^2 by grind)).2
  apply (Rat.lt_div_iff (by grind)).mpr
  have hp := Rat.mul_pos (Rat.mul_pos hw (show 0 < 1-w by grind))
    (Rat.pow_pos (n := 2) (show 0 < a-b by grind))
  have := closureGap w a b
  grind

/-- Positive-leak example and the single-step passage-time recursion.
    u,v are successive unnormalized weights, s the remaining upper tail. -/
theorem leakDrift (m : Rat) :
    (1-m)*(7/171 + (800/171)*m^2) - m =
      -(800/171)*(m-1/20)*(m-1/4)*(m-7/10) := by
  grind

theorem passageStep {u v d e p s : Rat} (hu : 0 < u) (hv : 0 < v)
    (hd : 0 < d) (he : 0 < e) (balance : u*p = v*e) :
    d*((u+s)/(u*d)) - p*(s/(v*e)) = 1 := by
  have h₁ := Rat.mul_inv_cancel _ (Rat.ne_of_gt (Rat.mul_pos hu hd))
  have h₂ := Rat.mul_inv_cancel _ (Rat.ne_of_gt (Rat.mul_pos hv he))
  have h₃ := Rat.mul_inv_cancel u (Rat.ne_of_gt hu)
  simp only [Rat.div_def]
  grind

/- Rational identities and inequalities for the activation and feedback examples in §6B. -/
def scalar (J μ h m : Rat) := (1-m)*(h+J*m^2) - μ*m
def slope (J μ h m : Rat) := J*m*(2-3*m) - μ - h

private theorem sq (x : Rat) : 0 ≤ x^2 := Lean.Grind.OrderedRing.sq_nonneg

/-- At zero drive the per-capita growth rate has its maximum at m = 1/2. -/
theorem scalarFold (J μ m : Rat) :
    4*scalar J μ 0 m = m*(J-4*μ-J*(2*m-1)^2) ∧
    scalar J μ 0 (1/2) = (J-4*μ)/8 ∧
    slope J μ 0 (1/2) = (J-4*μ)/4 := by
  unfold scalar slope
  grind

theorem belowFold {J μ m : Rat} (hJ : 0 ≤ J) (hl : J < 4*μ) (hm : 0 < m) :
    scalar J μ 0 m < 0 := by
  have q := Rat.mul_nonneg hJ (sq (2*m-1))
  have := Rat.mul_pos hm (show 0 < 4*μ-J+J*(2*m-1)^2 by grind)
  have := (scalarFold J μ m).1
  grind

theorem atFold {μ m : Rat} (hμ : 0 < μ) :
    scalar (4*μ) μ 0 m = 0 ↔ m = 0 ∨ m = 1/2 := by
  have e : scalar (4*μ) μ 0 m = -μ*m*((2*m-1)*(2*m-1)) := by unfold scalar; grind
  rw [e, Rat.mul_eq_zero, Rat.mul_eq_zero, Rat.mul_eq_zero]
  grind

/-- Parameterize the two nonzero roots by their separation d, avoiding a square root. -/
theorem aboveFold {J μ d : Rat} (hJ : 0 < J) (hd : 0 < d) (hd' : d < 1)
    (he : J*d^2 = J-4*μ) (m : Rat) :
    4*μ < J ∧
    (scalar J μ 0 m = 0 ↔ m = 0 ∨ m = (1-d)/2 ∨ m = (1+d)/2) ∧
    0 < slope J μ 0 ((1-d)/2) ∧ slope J μ 0 ((1+d)/2) < 0 := by
  have e : 4*scalar J μ 0 m = -J*m*((2*m-1+d)*(2*m-1-d)) := by
    unfold scalar
    grind
  have h₁ := Rat.mul_pos hJ (Rat.mul_pos hd hd)
  have h₂ := Rat.mul_pos (Rat.mul_pos hJ hd) (show 0 < 1-d by grind)
  have h₃ := Rat.mul_pos (Rat.mul_pos hJ hd) (show 0 < 1+d by grind)
  have z := Rat.mul_eq_zero (a := -J*m) (b := (2*m-1+d)*(2*m-1-d))
  rw [Rat.mul_eq_zero (a := -J), Rat.mul_eq_zero (a := 2*m-1+d)] at z
  unfold slope
  grind

/-- The cap prevents additive removal from pushing m through zero. -/
def fast (J μ h m w : Rat) := scalar J μ h m - min w (h+9*m)
def slow (b τ m w : Rat) := (b*m-w)/τ
def fixed (J μ h b τ m w : Rat) := fast J μ h m w = 0 ∧ slow b τ m w = 0

theorem uncapped {J μ h m w : Rat} (hw : w ≤ h+9*m) :
    fast J μ h m w = scalar J μ h m - w := by
  rw [fast, Rat.min_def, ite_eq_left hw]

/-- Inward signs on [0,1] × [0,b]. -/
theorem faces {J μ h m w b τ : Rat} (hμ : 0 ≤ μ) (hh : 0 ≤ h) (hb : 0 ≤ b)
    (ht : 0 < τ) (hm : 0 ≤ m) (hm' : m ≤ 1) (hw : 0 ≤ w) :
    0 ≤ fast J μ h 0 w ∧ fast J μ h 1 w ≤ 0 ∧
    0 ≤ slow b τ m 0 ∧ slow b τ m b ≤ 0 := by
  have := Rat.mul_nonneg hb hm
  have := Rat.mul_nonneg hb (show 0 ≤ 1-m by grind)
  unfold fast scalar slow
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [Rat.min_def]; split <;> grind
  · rw [Rat.min_def]; split <;> grind
  · exact Rat.mul_nonneg (by grind) (Rat.le_of_lt (Rat.inv_pos.mpr ht))
  · apply Rat.le_of_mul_le_mul_right _ ht
    rw [Rat.div_mul_cancel (Rat.ne_of_gt ht)]
    grind

/-- Feedback adds b to the loss coefficient in the fixed-point equation. -/
theorem nullclines {J μ h b τ m w : Rat} (hh : 0 ≤ h) (hb : b ≤ 9) (ht : 0 < τ)
    (hm : 0 ≤ m) :
    fixed J μ h b τ m w ↔ w = b*m ∧ scalar J (μ+b) h m = 0 := by
  have h₁ : slow b τ m w = 0 ↔ w = b*m := by
    unfold slow
    have hdiv := Rat.div_mul_cancel (a := b*m-w) (Rat.ne_of_gt ht)
    constructor
    · intro he
      rw [he, Rat.zero_mul] at hdiv
      grind
    · intro he
      rw [he]
      grind
  have h₂ : fast J μ h m (b*m) = scalar J (μ+b) h m := by
    have := Rat.mul_le_mul_of_nonneg_right hb hm
    rw [uncapped (by grind)]
    unfold scalar
    grind
  rw [fixed, h₁]
  grind

/-- Trace and determinant of the Jacobian on the smooth, uncapped branch.
    Here a denotes the scalar slope and r = 1/τ. -/
def trace (a r : Rat) := a-r
def det (a b r : Rat) := (b-a)*r

theorem characteristic (a b r z : Rat) :
    (z-a)*(z+r)+b*r = z^2-trace a r*z+det a b r := by
  unfold trace det
  grind

theorem hurwitz {a b r : Rat} (hr : 0 < r) :
    (trace a r < 0 ∧ 0 < det a b r) ↔ a < r ∧ a < b := by
  unfold trace det
  constructor
  · intro h
    have h₁ := Rat.mul_le_mul_of_nonneg_right (c := r) (a := b-a) (b := 0)
    grind
  · intro h
    have := Rat.mul_pos (show 0 < b-a by grind) hr
    grind

/-- Strong feedback leaves only the healed state. The cap has a kink there. -/
theorem strongFixed {m w τ : Rat} (hm : 0 ≤ m) (ht : 0 < τ) :
    fixed 8 1 0 4 τ m w ↔ m = 0 ∧ w = 0 := by
  rw [nullclines (by decide +kernel) (by decide +kernel) ht hm]
  by_cases he : m = 0
  · rw [he]; unfold scalar; grind
  · have := belowFold (J := 8) (μ := 1+4) (m := m) (by decide +kernel)
      (by decide +kernel) (by grind)
    grind

/-- Once m ≤ 1/7, the activator decays even with no inhibitor. -/
theorem healing {m w : Rat} (hm : 0 ≤ m) (hm' : m ≤ 1/7) (hw : 0 ≤ w) :
    fast 8 1 0 m w ≤ -m/49 := by
  have := Rat.mul_nonneg hm (Rat.mul_nonneg (show 0 ≤ 1/7-m by grind)
    (show 0 ≤ 6/7-m by grind))
  unfold fast scalar
  rw [Rat.min_def]
  split <;> grind

/-- A uniform bound on the scalar activation used to force a return. -/
theorem activationBound {m : Rat} (hm : 0 ≤ m) : scalar 8 1 0 m ≤ 14/25 := by
  unfold scalar
  by_cases h : m ≤ 2/5
  · have := Rat.mul_nonneg hm (sq (2*m-1))
    grind
  · have := Rat.mul_nonneg (show 0 ≤ m+1/5 by grind) (sq (m-3/5))
    grind

/-- If m stays above 1/7 the inhibitor must cross 17/30, after which m falls. -/
theorem returnSigns {m w τ : Rat} (hm : 1/7 ≤ m) (ht : 0 < τ) :
    (w ≤ 17/30 → 1/210 ≤ τ*slow 4 τ m w) ∧
    (17/30 ≤ w → fast 8 1 0 m w ≤ -1/150) := by
  constructor
  · unfold slow
    rw [Rat.mul_comm τ, Rat.div_mul_cancel (Rat.ne_of_gt ht)]
    grind
  · have := activationBound (m := m) (by grind)
    rw [fast, Rat.min_def]
    split <;> grind

/-- In the wedge w ≤ 7m/20, m grows up to 3/5. -/
theorem pulseRise {m w : Rat} (hm : 3/10 ≤ m) (hm' : m ≤ 3/5) (hw : w ≤ 7*m/20) :
    33*m/100 ≤ fast 8 1 0 m w := by
  have := Rat.mul_nonneg (show 0 ≤ m by grind) (Rat.mul_nonneg
    (show 0 ≤ m-3/10 by grind) (show 0 ≤ 7/10-m by grind))
  rw [uncapped (by grind)]
  unfold scalar
  grind

/-- The flow points strictly inward on the sloping side of the wedge. -/
theorem pulseFace {m : Rat} (hm : 3/10 ≤ m) (hm' : m ≤ 3/5) :
    slow 4 32 m (7*m/20) < 7*fast 8 1 0 m (7*m/20)/20 := by
  have := pulseRise hm hm' (w := 7*m/20) (by grind)
  unfold slow
  grind

theorem weakFixed {m w τ : Rat} (hm : 0 ≤ m) (ht : 0 < τ) :
    fixed 8 1 0 (1/2) τ m w ↔ w = m/2 ∧ (m = 0 ∨ m = 1/4 ∨ m = 3/4) := by
  rw [nullclines (by decide +kernel) (by decide +kernel) ht hm]
  have e := (aboveFold (J := 8) (μ := 1+1/2) (d := 1/2) (by decide +kernel)
    (by decide +kernel) (by decide +kernel) (by decide +kernel) m).2.1
  rw [e]
  grind

/-- The middle point is a saddle and the high point satisfies both Hurwitz signs. -/
theorem weakSigns {τ : Rat} (ht : 0 < τ) :
    det (slope 8 1 0 (1/4)) (1/2) (1/τ) < 0 ∧
    trace (slope 8 1 0 (3/4)) (1/τ) < 0 ∧
    0 < det (slope 8 1 0 (3/4)) (1/2) (1/τ) := by
  have hr : 0 < 1/τ := (Rat.lt_div_iff ht).mpr (by grind)
  refine ⟨?_, (hurwitz hr).mpr ?_⟩
  · unfold det slope
    grind
  · unfold slope
    grind

/-- In the driven case the smaller rectangle is invariant and the cap is inactive. -/
theorem drivenFaces {m w τ : Rat} (hm : 0 ≤ m) (hm' : m ≤ 2/3)
    (hw : 0 ≤ w) (hw' : w ≤ 6/5) (ht : 0 < τ) :
    fast 27 (33/5) (6/5) m w = scalar 27 (33/5) (6/5) m - w ∧
    0 ≤ fast 27 (33/5) (6/5) 0 w ∧ fast 27 (33/5) (6/5) (2/3) w ≤ 0 ∧
    0 ≤ slow (9/5) τ m 0 ∧ slow (9/5) τ m (6/5) ≤ 0 := by
  refine ⟨uncapped (by grind), ?_, ?_, ?_, ?_⟩
  · rw [uncapped (by grind)]; unfold scalar; grind
  · rw [uncapped (by grind)]; unfold scalar; grind
  · unfold slow
    exact Rat.mul_nonneg (by grind) (Rat.le_of_lt (Rat.inv_pos.mpr ht))
  · unfold slow
    apply Rat.le_of_mul_le_mul_right _ ht
    rw [Rat.div_mul_cancel (Rat.ne_of_gt ht)]
    grind

theorem centered (x : Rat) :
    scalar 27 (33/5) (6/5) (x+1/3) = 3/5 + 6*x/5 - 27*x^3 ∧
    slope 27 (33/5) (6/5) (x+1/3) = 6/5 - 81*x^2 := by
  unfold scalar slope
  grind

theorem drivenFixed {m w τ : Rat} (hm : 0 ≤ m) (ht : 0 < τ) :
    fixed 27 (33/5) (6/5) (9/5) τ m w ↔ m = 1/3 ∧ w = 3/5 := by
  rw [nullclines (by decide +kernel) (by decide +kernel) ht hm]
  have e : scalar 27 (33/5+9/5) (6/5) m = -(m-1/3)*(3/5+27*(m-1/3)^2) := by
    unfold scalar
    grind
  have := sq (m-1/3)
  rw [e, Rat.mul_eq_zero]
  grind

/-- The determinant stays positive and the trace crosses at τ = 5/6. -/
theorem hopfSigns {τ : Rat} (ht : 0 < τ) :
    let a := slope 27 (33/5) (6/5) (1/3)
    0 < det a (9/5) (1/τ) ∧
    (trace a (1/τ) < 0 ↔ τ < 5/6) ∧
    (trace a (1/τ) = 0 ↔ τ = 5/6) ∧
    (0 < trace a (1/τ) ↔ 5/6 < τ) := by
  dsimp only
  have hr : 0 < 1/τ := (Rat.lt_div_iff ht).mpr (by grind)
  have hn := Rat.lt_div_iff (a := 6/5) (b := 1) ht
  have hp := Rat.div_lt_iff (a := 1) (c := 6/5) ht
  unfold trace det slope
  grind

theorem hopfFrequency :
    det (slope 27 (33/5) (6/5) (1/3)) (9/5) (1/(5/6)) = 18/25 := by
  decide +kernel

def damping (r x : Rat) := r-6/5+81*x^2
def primitive (r x : Rat) := x*(r-6/5+27*x^2)
def restoring (r x : Rat) := r*x*(3/5+27*x^2)

/-- Write x = m−1/3 and v = x'. Eliminating w gives the Liénard equation.
    The second identity is the derivative of v²/2 + r(3x²/10 + 27x⁴/4). -/
theorem lienard {x v w r : Rat}
    (hv : v = scalar 27 (33/5) (6/5) (x+1/3) - w) :
    let acc := slope 27 (33/5) (6/5) (x+1/3)*v - r*((9/5)*(x+1/3)-w)
    acc = -damping r x*v - restoring r x ∧
    v*acc + restoring r x*v = -damping r x*v^2 := by
  rw [(centered x).1] at hv
  rw [(centered x).2]
  unfold damping restoring
  grind

theorem energySign {x v r : Rat} (hr : 6/5 ≤ r) :
    -damping r x*v^2 ≤ 0 := by
  have := sq x
  have := Rat.mul_nonneg (show 0 ≤ damping r x by unfold damping; grind) (sq v)
  grind

theorem lienardSymmetry (r x : Rat) :
    damping r (-x) = damping r x ∧ primitive r (-x) = -primitive r x ∧
    restoring r (-x) = -restoring r x := by
  unfold damping primitive restoring
  grind

/-- For r below 6/5 let a be the positive zero of the damping primitive. -/
theorem lienardSigns {x a r : Rat} (hx : 0 < x) (ha : 0 < a)
    (hr : 0 < r) (he : 27*a^2 = 6/5-r) :
    0 < restoring r x ∧ primitive r a = 0 ∧
    (x < a → primitive r x < 0) ∧
    (a < x → 0 < primitive r x) ∧
    (a ≤ x → 0 < damping r x) := by
  unfold restoring primitive damping
  have hp := sq x
  have hs := Rat.mul_pos (Rat.mul_pos hr hx) (show 0 < 3/5+27*x^2 by grind)
  have hu := Rat.mul_pos hx (show 0 < x+a by grind)
  have hf := congrArg (fun t => x*t) he
  refine ⟨hs, by grind, ?_, ?_, ?_⟩
  · intro h
    have := Rat.mul_pos hu (show 0 < a-x by grind)
    grind
  · intro h
    have := Rat.mul_pos hu (show 0 < x-a by grind)
    grind
  · intro h
    have := Rat.mul_nonneg (show 0 ≤ x+a by grind) (show 0 ≤ x-a by grind)
    have := Rat.mul_pos ha ha
    grind

/- Study 6C. A reflecting shock and a fixed-particle ensemble of binary words. -/

def shockMass (n : Nat) : Rat := 1 / ((n : Rat) + 1)

def shockRate (i j : Nat) : Rat := if i + 1 = j ∨ j + 1 = i then 1 else 0

/-- The finite path includes both endpoints. Only its in-range neighbours contribute. -/
theorem shockStationary (n : Nat) (j : Fin (n+1)) :
    ((List.range (n+1)).map (fun _ => shockMass n)).sum = 1 ∧
    ((List.range (n+1)).map (fun i => shockMass n * shockRate i j)).sum =
      shockMass n * ((List.range (n+1)).map (fun i => shockRate j i)).sum := by
  constructor
  · have h (m : Nat) : ((List.range m).map (fun _ => shockMass n)).sum =
        shockMass n * (m : Rat) := by
      induction m with
      | zero => simp
      | succ m ih =>
        rw [List.range_succ, List.map_append, List.sum_append, ih]
        simp
        grind
    rw [h, Rat.natCast_add, Rat.natCast_ofNat, shockMass, Rat.div_mul_cancel]
    have : 0 ≤ (n : Rat) := Rat.natCast_nonneg
    grind
  · induction List.range (n+1) with
    | nil => simp
    | cons x xs ih =>
      have h : shockRate x j = shockRate j x := by simp [shockRate, or_comm]
      simp only [List.map_cons, List.sum_cons, ih, h, Rat.mul_add]

def shockMean (n : Nat) : Rat :=
  ((List.range (n+1)).map (fun i : Nat => (i : Rat))).sum / ((n : Rat) + 1)

def shockVar (n : Nat) : Rat :=
  ((List.range (n+1)).map (fun i : Nat => (i : Rat)^2)).sum / ((n : Rat) + 1) - shockMean n ^ 2

/-- Both raw moments are computed by finite summation, including the degenerate n = 0. -/
theorem shockVariance (n : Nat) :
    shockMean n = (n : Rat) / 2 ∧ shockVar n = (n : Rat) * ((n : Rat) + 2) / 12 := by
  have sums : ((List.range (n+1)).map (fun i : Nat => (i : Rat))).sum =
      (n : Rat) * ((n : Rat)+1) / 2 ∧
      ((List.range (n+1)).map (fun i : Nat => (i : Rat)^2)).sum =
      (n : Rat) * ((n : Rat)+1) * (2*(n : Rat)+1) / 6 := by
    induction n with
    | zero => decide +kernel
    | succ n ih =>
      rw [List.range_succ]
      simp only [List.map_append, List.sum_append, ih.1, ih.2, List.map_cons, List.map_nil,
        List.sum_cons, List.sum_nil, Rat.natCast_add, Rat.natCast_ofNat]
      grind
  have : 0 ≤ (n : Rat) := Rat.natCast_nonneg
  have inv := Rat.mul_inv_cancel ((n : Rat)+1) (by grind)
  simp only [shockVar, shockMean, sums.1, sums.2, Rat.div_def]
  grind

/-- Number of pairs with a one to the left of a zero. -/
def inversions : List Bool → Nat
  | [] => 0
  | false :: w => inversions w
  | true :: w => w.count false + inversions w

/-- Sum of occupied zero-based indices. A new head shifts every old one by one. -/
def occupiedSum : List Bool → Nat
  | [] => 0
  | _ :: w => w.count true + occupiedSum w

def packed (z m : Nat) := List.replicate z false ++ List.replicate m true

private theorem packedSum (z m : Nat) :
    occupiedSum (packed z m) = z*m + occupiedSum (List.replicate m true) := by
  induction z with
  | zero => simp [packed]
  | succ z ih =>
    rw [show packed (z+1) m = false :: packed z m by simp [packed, List.replicate_succ],
      occupiedSum, ih, Nat.succ_mul]
    simp [packed, List.count_replicate]
    omega

theorem inversionIdentity (w : List Bool) :
    inversions w + occupiedSum w = occupiedSum (packed (w.count false) (w.count true)) := by
  rw [packedSum]
  induction w with
  | nil => simp [inversions, occupiedSum]
  | cons b w ih =>
    cases b <;> simp [inversions, occupiedSum, List.replicate_succ,
      Nat.add_mul, Nat.mul_add] <;> omega

def youngRows : List Bool → List Nat
  | [] => []
  | false :: w => youngRows w
  | true :: w => w.count false :: youngRows w

/-- Each row counts holes after a particle, giving a diagram inside the m × z box. -/
theorem youngArea (w : List Bool) :
    (youngRows w).sum = inversions w ∧ (youngRows w).length = w.count true ∧
    (youngRows w).Pairwise (· ≥ ·) ∧ ∀ a ∈ youngRows w, a ≤ w.count false := by
  induction w with
  | nil => simp [youngRows, inversions]
  | cons b w ih =>
    cases b <;> simp [youngRows, inversions, List.pairwise_cons, ih] <;> grind

theorem localInversion (u v : List Bool) :
    inversions (u ++ true :: false :: v) = inversions (u ++ false :: true :: v) + 1 := by
  induction u with
  | nil => simp [inversions]; omega
  | cons b u ih =>
    cases b <;> simp [inversions, ih] <;> omega

/-- Detailed balance for right and left exchanges at rates p and r p. -/
theorem localBalance (u v : List Bool) (r p : Rat) :
    r ^ inversions (u ++ true :: false :: v) * p =
    r ^ inversions (u ++ false :: true :: v) * (r*p) := by
  rw [localInversion, Rat.pow_succ, Rat.mul_assoc]

/-- Enumerate words by vacancies z and particles m, separating the two first bits. -/
def words : Nat → Nat → List (List Bool)
  | 0, 0 => [[]]
  | z+1, 0 => (words z 0).map (false :: ·)
  | 0, m+1 => (words 0 m).map (true :: ·)
  | z+1, m+1 =>
    (words z (m+1)).map (false :: ·) ++ (words (z+1) m).map (true :: ·)

theorem wordsMem (z m : Nat) (w : List Bool) :
    w ∈ words z m ↔ w.count false = z ∧ w.count true = m := by
  fun_induction words z m generalizing w <;>
    cases w with
    | nil => simp
    | cons b w => cases b <;> simp [List.mem_map, *] <;> grind

private theorem nodupConsMap (b : Bool) {ws : List (List Bool)} (h : ws.Nodup) :
    (ws.map (b :: ·)).Nodup := by
  exact List.pairwise_map.mpr (h.imp (by simp))

theorem wordsNodup (z m : Nat) : (words z m).Nodup := by
  fun_induction words z m with
  | case1 => simp
  | case2 z ih => exact nodupConsMap _ ih
  | case3 m ih => exact nodupConsMap _ ih
  | case4 z m ih jh =>
    rw [List.nodup_append]
    refine ⟨nodupConsMap _ ih, nodupConsMap _ jh, ?_⟩
    simp

def partition (r : Rat) (z m : Nat) : Rat :=
  ((words z m).map (fun w => r ^ inversions w)).sum

private theorem sumScale (ws : List (List Bool)) (f : List Bool → Rat) (a : Rat) :
    (ws.map (fun w => a * f w)).sum = a * (ws.map f).sum := by
  induction ws <;> simp [*, Rat.mul_add]

private theorem weightTrue (r : Rat) (z m : Nat) :
    (((words z m).map (true :: ·)).map (fun w => r ^ inversions w)).sum =
      r^z * partition r z m := by
  rw [List.map_map, partition, ← sumScale]
  congr 1
  apply List.map_inj_left.mpr
  intro w hw
  simp [inversions, ((wordsMem z m w).mp hw).1, Lean.Grind.Semiring.pow_add]

/-- Splitting by the first bit gives the Gaussian binomial recursion. -/
theorem qBinomialRecursion (r : Rat) (z m : Nat) :
    partition r (z+1) (m+1) = partition r z (m+1) + r^(z+1) * partition r (z+1) m := by
  rw [partition, words, List.map_append, List.sum_append, weightTrue, List.map_map]
  rfl

theorem partitionEdges (r : Rat) (z m : Nat) :
    partition r z 0 = 1 ∧ partition r 0 m = 1 := by
  constructor
  · induction z with
    | zero => simp [partition, words, inversions, Rat.add_zero]
    | succ z ih =>
      rw [partition, words, List.map_map]
      exact ih
  · induction m with
    | zero => simp [partition, words, inversions, Rat.add_zero]
    | succ m ih => rw [partition, words, weightTrue, Rat.pow_zero, Rat.one_mul, ih]

/-- Finite Euler product, including its empty value. -/
def euler (s : Rat) : Nat → Rat
  | 0 => 1
  | m+1 => euler s m * (1-s^(m+1))

/-- The finite Gaussian binomial product with denominators cleared. -/
theorem qBinomialProduct (r : Rat) (z m : Nat) :
    partition r z m * euler r z * euler r m = euler r (z+m) := by
  induction z generalizing m with
  | zero =>
    rw [(partitionEdges r 0 m).2, euler, Nat.zero_add]
    grind
  | succ z ih =>
    induction m with
    | zero =>
      rw [(partitionEdges r (z+1) 0).1, euler, Nat.add_zero]
      grind
    | succ m jh =>
      specialize ih (m+1)
      rw [show z+1+m = z+(m+1) by omega] at jh
      rw [euler.eq_2 r m] at ih
      rw [euler.eq_2 r z] at jh
      rw [qBinomialRecursion, euler.eq_2 r z, euler.eq_2 r m,
        show z+1+(m+1) = (z+1+m).succ by omega, euler.eq_2 r (z+1+m),
        show z+1+m = z+(m+1) by omega,
        show z+(m+1)+1 = (z+1)+(m+1) by omega, Lean.Grind.Semiring.pow_add]
      grind

private theorem powMono {s : Rat} (hs : 0 < s) (h1 : s < 1) {m n : Nat} (hm : m ≤ n) :
    s^n ≤ s^m := by
  induction hm with
  | refl => exact Rat.le_refl
  | @step n _ ih =>
    have h := Rat.mul_lt_mul_of_pos_left h1 (Rat.pow_pos (n := n) hs)
    rw [Rat.pow_succ]
    grind

private theorem eulerPos {s : Rat} (hs : 0 < s) (h1 : s < 1) (m : Nat) :
    0 < euler s m := by
  induction m with
  | zero => rw [euler]; decide +kernel
  | succ m ih =>
    have hh := powMono hs h1 (show 1 ≤ m+1 by omega)
    rw [Rat.pow_one] at hh
    rw [euler]
    exact Rat.mul_pos ih (by grind)

private theorem eulerMono {s : Rat} (hs : 0 < s) (h1 : s < 1) {m n : Nat} (hm : m ≤ n) :
    euler s n ≤ euler s m := by
  induction hm with
  | refl => exact Rat.le_refl
  | @step n _ ih =>
    have h := Rat.mul_pos (eulerPos hs h1 n) (Rat.pow_pos (n := n+1) hs)
    rw [euler]
    grind

theorem partitionBounds {s : Rat} (hs : 0 < s) (h1 : s < 1) (z m : Nat) :
    1 ≤ partition s z m ∧ euler s z * partition s z m ≤ 1 := by
  induction z generalizing m with
  | zero => rw [(partitionEdges s 0 m).2, euler]; grind
  | succ z ih =>
    induction m with
    | zero =>
      have := eulerMono hs h1 (Nat.zero_le (z+1))
      rw [euler] at this
      rw [(partitionEdges s (z+1) 0).1]
      grind
    | succ m jh =>
      rw [qBinomialRecursion]
      specialize ih (m+1)
      have hp := Rat.pow_pos (n := z+1) hs
      have ha := Rat.mul_pos hp (show 0 < partition s (z+1) m by grind)
      have hb := Rat.mul_le_mul_of_nonneg_left jh.2 (Rat.le_of_lt hp)
      have hc := Rat.mul_le_mul_of_nonneg_left ih.2
        (show 0 ≤ 1-s^(z+1) by
          have := powMono hs h1 (show 0 ≤ z+1 by omega)
          rw [Rat.pow_zero] at this
          grind)
      rw [euler] at hb ⊢
      grind

private theorem dampedLinear {s : Rat} (hs : 0 < s) (h1 : s < 1) (n : Nat) :
    (1 + (n : Rat)*(1-s))*s^n ≤ 1 := by
  induction n with
  | zero => simp; grind
  | succ n ih =>
    have hn : 0 < (n : Rat)+1 := by
      have : 0 ≤ (n : Rat) := Rat.natCast_nonneg
      grind
    have hu : 0 < 1-s := by grind
    have := Rat.mul_pos (Rat.mul_pos hn (Rat.mul_pos hu hu)) (Rat.pow_pos (n := n) hs)
    rw [Rat.natCast_add, Rat.natCast_ofNat, Rat.pow_succ]
    grind

/-- The cutoff uses only s, never the box dimensions. -/
theorem eulerCutoff {s : Rat} (hs : 0 < s) (h1 : s < 1) :
    ∃ k : Nat, 2*s^(k+1) ≤ 1-s := by
  let x : Rat := 2 / ((1-s)*(1-s))
  let n := x.ceil.toNat
  have hn : x ≤ (n : Rat) := by
    rw [← Rat.intCast_natCast]
    exact Rat.le_trans Rat.le_ceil (Rat.intCast_le_intCast.mpr (by unfold n; omega))
  refine ⟨n, ?_⟩
  have hu : 0 < 1-s := by grind
  have huu := Rat.mul_pos hu hu
  have ha := Rat.mul_le_mul_of_nonneg_right hn (Rat.le_of_lt huu)
  unfold x at ha
  rw [Rat.div_mul_cancel (by grind)] at ha
  have hp := Rat.pow_pos (n := n) hs
  have hb := Rat.mul_le_mul_of_nonneg_right ha (Rat.le_of_lt hp)
  have hc := Rat.mul_le_mul_of_nonneg_right (dampedLinear hs h1 n) (Rat.le_of_lt hu)
  have hd := Rat.mul_pos hu hp
  have he := powMono hs h1 (Nat.le_succ n)
  grind

private theorem eulerRemainder {s : Rat} (hs : 0 < s) (h1 : s < 1)
    {k z : Nat} (h : k ≤ z) :
    euler s k * (1-s - s^(k+1) + s^(z+1)) ≤ euler s z * (1-s) := by
  induction h with
  | refl => grind
  | @step z hz ih =>
    have ha := Rat.mul_le_mul_of_nonneg_right (eulerMono hs h1 hz)
      (Rat.le_of_lt (Rat.mul_pos (Rat.pow_pos (n := z+1) hs) (show 0 < 1-s by grind)))
    rw [euler, Rat.pow_succ s (z+1)]
    grind

theorem eulerLower {s : Rat} (hs : 0 < s) (h1 : s < 1) {k : Nat} (hk : 2*s^(k+1) ≤ 1-s)
    (z : Nat) : euler s k ≤ 2 * euler s z := by
  have hp := eulerPos hs h1 k
  by_cases h : k ≤ z
  · have hrem := eulerRemainder hs h1 h
    have ha := Rat.mul_le_mul_of_nonneg_left hk (Rat.le_of_lt hp)
    have hb := Rat.mul_pos hp (Rat.pow_pos (n := z+1) hs)
    apply Rat.le_of_mul_le_mul_right (c := 1-s) _ (by grind)
    grind
  · have := eulerMono hs h1 (show z ≤ k by omega)
    grind

theorem uniformPartition {s : Rat} (hs : 0 < s) (h1 : s < 1) {k : Nat} (hk : 2*s^(k+1) ≤ 1-s)
    (z m : Nat) : partition s z m ≤ 2 / euler s k := by
  have h := partitionBounds hs h1 z m
  have ha := Rat.mul_le_mul_of_nonneg_right (eulerLower hs h1 hk z)
    (show 0 ≤ partition s z m by grind)
  have hp := eulerPos hs h1 k
  apply Rat.le_of_mul_le_mul_right (c := euler s k) _ hp
  rw [Rat.div_mul_cancel (by grind)]
  grind

private theorem dampedSquare {t : Rat} (ht : 0 < t) (h1 : t < 1) (n : Nat) :
    (n : Rat)^2 * t^n ≤ 2 / (1-t)^2 := by
  have hu : 0 < 1-t := by grind
  have hsq : 0 < (1-t)^2 := by rw [Rat.pow_succ, Rat.pow_one]; exact Rat.mul_pos hu hu
  have h : (2 + 2*(n : Rat)*(1-t) + (n : Rat)^2*(1-t)^2) * t^n ≤ 2 := by
    induction n with
    | zero => simp; grind
    | succ n ih =>
      have hn : 0 < (n : Rat)+1 := by
        have : 0 ≤ (n : Rat) := Rat.natCast_nonneg
        grind
      have ha := Rat.mul_pos hsq (Rat.pow_pos (n := n) ht)
      have hb := Rat.mul_pos ha (Rat.mul_pos (Rat.mul_pos hn hn) hu)
      rw [Rat.natCast_add, Rat.natCast_ofNat, Rat.pow_succ t n]
      grind
  apply Rat.le_of_mul_le_mul_right (c := (1-t)^2) _ hsq
  rw [Rat.div_mul_cancel ((Rat.lt_iff_le_and_ne.mp hsq).2.symm)]
  have hp := Rat.pow_pos (n := n) ht
  have := Rat.mul_nonneg (Rat.natCast_nonneg (a := n)) (Rat.le_of_lt (Rat.mul_pos hu hp))
  grind

def energyAverage (r : Rat) (z m : Nat) (f : Nat → Rat) : Rat :=
  ((words z m).map (fun w => f (inversions w) * r^inversions w)).sum / partition r z m

private theorem energyComparison {r s : Rat} (hr : 0 < r) (hrs : r < s) (hs : s < 1)
    {k : Nat} (hk : 2*s^(k+1) ≤ 1-s) (z m : Nat) {f : Nat → Rat} {a : Rat} (ha : 0 ≤ a)
    (hf : ∀ n, f n * (r/s)^n ≤ a) :
    energyAverage r z m f ≤ a * (2 / euler s k) := by
  have hs0 : 0 < s := by grind
  have compare (ws : List (List Bool)) :
      (ws.map (fun w => f (inversions w) * r^inversions w)).sum ≤
      a * (ws.map (fun w => s^inversions w)).sum := by
    induction ws with
    | nil => simp
    | cons w ws ih =>
      have he (n : Nat) : (r/s)^n * s^n = r^n := by
        induction n with
        | zero => simp
        | succ n ih =>
          rw [Rat.pow_succ, Rat.pow_succ, Rat.pow_succ]
          have := Rat.div_mul_cancel (a := r) (b := s) (by grind)
          grind
      have h := Rat.mul_le_mul_of_nonneg_right (hf (inversions w))
        (Rat.le_of_lt (Rat.pow_pos (n := inversions w) hs0))
      rw [Rat.mul_assoc, he] at h
      simp only [List.map_cons, List.sum_cons, Rat.mul_add]
      grind
  have h1 := (partitionBounds hr (by grind) z m).1
  have h2 := (partitionBounds hs0 hs z m).1
  have h3 := uniformPartition hs0 hs hk z m
  have h4 := Rat.mul_le_mul_of_nonneg_left h3 ha
  have h5 := Rat.mul_le_mul_of_nonneg_left h1
    (Rat.mul_nonneg ha (show 0 ≤ 2 / euler s k by grind))
  apply Rat.le_of_mul_le_mul_right (c := partition r z m) _ (by grind)
  rw [energyAverage, Rat.div_mul_cancel (by grind)]
  apply Rat.le_trans (compare (words z m))
  change a * partition s z m ≤ _
  grind

/-- The same finite Euler constant bounds normalized tails and the second moment,
    uniformly in both the number of vacancies and the number of particles. -/
theorem uniformEnergyBounds {r s : Rat} (hr : 0 < r) (hrs : r < s) (hs : s < 1)
    {k : Nat} (hk : 2*s^(k+1) ≤ 1-s) (z m b : Nat) :
    energyAverage r z m (fun n => if b ≤ n then 1 else 0) ≤ (r/s)^b * (2 / euler s k) ∧
    energyAverage r z m (fun n => (n : Rat)^2) ≤ (2 / (1-r/s)^2) * (2 / euler s k) := by
  have hs0 : 0 < s := by grind
  have ht : 0 < r/s := (Rat.lt_div_iff hs0).mpr (by grind)
  have h1 : r/s < 1 := (Rat.div_lt_iff hs0).mpr (by grind)
  constructor
  · have hp := Rat.le_of_lt (Rat.pow_pos (n := b) ht)
    apply energyComparison hr hrs hs hk z m hp
    intro n
    split
    · rw [Rat.one_mul]; exact powMono ht h1 (by assumption)
    · rw [Rat.zero_mul]; exact hp
  · have hu : 0 < 1-r/s := by grind
    have hp : 0 < (1-r/s)^2 := by rw [Rat.pow_succ, Rat.pow_one]; exact Rat.mul_pos hu hu
    have ha : 0 < 2 / (1-r/s)^2 := (Rat.lt_div_iff hp).mpr (by grind)
    exact energyComparison hr hrs hs hk z m (Rat.le_of_lt ha) (dampedSquare ht h1)

end GhostOpen.Emergence
