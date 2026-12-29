/- Finite spectral form of the equilibrium cross-response bound in §1B. -/
namespace GhostOpen.Adaptation

/-- Modal weight, eigenvalue of the propagator, and two centered coordinates. -/
structure Mode where
  w : Rat
  p : Rat
  x : Rat
  y : Rat

def Mode.valid (m : Mode) := 0 ≤ m.w ∧ 0 ≤ m.p ∧ m.p ≤ 1

abbrev Spectrum := List Mode

def valid (s : Spectrum) := ∀ m ∈ s, m.valid

def varX (s : Spectrum) := (s.map fun m => m.w * m.x^2).sum
def varY (s : Spectrum) := (s.map fun m => m.w * m.y^2).sum
def ρ (s : Spectrum) := (s.map fun m => m.w * m.x * m.y).sum
def F (s : Spectrum) := (s.map fun m => m.w * m.x * m.y * (1 - m.p)).sum

private theorem square (x : Rat) : 0 ≤ x^2 := Lean.Grind.OrderedRing.sq_nonneg

/-- The two slacks are sums of weighted squares of x+y and x-y. -/
theorem unnormalized {s : Spectrum} (hs : valid s) :
    2*ρ s - varX s - varY s ≤ 4*F s ∧ 4*F s ≤ 2*ρ s + varX s + varY s := by
  induction s with
  | nil => simp [varX, varY, ρ, F] <;> grind
  | cons m ms ih =>
    simp only [valid, List.forall_mem_cons] at hs
    obtain ⟨⟨hw, hp, hp'⟩, hms⟩ := hs
    specialize ih hms
    have hq : 0 ≤ 1 - m.p := by grind
    have a := Rat.mul_nonneg hw (Rat.mul_nonneg hp (square (m.x + m.y)))
    have b := Rat.mul_nonneg hw (Rat.mul_nonneg hq (square (m.x - m.y)))
    have c := Rat.mul_nonneg hw (Rat.mul_nonneg hp (square (m.x - m.y)))
    have d := Rat.mul_nonneg hw (Rat.mul_nonneg hq (square (m.x + m.y)))
    simp only [varX, varY, ρ, F, List.map_cons, List.sum_cons] at ih ⊢
    grind

theorem envelope {s : Spectrum} (hs : valid s) (hx : varX s = 1) (hy : varY s = 1) :
    (ρ s - 1)/2 ≤ F s ∧ F s ≤ (ρ s + 1)/2 := by
  have h := unnormalized hs
  grind

private theorem absBounds (x : Rat) : -x.abs ≤ x ∧ x ≤ x.abs := by
  rcases Rat.le_total (a := 0) (b := x) with hx | hx
  · rw [Rat.abs_of_nonneg hx]; grind
  · rw [Rat.abs_of_nonpos hx]; grind

theorem magnitude {s : Spectrum} (hs : valid s) (hx : varX s = 1) (hy : varY s = 1) :
    (F s).abs ≤ (1 + (ρ s).abs)/2 := by
  have h := envelope hs hx hy
  have hr := absBounds (ρ s)
  rcases Rat.le_total (a := 0) (b := F s) with hf | hf
  · rw [Rat.abs_of_nonneg hf]; grind
  · rw [Rat.abs_of_nonpos hf]; grind

theorem zeroCorrelation {s : Spectrum} (hs : valid s) (hx : varX s = 1)
    (hy : varY s = 1) (hr : ρ s = 0) : (F s).abs ≤ 1/2 := by
  have h := magnitude hs hx hy
  rw [hr, Rat.abs_zero, Rat.add_zero] at h
  exact h

/-- Symmetric spin transition kernel with uniform stationary law. -/
def spin (p : Rat) (i j : Bool) : Rat := if i = j then (1 + p)/2 else (1 - p)/2

theorem reversibleSpin {p : Rat} (hp : 0 ≤ p) (hp' : p ≤ 1) (i j : Bool) :
    0 ≤ spin p i j ∧ spin p i j = spin p j i ∧
    spin p i i + spin p i (!i) = 1 ∧ spin p i i - spin p i (!i) = p := by
  cases i <;> cases j <;> simp [spin] <;> grind

def pair (p q : Rat) (i j k l : Bool) := spin p i k * spin q j l

/-- A product of two spin kernels realizes the two diagonal factors.
The last two sums test the signs of the two spins relative to their initial signs. -/
theorem reversiblePair {p q : Rat} (hp : 0 ≤ p) (hp' : p ≤ 1) (hq : 0 ≤ q) (hq' : q ≤ 1)
    (i j k l : Bool) :
    0 ≤ pair p q i j k l ∧ pair p q i j k l = pair p q k l i j ∧
    let a := pair p q i j i j
    let b := pair p q i j i (!j)
    let c := pair p q i j (!i) j
    let d := pair p q i j (!i) (!j)
    a+b+c+d = 1 ∧ a+b-c-d = p ∧ a-b+c-d = q := by
  obtain ⟨h1, h2, h3, h4⟩ := reversibleSpin hp hp' i k
  obtain ⟨g1, g2, g3, g4⟩ := reversibleSpin hq hq' j l
  unfold pair
  refine ⟨Rat.mul_nonneg h1 g1, by rw [h2, g2], ?_⟩
  grind

/-- The weights absorb the squared amplitudes of two independent spins. -/
def twoMode (r ε : Rat) : Spectrum :=
  [⟨(1+r)/2, ε, 1, 1⟩, ⟨(1-r)/2, 1-ε, 1, -1⟩]

/-- Exchanging the two propagator factors exchanges the near-extremizers. -/
theorem sharp (r ε : Rat) (hr : -1 ≤ r) (hr' : r ≤ 1) (he : 0 ≤ ε) (he' : ε ≤ 1) :
    valid (twoMode r ε) ∧ valid (twoMode r (1-ε)) ∧
    varX (twoMode r ε) = 1 ∧ varY (twoMode r ε) = 1 ∧ ρ (twoMode r ε) = r ∧
    varX (twoMode r (1-ε)) = 1 ∧ varY (twoMode r (1-ε)) = 1 ∧ ρ (twoMode r (1-ε)) = r ∧
    F (twoMode r ε) = (r + 1)/2 - ε ∧ F (twoMode r (1-ε)) = (r - 1)/2 + ε := by
  simp only [valid, Mode.valid, twoMode, varX, varY, ρ, F, List.forall_mem_cons,
    List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, List.not_mem_nil]
  grind

end GhostOpen.Adaptation
