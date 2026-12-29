/- Four-state cycle inequality and resolvent power comparison in `4C. -/
namespace GhostOpen.Four

structure Values where
  a : Rat
  b : Rat
  c : Rat
  d : Rat

/-- A shorter directed cycle repeats its final vertex to fill four slots. -/
def form (x z : Values) :=
  x.a*(z.a-z.b) + x.b*(z.b-z.c) + x.c*(z.c-z.d) + x.d*(z.d-z.a)

def energy (x : Values) := form x x

private theorem square (x : Rat) : 0 ≤ x^2 := Lean.Grind.OrderedRing.sq_nonneg

theorem cycle (x z : Values) : 2 * form x z ≤ energy x + 2 * energy z := by
  let m := (x.a+x.b+x.c+x.d)/4
  have h0 := square (z.a-z.b-x.a+m)
  have h1 := square (z.b-z.c-x.b+m)
  have h2 := square (z.c-z.d-x.c+m)
  have h3 := square (z.d-z.a-x.d+m)
  have h4 := square (x.a-x.b+x.c-x.d)
  unfold energy form
  dsimp [m] at h0 h1 h2 h3
  grind

structure Term where
  weight : Rat
  x : Values
  z : Values

def valid (s : List Term) := ∀ t ∈ s, 0 ≤ t.weight
def dc (s : List Term) := (s.map fun t => t.weight * energy t.z).sum
def power (s : List Term) := (s.map fun t => t.weight * form t.x t.z).sum
def realEnergy (s : List Term) := (s.map fun t => t.weight * energy t.x).sum

theorem sumBound {s : List Term} (hs : valid s) :
    2 * power s ≤ realEnergy s + 2 * dc s := by
  induction s with
  | nil => simp [power, realEnergy, dc] <;> grind
  | cons t ts ih =>
    simp only [valid, List.forall_mem_cons] at hs
    specialize ih hs.2
    have h := Rat.mul_le_mul_of_nonneg_left (cycle t.x t.z) hs.1
    simp only [power, realEnergy, dc, List.map_cons, List.sum_cons] at ih ⊢
    grind

/-- For nonzero frequency, the imaginary potential has strictly positive energy. -/
theorem ceiling {s : List Term} (hs : valid s) (hd : 0 < dc s)
    (hy : realEnergy s < power s) : power s / dc s < 2 := by
  apply (Rat.div_lt_iff hd).mpr
  have h := sumBound hs
  grind

/-- Bipolar cycle at K=8, r=1, ω=4. The half-powers are 1/144 and 1/81. -/
def witness : List Term :=
  [⟨4/9, ⟨1/9, 0, -1/9, 0⟩, ⟨1/16, -1/16, -1/16, 1/16⟩⟩]

theorem exampleRatio :
    valid witness ∧ dc witness = 1/144 ∧ power witness = 1/81 ∧
    realEnergy witness < power witness ∧ power witness / dc witness = 16/9 := by
  constructor
  · simp only [valid, witness, List.forall_mem_cons, List.not_mem_nil]
    grind
  · decide +kernel

end GhostOpen.Four
