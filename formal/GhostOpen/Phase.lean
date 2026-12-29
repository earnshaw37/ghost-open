/- Channel phase cancellation in §3B and finite-window loop identities. -/
namespace GhostOpen.Phase

/-- Complex number with rational real and imaginary parts. -/
structure C where
  re : Rat
  im : Rat

def mul (a b : C) : C := ⟨a.re*b.re - a.im*b.im, a.re*b.im + a.im*b.re⟩
instance : Mul C := ⟨mul⟩

def conj (z : C) : C := ⟨z.re, -z.im⟩
def normSq (z : C) : Rat := z.re^2 + z.im^2

theorem cycle (a b c : C) :
    (a * conj b) * (b * conj c) * (c * conj a) = ⟨normSq a * normSq b * normSq c, 0⟩ := by
  change mul (mul (mul a (conj b)) (mul b (conj c))) (mul c (conj a)) = _
  simp only [mul, conj, normSq, C.mk.injEq]
  grind

theorem gainNonnegative (a b c : C) : 0 ≤ normSq a * normSq b * normSq c := by
  have h (z : C) : 0 ≤ normSq z :=
    Rat.add_nonneg Lean.Grind.OrderedRing.sq_nonneg Lean.Grind.OrderedRing.sq_nonneg
  exact Rat.mul_nonneg (Rat.mul_nonneg (h a) (h b)) (h c)

private def scale (q : Rat) (z : C) : C := ⟨z.re * q, z.im * q⟩

private theorem mul_scale (q r : Rat) (x y : C) :
    scale q x * scale r y = scale (q*r) (x*y) := by
  change mul (scale q x) (scale r y) = scale (q*r) (mul x y)
  simp only [scale, mul, C.mk.injEq]
  grind

/-- Cross-periodogram entry a · conj(b) / L at one frequency in one window. -/
def edge (L : Rat) (a b : C) := scale L⁻¹ (a * conj b)

/-- A rank-one periodogram always gives a nonnegative real loop. -/
theorem singleWindow (a b c : C) {L : Rat} (hL : 0 < L) :
    let p := edge L a b * edge L b c * edge L c a
    p.re = normSq a * normSq b * normSq c / L^3 ∧ p.im = 0 ∧ 0 ≤ p.re := by
  have inv : L⁻¹ * L⁻¹ * L⁻¹ = (L^3)⁻¹ := by grind
  simp only [edge, mul_scale, cycle, inv]
  simp only [scale, Rat.zero_mul, Rat.div_def, true_and]
  exact Rat.mul_nonneg (gainNonnegative a b c)
    (Rat.le_of_lt (Rat.inv_pos.mpr (Rat.pow_pos hL)))

instance : Zero C := ⟨⟨0, 0⟩⟩
instance : OfNat C 2 := ⟨⟨2, 0⟩⟩
instance : Add C := ⟨fun x y => ⟨x.re + y.re, x.im + y.im⟩⟩
instance : Sub C := ⟨fun x y => ⟨x.re - y.re, x.im - y.im⟩⟩

private theorem zero_def : (0 : C) = ⟨0, 0⟩ := rfl
private theorem two_def : (2 : C) = ⟨2, 0⟩ := rfl
private theorem add_def (x y : C) : x + y = ⟨x.re + y.re, x.im + y.im⟩ := rfl
private theorem sub_def (x y : C) : x - y = ⟨x.re - y.re, x.im - y.im⟩ := rfl
private theorem mul_def (x y : C) : x * y = mul x y := rfl

variable {ι : Type} {n : Nat}

private theorem sum_add (s : List ι) (f g : ι → C) :
    (s.map fun i => f i + g i).sum = (s.map f).sum + (s.map g).sum := by
  induction s <;> simp <;> grind [= add_def, = zero_def]

private theorem sum_sub (s : List ι) (f g : ι → C) :
    (s.map fun i => f i - g i).sum = (s.map f).sum - (s.map g).sum := by
  induction s <;> simp <;> grind [= add_def, = sub_def, = zero_def]

private theorem sum_mul (s : List ι) (f : ι → C) (x : C) :
    (s.map fun i => f i * x).sum = (s.map f).sum * x := by
  induction s <;> simp <;> grind [= add_def, = mul_def, mul, = zero_def]

private theorem mul_sum (s : List ι) (x : C) (f : ι → C) :
    (s.map fun i => x * f i).sum = x * (s.map f).sum := by
  induction s <;> simp <;> grind [= add_def, = mul_def, mul, = zero_def]

private theorem sum_omit [DecidableEq ι] {s : List ι} (hs : s.Nodup) (i : ι) (f : ι → C) :
    (s.map fun j => if i ≠ j then f j else 0).sum =
      if i ∈ s then (s.map f).sum - f i else (s.map f).sum := by
  induction s with
  | nil => simp
  | cons x xs ih =>
    obtain ⟨hx, ht⟩ := List.nodup_cons.mp hs
    simp only [List.map_cons, List.sum_cons, ih ht, List.mem_cons]
    grind [= add_def, = sub_def, = zero_def]

/-- Sum over all n window indices. Values at distinct indices may coincide. -/
def total (f : Fin n → C) := ((List.finRange n).map f).sum

private theorem omitIndex (i : Fin n) (f : Fin n → C) :
    total (fun j => if i ≠ j then f j else 0) = total f - f i := by
  unfold total
  rw [sum_omit (List.nodup_finRange n), ite_eq_left (List.mem_finRange i)]

/-- The sum is over ordered triples of pairwise distinct window indices. -/
def tripleSum (A B D : Fin n → C) : C :=
  total fun i => total fun j => total fun k =>
    if i ≠ j ∧ i ≠ k ∧ j ≠ k then A i * B j * D k else 0

/-- Fix the first two indices, then omit them from the third sum. -/
private theorem sumThird (A B D : Fin n → C) (i j : Fin n) :
    total (fun k => if i ≠ j ∧ i ≠ k ∧ j ≠ k then A i * B j * D k else 0) =
      if i ≠ j then A i * B j * (total D - D i - D j) else 0 := by
  let w := if i ≠ j then A i * B j else 0
  have eq : (fun k => if i ≠ j ∧ i ≠ k ∧ j ≠ k then A i * B j * D k else 0) =
      fun k => if j ≠ k then (if i ≠ k then w * D k else 0) else 0 := by
    funext k
    unfold w
    grind [= zero_def, = mul_def, mul]
  rw [eq, omitIndex, omitIndex]
  unfold total
  rw [mul_sum]
  unfold w
  grind [= zero_def, = mul_def, mul, = sub_def]

/-- Omitting j = i now removes a term containing two copies of −D i. -/
private theorem sumSecond (A B D : Fin n → C) (i : Fin n) :
    total (fun j => if i ≠ j then A i * B j * (total D - D i - D j) else 0) =
      A i * total B * total D - (A i * B i) * total D - (A i * D i) * total B -
      total (fun j => B j * D j) * A i + 2 * (A i * B i * D i) := by
  rw [omitIndex]
  have eq : (fun j => A i * B j * (total D - D i - D j)) =
      fun j => A i * (B j * (total D - D i) - B j * D j) := by
    funext j
    simp only [mul_def, mul, sub_def, C.mk.injEq]
    grind
  rw [eq]
  unfold total
  rw [mul_sum, sum_sub, sum_mul]
  simp only [mul_def, mul, sub_def, add_def, two_def, C.mk.injEq]
  grind

/-- Inclusion-exclusion reduces the ordered triple sum to seven single sums. -/
theorem distinctTriples (A B D : Fin n → C) :
    tripleSum A B D = total A * total B * total D -
      total (fun i => A i * B i) * total D -
      total (fun i => A i * D i) * total B -
      total (fun i => B i * D i) * total A +
      2 * total (fun i => A i * B i * D i) := by
  simp only [tripleSum, sumThird, sumSecond]
  simp only [total, sum_add, sum_sub, sum_mul, mul_sum]

end GhostOpen.Phase
