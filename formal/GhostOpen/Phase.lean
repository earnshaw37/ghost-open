/- Channel phase cancellation in §3B. -/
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

end GhostOpen.Phase
