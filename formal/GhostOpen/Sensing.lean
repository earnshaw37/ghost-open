/- Marginal-rate sensing and feedback ceilings in §2. -/
namespace GhostOpen.Sensing

open Lean.Grind Std
open OrderedRing

attribute [local instance] Semiring.natCast

/- An ordered field permits the same algebra for rationals and for positive
   roots that need not be rational. -/
variable {F : Type} [Field F] [LE F] [LT F] [LawfulOrderLT F] [IsLinearOrder F]
  [OrderedRing F]

def Bdist (k : Nat) (q : F) := 1 + (k : F)*(q-1)
def Bpool (k : Nat) (q : F) := q^k
def jdist (k : Nat) (q r : F) := 1 + (k : F)*r*(q-1)/(q+r)
def jpool (k : Nat) (Q r : F) := Q*(1+(k : F)*r)/(Q+(k : F)*r)

theorem strictBernoulli {u : F} {k : Nat} (hu : 0 < u) (hk : 2 ≤ k) :
    1 + (k : F)*u < (1+u)^k := by
  obtain ⟨n, rfl⟩ := Nat.exists_eq_add_of_le hk
  clear hk
  induction n with
  | zero =>
    have := mul_pos hu hu
    grind
  | succ n ih =>
    have h := mul_lt_mul_of_pos_right ih (show 0 < 1+u by grind)
    have hn : 0 < ((2+n : Nat) : F) := by
      have := natCast_nonneg (R := F) (a := n)
      grind
    have := mul_pos hn (mul_pos hu hu)
    rw [show 2+n.succ = (2+n)+1 by omega, Semiring.pow_succ, Semiring.natCast_succ]
    grind

theorem ceilingGap {q : F} {k : Nat} (hq : 1 < q) (hk : 2 ≤ k) :
    Bdist k q < Bpool k q := by
  have h := strictBernoulli (u := q-1) (by grind) hk
  rw [show 1+(q-1) = q by grind] at h
  exact h

private theorem cross {a b c d : F} (hb : 0 < b) (hd : 0 < d) (h : a*d < c*b) :
    a/b < c/d := by
  apply (Field.IsOrdered.mul_lt_mul_iff_of_pos_right hb).mp
  rw [Field.div_mul_cancel (Preorder.ne_of_gt hb)]
  apply (Field.IsOrdered.mul_lt_mul_iff_of_pos_right hd).mp
  rw [Semiring.mul_assoc, CommSemiring.mul_comm b, ← Semiring.mul_assoc,
    Field.div_mul_cancel (Preorder.ne_of_gt hd)]
  exact h

/-- At fixed total budget Q = q^k, pooling improves static precision. -/
theorem precisionGap {q r : F} {k : Nat} (hq : 1 < q) (hr : 0 < r) (hk : 2 ≤ k) :
    jdist k q r < jpool k (q^k) r := by
  have h : 1 + (k : F)*(q-1) < q^k := ceilingGap hq hk
  have hk' : 1 < (k : F) := by
    rw [← Semiring.natCast_one]
    exact natCast_lt_natCast_of_lt _ _ hk
  have hq' := mul_pos (show 0 < (k : F)-1 by grind) (show 0 < q-1 by grind)
  have hkr := mul_pos (show 0 < (k : F) by grind) hr
  have hd : 0 < q^k+(k : F)*r := by grind
  have hp : jpool k (q^k) r = 1 + (k : F)*r*(q^k-1)/(q^k+(k : F)*r) := by
    unfold jpool
    have := Field.mul_inv_cancel (Preorder.ne_of_gt hd)
    simp only [Field.div_eq_mul_inv]
    grind
  rw [hp, jdist]
  apply (OrderedAdd.add_lt_right_iff _).mp
  apply cross (by grind) hd
  have hgap := mul_pos hr (show 0 < q^k-1-(k : F)*(q-1) by grind)
  have := mul_pos hkr (show 0 < q^k-q+r*(q^k-1-(k : F)*(q-1)) by grind)
  grind

/-- The two-cell channel uses q, the single channel uses q². -/
theorem firstStep {q r : F} (hq : 1 < q) (hr : 0 < r) :
    jdist 2 q r - jdist 1 (q^2) r =
      r*(q-1)^2*(q-r)/((q+r)*(q^2+r)) := by
  have hs : 0 ≤ q^2 := sq_nonneg
  have h1 := Field.mul_inv_cancel (show q+r ≠ 0 by grind)
  have h2 := Field.mul_inv_cancel (show q^2+r ≠ 0 by grind)
  simp only [jdist, Field.div_eq_mul_inv, Field.inv_mul]
  grind

theorem firstStepSign {q r : F} (hq : 1 < q) (hr : 0 < r) :
    (jdist 1 (q^2) r < jdist 2 q r ↔ r < q) ∧
    (jdist 1 (q^2) r = jdist 2 q r ↔ r = q) ∧
    (jdist 2 q r < jdist 1 (q^2) r ↔ q < r) := by
  have hs : 0 ≤ q^2 := sq_nonneg
  have hu := show 0 < q-1 by grind
  have hc := mul_pos (mul_pos hr (mul_pos hu hu))
    (Field.IsOrdered.inv_pos_iff.mpr
      (mul_pos (show 0 < q+r by grind) (show 0 < q^2+r by grind)))
  have h := firstStep hq hr
  rw [Field.div_eq_mul_inv] at h
  rcases LinearOrder.trichotomy q r with h' | h' | h'
  · have := mul_pos hc (show 0 < r-q by grind)
    grind
  · grind
  · have := mul_pos hc (show 0 < q-r by grind)
    grind

/-- Taking q as the four-cell factor gives the equivalent q²-r threshold. -/
theorem firstStepSignSquared {q r : F} (hq : 1 < q) (hr : 0 < r) :
    (jdist 1 (q^4) r < jdist 2 (q^2) r ↔ r < q^2) ∧
    (jdist 1 (q^4) r = jdist 2 (q^2) r ↔ r = q^2) ∧
    (jdist 2 (q^2) r < jdist 1 (q^4) r ↔ q^2 < r) := by
  rw [show q^4 = (q^2)^2 by grind]
  have := mul_pos (show 0 < q-1 by grind) (show 0 < q+1 by grind)
  exact firstStepSign (by grind) hr

/-- For the two-cell factor q = 2, q²-r is positive even though the
    precision difference is negative. -/
theorem signCounterexample :
    0 < (2 : Rat)^2 - 3 ∧ jdist 2 (2 : Rat) 3 - jdist 1 ((2 : Rat)^2) 3 = -3/35 ∧
    jdist 2 (2 : Rat) 3 < jdist 1 ((2 : Rat)^2) 3 := by
  decide +kernel

/-- R = 4 gives Q = 256. These three per-cell factors are rational. -/
theorem fixedBudget :
    2^8 = (256 : Nat) ∧ (16 : Rat)^2 = 256 ∧ (4 : Rat)^4 = 256 ∧
    jdist 1 (256 : Rat) 5 = 1536/261 ∧ jdist 2 (16 : Rat) 5 = 57/7 ∧
    jdist 4 (4 : Rat) 5 = 23/3 ∧
    jdist 1 (256 : Rat) 5 < jdist 2 16 5 ∧ jdist 4 (4 : Rat) 5 < jdist 2 16 5 := by
  decide +kernel

theorem cubeBounds :
    (634 : Nat)^3 < 2^8*100^3 ∧ 2^8*100^3 < 635^3 ∧ 635^3 < 636^3 ∧
    jdist 3 (635/100 : Rat) 5 < 57/7 := by
  decide +kernel

theorem ratioIncreasing {x y : F} (hx : 0 < x) (h : x < y) :
    (x-1)/(x+5) < (y-1)/(y+5) := by
  apply cross (by grind) (by grind)
  grind

private theorem ltOfPowLt {x y : F} {n : Nat} (hx : 0 < x) (hy : 0 < y)
    (h : x^n < y^n) : x < y := by
  by_cases he : y ≤ x
  · have hp : 0 < y^n ∧ y^n ≤ x^n := by
      clear h
      induction n with
      | zero => simp only [Semiring.pow_zero]; grind
      | succ m ih =>
        rw [Semiring.pow_succ, Semiring.pow_succ]
        exact ⟨mul_pos ih.1 hy, Std.le_trans
          (mul_le_mul_of_nonneg_left he (le_of_lt ih.1))
          (mul_le_mul_of_nonneg_right ih.2 (le_of_lt hx))⟩
    exact False.elim (not_lt_of_ge hp.2 h)
  · grind

/-- Bounds and a strict precision loss for the positive cube root of Q. -/
theorem threeCells {q : F} (hq : 0 < q) (hc : q^3 = 256) :
    634/100 < q ∧ q < 635/100 ∧ jdist 3 q 5 < 57/7 := by
  have hlo : 634/100 < q := ltOfPowLt (n := 3) (by grind) hq (by grind)
  have hhi : q < 635/100 := ltOfPowLt (n := 3) hq (by grind) (by grind)
  have hm := ratioIncreasing hq hhi
  refine ⟨hlo, hhi, ?_⟩
  simp only [jdist, Field.div_eq_mul_inv] at hm ⊢
  grind

/-- The rational endpoints alone already put the two ceilings on opposite
    sides of g² when g = 2. -/
theorem powerBounds :
    (6/5 : Rat)^16 < 32 ∧ (32 : Rat) < (5/4)^16 ∧
    Bdist 8 (5/4 : Rat) < 2^2 ∧ (2 : Rat)^2 < Bpool 8 (6/5) := by
  decide +kernel

/-- R = 5/4 and k = 8 give the positive sixteenth root of 32. -/
theorem eightCells {q : F} (hq : 0 < q) (hp : q^16 = 32) :
    6/5 < q ∧ q < 5/4 ∧ Bdist 8 q < 2^2 ∧ (2 : F)^2 < Bpool 8 q := by
  have hlo : 6/5 < q := ltOfPowLt (n := 16) (by grind) hq (by grind)
  have hhi : q < 5/4 := ltOfPowLt (n := 16) hq (by grind) (by grind)
  have hs : 0 ≤ (q^4)^2 := sq_nonneg
  have hp8 : 0 < q^8 := by grind
  refine ⟨hlo, hhi, by unfold Bdist; grind, ?_⟩
  unfold Bpool
  exact ltOfPowLt (n := 2) (by grind) hp8 (by grind)

end GhostOpen.Sensing
