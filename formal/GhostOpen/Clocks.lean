/- Flux and spectral inequalities for the three-state reduction in §4. -/
namespace GhostOpen.Clocks

def T (a b c : Rat) := a*b + b*c + c*a
def κ (j a b c : Rat) := j^2 / T a b c

private theorem absSq (j : Rat) : j.abs*j.abs = j^2 := by
  rcases Rat.le_total (a := 0) (b := j) with h | h
  · rw [Rat.abs_of_nonneg h]; grind
  · rw [Rat.abs_of_nonpos h]; grind

private theorem weakPair {j a b : Rat} (ha : j.abs ≤ a) (hb : j.abs ≤ b) : j^2 ≤ a*b := by
  have h1 := Rat.mul_le_mul_of_nonneg_right ha (Rat.abs_nonneg (x := j))
  have h2 := Rat.mul_le_mul_of_nonneg_left hb (Rat.le_trans Rat.abs_nonneg ha)
  rw [← absSq]
  exact Rat.le_trans h1 h2

private theorem strictPair {j a b : Rat} (ha : j.abs < a) (hb : j.abs < b) : j^2 < a*b := by
  have hj := Rat.abs_nonneg (x := j)
  have h1 := Rat.mul_le_mul_of_nonneg_right (Rat.le_of_lt ha) hj
  have h2 := Rat.mul_lt_mul_of_pos_left hb (show 0 < a by grind)
  rw [← absSq]
  grind

/-- The degenerate T = 0 branch uses Lean's totalized division. -/
theorem weakFlux {j a b c : Rat} (ha : j.abs ≤ a) (hb : j.abs ≤ b) (hc : j.abs ≤ c) :
    0 ≤ κ j a b c ∧ κ j a b c ≤ 1/3 := by
  have hT : 3*j^2 ≤ T a b c := by
    have h1 := weakPair ha hb
    have h2 := weakPair hb hc
    have h3 := weakPair hc ha
    unfold T
    grind
  have hj : 0 ≤ j^2 := Lean.Grind.OrderedRing.sq_nonneg
  unfold κ
  by_cases h : T a b c = 0
  · rw [h, Rat.div_def, Rat.inv_zero, Rat.mul_zero]; decide +kernel
  have hT' : 0 < T a b c := by grind
  constructor
  · exact Rat.mul_nonneg hj (Rat.le_of_lt (Rat.inv_pos.mpr hT'))
  · apply Rat.le_of_mul_le_mul_right _ hT'
    rw [Rat.div_mul_cancel h]
    grind

theorem strictFlux {j a b c : Rat} (ha : j.abs < a) (hb : j.abs < b) (hc : j.abs < c) :
    0 ≤ κ j a b c ∧ κ j a b c < 1/3 := by
  have hT : 3*j^2 < T a b c := by
    have h1 := strictPair ha hb
    have h2 := strictPair hb hc
    have h3 := strictPair hc ha
    unfold T
    grind
  have hj : 0 ≤ j^2 := Lean.Grind.OrderedRing.sq_nonneg
  have hT' : 0 < T a b c := by grind
  unfold κ
  constructor
  · exact Rat.mul_nonneg hj (Rat.le_of_lt (Rat.inv_pos.mpr hT'))
  · apply (Rat.div_lt_iff hT').mpr
    grind

def N (t y k : Rat) := t^2*(1+k)^2 + t^2*(1+k)*y
def H (t y k : Rat) := t^2*(1+k)^2 + (t^2 + 1 - 2*t*k)*y + y^2

theorem gap (t y k : Rat) :
    (1+k)*H t y k - N t y k = (1+k)*((y - k*t)^2 + y + k*t^2) := by
  unfold N H
  grind

theorem denominator {t y k : Rat} (ht : 0 < t) (hy : 0 ≤ y) (hk : 0 ≤ k) : 0 < H t y k := by
  have h : H t y k = t^2*(1+2*k) + (y - k*t)^2 + (t^2+1)*y := by
    unfold H
    grind
  rw [h]
  have ht' := Rat.pow_pos (n := 2) ht
  have h1 := Rat.mul_pos ht' (show 0 < 1+2*k by grind)
  have h2 : 0 ≤ (y - k*t)^2 := Lean.Grind.OrderedRing.sq_nonneg
  have h3 := Rat.mul_nonneg (show 0 ≤ t^2+1 by grind) hy
  grind

theorem gapNonnegative {t y k : Rat} (hy : 0 ≤ y) (hk : 0 ≤ k) :
    0 ≤ (1+k)*H t y k - N t y k := by
  rw [gap]
  exact Rat.mul_nonneg (by grind)
    (Rat.add_nonneg (Rat.add_nonneg Lean.Grind.OrderedRing.sq_nonneg hy)
      (Rat.mul_nonneg hk Lean.Grind.OrderedRing.sq_nonneg))

theorem ratio {t y k : Rat} (ht : 0 < t) (hy : 0 ≤ y) (hk : 0 ≤ k) :
    N t y k / H t y k ≤ 1 + k := by
  have hH := denominator ht hy hk
  apply Rat.le_of_mul_le_mul_right _ hH
  rw [Rat.div_mul_cancel (Rat.ne_of_gt hH)]
  exact (Rat.le_iff_sub_nonneg _ _).mpr (gapNonnegative hy hk)

theorem ceiling {t y j a b c : Rat} (ht : 0 < t) (hy : 0 ≤ y)
    (ha : j.abs < a) (hb : j.abs < b) (hc : j.abs < c) :
    N t y (κ j a b c) / H t y (κ j a b c) ≤ 1 + κ j a b c ∧ 1 + κ j a b c < 4/3 := by
  obtain ⟨hk, hu⟩ := strictFlux ha hb hc
  exact ⟨ratio ht hy hk, by grind⟩

/-- Even at the boundary k = 1/3, the gap is strict for finite t > 0. -/
theorem strictRatio {t y k : Rat} (ht : 0 < t) (hy : 0 ≤ y) (hk : 0 ≤ k) (hu : k ≤ 1/3) :
    N t y k / H t y k < 4/3 := by
  by_cases hk' : k = 0
  · have hr := ratio ht hy hk
    grind
  have hg : 0 < (1+k)*H t y k - N t y k := by
    rw [gap]
    apply Rat.mul_pos (by grind)
    have h1 : 0 ≤ (y-k*t)^2 := Lean.Grind.OrderedRing.sq_nonneg
    have h2 := Rat.mul_pos (show 0 < k by grind) (Rat.pow_pos (n := 2) ht)
    grind
  have hr : N t y k / H t y k < 1+k :=
    (Rat.div_lt_iff (denominator ht hy hk)).mpr ((Rat.lt_iff_sub_pos _ _).mpr hg)
  grind

end GhostOpen.Clocks
