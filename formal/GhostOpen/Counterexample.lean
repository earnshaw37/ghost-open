/- A three-state spectral peak with a positive discriminant in §4. -/
namespace GhostOpen.Counterexample

structure Vec where
  x : Rat
  y : Rat
  z : Rat
  deriving DecidableEq

structure Mat where
  a : Vec
  b : Vec
  c : Vec

def Q : Mat := ⟨⟨-4, 3, 1⟩, ⟨1, -4, 3⟩, ⟨12, 4, -16⟩⟩
def π : Vec := ⟨4/9, 4/9, 1/9⟩
def u : Vec := ⟨1, 1, -8⟩

def dot (v w : Vec) := v.x*w.x + v.y*w.y + v.z*w.z

def act (m : Mat) (v : Vec) : Vec := ⟨dot m.a v, dot m.b v, dot m.c v⟩

def transpose (m : Mat) : Mat :=
  ⟨⟨m.a.x, m.b.x, m.c.x⟩, ⟨m.a.y, m.b.y, m.c.y⟩, ⟨m.a.z, m.b.z, m.c.z⟩⟩

def inner (v w : Vec) := π.x*v.x*w.x + π.y*v.y*w.y + π.z*v.z*w.z

theorem generator :
    act Q ⟨1, 1, 1⟩ = ⟨0, 0, 0⟩ ∧
    0 < Q.a.y ∧ 0 < Q.a.z ∧ 0 < Q.b.x ∧ 0 < Q.b.z ∧ 0 < Q.c.x ∧ 0 < Q.c.y := by
  decide +kernel

theorem stationary :
    0 < π.x ∧ 0 < π.y ∧ 0 < π.z ∧ π.x + π.y + π.z = 1 ∧
    act (transpose Q) π = ⟨0, 0, 0⟩ ∧ π.x*Q.a.y ≠ π.y*Q.b.x := by
  decide +kernel

theorem centered : dot π u = 0 ∧ inner u u = 8 ∧ -inner u (act Q u) = 144 := by
  decide +kernel

def det (m : Mat) :=
  m.a.x*(m.b.y*m.c.z - m.b.z*m.c.y) - m.a.y*(m.b.x*m.c.z - m.b.z*m.c.x)
    + m.a.z*(m.b.x*m.c.y - m.b.y*m.c.x)

def shift (m : Mat) (r : Rat) : Mat :=
  ⟨{ m.a with x := m.a.x+r }, { m.b with y := m.b.y+r }, { m.c with z := m.c.z+r }⟩

def s := -(Q.a.x + Q.b.y + Q.c.z)
def P := (Q.a.x*Q.b.y - Q.a.y*Q.b.x) + (Q.b.y*Q.c.z - Q.b.z*Q.c.y)
       + (Q.c.z*Q.a.x - Q.c.x*Q.a.z)
def d := -inner u (act Q u) / inner u u

theorem coefficients : s = 24 ∧ P = 117 ∧ d = 18 ∧ s^2 - 4*P = 108 ∧ 0 < s^2 - 4*P := by
  decide +kernel

theorem characteristic (r : Rat) : det (shift Q r) = r*(r^2 - s*r + P) := by
  simp only [det, shift, Q, coefficients.1, coefficients.2.1]
  grind

def scale (r : Rat) (v : Vec) : Vec := ⟨r*v.x, r*v.y, r*v.z⟩
def add (v w : Vec) : Vec := ⟨v.x+w.x, v.y+w.y, v.z+w.z⟩

/-- Clearing the denominator in (z I - Q)⁻¹ u gives v = (z+s)u + Qu. -/
theorem resolvent (z : Rat) :
    let v := add (scale (z+s) u) (act Q u)
    add (scale z v) (scale (-1) (act Q v)) = scale (z^2+s*z+P) u ∧
    inner u v = inner u u * (z+s-d) := by
  simp only [coefficients.1, coefficients.2.1, coefficients.2.2.1,
    scale, add, act, Q, u, π, dot, inner, Vec.mk.injEq]
  grind

/-- The reduced spectral formula in the variable x = ω². -/
def S (x : Rat) := 2 * inner u u * ((s-d)*P + d*x) / ((P-x)^2 + s^2*x)

theorem dc : S 0 = 32/39 := by decide +kernel

def R (x : Rat) := (P^2 + P*d/(s-d)*x) / (P^2 + (s^2 - 2*P)*x + x^2)

theorem reduced (x : Rat) : R x = (13689 + 351*x) / (13689 + 342*x + x^2) := by
  rw [R, coefficients.1, coefficients.2.1, coefficients.2.2.1]
  grind

theorem normalized (x : Rat) : S x / S 0 = R x := by
  rw [dc, reduced, S, centered.2.1, coefficients.1, coefficients.2.1, coefficients.2.2.1]
  rw [show ((117 : Rat)-x)^2 + 24^2*x = 13689 + 342*x + x^2 by grind]
  simp only [Rat.div_def]
  grind

theorem peak {x : Rat} (hx : 0 < x) (hu : x < 9) : 1 < S x / S 0 := by
  have hsq := Rat.pow_pos (n := 2) hx
  have hgap := Rat.mul_pos hx (show 0 < 9 - x by grind)
  rw [normalized, reduced]
  apply (Rat.lt_div_iff (by grind)).mpr
  grind

end GhostOpen.Counterexample
