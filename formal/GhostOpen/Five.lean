/- Spectral bounds, separated blocks and finite-rate examples in §§4E–4F. -/
namespace GhostOpen.Five

/-- Characteristic polynomial of the one-way cycle after clearing denominators. -/
def polynomial (x : Int) := (1-x)^2 * (100-x)^2 * (200-x) - 100^2 * 200

theorem signs :
    polynomial 0 = 0 ∧ polynomial 1 < 0 ∧ 0 < polynomial 50 ∧
    polynomial 100 < 0 ∧ 0 < polynomial 150 ∧ polynomial 200 < 0 := by
  decide +kernel

/-- The potential h has real and imaginary numerators re, im over a common denominator. -/
structure State where
  k : Int
  f : Int
  re : Int
  im : Int

def den : Int := 42548300801
def a : State := ⟨1, -1, -3318691001, 29325461080⟩
def b : State := ⟨100, -6, -254025001000, -3861448930⟩
def c : State := ⟨1, -1, 1650948699, -29263949030⟩
def d : State := ⟨100, 4, 336838739800, -12754462040⟩
def e : State := ⟨200, 4, 167920982800, 20929411940⟩
def states := [a, b, c, d, e]

def normSq : Int := (states.map fun i => i.f^2).sum
def realSum : Int := (states.map fun i => i.f*i.re).sum
def imagSum : Int := (states.map fun i => i.f*i.im).sum

theorem centered :
    (states.map fun i => i.k*i.f) = [-1, -600, -1, 400, 800] ∧
    (states.map State.f).sum = 0 ∧ normSq = 70 := by
  decide +kernel

/-- Real and imaginary parts of (1 + 10i/k) h = f + h_next. -/
abbrev row (i j : State) :=
  i.k*(i.re - j.re) - 10*i.im = den*i.k*i.f ∧ i.k*(i.im - j.im) + 10*i.re = 0

theorem recurrence : 0 < den ∧ row a b ∧ row b c ∧ row c d ∧ row d e ∧ row e a := by
  decide +kernel

theorem numerators : realSum = 3544856638702 ∧ imagSum = 55806981130 := by
  decide +kernel

def R : Rat := (2 * realSum : Int) / (den * normSq : Int)

theorem violation : R = 3544856638702 / 1489190528035 ∧ 119/50 < R := by
  decide +kernel

/-- Block sums x (two fast states) and y (one fast state). -/
theorem blockGap (x y : Rat) :
    12*(2*x^2 + 2*x*y + 3*y^2) - 5*(3*x^2 + 4*y^2) = (3*x + 4*y)^2 ∧
    5*(3*x^2 + 4*y^2) ≤ 12*(2*x^2 + 2*x*y + 3*y^2) := by
  have h : 0 ≤ (3*x + 4*y)^2 := Lean.Grind.OrderedRing.sq_nonneg
  grind

/-- Summing around the cycle cancels the last four terms. -/
theorem powerRow (x y x' y' m f : Rat) (hr : f = x-x'-m*y) (hi : y'-y = m*x) :
    2*f*x = (x-x')^2+(y-y')^2 + x^2+y^2-x'^2-y'^2 := by
  grind

/-- The exceptional corner in §4E has large inverse rates at positions 1 and 3. -/
def corner (u v w s t : Rat) :=
  97*u^2 + 71*v^2 + 97*w^2 + 47*s^2 + 71*t^2 +
  2*(-42*u*v + 62*u*w - 21*u*s - 63*u*t - 42*v*w - 56*w*s - 28*w*t + 12*s*t)

private theorem sq (r : Rat) : 0 ≤ r^2 := Lean.Grind.OrderedRing.sq_nonneg

/-- LDL decomposition in coordinate order 2,5,1,3,4. -/
theorem cornerSOS (u v w s t : Rat) : 0 ≤ 168 * corner u v w s t := by
  have h₁ := sq (71*v - 42*u - 42*w)
  have h₂ := sq (71*t - 63*u - 28*w + 12*s)
  have h₃ := sq (1154*u + 874*w - 735*s)
  have h₄ := sq (60619*w - 50831*s)
  have h₅ := sq s
  unfold corner
  grind

/-- Quartic expansions for the interval transform, before scaling
    each column i by the positive constant 16^(4-i). -/
theorem boxColumns (a b s t : Rat) :
    (s+t)^4 = s^4 + 4*s^3*t + 6*s^2*t^2 + 4*s*t^3 + t^4 ∧
    (a*s+b*t)*(s+t)^3 =
      a*s^4 + (3*a+b)*s^3*t + (3*a+3*b)*s^2*t^2 + (a+3*b)*s*t^3 + b*t^4 ∧
    (a*s+b*t)^2*(s+t)^2 =
      a^2*s^4 + (2*a^2+2*a*b)*s^3*t + (a^2+4*a*b+b^2)*s^2*t^2 +
      (2*a*b+2*b^2)*s*t^3 + b^2*t^4 ∧
    (a*s+b*t)^3*(s+t) =
      a^3*s^4 + (a^3+3*a^2*b)*s^3*t + (3*a^2*b+3*a*b^2)*s^2*t^2 +
      (3*a*b^2+b^3)*s*t^3 + b^3*t^4 ∧
    (a*s+b*t)^4 =
      a^4*s^4 + 4*a^3*b*s^3*t + 6*a^2*b^2*s^2*t^2 + 4*a*b^3*s*t^3 + b^4*t^4 := by
  grind

/-- The all-t term survives even at the included upper endpoints.
    Other coefficient times monomial pairs are collected in rest. -/
theorem boxPositive {u v w s t lead : Rat} (hu : 0 < u) (hv : 0 < v)
    (hw : 0 < w) (hs : 0 < s) (ht : 0 < t) (hl : 0 < lead)
    (rest : List (Rat × Rat)) (h : ∀ p ∈ rest, 0 ≤ p.1 ∧ 0 ≤ p.2) :
    0 < lead*(u*v*w*s*t)^4 + (rest.map fun p => p.1*p.2).sum := by
  have hp := Rat.mul_pos hl (Rat.pow_pos (n := 4)
    (Rat.mul_pos (Rat.mul_pos (Rat.mul_pos (Rat.mul_pos hu hv) hw) hs) ht))
  have hr : 0 ≤ (rest.map fun p => p.1*p.2).sum := by
    induction rest with
    | nil => simp
    | cons p ps ih =>
      simp only [List.forall_mem_cons] at h
      exact Rat.add_nonneg (Rat.mul_nonneg h.1.1 h.1.2) (ih h.2)
  grind

/-- Convert the strengthened determinant bound into the strict spectral ratio. -/
theorem finiteRatio {dc dx dy : Rat} (hd : 0 < dc) (hy : 0 ≤ dy)
    (gap : 5*dx + 6*dy < 12*dc) : (dx+dy)/dc < 12/5 := by
  apply (Rat.div_lt_iff hd).mpr
  grind

/- General five-state comparison. Keep the least vertex first in each word. -/
private def words : Nat → List Nat → List (List Nat)
  | 0, _ => [[]]
  | k+1, pool => pool.flatMap fun i =>
      (words k (pool.erase i)).map (i :: ·)

def partners : List (List Nat) :=
  ([2,3,4,5].flatMap fun k => words k (List.range 5)).filter fun c =>
    c != [0,1,2,3,4] && c.tail.all (c.head! < ·)

private def lap (c : List Nat) (i j : Nat) : Int :=
  if i == j then (if c.contains i then 1 else 0)
  else if (c.zip (c.tail ++ [c.head!])).contains (i,j) then -1 else 0

/-- Gaussian integer entries of 41(H+Hᵀ)+30i(H−Hᵀ). -/
def entry (c : List Nat) (i j : Nat) : Int × Int :=
  let h := fun i j => 54 * lap [0,1,2,3,4] i j + lap c i j
  (41*(h i j + h j i), 30*(h i j - h j i))

/-- First-row expansion. A right fold subtracts the successive cofactors. -/
private def det (a : Nat → Nat → Int × Int) : List Nat → List Nat → Int × Int
  | [], _ => (1,0)
  | i :: is, js => js.foldr (fun j s =>
      let u := a i j
      let v := det a is (js.erase j)
      (u.1*v.1 - u.2*v.2 - s.1, u.1*v.2 + u.2*v.1 - s.2)) (0,0)

def minor (c : List Nat) (n : Nat) : Int × Int :=
  det (entry c) (List.range n) (List.range n)

set_option maxHeartbeats 4000000 in
theorem mixedCycles :
    partners.length = 83 ∧
    partners.all (fun c => [1,2,3,4].all fun n =>
      let d := minor c n
      decide (0 < d.1) && d.2 == 0) = true := by
  decide +kernel

theorem sectorArithmetic :
    (12/5 : Rat) < (31/20)^2 ∧ (3 : Rat)/54 = 1/18 ∧
    (1+1/18 : Rat)*(31/20+171/1800)^2 < 2581/900 ∧
    (1 : Rat)+(41/30)^2 = 2581/900 := by
  decide +kernel

end GhostOpen.Five

namespace GhostOpen.Six

def rates : List Int := [14280, 4998, 119, 4998, 14280, 2]
def g : List Int := [14280, 4998, 0, -4998, -14280, 0]
def f : List Int := [1, 1, 0, -1, -1, 0]
def z : List Int := [0, -1, -2, -2, -1, 0]

/-- Action of −Q. The shortcut diverts q units of rate from 5→6 to 5→1. -/
def decay (q : Int) (v : List Int) (i : Nat) :=
  rates[i]! * (v[i]! - v[(i+1)%6]!) + if i = 4 then q*(v[5]! - v[0]!) else 0

def dot (v : List Int) := ((List.range 6).map fun i => f[i]! * v[i]!).sum

abbrev check (q den : Int) (re im : List Int) (ratio : Rat) :=
  0 < den ∧ f.sum = 0 ∧ dot z = 2 ∧
  ((List.range 6).map fun i => rates[i]! * f[i]!) = g ∧
  ((List.range 6).map (decay q z)) = g ∧
  ((List.range 6).map fun i => decay q re i - 714*im[i]!) = g.map (den * ·) ∧
  ((List.range 6).map fun i => decay q im i + 714*re[i]!) = [0,0,0,0,0,0] ∧
  (dot re : Rat) / (den * dot z : Int) = ratio ∧ 3 < ratio

theorem shortcut : check 6 267297990
    [542348580,274019662,-97755,-521387685,-266417570,62010]
    [20618560,47735989,86881655,86295125,11811170,-1519010]
    (534724499/178198660) := by decide +kernel

theorem oneWay : check 0 6324568850550
    [12832726056720,6483721642993,-2325431325,-12341886523575,-6309123519800,1469616690]
    [488711263540,1130347566376,2056593515375,2042640927425,279514281200,-35941894790]
    (3163954811924/1054094808425) := by decide +kernel

end GhostOpen.Six
