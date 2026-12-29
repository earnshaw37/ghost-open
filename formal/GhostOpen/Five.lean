/- Separated blocks and finite-rate examples in §§4E–4F. -/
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
