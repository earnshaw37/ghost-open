/- A five-state violation at b = 100, ω = 10 in §4E. -/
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

end GhostOpen.Five
