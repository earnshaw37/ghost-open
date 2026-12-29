/- Rational matrix identities and the two-dimensional optimum in §5. -/
namespace GhostOpen.Ep

structure M where
  a : Rat
  b : Rat
  c : Rat
  d : Rat
  deriving DecidableEq

namespace M

def mul (A B : M) : M :=
  ⟨A.a*B.a + A.b*B.c, A.a*B.b + A.b*B.d,
   A.c*B.a + A.d*B.c, A.c*B.b + A.d*B.d⟩
def add (A B : M) : M := ⟨A.a+B.a, A.b+B.b, A.c+B.c, A.d+B.d⟩
def scale (A : M) (k : Rat) : M := ⟨k*A.a, k*A.b, k*A.c, k*A.d⟩
def T (A : M) : M := ⟨A.a, A.c, A.b, A.d⟩
def tr (A : M) := A.a + A.d
def det (A : M) := A.a*A.d - A.b*A.c
def inv (A : M) : M := scale ⟨A.d, -A.b, -A.c, A.a⟩ A.det⁻¹
def quad (A : M) (x y : Rat) := x*(A.a*x + A.b*y) + y*(A.c*x + A.d*y)
def I : M := ⟨1,0,0,1⟩
def J : M := ⟨0,1,-1,0⟩
def zero : M := ⟨0,0,0,0⟩

instance : Mul M := ⟨mul⟩
instance : Add M := ⟨add⟩
theorem mul_def (A B : M) : A * B = mul A B := rfl
theorem add_def (A B : M) : A + B = add A B := rfl

theorem assoc (A B C : M) : A * B * C = A * (B * C) := by
  simp only [mul_def, mul, mk.injEq]
  grind

theorem one_mul (A : M) : I * A = A := by
  simp [mul_def, mul, I, Rat.zero_add, Rat.add_zero]

theorem mul_one (A : M) : A * I = A := by
  simp [mul_def, mul, I, Rat.zero_add, Rat.add_zero]

theorem mul_inv (A : M) (h : A.det ≠ 0) : A * A.inv = I := by
  simp only [mul_def, mul, inv, I, scale, mk.injEq]
  unfold det at *
  grind

theorem inv_mul (A : M) (h : A.det ≠ 0) : A.inv * A = I := by
  simp only [mul_def, mul, inv, I, scale, mk.injEq]
  unfold det at *
  grind

theorem det_mul (A B : M) : (A * B).det = A.det * B.det := by
  simp only [mul_def, mul, det]
  grind

theorem det_inv (A : M) (h : A.det ≠ 0) : A.inv.det = A.det⁻¹ := by
  apply Eq.symm
  apply Rat.inv_eq_of_mul_eq_one
  rw [← det_mul, mul_inv _ h]
  decide +kernel

theorem det_T (A : M) : A.T.det = A.det := by
  unfold T det
  grind

theorem T_mul (A B : M) : (A * B).T = B.T * A.T := by
  simp only [mul_def, mul, T, mk.injEq]
  grind

theorem scale_mul (A B : M) (k : Rat) : A.scale k * B = (A * B).scale k := by
  simp only [mul_def, mul, scale, mk.injEq]
  grind

theorem mul_scale (A B : M) (k : Rat) : A * B.scale k = (A * B).scale k := by
  simp only [mul_def, mul, scale, mk.injEq]
  grind

theorem scale_scale (A : M) (k r : Rat) : (A.scale k).scale r = A.scale (k*r) := by
  simp only [scale, mk.injEq]
  grind

theorem scale_one (A : M) : A.scale 1 = A := by simp [scale]

end M

open M

private theorem sq (x : Rat) : 0 ≤ x^2 := Lean.Grind.OrderedRing.sq_nonneg
private theorem oneSq (x : Rat) : 0 < 1 + x^2 := by have := sq x; grind

def normSq (x y : Rat) := x^2 + y^2

def H (A : M) := A.inv.scale (-1)
def current (A C : M) := A * C + I
def sigma (A C : M) := (current A C * C.inv * (current A C).T).tr
def F (A C : M) := (H A).T * C.inv * H A

/-- The algebraic part of the time-average calculation only needs invertible H. -/
theorem longRecord (B : M) (h : B.det ≠ 0) :
    B.T * ((B * B.T).scale 2).inv * B = I.scale (1/2) := by
  have hd : ((B * B.T).scale 2).det ≠ 0 := by
    have h₂ : ((B * B.T).scale 2).det = 4 * (B * B.T).det := by
      simp only [scale, det]
      grind
    rw [h₂, det_mul, det_T]
    grind
  have hinv : ((B * B.T).scale 2).inv * B = B.T.inv.scale (1/2) := by
    have hT : B.T.det ≠ 0 := by rw [det_T]; exact h
    have eq : (B * B.T).scale 2 * B.T.inv.scale (1/2) = B := by
      rw [scale_mul, mul_scale, assoc, mul_inv _ hT, mul_one, scale_scale,
        show (1/2 * 2 : Rat) = 1 by decide +kernel, scale_one]
    exact (congrArg (fun X => ((B * B.T).scale 2).inv * X) eq).symm.trans
      (by rw [← assoc, inv_mul _ hd, one_mul])
  rw [assoc, hinv, mul_scale, mul_inv _ (by rw [det_T]; exact h)]

/-- Both parameterizations have AC = −I + qJ. -/
def flux (q : Rat) : M := ⟨-1,q,-q,-1⟩
def covariance (A : M) (q : Rat) := A.inv * flux q

variable {A : M} {q m : Rat}

theorem fullRecord (hd : 0 < A.det) :
    (H A).T * ((H A * (H A).T).scale 2).inv * H A = I.scale (1/2) := by
  apply longRecord
  have he : (H A).det = A.inv.det := by simp only [H, scale, det]; grind
  rw [he, det_inv _ (Rat.ne_of_gt hd)]
  exact Rat.ne_of_gt (Rat.inv_pos.mpr hd)

theorem fluxEquation (hd : 0 < A.det) (q : Rat) : A * covariance A q = flux q := by
  rw [covariance, ← assoc, mul_inv A (Rat.ne_of_gt hd), one_mul]

theorem currentEquation (hd : 0 < A.det) (q : Rat) : current A (covariance A q) = J.scale q := by
  rw [current, fluxEquation hd]
  simp only [add_def, add, flux, I, J, scale, mk.injEq]
  grind

theorem symmetric (hq : A.b - A.c = -A.tr * q) :
    (covariance A q).T = covariance A q := by
  simp only [covariance, inv, scale, flux, T, mul_def, mul, mk.injEq]
  unfold tr at hq
  grind

theorem lyapunov (hd : 0 < A.det) (hq : A.b - A.c = -A.tr * q) :
    A * covariance A q + covariance A q * A.T = I.scale (-2) := by
  have he := congrArg M.T (fluxEquation hd q)
  rw [T_mul, symmetric hq] at he
  rw [fluxEquation hd, he]
  simp only [add_def, add, flux, T, scale, I, mk.injEq]
  grind

theorem detCov (hd : 0 < A.det) (q : Rat) :
    (covariance A q).det = (1+q^2)/A.det := by
  rw [covariance, det_mul, det_inv _ (Rat.ne_of_gt hd)]
  simp only [flux, det, Rat.div_def]
  grind

theorem positiveDet (hd : 0 < A.det) (q : Rat) : 0 < (covariance A q).det := by
  rw [detCov hd]
  exact Rat.mul_pos (oneSq q) (Rat.inv_pos.mpr hd)

theorem traceInv (hd : 0 < A.det) (hq : A.b - A.c = -A.tr * q) :
    (covariance A q).inv.tr = -A.tr := by
  let C := covariance A q
  have he : A = flux q * C.inv := by
    rw [← fluxEquation hd, show covariance A q = C from rfl,
      assoc, mul_inv _ (Rat.ne_of_gt (positiveDet hd q)), mul_one]
  have hs : C.inv.b = C.inv.c := by
    have hc : C.b = C.c := congrArg M.c (symmetric hq)
    simp only [inv, scale, hc]
  change C.inv.tr = -A.tr
  rw [he]
  simp only [mul_def, mul, flux, tr, hs]
  grind

theorem housekeeping (hd : 0 < A.det) (hq : A.b - A.c = -A.tr * q) :
    sigma A (covariance A q) = -A.tr * q^2 := by
  rw [sigma, currentEquation hd, ← traceInv hd hq]
  simp only [J, scale, tr, mul_def, mul, T]
  grind

/-- Injectivity of the Lyapunov operator by the two-dimensional
    characteristic identity. It also makes the formal tangent unique. -/
theorem lyapunovUnique (hd : 0 < A.det) (ht : A.tr < 0) {B C : M}
    (he : A * B + B * A.T = A * C + C * A.T) : B = C := by
  let recover (Y : M) := A * Y + (Y * A.T).scale (-1) + Y.scale A.tr
  have h (X : M) : recover (A * X + X * A.T) = (A * X).scale (2*A.tr) := by
    simp only [recover, mul_def, mul, add_def, add, T, scale, tr, mk.injEq]
    grind
  have h₁ := congrArg recover he
  rw [h, h] at h₁
  have h₂ := congrArg (fun X => X.scale (2*A.tr)⁻¹) h₁
  rw [scale_scale, scale_scale, Rat.mul_inv_cancel _ (by grind), scale_one, scale_one] at h₂
  have h₃ := congrArg (fun X => A.inv * X) h₂
  rw [← assoc, ← assoc, inv_mul _ (Rat.ne_of_gt hd), one_mul, one_mul] at h₃
  exact h₃

/-- Positive definiteness from tr(B⁻¹) > 0, det(B) > 0 and symmetry. -/
theorem positiveDefinite (hd : 0 < A.det) (ht : A.tr < 0)
    (hq : A.b - A.c = -A.tr * q) {x y : Rat} (hn : 0 < normSq x y) :
    0 < (covariance A q).quad x y := by
  let B := covariance A q
  have hB : 0 < B.det := positiveDet hd q
  have htr : 0 < B.tr := by
    have hi : 0 < B.inv.tr := by rw [show B = covariance A q from rfl, traceInv hd hq]; grind
    have he : B.tr = B.det * B.inv.tr := by
      simp only [inv, scale, tr]
      grind
    rw [he]
    exact Rat.mul_pos hB hi
  have hc : B.b = B.c := congrArg M.c (symmetric hq)
  have he : B.tr * B.quad x y =
      (B.a*x+B.b*y)^2 + (B.c*x+B.d*y)^2 + B.det*normSq x y := by
    simp only [tr, quad, det, normSq, hc]
    grind
  apply (Rat.mul_pos_iff_of_pos_left htr).mp
  rw [he]
  have := sq (B.a*x+B.b*y)
  have := sq (B.c*x+B.d*y)
  have := Rat.mul_pos hB hn
  grind

private theorem covInvH (hd : 0 < A.det) (q : Rat) :
    (covariance A q).inv * H A = (I + J.scale q).scale (1/(1+q^2)) := by
  have he : flux q * (I + J.scale q).scale (1/(1+q^2)) = I.scale (-1) := by
    have := oneSq q
    simp only [mul_def, mul, add_def, add, flux, I, J, scale, mk.injEq]
    grind
  have hH : covariance A q * (I + J.scale q).scale (1/(1+q^2)) = H A := by
    rw [covariance, assoc, he, mul_scale, mul_one, H]
  rw [← hH, ← assoc, inv_mul _ (Rat.ne_of_gt (positiveDet hd q)), one_mul]

/- Link model. -/

def drift (g b e : Rat) : M := ⟨-g,b,e,-g⟩
def delta (g b e : Rat) := g^2-b*e
def s (g b e : Rat) := (b+e)/(2*delta g b e)
def C (g b e : Rat) : M :=
  let t := s g b e
  ⟨(1+b*t)/g,t,t,(1+e*t)/g⟩

variable {g b e : Rat}

theorem linkDet (g b e : Rat) : (drift g b e).det = delta g b e := by
  simp only [drift, det, delta]
  grind

private theorem linkFlux (hg : 0 < g) (b e : Rat) :
    (drift g b e).b - (drift g b e).c = -(drift g b e).tr * ((b-e)/(2*g)) := by
  simp only [drift, tr]
  grind

theorem linkCov (hg : 0 < g) (hd : 0 < delta g b e) :
    C g b e = covariance (drift g b e) ((b-e)/(2*g)) := by
  have hA : 0 < (drift g b e).det := by rw [linkDet]; exact hd
  have hAC : drift g b e * C g b e = flux ((b-e)/(2*g)) := by
    simp only [drift, C, flux, mul_def, mul, s, delta, mk.injEq]
    unfold delta at hd
    grind
  rw [covariance, ← hAC, ← assoc, inv_mul _ (Rat.ne_of_gt hA), one_mul]

/-- Exact equations for arbitrary stable links, including both signs of e. -/
theorem linkIdentities (hg : 0 < g) (hd : 0 < delta g b e) :
    let A := drift g b e
    let B := C g b e
    A * B + B * A.T = I.scale (-2) ∧
    B.det = (4*g^2+(b-e)^2)/(4*g^2*delta g b e) ∧ 0 < B.det ∧
    current A B = J.scale ((b-e)/(2*g)) ∧ B.inv.tr = 2*g ∧
    sigma A B = (b-e)^2/(2*g) := by
  have hA : 0 < (drift g b e).det := by rw [linkDet]; exact hd
  have hq := linkFlux hg b e
  dsimp only
  rw [linkCov hg hd]
  refine ⟨lyapunov hA hq, ?_, positiveDet hA _, currentEquation hA _, ?_, ?_⟩
  · rw [detCov hA, linkDet]
    grind
  · rw [traceInv hA hq]
    simp only [drift, tr]
    grind
  · rw [housekeeping hA hq]
    simp only [drift, tr]
    grind

def lower : M := ⟨0,0,1,0⟩
def upper : M := ⟨0,1,0,0⟩
def path (B E : M) := (E * B * E.T).tr / 2
def snapshot (B B' : M) := ((B.inv * B') * (B.inv * B')).tr / 2

/-- Candidate covariance tangent for the lower link. -/
def tangent (g b e : Rat) : M :=
  let r := (g^2+b^2)/(2*(delta g b e)^2)
  ⟨b*r/g,r,r,(s g b e + e*r)/g⟩

theorem tangentEquation (hg : 0 < g) (hd : 0 < delta g b e) :
    let A := drift g b e
    let B := C g b e
    let D := tangent g b e
    A * D + D * A.T + (lower * B + B * lower.T) = zero := by
  simp only [drift, tangent, C, s, delta, lower, T, mul_def, mul, add_def, add, zero, mk.injEq]
  unfold delta at hd
  grind

theorem lowerPath (hg : 0 < g) (b e : Rat) :
    path (C g b e) lower = (1+b*s g b e)/(2*g) := by
  simp only [path, lower, T, mul_def, mul, tr, C]
  grind

def L (g b e : Rat) := 4*g^2+(b-e)^2

private theorem Lpos (hg : 0 < g) (b e : Rat) : 0 < L g b e := by
  have := Rat.pow_pos (n := 2) hg
  have := sq (b-e)
  unfold L
  grind

private theorem invSq (a : Rat) : (a^2)⁻¹ = (a⁻¹)^2 := by grind

theorem snapshotFormula (hg : 0 < g) (hd : 0 < delta g b e) :
    snapshot (C g b e) (tangent g b e) =
    (b / delta g b e - 2*(b-e)/L g b e)^2 / 2 + (g^2+b^2)/(delta g b e*L g b e) := by
  have hL := Lpos hg b e
  have he : (C g b e).det = L g b e / (4*g^2*delta g b e) := (linkIdentities hg hd).2.1
  have hn := (linkIdentities hg hd).2.2.1
  have ht : (M' : M) → (M' * M').tr = M'.tr^2 - 2*M'.det := by
    intro M'
    simp only [tr, det, mul_def, mul]
    grind
  have hnum : (C g b e).d * (tangent g b e).a + (C g b e).a * (tangent g b e).d -
      2*(C g b e).b * (tangent g b e).c =
      (b*L g b e - 2*(b-e)*delta g b e)/(4*g^2*(delta g b e)^2) := by
    clear hL he hn ht
    simp only [C, tangent, s, L, delta]
    unfold delta at hd
    grind
  have htr : ((C g b e).inv * tangent g b e).tr =
      b / delta g b e - 2*(b-e)/L g b e := by
    have hc : (C g b e).b = (C g b e).c := rfl
    have ht' : (tangent g b e).b = (tangent g b e).c := rfl
    rw [inv, he]
    simp only [tr, mul_def, mul, scale, ← hc, ht']
    clear he hn ht hc ht'
    simp only [Rat.div_def, Rat.inv_mul_rev, Rat.inv_inv, invSq] at hnum ⊢
    grind
  have hdet : ((C g b e).inv * tangent g b e).det =
      -(g^2+b^2)/(delta g b e*L g b e) := by
    have hD : (tangent g b e).det = -(g^2+b^2)/(4*g^2*(delta g b e)^2) := by
      clear hL he hn ht hnum htr
      simp only [tangent, det, s, delta, Rat.div_def, Rat.inv_mul_rev, invSq]
      unfold delta at hd
      grind
    rw [det_mul, det_inv _ (Rat.ne_of_gt hn), he, hD]
    clear he hn ht hnum htr hD
    simp only [Rat.div_def, Rat.inv_mul_rev, Rat.inv_inv, invSq]
    grind
  rw [snapshot, ht, htr, hdet]
  clear he hn ht hnum htr hdet
  grind

def X (g b : Rat) := (b/g)^2

theorem coalescence (hg : 0 < g) (b : Rat) :
    let x := X g b
    g^2 * snapshot (C g b 0) (tangent g b 0) =
      (x^3+6*x^2+14*x+8)/(2*(x+4)^2) ∧
    path (C g b 0) lower = (1+x/2)/(2*g) ∧
    sigma (drift g b 0) (C g b 0) = g*x/2 := by
  have hδ : delta g b 0 = g^2 := by unfold delta; grind
  have hd : 0 < delta g b 0 := by rw [hδ]; exact Rat.pow_pos hg
  have hL := Lpos hg b 0
  have hx : 0 < X g b + 4 := by have := sq (b/g); unfold X; grind
  dsimp only
  rw [snapshotFormula hg hd, lowerPath hg, (linkIdentities hg hd).2.2.2.2.2, hδ, s, hδ]
  clear hδ hd
  have hLt : L g b 0 = g^2 * (X g b + 4) := by unfold L X; grind
  rw [hLt]
  clear hL hLt
  unfold X at *
  simp only [Rat.div_def, Rat.inv_mul_rev, invSq]
  constructor <;> grind

theorem triangularDefective (g : Rat) (hb : b ≠ 0) :
    let N := drift g b 0 + I.scale g
    N ≠ zero ∧ N * N = zero := by
  simp only [drift, I, scale, add_def, add, mul_def, mul, zero, mk.injEq]
  grind

theorem forceEP (hg : 0 < g) (b : Rat) :
    let t := b/g
    (F (drift g b 0) (C g b 0)).scale g =
      (⟨4,2*t,2*t,4+2*t^2⟩ : M).scale (1/(4+t^2)) := by
  have hd : 0 < delta g b 0 := by have := Rat.pow_pos (n := 2) hg; unfold delta; grind
  have hA : 0 < (drift g b 0).det := by rw [linkDet]; exact hd
  have hx : 0 < 4+(b/g)^2 := by have := sq (b/g); grind
  have he : 1/(1+((b-0)/(2*g))^2) = 4/(4+(b/g)^2) := by
    have := oneSq ((b-0)/(2*g))
    grind
  rw [F, assoc, linkCov hg hd, covInvH hA, he]
  clear he hA hx
  simp only [H, inv, drift, det, T, scale, add_def, add, I, J, mul_def, mul, mk.injEq]
  unfold delta at hd
  grind

/-- The tilted probe is represented by an unnormalized integer row. -/
def tilted : M := ⟨0,0,1,-3⟩
def diagProbe : M := ⟨1,0,0,0⟩
def frobSq (E : M) := normSq E.a E.b + normSq E.c E.d

/-- Dividing by the squared Frobenius norm accounts for the factor 1/√10.
    The snapshot comparison uses a symmetric probe at the reciprocal point
    and the lower link for the EP and the matched normal oscillator. -/
theorem orientations :
    let B := C 1 2 0
    let R := C 1 0 0
    let O := C 1 1 (-1)
    let A := drift 1 0 0
    B = ⟨3,1,1,1⟩ ∧ frobSq tilted = 10 ∧
    frobSq lower = 1 ∧ frobSq upper = 1 ∧ frobSq diagProbe = 1 ∧
    A * diagProbe + diagProbe * A.T + (diagProbe * R + R * diagProbe.T) = zero ∧
    path B tilted / frobSq tilted = 3/10 ∧
    path B upper = 1/2 ∧ path O lower = 1/2 ∧ path B lower = 3/2 ∧
    (3/10 : Rat) < 1/2 ∧ (1/2 : Rat) < 3/2 ∧
    sigma (drift 1 2 0) B = 2 ∧ sigma (drift 1 1 (-1)) O = 2 ∧
    snapshot B (tangent 1 2 0) = 7/4 ∧
    snapshot R diagProbe = 1/2 ∧ snapshot O (tangent 1 1 (-1)) = 1/8 ∧
    (7/4 : Rat) > 1/2 ∧ (1/2 : Rat) > 1/8 := by
  decide +kernel

/- The canonical form after an orthogonal change of basis. -/

def canonical (m d w : Rat) : M := ⟨-m+d,w,-w,-m-d⟩
def D (m d w : Rat) := m^2+w^2-d^2
def K (m d w : Rat) := covariance (canonical m d w) (w/m)
def P (m d w : Rat) := F (canonical m d w) (K m d w)
def s₀ (ρ : Rat) := ρ^2/(1-ρ^2)

variable {d w ρ : Rat}

theorem canonicalDet (m d w : Rat) : (canonical m d w).det = D m d w := by
  simp only [canonical, det, D]
  grind

theorem determinantMargin (hg : 0 < g) (hm : g ≤ m)
    (hd : d^2 ≤ (m-g)^2+w^2) :
    g^2*(2*m/g-1) ≤ D m d w ∧ 0 < g^2*(2*m/g-1) := by
  have he : g^2*(2*m/g-1) = g*(2*m-g) := by grind
  rw [he]
  unfold D
  exact ⟨by grind, Rat.mul_pos hg (by grind)⟩

theorem canonicalIdentities (hm : 0 < m) (hD : 0 < D m d w) :
    let A := canonical m d w
    let B := K m d w
    B.T = B ∧ A * B + B * A.T = I.scale (-2) ∧
    current A B = J.scale (w/m) ∧
    B.det = (1+(w/m)^2)/D m d w ∧ 0 < B.det ∧
    B.inv.tr = 2*m ∧ sigma A B = 2*w^2/m := by
  have ha : 0 < (canonical m d w).det := by rw [canonicalDet]; exact hD
  have hq : (canonical m d w).b - (canonical m d w).c =
      -(canonical m d w).tr * (w/m) := by
    simp only [canonical, tr]
    grind
  dsimp only [K]
  refine ⟨symmetric hq, lyapunov ha hq, currentEquation ha _, ?_, positiveDet ha _, ?_, ?_⟩
  · rw [detCov ha, canonicalDet]
  · rw [traceInv ha hq]
    simp only [canonical, tr]
    grind
  · rw [housekeeping ha hq]
    simp only [canonical, tr]
    grind

/-- Explicit covariance and force forms. The change y ↦ −y preserves the norm. -/
theorem quadraticForms (hm : 0 < m) (hD : 0 < D m d w) (x y : Rat) :
    let q := w/m
    (K m d w).quad x y =
      (m*(1+q^2)*normSq x y + d*(x^2-y^2-2*q*x*y))/D m d w ∧
    (P m d w).quad x y = (K m d w).quad x (-y)/(1+q^2) := by
  have ha : 0 < (canonical m d w).det := by rw [canonicalDet]; exact hD
  dsimp only
  constructor
  · simp only [K, covariance, inv, mul_def, mul, scale, flux,
      quad, canonical, det, normSq, D]
    unfold D at hD
    grind
  · rw [P, F, K, assoc, covInvH ha]
    have := oneSq (w/m)
    simp only [H, covariance, inv, mul_def, mul, scale, flux,
      quad, canonical, det, add_def, add, J, T, I]
    grind

private theorem normNonneg (x y : Rat) : 0 ≤ normSq x y := Rat.add_nonneg (sq x) (sq y)

private theorem leOfSq {u v : Rat} (hv : 0 ≤ v) (h : u^2 ≤ v^2) : u ≤ v := by
  apply Rat.not_lt.mp
  intro hgt
  have hp := Rat.mul_pos (show 0 < u-v by grind) (show 0 < u+v by grind)
  grind

private theorem nonnegDen (hr : 0 ≤ ρ) (hu : ρ < 1) : 0 < 1-ρ^2 := by
  have := Rat.mul_pos (show 0 < 1-ρ by grind) (show 0 < 1+ρ by grind)
  grind

private theorem costFactors (hg : 0 < g) (hm : g ≤ m) (hr : 0 ≤ ρ) (hu : ρ < 1)
    (hc : 2*w^2/m = 2*g*s₀ ρ) :
    (w/m)^2 ≤ s₀ ρ ∧ (w/m)^2 ≤ ρ^2 * (1+(w/m)^2) := by
  have hp : 0 < m := by grind
  have hρ := nonnegDen hr hu
  have hs : 0 ≤ s₀ ρ := Rat.mul_nonneg (sq ρ) (Rat.le_of_lt (Rat.inv_pos.mpr hρ))
  have hq : (w/m)^2 * m = g*s₀ ρ := by grind
  have h₁ : (w/m)^2 ≤ s₀ ρ := by
    apply Rat.le_of_mul_le_mul_right _ hp
    rw [hq, Rat.mul_comm (s₀ ρ)]
    exact Rat.mul_le_mul_of_nonneg_right hm hs
  have h₂ := Rat.mul_le_mul_of_nonneg_right h₁ (Rat.le_of_lt hρ)
  rw [s₀, Rat.div_mul_cancel (Rat.ne_of_gt hρ)] at h₂
  exact ⟨h₁, by grind⟩

/-- Squared version of the estimate on d, avoiding square roots. -/
private theorem radius (hg : 0 < g) (hm : g ≤ m) (hr : 0 ≤ ρ)
    (hd : d^2 ≤ (m-g)^2+w^2) (hq : (w/m)^2 ≤ ρ^2 * (1+(w/m)^2)) :
    d^2 ≤ (1+(w/m)^2)*(m-g+ρ*m)^2 := by
  have hp : 0 < m := by grind
  have h₁ := Rat.mul_le_mul_of_nonneg_left hq (sq m)
  have h₂ := Rat.mul_nonneg (sq (w/m)) (sq (m-g))
  have h₃ := Rat.mul_nonneg (Rat.le_of_lt (oneSq (w/m)))
    (Rat.mul_nonneg (show 0 ≤ m-g by grind) (Rat.mul_nonneg hr (Rat.le_of_lt hp)))
  have hw : m^2*(w/m)^2 = w^2 := by grind
  grind

/-- Cauchy–Schwarz on (x²−y², 2xy) via its two orthogonal projections. -/
private theorem directional {r : Rat} (hr : 0 ≤ r) (hd : d^2 ≤ (1+q^2)*r^2)
    (x y : Rat) :
    d*(x^2-y^2-2*q*x*y) ≤ (1+q^2)*r*normSq x y := by
  have hz := Rat.le_of_lt (oneSq q)
  apply leOfSq (Rat.mul_nonneg (Rat.mul_nonneg hz hr) (normNonneg x y))
  have h₁ := Rat.mul_nonneg (sq d) (sq (q*(x^2-y^2)+2*x*y))
  have h₂ := Rat.mul_le_mul_of_nonneg_right hd
    (Rat.mul_nonneg hz (sq (normSq x y)))
  unfold normSq at *
  grind

private theorem covBound (hg : 0 < g) (hm : g ≤ m) (hr : 0 ≤ ρ)
    (hd : d^2 ≤ (m-g)^2+w^2) (hq : (w/m)^2 ≤ ρ^2 * (1+(w/m)^2))
    (x y : Rat) :
    (K m d w).quad x y ≤ (1+ρ)/g * (1+(w/m)^2) * normSq x y := by
  have hp : 0 < m := by grind
  obtain ⟨h₀, h₁⟩ := determinantMargin hg hm hd
  have hD : 0 < D m d w := by grind
  have hrm := Rat.mul_nonneg hr (Rat.le_of_lt hp)
  have h₂ := directional (show 0 ≤ m-g+ρ*m by grind) (radius hg hm hr hd hq) x y
  have h₃ : (2*m-g+ρ*m)*g ≤ (1+ρ)*D m d w := by
    have ha := Rat.mul_nonneg (Rat.mul_nonneg hr (Rat.le_of_lt hg)) (show 0 ≤ m-g by grind)
    have hb := Rat.mul_le_mul_of_nonneg_left h₀ (show 0 ≤ 1+ρ by grind)
    have he : g^2*(2*m/g-1) = g*(2*m-g) := by grind
    rw [he] at hb
    grind
  have h₄ := Rat.mul_le_mul_of_nonneg_left h₃
    (Rat.mul_nonneg (Rat.le_of_lt (oneSq (w/m))) (normNonneg x y))
  rw [(quadraticForms hp hD x y).1]
  apply Rat.le_of_mul_le_mul_right _ hD
  rw [Rat.div_mul_cancel (Rat.ne_of_gt hD)]
  apply Rat.le_of_mul_le_mul_right _ hg
  have h₅ := Rat.mul_le_mul_of_nonneg_right h₂ (Rat.le_of_lt hg)
  have he : (1+ρ)/g * (1+(w/m)^2) * normSq x y * D m d w * g =
      (1+(w/m)^2) * normSq x y * ((1+ρ)*D m d w) := by grind
  rw [he]
  exact Rat.le_trans (by grind) h₄

/-- The margin and housekeeping constraints imply both Rayleigh bounds.
    The sign convention d ≥ 0 is unnecessary for the inequalities. -/
theorem optimum (hg : 0 < g) (hm : g ≤ m) (hd : d^2 ≤ (m-g)^2+w^2)
    (hr : 0 ≤ ρ) (hu : ρ < 1) (hc : 2*w^2/m = 2*g*s₀ ρ) (x y : Rat) :
    (P m d w).quad x y ≤ (1+ρ)/g * normSq x y ∧
    (K m d w).quad x y / 2 ≤ (1+ρ)*(1+s₀ ρ)/(2*g) * normSq x y := by
  obtain ⟨h₀, h₁⟩ := determinantMargin hg hm hd
  have hD : 0 < D m d w := by grind
  obtain ⟨hs, hq⟩ := costFactors hg hm hr hu hc
  constructor
  · rw [(quadraticForms (show 0 < m by grind) hD x y).2]
    apply Rat.le_of_mul_le_mul_right _ (oneSq (w/m))
    rw [Rat.div_mul_cancel (Rat.ne_of_gt (oneSq (w/m)))]
    apply Rat.le_trans (covBound hg hm hr hd hq x (-y))
    unfold normSq
    grind
  · have ha := covBound hg hm hr hd hq x y
    have hb : 0 ≤ (1+ρ)/g * normSq x y := Rat.mul_nonneg
      (Rat.mul_nonneg (by grind) (Rat.le_of_lt (Rat.inv_pos.mpr hg))) (normNonneg x y)
    have he := Rat.mul_le_mul_of_nonneg_left hs hb
    have hh : (1+ρ)*(1+s₀ ρ)/(2*g) * normSq x y =
        (1+ρ)/g * (1+s₀ ρ) * normSq x y / 2 := by grind
    rw [hh]
    grind

theorem pathRows (B E : M) : path B E =
    B.quad E.a E.b / 2 + B.quad E.c E.d / 2 := by
  simp only [path, quad, tr, T, mul_def, mul]
  grind

theorem pathOptimum (hg : 0 < g) (hm : g ≤ m) (hd : d^2 ≤ (m-g)^2+w^2)
    (hr : 0 ≤ ρ) (hu : ρ < 1) (hc : 2*w^2/m = 2*g*s₀ ρ) (E : M) :
    path (K m d w) E ≤ (1+ρ)*(1+s₀ ρ)/(2*g) * frobSq E := by
  have h₁ := (optimum hg hm hd hr hu hc E.a E.b).2
  have h₂ := (optimum hg hm hd hr hu hc E.c E.d).2
  rw [pathRows, frobSq]
  grind

def row (x y : Rat) : M := ⟨0,0,x,y⟩

theorem rowPath (B : M) (x y : Rat) :
    frobSq (row x y) = normSq x y ∧ path B (row x y) = B.quad x y / 2 := by
  simp only [pathRows, row, frobSq, normSq, quad]
  grind

private theorem absSq (a : Rat) : a.abs^2 = a^2 := by
  rcases Rat.le_total (a := 0) (b := a) with h | h
  · rw [Rat.abs_of_nonneg h]
  · rw [Rat.abs_of_nonpos h]; grind

theorem defective (g : Rat) (hd : d = w.abs) (hp : 0 < d) :
    let N := canonical g d w + I.scale g
    N ≠ zero ∧ N * N = zero := by
  have he : d^2 = w^2 := by rw [hd, absSq]
  simp only [canonical, I, scale, add_def, add, mul_def, mul, zero, mk.injEq]
  grind

private theorem witness {r : Rat} (hd : 0 < d) (hr : 0 ≤ r) (he : r^2 = d^2*(1+q^2)) :
    ∃ x y : Rat, 0 < normSq x y ∧ d*(x^2-y^2-2*q*x*y) = r*normSq x y := by
  refine ⟨r+d, -q*d, ?_, ?_⟩
  · have := Rat.pow_pos (n := 2) (show 0 < r+d by grind)
    have := sq (-q*d)
    unfold normSq
    grind
  · unfold normSq
    grind

private theorem epCost (hg : 0 < g) (hc : 2*w^2/g = 2*g*s₀ ρ) :
    (w/g)^2 = s₀ ρ := by grind

/-- At a rational EP satisfying the cost constraint, two reflected directions
    attain the two bounds. Homogeneity avoids assuming a rational unit vector. -/
theorem attainment (hg : 0 < g) (hd : d = w.abs) (hp : 0 < d)
    (hr : 0 ≤ ρ) (hu : ρ < 1) (hc : 2*w^2/g = 2*g*s₀ ρ) :
    ∃ x y : Rat, 0 < normSq x y ∧
      (P g d w).quad x (-y) = (1+ρ)/g * normSq x (-y) ∧
      (K g d w).quad x y / 2 = (1+ρ)*(1+s₀ ρ)/(2*g) * normSq x y ∧
      path (K g d w) (row x y) = (1+ρ)*(1+s₀ ρ)/(2*g) * frobSq (row x y) := by
  have hs := epCost hg hc
  have he : d^2 = w^2 := by rw [hd, absSq]
  have hD : D g d w = g^2 := by unfold D; grind
  have hD' : 0 < D g d w := by rw [hD]; exact Rat.pow_pos hg
  have hz := oneSq (w/g)
  have hρ : ρ^2*(1+(w/g)^2) = (w/g)^2 := by
    have := nonnegDen hr hu
    rw [hs, s₀]
    grind
  have hr₀ := Rat.mul_nonneg (Rat.mul_nonneg (Rat.le_of_lt hg) hr) (Rat.le_of_lt hz)
  have hr₂ : (g*ρ*(1+(w/g)^2))^2 = d^2*(1+(w/g)^2) := by
    have hw : g^2*(w/g)^2 = w^2 := by grind
    grind
  obtain ⟨x, y, hn, hw⟩ := witness hp hr₀ hr₂
  clear hc he hρ hr₂ hr₀
  have hK : (K g d w).quad x y = (1+ρ)/g * (1+(w/g)^2) * normSq x y := by
    rw [(quadraticForms hg hD' x y).1, hw, hD]
    clear hw
    have := Rat.pow_pos (n := 2) hg
    grind
  clear hw
  refine ⟨x,y,hn,?_,?_,?_⟩
  · rw [(quadraticForms hg hD' x (-y)).2, show - -y = y by grind, hK,
      show normSq x (-y) = normSq x y by unfold normSq; grind]
    grind
  · rw [hK, hs]
    grind
  · rw [(rowPath _ x y).2, (rowPath (K g d w) x y).1, hK, hs]
    grind

/-- The matched oscillator has a lower force response than the reciprocal
    baseline at positive cost. The path value is the same for every direction. -/
theorem normal (hg : 0 < g) (hc : 2*w^2/g = 2*g*s₀ ρ) (x y : Rat) :
    sigma (canonical g 0 w) (K g 0 w) = 2*g*s₀ ρ ∧
    (P g 0 w).quad x y = 1/(g*(1+s₀ ρ)) * normSq x y ∧
    (K g 0 w).quad x y / 2 = 1/(2*g) * normSq x y := by
  have hs := epCost hg hc
  have hD : 0 < D g 0 w := by
    have := sq w
    have := Rat.pow_pos (n := 2) hg
    unfold D
    grind
  have hK (u v : Rat) : (K g 0 w).quad u v = normSq u v / g := by
    rw [(quadraticForms hg hD u v).1]
    unfold D at *
    grind
  refine ⟨(canonicalIdentities hg hD).2.2.2.2.2.2.trans hc, ?_, ?_⟩
  · rw [(quadraticForms hg hD x y).2, hK, hs]
    simp only [normSq, Rat.div_def, Rat.inv_mul_rev]
    grind
  · rw [hK]
    grind

theorem strictGain (hg : 0 < g) (hr : 0 < ρ) (hu : ρ < 1) :
    1/(g*(1+s₀ ρ)) < 1/g ∧ 1/g < (1+ρ)/g ∧
    1/(2*g) < (1+ρ)*(1+s₀ ρ)/(2*g) := by
  have hs : 0 < s₀ ρ :=
    Rat.mul_pos (Rat.pow_pos hr) (Rat.inv_pos.mpr (nonnegDen (Rat.le_of_lt hr) hu))
  have hz : 0 < 1+s₀ ρ := by grind
  have h₂ : 0 < 2*g := by grind
  refine ⟨(Rat.div_lt_iff (Rat.mul_pos hg hz)).mpr ?_, (Rat.div_lt_iff hg).mpr ?_,
    (Rat.div_lt_iff h₂).mpr ?_⟩
  · have he : 1/g * (g*(1+s₀ ρ)) = 1+s₀ ρ := by grind
    rw [he]
    grind
  · rw [Rat.div_mul_cancel (Rat.ne_of_gt hg)]
    grind
  · rw [Rat.div_mul_cancel (Rat.ne_of_gt h₂)]
    have := Rat.mul_pos hr hs
    grind

theorem zeroCost (hg : 0 < g) (x y : Rat) :
    (P g 0 0).quad x y = 1/g * normSq x y ∧
    (K g 0 0).quad x y / 2 = 1/(2*g) * normSq x y := by
  have hc : 2*0^2/g = 2*g*s₀ 0 := by rw [show s₀ 0 = 0 by decide +kernel]; grind
  have hn := (normal hg hc x y).2
  rw [show s₀ 0 = 0 by decide +kernel, Rat.add_zero, Rat.mul_one] at hn
  exact hn

/-- A positive-cost instance entirely within the rational domain. -/
theorem exampleEP :
    (3 : Rat) = (3 : Rat).abs ∧ (0 : Rat) < 3 ∧
    (2*3^2/4 : Rat) = 2*4*s₀ (3/5) ∧
    (0 : Rat) < 3/5 ∧ (3/5 : Rat) < 1 ∧
    (P 4 3 3).quad 3 1 = (1+3/5)/4 * normSq 3 1 ∧
    path (K 4 3 3) (row 3 (-1)) = (1+3/5)*(1+s₀ (3/5))/(2*4) * normSq 3 (-1) := by
  decide +kernel

end GhostOpen.Ep
