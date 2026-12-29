# Exact algebra in Lean 4

The package uses Lean 4.37.1 with its bundled library. The manifest has no
external packages. With the pinned toolchain installed, run these commands
from the repository root.

```sh
cd formal
lake build
```

The Python test `tests/test_formal.py` scans the sources for proof holes and
added axioms. When Lake is available it also builds a fresh copy, excluding
cached files. The proofs use exact rational arithmetic and Lean's kernel.

## [Exact Theorem / Analytical Proof] Scope of the certificates

The modules cover finite algebra in all six studies. The proofs use
integers, rationals and, for the channel inequalities, ordered fields from
Lean's bundled library. The notes supply the continuous-time arguments
and the passage from the models to the certified formulas.

### [Equilibrium response, §1B](../docs/01_adaptation_and_bode_wall.md)

In [Adaptation](GhostOpen/Adaptation.lean), a finite list gives nonnegative
weights $w_i$, propagator factors $p_i\in[0,1]$ and centered coordinates
$x_i,y_i$. With $\sum w_i x_i^2=\sum w_i y_i^2=1$, write
$\rho=\sum w_i x_i y_i$ and $F=\sum w_i x_i y_i(1-p_i)$.
Theorems `envelope`, `magnitude` and `zeroCorrelation` give

$$
(\rho-1)/2\le F\le(\rho+1)/2,\qquad
|F|\le(1+|\rho|)/2,\qquad
\rho=0\ \Longrightarrow\ |F|\le1/2.
$$

`reversiblePair` verifies that the independent spin transition matrix is
symmetric and stochastic, with the two specified spin eigenvalues.
`sharp` uses weights $(1\pm\rho)/2$ and factors $\varepsilon,1-\varepsilon$.
Swapping the factors puts the response exactly $\varepsilon$ inside the
opposite endpoint. The finite-time spin example takes $0<\varepsilon<1$.
The endpoint $\varepsilon=0$ describes a limit. The notes derive the
response formula, spectral representation and continuous-time realization.

### [Sensing and control, §2](../docs/02_coarse_graining_ceo_control.md)

[Sensing](GhostOpen/Sensing.lean) proves `strictBernoulli` by induction
for every natural $k\ge2$ and $u>0$. For $q=1+u$, `ceilingGap` gives
$1+k(q-1)<q^k$ and `precisionGap` gives
$j_{\rm dist}(k,q,r)<j_{\rm pool}(k,q^k,r)$ for $r>0$.

`firstStep` and `firstStepSign` identify the exact numerator
$r(q-1)^2(q-r)$ over $(q+r)(q^2+r)$. The sign is that of $q-r$ when
$q$ is the two-cell factor. `firstStepSignSquared` gives the $q^2-r$
version for arguments $q^2,q^4$. `signCounterexample` distinguishes
the conventions at $q=2,r=3$.

`fixedBudget` checks the one-, two- and four-cell fractions.
`cubeBounds`, `ratioIncreasing` and `threeCells` bound the positive
cube root of 256 between $634/100$ and $635/100$ and prove that the
three-cell precision is below $57/7$. `powerBounds` and `eightCells`
give $6/5<q<5/4$ and $B_{\rm dist}<4<B_{\rm pool}$ for positive
$q$ with $q^{16}=32$. The power hypotheses are in an ordered field
so they can describe irrational roots. The notes provide the roots,
Gaussian conditioning and variance recursion.

### [Closure phase and periodograms, §3B and 3D](../docs/03_reporter_lag_gauge_triad.md)

[Phase](GhostOpen/Phase.lean) represents complex numbers as rational pairs.
`cycle` multiplies the three channel factors and obtains
$(|h_1|^2 |h_2|^2 |h_3|^2,0)$. Theorem `gainNonnegative` checks the sign.
Theorem `singleWindow` also divides each edge by a common $L>0$ and
checks the exact real product, zero imaginary part and nonnegativity.
`distinctTriples` proves the seven-sum identity for ordered pairwise
distinct indices in `Fin n` with arbitrary rational complex entries.
Independence, moment assumptions and statistical calibration are treated
in §3D.

### [Three-state spectra, §4](../docs/04_temporal_multiplexing_and_clocks.md)

[Clocks](GhostOpen/Clocks.lean) starts with symmetric edge fluxes $a,b,c$
and the common half-current $j$. For $T=ab+bc+ca$ and $\kappa=j^2/T$,
`strictFlux` proves $0\le\kappa<1/3$ when all three fluxes exceed $|j|$.
`weakFlux` allows equality and gives $\kappa\le1/3$. An irreducible
three-state chain has at least two positive symmetric edge fluxes, so
$T>0$. The extra case $T=0$ uses Lean's convention $j^2/0=0$ and lies
outside that model.

For the fast symmetric readout, `gap` and `gapNonnegative` certify

$$
(1+\kappa)H-N=(1+\kappa)\big[(y-\kappa t)^2+y+\kappa t^2\big]\ge0.
$$

For $t>0$, $y\ge0$, `denominator` proves $H>0$ and `ceiling` gives
$N/H\le1+\kappa<4/3$ under the strict flux assumptions. Theorem
`strictRatio` proves $N/H<4/3$ even when $\kappa=1/3$. The reduction
from arbitrary generators and readouts to this rational function, the
sharp limiting family and the affinity refinement are in the notes.

[Counterexample](GhostOpen/Counterexample.lean) checks the displayed row
generator, stationary law and centered readout from §4. It verifies the
broken balance condition, variance $8$, decay moment $144$ and
$\det(rI+Q)=r(r^2-24r+117)$ with discriminant $108>0$ for the quadratic.
`resolvent` checks the matrix equation after clearing its denominator.
Starting with the spectral formula derived by Fourier transformation in
the notes, `dc`, `normalized`, `reduced` and `peak` give $S(0)=32/39$ and

$$
\frac{S(\omega)}{S(0)}=\frac{13689+351x}{13689+342x+x^2}>1
\quad\text{for every }0<x=\omega^2<9.
$$

### [Four-state cycle comparison, §4C](../docs/04_temporal_multiplexing_and_clocks.md)

[Four](GhostOpen/Four.lean) proves the quadratic inequality per directed
cycle and sums it over any finite list with nonnegative weights. Given
positive DC power and the strict energy inequality for the real part of
the potential, `ceiling` gives a ratio below 2. The bipolar example
$K=8$, $r=1$, $\omega=4$ realizes the hypotheses and gives $16/9$.
The notes supply the stationary cycle decomposition, the resolvent
identities and strict energy inequality, and the sharp limiting families.

### [Five-state bounds and six-state examples, §§4E–4F](../docs/04_temporal_multiplexing_and_clocks.md)

At $b=100$, [Five](GhostOpen/Five.lean) checks the zero root and the four
sign changes of the cleared characteristic polynomial at $1,50,100,150,200$.
For $\omega=10$, `centered` and `recurrence` check the readout, its DC
normalization and both components of all five cyclic equations using integer
numerators over a common denominator. Theorem `violation` then computes
$R=3544856638702/1489190528035>119/50$. The notes supply the argument
from signs to real roots, the spectral reduction, continuity under positive
rate perturbations and the large-$b$ limit.

For arbitrary one-way five-cycles, `powerRow` proves the telescoping
identity for a single complex recurrence. `cornerSOS` certifies
$168q^\top A q\ge0$ for the exceptional box of (4.3), using five
squares. `boxColumns` checks all five quartic expansions before
positive column scaling. `boxPositive` proves positivity given a
strictly positive leading coefficient, positive upper-endpoint weights
and nonnegative remaining terms. `finiteRatio` turns
$5\|\Delta x\|^2+6\|\Delta y\|^2<12\|f\|^2$ into $R<12/5$.

The [integer checker](../tests/test_five_certificate.py) computes the
24-dimensional determinant, interpolates it and verifies the coefficient
conditions on all 105 boxes. These enumerations are outside Lean.
For the unrestricted bound (4.4), `mixedCycles` enumerates the 83
possible partners and checks four positive real leading minors of each
grounded Hermitian test by expansion over Gaussian integers. Python
independently checks the real eight-dimensional matrices.
`sectorArithmetic` verifies the rational constants. The Schur complement,
continuity, cycle decomposition and operator estimates are in §4E.

`blockGap` verifies the five-state fast-block square and the resulting
inequality. In the same module, `GhostOpen.Six.shortcut` and
`GhostOpen.Six.oneWay` check the readout, centering, DC equation,
both components of the frequency-714 resolvent and the two exact ratios
above 3. Sections 4E–4G supply the general variational argument, root
counts and uniform-ring comparison.

### [Exceptional points and optimal probes, §5](../docs/05_non_hermitian_ep_sensing.md)

[Ep](GhostOpen/Ep.lean) defines rational two-by-two matrices.
`linkIdentities` verifies the Lyapunov equation, covariance determinant,
current and housekeeping rate. `longRecord` checks force-information
cancellation for any invertible transfer matrix. `tangentEquation` checks
the differentiated Lyapunov equation and `snapshotFormula` evaluates
the covariance score trace. `forceEP`, `coalescence` and `orientations`
check the finite EP formulas, the path rates $3/10<1/2<3/2$ and
the snapshot comparison $7/4>1/2>1/8$ with the probes specified in §5.

In canonical coordinates `canonicalIdentities` and `determinantMargin`
give the covariance, cost and positive determinant bound. With
$s_0=\rho^2/(1-\rho^2)$, $0\le\rho<1$, `optimum` proves for every vector
$$
 v^\top Fv\le\frac{1+\rho}{g}\|v\|^2,\qquad
 \tfrac12v^\top Cv\le\frac{(1+\rho)(1+s_0)}{2g}\|v\|^2.
$$
`pathOptimum` sums the latter inequality over tangent rows. `defective`
and `attainment` prove nilpotence of the nonzero shifted drift and
give attaining directions when rational $m=g,d=|w|>0$ satisfy the cost
constraint. A rational $\rho$ alone need not give a rational $w$.
`exampleEP` uses $g=4,d=w=3,\rho=3/5$. Homogeneity avoids square roots
in normalizing the probes. `normal` and `strictGain` compare with the
matched oscillator's $1/[g(1+s_0)]$ and $1/(2g)$ and with the reciprocal
force value $1/g$. `zeroCost` checks the isotropic case. Real orthogonal
reduction, existence of the real optimizer and the statistical meaning of
the traces are established in the notes.

### [Cross-scale prediction, repair and sorting, §6](../docs/06_emergence_and_lockin.md)

In [Emergence](GhostOpen/Emergence.lean), `reversibleCopy` checks detailed
balance and the output probabilities under the two uniform interventions.
`interventionGap` compares the exponentiated information values.
For two rational decay factors, `closureGap` gives the excess of the
second-lag correlation over the squared first-lag correlation,
$w(1-w)(a-b)^2$. `hiddenPrediction` proves that the ratio of scalar to
full-state prediction error variances exceeds one for $0<w<1$ and
$0<b<a<1$.

The module checks the recruitment fold at $J=4\mu$, the positive-leak
cubic and one step of the passage-time recursion. The feedback proofs
cover fixed points, signs for pulse growth and return, the trace crossing
at $\tau=5/6$ and the Liénard energy identity and sign conditions.
The notes give the Gaussian conditioning, escape asymptotics and
continuous-time arguments for recovery and periodic orbits.

`shockStationary` and `shockVariance` give the uniform law and variance
$N(N+2)/12$ for a reflecting wall. The notes derive the finite open
TASEP profile separately. For conserved exchange, `localBalance` checks
adjacent swaps and `qBinomialProduct` proves the partition product with
denominators cleared. For rational $0<r<s<1$, `uniformEnergyBounds`
bounds the inversion tail and second moment independently of the
particle and vacancy counts.
