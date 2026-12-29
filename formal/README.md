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

Each module checks a finite algebraic step of the linked derivation. All
scalar calculations use `Rat` or `Int`. The analytical arguments
in the notes cover real parameters and continuous-time dynamics.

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

### [Five-state counterexample, §4E](../docs/04_temporal_multiplexing_and_clocks.md)

At $b=100$, [Five](GhostOpen/Five.lean) checks the zero root and the four
sign changes of the cleared characteristic polynomial at $1,50,100,150,200$.
For $\omega=10$, `centered` and `recurrence` check the readout, its DC
normalization and both components of all five cyclic equations using integer
numerators over a common denominator. Theorem `violation` then computes
$R=3544856638702/1489190528035>119/50$. The notes supply the argument
from signs to real roots, the spectral reduction, continuity under positive
rate perturbations and the large-$b$ limit.

`blockGap` verifies the five-state fast-block square and the resulting
inequality. In the same module, `GhostOpen.Six.shortcut` and
`GhostOpen.Six.oneWay` check the readout, centering, DC equation,
both components of the frequency-714 resolvent and the two exact ratios
above 3. Sections 4E–4G supply the general variational argument, root
counts and uniform-ring comparison.
