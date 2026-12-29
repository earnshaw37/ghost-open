# 5. What does coalescence buy a noisy sensor?

## [Exact Theorem / Analytical Proof] Model and comparisons

Take two even concentrations with linearized dynamics
$dx=(Ax+f)\,dt+\sqrt{2D}\,dW$. The constant bath $D=BB^\top/2$ is
positive definite and independent of the parameter. Observe both coordinates
unless a readout is specified. In coordinates $D^{-1/2}x$ the diffusion is
$I$. Transform the drift, tangent $E=\partial_\epsilon A$ and force by the
same change of coordinates, using similarity for matrices. This preserves
likelihood ratios since the Jacobian cancels. Norm budgets below are in
these **whitened** coordinates. For example a diagonal physical bath changes
the upper link by $\sqrt{D_{22}/D_{11}}$ and the lower link and its tangent
by the inverse factor. Ignoring that derivative changes the comparison.

Work first with
$$
 A=\begin{pmatrix}-g&b\\ \epsilon&-g\end{pmatrix},
 \quad g>0,\quad \Delta=g^2-b\epsilon>0,\quad E=e_2e_1^\top .
$$

Its eigenvalues are $-g\pm\sqrt{b\epsilon}$. For $b\ne0$, $\epsilon=0$
is defective, with stability margin $g$ (the negative of the largest
eigenvalue real part). Away from it the margin is
$g-\operatorname{Re}\sqrt{b\epsilon}$. Match margins **at the operating
point** and hold the nominal reference fixed when taking derivatives.
The spectral projectors are $(I\pm(A+gI)/\sqrt{b\epsilon})/2$. Their
squared Frobenius norms (modal excess-noise factors) are
$1/2+(b^2+\epsilon^2)/(4|b\epsilon|)$. They diverge. The two modal
coefficients are driven by the same vector noise and cannot be added as
independent powers.

Write $C=\Sigma$, $s=(b+\epsilon)/(2\Delta)$, $L=4g^2+(b-\epsilon)^2$.
Differentiating the second moment at stationarity gives $AC+CA^\top=-2I$.
Its diagonal equations give $g C_{11}=1+b C_{12}$ and
$g C_{22}=1+\epsilon C_{12}$. Substitution in the off-diagonal equation
$2g C_{12}=b C_{22}+\epsilon C_{11}$ yields

$$
 C=\begin{pmatrix}(1+bs)/g&s\\s&(1+\epsilon s)/g\end{pmatrix},
 \qquad \det C=L/(4g^2\Delta).
$$

A stable drift makes the solution unique because the difference of two solutions
is invariant under $X\mapsto e^{At}Xe^{A^\top t}$ and tends to zero.
With zero force, the stationary probability current per density is
$(A+C^{-1})x$. The entropy rate in units of $k_B$ is its mean squared
norm. Indeed the reversed stationary drift changes the sign of the
current, so differs by twice this velocity. The short-time Gaussian
relative entropy per time is the squared drift difference divided by
four. Put $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$.
Then $AC+I=(b-\epsilon)J/(2g)$ and
$\operatorname{tr}C^{-1}=2g$ by the Lyapunov equation. Hence

$$
 \sigma=\dot\Sigma_{\rm NESS}/k_B
 =\operatorname{tr}[(AC+I)C^{-1}(AC+I)^\top]
 =\frac{(b-\epsilon)^2}{2g}.
$$

Constant forcing just translates this current pattern. The calculation
assumes both coordinates are even. A mechanical momentum would change
the reversal convention.

## [Falsified Hypothesis / Counterexample] A square-root splitting yields singular information

**Static input.** Let $H=-A^{-1}=\Delta^{-1}
\left(\begin{smallmatrix}g&b\\\epsilon&g\end{smallmatrix}\right)$.
A linear readout $v$ has snapshot squared SNR $(v^\top Hf)^2/(v^\top C v)$.
Applying Cauchy–Schwarz in the $C$ metric gives optimum $f^\top F f$,
$F=H^\top C^{-1}H$, at $v=C^{-1}Hf$. At the exceptional point (EP) put
$t=b/g$, $X=t^2$. Direct multiplication gives

$$
 gF=\frac1{4+X}\begin{pmatrix}4&2t\\2t&4+2X\end{pmatrix},
 \qquad \lambda(gF)=1\pm\sqrt{X/(4+X)} .
$$

The reciprocal drift $-gI$ has $gF=I$. For unit force the EP can lose
almost all snapshot sensitivity or gain up to a factor approaching two.
For force $e_2$ read at $e_1$ alone the gain in the mean grows linearly
in $b$ but squared SNR is $2X/[g(2+X)]$. To see why the gain cancels
for long records, observe that the covariance of the time average times record length converges
to the integral of the lag covariance, $S(0)=2HH^\top$ (integrate over the
time square and use exponential decay). Therefore
$H^\top S(0)^{-1}H=I/2$, independent of the drift. A fixed scalar
projection cannot exceed this optimum.

**Drift inference.** Set $f=0$. A stationary Gaussian draw has covariance
score $(x^\top C^{-1}C'C^{-1}x-\operatorname{tr}(C^{-1}C'))/2$.
Diagonalizing in standardized coordinates leaves independent centered
squares of variance two. Thus its Fisher information (FI) is
$\mathcal I_0=\operatorname{tr}[(C^{-1}C')^2]/2$. Here
$s'=(g^2+b^2)/(2\Delta^2)$, $C'_{11}=bs'/g$,
$C'_{22}=(s+\epsilon s')/g$. Using
$\operatorname{tr}(C^{-1}C')=(\ln\det C)'$ and
$\det(C^{-1}C')=-(g^2+b^2)/(\Delta L)$ in the two-dimensional trace identity gives

$$
 \mathcal I_0=\frac12\left(\frac b\Delta-\frac{2(b-\epsilon)}L\right)^2
 +\frac{g^2+b^2}{\Delta L},\qquad
 g^2\mathcal I_0\big|_{\epsilon=0}=
 \frac{X^3+6X^2+14X+8}{2(X+4)^2}.
$$

All these observables are regular as $\epsilon\to0$ at fixed $b,g$.
A pole at $\Delta=0$ instead signals instability. More generally a smooth
stable drift with a fixed nonsingular bath has a smooth covariance by
invertibility of the finite-dimensional Lyapunov operator proved above.

## [Exact Theorem / Analytical Proof] Trajectory and frequency information

For any drift tangent $E$, sample at interval $h$. Write $P=e^{Ah}$,
$N=C-PCP^\top$. The exact conditional law is $\mathcal N(Px,N)$ in Gaussian
notation. Its mean and covariance scores have zero cross moment by odd
symmetry. Each transition score has zero conditional expectation, so the
information adds across transitions and to the initial snapshot. The
transition FI per time is

$$
 \mathcal I_h=\frac1h\left\{
 \operatorname{tr}(N^{-1}P'C P'^\top)
 +\tfrac12\operatorname{tr}[(N^{-1}N')^2]\right\}.
$$

Since $P'=hE+O(h^2)$, $N=2hI+O(h^2)$ and $N'=O(h^2)$, arbitrarily dense
sampling gives the continuous trajectory rate
$$
 \mathcal I_{\rm path}=\tfrac12\operatorname{tr}(ECE^\top)
 =\frac{1+bs}{2g}\quad\text{for the lower link}.
$$
One can take the path limit **before** differentiating. Compare drifts
$A$ and $\widetilde A$ at fixed diffusion. On each grid the conditional
covariances differ by $O(h^2)$ and their KL contribution per step is
$O(h^2)$ by the quadratic expansion of $x-1-\log x$. The conditional
means differ by $h(A-\widetilde A)x+O(h^2\|x\|)$. Their expected KL per
step is $h\,\operatorname{tr}[(A-\widetilde A)C(A-\widetilde A)^\top]/4
+O(h^2)$. Nested grids recover path KL by the bounded-test argument in
[note 3](03_reporter_lag_gauge_triad.md). Thus the last trace divided by
four is the exact path KL rate. Twice its quadratic coefficient under
$\widetilde A=A+\delta E$ gives the FI rate above.
The same limit follows directly from the innovation score
$\tfrac12\int(Ex)^\top(dx-Ax\,dt)$ since its left-endpoint sums have orthogonal
noise increments of variance $\tfrac12 E_{\rm stat}\|Ex\|^2dt$.
For a constant force tangent replace $Ex$ by that force. This recovers the
time-average result. A stationary record of duration $T$ includes
$\mathcal I_0+T\mathcal I_{\rm path}$.

Use two-sided angular spectra. Put $G=(i\omega I-A)^{-1}$,
$S=2GG^*$, $K=EG$. Since $G'=GEG$, conjugating $S'$ by $G^{-1}$ and
its adjoint gives $2(K+K^*)$. The frequency decomposition is
$$
 i(\omega)=\frac{\operatorname{tr}[(S^{-1}S')^2]}{4\pi}
 =\frac{\|K+K^*\|_F^2}{4\pi}.
$$
For the link, with $z=g+i\omega$, $d=z^2-b\epsilon$, its numerator is
$2|z/d|^2+4b^2(\operatorname{Re}(1/d))^2$.
To verify the normalization, expand the squared norm as
$2\|K\|_F^2+2\operatorname{Re}\operatorname{tr}K^2$. The second term
integrates to zero by closing in the lower half-plane (no poles and
quadratic decay). The first integrates to the stated rate because
$\int GG^*d\omega/(2\pi)=C/2$ by the transform of
$e^{At}\mathbf1_{t\ge0}$ and the integral Lyapunov solution.
This decomposition concerns a fully observed stationary process. A
partially observed process can lose information.

## [Exact Theorem / Analytical Proof] Cost and direction at a matched margin

* At the EP, $\sigma=gX/2$ and $\mathcal I_{\rm path}=(1+X/2)/(2g)$
  for the lower link. The ratio is $1/(g^2X)+1/(2g^2)$ and decreases
  with $X$. Subtracting the reciprocal operating-point baseline $1/(2g)$
  leaves exactly $1/(2g^2)$ gain per unit entropy. Likewise
  $(\mathcal I_0-1/(4g^2))/\sigma=
  (2X^2+11X+20)/(2g^3(X+4)^2)$ increases to $1/g^3$ (differentiate).
  Raw FI divided by zero housekeeping at equilibrium is undefined.
* At $-gI$, a unit Frobenius tangent gives path rate $1/(2g)$ and
  snapshot FI $\|\operatorname{sym}E\|_F^2/(2g^2)$ by differentiating
  the Lyapunov equation. This distinguishes a reciprocal **operating
  point** with a one-way probe from a family that stays reciprocal under
  a symmetric probe. For any symmetric stable drift with margin $g$,
  diagonalize its decay rates $\lambda_i\ge g$. A symmetric tangent has
  $C'_{ij}=E_{ij}/(\lambda_i\lambda_j)$, so the same two maxima hold.
  At $X=4$ the EP link gives $g^2\mathcal I_0=7/4$, exceeding even the
  reciprocal symmetric maximum $1/2$.
* A normal rotation $-gI+(b/2)J$ matches both margin and entropy. Its
  $C=I/g$ and every unit drift tangent gives rate $1/(2g)$.
  For $s_0=\sigma/(2g)$, its force matrix is
  $F=I/[g(1+s_0)]$ since $AA^\top=g^2(1+s_0)I$. At positive cost
  this lies strictly below the reciprocal force benchmark $I/g$.
  Substituting the nominal links $(b/2,-b/2)$ gives snapshot link FI
  $1/(4g^2+b^2)$. At the EP the upper-link tangent also has rate
  $1/(2g)$, so paying more for stronger shear lowers its FI per cost.
  Even among probes producing square-root splitting there are losses.
  At $g=1,b=2$, $E=e_2(1,-3)/\sqrt{10}$ gives rate $3/10$ since
  $C=\left(\begin{smallmatrix}3&1\\1&1\end{smallmatrix}\right)$,
  versus $3/2$ for the lower link. Both have $E_{21}\ne0$, so their
  split is $2\sqrt{bE_{21}\delta+O(\delta^2)}$ for perturbation $\delta$.

### A sharp optimum over all stable real two-dimensional drifts

Fix margin $g$ and entropy rate $\sigma$. Put $s_0=\sigma/(2g)$,
$\rho=\sqrt{s_0/(1+s_0)}$. Optimizing separately over unit whitened
forces and unit Frobenius drift tangents gives the sharp bounds
$$
 \lambda_{\max}(F)\le\frac{1+\rho}{g},\qquad
 \max_{\|E\|_F=1}\mathcal I_{\rm path}
 =\frac{\lambda_{\max}(C)}2\le\frac{(1+\rho)(1+s_0)}{2g}.
$$
At positive cost both are attained at an EP. This gives a regime where a
normal oscillator cannot match an optimally oriented sensor, despite the
absence of singular FI.

**Proof.** Orthogonally diagonalize the symmetric part to write
$A=-mI+\operatorname{diag}(d,-d)+wJ$, $d\ge0$. The margin gives
$m\ge g$ and $d^2\le(m-g)^2+w^2$ by the quadratic formula.
Write $AC=-I+qJ$. Symmetry of $C=A^{-1}(-I+qJ)$ gives $q=w/m$.
Then $\operatorname{tr}C^{-1}=2m$, $\sigma=2w^2/m$,
$\det C=(1+q^2)/(m^2+w^2-d^2)$. Solving for the two eigenvalues gives
$$
 \lambda_{\max}(C)=\frac{(1+q^2)m}{m^2+w^2-d^2}
 \left(1+\frac{d}{\sqrt{m^2+w^2}}\right).
$$
Since $H=C(I-qJ)^{-1}$, $F$ is orthogonally similar to $C/(1+q^2)$.
Let $z=m/g\ge1$, so $q^2=s_0/z$. Now
$$
 \frac{d}{\sqrt{m^2+w^2}}\le
 \frac{z-1}{z}+\sqrt{\frac{s_0}{z+s_0}}\le\frac{z-1}{z}+\rho.
$$
Using $m^2+w^2-d^2\ge g^2(2z-1)$ gives
$g\lambda_{\max}(F)\le1+\rho z/(2z-1)\le1+\rho$.
Multiply by $1+q^2\le1+s_0$ for the covariance bound. A rank-one
tangent whose right vector is the leading covariance eigenvector attains
the fixed-drift path maximum. At $m=g$, $d=|w|>0$ every inequality is an
equality and $(A+gI)^2=0$ with $A+gI\ne0$. In the triangular EP basis
one can choose left vector $e_2$ so this tangent also splits the eigenvalues.
For zero cost a reciprocal isotropic drift suffices.

The [Lean certificate](../formal/GhostOpen/Ep.lean) uses
$s_0=\rho^2/(1-\rho^2)$ and proves the two Rayleigh inequalities
directly for rational coordinates. Attainment there assumes a rational
shear $w$ satisfying the matched-cost equation. Over the reals one
can always choose $w=g\sqrt{s_0}$.

## [Numerical / Stochastic Observation] Checks

`ep.experiment()` uses $g=1,b=2$, sweeps through zero from either side,
integrates the frequency density and simulates exact Gaussian transitions
to check both score variances. Tests include independent Lyapunov solves,
finite spectral differences, anisotropic whitening and randomized attacks on
the optima with real and complex eigenvalues. The optimization fixes neither
state variance nor a biochemical production budget beyond housekeeping.
Changing those constraints defines a different comparison.
