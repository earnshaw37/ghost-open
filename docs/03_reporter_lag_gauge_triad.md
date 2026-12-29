# 3. Reporter-lag gauge freedom and the spectral Wilson loop

## [Falsified Hypothesis / Counterexample] Falsification 3. An arrow in two reporter traces requires a driven bath

Let $X$ be two even coordinates of the stationary Langevin system

$$
 dX=-\lambda X\,dt+\sqrt{2\lambda}\,C^{1/2}dW,\qquad
 C=\begin{pmatrix}1&\rho\\ \rho&1\end{pmatrix},
 \quad \lambda>0,\quad 0<|\rho|<1.
$$

At unit temperature the potential is $x^TC^{-1}x/2$ and the mobility is
$\lambda C$. The stationary density $p=N(0,C)$ has current
$-\lambda xp-\lambda C\nabla p=0$. Solving the linear equation gives lag
covariance $e^{-\lambda|u|}C$, unchanged on reversal. This determines all
finite Gaussian laws, so the entire bath is reversible.

Read each coordinate with a causal, passive filter of unit DC gain in its
stationary regime, with no feedback to the bath,

$$
 z_i(t)=\int_0^\infty e^{-s/\tau_i}X_i(t-s)\,\frac{ds}{\tau_i},
 \qquad v_i=\dot z_i=(X_i-z_i)/\tau_i,\qquad \tau_i>0.
$$

Writing $b_i=(1+\lambda\tau_i)^{-1}$ gives
$E[z_i X_j]=b_i C_{ij}$ by integration. Setting
$dE[z_i z_j]/dt=0$ gives
$Z_{ij}=E[z_i z_j]=C_{ij}(\tau_i b_i+\tau_j b_j)/(\tau_i+\tau_j)$.
Consequently

$$
 \boxed{\Omega=\tfrac12 E[z_1 v_2-z_2 v_1]
      =E[z_1 v_2]=\rho\,\frac{b_1-b_2}{\tau_1+\tau_2}.}
$$

Every unequal pair of time constants gives a nonzero population current
in this model. In fact $J=E[zv^T]$ is skew with $J_{12}=\Omega$.
The probability flux in the measured plane is
$p_Z(z)E[v\mid z]=-p_Z(z)JZ^{-1}z$ by Gaussian conditioning. It is tangent
to the density ellipses and has zero divergence. This argument needs no
Markov assumption on $z$. Individual trajectories fluctuate in either direction.

For any $T>0$ let $P_T$ be the law of $z$ on $[0,T]$ and let $\Theta$ reverse
the order of readings. For small $h>0$,
$E[z_1(0)z_2(h)-z_2(0)z_1(h)]=2h\Omega+o(h)$.
Reversal flips this expectation by stationarity. The two laws already
differ on a pair of times in the interval. Strict convexity of $x\log x$
therefore gives $D(P_T\Vert\Theta_*P_T)>0$. Below we compute its finite,
strictly positive **rate** as well. All KL quantities use natural logs.

## [Exact Theorem / Analytical Proof] Which data-processing comparison applies?

On stationary two-sided paths let $F$ apply the reporters, and let $\mu$
be the bath law. Passing two laws through the same map cannot increase
their KL. Indeed, their new likelihood ratio is the conditional expectation
of the old ratio under the denominator law, so convexity gives the bound.
Thus $D(F_*\mu\Vert F_*\Theta_*\mu)\le D(\mu\Vert\Theta_*\mu)=0$.
The measured denominator is $\Theta_*F_*\mu$. Conjugating $F$ by
time reversal replaces $X(t-s)$ by $X(t+s)$ in the integral. This is
an anti-causal filter. Filtering the reversed input and reversing the
filtered output are different operations. The measured KL quantifies
this observation protocol and cannot by itself lower-bound bath dissipation.
The one-way readout model makes no thermodynamic claim about an apparatus
physically implementing that filter.

## [Exact Theorem / Analytical Proof] Continuous-path KL, including the boundary term

Let $P=\operatorname{diag}(p_i)$ with $p_i=1/\tau_i$, $M=\lambda I+P$,
$D=2\lambda PCP$, and $Y=(z,v)$. Differentiating the reporter equation
gives a linear diffusion with drift $A$ and noise covariance per time $Q$,

$$
 A=\begin{pmatrix}0&I\\-\lambda P&-M\end{pmatrix},\qquad
 Q=\begin{pmatrix}0&0\\0&D\end{pmatrix},\qquad
 K=E[YY^T],\qquad AK+KA^T=-Q .
$$

The last relation follows by differentiating the covariance. The drift
is stable since the original $(X,z)$ system is triangular in blocks. Noise
spans the velocity block and its drift image spans the remaining coordinates,
so $K=\int_0^\infty e^{As}Q e^{A^Ts}ds$ is positive definite. Each $z$
path determines $Y$ by differentiation, including one-sided derivatives
at the endpoints. The lift and projection preserve KL in both directions.
The lifted parity is $R=\operatorname{diag}(I,-I)$.

Set $K_r=RKR$. Gaussian regression of $Y(0)$ on $Y(h)$, followed by
parity, yields reversed transition mean $RK e^{A^Th} K^{-1}R\,Y$.
The reversed drift is $A_r=RK A^TK^{-1}R$ and its diffusion is $RQR=Q$
by the covariance equation. Put $\Delta=(A-A_r)_{v,\cdot}$ for the bottom
rows. The top drift is $v$ under both laws. Then for $T>0$

$$
 D(P_T\Vert\Theta_*P_T)
 =\underbrace{\tfrac12\operatorname{tr}(K_r^{-1}K-I)}_{D_0}
 +T\underbrace{\tfrac12\operatorname{tr}(D^{-1}\Delta K\Delta^T)}_{r}.
 \tag{1}
$$

**Proof by sampling.** Taking the expected log of two Gaussian densities
gives twice their KL as the squared mean difference in the second precision
matrix plus $\operatorname{tr}(B-I)-\log\det B$, where $B$ is the first
covariance whitened by the second. The initial determinants agree. On a
grid of step $h=T/2^n$, factor both Markov densities into the initial law
and transition kernels, then add their expected log ratios.

For either drift the conditional covariance is the above covariance
integral truncated at $h$, using that drift. Rescale the increments by
$L_h^{-1}$ with $L_h=\operatorname{diag}(h^{3/2} I,h^{1/2} I)$.
Expanding the velocity columns of $e^{As}$ gives top block $sI+O(s^2)$
and bottom $I+O(s)$, also for $A_r$. The rescaled covariances are both

$$
 B_0+O(h),\qquad B_0=\begin{pmatrix}D/3&D/2\\D/2&D\end{pmatrix}>0 .
$$

Thus the covariance contribution per step is $O(h^2)$ by
$x-1-\log x=O((x-1)^2)$ near one. The rescaled difference in conditional
means is $\sqrt h\,(\Delta Y/2,\Delta Y)+O(h^{3/2}\|Y\|)$ in stacked
coordinates. Since $B_0(0,D^{-1}u)^T=(u/2,u)^T$ in block notation, the
expected one-step KL is $hr+O(h^2)$. For an ordinary full-rank OU diffusion
with all coordinates even, the same proof uses only the $\sqrt h$ scaling.
Equation (1) then holds with $R=I$, $D=Q$ and $\Delta=A-A_r$.

To justify the path limit, bounded test functions $f$ give the variational
formula $D(\alpha\Vert\beta)=\sup_f(E_\alpha f-\log E_\beta e^f)$.
Jensen's inequality gives the upper bound on each test value. Clipping the
log likelihood at $\pm m$ and letting $m$ increase gives equality, or use
$m$ times a singular-set indicator if absolute continuity fails. Dyadic
times generate the continuous-path Borel sets since sup distances can be
computed on this dense set. Sets approximable by grid events in
$(\alpha+\beta)$-measure form a sigma algebra by complements and truncating
countable unions. Hence bounded tests can be approximated with the same
bound in $L^1(\alpha+\beta)$ by grid tests. The suprema on the nested
grids increase to the path KL, proving (1). The intercept $D_0$ uses
derivatives accessible on every interval of positive length. Observing
one isolated $z$ sample gives zero KL.

**Simplification.** Write $B=K_r^{-1}$, $U=A+RAR$ and $F_v=E[vv^T]$.
The covariance equation gives $A-A_r=U+QB$ and
$BQB=-BRAR-(RAR)^TB$. In the expansion of $2r$, the two cross terms
and the $QB$ square sum to

$$
 2\operatorname{tr}(UKB)+\operatorname{tr}(BQB K)
 =2\operatorname{tr}(AKB)=-\operatorname{tr}(QB)=-2\operatorname{tr} M.
$$

Here $RQR=Q$ and $\operatorname{tr}(QK^{-1})=-2\operatorname{tr} A$.
The only nonzero block of $U$ is $-2M$ in the lower right. Therefore
$r=2\operatorname{tr}(D^{-1}M F_v M)-\operatorname{tr} M$.
From $v=P(X-z)$ and the moments above,

$$
 (M F_v M)_{ij}
 =\lambda p_i p_j C_{ij}
 \left(\lambda+\frac{2p_i p_j}{p_i+p_j}\right).
$$

Inserting the inverse of the two-by-two $C$ gives

$$
 \boxed{r=\frac{\rho^2}{1-\rho^2}
 \left(p_1+p_2-\frac{4p_1p_2}{p_1+p_2}\right)
 =\frac{\rho^2}{1-\rho^2}\frac{(p_1-p_2)^2}{p_1+p_2}>0.}
$$

## [Exact Theorem / Analytical Proof] Theorem 3A. The channel phase freedom

For centered, real, stationary signals use
$K_{ij}(u)=E[X_i(t+u)X_j(t)]$ and
$S_{ij}(\omega)=\int e^{-i\omega u}K_{ij}(u)\,du$.
The inverse uses $e^{i\omega u}d\omega/(2\pi)$. We use population spectra,
with integrable covariances for pointwise claims. For more general spectral
measures the statements hold for densities relative to a common dominating
measure almost everywhere, or for the masses at individual spectral lines.
Products of delta distributions are unnecessary.

Assume each channel separately applies a real linear time-invariant (LTI)
filter with frequency response $H_i$, well-defined in stationary operation.
Additive measurement noises are uncorrelated across channels **at all
lags** and uncorrelated with all bath signals at all lags. They can be
colored and have arbitrary individual spectra. Shifting the two arguments
of the covariance by filter delays $s,t$ changes $u$ to $u-s+t$.
Fourier transformation thus gives

$$
 S^z_{ij}=H_i H_j^* S^X_{ij}+\delta_{ij}N_i .
$$

At one frequency write $H_i=g_i e^{i\theta_i}$, $g_i\ge0$. On nonzero
off-diagonal edges the phase $u_{ij}=S_{ij}/|S_{ij}|$ transforms as
$u^z_{ij}=e^{i\theta_i}u^X_{ij}e^{-i\theta_j}$.
This is a local $U(1)$ action, with one common phase per connected component
acting trivially. Along a spanning tree, choose the root phase arbitrarily
and each child phase to set its edge to $+1$. Only cycles can obstruct
this choice on the other edges. A single pair has no cycle. At any given
positive frequency, nonnegative pure delays realize all phases modulo
$2\pi$. Reality relates opposite frequencies and causality constrains the
whole function, so this pointwise freedom alone does not establish an
all-frequency ambiguity.

**An exact ambiguity with passive filters.** Use the equilibrium bath
above as model A with $H_i=p_i/(p_i+i\omega)$. In model B use a physical,
two-dimensional OU bath with drift $-P$ and noise covariance per time
$Q_B=2PCP/\lambda$, then a common reporter $\lambda/(\lambda+i\omega)$.
The stationary OU solution is a convolution of white increments with
$e^{At}$ on $t\ge0$. Integrating that kernel gives
$G=(i\omega I-A)^{-1}$ and hence $S=GQG^\dagger$.
In both models the observed entries, including the diagonals, are

$$
 S^z_{ij}=\frac{2\lambda C_{ij}}{\lambda^2+\omega^2}
 \frac{p_i p_j}{(p_i+i\omega)(p_j-i\omega)} .
$$

The centered Gaussian outputs have identical path laws. Yet the bath
covariance in B is $K^B_{ij}=(Q_B)_{ij}/(p_i+p_j)$, from the covariance
equation. Its signed area per time is
$(p_1-p_2)K^B_{12}/2\ne0$. Indeed the mean short-lag area divided by the
lag tends to that value from $e^{-Ph}K^B$. The symmetric increment
correction cancels in the area. Also $PK^B\ne K^B P$, so its reversed
drift differs and the full-rank formula (1) gives strictly positive
entropy production. At unit temperature with mobility $Q_B/2$ this
corresponds to force $-2Q_B^{-1}P x$, which has a nonsymmetric Jacobian
because $Q_B$ and $P$ do not commute. This realizes genuine two-coordinate
irreversibility in a Markov bath. Even unlimited data from these two unknown channels
cannot identify which model generated them.

## [Falsified Hypothesis / Counterexample] Arbitrary nonzero equal-time correlation suffices for nonzero curl

Detailed balance gives $K_{ij}(u)=K_{ij}(-u)$ for even observables by
reversing both times. Hence $S^X_{ij}$ is real. For the first-order
reporters, differencing the two lag derivatives at zero yields

$$
 \Omega=\int\omega\,\operatorname{Im}S^z_{12}(\omega)\,\frac{d\omega}{2\pi}
 =(\tau_2-\tau_1)
 \int\frac{\omega^2 S^X_{12}(\omega)}
 {(1+\omega^2\tau_1^2)(1+\omega^2\tau_2^2)}\,\frac{d\omega}{2\pi}.
$$

One fixed cross-spectral sign with nonzero weight away from DC is sufficient.
Mixed signs can cancel exactly. Let $U,V$ be independent unit-variance
equilibrium OU modes of rates $1,2$. Set $X_1=U+V$, $X_2=U-5V/4$ and
$(\tau_1,\tau_2)=(1,2)$. Their covariance is $-1/4$, yet the two contributions
to $3\Omega$ are $1/6$ and $-(5/4)(2/15)$, giving zero. The cross spectrum
$2/(1+\omega^2)-5/(4+\omega^2)$ still gives a nonzero imaginary output at
$\omega=2$, hence time asymmetry at some lag. If the shared signal is
only a static random offset, unequal lags need not produce even that effect.

## [Exact Theorem / Analytical Proof] Theorem 3B. The three-channel Wilson loop

For three distinct even observables satisfying the assumptions of 3A,
define the cyclic spectral product $\mathcal C=S_{12}S_{23}S_{31}$.
Multiplication cancels the three local phases exactly,

$$
 \mathcal C_z=|H_1H_2H_3|^2\mathcal C_X,\qquad
 \operatorname{Im}\mathcal C_z
 =|H_1H_2H_3|^2\operatorname{Im}\mathcal C_X .
$$

Every detailed-balance bath has real cross spectra by the preceding
time-symmetry argument. Its loop is real at **every** frequency at which
the spectra are defined. This includes a negative real loop. Where all
edges survive, the normalized loop $\mathcal C/|\mathcal C|$ is invariant
and its imaginary part vanishes exactly when the three edges can be made
simultaneously real by rephasing two tree edges. A nonzero population
imaginary part rules out detailed balance under these assumptions. Its
sign survives unknown filters with nonzero gains and flips under reversal.
Its magnitude depends on gains. A filter zero erases the witness.

**Detectable cycle.** Take the stationary three-state ring with clockwise
rate $f>0$ and counterclockwise rate $g>0$. Use the three centered state
indicators in clockwise order. The stationary law is uniform. Reversing
paths exchanges the two jump counts and preserves the waiting factors,
so the expected log ratio per time is $(f-g)\log(f/g)>0$ when $f\ne g$.
Let $a=3(f+g)/2$, $b=\sqrt3(f-g)/2$ and
$L_\pm=[a^2+(\omega\mp b)^2]^{-1}$. With generator columns indexing the
source, a jump forward multiplies the vector of modes $e^{2\pi i j/3}$
by $e^{-2\pi i/3}$. The three generator eigenvalues are $0,-a\pm ib$.
Summing the conjugate modes gives, for $t\ge0$,

$$
 \Pr(X_t=i\mid X_0=j)=\tfrac13+\tfrac23 e^{-at}
 \cos(bt-2\pi(i-j)/3).
$$

Subtracting the stationary term and multiplying by $1/3$ gives the
indicator covariance. Extending by $K(-t)=K(t)^T$ and integrating
$e^{-a|t|}e^{\pm ibt}$ gives Fourier factors $2aL_\pm$. Thus

$$
 S_{12}=S_{23}=S_{31}=x+iy
 =\frac a9[-(L_++L_-)+i\sqrt3(L_+-L_-)] .
$$

Now $\operatorname{Im}\mathcal C=y(3x^2-y^2)=12y(a/9)^2L_+L_-$
is nonzero for **every** $\omega b\ne0$.
Independent equilibrium fluctuations added separately to the three
indicators can make the spectral matrix full rank while preserving this
witness. For the numerical implementation, write the generator as $G$
and the stationary column as $\pi$. The lag covariance on $t\ge0$ is
$e^{Gt}(\operatorname{diag}\pi-\pi\pi^T)$. On its zero-sum columns,
$G-\pi\mathbf1^T$ acts identically to $G$ while damping the stationary
mode. Integrating the positive half and adding its adjoint evaluates the
spectrum even at $\omega=0$ for the connected chains used here.

## [Falsified Hypothesis / Counterexample] A real loop implies zero entropy production

Consider three even OU coordinates with drift $-P$ and noise covariance
per time $Q_e$,

$$
 P=\operatorname{diag}(1,2,4),\qquad
 Q_e=\begin{pmatrix}3&1&e\\1&3&1\\e&1&3\end{pmatrix},\qquad e\in\{0,1\}.
$$

Both covariances are positive definite by strict diagonal dominance.
For these baths $K_{ij}=(Q_e)_{ij}/(p_i+p_j)$ and
$S_{ij}=(Q_e)_{ij}/[(p_i+i\omega)(p_j-i\omega)]$. In particular

$$
 \mathcal C=\frac{e}{(1+\omega^2)(4+\omega^2)(16+\omega^2)} .
$$

* **Bridge, $e=0$.** The only edges form the path $1$–$2$–$3$.
  Each is irreversible, with a nonreal spectrum for $\omega\ne0$.
  No loop spans them.
* **Complete graph, $e=1$.** Every pair has nonzero signed area and all
  three spectral edges survive. The edge phases are pure channel
  differences. Their product is strictly positive real for every finite
  frequency.

In both cases $PK\ne KP$. Expanding the full-rank form of (1) using
$\Delta=-2P+Q_e K^{-1}$ gives
$r=2\operatorname{tr}(Q_e^{-1} P K P)-\operatorname{tr}P$.
The traces before multiplication by two are $75/21$ and $91/25$
respectively. The entropy production rates are **$1/7$ and $7/25$**.
Every admissible set of reporters preserves these zero imaginary loops.
The two-model construction of 3A also works in three dimensions by
taking $C=\lambda P^{-1}Q_eP^{-1}/2$. Thus the complete graph can even
have the same filtered law as a reversible bath with other reporters.

## [Falsified Hypothesis / Counterexample] The loop test survives arbitrary frequency mixing

Sampling after analog filtering can add several frequencies with different
phase factors into one spectral bin. Let each channel read the same
reversible stationary Gaussian signal with spectral lines of masses $1,2$
at $\pi/2,5\pi/2$ and matching negative lines. Independent Gaussian
cosine and sine coefficients with equal variances at each frequency give
this real even covariance. Delay the channels by $0,1/3,2/3$ and sample
with period one. At discrete frequency $\pi/2$ the two positive lines
coincide. After removing the first line's channel phases, each cyclic
edge equals $1+2e^{2\pi i/3}$. Their product is $-3\sqrt3\,i$ despite
reversibility. Each original line separately had a real product.

Theorem 3B applies before such mixing, or directly to a discrete stationary
bath followed by discrete LTI channels. In an experiment one must account
for aliasing, cross-channel contamination and any correlated measurement
noise before interpreting the loop.

## [Falsified Hypothesis / Counterexample] 3D. A single periodogram detects a driven loop

At one fixed frequency let $Z_i$ be the DFT on one window, possibly
tapered, with common normalization $L>0$. The rank-one matrix
$\hat S_{ij}=Z_i Z_j^*/L$ gives identically
$$
 \hat S_{12}\hat S_{23}\hat S_{31}
 =|Z_1|^2|Z_2|^2|Z_3|^2/L^3\ge0.
$$
A test requiring a nonzero imaginary part has zero power at $K=1$,
regardless of drive. Floating-point roundoff is not a signal.

**Averaging before multiplying.** Absorb $1/\sqrt L$ into each Fourier
vector and denote its covariance by $S$. For $K$ independent, identically
distributed, centered proper complex Gaussian vectors write
$(A,B,C)=(\hat S_{12},\hat S_{23},\hat S_{31})$. In the expansion of
$\bar A\bar B\bar C$, the $K$ all-equal index triples give real numbers.
Each of the $K(K-1)(K-2)$ ordered distinct triples has expectation
$\mathcal C=S_{12}S_{23}S_{31}$. For two equal indices Wick pairing gives
$$
 E[A B]E[C]=(S_{12}S_{23}+S_{13}S_{22})S_{31}
 =\mathcal C+S_{22}|S_{13}|^2 .
$$
Cycling labels gives the same imaginary contribution for each of the
$3K(K-1)$ such triples. Division by $K^3$ yields
$$
 E[\operatorname{Im}(\bar A\bar B\bar C)]
 =(1-K^{-2})\operatorname{Im}\mathcal C .
$$
For proper non-Gaussian vectors, the displayed pairing can acquire
$\operatorname{cum}(Z_1,Z_2^*,Z_2,Z_3^*)S_{31}$ and its cyclic counterparts.
Improper vectors also allow pseudo-covariance pairings. For example, choose
$(1,1,1)$ or $(1,i,2)$ equiprobably and multiply by an independent uniform
phase. This is centered and proper. Its edge triples are $(1,1,1)$ and
$(-i,2i,2)$. The target is $3/8$, while the three two-equal expectations
have imaginary parts $0,3/4,0$. Thus the plug-in mean is $(1-1/K)3/8$.
There is no general Gaussian correction for finite jump trajectories.

### [Exact Theorem / Analytical Proof] Unbiased distinct-block estimation in linear time

Take i.i.d. integrable edge triples, one per block. A block may average
several windows at the **same** frequency. Set $a=EA$, $b=EB$, $c=EC$.
For $K\ge3$ the order-three U-statistic
$$
 U_K=\frac{\operatorname{Im}\sum_{i,j,k\ {\rm pairwise\ distinct}} A_i B_j C_k}
 {K(K-1)(K-2)}
$$
has mean $\theta=\operatorname{Im}(abc)$ by independence across blocks,
even with dependence within each triple. Writing $s_X=\sum_i X_i$,
the complex sum is
$$
 s_A s_B s_C-s_{AB}s_C-s_{AC}s_B-s_{BC}s_A+2s_{ABC}.
$$
Subtract the three pair coincidences. Every double intersection and the
triple intersection are the same diagonal, giving the net $+2$.
[Lean](../formal/GhostOpen/Phase.lean) verifies both finite identities over
rational complex coordinates. For $K\ge4$ subtract block $m$'s seven
contributions and use denominator $(K-1)(K-2)(K-3)$ to get $U_{K,-m}$.
All deletions together cost $O(K)$ time per bin. Every triple survives
$K-3$ deletions, so their average is $U_K$.

For a prespecified band use the same real weighted sum of the per-bin
estimates in the full sample and in each deletion. This retains covariance
across bins. Multiplying three band averages changes the estimand. In
particular, finite-window means can be convolutions of population spectra
with a leakage kernel. Distinct indices remove product bias only. They
cannot undo that convolution, aliasing or dependence between adjacent
blocks of one path. Disjoint windows alone do not establish independence.

### Studentization and its limits

Use the two-sided rule at nominal $\alpha=0.05$
$$
 \hat\sigma_{\rm JK}^2=\frac{K-1}{K}\sum_m(U_{K,-m}-U_K)^2,\qquad
 |U_K|>t_{K-1,\,1-\alpha/2}\hat\sigma_{\rm JK}.
$$
The implementation makes no rejection at zero estimated error. The
threshold is approximate. To see its asymptotic justification, suppose
the seven complex summands have finite second moments and
$$
 \psi=\operatorname{Im}\{(A-a)bc+a(B-b)c+ab(C-c)\},\qquad
 0<\operatorname{Var}\psi<\infty .
$$
Write $U_K$ as a polynomial in their empirical means with coefficients
depending on $K$. On bounded sets it and its first derivatives differ
from the leading product and its derivatives by $O(K^{-1})$.
Taylor expansion gives $U_K-\theta=\bar\psi+O_p(K^{-1})$.
For deletion $m$, the mean vector changes by
$(\bar X-X_m)/(K-1)$ for the seven-vector $X$. The coefficient change
from $K$ to $K-1$ is $O(K^{-2})$. Since
$\max_m\|X_m\|/K=o_p(1)$ and the mean squared norm is bounded in
probability, the same expansion gives
$(K-1)(U_K-U_{K,-m})=\psi_m-\bar\psi+o_p(1)$ in empirical RMS.
Hence $K\hat\sigma_{\rm JK}^2\to\operatorname{Var}\psi$ in probability.
The central limit theorem gives asymptotic normality under $\theta=0$.
Small samples, vanishing first projection (for example two missing
edges), or data-selected frequencies require separate calibration.

### [Numerical / Stochastic Observation] Calibration, power and a blind spot

[Report](../results/03_reporters.json) and [figure](../figures/fig4_inference_and_clock_crossover.svg).
Seed 314160 gives 2,048 independent trials per model, reusing prefixes
within each trial. At $\omega=\pi/2$ apply the causal gains
$H_i=(1+i\omega\tau_i)^{-1}$ with $\tau=(0.5,0.61,2)$ and independent
proper Gaussian detector noise of power $0.002$ per channel.

* Gaussian controls use the exact single-frequency experiment
  $Z\sim\mathcal{CN}(0,S^z(\omega))$. One realization uses the normalized
  first Fourier coefficient of white driving noise on each block. For
  $dX=-PX\,dt+B\,dW$, integrate by parts to get
  $(P+i\omega I)\hat X=B\widehat{dW}-(X(4)-X(0))/\sqrt4$.
  The ideal experiment applies the OU and reporter gains to the noise
  coefficient, excluding endpoint terms. The reversible OU bath has unit
  decay and variance and pair correlations $0.4$. The driven complete
  graph is the $e=1$ example above with rate $7/25$. Each block averages
  48 independent Fourier vectors. To sample this mean directly, whiten
  the three rows of 48 samples and orthogonalize them in order. Circular
  Gaussian invariance gives independent standard complex projections below
  the diagonal and independent squared residual lengths of laws
  $\operatorname{Gamma}(48-j,1)$ for $j=0,1,2$. Multiply this triangular
  factor by the spectral Cholesky factor and divide its Gram matrix by 48.
  The pair test uses a two-sided ordinary one-sample $t$ statistic on
  $\operatorname{Im} A$ (circulation in this bin up to a positive factor).
  Its nonzero filtered mean makes rejection tend to one. These are false
  positives for **bath driving**.
* Each ring block is one independent stationary path of length 4 with
  $(f,g)=(0.8,0.3)$. Integrate $e^{-i\omega t}$ exactly on each exponential
  sojourn for the occupied state and divide by $\sqrt4$. The constant
  centering term integrates to zero. Applying the gains to these coefficients
  corresponds to filtering the windowed input and including the full
  filter tail. The target uses the windowed indicator covariance with
  lag weight $(1-|u|/4)_+$. Across all 524,288 windows the largest absolute
  raw imaginary loop was $4.34\times10^{-19}$ in floating point.

| Blocks $K$ | Reversible pair | Reversible loop | Driven ring loop | Driven complete loop |
|---:|---:|---:|---:|---:|
| 16 | 35.89% | 4.59% | 3.17% | 4.10% |
| 32 | 63.77% | 4.49% | 28.96% | 4.93% |
| 64 | 91.65% | 4.44% | 70.85% | 4.83% |
| 128 | 99.76% | 4.83% | 96.24% | 4.79% |
| 256 | 100% | 4.64% | 99.95% | 5.03% |

At 5% the binomial Monte Carlo standard error is 0.48 percentage points.
The complete graph satisfies the loop null despite its dissipation.
The designs have different window budgets. They do not calibrate arbitrary
truncations of already filtered time traces.

## [Numerical / Stochastic Observation] Reproducible checks

The [implementation](../src/ghost_open/reporters.py) uses
$\lambda=1,\rho=3/4,\tau_1=1/2,\tau_2=2$ and seed 314159.
It generates 8192 independent stationary Langevin trajectories of 32 steps,
$h=1/8$. The initial draw is $N(0,K)$ and the exact transition has
matrix $E=e^{Ah}$ and independent innovation covariance $K-EKE^T$.
This follows by integrating the linear equation and subtracting the
propagated stationary covariance. Each trajectory gives one score per
row, so the reported standard error is the between-trajectory sample
standard deviation divided by $\sqrt{8192}$.

| Quantity | Population | Monte Carlo | Standard error |
|---|---:|---:|---:|
| Signed area per time $\Omega$ | 0.100000 | 0.101217 | 0.001422 |
| Two-time $z$ reversal KL, lag $1/2$ (nats) | 0.582222 | 0.581276 | 0.014656 |
| Sampled $(z,v)$ KL rate (nats per time) | 1.096931 | 1.107818 | 0.009861 |

The scores use known model covariances. For a centered pair $w$ with
covariance $L$ and its time-reversed covariance $L_r$, the log ratio is
$w^T(L_r^{-1}-L^{-1})w/2$ because the determinants agree. The middle
row uses **positions alone**, swapping the endpoints. The last row swaps
the endpoints and negates velocities, subtracts the initial-state log
ratio at each step to isolate the transition score, then divides their
sum by elapsed time. It uses derivative information available on
continuous paths. Inferring derivatives from coarse positions would
require a separate observation model.

For comparison, (1) gives $18/35+(81/70)T$ nats for a continuous record
of duration $T>0$. The sampled rates at steps $1/2,1/4,1/8,1/16,1/32$
are $0.91957,1.03705,1.09693,1.12702,1.14208$ toward $81/70$.
For $f=3,g=1,\omega=3$ the ring has $S_{12}=(-16+6i)/549$ and
$\operatorname{Im}\mathcal C=8/549^2$. First-order times $1/4,1/2,1$
and independent noise powers $3,1,4$ leave $5.22687\times10^{-7}$.
The bridge and complete graph give $0$ and about $3\times10^{-20}$
in floating point.

The [tests](../tests/test_reporters.py) also vary signs, time constants,
drives, graph sizes, reversible edge weights, delays, signed filter sums
and noise powers. They check equal-lag controls, exact cancellations,
the competing bath models, filter zeros, the aliasing example, grid
refinement and fixed-seed sampling errors.
