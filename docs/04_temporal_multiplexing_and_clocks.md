# 4. Temporal multiplexing and stochastic clocks

## [Falsified Hypothesis / Counterexample] Two mean outputs require an irreversible driver

An equilibrium binary switch can control an open set of pairs of steady mean
outputs when duty and switching speed are independently adjustable. The
construction uses different filter times and a nonlinear readout. Its input
spectrum is largest at zero frequency.

### [Exact Theorem / Analytical Proof] Variance sorting by filter time

Let $u\in\{0,1\}$ jump up at $p\Omega$ and down at $(1-p)\Omega$, with
$0<p<1$ and $\Omega>0$. The stationary law is $(1-p,p)$. The conditional
mean solves $\dot m=\Omega(p-m)$, so the covariance is
$p(1-p)e^{-\Omega|t|}$. Drive two targets on the same path,

$$
\tau_i\dot x_i=u-x_i,\qquad y_i=x_i^2,\qquad 0<\tau_1<\tau_2 .
$$

In stationarity $x_i$ is the causal convolution of $u$ with
$e^{-t/\tau_i}/\tau_i$ for $t\ge0$. This bounded filter loses its initial
condition exponentially. Thus $\mathbb E x_i=p$, and differentiating
$\mathbb E x_i^2$ gives $\mathbb E x_i^2=\mathbb E(ux_i)$. Integrating the
covariance against the kernel gives the mean phenotype

$$
F_i=\mathbb E y_i=p^2+\frac{p(1-p)}{1+\Omega\tau_i}.
$$

Only the variance term distinguishes the two mean outputs. Linear readouts
would both have mean $p$. With $z_i=1+\Omega\tau_i$, the two derivatives
are $2p+(1-2p)/z_i$ and $-p(1-p)\tau_i/z_i^2$, hence

$$
\det\frac{\partial(F_1,F_2)}{\partial(p,\Omega)}
=\frac{p(1-p)(\tau_1-\tau_2)(1-2p\Omega^2\tau_1\tau_2)}
{z_1^2z_2^2}.
$$

Off the displayed zero curve the inverse function theorem gives a local open
image. This is a local controllability result for steady means with two
controls. A speed sweep at fixed duty traces a curve.

### [Exact Theorem / Analytical Proof] Thermodynamic scope

The two stationary jump fluxes both equal $p(1-p)\Omega$. Their contribution
to entropy production in units of $k_B$ per time is
$(J_+-J_-)\log(J_+/J_-)=0$ at each fixed setting. This statement covers
the resolved driver alone. The deterministic targets have causal relaxation.
For ordinary time-even states a reversed trajectory would require
$\tau_i\dot x_i=x_i-u$ between jumps, outside the forward path law almost
surely. The ideal joint model therefore has singular time reversal. Physical
costs of implementing the filters, readout and changes of control settings
require a separate thermodynamic model. No zero-cost claim follows for them.

### [Numerical / Stochastic Observation] Event-time simulation

`simulate_telegraph` draws exponential holding times. In an interval of
length $h$, put $b=x_i(0)-u$ and $L=1-e^{-h/\tau_i}$. It integrates
$x_i^2$ exactly as $u h+\tau_i b L[2u+b(1-L/2)]$. The stationary input is
shared across targets. The filters warm up for $32\max\tau_i$.

At $p=0.4$, $(\tau_1,\tau_2)=(0.25,3)$, eight runs of length 10,000
(seeds 410–417) give the following estimates. Parentheses show standard
errors across runs.

| $\Omega$ | Exact means | Simulated means | Exact $\det J$ | Exact finite difference | Simulated finite difference |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.35200, 0.22000 | 0.35174 (0.00159), 0.22003 (0.00133) | −0.01056 | −0.01150 | −0.01215 |
| 4 | 0.28000, 0.17846 | 0.28017 (0.00079), 0.17852 (0.00067) | 0.00840 | 0.00838 | 0.00840 |

The last two columns take determinants of centered differences of the two
means using steps $0.05$ and $0.2\Omega$, reusing seeds across settings.
Their finite steps introduce discretization bias even with exact means.

## [Exact Theorem / Analytical Proof] 4A. Equilibrium scalar spectra

Use a row generator $Q$ of an irreducible finite continuous-time Markov chain,
stationary law $\pi$, and a real state readout centered to $g=u-\pi u$.
Write $\langle f,h\rangle_\pi=\sum_i\pi_i f_i h_i$ for real vectors.
For $t\ge0$, $C(t)=\langle g,e^{tQ}g\rangle_\pi$. Stationarity makes the
scalar covariance even. The two-sided spectrum at angular frequency $\omega$
is $S(\omega)=2\int_0^\infty C(t)\cos(\omega t)\,dt$. Centering removes the
mean's zero-frequency line. A peak means $S(\omega)>S(0)$ for some $\omega>0$.

Detailed balance makes $-Q$ self-adjoint in the stationary inner product.
On the centered space it has positive eigenvalues $\lambda_j$ because
$\langle g,-Qg\rangle_\pi=\frac12\sum_{ij}\pi_i q_{ij}(g_i-g_j)^2>0$
for nonconstant $g$. Expanding $g$ in an orthonormal eigenbasis gives

$$
S(\omega)=2\sum_j\frac{c_j^2\lambda_j}{\lambda_j^2+\omega^2},
\qquad
S'(\omega)=-4\omega\sum_j\frac{c_j^2\lambda_j}
{(\lambda_j^2+\omega^2)^2}\le0 \quad(\omega\ge0).
$$

The inequality is strict at $\omega>0$ for a nonconstant readout, for
every finite state count. In a stationary mixture of closed classes, apply
this within classes and retain a DC line for different class means.

Pointwise comparison with DC concerns a single input spectrum. A downstream
band-pass filter weights power by $|H(\omega)|^2$. Integrated output power
depends on the full band and its normalization. Even the telegraph spectrum
$2p(1-p)\Omega/(\Omega^2+\omega^2)$ is largest **as a function of speed**
at $\Omega=|\omega|$ for fixed nonzero frequency. Frequency selectivity of a
target and tuning of the input rate can coexist with a monotone input PSD.
For equal integrated squared gain and disjoint ordered passbands the
higher band cannot win because every value of the input spectrum there is
bounded by every value in the lower band. This comparison also holds
for identical nonnegative power weights translated upward on the
positive frequency axis.

## [Exact Theorem / Analytical Proof] 4B. Uniform cyclic clock

Let $M\ge3$ states form a homogeneous ring with forward and backward rates
$k_+,k_->0$, total $K=k_++k_-$ and cycle affinity
$A=M\log(k_+/k_-)$. The stationary law is uniform. Acting on the Fourier
mode $e^{2\pi i j n/M}$ gives eigenvalue $-\gamma_j+i\nu_j$ where

$$
\gamma_j=K(1-\cos(2\pi j/M)),\qquad
\nu_j=(k_+-k_-)\sin(2\pi j/M).
$$

A real sine or cosine component of variance $V$ has covariance
$V e^{-\gamma|t|}\cos(\nu t)$. Its spectrum divided by $V$ is the sum
of $\gamma/[\gamma^2+(\omega-\nu)^2]$ and
$\gamma/[\gamma^2+(\omega+\nu)^2]$. Put $P=\gamma^2+\nu^2$ and
$x=\omega^2$. The normalized shape is

$$
\frac{S(\omega)}{S(0)}
=\frac{P(P+x)}{P^2+2(\gamma^2-\nu^2)x+x^2}.
$$

Its derivative in $x$ has the sign of $P(3\nu^2-\gamma^2)-2Px-x^2$,
strictly decreasing for $x\ge0$. Thus the global maximum on $\omega\ge0$
is at $\omega_*^2=\max(0,2|\nu|\sqrt P-P)$. At equality the loss from DC
is quartic in frequency and strictly positive at every nonzero frequency.
For the fundamental the sharp condition for a positive-frequency peak is

$$
\boxed{\ \cot(\pi/M)\tanh(|A|/(2M))>1/\sqrt3\ } .
$$

At $M=3$ the left side cannot exceed $1/\sqrt3$, even in the one-way limit.
For $M\ge4$ inversion gives the finite critical affinity
$A_c(M)=2M\,\mathrm{artanh}(\tan(\pi/M)/\sqrt{3})$. The affinity
is dimensionless, with work per cycle $k_BT A$ under isothermal local
detailed balance. The net edge flux $(k_+-k_-)/M$ times the cycle affinity
gives the stationary entropy production rate in units of $k_B$.
At $M=4$ the condition is $|A|>8\,\mathrm{artanh}(1/\sqrt3)
=4\log(2+\sqrt3)\simeq5.26783$.

An arbitrary real state readout has a nonnegative spectral sum over
orthogonal harmonics. The maximum $|\nu_j|/\gamma_j$ occurs at $j=1,M-1$.
Consequently the test above is necessary and sufficient for **existence**
of a peaking scalar readout on this ring. It is exact for a pure fundamental.
Individual mixtures need their own weights. For example, the alternating
four-state readout has $\nu_2=0$ for every affinity.

## [Falsified Hypothesis / Counterexample] Extending the three-state ring conclusion to all rates

All six off-diagonal rates in the following generator are positive,

$$
Q=\begin{pmatrix}-4&3&1\\1&-4&3\\12&4&-16\end{pmatrix},\quad
\pi=(4,4,1)/9,\quad u=(1,1,-8)^\top .
$$

The two decay rates $\lambda_\pm=12\pm3\sqrt3$ are real. The centered
readout has $C(0)=8$ and $-C'(0^+)=\langle u,-Qu\rangle_\pi=144$.
Solving $c_++c_-=8$ and $\lambda_+c_++\lambda_-c_-=144$ gives

$$
C(t)=\underbrace{(4+8/\sqrt3)}_{c_+>0}e^{-\lambda_+|t|}
     +\underbrace{(4-8/\sqrt3)}_{c_-<0}e^{-\lambda_-|t|}.
$$

The unequal fluxes $\pi_1 q_{12}=12/9$ and $\pi_2 q_{21}=4/9$ break
detailed balance, so the weights need no longer be squared projections as
in 4A. The negative slow mode outlasts the positive fast one. Since
$u=1-9\mathbf{1}_{\{3\}}$, we have $C(t)=9\,\Pr(X_t=3\mid X_0=3)-1$.
After a visit to state 3, its occupancy probability dips below $1/9$ for
$t>\log(c_+/|c_-|)/(\lambda_+-\lambda_-)\simeq0.2534$. This refractory
undershoot reduces the DC area
$S(0)=2\int_0^\infty C(t)\,dt=2(c_+/\lambda_++c_-/\lambda_-)=32/39$.
The negative term $2c_-\lambda_-/(\lambda_-^2+\omega^2)$ loses magnitude faster relative
to its DC value than the broader positive term. Here the sum gives

$$
\frac{S(\omega)}{S(0)}
=\frac{13689+351\omega^2}{13689+342\omega^2+\omega^4}>1
\quad\text{for }0<|\omega|<3 .
$$

Hence a three-state scalar peak need not indicate complex eigenvalues or
coherent clock cycles. Adding a constant and rescaling gives the same
ratio for a binary state indicator.

### [Numerical / Stochastic Observation] Return probability undershoot

With seed 405, 300,000 independent jump paths started in state 3, with
exponential holding times and destinations drawn from the normalized
outgoing rates. The estimates of $9\,\Pr(X_t=3\mid X_0=3)-1$ at lags
$0.10$ and $0.34$ were $1.22948$ and $-0.03586$ (standard errors
$0.00709$ and $0.00508$), against exact values $1.23055$ and $-0.03632$.

### [Exact Theorem / Analytical Proof] All three-state rates and readouts

On the two-dimensional centered space use stationary orthonormal coordinates
diagonalizing the symmetric part of $-Q$. Denote its matrix by

$$
L=\begin{pmatrix}m&a\\-a&M\end{pmatrix},\qquad
0<m\le M,\quad s=m+M,\quad P=mM+a^2.
$$

Here $M$ denotes the faster symmetric decay rate. Positivity follows from
the quadratic form in 4A, which uses stationarity alone. Let
$V=C(0)>0$ and $d=-C'(0^+)/V=\langle g,Lg\rangle/V\in[m,M]$.
The identity $L^2-sL+PI=0$ gives $C''+sC'+PC=0$ for $t>0$.
Its Laplace transform is $V(z+s-d)/(z^2+sz+P)$. Twice its real part at
$z=i\omega$ gives

$$
S(\omega)=2V\frac{(s-d)P+d x}{(P-x)^2+s^2 x},\qquad
R(x)=\frac{S(\omega)}{S(0)}=\frac{P^2+D x}{P^2+B x+x^2},
\quad D=\frac{P d}{s-d},\quad B=s^2-2P,\quad x=\omega^2.
$$

For any given readout the peak condition is **exactly** $D>B$.
The derivative has the sign of $P^2(D-B)-2P^2x-Dx^2$. If $D>B$ the
unique positive maximizer is
$x_*=(D-B)/(1+\sqrt{1+D(D-B)/P^2})$. Otherwise DC wins.

At each $x>0$ the ratio increases with $d$, so the fast symmetric eigenvector
maximizes it. Substituting $d=M$ gives
$m(D-B)=(M+2m)a^2-m^3$. Thus a peaking readout exists exactly when

$$
\boxed{\ (M+2m)a^2>m^3\ } .
$$

### [Exact Theorem / Analytical Proof] Sharp universal bound of 4/3

Set $F_{ij}=\pi_iq_{ij}$ and $c_{ij}=(F_{ij}+F_{ji})/2$.
Stationarity gives a common oriented half-current
$j=(F_{12}-F_{21})/2=(F_{23}-F_{32})/2=(F_{31}-F_{13})/2$.
Write $T=c_{12}c_{23}+c_{23}c_{31}+c_{31}c_{12}$. In
$-\operatorname{diag}(\pi)Q$ each principal two-by-two minor equals $T+j^2$.
For example the minor on states 1 and 2 is
$(c_{12}+c_{31})(c_{12}+c_{23})-(c_{12}^2-j^2)$.
For the symmetric part each minor equals $T$. Dividing by the corresponding
two probabilities and summing gives the products of the two nonzero
eigenvalues for each operator. Therefore

$$
mM=\frac{T}{\pi_1\pi_2\pi_3},\qquad
a^2=\frac{j^2}{\pi_1\pi_2\pi_3},\qquad
\kappa=\frac{a^2}{mM}<\frac13 ,
$$

since $c_{ij}>|j|$ with six positive rates. With missing reverse edges
irreducibility still gives $\kappa\le1/3$. A normal $L$ requires $a=0$ or
$m=M$ by direct multiplication with its transpose. Neither satisfies the
strict peak condition. Non-normality is necessary here and can be insufficient.

At $d=M$, put $t=M/m$ and $y=(\omega/m)^2$. Then $R=N/H$ with

$$
N=t^2(1+\kappa)^2+t^2(1+\kappa)y,\quad
H=t^2(1+\kappa)^2+(t^2+1-2t\kappa)y+y^2.
$$

Direct subtraction yields
$(1+\kappa)H-N=(1+\kappa)[(y-\kappa t)^2+y+\kappa t^2]\ge0$.
Thus **every readout satisfies $R\le1+\kappa<4/3$** for positive rates.
Even if $\kappa=1/3$, the subtraction is strictly positive at finite rates.

To approach the bound, take exit rates $(1,1,b)$, $b>1$, with common
clockwise probability $(1+\rho)/2$ and reverse probability $(1-\rho)/2$,
$0<\rho<1$. The law is $(b,b,1)/(2b+1)$, so the three symmetric fluxes
are equal and $\kappa=\rho^2/3$. The symmetric operator acts on
$(1,-1,0)$ and $(1,1,-2b)$ with rates $m=3/2$ and $M=b+1/2$.
Choose the latter readout. Set $\rho=1-1/b$ and $y=t$. Dividing $N,H$
by $t^3$ gives $R\to4/3$ as $b\to\infty$. This proves sharpness as a supremum.

### [Exact Theorem / Analytical Proof] Refinement at fixed cycle affinity

For positive rates define $A=\log(q_{12}q_{23}q_{31}/(q_{21}q_{32}q_{13}))$.
When $j\ne0$ write $\alpha_e=\mathrm{artanh}(|j|/c_e)>0$ for each edge.
The stationary factors cancel around the cycle, so $\sum_e\alpha_e=|A|/2$.
Putting $v_e=\coth\alpha_e$ gives

$$
\kappa^{-1}=\sum_{e<f}v_e v_f
\ge3\left(\prod_e v_e\right)^{2/3}\ge3\coth^2(|A|/6).
$$

The first inequality is arithmetic-geometric mean, the second is Jensen's
inequality since $(\log\coth x)''=4\cosh(2x)/\sinh^2(2x)>0$.
Hence $R\le1+\tanh^2(|A|/6)/3$. This includes $j=0$ by 4A. For nonzero
$A$ the same family with $\rho=\tanh(|A|/6)$ held fixed and $y=t\to\infty$
approaches this bound. Reversing the ring changes the affinity sign only
in this construction's spectral calculation. Arbitrarily small nonzero
affinity can therefore support a three-state peak when exit rates vary.

### [Numerical / Stochastic Observation] Search over rates, readouts and frequency

`src/ghost_open/clocks.py` exposes `experiment()`. The independent check
solves the centered resolvent at DC and at each proposed maximum.
`tests/test_clocks.py` also checks the optimizing eigenvectors, spectral
thresholds and stochastic convergence.

* With seed 404, 2,048 generators had six independent log-uniform rates in
  $[10^{-3},10^3]$. Independent standard Gaussian readout entries gave 25
  peaks, maximum ratio 1.179110. Exact optimization over readouts for those
  same generators gave 1,218 peaks, maximum 1.320730. These counts depend on
  the chosen sampling distributions.
* Differential evolution fixed one rate to 1 and varied the remaining five
  log-rates on the same interval in rate space. The readout
  $(\cos\theta,\sin\theta,0)$, $0\le\theta\le\pi$, spans all nonconstant
  readouts modulo offset, gain and sign. Frequency was maximized analytically.
  The joint search (seed 404, 60 population members, at most 70 generations)
  found a ratio of 1.326058, confirmed by the resolvent. The numerical search
  supplies a lower bound on the supremum.
* Maximizing frequency along the explicit positive-rate family gave ratios
  1.173061, 1.331338 and 1.333313 for $b=10,1000,100000$, respectively.

## [Exact Theorem / Analytical Proof] 4C. A bound for every generator and readout

Let $B_M$ denote the supremum of $R=S(\omega)/S(0)$ over irreducible
$M$-state chains, nonconstant real state readouts and $\omega>0$. Then

$$
 B_2=1,\qquad B_3=4/3,\qquad B_4=2,\qquad
 12/5\le B_5<2581/900<\csc^2(\pi/5).
$$

The lower bounds hold even with all eigenvalues real. We first prove
$B_M\le\csc^2(\pi/M)$ without restrictions on poles, topology or rate
ratios. A constant readout has no centered spectral power and no ratio.

Put $\Pi=\operatorname{diag}\pi$, $L=-\Pi Q$, $D=(L+L^\top)/2$,
$E(v)=v^\top Dv$ for real $v$. The right and left nullspaces of $L$
are the constants. Indeed $E(v)=\sum_{i,j}\pi_i q_{ij}(v_i-v_j)^2/2$
vanishes only on constants. Hence $D$ is positive on the centered
subspace, where decay is exponential by differentiating the squared
stationary norm. Define the centered potentials
$$
 -Qz=g,\qquad (i\omega I-Q)(x+iy)=g,\qquad g=u-(\pi u)\mathbf1 .
$$
Integration of the semigroup, then taking the real part of the quadratic
form of the second equation against $x+iy$ in the stationary metric, gives
$$
 S(0)/2=E(z)>0,\qquad S(\omega)/2=E(x)+E(y)=x^\top Lz .
$$
For $\omega>0$, $E(y)>0$ since $y=0$ would imply $x=0$ by the imaginary
equation. In particular **any** inequality
$$
 |v^\top Lw|\le C\sqrt{E(v)E(w)} \tag{4.1}
$$
implies $R<C^2$ by using $v=x,w=z$ and $E(x)<S(\omega)/2$.

**Cycle proof of (4.1).** The nonnegative off-diagonal fluxes
$\pi_i q_{ij}$ balance at each vertex. Follow positive edges until
a vertex repeats, then subtract the smallest flux along that simple cycle
from every edge of the cycle. This preserves balance and removes at least
one edge, so $L$ is a finite positive sum of embedded cycle matrices
$L_c=I-P_c$ with $P_c$ the cyclic shift. A cycle of length $\ell$
has Fourier multipliers $1-e^{2\pi i k/\ell}$ and energy multipliers
$1-\cos(2\pi k/\ell)$. The constant mode vanishes. On each other mode
the quotient of modulus by energy multiplier is
$1/|\sin(\pi k/\ell)|\le\csc(\pi/\ell)$. Cauchy–Schwarz over modes
gives (4.1) on the cycle. Summing and applying Cauchy–Schwarz to the
weighted cycle energies gives (4.1) with $C=\csc(\pi/M)$. Thus no
asymmetric four-state generator can exceed or attain 2 at positive
frequency. The two-state supremum follows by continuity at DC, and the
three-state construction above already gives sharpness. In that
construction the discriminant divided by $m^2$ is
$(t-1)^2-4\kappa t>0$ for sufficiently large $t$, so the
three-state supremum also holds with entirely real eigenvalues.

**Direct four-state certificate.** Pad any shorter cycle by repeating
its last vertex, which adds zero differences. For its four values let
$\bar x$ be the arithmetic mean and $\Delta z_i=z_i-z_{i+1}$. Expansion gives
$$
 E_c(x)+2E_c(z)-2x^\top L_c z
 =\sum_i(\Delta z_i-x_i+\bar x)^2
 +\tfrac14(x_1-x_2+x_3-x_4)^2 .
$$
After summing with flux weights and using the resolvent equations this
gives $S(\omega)/2+E(y)\le S(0)$. The
[Lean certificate](../formal/GhostOpen/Four.lean) checks the cycle
inequality and weighted sum over rational inputs.

### A sharp four-state bound with a finite affinity budget

Suppose every present edge is bidirectional and let $A_*$ be the largest
absolute simple-cycle affinity (zero on a tree). For four states,

$$
 \boxed{\quad R(\omega)\le 1+\tanh^2(A_*/8).\quad} \tag{4.2}
$$

**Proof.** Orient edges along their net current, write $c_e$ for the
mean of the two fluxes and $j_e$ for half their positive difference.
Decompose the balanced half-currents into cycles as above. If a cycle
carries half-current $j$, allocate it conductance $c_e j/j_e$ on each
of its edges. The resulting forward and reverse fluxes are proportional
to the original ones. They sum over cycles to the original fluxes on
each current-carrying edge. Zero-current edges contribute purely
symmetric forms with $C=1$. Stationary probabilities telescope in cycle
affinities. Thus for each current cycle, writing $c_i$ for its allocated
conductances and $w_i=j/c_i$, we have
$0<w_i<1$ and $\sum_i\operatorname{artanh} w_i\le A_*/2$.

Ground one vertex at zero by subtracting its value from each argument
of the bilinear form. On the reduced coordinates write $L_c=D_c+J_c$
with $D_c$ symmetric positive definite and $J_c$ skew. The best squared
constant in (4.1) is $\|I+D_c^{-1/2}J_cD_c^{-1/2}\|_2^2$.
In dimensions two and three the skew term has eigenvalues $\pm i a$
and possibly zero, so this equals $1+a^2=\det L_c/\det D_c$.
For a triangle the preceding three-state minor calculation gives
$a^2=j^2/\sum_{i<k}c_i c_k$. For a quadrilateral grounded at the last
vertex,
$$
 D_c=\begin{pmatrix}c_4+c_1&-c_1&0\\-c_1&c_1+c_2&-c_2\\0&-c_2&c_2+c_3\end{pmatrix},
 \qquad
 J_c=j\begin{pmatrix}0&-1&0\\1&0&-1\\0&1&0\end{pmatrix}.
$$
Expansion gives $\det D_c=\sum_{i<k<l} c_i c_k c_l$ and
$\det L_c-\det D_c=j^2\sum_i c_i$.

Writing $e_k$ for elementary symmetric sums of the $w_i$ gives
$a^2=e_3/e_1$ for **both** lengths. At fixed sum, averaging a pair
increases $e_3$ by one quarter of their squared difference times the
sum of the remaining entries. Thus the maximum on the closed simplex
is at equal entries (a positive maximum has at least three positive
entries). By concavity of $\tanh$ on the positive half-line,
$$
 a^2\le\frac{\binom{\ell}{3}}{\ell}
 \left(\frac{\sum_i w_i}{\ell}\right)^2
 \le\frac{\binom{\ell}{3}}{\ell}\tanh^2(A_*/(2\ell)).
$$
For $\ell=3$ this is at most $\tanh^2(A_*/8)$ since
$\tanh(4s/3)\le(4/3)\tanh s$ for $s\ge0$. Summing the cycle bounds
proves (4.2). The bipolar construction below shows sharpness even for
all twelve rates strictly positive. The general bound without an affinity
budget still applies when some reverse rates vanish.

## [Exact Theorem / Analytical Proof] 4D. Three four-state mechanisms

### Uniform ring

For the fundamental mode in 4B, $|\nu|/\gamma=\tanh(|A|/8)\le1$.
At fixed $s=\omega^2/P>0$ the ratio
$(1+s)/[(1+s)^2-4s\nu^2/P]$ increases with $|\nu|/\gamma$.
At the one-way limit $\gamma=|\nu|$ the maximizing
$\omega^2=2\gamma^2(\sqrt2-1)$ gives $(1+\sqrt2)/2$.
The remaining nonconstant harmonic decays without oscillating. Any
mixture gives a DC-power-weighted average of ratios. This proves the
uniform-ring supremum for all real readouts.

### One fast positive spike and three refractory stages

Use a one-way cycle with exits $(K,r,r,r)$, $u=(1,0,0,0)$,
$b=K/r$ and $x=(\omega/r)^2$. In time units $1/r$ the characteristic
polynomial is $(z+b)(z+1)^3-b=zD_b(z)$ with
$$
 D_b(z)=z^3+(b+3)z^2+(3b+3)z+3b+1 .
$$
Its cubic discriminant $-b^2(3b^2-14b+27)$ is negative. The return
resolvent entry is $(1+z)^3/(zD_b(z))$ by the diagonal cofactor.
Subtracting $\pi_0/z=1/[(3b+1)z]$ removes the stationary mode.
The covariance transform divided by its variance is therefore
$(3z^2+8z+6)/(3D_b(z))$. Taking real parts gives
$$
 R_b(x)=\frac{(3b+1)^2(x^2+3x+6)}{6H_b(x)},\qquad
 H_b(x)=(3b+1)^2+(3b^2-2b+3)x+(b^2+3)x^2+x^3 .
$$

**The fast-spike limit is $3/2$.** At fixed $x$ the limiting ratio is
$\tfrac32(x^2+3x+6)/(x^2+3x+9)$, and setting $x=b$ gives $R_b(b)\to3/2$.
For the matching upper limit, put $U=x^2+3x+6$. Direct expansion yields
$$
 (9x^2+28x+36)H_b-(3b+1)^2U^2
 =x[3x^2+9x+10-b(x+6)]^2 .
$$
Hence $R_b(x)\le G(x)=(9x^2+28x+36)/(6U)$. Along diverging $x$,
$G(x)\to3/2$, while on bounded $x$ the fixed-$x$ limit is uniform
by division by $b^2$. This controls the maximum as $b\to\infty$.

**A finite-rate overshoot.** $G'(x)=(60+36x-x^2)/(6U^2)$.
Setting the square to zero at $x=18+8\sqrt6$ gives
$b=53+64\sqrt6/3$. Thus the maximum over both parameters is
$16/15+8\sqrt6/45\simeq1.502132$. Quoting $3/2$ as a ceiling would
miss this overshoot.

### Alternating positive and negative spikes

Use exits $(K,r,K,r)$ with $K\ge r>0$, and read
$u=(1,0,-1,0)^\top$. Route each departure clockwise with probability
$(1+\eta)/2$ and counterclockwise with $(1-\eta)/2$, where
$\eta=\tanh(A/8)$. The one-way case has $\eta=1$. Optionally add a
symmetric rate $\delta\ge0$ between each opposite pair. The stationary
law is proportional to $(1/K,1/r,1/K,1/r)$, since the perimeter flows
are uniform in each direction and the chords balance individually.
The maximum absolute cycle affinity is $|A|$ for finite $A$ because
each perimeter step contributes $\pm A/4$ in log flux ratio and a chord
contributes zero.

The shift by two commutes with $Q$. On the even subspace the decay
rates are $0,K+r$. On $(v,w,-v,-w)$ the matrix of $-Q$ is
$$
 L_o=\begin{pmatrix}a&-K\eta\\r\eta&d\end{pmatrix},\qquad
 a=K+2\delta,\quad d=r+2\delta .
$$
Thus the odd decay rates are
$(a+d\pm\sqrt{(K-r)^2-4Kr\eta^2})/2$. **All four eigenvalues are real**
for $K/r\ge3+2\sqrt2$, including a possible repeated root. The readout
is odd and centered. With $P=ad+Kr\eta^2$, $s=a+d$, its normalized
covariance transform is the first diagonal entry
$(z+d)/(z^2+sz+P)$. Use $X=\omega^2$ as the argument of $R$ in this
subsection and put $B=s^2-2P$, $D=Pa/d$.
Then
$$
 R(X)=\frac{P^2+DX}{P^2+BX+X^2},\qquad
 \omega_*^2=\begin{cases}
 0 & D\le B,\\
 (D-B)/(1+\sqrt{1+D(D-B)/P^2})&D>B .
 \end{cases}
$$
This follows by the same quadratic derivative test as for three states. This gives the entire
finite-affinity curve, including its peak $R(\omega_*^2)$. Without chords,
a positive peak occurs exactly when $\eta^2 b(b+2)>1$ for $b=K/r$.
At the convenient test frequency $X=P$,
$$
 R(P)=\frac{P}{d(a+d)}
 =\frac{(1+\eta^2)K}{K+r}\quad(\delta=0).
$$
In particular $R(2Kr)=2K/(K+r)$ in the one-way case. As $b\to\infty$
this proves the sharp supremum $2$, or $1+\tanh^2(A/8)$ at finite
affinity by (4.2). The same limits at fixed $A$ hold with $\delta/r=1/b$,
giving all twelve positive rates. Taking $|A|\to\infty$ also gives 2
through strictly positive rates. For $A=0$ the supremum 1 follows at DC.

**Why the bipolar readout wins.** In the one-way cycle, visits to the
two spike states alternate, so their counts differ by at most one.
Over a complete cycle the signed area is the difference of two
independent exponential dwell times of mean $1/K$. Its variance is
$2/K^2$. The slow waits affect the number of cycles but multiply zero
mean signed area. In fact $S(0)=\operatorname{Var}_\pi(u)/K$ equals
this variance divided by the mean cycle time $2/K+2/r$.
At $r\ll\omega\ll K$, an exponential wait has phase expectation of
modulus $r/\sqrt{r^2+\omega^2}\to0$ while the spikes remain unresolved.
Their powers add incoherently, giving $R\to2$ by the exact formula.
For distinct real odd rates $\lambda_-<\lambda_+$ and $\eta\ne0$,
the slow covariance weight divided by the variance is
$(d-\lambda_-)/(\lambda_+-\lambda_-)<0$. The late negative covariance
reduces DC power without any oscillatory pole.

## [Falsified Hypothesis / Counterexample] 4E. Real eigenvalues always imply $R\le2$

Use a five-state one-way cycle with exits
$k=(1,b,1,b,2b)$, $b\ge10$. Let $f=(-1,-6,-1,4,4)$,
$g_i=k_i f_i$, $J=1/\sum_i k_i^{-1}$. Then
$\pi_i=J/k_i$, and $\sum_i f_i=0$ centers the readout.

The decay rates solve
$$
 (1-\lambda)^2(1-\lambda/b)^2(1-\lambda/(2b))-1=0 .
$$
Besides zero there are four distinct positive roots. The left side
is negative at $1,b,2b$ and positive at $b/2,3b/2$ for $b\ge10$
by substitution. These four sign changes exhaust the degree.

At DC the Poisson equation gives $z_i-z_{i+1}=f_i$ (indices modulo five).
Thus $S(0)=J\sum_i f_i^2=70J$. At $\omega>0$ put $v_i=1+i\omega/k_i$.
The potential satisfies $v_i h_i=f_i+h_{i+1}$. Iteration gives
$$
 h_i=\frac{\sum_{m=0}^4 f_{i+m}\prod_{l=m+1}^4 v_{i+l}}
 {\prod_{l=0}^4 v_l-1},\qquad R=\frac{\operatorname{Re}\sum_i f_i h_i}{35}.
$$
At $b=100$, $g=(-1,-600,-1,400,800)$, $\omega=10$, substitution gives
$$
 \sum_i f_i h_i=\frac{3544856638702+55806981130\,i}{42548300801},
 \qquad R=\frac{3544856638702}{1489190528035}>2.38 .
$$
Since the roots are simple, small real perturbations preserve their
reality by the implicit function theorem. Continuity of the stationary
law and centered resolvent preserves the strict violation when all
missing rates become sufficiently small and positive.

For $\omega=\sqrt b$, divide the recurrence by $v_i$. As $b\to\infty$
the coefficients $1/v_i$ tend to $(0,1,0,1,1)$. The limiting equations
are triangular after cutting the cycle at a zero coefficient. Their unique
solution is $(0,-6,0,8,4)$, so $R\to84/35=12/5$. The two adjacent
fast states with positive readout contribute together between slow waits.

### [Exact Theorem / Analytical Proof] Sharp bound on every one-way five-cycle

For arbitrary finite positive exits $k_i$, every nonconstant real readout
and every $\omega>0$, the strict inequality is
$$
 \boxed{\quad R(\omega)<12/5.\quad}
$$
The preceding real-pole family thus gives the **supremum** even when
restricted to one-way cycles with real poles. The proof below uses an exact
finite polynomial certificate.

**Reduction to four real input coordinates.** Let $P$ shift a vector to
its next entry, $N=I-P$, $m_i=\omega/k_i$, $M_0=\operatorname{diag}(m_i)$.
For the centered readout set $f_i=g_i/k_i$. Stationarity gives
$\mathbf1^\top f=0$ and conversely every such $f$ is allowed. Write
$(N+iM_0)(x+iy)=f$. Then $d_i=y_{i+1}-y_i=m_i x_i$ and
$\sum_i m_i y_i=0$. The real part gives $f=Nx-M_0y$. Since
$N+N^\top=N^\top N$, taking real parts after multiplication by
$(x+iy)^*$ gives
$$
 S(0)/J=\|f\|^2,\qquad S(\omega)/J=2f^\top x
 =\|Nx\|^2+\|Ny\|^2.
$$
We prove the stronger inequality
$$
 12\|f\|^2-5\|Nx\|^2-6\|Ny\|^2>0\qquad(f\ne0). \tag{4.3}
$$

Let $B$ have columns $e_j-e_5$, $1\le j\le4$, and put
$$
 K=\begin{pmatrix}N&-M_0\\ M_0&N\end{pmatrix},\qquad
 U=\binom B0,\qquad G=(0\ \ N),\qquad Z=K^{-1}U.
$$
Indeed $K$ is invertible since $\det(N+iM_0)=\prod_i(1+i m_i)-1$
and the product has modulus greater than one. For $f=Bv$ the stacked
potential is $Zv$. Thus (4.3) asks for positive definiteness of
$$
 W=12B^\top B-5(U^\top Z+Z^\top U)-Z^\top G^\top G Z .
$$
The Schur complement gives a polynomial with low degree in each variable,
$$
 p(m)=\det\begin{pmatrix}
 12B^\top B&5U^\top&U^\top\\
 U&K&0\\
 5U&-G^\top G&K^\top
 \end{pmatrix}
 =(\det K)^2\det W .
$$
If $p>0$ on the positive orthant, $W$ stays nonsingular there. At
$m_i=t\to\infty$ it tends to $12B^\top B>0$. By connectedness and
continuity of its eigenvalues it is then positive definite everywhere.

**Exact sign certificate for $p$.** The
[integer checker](../tests/test_five_certificate.py) implements the
following finite expansions. It uses arbitrary-precision integers with
exact division checks and no floating-point sign tests.

1. Each $m_i$ appears in only four rows, so its degree is at most four.
   Evaluate the displayed determinant by fraction-free elimination at
   $\{-2,-1,0,1,2\}^5$, using the block matrix even if $K$ is singular.
   Interpolate one axis at a time with the inverse Vandermonde matrix.
   The checker verifies the scaled inverse and divisibility. Cyclic
   relabeling preserves $p$ since it conjugates the shift to itself and
   changes the integer basis of the sum-zero lattice by a unimodular
   matrix. The symmetry on the positive orthant is a polynomial identity.
2. For each bit mask $I$ set $m_i=1/q_i$ at its ones and $m_i=q_i$
   elsewhere, $0<q_i\le1$. Multiplying by $\prod_{i\in I}q_i^4$ reverses
   the corresponding coefficient axes. Call the result $p_I$. Start with
   the full box $(0,1]^5$. On each box use $p_I$ itself except when
   $I=10100$ and all five lower endpoints are zero. There use
   $p_I-168q^\top A q$ with
   $$
   A=\begin{pmatrix}
   97&-42&62&-21&-63\\
   -42&71&-42&0&0\\
   62&-42&97&-56&-28\\
   -21&0&-56&47&12\\
   -63&0&-28&12&71
   \end{pmatrix}.
   $$
   Its leading principal minors are $97,5123,271635,646450,8330665$.
   Thus the subtracted term is nonnegative. This correction handles the
   corner with two separated slow states where the sharp limit occurs.
3. On each interval $(a/16,b/16]$ substitute
   $q=(a s+b t)/(16(s+t))$ with $s\ge0$, $t>0$. After clearing the
   positive denominator to the fourth power, the monomial $q^i$ contributes
   $16^{4-i}(a s+b t)^i(s+t)^{4-i}$. Apply this transform in each of the
   five axes. Accept the box if all coefficients are nonnegative and the
   coefficient of $\prod_i t_i^4$ is positive. This also covers included
   upper endpoints. Otherwise bisect the next coordinate in cyclic order,
   starting at the first, and repeat on both halves from the original $p_I$.

All branches terminate within 20 bisections along a path. The counts of
accepted boxes, up to cyclic rotation of the masks, are

| Mask | 00000 | 10000 | 10100 | 11000 | 11010 | 11100 | 11110 | 11111 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Boxes | 1 | 6 | 84 | 1 | 10 | 1 | 1 | 1 |

This proves $p>0$, hence (4.3) and the strict ratio bound.
[Lean](../formal/GhostOpen/Five.lean) checks the corner quadratic by
squares, the quartic expansions, the positive-term argument and the final
ratio implication over rationals. The integer checker performs the
determinant interpolation and exhaustive coefficient tests. Sampling
rates plays no part in the proof.

### [Exact Theorem / Analytical Proof] A narrower interval for general five-state chains

For arbitrary irreducible generators the conclusion here is
$$
 \boxed{\qquad 12/5\le B_5<2581/900<\csc^2(\pi/5).\qquad} \tag{4.4}
$$
The cycle decomposition in §4C applies to energies and bilinear forms.
The resolvent equations $L(x-z)=\omega\Pi y$, $Ly=-\omega\Pi x$ couple
all cycles, so (4.3) cannot simply be summed over them.

Write $\|v\|_L^2=\operatorname{Re}(v^*Lv)$, allowing complex vectors.
This is a norm modulo constants. The Fourier proof of (4.1) applies
unchanged with conjugate transpose and $C=\csc(\pi/5)$. Combine
identical cycles and normalize their weights to sum to one, rescaling
$\omega\Pi$ by the same factor. Split into two cases.

**No five-cycle has weight above $54/55$.** The allowed weights form a
simplex cut by these upper bounds. Its vertices are a single shorter
cycle or a five-cycle of weight $54/55$ paired with any distinct cycle
of weight $1/55$. Indeed two coordinates strictly between their bounds
can be varied oppositely, and at most one five-cycle can be at its cap.
Short cycles alone have squared constant at most 2. For the pairs,
relabel the first cycle as $N$ above. Ground the last coordinate and
let $H$ be the resulting principal block of $54N+L_c$.

For each of the $10+20+30+23=83$ possible partners, the Hermitian matrix
$$
 41(H+H^\top)+30i(H-H^\top)
$$
is positive definite. The [same checker](../tests/test_five_certificate.py)
enumerates simple cycles starting at their smallest vertex and verifies
all eight leading minors of the real representation
$\left(\begin{smallmatrix}D&-J\\J&D\end{smallmatrix}\right)$ with
$D=41(H+H^\top)$ and $J=30(H-H^\top)$ by integer elimination.
[Lean](../formal/GhostOpen/Five.lean) independently checks the four
Hermitian leading minors directly over Gaussian integers.
For $D_H=(H+H^\top)/2$ and $J_H=(H-H^\top)/2$, conjugate the Hermitian
test by $D_H^{-1/2}$ and use the paired eigenvalues of the skew matrix
$D_H^{-1/2}J_HD_H^{-1/2}$. Its norm is strictly below $41/30$.
Consequently the squared sector constant is below
$1+(41/30)^2=2581/900$. The maximum over this finite list and 2
is still strictly below that number. Summation as in §4C preserves this
uniform bound.

**One five-cycle has weight above $54/55$.** Scale its weight to one.
Now $L=N+S$ where $S$ is a sum of other cycles of total weight $T<1/54$.
Write $\|\cdot\|_0$ for the energy norm of $N$. Each embedded cycle
matrix has Euclidean norm at most 2. On arithmetic-mean-zero vectors
the least eigenvalue of $(N+N^\top)/2$ is $1-\cos(2\pi/5)$. Subtracting
arithmetic means therefore gives
$$
 |u^*Sv|\le C^2 T\|u\|_0\|v\|_0,\qquad
 \|v\|_0^2\le\|v\|_L^2\le(1+C^2T)\|v\|_0^2.
$$
Let $M_0$ now denote the scaled positive diagonal $\omega\Pi$,
$h=(L+iM_0)^{-1}Lz$, $h_0=(N+iM_0)^{-1}Nz$. For real $z$ the one-way
result gives $\|h_0\|_0\le\sqrt{12/5}\|z\|_0$ since $f=Nz$ is sum-zero.
From $L(z-h)=iM_0h$ we get
$\|z-h\|_L^2=\operatorname{Re}z^*L(z-h)$, so
$\|z-h\|_L\le C\|z\|_L$. Finally
$$
 (N+iM_0)(h-h_0)=S(z-h).
$$
Taking the real inner product with $h-h_0$ bounds
$\|h-h_0\|_0\le C^2 T\|z-h\|_0$. The triangle inequality gives
$$
 R=\frac{\|h\|_L^2}{\|z\|_L^2}
 \le(1+C^2T)(\sqrt{12/5}+C^3 T)^2
 <\frac{19}{18}\left(\frac{31}{20}+\frac{171}{1800}\right)^2
 <\frac{2581}{900},
$$
using $C^2=2+2/\sqrt5<3$ and $C<171/100$. The two uniform estimates
prove (4.4). They leave open whether multiple cycles can beat $12/5$.

### [Exact Theorem / Analytical Proof] The separated fast/slow limit for any state count

For a one-way cycle of $M\ge2$ states take $g_i=k_i f_i$ with $\sum f_i=0$,
$f\ne0$. There are $p\ge1$ slow exits of fixed positive rates. Each is
followed by a block of $m_j\ge0$ fast exits with rates $b$ times fixed
positive constants, so $p+\sum m_j=M$. At $\omega=\sqrt b$, the recurrence
in 4E gives zero limiting potential at each slow state and the suffix sum
of $f$ at each fast state up to the next barrier. The limiting system is
invertible, so convergence is uniform on the unit sphere of $f$ for a
fixed pattern. With $s_j$ the sum in fast block $j$, twice the sum of
entries times their suffix sums gives
$$
 R_\infty=\frac{\sum_{\rm fast}f_i^2+\sum_j s_j^2}{\sum_i f_i^2},
 \qquad
 \max_{\text{patterns},\, f}R_\infty
 = T_M=\frac{2\lfloor M^2/4\rfloor}{M}.
$$
For $M=2,\ldots,10$ this gives $1,4/3,2,12/5,3,24/7,4,40/9,5$.

**Two barriers.** To maximize a ratio above one we may take constant
entries within each fast block and equal slow entries. Indeed, deviations
with zero block sum add identical squares to numerator and denominator
on fast states, and only to the denominator on slow states. Write $m,n$
for the two sizes and $x,y$ for their sums. The denominator is
$D=x^2/m+y^2/n+(x+y)^2/2$, and the numerator is $D+(x-y)^2/2$.
For $m,n>0$, Cauchy–Schwarz in the metric of $D$ gives
$$
 \max\frac{(x-y)^2}{2D}
 =\frac12 (1,-1)
 \begin{pmatrix}1/m+1/2&1/2\\1/2&1/n+1/2\end{pmatrix}^{-1}
 \begin{pmatrix}1\\-1\end{pmatrix}=\frac{m+n+2mn}{M}.
$$
Equality takes the inverse matrix times $(1,-1)^\top$. Thus the maximum
ratio is $2(m+1)(n+1)/M$. This still holds with one empty block by setting
its sum to zero and omitting its term. Balancing $m+1,n+1$ gives $T_M$ for
$M\ge3$. With one barrier the ratio is exactly one by centering, also
realizing $T_2$. All-slow patterns give zero.

For $M=5$ use $(m,n)=(2,1)$. Doubling numerator and denominator gives
$(3x^2+4y^2)/(2x^2+2xy+3y^2)$. The [certificate](../formal/GhostOpen/Five.lean)
checks
$$
 12(2x^2+2xy+3y^2)-5(3x^2+4y^2)=(3x+4y)^2\ge0 .
$$
The example in 4E has $(x,y)=(8,-6)$ and attains equality in the limit.

**More barriers.** Let $p\ge3$ and put $T=T_M$, $t=T-1>0$. For constant
blocks and equal slow entries the required inequality is
$$
 \sum_{m_j>0}\frac{t-m_j}{m_j}s_j^2+\frac{T}{p}\Big(\sum_j s_j\Big)^2\ge0.
$$
Only a block of size $m>t$ can cause a loss. There can be at most one
since $m\ge\lfloor M/2\rfloor$ and $\sum m_j\le M-3$.
Then $n=M-2-m<t$. Holding its sum $x$
fixed, the minimum of the other terms, including the last square, is
$$
 \frac{x^2}{p/T+\sum_{j\ne 1}m_j/(t-m_j)}
$$
after numbering that block first. This follows by weighted Cauchy–Schwarz
on $x=(\sum s_j)-\sum_{j\ne1}s_j$, with equality by proportionality.
For $F(u)=u/(t-u)$ on $[0,n]$, $F'$ is increasing and at least $1/t>1/T$.
Thus $F$ is superadditive there and the denominator is at most
$p/T+F(n-(p-2))\le2/T+F(n)$. The resulting lower bound is exactly
the two-barrier minimum at sizes $m,n$ with the same $x$, already sufficient.
This proves the optimization within the separated limit. It gives $B_M\ge T_M$.

## [Falsified Hypothesis / Counterexample] 4F. The separated limit bounds all finite rates

At $M=6$ put $(a,b,c,d)=(14280,4998,119,2)$ and take clockwise exits
$k=(a,b,c,b,a,d)$. Divert rate $q=6$ from $5\to6$ to $5\to1$, retaining
the full directed cycle. Use $g=(a,b,0,-b,-a,0)^\top$, $\omega=714$.
Flow balance gives $\pi=J(1/a,1/b,1/c,1/b,1/a,(1-q/a)/d)$ with $J$
normalizing. Then $\Pi g=Jf$ with $f=(1,1,0,-1,-1,0)^\top$, so $g$
is centered. The potential $z=(0,-1,-2,-2,-1,0)^\top$ solves $-Qz=g$
up to choice of additive constant. Thus $S(0)/2=Jf^\top z=2J$.

For $h=(714iI-Q)^{-1}g$ the real and imaginary numerators over $267297990$ are
$$
 \begin{pmatrix}
 542348580&274019662&-97755&-521387685&-266417570&62010\\
 20618560&47735989&86881655&86295125&11811170&-1519010
 \end{pmatrix}.
$$
Substitution gives
$$
 R=\frac{f^\top\operatorname{Re}h}{2}
   =\frac{534724499}{178198660}>3=T_6 .
$$
Expanding over the two possible directed cycles gives
$$
 \det(-Q-\lambda I)=(a-\lambda)^2(b-\lambda)^2(c-\lambda)(d-\lambda)
 -ab^2c(ad-q\lambda).
$$
For $\lambda\ge ad/q=4760$ this is positive, while the mean decay
$\operatorname{tr}(-Q)/6>4760$. Hence some eigenvalues are nonreal.

These poles survive the scalar readout. For $u_j=f^\top Q^j g$, the
first nine residues modulo 19 are $5,16,14,10,11,12,17,5,5$. Thus
$\det(u_{i+j})_{0\le i,j<5}\equiv1\pmod{19}$. The expansion of
$f^\top(sI-Q)^{-1}g$ at infinity has coefficients $u_j$ at $s^{-j-1}$.
A reduced denominator of degree below five would give a shorter linear
recurrence and a singular matrix. Centering already removes the zero
mode, so no other mode cancels. Reflection $s\mapsto-s$ in the two-sided
spectrum adds poles in the opposite half-plane.

The overshoot even survives setting $q=0$. The same calculation gives
$R=3163954811924/1054094808425>3$. Now the polynomial has signs
$-,+,-,+,-,+$ at $c,1000,b,10000,a,20000$. With zero this accounts for
six real roots. [Lean](../formal/GhostOpen/Five.lean) checks the DC and
complex resolvent equations and ratios for both chains. As in 4D's
Erlang example a finite rate can outperform a separated limit. Here it
beats the optimal limit over **all** such block patterns. The bounds
for two through four states in §4C and the one-way theorem in §4E show
that **six is the first one-way cycle length with a finite-rate breach
of $T_M$**. For unrestricted chains the first breach is at five or six.

## [Exact Theorem / Analytical Proof] 4G. When the uniform ring overtakes the fast/slow limit

In 4B let $u=|\nu|/\sqrt P$. At the maximizing frequency, substitution
gives $1$ for $u\le1/2$ and $1/[4u(1-u)]$ otherwise. This is nondecreasing
in $u$. Each mixture's ratio is a convex combination of mode ratios
weighted by DC powers. The fundamental of the uniform one-way ring has
the largest $u=\cos(\pi/M)$ and therefore realizes the supremum
(in the DC limit for $M=3$)
$$
 U_M=\frac{1}{4\cos(\pi/M)[1-\cos(\pi/M)]},\qquad
 \lim_{M\to\infty}\frac{U_M}{M^2}=\frac{1}{2\pi^2}.
$$
The limit follows from $1-\cos x\sim x^2/2$. In particular
$U_3=1$, $U_4=(1+\sqrt2)/2$ and $U_5=(1+\sqrt5)/2$.

For $3\le M\le9$, take $v=3.14/M$ and $C=1-v^2/2+v^4/24$.
The alternating Taylor bound gives $\cos(\pi/M)<C$. Substitution of
these rationals into $1/[4C(1-C)]$ gives successive strict upper bounds
$1.001,1.209,1.620,2.157,2.805,3.559,4.416$, each below $T_M$.
For every $M\ge10$, $1-\cos x<x^2/2$ gives
$U_M>M^2/(2\pi^2)>M/2\ge T_M$. The first crossing is
$U_{10}\simeq5.3708>5$.

The fundamental's rotation-to-decay ratio grows like $M/\pi$. Its
quadratic peak height eventually beats the linear gain from grouping
signed spikes between long waits. This comparison concerns two specific
idealizations of sequential clocks. The crossing imposes no minimum
state count on real biochemical oscillators and does not locate $B_M$.

## [Numerical / Stochastic Observation] Four- and five-state adversarial searches

`four_state_search` fixes $\omega=1$ by joint rescaling of rates and
frequency. Four independent differential evolutions (seeds 444–447,
72 candidates each, up to 150 generations) varied all twelve off-diagonal
rates over $[10^{-5},10^5]$ in log coordinates. Every candidate was
optimized over all real scalar readouts. With the last component of $z$
grounded, set $u=-Qz$. On differences from that last component the
decay operator has entries $B_{ij}=q_{Mj}-q_{ij}$ for $i,j<M$ in
one-based indexing. Write $T=(B+iI)^{-1}B$, and let $D_g$ be the
grounded principal block of $D$. The ratio is the Rayleigh quotient
of $\operatorname{Re}(T^*D_g T)$ against $D_g$. Cholesky whitening
and the largest eigenpair therefore eliminate all readout parameters.

The four best ratios were 1.997206, 1.997201, 1.996803 and 1.997143.
The independent full resolvent confirmed the winning readout and ratio.
The [report](../results/04_clocks.json) records the generator and readout,
the finite-affinity sequences and the [plotted examples](../figures/fig2_reporter_gauge_and_clocks.svg).
The Erlang and five-state frequencies there are test points. The search
gives numerical lower bounds only. Sections 4C–4D prove the four-state
supremum including topologies with missing edges outside the search box.

For $M=5$, `five_state_search` uses the same quotient with all twenty
off-diagonal rates in $[10^{-7},10^7]$ (seeds 555–558, 60 candidates per
start, up to 140 generations). The best ratios were 2.399710, 2.399714,
2.399645 and 2.399647. All approached $12/5$ from below. The full centered
resolvent for the winner agreed to within $6\times10^{-8}$.

A second scan (seed 559) used 12,000 dense and 12,000 sparse generators
with present rates log-uniform on $[10^{-2},10^2]$. The sparse ensemble
kept a directed five-cycle and included each other edge independently
with probability 0.2. Readout-optimized maxima were 1.525038 and 2.393007.

Three L-BFGS-B runs (seed 59) allowed all twenty rates in $[10^{-9},10^4]$.
Initial base-ten log rates on the directed cycle were $(-1,1,-1,1,1)$
plus independent normal noise of standard deviation 0.2, with the other
log rates uniform on $[-5,-3]$. All three gave 2.399991 to six places.
The best had all fifteen off-cycle rates below $1.01\times10^{-9}$.
Its full resolvent gave 2.39999101363 versus 2.39999101336 from the
energy quotient. The initialization favors this topology. These results
give numerical lower bounds and cannot decide equality in (4.4).
