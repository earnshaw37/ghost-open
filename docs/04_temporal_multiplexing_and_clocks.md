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
