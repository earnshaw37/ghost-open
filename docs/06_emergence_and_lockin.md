# 6. Emergence and lock-in

How much of the future can one collective coordinate predict? How long
can a transient stimulus leave a population active? Can local rules
restore a displaced boundary? In each comparison the constraint matters.
Section 6A fixes the stationary law and the number of observed coordinates.
Section 6B distinguishes a deterministic attractor from a long first-passage
time. Section 6C changes what can cross the ends of a chain.

The [models](../src/ghost_open/emergence.py) use dimensionless time and
natural logarithms. The entry point `emergence.experiment()` produces
the `checks` in the [report](../results/06_emergence.json).
[Figure 5](../figures/fig5_emergence_and_lockin.svg) combines these
values with curves evaluated from the same equations.
The [Lean module](../formal/GhostOpen/Emergence.lean) checks finite sums,
identities and inequalities over discrete types and rationals. The
probabilistic, differential and limiting arguments are given below.

## [Exact Theorem / Analytical Proof] 6A. Prediction under one law

Write $M_t=\phi(X_t)$ for a fixed measurable readout of a stationary
process. Use the same joint law at both resolutions. For any lag $\tau>0$,

$$
 I(M_0;M_\tau)\le I(X_0;M_\tau)\le I(X_0;X_\tau).
$$

Indeed, by the chain rule the middle term is the first plus
$I(X_0;M_\tau\mid M_0)$ and the last is the middle plus
$I(X_0;X_\tau\mid M_\tau)$. Both increments are nonnegative.
This data-processing inequality (DPI) requires neither
Markov dynamics nor reversibility. Stationarity specifies which input
law we use. The first increment measures what the full present adds to
prediction of the **same** future macrovariable.

## [Falsified Hypothesis / Counterexample] 6A. Higher effective information implies a stationary gain

For a finite channel define effective information (EI) using a uniform
intervention on its input labels at the chosen scale, as in [41] of the
[prior-work audit](PRIOR_WORK_AUDIT.md). In `intervention_example` two
labels encode bit zero and one label encodes bit one. The one-step row
kernel, stationary probabilities and induced bit channel are

$$
 P=\begin{pmatrix}3/8&3/8&1/4\\3/8&3/8&1/4\\1/8&1/8&3/4\end{pmatrix},
 \qquad \pi=(1/4,1/4,1/2),\qquad
 Q=\begin{pmatrix}3/4&1/4\\1/4&3/4\end{pmatrix}.
$$

The rows sum to one and $\pi_iP_{ij}=\pi_jP_{ji}$, with each cross-bit
flux $1/16$ per pair of labels. The two zero rows coincide. Conditional
on output bit zero its label is a fresh fair draw independent of the
input. Thus for **any** micro prior the full mutual information equals
that of the bits with the induced prior. At stationarity the bit is fair,
so $I_{\rm stat,micro}=I_{\rm stat,macro}=\ln 2-H(1/4)$, with
$H(u)=-u\ln u-(1-u)\ln(1-u)$.

Under uniform micro interventions the probability of input one is $1/3$
and that of output one is $5/12$. Uniform macro interventions give $1/2$
for both. The conditional bit entropy stays $H(1/4)$. Hence

$$
 EI_{\rm micro}=H(5/12)-H(1/4),\qquad EI_{\rm macro}=\ln2-H(1/4),
 \qquad
 \exp\!\left(12(EI_{\rm macro}-EI_{\rm micro})\right)
 =\frac{5^5\,7^7}{6^{12}}>1 .
$$

`reversibleCopy` checks the probabilities and balance. `interventionGap`
checks the exponentiated ratio and strict inequalities. The gain comes
entirely from changing the prior. No irreversible current is needed.

## [Exact Theorem / Analytical Proof] 6A. One scalar against one scalar

Consider the stationary reversible Ornstein–Uhlenbeck network

$$
 dX=-A X\,dt+\sqrt{2}\,dB,\qquad A=A^\top>0,\qquad
 A u_j=\lambda_j u_j,\quad j=0,\ldots,N-1,
$$

with independent standard Brownian coordinates, an orthonormal basis
and nondecreasing decay rates. In both examples $N\ge2$ and
$u_0=\mathbf1/\sqrt N$. In mode $j$ the variance is $1/\lambda_j$
by integration of $2e^{-2\lambda_j t}$. Over one lag the transition is
multiplication by $a_j=e^{-\lambda_j\tau}$ plus independent Gaussian
noise of variance $(1-a_j^2)/\lambda_j$. The lag covariance
$e^{-A\tau}A^{-1}$ is symmetric, giving reversibility by Gaussianity.

Set $L(a)=-\tfrac12\ln(1-a^2)$. Taking the log variance ratio divided
by two in each independent mode gives the information in the collective
coordinate, the full information and the collective share

$$
 I_0=L(a_0),\qquad I_{\rm full}=\sum_j L(a_j),\qquad S=I_0/I_{\rm full}.
$$

Repeated rates contribute with multiplicity. For $M=v^\top X$, $v\ne0$,
define variance weights and the first two lag correlations by

$$
 w_j=\frac{(v^\top u_j)^2/\lambda_j}
             {\sum_\ell(v^\top u_\ell)^2/\lambda_\ell},\qquad
 c=\sum_j w_j a_j,\qquad d=\sum_j w_j a_j^2 .
$$

Then $I(M_0;M_\tau)=L(c)\le I_0$ by monotonicity. With a simple slow
mode, equality requires $v$ parallel to $u_0$. Even with different linear
probes at the two ends, the correlation in standardized mode coordinates
is a bilinear form of $\operatorname{diag}(a_j)$ on two unit vectors,
of absolute value at most $a_0$. These comparisons fix one real linear
measurement per time. With a simple slow mode the collective average
strictly beats any single site or proper block mean while respecting DPI.

### Closure and memory

Normalize $M$ to unit variance. Its prediction error variance given
$M_0$ is $1-c^2$. Given $X_0$ only the modal innovations remain, of total
variance $1-d$. The difference is

$$
 V=d-c^2=\sum_j w_j(a_j-c)^2.
$$

For the triple $(M_0,M_\tau,M_{2\tau})$, regressing each endpoint on the
middle leaves covariance $d-c^2$ and both variances $1-c^2$. Gaussian
conditioning therefore gives two distinct defects in nats,

$$
 \begin{aligned}
 C&=I(X_0;M_\tau\mid M_0)
   =\tfrac12\ln\!\left(1+\frac{V}{1-d}\right),\\
 D_2&=I(M_0;M_{2\tau}\mid M_\tau)
   =-\tfrac12\ln\!\left(1-\left(\frac{V}{1-c^2}\right)^2\right).
 \end{aligned}
$$

For $z=V/(1-c^2)\in[0,1)$ we have $C=-\ln(1-z)/2$ and
$D_2=C-\ln(1+z)/2$. Thus $0<D_2<C$ for a mixture of distinct rates.
A positive $D_2$ rules out a first-order Markov description on this
grid. Here both defects vanish exactly for support on a single rate,
when $M$ itself is a scalar Ornstein–Uhlenbeck process. For two factors
$a>b$ and slow weight $w$, `scalarGap` brackets $c$ strictly for
$0<w<1$, `closureGap` gives $V=w(1-w)(a-b)^2$ and `hiddenPrediction`
checks $(1-c^2)/(1-d)>1$ for $0<b<a<1$.

### Exchangeable units and the lag crossover

In `block_prediction` take $A=\lambda_0 P+\Lambda(I-P)$,
$P=u_0u_0^\top$, $0<\lambda_0\le\Lambda$. For a block of $k$ sites,
$1\le k\le N$, the normalized indicator vector has squared projection
$k/N$ on the collective direction. Rescaling a sum to a mean preserves
information. With $a=e^{-\lambda_0\tau}$ and $b=e^{-\Lambda\tau}$,

$$
 w=\frac{k/\lambda_0}{k/\lambda_0+(N-k)/\Lambda},\quad
 c=wa+(1-w)b,\qquad
 S=\frac{1}{1+(N-1)L(b)/L(a)} .
$$

For $\Lambda>\lambda_0$ scalar prediction increases strictly with $k$.
The whole block has $w=1$ and zero defects. For equal rates every
direction ties, $S=1/N$ and both defects vanish. The share compares
one mode with the full state and is independent of the chosen block.

For a positive gap $g=\Lambda-\lambda_0$, expansion of the logarithm gives

$$
 \frac{1-S}{S}=(N-1)e^{-2g\tau}
       \left(1+O(e^{-2\lambda_0\tau})\right).
$$

In fact $S$ increases from $1/N$ to one. To see monotonicity put
$F(x)=-\ln(1-e^{-x})$. The reciprocal of $-xF'(x)/F(x)$ is
$(e^x-1)F(x)/x=\sum_{j\ge1}(1-e^{-jx})/[xj(j+1)]$, strictly decreasing
by integration of $e^{-tx}$ over $0<t<j$ in each term. Thus
$F(2\Lambda\tau)/F(2\lambda_0\tau)$ decreases. For $N>2$ the unique
half-share lag diverges as $N$ grows at fixed rates, with

$$
 \tau_{1/2}\sim\frac{\ln(N-1)}{2(\Lambda-\lambda_0)} .
$$

More precisely at this leading expression plus a fixed $s$, the share
tends to $(1+e^{-2gs})^{-1}$. At fixed lag the share goes to zero as
$N$ grows. Multiplicity can outweigh the spectral gap.

### Reflecting diffusion

In `path_prediction` let $G$ take successive differences along the path,
$A=\lambda_0 I+\kappa N^2G^\top G$, $\lambda_0,\kappa>0$, on mesh $1/N$.
Constant continuation at each endpoint implements reflection. Substitution
of $u_j(i)=\sqrt{2/N}\cos((i-1/2)\theta_j)$ for $j>0$ in the difference
equation, with $\theta_j=\pi j/N$, gives

$$
 \lambda_j=\lambda_0+4\kappa N^2\sin^2(\theta_j/2),\qquad
 w_j\ \propto\ \frac{2\cos^2((i-1/2)\theta_j)}{\lambda_j}\quad(j>0),
 \qquad w_0\ \propto\ 1/\lambda_0 .
$$

The cosines have the asserted norms by summing a geometric series,
and distinct eigenvalues give orthogonality. Every site $1\le i\le N$
overlaps the constant mode and at least one faster mode. Its scalar
information is strictly below $I_0$. Here the share approaches one
**uniformly in mesh size**. Indeed $\sin(\theta_j/2)\ge j/N$, and the
positive series for $L$ gives $L(a_j)/L(a_0)\le(a_j/a_0)^2$. Hence

$$
 1-S\le\sum_{j=1}^{N-1}e^{-8\kappa j^2\tau}
 \le\frac{e^{-8\kappa\tau}}{1-e^{-24\kappa\tau}},
$$

using $j^2\ge1+3(j-1)$ for $j\ge1$. This bound uses the fixed physical
length of the path.

### What collapses onto one dimension?

In either model suppose the slow rate is simple and let
$g=\lambda_1-\lambda_0>0$. The conditional mean operator
$e^{-A\tau}/a_0$ differs from $P$ in operator norm by $e^{-g\tau}$.
For $w_0>0$ the fast-to-slow variance ratio in the full-state prediction
of $M_\tau$ is

$$
 R=\frac{\sum_{j>0}w_j e^{-2(\lambda_j-\lambda_0)\tau}}{w_0}
 \le \frac{1-w_0}{w_0}e^{-2g\tau}.
$$

At fixed $N$ and $0<w_0<1$, $V\sim w_0(1-w_0)e^{-2\lambda_0\tau}$.
Consequently

$$
 C\sim\tfrac12 w_0(1-w_0)e^{-2\lambda_0\tau},\qquad
 D_2\sim\tfrac12 w_0^2(1-w_0)^2e^{-4\lambda_0\tau}.
$$

These are **absolute** losses. The predictable signal also decays and
$L(c)/I_0\to w_0^2$. A local probe can still recover only a small
fraction of it. The one-dimensional limit describes the surviving
prediction, while the stationary covariance remains full rank.

## [Numerical / Stochastic Observation] 6A. Lag and size checks

The stationary values and macro EI are all 0.130812035941 nats.
Micro EI is 0.116858121373. For $\lambda_0=1/4,\Lambda=2,\kappa=1/4$
the exchangeable network gives the following single-site results.
$S$ is the common share for all block choices. Values are rounded.

| $N$ | $\tau$ | $S$ | $L(c)$ | $C$ | $D_2$ | $R$ |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 1 | 0.770848 | 0.0690499 | 0.0570510 | 0.00584806 | 0.0566201 |
| 256 | 1 | 0.165190 | 0.0121446 | 0.00629534 | 0.000078278 | 0.962542 |
| 4096 | 1 | 0.0121720 | 0.00941652 | 0.000410694 | 3.371e−7 | 15.4573 |
| 16 | 4 | 0.999988 | 0.00828288 | 0.0158257 | 0.000485577 | 1.559e−6 |
| 256 | 4 | 0.999803 | 0.000066308 | 0.00199633 | 7.939e−6 | 2.650e−5 |
| 4096 | 4 | 0.996841 | 5.535e−7 | 0.000131458 | 3.455e−8 | 0.000425639 |
| 16 | 8 | >0.99999999 | 0.00110917 | 0.00208634 | 8.670e−6 | 1.296e−12 |
| 256 | 8 | >0.99999999 | 8.474e−6 | 0.000270169 | 1.459e−7 | 2.204e−11 |
| 4096 | 8 | >0.99999999 | 3.484e−8 | 0.0000178213 | 6.352e−10 | 3.539e−10 |

Quarter blocks have $w=8/11$ at all three sizes. Compare the reflecting
path at site 1 for $N=4096$, with $w_0=0.761665$.

| $\tau$ | $I_0$ | Quarter $L(c)$ | Quarter $C$ | Quarter $D_2$ | Path $L(c)$ | Path $C$ | Path $D_2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.466376 | 0.226265 | 0.0691280 | 0.00840682 | 0.225444 | 0.0850482 | 0.0123852 |
| 4 | 0.0727067 | 0.0371631 | 0.0146433 | 0.000416676 | 0.0408839 | 0.0135105 | 0.000355484 |
| 8 | 0.00924272 | 0.00486742 | 0.00183757 | 6.729e−6 | 0.00534118 | 0.00168312 | 5.647e−6 |

At lag one the path shares for $N=16,256,4096$ are 0.995261, 0.995335
and 0.995335. At the largest size the full information is 0.468562 nats
on the path and 38.3153 in the exchangeable network. The implementation
factors out the slow exponential in $S$ and computes $V$ as a weighted
variance to avoid subtracting nearly equal correlations. A displayed
share of one can be rounding. The [tests](../tests/test_emergence.py)
condition in site coordinates with matrix exponentials and independently
sample 80,000 stationary pairs at $N=8,k=3,\tau=0.8$ (seed 611).

The upper-left panel of Figure 5 uses aligned lag axes for $S$ and $C$.
The defect axis uses an inverse hyperbolic sine scale with linear width
$0.000025$ nats so the exactly closed collective mode remains visible.

## [Exact Theorem / Analytical Proof] 6B. Pair recruitment and the post-injury fold

Let $n$ of $N\ge3$ cells be active, $m=n/N$. Each inactive cell receives
input $h\ge0$ and, at rate $J\ge0$, samples two distinct other cells
without replacement. It activates on a pair of active recruiters. Each
active cell deactivates at rate $\mu>0$. The **total** birth and death
rates in `recruitment_rates` are

$$
 u_n=(N-n)\left(h+J\frac{n(n-1)}{(N-1)(N-2)}\right),\qquad
 d_n=\mu n,\qquad u_N=d_0=0 .
$$

In particular one active cell cannot recruit alone. Jumps of $m$ have
size $1/N$, drift $(u_n-d_n)/N$ and infinitesimal variance
$(u_n+d_n)/N^2$. Expanding the rational factor uniformly for $0\le n\le N$
gives drift $f(m)+O(1/N)$ and variance rate $O(1/N)$, where
`repair_drift` is

$$
 f(m)=(1-m)(h+Jm^2)-\mu m.
$$

For initial fractions converging in probability to a constant, subtract
the integrated drift from the increments. The remaining martingale has
expected quadratic variation $O(T/N)$ on each fixed interval $[0,T]$.
The maximal $L^2$ inequality and Grönwall's inequality for the Lipschitz
drift give uniform convergence in probability there to $\dot m=f(m)$.
This fixed-time argument alone gives no estimate of a rare escape time.

**Remove the injury input.** At $h=0$ divide by $m>0$ and complete
the square,

$$
 4 f(m)=m\{J-4\mu-J(2m-1)^2\}.
$$

Zero is attracting. Below $J_c=4\mu$ every positive fraction decreases
to zero. At equality $f(m)=-\mu m(2m-1)^2$, so $1/2$ attracts from above
and repels from below. Above the fold the additional equilibria are

$$
 m_\pm=\tfrac12(1\pm\sqrt{1-4\mu/J}),\qquad
 f'(m_\pm)=Jm_\pm(1-2m_\pm).
$$

The signs of $f$ across the three open intervals are $-,+,-$. Thus
$m_-$ is the unstable separatrix and $m_+$ the attracting scar.
`scalarFold`, `belowFold`, `atFold` and `aboveFold` certify the identities
and signs, the last using a positive separation $d<1$ with
$Jd^2=J-4\mu$. In the finite chain at $h=0$, zero is absorbing.
A sequence of deaths reaches it from any positive count, so extinction
occurs almost surely at every fixed $N$, even above the fold.

### Positive leak, detailed balance and first passage

For $h>0$ all interior bonds communicate. Set $U_0=1$ and
$U_{n+1}/U_n=u_n/d_{n+1}$. The unique stationary law is proportional
to $U_n$ by detailed balance. The exact potential per cell in `landscape`
has $\Phi_N(0)=0$ and

$$
 \Phi_N(n)=-\frac1N\ln U_n
 =\frac1N\sum_{\ell=1}^n\ln\frac{d_\ell}{u_{\ell-1}} .
$$

Fix a lower target $a$ and let $T_i$ be the mean time to hit it from
$i\ge a$. Holding for mean time $1/(u_i+d_i)$ then conditioning on jump
direction gives $T_a=0$ and

$$
 d_i D_i-u_i D_{i+1}=1,\qquad D_i=T_i-T_{i-1},\qquad D_N=1/d_N .
$$

The upward term is absent at $N$. Thus `log_escape_time` can recurse
downward even at $h=0$, adding positive terms in log space. For $h>0$
multiply by $U_i$ and telescope from $N$ to obtain

$$
 D_i=\frac{\sum_{j=i}^N U_j}{d_i U_i},\qquad
 T_s=\sum_{i=a+1}^s\sum_{j=i}^N
       \frac{\exp\{N[\Phi_N(i)-\Phi_N(j)]\}}{d_i}.
 \tag{6.1}
$$

`passageStep` checks the substitution for two adjacent weights with
the upper tail as a parameter. The absorbing chain uses the backward
differences directly since it lacks a full-support stationary law.

### The escape exponent

Write $B(x)=(1-x)(h+Jx^2)$ and $D(x)=\mu x$. Assume $h>0$ and three
simple zeros $l<c<H$ of $B-D$ in $(0,1)$. To find them, `scar_barrier`
requires $J>3(\mu+h)$ and opposite signs $f(x_-)<0<f(x_+)$ at
$x_\pm=(1\pm\sqrt{1-3(\mu+h)/J})/3$, the two zeros of $f'$. These tests
are necessary and sufficient by monotonicity on the three pieces and the
endpoint signs. The low and high zeros are stable. Write
$m_{\rm sad}=c$ for the intervening unstable zero and $m_{\rm high}=H$.

Take integer starts $s/N\to H$ and targets $a/N\to l$. Then the
Kramers exponent for the mean escape time $\tau_{\rm esc}(N)=T_s$ is

$$
 \lim_{N\to\infty}\frac{\ln\tau_{\rm esc}(N)}{N}
 =\Delta\Phi=\int_c^H\ln\frac{(1-x)(h+Jx^2)}{\mu x}\,dx>0 .
 \tag{6.2}
$$

**Proof.** Put $\Phi(y)=\int_0^y\ln[D(x)/B(x)]\,dx$. Uniformly at all
grid points $\Phi_N(n)=\Phi(n/N)+O(\ln N/N)$. Indeed the factors
$d_\ell/N$ and $(N-\ell+1)/N$ give right sums for $\ln x$ and left
sums for $\ln(1-x)$. The first and last singular cells have finite
integrals and error $1/N$ each. On the other cells monotone upper and
lower sums differ by at most $\ln N/N$ for each logarithm. The recruitment
factor inside the log differs uniformly from $h+J((\ell-1)/N)^2$ by
$O(1/N)$ and is bounded below by $h$, giving the remaining estimate.

In (6.1) there are at most $N^2$ terms and $d_i$ is between positive
constant multiples of $N$ for all large $N$. Bounding by the largest
term and by the term count times that maximum reduces the limit to

$$
 \max_{l\le x\le H,\ x\le y\le1}\{\Phi(x)-\Phi(y)\}.
$$

Indeed the discrete maximizing pairs have limit points in this domain
and grid pairs approximate $(c,H)$. Since $\Phi$ increases from $l$ to
$c$, decreases to $H$ and then increases, for $x\le c$ the lowest
subsequent value is $\min(\Phi(x),\Phi(H))$. For $c\le x\le H$ it is
$\Phi(H)$. The maximum is $\Phi(c)-\Phi(H)$ regardless of the relative
depths of the two wells. This proves (6.2) on the logarithmic scale
without assuming a prefactor or a diffusion approximation.

## [Numerical / Stochastic Observation] 6B. Finite populations

At $\mu=1$, `post_injury_roots` returns just zero for $J=3$, adds $1/2$
at $J=4$, and adds $0.146446609407$ and $0.853553390593$ at $J=8$.
For the passage calculation take $(h,J,\mu)=(7/171,800/171,1)$.
The identity `leakDrift` gives

$$
 f(m)=-\frac{800}{171}(m-1/20)(m-1/4)(m-7/10).
$$

With $u=\sqrt{h/J}$ an antiderivative of the integrand in (6.2) is
$$
 -(1-x)\ln(1-x)-x\ln x+x\ln((h+Jx^2)/\mu)-2x+2u\arctan(x/u).
$$
Its difference between $1/4$ and $7/10$ agrees with quadrature,
$\Delta\Phi=0.0584209422257$. The discrete column uses
$\Phi_N(N/4)-\Phi_N(s)$.

| $N$ | Start $s$ | Target $a$ | Discrete barrier | $\ln T_s$ | $(\ln T_s)/N$ |
|---:|---:|---:|---:|---:|---:|
| 20 | 14 | 1 | 0.017809338 | 3.10049766 | 0.155024883 |
| 100 | 70 | 5 | 0.051094318 | 7.80824963 | 0.078082496 |
| 400 | 280 | 20 | 0.056621199 | 25.2906090 | 0.063226522 |
| 1,600 | 1,120 | 80 | 0.057972945 | 95.3883356 | 0.059617710 |
| 20,000 | 14,000 | 1,000 | 0.058385150 | 1170.331607 | 0.058516580 |

At 20,000 cells the log time exceeds the float64 exponential limit
of about 709.78. The recursion uses `logaddexp` for both the backward
step and the sum of differences. At $N=15$ the tests solve the killed
generator equations independently for three leak values, including zero.
The sweep illustrates the limit. It gives no general monotonicity claim.

## [Falsified Hypothesis / Counterexample] 6B. Slow negative feedback guarantees healing

In `feedback_trajectory` a growing active fraction recruits an inhibitor
$w$, which in turn suppresses activation. For positive gain the two
couplings have opposite signs below the cap. Take $0\le b\le9$ and
$\tau>0$ in

$$
 \dot m=f(m)-\min(w,h+9m),\qquad \tau\dot w=bm-w .
 \tag{6.3}
$$

This is a deterministic extension of the fraction equation. The cap
keeps removal compatible with $m\ge0$. After the same kick $(3/10,0)$
at $(h,J,\mu,\tau)=(0,8,1,32)$, gain $4$ produces a pulse and recovery,
whereas gain $1/2$ retains a scar. Under sustained drive even a unique
equilibrium can give way to recurrent flares. The proofs distinguish
loss of the high equilibrium from loss of its stability.

### [Exact Theorem / Analytical Proof] Invariance and local tests

The vector field is locally Lipschitz, including the switching line.
On $m=0,1$ the normal components $\dot m$ are respectively
$h-\min(w,h)\ge0$ and $-\mu-\min(w,h+9)\le0$ for $w\ge0$.
On $w=0,b$, $\tau\dot w$ equals $bm\ge0$ and $b(m-1)\le0$.
These inward or tangent signs (`faces`) give positive invariance of
$[0,1]\times[0,b]$. For instance the squared distance to this rectangle
has derivative bounded above by a constant times itself by projection
and local Lipschitz continuity. Grönwall then precludes exit. The same
argument works with upper edge $\max(b,w(0))$, so (6.3) has global
solutions for all physical initial states.

Below the cap the nullclines are $w=f(m)$ and $w=bm$. On the slow
nullcline $bm\le h+9m$, so **all** fixed points satisfy exactly

$$
 w=bm,\qquad (1-m)(h+Jm^2)-(\mu+b)m=0.
$$

In the strict uncapped region write $a=f'(m)=Jm(2-3m)-\mu-h$,
$r=1/\tau$. The Jacobian, trace and determinant are

$$
 \begin{pmatrix}a&-1\\br&-r\end{pmatrix},\qquad a-r,\qquad (b-a)r .
$$

The characteristic polynomial is $(z-a)(z+r)+br$. Both roots have
negative real parts exactly when $a<r$ and $a<b$. The certificates
`uncapped`, `nullclines`, `characteristic` and `hurwitz` separate the
equilibrium equation from this smooth stability test. At a kink such as
the healed origin at $h=0$ we use direct inequalities.

### [Exact Theorem / Analytical Proof] A pulse that must return

Set $h=0,J=8,\mu=1,b=4$. The loss coefficient in the equilibrium
equation is now $5$ and $8<4\cdot5$. Only $(0,0)$ remains
(`strongFixed`). On $0\le m\le1/7$,

$$
 \dot m\le m[8m(1-m)-1]\le-m/49 .
$$

This healing strip is positively invariant (`healing`). It includes the
small kick $m(0)=0.12$. There $m\to0$ and the exponentially weighted
average solving the $w$ equation also tends to zero.

**Rise at $\tau=32$.** From $(3/10,0)$ consider the wedge

$$
 3/10\le m\le3/5,\qquad 0\le w\le7m/20 .
$$

Here $8m(1-m)\ge 42/25$ and the cap is inactive, so
$\dot m\ge33m/100$. At the sloping face,

$$
 \dot w=\frac{73}{640}m<\frac7{20}\frac{33}{100}m
 \le\frac7{20}\dot m .
$$

The bottom and left faces point inward. Thus the wedge is positively
invariant **up to hitting** $m=3/5$ (`pulseRise`, `pulseFace`). The right
face is an exit, reached within $(100/33)\ln 2$ time units. This gives
a finite excursion before any appeal to integration.

**Return for any $\tau>0$.** First $f(m)\le14/25$. For $m\le2/5$
use $f(m)\le m$ on the physical interval. For $m\ge2/5$ expand
$f(m)=69/125-(m-3/5)/25-8(m+1/5)(m-3/5)^2$
and use $-(m-3/5)/25\le1/125$. While $m\ge1/7$,

$$
 \begin{aligned}
 w\le17/30&\ \Longrightarrow\ \tau\dot w\ge4/7-17/30=1/210,\\
 w\ge17/30&\ \Longrightarrow\ \dot m\le14/25-17/30=-1/150 .
 \end{aligned}
$$

The second inequality uses $9m\ge9/7$. Either $m$ reaches the healing
strip first or $w$ reaches the threshold in finite time and cannot cross
back down while $m\ge1/7$. Then $m$ must reach the strip. This proves
global return (`activationBound`, `returnSigns`). At any stationary
point of $m(t)>0$, removal equals $f(m)\le m<9m$, so
$w=f(m)<4m$ and $\ddot m=-\dot w<0$. Thus the excited trajectory has
exactly one maximum. On the return side $w\ge4m$ is itself positively
invariant since at equality $\dot w=0$ and $\dot m\le-3m$.
At $\tau=32$ the pulse enters this wedge. Eventually $m\le1/16$ and
$\dot m\le-m/2$ whereas $\dot w\ge-w/32$ and $w$ is positive.

### [Exact Theorem / Analytical Proof] A scar at weak gain

Change only $b$ to $1/2$. Now $w=m/2$ and the equilibria have
$m=0,1/4,3/4$ (`weakFixed`). The same healing strip attracts to zero.
At $1/4$ the slope is $3/2>b$, giving a saddle. At $3/4$ it is $-5/2$,
giving a sink for every $\tau>0$ (`weakSigns`). Hence the system is
bistable.

We can also locate the specified kick in the scar basin. At $\tau=32$
extend the rising wedge to $m=13/20$. The same bound on $8m(1-m)$
holds and the inhibitor rises more slowly on the slope. The trajectory
therefore reaches $13/20$. The rectangle $[13/20,1]\times[0,1/2]$ is
invariant since $f(13/20)=533/1000>1/2$. It is uncapped, and
$f'(m)\le-37/50$ there. Put $u=m-3/4$, $v=w-3/8$. Then

$$
 \frac{d}{dt}\left(\frac{u^2}{2}+\tau v^2\right)
 =u[f(m)-f(3/4)]-2v^2\le-\frac{37}{50}u^2-2v^2 .
$$

This proves exponential convergence to the high equilibrium for this
initial condition. The two stable states concern the deterministic
feedback model. Equation (6.1) concerns a separate stochastic chain.

### [Exact Theorem / Analytical Proof] Driven flares and a supercritical Hopf bifurcation

Take $(h,J,\mu,b)=(6/5,27,33/5,9/5)$ and again $r=1/\tau$.
On $\mathcal R=[0,2/3]\times[0,6/5]$ the formula for removal is $w$
throughout. The fast nullcline has $f(0)=6/5$, $f(2/3)=0$, and
$b(2/3)=6/5$. The field points inward or is tangent on all four faces,
so $\mathcal R$ is positively invariant (`drivenFaces`).
In fact every physical solution enters $\mathcal R$ in finite time.
While $m\ge2/3$, $f(m)\le0$ by its negative slope there and
$\dot w\ge r(6/5-w)$. If this persists, $w$ reaches at least $3/5$
and forces $m$ down. Once $m\le2/3$ it stays so. While $w\ge6/5$
and $1/3\le m\le2/3$, $f(m)\le1$ by the expansion below and removal
is at least $6/5$. Thus either $w$ crosses its upper edge or $m$
falls to $1/3$. In the latter case $m$ stays below that level and
$\dot w\le-3r/5$ until entry.

With $x=m-1/3$ the expansion and fixed-point condition are

$$
 f(m)=3/5+6x/5-27x^3,\quad f'(m)=6/5-81x^2,\quad
 f(m)-bm=-x(3/5+27x^2).
$$

So the unique equilibrium is $(1/3,3/5)$ (`centered`, `drivenFixed`).
The determinant is $3r/5>0$, the trace $6/5-r$. At $\tau_c=5/6$ the
linear angular frequency is $\omega_0=\sqrt{18/25}$ and the derivative
of the real part of the conjugate eigenvalues with respect to $\tau$
is $1/(2\tau_c^2)>0$ (`hopfSigns`, `hopfFrequency`). The crossing alone
does not determine the type of bifurcation.

**Energy.** On $\mathcal R$ write $v=\dot x=f(m)-w$ and differentiate.
Eliminating $w$ yields the Liénard equation and energy identity

$$
 \begin{aligned}
 \ddot x+F'(x)\dot x+g(x)&=0,\\
 F(x)&=x(r-6/5+27x^2),\qquad g(x)=rx(3/5+27x^2),\\
 \mathcal E(x,v)&=v^2/2+r(3x^2/10+27x^4/4),\\
 \dot{\mathcal E}&=-(r-6/5+81x^2)v^2 .
 \end{aligned}
$$

For $\tau\le5/6$ this derivative is nonpositive globally for the smooth
polynomial equation (`lienard`, `energySign`). Energy sublevels are
compact. A trajectory staying in the zero-derivative set must have
$v=0$ throughout, since even at equality $x=0$ with $v\ne0$ leaves
that set immediately. Then $g(x)=0$ forces $x=0$. By the invariance
principle every solution converges to the equilibrium. For the capped
model this energy argument applies from entry into $\mathcal R$, giving
global attraction also at the threshold.

**Periodic orbit.** If $\tau>5/6$, put $\delta=6/5-r>0$.
The damping is even, $g$ is odd and positive for $x>0$, and its
primitive from zero is unbounded above in both directions. The odd
damping primitive $F$ has just one positive zero
$a=\sqrt{\delta/27}$. It is negative on $(0,a)$ and strictly increasing
to infinity on $[a,\infty)$ (`lienardSymmetry`, `lienardSigns`).
These are the classical Liénard conditions for a unique stable limit
cycle of the smooth equation. To locate it in the physical domain, take
any trajectory in $\mathcal R$ other than the fixed point. The unique
equilibrium is a hyperbolic source, so it has a neighborhood that the
trajectory eventually leaves and cannot reenter (use a local Lyapunov
ellipsoid for reversed time). Its compact limit set therefore contains
no equilibrium. By Poincaré–Bendixson it is a periodic orbit, necessarily
the unique Liénard cycle. Together with finite entry this proves
attraction from every physical nonequilibrium initial condition.

**Direction and amplitude.** To check supercriticality independently,
set $x=\sqrt\delta\,u$ for $\delta>0$. Divide the energy by $\delta$
to get $e=u'^2/2+r(3u^2/10+27\delta u^4/4)$,
$e'=\delta(1-81u^2)u'^2$. The scaled equation is smooth through
$\delta=0$. Starting at $(u,u')=(A,0)$, $A>0$, the unperturbed orbit
is $A\cos(\omega_0 t)$. Its return to a positive maximum is transverse
to $u'=0$. Smooth dependence of that return gives, locally uniformly
in $A$ near $2/9$,

$$
 \frac{\Delta e}{\delta}
 =\int_0^{2\pi/\omega_0}
  (1-81A^2\cos^2(\omega_0 t))A^2\omega_0^2\sin^2(\omega_0 t)\,dt
   +O(\delta)
 =\pi\omega_0 A^2(1-81A^2/4)+O(\delta).
$$

The divided displacement extends smoothly by this integral at zero.
It has a simple downward zero at $A=2/9$. Since $e(A,0)$ increases
with $A$, the implicit function theorem gives a stable fixed point
of the return map (derivative $1-c\delta+O(\delta^2)$ for some $c>0$).
Thus the attracting oscillation is born on the unstable side with
maximum displacement $(2/9)\sqrt\delta+O(\delta^{3/2})$ and period
tending to $2\pi/\omega_0$. Odd symmetry and uniqueness center the
cycle at $x=0$, giving full-period mean $m=1/3$.

## [Numerical / Stochastic Observation] 6B. Time traces

`feedback_trajectory` uses DOP853 with relative tolerance $10^{-10}$ and
absolute tolerance $10^{-12}$. For $h=0$ it integrates $\ln m$ if
$m(0)>0$ and returns $m=0$, $w=w(0)e^{-t/\tau}$ for $m(0)=0$.
The pulse and scar start at $(0.3,0)$ and the two driven runs at
$(0.4,0.6)$. The report samples $0\le t\le180$ every 0.1 and computes
late means and peak-to-peak ranges on $130\le t\le180$.

| Run | $b$ | $\tau$ | Peak $m$ | Peak time | Late mean $m$ | Late range $m$ | $w(180)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pulse | 4 | 32 | 0.821912 | 1.9 | 0 | 0 | 0.00343433 |
| Scar | 1/2 | 32 | 0.848764 | 2.2 | 0.750567 | 0.00106097 | 0.374526 |
| Damped | 9/5 | 2/3 | 0.420812 | 0.6 | 0.333333 | 5.427e−10 | 0.600000 |
| Flare | 9/5 | 1 | 0.431805 | 0.8 | 0.333154 | 0.196743 | 0.643477 |

The pulse zeros are floating-point underflow. Here $\dot m\ge-10m$
so a positive fraction stays positive at finite time. The damped range
is at numerical tolerance. The flare's sampled upward crossings of
$1/3$ give a mean period of 7.06667. The late window contains a
noninteger number of periods. Tests also start at $m=0.334$ and $0.6$
with $w=0.6$ on opposite sides of the attracting cycle and check two
successive late windows. Figure 5 shows the pulse, scar and flare.

## [Falsified Hypothesis / Counterexample] 6C. A sharp local shock pins a boundary

On a chain of $N$ sites write $\eta_i\in\{0,1\}$ for occupancy, indexed
from the left. The rules below distinguish left from right and recognize
the ends. They receive no site number or target coordinate. Local order in
a snapshot can coexist with a boundary that wanders over the whole chain.
We first solve a reflecting wall exactly, then derive the finite open
exclusion profile from its own stationary weights.

### [Exact Theorem / Analytical Proof] A reflecting domain wall

In `wall_law` a configuration consists of $W$ zeros followed by $N-W$
ones, $W\in\{0,\ldots,N\}$. The wall jumps in continuous time at rate one
to each available neighbor. The endpoints each have one clock. Symmetry
of rates gives detailed balance with mass $1/(N+1)$, unique by
connectivity. Summing $j$ and $j^2$ from zero to $N$ gives

$$
 \mathbb E W=N/2,\quad \mathbb E W^2=N(2N+1)/6,\quad
 \operatorname{Var}(W)=\frac{N(N+2)}{12},\qquad
 \langle\eta_i\rangle=\Pr(W<i)=\frac{i}{N+1}.
$$

`shockStationary` and `shockVariance` include both endpoints. Thus a
perfectly sharp step has a linear time average by finite-chain ergodicity,
and the variance of $W/N$ tends to $1/12$. Sampling only the jump epochs
would change the endpoint weights.

### [Exact Theorem / Analytical Proof] Open exclusion at coexistence

In the totally asymmetric simple exclusion process (TASEP) let $10\to01$
at rate one. If vacant, site 1 receives a particle at rate $\alpha$.
If occupied, site $N$ loses one at rate $\beta$. Set
$0<\alpha=\beta<1/2$ and $a=1/\alpha$. The process is irreducible.
One can drain it from the right, then inject and place the desired
particles from rightmost to leftmost. The open chain fluctuates in
particle count and its microscopic configurations need not be steps.

**Stationary weights.** Use the matrix ansatz of Derrida, Evans, Hakim
and Pasquier [39] in the [audit](PRIOR_WORK_AUDIT.md). Represent a one
by $D$, a zero by $E$, and impose $DE=D+E=C$. Reduce each word by this
rule and evaluate the remaining $E^jD^k$ by the linear functional
$\mathcal L_{a,b}(E^jD^k)=a^j b^k$. Reduction terminates since lengths
decrease. Two occurrences of $DE$ cannot overlap, so disjoint reductions
commute and the evaluation is well-defined. Take $b=a$ for equal rates.
The empty word has weight one and all configuration weights are positive.

For a candidate word the bulk gain minus loss on neighboring symbols
$X,Y$ replaces $XY$ by $\widehat X Y-X\widehat Y$, where
$\widehat E=1$ and $\widehat D=-1$. Indeed this gives $C$ on $ED$,
$-C$ on $DE$ and zero on equal pairs. The sum telescopes to the two
end terms. Left entry cancels the first by
$\alpha\mathcal L_{a,a}(EU)=\mathcal L_{a,a}(U)$, and right exit
cancels the last by $\beta\mathcal L_{a,a}(UD)=\mathcal L_{a,a}(U)$.
Thus the normalized weights solve the finite stationary equations.

**Catalan coefficients.** Write $Z_n(a,b)=\mathcal L_{a,b}(C^n)$ and
$Z_n=Z_n(a,a)$. Let $x=x(z)$ be the formal series with $x(0)=0$,
$x(1-x)=z$. By the quadratic formula,
$x=\sum_{j\ge0}\binom{2j}{j}z^{j+1}/(j+1)$. Factoring

$$
 (1-xD)(1-xE)=1-zC
$$

and inverting in reverse order puts every term in normal form. Hence

$$
 \sum_{n\ge0} Z_n(a,b)z^n=H_a H_b,\qquad H_a=(1-ax)^{-1}.
$$

For $h_j=[z^j]H_a$ this gives exactly the recursion in `tasep_density`,

$$
 h_0=1,\qquad h_{k+1}=a\sum_{j=0}^k
 \frac{\binom{2j}{j}}{j+1}h_{k-j},\qquad
 Z_N=\sum_{j=0}^N h_jh_{N-j}.
$$

The mean density is
$\rho_i=\mathcal L_{a,a}(C^{i-1}DC^{N-i})/Z_N$. In particular
$1-\rho_1=a Z_{N-1}/Z_N$. To take a difference set $K=CD-DC=ED-DE$.
Direct multiplication gives $DK=KE=K$. For words $U,V$ in normal
form and hence by linearity for all words,

$$
 \mathcal L_{a,a}(UKV)=
 \mathcal L_{a,1}(U)\,(a^2-2a)\,\mathcal L_{1,a}(V).
$$

Since $H_aH_1=(H_a-1)/(az)$ we have $Z_{i-1}(a,1)=h_i/a$. Inserting
$K$ between $C^{i-1}$ and $C^{N-i-1}$ proves

$$
 \rho_1=1-a\frac{Z_{N-1}}{Z_N},\qquad
 \rho_{i+1}-\rho_i=(1-2\alpha)\frac{h_i h_{N-i}}{Z_N}
 \quad(1\le i<N).
 \tag{6.4}
$$

For instance at $\alpha=1/4,N=4$ the exact vector is
$(107,133,158,184)/291$. The first two increments differ. Replacing
the microscopic law by the reflecting walk would miss these finite-size
corrections.

**Macroscopic ramp.** Put $u=\alpha(1-\alpha)<1/4$ and
$A=(1-2\alpha)/(1-\alpha)$. In $|z|<1/4$ the only singularity of $H_a$
is at $x=\alpha$, a simple pole at $z=u$. Using $x'(u)=1/(1-2\alpha)$
shows that $H_a-A/(1-z/u)$ is analytic throughout that disk. Thus
$u^n h_n=A+O(\theta^n)$ for any fixed $4u<\theta<1$ by the coefficient
bound on $|z|=u/\theta$. In particular $u^N Z_N=(N+1)A^2+O(1)$.
Summing the products in (6.4) through $i-1$ gives
$(i-1)A^2+O(1)$ after the same scaling, uniformly in $i$ by geometric
summation. Since $\rho_1=\alpha+O(1/N)$, this proves

$$
 \rho_i=\alpha+(1-2\alpha)\frac{i}{N+1}+O_\alpha(1/N).
$$

**What a snapshot shows.** The domain-wall interpretation of the
coexistence line is discussed in [40]. A mean profile alone would
not establish the presence of a shock. Here one can see the random
position directly in the matrix weights. Put $U=D-1$, $V=E-1$,
so $UV=1$. Expand every particle as $1+U$ and every hole as $1+V$.
Each term defines a path from $S_0=0$ with increments $+1,-1,0$
for $U,V,1$ respectively, retaining the particle or hole label on
each flat step. Cancel adjacent $UV$ after removing identities. The
remaining word is $V^{-\min S}U^{S_N-\min S}$, since each new running
minimum contributes one unmatched down step. Its weight under
$\mathcal L_{a,a}$ is $c^{S_N-2\min S}$, $c=a-1>1$.

Split at the **first** minimum $k$. The weight factors as
$c^{-S_k}c^{S_N-S_k}$. Read the prefix backward with step signs reversed
and the suffix forward. Each segment then has independent step weights
$c,1,1,c^{-1}$ for up, the two flats and down, with common normalizer
$L=c+2+c^{-1}$ per site, conditioned to stay strictly positive after
the start on the prefix and nonnegative on the suffix. Consequently

$$
 \Pr(k=j)\ \propto\ L^N P_{>}(j)P_{\ge}(N-j),
$$

where $P_{>},P_{\ge}$ are the two survival probabilities of the
normalized walk. Both decrease to positive constants. From height one
the chance of ever hitting zero is $c^{-2}$, obtained by solving the
two-boundary hitting equation with geometric ratio $c^{-2}$ and sending
the upper boundary to infinity. An initial up step therefore suffices
with a positive survival probability. In fact the two infinite-horizon
survival probabilities are $(c/L)(1-c^{-2})$ and $1-c^{-2}$.
Their product is $A^2$ and $L=1/u$, in agreement with the asymptotic
normalization above. Away from either end the product tends to the
same constant, so $k/N$ converges in law to a uniform position on
$[0,1]$ by Riemann summation.

Before conditioning the original particle labels are independent with
means $(1+c^{-1})/L=\alpha$ on the left and $(1+c)/L=1-\alpha$ on
the right. Conditioning costs at most a constant factor in any probability
bound, uniformly in $k,N$. For instance the maximal inequality for
centered independent partial sums gives probability $O(1/(\epsilon^2N))$
of a discrepancy larger than $\epsilon N$ on either segment. Thus on
the macroscopic scale the integrated density concentrates around that
of a step at $k/N$. The stationary sample has two bulk densities with
a delocalized interface. The finite-time jump law of this auxiliary
position has not been identified with a reflecting walk. Ergodicity
at fixed $N$ gives (6.4) as the long-time mean.

## [Exact Theorem / Analytical Proof] 6C. Conservation and biased exchange pin a boundary

Close the ends and conserve $M$ particles with $z=N-M$ holes. At each
bond exchange $10\to01$ at rate $p>0$ and $01\to10$ at rate $q=rp$,
$0<r\le1$. Here $r$ denotes the rate ratio. The packed word is
$0^z1^M$. If $i_1<\cdots<i_M$ are the occupied sites of a word $w$,
particle $j$ has $z+j-i_j$ holes to its right. Therefore

$$
 E(w)=\#\{(i,k):i<k,\ \eta_i=1,\ \eta_k=0\}
 =\sum_{j=1}^M(z+j-i_j)
 =\sum_{i=1}^N i\eta_i^{\rm packed}-\sum_{i=1}^N i\eta_i .
$$

The index origin cancels (`inversionIdentity`). The row lengths
$z+j-i_j$ form a nonincreasing sequence between zero and $z$.
Conversely any such sequence reconstructs the positions. The resulting
Young diagram in the $M\times z$ rectangle has area $E$ (`youngArea`).

A rightward swap lowers $E$ by one, independent of every other site.
Consequently for every prefix $u$ and suffix $v$,

$$
 r^{E(u10v)}p=r^{E(u01v)}q .
$$

This is `localInversion` and `localBalance`. Sorting reaches the packed
word and every swap has a reverse. Hence the chain is irreducible in
each sector, including a singleton at $M=0$ or $N$. Its unique stationary
law is reversible with $\pi_r(w)=r^{E(w)}/Z_{z,M}(r)$. The index sum
describes the resulting law. No index enters a jump rate.

### Exact partition function, moments and site means

Sum over each word once (`wordsMem`, `wordsNodup`). The first bit
adds zero or $z$ inversions and the last bit adds zero or $M$.
Thus for positive $z,M$, suppressing the argument $r$,

$$
 Z_{z,M}=Z_{z-1,M}+r^z Z_{z,M-1}
        =Z_{z,M-1}+r^M Z_{z-1,M},\qquad Z_{0,M}=Z_{z,0}=1.
$$

For $0<r<1$ let $P_n(r)=\prod_{j=1}^n(1-r^j)$, $P_0=1$.
Induction using $(1-r^z)+r^z(1-r^M)=1-r^{z+M}$ gives the Gaussian
$q$-binomial at parameter $r$,

$$
 Z_{z,M}(r)=\binom{N}{M}_r
 =\frac{P_{z+M}(r)}{P_z(r)P_M(r)}
 =\prod_{j=1}^M\frac{1-r^{z+j}}{1-r^j}.
 \tag{6.5}
$$

`qBinomialRecursion` splits on the first bit, `partitionEdges` gives the
boundary values and `qBinomialProduct` proves the cleared product.
`exchange_law` uses the last bit with rational arithmetic. Alongside
the mass it keeps sums weighted by $E$ and $E^2$. Appending a zero
to a word with $M$ ones changes a triple $(A,B,C)$ of sums to
$r^M(A,B+MA,C+2MB+M^2A)$. Appending a one leaves the triple unchanged.

To mark a particle at site $\ell$, split before it with $i$ holes
and $j$ particles in the prefix. Each of these $j+1$ particles,
including the marked one, precedes all $z-i$ remaining holes. Hence

$$
 \langle\eta_\ell\rangle=\frac1{Z_{z,M}}
 \sum_{\substack{i+j=\ell-1\\0\le i\le z,\ 0\le j<M}}
 Z_{i,j}\,r^{(j+1)(z-i)}Z_{z-i,M-j-1}.
$$

The densities sum to $M$. They increase with position for $0<r<1$
and $0<M<N$ since the increment across a bond is
$\Pr(01)-\Pr(10)=(1-r)\Pr(01)>0$.

### Bounds independent of both sector sizes

**Finite certificate.** Fix $0<r<s<1$. The packed word and (6.5) give
$1\le Z_{z,M}(s)\le1/P_z(s)$ (`partitionBounds`). Choose $k$ using
only $s$ such that $2s^{k+1}\le1-s$ (`eulerCutoff`).
For $z>k$ the elementary product bound gives

$$
 \frac{P_z(s)}{P_k(s)}\ge1-\sum_{j=k+1}^z s^j\ge1/2 .
$$

For $z\le k$ monotonicity suffices. Thus $Z_{z,M}(s)\le K_s=2/P_k(s)$
by `eulerLower` and `uniformPartition`. Set $t=r/s$. Comparing each
weight $r^E=t^E s^E$ and using $Z_{z,M}(r)\ge1$ gives for integer $b\ge0$

$$
 \Pr_r(E\ge b)\le K_s t^b,\qquad
 \mathbb E_r E^2\le \frac{2K_s}{(1-t)^2}.
$$

For the second inequality, $n^2 t^n\le2/(1-t)^2$ follows, for example,
from $n^2\le2\binom{n+1}{2}$ and
$\binom{n+1}{2}t^n\le\sum_{j=1}^n j t^j\le t/(1-t)^2$.
These are the two normalized estimates in `uniformEnergyBounds`.
They also bound the mean by Cauchy–Schwarz and variance by the
second moment, without any infinite product in the Lean certificate.

**Explicit bounds used in the report.** The series for the logarithm
gives for every $0<s<1$

$$
 \ln Z_{z,M}(s)\le\sum_{j\ge1}-\ln(1-s^j)
 \le\sum_{j\ge1}\frac{s^j}{1-s}=\frac{s}{(1-s)^2}.
$$

Take $s=\sqrt r$ for the tail. For moments apply $r\,d/dr$ once and
twice to $\ln Z_{z,M}(r)$, which generates the mean and variance of
$E$ by differentiating the finite partition sum. The denominator
factors of (6.5) contribute $j r^j/(1-r^j)$ and
$j^2r^j/(1-r^j)^2$. The numerator factors subtract the same terms
at $z+j$. Dropping the subtractions, bounding denominators by powers
of $1-r$ and summing differentiated geometric series proves the
bounds in `exchange_bounds`,

$$
 \begin{aligned}
 1\le Z_{z,M}(r)&\le\exp\!\left(\frac{r}{(1-r)^2}\right),\\
 \Pr_r(E\ge b)&\le\min\!\left(1,\ r^{b/2}
       \exp\!\left(\frac{\sqrt r}{(1-\sqrt r)^2}\right)\right),\\
 \mathbb E_r E&\le\frac{r}{(1-r)^3},\qquad
 \operatorname{Var}_r(E)\le\frac{r(1+r)}{(1-r)^5}.
 \end{aligned}
$$

The constants can deteriorate as $r\uparrow1$. At $r=1$ the law is
uniform on the $\binom NM$ words and each site has mean $M/N$.
For $N>1$ two distinct occupancies have covariance
$-M z/[N^2(N-1)]$ by conditioning on the first site. Summing the
occupied indices with these covariances, or sampling $M$ distinct
indices from $1,\ldots,N$ without replacement, gives

$$
 \mathbb E_1 E=Mz/2,\qquad \operatorname{Var}_1(E)=Mz(N+1)/12 .
$$

Indeed the population variance of the indices is $(N^2-1)/12$ and
the sum has variance $M(N-M)/(N-1)$ times that value. The same final
formulas hold for the singleton sectors at $N=1$.

### From inversions to width and recovery

A particle at $i\le z$ has at least $z-i+1$ holes to its right. A hole
at $i>z$ has at least $i-z$ particles to its left. Let $B$ be the
maximum of these distances over misplaced sites, zero for the packed
word. Then $B\le E$ and all errors lie within a strip of at most $2B$
sites around the cut. For fixed $0<r<1$ the width has a uniform
exponential tail, bounded mean and bounded second moment. Its mean
divided by $N$ is $O(1/N)$, and the normalized width tends to zero in
probability. The same tail bounds the pointwise error of the mean
profile at any given distance from the cut. If $M/N\to\rho\in(0,1)$,
the macroscopic step is at $1-\rho$.

After any finite rearrangement preserving $M$, irreducibility and
finite-state continuous-time convergence restore this same stationary
profile. This is the sense in which the boundary self-heals. It does
not imply a size-independent recovery time. Changing the particle count
moves the cut. For $0<M<N$ even at stationarity a reverse jump can
disrupt the packed word.

## [Numerical / Stochastic Observation] 6C. Open and closed profiles

At $\alpha=\beta=1/4$, $N=64$, (6.4) gives endpoints 0.261278195489 and
0.738721804511, with central sites 0.496240598469 and 0.503759401531.
The maximum deviation from $1/4+i/(2\cdot65)$ is about 0.00462932.
The tests solve the full open stationary equations for $N=1,\ldots,6$.
For the closed chains `boundary_experiment` takes $M=N/2$ and compares
biased exchange at $r=1/4$ with the unbiased law.
The wall variance column refers to the separate reflecting walk.

| $N$ | $\operatorname{Var}(W)$ | $Z_{z,M}(1/4)$ | Mean $E$ | Variance of $E$ | Mean at $r=1$ | Variance at $r=1$ |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 6.66667 | 1.448582285 | 0.523069857 | 0.899781911 | 8 | 12 |
| 16 | 24 | 1.452338869 | 0.536826650 | 0.973782305 | 32 | 90.6667 |
| 32 | 90.6667 | 1.452353642 | 0.536921589 | 0.974672901 | 128 | 704 |
| 64 | 352 | 1.452353642 | 0.536921592 | 0.974672948 | 512 | 5546.67 |

At $r=1/4$ the size-independent bounds are $16/27$ for the mean, $320/243$ for
the variance and $e^2/256=0.0288635\ldots$ for $\Pr(E\ge8)$.
At $N=64$ the biased central occupancies are 0.234618187882 and
0.765381812118. Values printed as one near the right end are rounded.
Unbiased exchange gives a flat $1/2$.

The circles in Figure 5 use `simulate_exchange` from the packed word
at $N=16,M=8,p=1,q=1/4$. Each Gillespie step samples an exponential
holding time at the total available rate and picks the next bond
proportionally to its rate. Weighting by the overlap of each sojourn
with the observation interval gives time averages. On two sites at
one particle the event sequence simply alternates, so counting events
would give a false mean of $1/2$ for any bias.

After a burn-in of 256, the run of duration 80,000 with seed 613 gives
mean 0.519259561 and variance 0.935831724. The largest site error
against the exact **16-site** law is 0.00275350. The continuous curves
compare the **64-site** profiles. The [tests](../tests/test_emergence.py)
also enumerate every word up to seven sites and check detailed balance,
partition weights, both moments and every occupancy. The stochastic
check tests the sampling procedure. The size-uniform bounds follow
from the finite sums above.
