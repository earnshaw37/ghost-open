# 1. Adaptation, dissipation and the sensitivity integral

## [Falsified Hypothesis / Counterexample] 1A. Driving can pay off the sensitivity integral

A driven loop can suppress low-frequency disturbances and still have exactly the
same log-area budget as an equilibrium loop. In the two-coordinate example
below, the driven loop spends $200\,k_B$ per unit time in the steady state.
Its zero-frequency sensitivity is $1/101$ and its maximum sensitivity squared
is $26$. Both it and the passive loop have zero signed log area.

## [Exact Theorem / Analytical Proof] 1A. The area is fixed by open-loop poles

Consider scalar, continuous-time, real-rational, causal negative feedback.
Write the reduced loop as $L=N/D$ with $D$ monic, $N,D$ coprime, and
$\deg D-\deg N\ge2$. Require internal stability, no hidden unstable
cancellations, and all roots of $D+N$ strictly in the left half-plane.
Define $S=1/(1+L)$. Then, counting multiplicity,

$$
\int_0^\infty \log |S(i\omega)|\,d\omega
=\pi\sum_{D(p)=0,\ \Re p>0} \Re p .
$$

The logarithm is natural and frequency is angular. Open-loop imaginary-axis
poles produce integrable logarithmic singularities. Causality alone would
leave the analytic and high-frequency assumptions unspecified.

**Proof.** Each root $z=\alpha+i\eta$ contributes
$\tfrac12\log((\omega-\eta)^2+\alpha^2)$ to a log magnitude. Over $[-R,R]$
its integral is $2R(\log R-1)+\pi|\alpha|+o(1)$. This follows by evaluating
$u\log(u^2+\alpha^2)/2-u+|\alpha|\arctan(u/|\alpha|)$ at the shifted
endpoints and taking the continuous limit at $\alpha=0$. For $S=D/(D+N)$
the divergent terms cancel pairwise. Real coefficients give an even
integrand. The half-line integral is therefore $\pi/2$ times the difference
between the sums of absolute real parts for the roots of $D$ and $D+N$.
Both polynomials have the same two leading coefficients, hence the same
sum of roots. All closed-loop real parts are negative. Substitution gives
the claimed formula. The tail is $O(\omega^{-2})$. No thermodynamic
quantity enters this proof.

The same area holds if $S$ is analytic on the closed right half-plane
with finitely many zeros, no poles there and $S(s)=1+O(|s|^{-2})$
uniformly there at infinity. For each interior zero $p$, multiply $S$ by
$(s+\bar p)/(s-p)$, removing that zero without changing boundary magnitudes.
The result has a holomorphic log in the open half-plane. Choose the branch
vanishing at infinity. Its expansion is $2\sum_p\Re(p)/s+O(|s|^{-2})$.
Integrate this log up the imaginary axis and clockwise around the right
semicircle. Small indentations at boundary zeros contribute
$O(\eta|\log\eta|)$ for radius $\eta$. The large arc contributes
$-2\pi i\sum_p\Re(p)$ in the limit. Taking the imaginary part of the contour
identity and using real-system symmetry gives the same half-line formula.
For $S=(1+L)^{-1}$ these zeros are the poles of the reduced meromorphic loop.

Two checks isolate the hypotheses. For $L=4/[(s-1)(s+2)]$ the closed
polynomial is $s^2+s+2$ and the integral is $\pi$. For relative degree one,
$L=2/(s+1)$ gives $S=(s+1)/(s+3)$ and an integral of $-\pi$.
The proof makes no assertion about nonlinear large-signal responses,
adaptively varying transfer functions, arbitrary delays or spectra of
individual internal noise sources.

## [Exact Theorem / Analytical Proof] A passive and a driven biochemical feedback model

Use a linear fluctuation model of receptor and controller concentrations
$r,m$. Both coordinates are even under time reversal. Independent white
noises have variance rate $2$ in the chosen units. The applied perturbation
$f$ enters the receptor drift.

$$
d\binom{r}{m}=
\left[-B\binom{r}{m}+\binom{f}{0}\right]dt+\sqrt2\,dW,\qquad
B=\begin{pmatrix}a&b\\-c&d\end{pmatrix}.
$$

Set $a>0$, $d\ge0$, $g=bc$, $T=a+d$, $\Delta=ad+g>0$.
These imply closed-loop stability. Breaking the feedback path gives
the receptor reference $P(s)=1/(s+a)$. The return ratio and sensitivity are

$$
L(s)=\frac{g}{(s+a)(s+d)},\qquad
S(s)=\frac{(s+a)(s+d)}{s^2+Ts+\Delta},\qquad
\frac{r(s)}{f(s)}=P(s)S(s).
$$

The open-loop poles are nonpositive, so the log integral vanishes for
every admissible $g$. With $d=0$, $g>0$ the model includes an integral
controller and $S(0)=0$. With $d>0$ there is a nonzero residual $ad/\Delta$.

**Entropy production.** At zero input the stationary Gaussian covariance
satisfies $BC+CB^\top=2I$. Put $K=BC-I$, which is skew-symmetric.
Multiplying out $BCB^\top$ in two ways gives $BK+KB^\top=B-B^\top$.
In two dimensions the left side is $TK$, hence $K_{12}=(b+c)/T$.
The Fokker–Planck current per unit density at state $z$ is
$(C^{-1}-B)z=-KC^{-1}z$. In these units the steady entropy production
divided by $k_B$ equals the mean squared current velocity. Since
$\operatorname{tr} C^{-1}=T$ by the covariance equation,

$$
\sigma=\operatorname{tr}(KC^{-1}K^\top)=\frac{(b+c)^2}{T}.
$$

For $c=-b$, $B$ is symmetric positive definite and detailed balance
holds. Positive $g$ requires nonzero stationary circulation. This
entropy calculation assumes the stated diffusion matrix and even
coordinates. It does not account for unobserved chemical reactions.

**Rejection and amplification.** Put $x=\omega^2$,
$H(x)=(\Delta-x)^2+T^2 x$ and $q=ad+g/2$. Then

$$
 |S(i\omega)|^2-1=\frac{2g(x-q)}{H(x)} .
$$

For $g>0$ the rejection band $|S|<1$ ends at $\Omega=\sqrt q$.
Above it the power gain exceeds one and tends to one from above.
Differentiation gives a numerator proportional to $H(q)-(x-q)^2$,
so the maximum is at $\omega_*^2=q+\sqrt{H(q)}$.
For $g<0$ the low and high bands reverse roles. For $g=0$ the
sensitivity is identically one. For positive gain and fixed $a,d$,

$$
 \sigma=\frac{(b-c)^2+4g}{T}
 \ \ge\ \frac{4g}{T}=\frac{8(\Omega^2-ad)}{T}.
$$

Equality is attained by $b=c$. This frontier belongs to this diffusion
model and to the stated definition of bandwidth. The same $g$ can cost
arbitrarily more by making the two couplings unequal. Even the equality
case still obeys the entire Bode integral.

**Noise accounting.** With two-sided power spectra and variance
$\int_0^\infty \Phi(\omega)\,d\omega/\pi$, an independent additive
disturbance at the receptor of white intensity $2$ has excess
high-band output variance

$$
 V_{\rm hi}=\frac2\pi\int_{\Omega}^\infty
 \frac{|S(i\omega)|^2-1}{a^2+\omega^2}\,d\omega .
$$

For the two intrinsic noises together, the first row of the resolvent is
$(i\omega+d,-b)/(\Delta-\omega^2+iT\omega)$. It gives

$$
 \Phi_{rr}=\frac{2(\omega^2+d^2+b^2)}{H(\omega^2)},\qquad
 C_{rr}=\frac{dT+b(b+c)}{T\Delta}.
$$

In particular, the driven example with $a=d=1$, $b=c$ has $C=I$
for all $b$. A large spectral peak in the power ratio can coexist with
unchanged total receptor variance.
Here $\Omega^2=1+b^2/2$, $\max |S|^2=1+b^2/4$ for $b\ne0$,
and $\sigma=2b^2$. The fluctuation-response identity does fail.
At unit temperature the impulse response to $f$ and the positive-lag
autocovariance both equal $e^{-t}\cos(bt)$ by exponentiating the drift.
The negative derivative of that covariance contains an extra
$b e^{-t}\sin(bt)$. At equilibrium, in contrast, $C=B^{-1}$ and
$-\partial_t(e^{-Bt}C)=e^{-Bt}$, the impulse response.

## [Numerical / Stochastic Observation] Independent frequency and covariance checks

The implementation splits quadrature at $\Omega$ and integrates the
tail to infinity using the exact expression for $|S|^2-1$ to limit
roundoff. Both examples use $a=d=1$. The band areas integrate $\log |S|$.

| Loop $(b,c)$ | $\sigma$ | $\Omega$ | Low area | High area | $\max \lvert S\rvert^2$ | $V_{\rm hi}$ | $C_{rr}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Passive $(0.5,-0.5)$ | 0 | 0.935414 | 0.127725 | −0.127725 | 1.777778 | −0.018098 | 1.333333 |
| Driven $(10,10)$ | 200 | 7.141428 | −14.766404 | 14.766404 | 26 | 0.399001 | 1 |

For the driven example the power maximum occurs at $\sqrt{103}$.
The unstable-open-loop check gives $3.1415926536$. Tests also integrate
the intrinsic spectrum against the Lyapunov covariance and check the
current velocity directly. These are deterministic calculations.

## [Exact Theorem / Analytical Proof] 1A. A conjugate equilibrium readout cannot adapt

Let the system start from equilibrium $\pi$ and let a step of magnitude
$s$ change the energy to $H_0-sx$, with $h=\beta s$. The observables
$x,y$ themselves stay fixed. Denote their centered versions by $X,Y$.
For small fields assume invariant laws
$d\pi_h=e^{hx}d\pi/\langle e^{hx}\rangle_\pi$ and semigroups $P_t^h$.
Assume $\pi_h$ differentiable at zero with density derivative $X$ in
$L^2(\pi)$ and $P_t^h y\to P_t y$ in that space for fixed $t$.
The zero-field semigroup $P_t=P_t^0$ is strongly continuous and reversible.
These conditions cover detailed-balance jumps and reversible overdamped
dynamics with regular field dependence, including nonlinear dynamics in
arbitrary dimension. No small-noise or Gaussian assumption is needed.

Define $R_{yx}(t)=\partial_h\mathbb E_{\pi,h}y(t)|_{h=0}$.
Stationarity gives the exact identity
$\pi P_t^h y-\pi y=(\pi_h-\pi)(I-P_t^h)y$. Differentiating gives

$$
 R_{yx}(t)=\langle X,(I-P_t)Y\rangle_\pi .
$$

The response to a physical infinitesimal step is $\beta\,\delta s\,R_{yx}$.
Reversibility and the Markov contraction property give
$P_t=e^{-tA}$ for a nonnegative self-adjoint $A$. Write $E_A$ for its
spectral projections, $\mu_X(d\lambda)=\langle X,E_A(d\lambda)X\rangle$
and $Q=E_A(\{0\})$. Then

$$
 R_{xx}(t)=\int_{(0,\infty)}(1-e^{-\lambda t})\,d\mu_X(\lambda),
 \qquad R_{xx}(\infty)=\|(I-Q)X\|^2 .
$$

A nonzero self step increases strictly for $t>0$ and cannot return to
baseline. If the final response is zero the entire linear response
vanishes. The residual $R_{xx}(\infty)-R_{xx}(t)$ and the derivative
$R'_{xx}(t)$ are completely monotone on $t>0$, as seen by differentiating
the exponentials. The rising step itself is a Bernstein function.
Ergodicity reduces the plateau to $\operatorname{Var}_\pi x$.
In a disconnected system class labels can have positive variance while
remaining entirely frozen. The projection formula handles those labels.
In an ergodic Gibbs family, the finite-field steady derivative is also
$\partial_h\langle x\rangle_h=\operatorname{Var}_h x$. Monotonicity in
time above is a linear-response statement.

Steady detailed balance gives zero steady entropy production. A sudden
field switch can still dissipate during relaxation. For a reversible jump
chain at the new field, differentiating $D(p_t\Vert\pi_h)$ gives the
negative of
$\sum_{i<j}(p_i k_{ij}-p_j k_{ji})\log[(p_i k_{ij})/(p_j k_{ji})]$ by
detailed balance and conservation of probability. The integral for full
relaxation equals $D(\pi\Vert\pi_h)$ in units of $k_B$.

## [Falsified Hypothesis / Counterexample] 1B. Exact adaptation always requires steady dissipation

Take a receptor $r$ and a memory $m$, both in $\{-1,1\}$, with
$\beta H=-Jrm-hr$, $J>0$, $\tau=\tanh J$. Only the receptor sees
the field. Use single-spin flips at rates

$$
 k_r=\gamma_r[1-r\tanh(Jm+h)]/2,\qquad
 k_m=\gamma_m[1-m\tau r]/2,\qquad \gamma_r,\gamma_m>0 .
$$

Each forward/reverse ratio is the Gibbs weight ratio. The chain is
irreducible and reversible. At every fixed $h$ the conditional mean is
$\mathbb E[m\mid r]=\tau r$. Thus the output $y=r-m/\tau$ has zero
steady mean for every field, although the receptor mean is $\tanh h$.
The transient entropy produced after switching from $0$ to $h$ is
$k_B\log\cosh h$, obtained from the relative entropy above.

To compute the pulse, let $u,v$ be half the sum and half the difference
of $\tanh(h+J)$ and $\tanh(h-J)$, respectively. The two mean equations are
$\dot{\bar r}=\gamma_r(u+v\bar m-\bar r)$ and
$\dot{\bar m}=\gamma_m(\tau\bar r-\bar m)$. Their decay rates are

$$
 \lambda_\pm(h)=\frac{\gamma_r+\gamma_m
 \pm\sqrt{(\gamma_r-\gamma_m)^2+4\gamma_r\gamma_m\tau v}}{2}.
$$

Both are positive because $\tau v<1$. With zero initial means,
the initial derivative of the output is $\gamma_r u$.
Combining this with the zero final mean gives the finite-step solution

$$
 \bar y(t)=\gamma_r u\,
 \frac{e^{-\lambda_- t}-e^{-\lambda_+t}}{\lambda_+-\lambda_-}.
$$

This is nonzero at every finite positive time for $h\ne0$ and returns to
zero as $t\to\infty$. At zero field, $\sigma_r=1$,
$\sigma_y=\sqrt{1-\tau^2}/\tau$, and $\operatorname{Cov}(r,y)=0$.
Since $u'(0)=1-\tau^2$, the normalized linear response is

$$
 \frac{R_{yr}(t)}{\sigma_r\sigma_y}
 =\gamma_r\tau\sqrt{1-\tau^2}\,
 \frac{e^{-\lambda_- t}-e^{-\lambda_+ t}}{\lambda_+-\lambda_-}
 \quad\text{with rates at }h=0.
$$

The peak time is $\log(\lambda_+/\lambda_-)/(\lambda_+-\lambda_-)$.
As $\gamma_m/\gamma_r\downarrow0$ at fixed $\gamma_r$, the fast rate
approaches $\gamma_r$ and the slow rate approaches zero. The peak tends
to $\tau\sqrt{1-\tau^2}$, reaching a supremum of $1/2$ at
$\tau=1/\sqrt2$. Each member of this sequence has a positive memory rate.
Setting it to zero first freezes the memory and destroys the return.

## [Exact Theorem / Analytical Proof] 1B. Sharp equilibrium cross-response envelope

Assume both variances are finite and positive. Put
$U=X/\sigma_x$, $V=Y/\sigma_y$, $\rho=\langle U,V\rangle$ and
$F(t)=R_{yx}(t)/(\sigma_x\sigma_y)$. Since $0\le P_t\le I$ in
self-adjoint operator order, $\|I/2-P_t\|\le1/2$. Thus

$$
 \frac{\rho-1}{2}\le F(t)\le\frac{\rho+1}{2},\qquad
 |F(t)|\le \frac{1+|\rho|}{2}.
$$

In an ergodic system $F(\infty)=\rho$, so exact linear adaptation forces
$\rho=0$ and $|F(t)|\le1/2$. In dimensional units this means that
the magnitude of the **linear term** is bounded by
$\beta|\delta s|\sigma_x\sigma_y/2$. If either variance is zero,
the unnormalized response vanishes.

**Sharpness.** Let $f,g$ be independent centered unit-variance binary
spins, relaxing at rates $\lambda_f,\lambda_g$ under reversible flips.
Set $U=A f+B g$, $V=A f-B g$ with
$A=\sqrt{(1+\rho)/2}$ and $B=\sqrt{(1-\rho)/2}$. Tilt the equilibrium
by $e^{hU}$ using single-spin Gibbs rates. Then
$F=A^2(1-e^{-\lambda_f t})-B^2(1-e^{-\lambda_g t})$.
Taking $\lambda_f t\to\infty$ and $\lambda_g t\to0$ approaches the
upper endpoint. Exchanging fast and slow rates approaches the lower
endpoint. The receptor example attains the same supremum at $\rho=0$
with a single directly stimulated spin.

This bound measures a change in the mean relative to a single-time
standard deviation, per unit field standardized by the input fluctuation.
It makes no assertion about time-integrated detection or frequency-bin
SNR. Returning to baseline alone does not imply identical responses to
equal fold changes at different backgrounds.

**Nonergodicity.** If $F(\infty)=0$, the dynamic parts $(I-Q)U$ and
$(I-Q)V$ are orthogonal. Applying the centered operator bound on that
subspace gives

$$
 |F(t)|\le \tfrac12\|(I-Q)U\|\|(I-Q)V\|
 \le \tfrac12(1-|\rho|).
$$

Indeed, for $u=\|QU\|$, $v=\|QV\|$ one has
$\sqrt{(1-u^2)(1-v^2)}\le1-uv$ and $|\rho|\le uv$.
Adding a shared frozen spin with respective coefficients
$\sqrt{|\rho|}$ and $\operatorname{sgn}(\rho)\sqrt{|\rho|}$
to dynamic orthogonal unit observables scaled by $\sqrt{1-|\rho|}$
shows this refined bound is also sharp.

## [Falsified Hypothesis / Counterexample] The equilibrium response limits survive cycle driving

A six-state example keeps the geometric mean of the two rates on each
edge fixed under the input. It has a conjugate input, exact **linear**
self adaptation, and a normalized cross transient exceeding three
in magnitude at zero correlation. A separate four-state example
below makes both stationary means independent of finite steps
throughout an open field interval.

### Six states with constant symmetric rate prefactors

Let $\delta=48^{-2}$, $\mu=((1-\delta)/2,(1-\delta)/2,\delta)$,
$p+q=(1-\delta)/3$ and $p/q=7$. A three-cycle jumps clockwise
from state $i$ at rate $p/\mu_i$ and counterclockwise at $q/\mu_i$.
Take two copies at speeds $1,\epsilon=10^{-4}$ and join their first
states by a symmetric bridge of rate $\kappa=10^{-3}$. At zero field
the stationary law is $(\mu/2,\mu/2)$. Multiply **all** directed rates by

$$
 \exp\{h(x_j-x_i)/2\}.
$$

This corresponds to an energy tilt $H_i=H_i^0-sx_i$, with
$\beta H_i^0=-\log\mu_i$ on both copies, and chemical work
$k_B T\log 7$ per clockwise edge. Each cycle affinity is $3\log 7$
at every field. Each edge product $k_{ij}k_{ji}$ stays fixed.
At zero field the steady entropy rate divided by $k_B$ is
$3\log(7)(p-q)(1+\epsilon)/2$. The bridge carries zero stationary
current. At any field both copies share the same conditional stationary
law since their generators differ by a scalar and the bridge connects
identical states. The equal-weight mixture therefore remains stationary.

Use the orthonormal centered basis of $L^2(\mu)$

$$
 u=\frac{(1,-1,0)}{\sqrt{1-\delta}},\qquad
 v=\frac{(\delta,\delta,-(1-\delta))}{\sqrt{\delta(1-\delta)}}.
$$

Write $x_0=(\xi u+v)/\sqrt{1+\xi^2}$, with $\xi$ the smaller root of
$\xi^2-(767/64)\xi+1=0$. On the combined space take
$x=(x_0,x_0)$ and $y=(u,-u)$. At baseline these have zero means,
unit variances and zero covariance. The stationary $y$ mean vanishes
for every field by exchange of the conditional laws.

For a row generator $G$ acting on functions, relative densities evolve
by $G^\dagger$, the adjoint in the stationary inner product. On a single
unit-speed ring set $B=-G^\dagger$. Directly substituting the two basis
vectors into
$(Bf)_i=[p(f_i-f_{i-1})+q(f_i-f_{i+1})]/\mu_i$ gives

$$
 B=\begin{pmatrix}1&12\\-12&768\end{pmatrix},\qquad
 D=(B+B^\top)/2=\operatorname{diag}(1,768).
$$

The first-order source in the density equation is $Dx_0$. In fact, at
node $i$ its mass derivative equals
$\tfrac12\sum_j(\mu_i k_{ij}+\mu_j k_{ji})(x_i-x_j)$ by differentiating
the two edge flows. The stationary relative-density derivative is

$$
 z=B^{-1}D x_0
 =\frac{(\xi-12,\ 1+\xi/64)^\top}
 {(19/16)\sqrt{1+\xi^2}} .
$$

The defining quadratic gives $\langle x_0,z\rangle=0$. On the full
chain $(z,z)$ solves the stationary derivative equation because the
bridge annihilates it. Self DC response therefore vanishes. Its initial
slope is $(1+\epsilon)\langle x_0,Dx_0\rangle/2>0$. This establishes
a genuine self pulse without extrapolating a linear statement to all
finite fields.

**A strict finite-time violation.** Temporarily drop the bridge.
Let $f(t)=(I-e^{-Bt})z$, the single-ring density step.
The cross response is $[f_u(t)-f_u(\epsilon t)]/2$.
The two roots $\lambda_-<\lambda_+$ of $\lambda^2-769\lambda+912=0$
lie in $(1.18,1.2)$ and $(767,768)$ respectively. The first coordinate
at time one is

$$
 f_u(1)=z_u\left[1-\frac{\lambda_+e^{-\lambda_-}
 -\lambda_-e^{-\lambda_+}}{\lambda_+-\lambda_-}\right]
 +(Dx_0)_u\,\frac{e^{-\lambda_-}-e^{-\lambda_+}}
 {\lambda_+-\lambda_-}.
$$

Here $z_u<-9.99$, $e^{-1.18}<0.31$, $\lambda_+-\lambda_->765$
and $|(Dx_0)_u|<1$, giving $f_u(1)<-6.87$.
The semigroup contracts in stationary norm by Jensen's inequality and
stationarity, even without reversibility. Hence
$\|f(\epsilon)\|\le\epsilon\|Dx_0\|\le0.0768$ by integration.
Restoring the bridge changes the decay operator by a matrix of norm
$2\kappa$. The difference of the two semigroups is an integral of
the perturbation sandwiched between contractions, bounded in norm by
$2\kappa t$. Since $\|z\|<11$, the cross response at time one changes
by less than $0.022$. Consequently $F(1)<-3.3$ on the connected chain.

Constant symmetric prefactors and constant absolute transition-state
energies are different kinetic assumptions. If instead
$k_{ij}(h)=k_{ij}(0)e^{-h x_i}$ on every outgoing edge, the stationary
law is proportional to $\pi_i(0)e^{h x_i}$ because each stationary
edge flow acquires the same overall normalization. Even a driven
irreducible chain under that rule has self DC derivative
$\operatorname{Var}_\pi x$. Affinity alone does not ensure adaptation.

### Four states with exact finite-step return

Number the states $i=0,1,2,3$ modulo four. Use
$u_i=\sqrt2\cos(\pi i/2)$, $v_i=\sqrt2\sin(\pi i/2)$,
$w_i=(-1)^i$, $x=(u+w)/\sqrt2$, $y=(u-w)/\sqrt2$.
These two readouts are centered, orthogonal and normalized at zero
field. For $|h|<0.04$, prescribe

$$
 \pi_i(h)=\frac{1+5h v_i}{4},\qquad
 r_i=3e^{h(x_{i+1}-x_i)},\qquad
 k_i^-=\frac{1/2}{\pi_i r_i-\pi_{i+1}},\qquad k_i^+=r_i k_i^- .
$$

Here $k_i^+$ runs from $i$ to $i+1$ and $k_i^-$ is its reverse.
The denominators are positive since
$r_i\ge3e^{-0.04(1+\sqrt2)}$ exceeds
$(1+0.2\sqrt2)/(1-0.2\sqrt2)$. The rate ratio respects the conjugate
energy tilt and a chemical work $k_BT\log 3$ per forward edge. The
symmetric rate prefactors now depend on the field. The prescribed law
carries current $1/2$ on every edge, so it is stationary. The affinity
is $4\log 3$ and the steady entropy rate divided by $k_B$ is $2\log 3$.
Orthogonality to $v$ gives zero steady means of $x,y$ throughout
the interval.

At baseline the forward and reverse rates are $3,1$. The density mode
$v$ propagates to $e^{-4t}(v\cos(2t)-u\sin(2t))$, directly by the
cycle generator. The initial density differs from the new stationary
one by $-5h v$ relative to the uniform law. Thus both normalized
linear steps equal $(5/\sqrt2)e^{-4t}\sin(2t)$, greater than $1/2$
at $t=1/4$. The steady return is exact for finite fields, independently
of this derivative calculation.

## [Numerical / Stochastic Observation] Step checks and reproduction

The row-generator implementation computes the full stationary derivative
with a normalization constraint and propagates it by matrix exponential.
Tests compare those responses to central differences of perturbed chains.
The receptor pulse is also checked against a four-state generator at
three nonzero field values.

| Model | Parameters or observation time | Result |
|---|---|---:|
| Passive receptor | $\gamma_r=1,\ \gamma_m=10^{-4},\ \tau=1/\sqrt2$ | peak 0.49972750 |
| Passive receptor | same | peak time 9.90358751 |
| Six states | $R_{xx}(0.01)$ | 0.49166754 |
| Six states | $F(1)$ | −3.47114913 |
| Six states | both DC derivatives, absolute values | below $10^{-10}$ |
| Four states | $h=0.01,\ t=1/4$, self mean divided by $h$ | 0.66252121 |
| Four states | same, cross mean divided by $h$ | 0.56089660 |

The experiment entry point is `ghost_open.adaptation.experiment()`.
The focused checks run from the repository root with
`PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=src python -m pytest -p no:cacheprovider -W error tests/test_adaptation.py`.
