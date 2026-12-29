# 2. Where does the bit budget enter?

## [Exact Theorem / Analytical Proof] Two marginal-rate architectures

One sample has $\theta\sim N(0,P)$, $x_i=\theta+\xi_i$ with independent
$\xi_i\sim N(0,V)$ independent of $\theta$. Take $P,V>0$, $r=P/V$,
$c=2R_{\rm tot}\ln 2$, $Q=e^c$ and $q=e^{c/k}$. A rate here is a **mutual
information per sample** in bits. Model a channel as $z=x+\eta$ with
independent Gaussian noise. Subtracting conditional from marginal Gaussian
entropy gives $I(x;z)=\tfrac12\log_2(1+\operatorname{Var}x/\operatorname{Var}\eta)$
(the quadratic term in the expected log density cancels). We prescribe this
channel law. No claim about zero-delay digital codes follows.

Use relative precision $j=PJ=P/\operatorname{Var}(\theta\mid z)$. Completing
the square in the joint density adds the independent measurement precisions to
$1/P$. At equal rates $R_{\rm tot}/k$, the added noise in each cell has
variance $(P+V)/(q-1)$. The average is sufficient, since all contrasts are
independent of the signal and of the average. Thus

$$
 J_{\rm dist}=\frac1P+\frac{k}{V+(P+V)/(q-1)},\qquad
 j_{\rm dist}=1+\frac{kr(q-1)}{q+r}.
$$

With averaging **before** transduction, the intrinsic variance becomes $V/k$
and the single channel adds $(P+V/k)/(Q-1)$. Hence

$$
 j_{\rm pool}=\frac{Q(1+kr)}{Q+kr}.
$$

At zero rate both precisions are the prior. Otherwise pooling strictly
improves with $k$ and strictly beats independent transduction for $k>1$.
Indeed, for distributed transduction, the mutual information of the physical
average with its decoded average, exponentiated in twice-nats units, is
$1+(1+kr)(q-1)/(1+r)<1+k(q-1)\le q^k$. A full-rate channel applied to
the same physical average therefore adds less noise.

## [Falsified Hypothesis / Counterexample] More cells always help at fixed total marginal rate

For $c>0$, extend $k$ to positive reals. With $z=c/k$, the derivative of
$j_{\rm dist}$ has sign

$$
 G(z)=e^z-1-z-r(e^{-z}-1+z),\qquad
 G'(z)=(e^z-1)(1-re^{-z}).
$$

Indeed the derivative is $r e^zG(z)/(e^z+r)^2$. For $r\le1$, $G$ rises
strictly from zero. For $r>1$, it first falls up to $\ln r$, then rises
to infinity, so it has exactly one positive zero $z_r$. Consequently

* $r>1$ is necessary and sufficient for eventual strict degradation.
* The real optimum on $[1,\infty)$ is $\max(1,c/z_r)$. Compare its floor
  and ceiling for the integer optimum. Adjacent ties are possible.
* For $R=R_{\rm tot}$, write $q=2^R$ for the **two-cell** factor. Then
  $$
  j_{\rm dist}(2,q,r)-j_{\rm dist}(1,q^2,r)
  =\frac{r(q-1)^2(q-r)}{(q+r)(q^2+r)}.
  $$
  Thus the threshold is $r=q$. If the base is the four-cell factor $a$,
  the same comparison uses $q=a^2$ and has the sign of $a^2-r$.
  For $1<r<2^R$ the optimum is interior. For $r>2^R$ the first sensor
  is best, and at equality the first two tie. This follows from the
  strict single maximum above.

At $r=5,R=4$, one, two and four cells give $1536/261$, $57/7$ and
$23/3$. For three cells, $634^3<256\cdot100^3<635^3$, hence
$6.34<2^{8/3}<6.35$. Since $(q-1)/(q+5)$ increases strictly,
$j(3)<1+15(6.35-1)/(6.35+5)<57/7$. The exact limits are

$$
 \lim_{k\to\infty} j_{\rm dist}=1+c\frac{r}{1+r},\qquad
 \lim_{k\to\infty} j_{\rm pool}=Q .
$$

Here $k(q-1)\to c$. The exponential versus linear comparison varies $R$
**after** taking the large-population limit. With $k$ fixed and $R\to\infty$
both saturate at $1+kr$. To retain a fixed positive fraction of $Q$ as it
grows, $kr$ must grow at least proportionally to $Q$.

## [Falsified Hypothesis / Counterexample] The decline is inherent to Gaussian CEO sensing

Here CEO denotes distributed estimation of a common remote source.
The rate convention matters. Retain independent additive
Gaussian channels but charge their **joint** information
$I(x_1,\ldots,x_k;z_1,\ldots,z_k)$. This is a different mathematical budget.
Write $u_i=\ln(1+V/\operatorname{Var}\eta_i)$. By the conditional independence
given $\theta$, the joint charge in twice-nats is
$\ln j+\sum_i u_i$ while $j=1+r\sum_i(1-e^{-u_i})$.
Indeed $I(\theta;z)$ accounts for $\ln j$, and the remaining conditional
information is the sum of the private-channel terms. Concavity of
$1-e^{-u}$ gives maximal precision at equal $u_i$ for a given sum. Thus the
minimal cost for $1\le j<1+kr$ is

$$
 c_k(j)=\ln j-k\ln\left(1-\frac{j-1}{kr}\right).
$$

The function rises strictly from zero to infinity. At fixed $j>1$ the
second term decreases strictly in $k$ by the power series of $-\ln(1-x)$.
The precision therefore increases to the root of
$\ln j+(j-1)/r=c$, at most $1+cr$. For equal channels even the subset
conditional information charges fit equal shares because the charge of any $m$
outputs before conditioning is $mu+\ln(1+mr(1-e^{-u}))$, concave in $m$
and zero at zero. Subtract the charge for the other $k-m$ from that for all
$k$ to get at most $mc/k$. This is an information calculation within the
specified family. It requires no coding theorem. Permitting unused sensors
also makes a globally optimized precision nondecreasing by inclusion.

## [Exact Theorem / Analytical Proof] A sampled unstable mode

Let $e=\mathbf 1/\sqrt N$, $L=aee^\top-b(I-ee^\top)$ with $a,b>0$.
Over an interval $h$, exponentiation multiplies the mean mode by
$g=e^{ah}>1$ and every transverse mode by $e^{-bh}<1$. Normalize the
collective coordinate as $\theta=e^\top X/\sqrt N$. With bounded-variance
independent process innovations, the transverse second moments remain bounded
by a geometric sum. Let $k$ sensors sample the shared field $\theta$ with
fresh independent Gaussian errors of variance $V$. The transverse modes are decoupled.
They need no control. A common scalar actuation with unit discrete gain gives

$$
 \theta_{n+1}=g\theta_n+U_n+w_n,\qquad w_n\sim N(0,W),\quad W>0 .
$$

Start Gaussian with known mean, variance $P_0>0$. Use fresh Gaussian channels
on innovations given the shared past, scaled to the rates above at each
prior $P_n$. Conditioned on the past this is the static problem again. After
observing $z_n$ the conditional variance is $P_n/j(k,R,P_n/V)$, independent
of the realized data. Every control measurable from these reports only shifts
the next conditional mean. $U_n=-g\,E[\theta_n\mid z_{0:n}]$ sets that mean
to zero and attains the smallest possible next second moment

$$
 P_{n+1}=g^2P_n/j(k,R,P_n/V)+W.
$$

This proves sufficiency and necessity for these channels and unrestricted
common actuation. Both precisions increase in $P$ to finite limits $B$.
If $g^2<B$, the recursion is bounded above by $\lambda P+W$ for some
$\lambda<1$ outside a bounded interval, and is bounded on that interval.
If $g^2\ge B$, it dominates $P+W$, with geometric divergence for strict
inequality. To see linear growth at equality, write either channel as
$j=(1+dP)/(1+fP)$ with $d/f=B$, so
$P_{n+1}-P_n=W+(B-1)P_n/(1+dP_n)$ is bounded above as well.

| Architecture | $B$ | Necessary and sufficient bits per sample |
|---|---|---|
| Physical averaging | $Q$ | $R>\log_2 g$ |
| Independent equal marginal rates | $1+k(q-1)$ | $R>\tfrac k2\log_2(1+(g^2-1)/k)$ |

For $k>1$ strict binomial expansion separates the thresholds. Rates per
unit time are obtained by dividing by $h$. At fixed $k$, both critical rates
per unit time tend to $a/\ln 2$ as $h\downarrow0$. Under the **joint**
charge $c_k(j)$, taking $P/V\to\infty$ gives $B=Q$, removing the gap.
The instability above comes from paying repeatedly for correlated reports
even when the private noise becomes negligible relative to $P$.

For $g=2,k=8,R=5/4$ the factor satisfies $q^{16}=32$. Comparing sixteenth
powers gives $6/5<q<5/4$. Thus $1+8(q-1)<3<4<(6/5)^8<q^8$.
[Lean](../formal/GhostOpen/Sensing.lean) verifies both examples and the
strict marginal-channel inequalities.

## [Numerical / Stochastic Observation] Reproduction

`coarse.experiment()` uses $g=2,k=8,R=1.25$, between $1$ and
$4\log_2(11/8)$. It compares the recursion with an ensemble that samples
the actual measurement noise on the sufficient average and applies feedback.
The tests also condition a full multivariate Gaussian directly, scan integer
optima and check divergence at the exact thresholds.
