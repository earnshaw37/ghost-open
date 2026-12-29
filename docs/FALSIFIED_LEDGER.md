# Falsification ledger

Each hypothesis below is a statement tested in this repository. None is
attributed to a particular author or community.

| Hypothesis | [Falsified Hypothesis / Counterexample] | [Exact Theorem / Analytical Proof] Surviving statement |
|---|---|---|
| [1A](01_adaptation_and_bode_wall.md) Driving can make the sensitivity log area negative. | A rotating loop raises its entropy rate to 200 while its two signed areas still cancel. | For internally stable rational feedback of relative degree at least two, the integral is fixed by unstable open-loop poles. Relative degree one can change it. |
| [1B](01_adaptation_and_bode_wall.md) Exact adaptation requires steady dissipation. | In a reversible spin pair, $r-m/\tanh J$ responds to a field on $r$ and returns for every step size. | The no-go concerns a conjugate self-readout. The step **residual** is completely monotone. A field switch can dissipate transiently. |
| [1B](01_adaptation_and_bode_wall.md) The half-ceiling survives arbitrary cycle currents. | Two driven rings with fixed symmetric rate prefactors give a normalized cross transient below $-3.3$ with both DC derivatives zero. | At equilibrium the absolute envelope is $(1+\lvert\rho\rvert)/2$. Exact adaptation bounds it by $1/2$, including reducible systems. |
| [2](02_coarse_graining_ceo_control.md) More sensors always improve precision. | At four bits and variance ratio five, three independently compressed sensors lose to two. | The decline requires the marginal-rate prescription. Under a joint charge the optimal Gaussian test-channel precision increases. |
| [2](02_coarse_graining_ceo_control.md) Equal total rate guarantees equal closed-loop stability. | At growth factor two and eight sensors the strict thresholds are 1 and $4\log_2(11/8)$ bits per sample. | The separation applies to the prescribed per-step Gaussian channels with shared prediction history. Equality gives linear variance growth with process noise. |
| [3](03_reporter_lag_gauge_triad.md) Reporter circulation or reversal KL proves bath dissipation. | Unequal causal filters produce both from a reversible correlated Gaussian bath. | Reversing the observations and filtering the reversed bath need not agree. Opposite-sign spectral components can even cancel the integrated circulation. |
| [3](03_reporter_lag_gauge_triad.md) A real spectral loop establishes equilibrium. | A driven bridge and a fully connected driven model have real loops at every frequency. | An imaginary loop witnesses time asymmetry for even observables under separate LTI filters, uncorrelated noises and no frequency mixing. Aliasing can invalidate this inference. |
| [3D](03_reporter_lag_gauge_triad.md) One raw periodogram can detect a driven loop, and the product of window means is unbiased. | Rank one forces a real product. For $K$ proper Gaussian windows the imaginary mean is attenuated by $1-K^{-2}$, and a proper two-component mixture gives $1-1/K$. | Distinct independent blocks remove product bias for the block means. Jackknife studentization is approximate and does not correct spectral leakage. |
| [4](04_temporal_multiplexing_and_clocks.md) Two steady outputs require an irreversible clock. | A reversible telegraph signal gives a rank-two mean map through squared filters with distinct time constants. | Duty and speed are two controls. Zero steady entropy production is established only for the driver. |
| [4](04_temporal_multiplexing_and_clocks.md) Three-state scalar spectra always peak at DC. | With exit rates $(4,4,16)$ and the indicated asymmetric routing, the ratio exceeds one for $0<\omega<3$ despite real eigenvalues. | Uniform three-state rings cannot peak. For general rates non-normality is necessary, and the precise criterion depends on the readout. |
| [4C–D](04_temporal_multiplexing_and_clocks.md) The uniform four-cycle maximizes scalar peak height. | Its maximum in the one-way limit is $(1+\sqrt2)/2$. Alternating fast positive and negative spikes approach 2 with real decay rates. | The four-state supremum is 2 over all rates and readouts, or $1+\tanh^2(A_*/8)$ under an absolute cycle-affinity cap. |
| [4D](04_temporal_multiplexing_and_clocks.md) A positive spike with three equal refractory stages has ceiling $3/2$. | At $K/r=100$ and $\omega/r=6$ the ratio is 1.50213. | $3/2$ is the fast-spike limit. The exact family maximum is $16/15+8\sqrt6/45$. |
| [4E](04_temporal_multiplexing_and_clocks.md) Real eigenvalues force a ceiling of 2 for every state count. | A five-state cycle with exits $(1,100,1,100,200)$ and readout $(-1,-600,-1,400,800)$ gives 2.38039 at $\omega=10$. | Every finite one-way five-cycle has $R<12/5$ at positive frequency. The supremum is $12/5$ even with real poles. For general chains $12/5\le B_5<2581/900<\csc^2(\pi/5)$. Equality at the lower endpoint remains open. |
| [4F](04_temporal_multiplexing_and_clocks.md) The fast/slow optimum $T_M$ bounds every finite-rate chain. | At six states the shortcut example gives $534724499/178198660>3$. Removing the shortcut gives real poles and $3163954811924/1054094808425>3$. | $T_M=2\lfloor M^2/4\rfloor/M$ optimizes the separated limit. Six is the first one-way cycle length to beat it. The uniform one-way ring first exceeds it at ten. |
| [5](05_non_hermitian_ep_sensing.md) Eigenvalue splitting forces divergent detection precision. | At fixed nonzero decay the steady covariance, spectral information integral and path rate remain finite through coalescence. | Full-state force information per time cancels drift gain exactly. Drift probes may gain or lose. Equilibrium provides no positive entropy denominator. |

## [Numerical / Stochastic Observation] How to challenge the results

The [tests](../tests/) compare analytic responses with perturbed generators,
condition the Gaussian observations as one vector, simulate reporter
trajectories and telegraph events, search over six, twelve and twenty
positive rates and readouts, and compare a spectral integral with likelihood scores. Small
floating-point residuals in the [reports](../results/) are retained so
that cancellations remain visible. The inequalities and limiting arguments
are proved in the linked notes.
