# Information, dissipation and biological feedback

Six self-contained studies of how dissipation, observation and communication
constrain biological feedback. Each study separates what the physical dynamics
can do from what a particular sensor or decoder can reveal. The models use
dimensionless parameters and synthetic data.

## Results by evidence type

In the third column, each *falsified hypothesis* is followed by its counterexample.

| Proof and model | [Exact Theorem / Analytical Proof] | [Falsified Hypothesis / Counterexample] | [Numerical / Stochastic Observation] |
|---|---|---|---|
| [1. Adaptation](docs/01_adaptation_and_bode_wall.md) | Reversible conjugate self-response cannot adapt. The sharp normalized cross-response envelope is $(1+\lvert\rho\rvert)/2$. | *Driving lowers the sensitivity integral.* The rotating loop keeps it at zero even at entropy rate 200.<br>*Exact adaptation needs steady dissipation.* A reversible receptor–memory readout adapts to every step.<br>*The $1/2$ ceiling survives driving.* Two driven rings exceed it in magnitude with zero DC response. | [Passive peak 0.49973, driven cross-response −3.47115](results/01_adaptation.json) |
| [2. Sensing budgets](docs/02_coarse_graining_ceo_control.md) | With equal independent Gaussian channels and positive total marginal rate, precision eventually declines exactly when signal variance exceeds private noise variance. A joint information charge removes the decline and the stabilization gap. | *More sensors always improve precision.* At four total bits and variance ratio five, three independently compressed sensors lose to two.<br>*Equal total rates imply equal stability.* With eight sensors and growth factor two, pooling and separate coding have thresholds of $1$ and $4\log_2(11/8)$ bits per step. | [At 1.25 bits per step only physical averaging stabilizes among the two marginal-rate designs](results/02_coarse.json) |
| [3. Reporter lag](docs/03_reporter_lag_gauge_triad.md) | Three-channel closure phase cancels separate filter phases. Distinct blocks give an unbiased loop estimate in linear time. | *Reporter circulation proves bath dissipation.* With unequal lags, a reversible bath reproduces the entire two-channel path law of a driven model.<br>*A real spectral loop proves equilibrium.* A driven bath with all three spectral edges has a real loop at every frequency.<br>*One periodogram detects driving.* Its loop is always real. | [At 256 blocks the loop rejects 4.64% on the lagged null and 99.95% on the driven ring](results/03_reporters.json) |
| [4. Stochastic clocks](docs/04_temporal_multiplexing_and_clocks.md) | Sharp scalar peak-to-DC suprema for two, three and four states are $1$, $4/3$ and $2$. With maximum absolute cycle affinity $A_*$ the three- and four-state bounds sharpen to $1+\tanh^2(A_*/6)/3$ and $1+\tanh^2(A_*/8)$. The one-way five-cycle supremum is $12/5$. | *Peaks require complex poles.* A three-state chain with only real eigenvalues peaks away from DC. Alternating four-state spikes approach 2 with real poles.<br>*Real spectra enforce a ceiling of 2 at any size.* Five states give 2.38039.<br>*The separated fast/slow optimum bounds all rates.* A six-cycle with real poles exceeds 3.<br>*Two means require driving.* Two telegraph controls suffice. | [Twenty-rate five-state search 2.399991](results/04_clocks.json) |
| [5. Exceptional points](docs/05_non_hermitian_ep_sensing.md) | At fixed margin and positive entropy production a defective drift attains sharp two-dimensional optima for aligned static SNR² and trajectory Fisher information. | *Square-root eigenvalue splitting forces Fisher information to diverge.* At fixed positive decay and coupling, snapshot information and the trajectory information rate stay finite through coalescence. Some probe directions lose precision. | [At unit decay and coupling 2, snapshot FI 1.75 and path rate 1.5](results/05_ep.json) |
| [6. Emergence and lock-in](docs/06_emergence_and_lockin.md) | In the exchangeable network with distinct decay rates, the collective mean has greater lagged mutual information than any proper block mean. The zero-input recruitment model has a fold at $J=4\mu$. Conserved exchange at fixed bias $0<q/p<1$ confines the interface to $O(1)$ sites in probability. | *Higher effective information implies better stationary prediction.* Merging redundant labels of a reversible noisy bit raises effective information under uniform interventions but preserves stationary mutual information.<br>*Slow inhibition guarantees recovery.* Weak feedback leaves a scar and sustained drive can produce recurrent flares.<br>*Local bias pins the boundary.* The open TASEP shock wanders at coexistence. | [At 20,000 cells the log mean escape time per cell is 0.05852 against a barrier of 0.05842](results/06_emergence.json) |

The [falsification ledger](docs/FALSIFIED_LEDGER.md) records the hypotheses,
counterexamples and scope of the surviving statements. Labels apply to the
claims in their section or table column. Numerical reports include model
predictions alongside numerical estimates. They provide no evidence of priority
or empirical validation in living systems.

### [Exact Theorem / Analytical Proof] Where the clock bound changes

For every one-way five-cycle with finite positive rates, every nonconstant
real readout and every positive frequency, $S(\omega)/S(0)<12/5$.
A family with real poles approaches $12/5$. **Six is the first one-way
cycle length** to beat the separated fast/slow optimum
$T_M=2\lfloor M^2/4\rfloor/M$. The uniform ring first beats it at ten.
For unrestricted generators [§4E](docs/04_temporal_multiplexing_and_clocks.md)
gives $12/5\le B_5<2581/900<\csc^2(\pi/5)$. Whether $B_5=12/5$ is open.

## Diagnostic figures

1. [Adaptation and sensing budgets](figures/fig1_adaptation_and_budgets.svg) compares the equilibrium envelope, driven responses, Bode areas and three information budgets.
2. [Reporter lag and stochastic clocks](figures/fig2_reporter_gauge_and_clocks.svg) compares time-reversal statistics, closure phase, scalar spectra and covariance undershoot.
3. [Exceptional-point tradeoffs](figures/fig3_exceptional_point_tradeoffs.svg) compares eigenvalue splitting and Fisher information with the fixed-margin, fixed-cost optima.
4. [Inference and clock crossover](figures/fig4_inference_and_clock_crossover.svg) shows rejection rates and peak-to-DC ratios for two through fourteen states.
5. [Emergence and lock-in](figures/fig5_emergence_and_lockin.svg) shows collective prediction and closure, the log mean escape time per cell against the barrier, inhibitor response traces and density profiles for open TASEP and pinned exchange.

## Reproduction

Use Python 3.10 or newer. Run from the repository root in a fresh environment.

```sh
python -m pip install -e ".[dev]"
python scripts/run_experiments.py
python scripts/make_figures.py
pytest -W error -q
```

With NumPy, SciPy, Matplotlib and pytest installed, the commands after
installation work directly from the source tree. The [Lean package](formal/README.md)
builds offline with Lean 4.37.1 using `cd formal && lake build`. Pytest runs a
clean build when Lake is on the search path and otherwise skips that test.
All six studies have finite algebra certificates. In particular,
[Sensing](formal/GhostOpen/Sensing.lean) checks both channel inequalities,
the first sensor comparison and budget witnesses.
[Five](formal/GhostOpen/Five.lean) checks the corner sum of squares,
quartic expansions and all 83 mixed-cycle tests.
[Ep](formal/GhostOpen/Ep.lean) checks covariance, information and cost
identities, both optimality inequalities and attaining rational directions.
[Emergence](formal/GhostOpen/Emergence.lean) checks the intervention and
closure gaps, recruitment and feedback inequalities, reflecting wall
variance and uniform bounds on the inversion count.
The [integer checker](tests/test_five_certificate.py) performs the
five-cycle determinant interpolation and 105 box checks. The notes give
the spectral reductions, real-parameter proofs and continuous-time limits.

The runner uses fixed seeds and writes six sorted JSON reports with twelve
significant digits. Floating-point residuals and optimizer paths may vary
across numerical libraries. The figure script reads the six reports and
evaluates the models without embedding generation metadata.

| Location | Contents |
|---|---|
| `docs/` | Definitions, proofs, counterexamples and scope |
| `src/ghost_open/` | `adaptation`, `coarse`, `reporters`, `clocks`, `ep` and `emergence` |
| `tests/` | Independent identities, parameter scans and simulation checks |
| `scripts/run_experiments.py` | One entry point for all six reports |
| `scripts/make_figures.py` | Deterministic SVG generation |
| `formal/` | Standalone Lean 4 proofs and scope |
| `results/` | Dimensionless inputs, analytic predictions and numerical checks |

`adaptation` and `clocks` use Markov generators with zero row sums. `reporters.markov_spectrum` checks for zero column sums at runtime.

## Completed prior-work comparison

### A. Established results

Numbers refer to the [41-reference audit](docs/PRIOR_WORK_AUDIT.md).

| Study | Closest comparisons in the expanded corpus |
|---|---|
| 1 | Chemotactic response and integral feedback [29], structural absolute concentration robustness [30] and the spectral fluctuation–response measure of dissipation [31] address different aspects of adaptation and cost. |
| 2 | Data-rate theorems [9, 21] and anytime capacity for noisy links [32] provide context for the prescribed per-step Gaussian channels. |
| 3 | Closure phase [10], Langevin probability currents [23] and multi-time correlation asymmetry [33] distinguish phase cancellation from tests of time reversal. |
| 4 | The free-energy cost of phase diffusion [34] and the thermodynamic uncertainty bound on period fluctuations [35] concern timing precision. The peak-to-DC ratio also depends on the readout. |
| 5 | Quantum input–output theory describes amplification near lasing threshold [36]. Mode coalescence can keep quantum Fisher information finite despite singular splitting sensitivity [37]. |
| 6 | Glauber [38] treats Ising spin kinetics. Derrida et al. [39] give the matrix solution for open TASEP and Kolomeisky et al. [40] describe the wandering domain wall at coexistence. Hoel et al. [41] compare effective information under uniform interventions at each scale. |

### B. Findings within the corpus

The comparison of available text and excerpts found no matching statements
for these results under the same assumptions. Absence of a match in this
corpus does **not** establish priority outside it.

1. **Adaptation.** The sharp reducible reversible bound $(1-|\rho|)/2$
   with zero final response and the driven breach at fixed symmetric prefactors.
2. **Sensing.** Eventual decline exactly for $r>1$, the stability threshold
   $\frac{k}{2}\log_2(1+(g^2-1)/k)$ and removal of both effects by a joint charge.
3. **Reporters.** Identical two-channel path laws with reversal divergence
   $D_0+rT$, the $7/25$ blind spot and the Gaussian $1-K^{-2}$ loop factor
   with a linear-time unbiased distinct-block estimator.
4. **Clocks.** The three- and four-state affinity ceilings, sharp one-way
   five-cycle bound $12/5$, separated optimum $T_M$ and crossings at six
   for arbitrary one-way rates and ten for uniform rates.
5. **Exceptional points.** A single drift attaining both $(1+\rho)/g$ for
   force SNR² and $(1+\rho)(1+s_0)/(2g)$ for path information with separate
   optimal probes at matched margin and housekeeping rate.
6. **Emergence and lock-in.** The reversible copy example and two-mode
   closure gap, the pulse, scar and flare regimes of the capped inhibitor
   model, and the comparison of uniform inversion bounds for conserved
   exchange with the finite open TASEP profile.

## License

See [LICENSE](LICENSE) for the MIT + No Capture License (MITNC-1.1).
