# ghost-open

Five self-contained studies of how dissipation, observation and communication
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
| [4. Stochastic clocks](docs/04_temporal_multiplexing_and_clocks.md) | Sharp scalar peak-to-DC suprema for two, three and four states are $1$, $4/3$ and $2$. With maximum absolute cycle affinity $A_*$ the three- and four-state bounds sharpen to $1+\tanh^2(A_*/6)/3$ and $1+\tanh^2(A_*/8)$. | *Peaks require complex poles.* A three-state chain with only real eigenvalues peaks away from DC. Alternating four-state spikes approach 2 with real poles.<br>*Real spectra enforce a ceiling of 2 at any size.* Five states give 2.38039.<br>*The separated fast/slow optimum bounds all rates.* Six states exceed 3.<br>*Two means require driving.* Two telegraph controls suffice. | [Five-state search 2.39971 and first uniform-ring crossing at ten states](results/04_clocks.json) |
| [5. Exceptional points](docs/05_non_hermitian_ep_sensing.md) | At fixed margin and positive entropy production a defective drift attains sharp two-dimensional optima for aligned static SNR² and trajectory Fisher information. | *Square-root eigenvalue splitting forces Fisher information to diverge.* At fixed positive decay and coupling, snapshot information and the trajectory information rate stay finite through coalescence. Some probe directions lose precision. | [At unit decay and coupling 2, snapshot FI 1.75 and path rate 1.5](results/05_ep.json) |

The [falsification ledger](docs/FALSIFIED_LEDGER.md) records the hypotheses,
counterexamples and scope of the surviving statements. Labels apply to the
claims in their section or table column. Numerical reports include model
predictions alongside numerical estimates. They provide no evidence of priority
or empirical validation in living systems.

## Diagnostic figures

1. [Adaptation and sensing budgets](figures/fig1_adaptation_and_budgets.svg) compares the equilibrium envelope, driven responses, Bode areas and three information budgets.
2. [Reporter lag and stochastic clocks](figures/fig2_reporter_gauge_and_clocks.svg) compares time-reversal statistics, closure phase, scalar spectra and covariance undershoot.
3. [Exceptional-point tradeoffs](figures/fig3_exceptional_point_tradeoffs.svg) compares eigenvalue splitting and Fisher information with the fixed-margin, fixed-cost optima.
4. [Inference and clock crossover](figures/fig4_inference_and_clock_crossover.svg) shows rejection rates and peak-to-DC ratios for two through fourteen states.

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
The certificates cover exact finite algebra. Continuous-time arguments and
the general four-state bound are proved in the notes.

The runner uses fixed seeds and writes five sorted JSON reports with twelve
significant digits. Floating-point residuals and optimizer paths may vary
across numerical libraries. The figure script reads the five reports and
evaluates the models without embedding generation metadata.

| Location | Contents |
|---|---|
| `docs/` | Definitions, proofs, counterexamples and scope |
| `src/ghost_open/` | `adaptation`, `coarse`, `reporters`, `clocks` and `ep` |
| `tests/` | Independent identities, parameter scans and simulation checks |
| `scripts/run_experiments.py` | One entry point for all five reports |
| `scripts/make_figures.py` | Deterministic SVG generation |
| `formal/` | Standalone Lean 4 proofs and scope |
| `results/` | Dimensionless inputs, analytic predictions and numerical checks |

`adaptation` and `clocks` use Markov generators with zero row sums. `reporters.markov_spectrum` checks for zero column sums at runtime.

## Bibliography verification checklist

The [prior-work audit](docs/PRIOR_WORK_AUDIT.md) compares 28 supplied
DOI-verified references. Priority remains unresolved for these specific results.

- [ ] [待核 / TO-VERIFY] The sharp reducible exact-adaptation envelope $(1-|\rho|)/2$ and fixed-prefactor driven breach.
- [ ] [待核 / TO-VERIFY] The finite-sensor decline criterion and stabilization gap under equal marginal charges versus a joint charge.
- [ ] [待核 / TO-VERIFY] Identical reporter path laws, the $7/25$ blind spot and the Gaussian loop bias versus distinct-block inference.
- [ ] [待核 / TO-VERIFY] Sharp three- and four-state affinity bounds, the five-state limit, six-state violations and ten-state uniform-ring crossing.
- [ ] [待核 / TO-VERIFY] Simultaneous static SNR² and trajectory information optima at fixed decay margin and housekeeping rate.

## License

See [LICENSE](LICENSE) for the MIT + No Capture License (MITNC-1.1).
