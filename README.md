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
| [3. Reporter lag](docs/03_reporter_lag_gauge_triad.md) | Three-channel closure phase cancels separate filter phases. Independent detector noise leaves cross spectra unchanged. | *Reporter circulation proves bath dissipation.* With unequal lags, a reversible bath reproduces the entire two-channel path law of a driven model.<br>*A real spectral loop proves equilibrium.* A driven bath with all three spectral edges has a real loop at every frequency. | [Reporter circulation 0.1012 against 0.1000 predicted](results/03_reporters.json) |
| [4. Stochastic clocks](docs/04_temporal_multiplexing_and_clocks.md) | A general three-state chain has sharp peak-to-DC supremum $4/3$, or $1+\tanh^2(\lvert A\rvert/6)/3$ at fixed cycle affinity. | *Three-state scalar spectra always peak at DC.* An asymmetric chain peaks away from DC despite purely real decay eigenvalues.<br>*Controlling two means requires an irreversible clock.* An equilibrium binary switch controls two nonlinear target means through duty and speed. | [Joint search 1.32606, explicit family 1.33331](results/04_clocks.json) |
| [5. Exceptional points](docs/05_non_hermitian_ep_sensing.md) | At fixed margin and positive entropy production a defective drift attains sharp two-dimensional optima for aligned static SNR² and trajectory Fisher information. | *Square-root eigenvalue splitting forces Fisher information to diverge.* At fixed positive decay and coupling, snapshot information and the trajectory information rate stay finite through coalescence. Some probe directions lose precision. | [At unit decay and coupling 2, snapshot FI 1.75 and path rate 1.5](results/05_ep.json) |

The [falsification ledger](docs/FALSIFIED_LEDGER.md) records the hypotheses,
counterexamples and scope of the surviving statements. Labels apply to the
claims in their section or table column. Numerical reports include model
predictions alongside numerical estimates. They provide no evidence of priority
or empirical validation in living systems.

## Reproduction

Use Python 3.10 or newer. Run from the repository root in a fresh environment.

```sh
python -m pip install -e ".[dev]"
pytest
python scripts/run_experiments.py
```

With NumPy, SciPy and pytest already available, the last two commands also
work directly from the source tree. Pytest treats warnings as errors.
The runner uses fixed seeds and writes five sorted JSON reports with twelve
significant digits. Floating-point residuals and optimizer paths may vary
across numerical libraries.

| Location | Contents |
|---|---|
| `docs/` | Definitions, proofs, counterexamples and scope |
| `src/ghost_open/` | `adaptation`, `coarse`, `reporters`, `clocks` and `ep` |
| `tests/` | Independent identities, parameter scans and simulation checks |
| `scripts/run_experiments.py` | One entry point for all five reports |
| `results/` | Dimensionless inputs, analytic predictions and numerical checks |

`adaptation` and `clocks` use Markov generators with zero row sums. `reporters.markov_spectrum` checks for zero column sums at runtime.

## Bibliography verification checklist

The notes derive the model-specific results using standard mathematical
tools. The following checks remain before adding references or claiming novelty.

- [ ] [待核 / TO-VERIFY] Check the Bode sensitivity integral conventions, equilibrium fluctuation response and prior work on passive cross-adaptation.
- [ ] [待核 / TO-VERIFY] Compare the marginal and joint charges with Gaussian CEO coding results and the assumptions of data-rate stabilization theorems.
- [ ] [待核 / TO-VERIFY] Check prior work on reporter-induced irreversibility, closure phase and spectral Wilson loops.
- [ ] [待核 / TO-VERIFY] Check stochastic-clock affinity bounds and prior scalar spectral results for asymmetric three-state generators.
- [ ] [待核 / TO-VERIFY] Check Petermann noise factors, exceptional-point Fisher information and comparisons at fixed dissipation.

## License

This project plans to adopt the MITNC-1.0 non-commercial license, with the full license text to be added manually by the author.
