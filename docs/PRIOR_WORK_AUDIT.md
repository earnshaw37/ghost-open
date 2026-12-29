# Prior work and priority audit

The supplied registry list contains 18 entries. The numbers below refer
only to those records. Bibliographic verification alone leaves
priority for a formula unresolved. The comparison is limited to the stated models.
No claim of first discovery follows from an unmatched expression.

## A. Established results, independent derivations and unified formulations

1. **[Adaptation](01_adaptation_and_bode_wall.md).** Bode's sensitivity
   integral and unstable-pole constraints are classical [1], with biological
   tradeoffs discussed in [2]. The equilibrium fluctuation–response
   relation [3] gives monotone conjugate steps under the self-adjoint
   relaxation assumed here. Active feedback costs [4] depend on the
   architecture. **Passive adaptation at zero steady dissipation was
   already constructed** by Sartori et al. [5, Fig. 2] using a four-state
   detailed-balance feedforward model. Switching the signal can dissipate.
   Their construction admits adaptation error. Our spin pair illustrates
   exact return for a specified cross-readout.
2. **[Sensing](02_coarse_graining_ceo_control.md).** The CEO problem [6]
   and its quadratic Gaussian theory [7, 8] establish the context for
   linear versus exponential precision scaling with rate. This comparison
   takes the many-sensor limit first. The scalar single-link infimum
   $\log_2 g$ for stabilization is classical [9]. The note works with
   prescribed Gaussian test channels and shared predictions.
3. **[Reporters](03_reporter_lag_gauge_triad.md).** Circulation of
   time-even coordinates as evidence of broken detailed balance is
   established [11, 12]. Cancellation of three channel phases is
   Jennison's interferometric closure phase [10]. The Wilson loop uses
   the same algebra on cross-spectra.
4. **[Clocks](04_temporal_multiplexing_and_clocks.md).** Promoters decode
   the dynamics of a single transcription factor [13]. Reversible scalar
   spectra are positive sums of Lorentzians by the spectral theorem.
   Affinity and topology bounds on oscillation coherence are prior work
   [14]. The general spectral constraint in [14] was posed as a conjecture.
   Eigenvalue wedges concern pole locations. Scalar power also depends
   on residues. Dmitriev–Dynkin / Karpelevich [待核: 原始定理文献细节]
   [待核 / TO-VERIFY].
5. **[Exceptional points](05_non_hermitian_ep_sensing.md).** Petermann
   excess noise [15] and the limits of square-root splitting as a
   precision gain [16–18] are established. Modal noise can cancel the
   apparent gain. Non-reciprocity has a separate metrological role [17].
   A smooth information curve through a stable exceptional point (EP)
   illustrates these distinctions.

## B. Specific formulas and counterexamples pending comparison

1. **[待核 / TO-VERIFY]** Compare functional analysis and Markov relaxation
   texts for the normalized transient inequality. For unit-variance
   observables and a positive self-adjoint contraction,
   $|R_{yx}(t)|/(\sigma_x\sigma_y)\le(1+|\rho_{xy}|)/2$ in every dimension.
   At zero correlation this is $1/2$. With zero limiting response the
   nonergodic bound is $(1-|\rho_{xy}|)/2$. A six-state driven example
   breaches the half-bound with constant symmetric rate prefactors.
2. **[待核 / TO-VERIFY]** Compare decentralized and sensor-network LQG
   control. With equal shares of $\sum_i I(x_i;z_i)=R_{\rm tot}>0$,
   precision declines for sufficiently large finite $k$ iff
   $\sigma_\theta^2/\sigma_\xi^2>1$. The critical rate becomes
   $\frac{k}{2}\log_2(1+(g^2-1)/k)$. Charging
   $I(X_{1:k};Z_{1:k})=R_{\rm tot}$ instead removes both effects.
   Physical pooling before transduction gives a third precision curve.
   These statements do not cover arbitrary codes or allocations.
3. **[待核 / TO-VERIFY]** Compare multicolor live-cell reporter maturation
   and nonequilibrium time-series inference. Unequal passive lags on a
   reversible bath give velocity-lifted reversal KL $D_0+rT$ for $T>0$.
   A driven bath with equal lags gives exactly the same two-channel
   Gaussian path law. The same-frequency spectral loop has a complete-graph
   blind spot and an aliasing false positive.
4. **[待核 / TO-VERIFY]** Compare Markov spectral theory, ion-channel noise
   and renewal processes. A negative slow-mode weight produces refractory
   undershoot and an off-zero peak with entirely real eigenvalues. Sharp
   PSD/DC suprema are $4/3$ for three states and $2$ for four, with
   respective finite-affinity values $1+\tanh^2(|A|/6)/3$ and
   $1+\tanh^2(A_*/8)$, where $A_*$ bounds absolute simple-cycle affinities.
   A five-state generator with real eigenvalues
   already allows a ratio above $2.38$.
   The exact five-state supremum remains undetermined here.
5. **[待核 / TO-VERIFY]** Compare stochastic-thermodynamic sensing bounds
   with the same noise, probe and observation constraints. Among all
   stable real two-dimensional Langevin drifts at fixed stability margin
   $g$ and housekeeping rate $\sigma>0$, an EP attains both optima
   $(1+\rho)/g$ for static squared SNR and
   $(1+\rho)(1+s_0)/(2g)$ for trajectory FI rate, optimizing the
   respective unit whitened probes. Here $s_0=\sigma/(2g)$ and
   $\rho=\sqrt{s_0/(1+s_0)}$.

## Supplied references

1. Freudenberg, J. S., & Looze, D. P. (1985). *Right half plane poles and zeros and design tradeoffs in feedback systems*. IEEE Trans. Autom. Control, 30(6), 555–565. [doi:10.1109/TAC.1985.1104004](https://doi.org/10.1109/TAC.1985.1104004)
2. Csete, M. E., & Doyle, J. C. (2002). *Reverse engineering of biological complexity*. Science, 295(5560), 1664–1669. [doi:10.1126/science.1069981](https://doi.org/10.1126/science.1069981)
3. Kubo, R. (1966). *The fluctuation-dissipation theorem*. Rep. Prog. Phys., 29(1), 255–284. [doi:10.1088/0034-4885/29/1/306](https://doi.org/10.1088/0034-4885/29/1/306)
4. Lan, G., Sartori, P., Neumann, S., Sourjik, V., & Tu, Y. (2012). *The energy–speed–accuracy trade-off in sensory adaptation*. Nat. Phys., 8(5), 422–428. [doi:10.1038/nphys2276](https://doi.org/10.1038/nphys2276)
5. Sartori, P., Granger, L., Lee, C. F., & Horowitz, J. M. (2014). *Thermodynamic costs of information processing in sensory adaptation*. PLoS Comput. Biol., 10(12), e1003974. [doi:10.1371/journal.pcbi.1003974](https://doi.org/10.1371/journal.pcbi.1003974)
6. Berger, T., Zhang, Z., & Viswanathan, H. (1996). *The CEO problem [multiterminal source coding]*. IEEE Trans. Inf. Theory, 42(3), 887–902. [doi:10.1109/18.490552](https://doi.org/10.1109/18.490552)
7. Viswanathan, H., & Berger, T. (1997). *The quadratic Gaussian CEO problem*. IEEE Trans. Inf. Theory, 43(5), 1549–1559. [doi:10.1109/18.623151](https://doi.org/10.1109/18.623151)
8. Oohama, Y. (1998). *The rate-distortion function for the quadratic Gaussian CEO problem*. IEEE Trans. Inf. Theory, 44(3), 1057–1070. [doi:10.1109/18.669162](https://doi.org/10.1109/18.669162)
9. Nair, G. N., & Evans, R. J. (2004). *Stabilizability of stochastic linear systems with finite feedback data rates*. SIAM J. Control Optim., 43(2), 413–436. [doi:10.1137/S0363012902402116](https://doi.org/10.1137/S0363012902402116)
10. Jennison, R. C. (1958). *A phase sensitive interferometer technique for the measurement of the Fourier transforms of spatial brightness distributions of small angular extent*. Mon. Not. R. Astron. Soc., 118(3), 276–284. [doi:10.1093/mnras/118.3.276](https://doi.org/10.1093/mnras/118.3.276)
11. Battle, C., Broedersz, C. P., Fakhri, N., Geyer, V. F., Howard, J., Schmidt, C. F., & MacKintosh, F. C. (2016). *Broken detailed balance at mesoscopic scales in active biological systems*. Science, 352(6285), 604–607. [doi:10.1126/science.aac8167](https://doi.org/10.1126/science.aac8167)
12. Gnesotto, F. S., Mura, F., Gladrow, J., & Broedersz, C. P. (2018). *Broken detailed balance and non-equilibrium dynamics in living systems: a review*. Rep. Prog. Phys., 81(6), 066601. [doi:10.1088/1361-6633/aab3ed](https://doi.org/10.1088/1361-6633/aab3ed)
13. Hansen, A. S., & O'Shea, E. K. (2015). *Limits on information transduction through amplitude and frequency regulation of transcription factor activity*. eLife, 4, e06559. [doi:10.7554/eLife.06559](https://doi.org/10.7554/eLife.06559)
14. Barato, A. C., & Seifert, U. (2017). *Coherence of biochemical oscillations is bounded by driving force and network topology*. Phys. Rev. E, 95(6), 062409. [doi:10.1103/PhysRevE.95.062409](https://doi.org/10.1103/PhysRevE.95.062409)
15. Petermann, K. (1979). *Calculated spontaneous emission factor for double-heterostructure injection lasers with gain-induced waveguiding*. IEEE J. Quantum Electron., 15(7), 566–570. [doi:10.1109/JQE.1979.1070064](https://doi.org/10.1109/JQE.1979.1070064)
16. Langbein, W. (2018). *No exceptional precision of exceptional-point sensors*. Phys. Rev. A, 98(2), 023805. [doi:10.1103/PhysRevA.98.023805](https://doi.org/10.1103/PhysRevA.98.023805)
17. Lau, H.-K., & Clerk, A. A. (2018). *Fundamental limits and non-reciprocal approaches in non-Hermitian quantum sensing*. Nat. Commun., 9(1), 4320. [doi:10.1038/s41467-018-06477-7](https://doi.org/10.1038/s41467-018-06477-7)
18. Duggan, R., Mann, S. A., & Alù, A. (2022). *Limitations of sensing at an exceptional point*. ACS Photonics, 9(5), 1554–1566. [doi:10.1021/acsphotonics.1c01535](https://doi.org/10.1021/acsphotonics.1c01535)
