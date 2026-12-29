# Prior work and priority audit

The 28 DOI records below are the supplied registry-verified set.
Section A identifies the relevant results and their scope. Section B
lists comparisons still unresolved within this set. A verified DOI
establishes a bibliographic record. It cannot establish priority.

## A. Established results and scope of the derivations

1. **[Adaptation](01_adaptation_and_bode_wall.md).** Bode sensitivity and
   unstable-pole constraints [1] frame the biological tradeoffs [2].
   Kubo response [3] under reversible relaxation gives the normalized
   step $\langle Y,(I-P_t)X\rangle$ for centered unit vectors. The
   operator-angle geometry of positive operators [19] is relevant here.
   Specifically, the shifted self-adjoint operator has numerical radius
   equal to its norm. Since $0\le P_t\le I$,
   $\|I/2-P_t\|\le1/2$ immediately yields
   $|R_{yx}(t)|/(\sigma_x\sigma_y)\le(1+|\rho_{xy}|)/2$.
   This last step is our application of the spectral theorem.
   Active feedback costs [4]
   depend on architecture. Sartori et al. [5, Fig. 2] already give a
   passive four-state feedforward model with detailed balance and
   adaptation error. Switching can cost energy. Bo et al. [20] bound
   the extra information stored by a sensory memory in terms of
   dissipation, a different quantity from a transient cross-response.
2. **[Sensing](02_coarse_graining_ceo_control.md).** The CEO problem [6]
   and its quadratic Gaussian results [7, 8] provide the distributed
   coding comparison, including the order of limits in sensor count
   and rate. Nair and Evans [9] and Tatikonda and Mitter [21] treat
   feedback stabilization under communication constraints. The scalar
   unstable-mode rate $\log_2 g$ is classical. The finite-sensor comparison
   here fixes Gaussian test channels and a common prediction history.
3. **[Reporters](03_reporter_lag_gauge_triad.md).** Dunlop et al. [22]
   use lagged cross-correlations of fluorescent reporters to study
   regulation in living cells. In such measurements unequal protein
   maturation delays can shift or reshape those correlations by the
   filter law in §3A. This is a model-based confound for interpreting
   [22], without attributing its measured lags to maturation. For a
   linear Langevin drift $A$, diffusion covariance $2D$ and stationary
   covariance $K$, Weiss [23] relates irreversibility to the circulating
   probability current $(A+DK^{-1})x\,p(x)$. Here the filtered coordinates
   alone can circulate even when they are non-Markovian. Battle et al. [11]
   and Gnesotto et al. [12] discuss circulation as evidence
   of broken detailed balance. The cancellation of channel phases is
   Jennison's closure phase [10] applied to cross-spectra.
4. **[Clocks](04_temporal_multiplexing_and_clocks.md).** Promoter decoding
   of transcription-factor dynamics is studied in [13]. Colquhoun and
   Hawkes [24] derive relaxation modes and Lorentzian components of
   ion-channel current noise. Under detailed balance every stationary
   scalar weight is nonnegative by orthogonal projection. Without it a
   negative slow residue can suppress DC and allow a peak with all
   eigenvalues real (§4). The classical Dmitriev–Dynkin / Karpelevich
   sector for generator eigenvalues is
   $|\operatorname{Im}\lambda|\le-\operatorname{Re}\lambda\cot(\pi/M)$.
   Indeed, the cycle decomposition in §4C bounds the skew-to-energy
   ratio of each Fourier mode by $\cot(\pi/M)$, hence also that of a
   complex eigenvector after summation. Barato and Seifert [14] study
   coherence at fixed affinity and topology. Uhl and Seifert [26]
   discuss the stochastic spectral region and propose an affinity-dependent
   ellipse with perturbative and numerical support. The general refinements
   in those papers are conjectural there. Pole constraints alone leave
   scalar spectral weights undetermined.
5. **[Exceptional points](05_non_hermitian_ep_sensing.md).** Petermann
   excess noise [15], limits to precision gains from eigenvalue splitting
   [16–18] and noise in exceptional-point sensors [28] motivate the
   comparison. Non-reciprocity can have a separate role [17]. The
   thermodynamic uncertainty relation [25] constrains steady current
   precision by dissipation. The fluctuation–response inequality [27]
   bounds response using fluctuations and relative entropy between
   perturbed and reference laws. Identifying that divergence with a
   housekeeping rate would require an additional argument.

## B. Specific comparisons still open

1. **[待核 / TO-VERIFY]** Match the sharp zero-final-response bound
   $(1-|\rho_{xy}|)/2$ for reducible reversible dynamics, its limiting
   realizations and the six-state driven breach with fixed symmetric
   rate prefactors.
2. **[待核 / TO-VERIFY]** Under equal shares of a fixed positive marginal
   budget, match the eventual precision decline iff
   $\sigma_\theta^2/\sigma_\xi^2>1$, the stabilization threshold
   $\frac{k}{2}\log_2(1+(g^2-1)/k)$ and removal of both effects by a joint
   charge under the same test channels.
3. **[待核 / TO-VERIFY]** Match the identical two-model path law and
   velocity-lifted $D_0+rT$, the driven $7/25$ complete-graph blind spot,
   and closure-loop inference with the $1-K^{-2}$ Gaussian factor,
   fourth-cumulant correction and linear-time distinct-block deletions.
   General Wick pairing, inclusion–exclusion and jackknifing are standard.
4. **[待核 / TO-VERIFY]** Match sharp scalar PSD/DC bounds
   $1+\tanh^2(|A|/6)/3$ and $1+\tanh^2(A_*/8)$ for three and four states,
   the five-state real-pole limit $12/5$, the separated-block optimum
   $2\lfloor M^2/4\rfloor/M$, its finite six-state violations and the
   first uniform-ring crossing at ten. The exact $B_5$ remains open here.
5. **[待核 / TO-VERIFY]** Match the simultaneous two-dimensional optima
   $(1+\rho)/g$ for static squared SNR and $(1+\rho)(1+s_0)/(2g)$ for
   trajectory FI rate at fixed stability margin $g$ and housekeeping rate
   $\sigma>0$, optimizing the respective unit whitened probes. Here
   $s_0=\sigma/(2g)$ and $\rho=\sqrt{s_0/(1+s_0)}$.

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
19. Gustafson, K. (1968). *The angle of an operator and positive operator products*. Bull. Amer. Math. Soc., 74(3), 488–492. [doi:10.1090/S0002-9904-1968-11974-3](https://doi.org/10.1090/S0002-9904-1968-11974-3)
20. Bo, S., Del Giudice, M., & Celani, A. (2015). *Thermodynamic limits to information harvesting by sensory systems*. J. Stat. Mech., 2015(1), P01014. [doi:10.1088/1742-5468/2015/01/P01014](https://doi.org/10.1088/1742-5468/2015/01/P01014)
21. Tatikonda, S., & Mitter, S. (2004). *Control under communication constraints*. IEEE Trans. Autom. Control, 49(7), 1056–1068. [doi:10.1109/TAC.2004.831187](https://doi.org/10.1109/TAC.2004.831187)
22. Dunlop, M. J., Cox, R. S., Levine, J. H., Murray, R. M., & Elowitz, M. B. (2008). *Regulatory activity revealed by dynamic correlations in gene expression noise*. Nat. Genet., 40(12), 1493–1498. [doi:10.1038/ng.281](https://doi.org/10.1038/ng.281)
23. Weiss, J. B. (2007). *Fluctuation properties of steady-state Langevin systems*. Phys. Rev. E, 76(6), 061128. [doi:10.1103/PhysRevE.76.061128](https://doi.org/10.1103/PhysRevE.76.061128)
24. Colquhoun, D., & Hawkes, A. G. (1977). *Relaxation and fluctuations of membrane currents that flow through drug-operated channels*. Proc. R. Soc. Lond. B, 199(1135), 231–262. [doi:10.1098/rspb.1977.0137](https://doi.org/10.1098/rspb.1977.0137)
25. Barato, A. C., & Seifert, U. (2015). *Thermodynamic uncertainty relation for biomolecular processes*. Phys. Rev. Lett., 114(15), 158101. [doi:10.1103/PhysRevLett.114.158101](https://doi.org/10.1103/PhysRevLett.114.158101)
26. Uhl, M., & Seifert, U. (2019). *Affinity-dependent bound on the spectrum of stochastic matrices*. J. Phys. A: Math. Theor., 52(40), 405002. [doi:10.1088/1751-8121/ab3a7a](https://doi.org/10.1088/1751-8121/ab3a7a)
27. Dechant, A., & Sasa, S.-i. (2020). *Fluctuation–response inequality out of equilibrium*. Proc. Natl. Acad. Sci. USA, 117(12), 6430–6436. [doi:10.1073/pnas.1918386117](https://doi.org/10.1073/pnas.1918386117)
28. Wiersig, J. (2020). *Review of exceptional point-based sensors*. Photonics Res., 8(9), 1457–1467. [doi:10.1364/PRJ.396115](https://doi.org/10.1364/PRJ.396115)
