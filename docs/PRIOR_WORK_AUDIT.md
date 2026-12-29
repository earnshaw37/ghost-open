# Prior work and priority audit

This audit covers the 41 supplied registry-verified DOI records. It compares
the observable, model assumptions and conclusion of each claim with accessible
papers, abstracts and indexed excerpts. Coverage varies by record, particularly
for [6–8]. DOI verification identifies a paper. It does not verify a theorem
or establish priority.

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
   Tu et al. [29] model chemotactic linear response to time-varying inputs
   with methylation providing integral feedback. The absolute concentration
   robustness criterion of Shinar and Feinberg [30] concerns a species whose
   concentration is invariant across positive steady states of a mass-action
   network. Neither property fixes a transient peak. For Langevin systems,
   Harada and Sasa [31] connect dissipation to mean drift and the integrated
   spectral violation of the velocity fluctuation–response relation. The
   signed log-sensitivity area in §1A measures a different quantity.
2. **[Sensing](02_coarse_graining_ceo_control.md).** The CEO problem [6]
   and its quadratic Gaussian results [7, 8] provide the distributed
   coding comparison, including the order of limits in sensor count
   and rate. Nair and Evans [9] and Tatikonda and Mitter [21] treat
   feedback stabilization under communication constraints. The scalar
   unstable-mode rate $\log_2 g$ is classical. For noisy links Sahai and
   Mitter [32] show how stabilization depends on anytime capacity, including
   how fast decoding errors decay with delay under the specified information
   pattern. Study 2 prescribes per-step Gaussian test channels and a common
   prediction history. Its marginal and joint information charges do not
   optimize over causal codes or characterize noisy-link capacity.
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
   Jennison's closure phase [10] applied to cross-spectra. Pomeau [33]
   tests time reversal by comparing multi-time correlations with their
   time-reversed counterparts. Our loop multiplies three pair spectra.
   Its phase invariance depends on the separate linear channel model.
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
   scalar spectral weights undetermined. In particular, the uniform-ring
   rotation-to-decay ratio in [14] also enters §4B. Cao et al. [34] relate
   phase diffusion to free energy dissipated per period. Marsland et al.
   [35] use the thermodynamic uncertainty relation to bound the precision
   of cycle timing. Study 4 optimizes the scalar power ratio
   $S(\omega)/S(0)$ over readouts, which can peak even with real poles.
5. **[Exceptional points](05_non_hermitian_ep_sensing.md).** Petermann
   excess noise [15], limits to precision gains from eigenvalue splitting
   [16–18] and noise in exceptional-point sensors [28] motivate the
   comparison. Non-reciprocity can have a separate role [17]. The
   thermodynamic uncertainty relation [25] constrains steady current
   precision by dissipation. The fluctuation–response inequality [27]
   bounds response using fluctuations and relative entropy between
   perturbed and reference laws. Identifying that divergence with a
   housekeeping rate would require an additional argument.
   Zhang et al. [36] propagate signal and noise through a quantum
   input–output model and obtain enhanced sensitivity for an EP amplifier
   near lasing threshold. Chen et al. [37] show how mode coalescence can
   cancel the singular splitting susceptibility in quantum Fisher
   information. Study 5 fixes a positive stability margin and uses classical
   Gaussian snapshot and path laws. A threshold singularity would change
   those assumptions.
6. **[Emergence](06_emergence_and_lockin.md).** Glauber [38] derives
   two-time spin correlations for a kinetic Ising chain with local flips.
   Section 6A uses a Gaussian field, for which the covariance determines
   the entire prediction law. Hoel et al. [41] compare effective information
   with uniform interventions at each scale. Coarse graining a single
   stationary law instead fixes the input probabilities at both scales.
   In §6C the open exclusion profile follows from the stationary matrix
   weights of Derrida et al. [39]. Kolomeisky et al. [40] describe how
   shocks move and how a delocalized domain wall on the coexistence line
   gives a linear mean profile. The separate reflecting walk isolates
   this effect. Closing the ends and fixing the particle count changes
   the stationary ensemble.

## B. Completed comparison within the 41-reference corpus

The audit found no matching statement for the following specific results
under the same hypotheses. This is a bounded search result. It cannot
establish priority outside the corpus or exclude a match in material
unavailable for inspection. Standard methods and overlapping results in
Section A remain prior work.

1. **Adaptation.** The sharp normalized transient bound $(1-|\rho|)/2$
   under zero final response in reducible reversible dynamics, its limiting
   examples and the driven six-state breach with fixed symmetric prefactors.
2. **Sensing.** Eventual precision decline exactly for $r>1$ at equal
   positive marginal shares, the bit threshold
   $\frac{k}{2}\log_2(1+(g^2-1)/k)$, and removal of both effects by charging
   the same test channels jointly.
3. **Reporters.** The equal two-channel path laws and velocity-lifted
   reversal divergence $D_0+rT$, the fully connected $7/25$ blind spot, and
   the $1-K^{-2}$ Gaussian loop factor with its fourth-cumulant correction
   and linear-time distinct-block estimator.
4. **Clocks.** Sharp scalar peak-to-DC bounds $1+\tanh^2(|A|/6)/3$ and
   $1+\tanh^2(A_*/8)$ at three and four states, the one-way five-cycle
   supremum $12/5$, the separated optimum $2\lfloor M^2/4\rfloor/M$,
   its first one-way breach at six and the uniform-ring crossing at ten.
   The general five-state supremum is still undetermined here.
5. **Exceptional points.** Simultaneous attainment by one drift of the
   two-dimensional optima $(1+\rho)/g$ for static squared SNR and
   $(1+\rho)(1+s_0)/(2g)$ for trajectory information rate, with separately
   optimized unit whitened probes at fixed margin $g$ and housekeeping
   rate $\sigma>0$. Here $s_0=\sigma/(2g)$ and $\rho=\sqrt{s_0/(1+s_0)}$.
6. **[Emergence](06_emergence_and_lockin.md).** The reversible three-label
   example with exponentiated gap $5^5 7^7/6^{12}$ and the comparison of
   slow-mode share with Gaussian closure and two-step memory defects.
   Section 6B gives the escape exponent for a factored cubic drift and
   explicit pulse, scar and Hopf certificates for the capped inhibitor.
   Section 6C pairs the open profile with finite Euler-product bounds
   on inversion tails and second moments uniform in both the particle
   and vacancy counts. The comparison concerns these particular
   formulas and combinations. Data processing,
   birth–death passage sums, Liénard theory, the TASEP matrix ansatz and
   Gaussian $q$-binomial identities are classical.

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
29. Tu, Y., Shimizu, T. S., & Berg, H. C. (2008). *Modeling the chemotactic response of Escherichia coli to time-varying stimuli*. Proc. Natl. Acad. Sci. USA, 105(39), 14855–14860. [doi:10.1073/pnas.0807569105](https://doi.org/10.1073/pnas.0807569105)
30. Shinar, G., & Feinberg, M. (2010). *Structural sources of robustness in biochemical reaction networks*. Science, 327(5971), 1389–1391. [doi:10.1126/science.1183372](https://doi.org/10.1126/science.1183372)
31. Harada, T., & Sasa, S.-i. (2005). *Equality connecting energy dissipation with a violation of the fluctuation-response relation*. Phys. Rev. Lett., 95(13), 130602. [doi:10.1103/PhysRevLett.95.130602](https://doi.org/10.1103/PhysRevLett.95.130602)
32. Sahai, A., & Mitter, S. (2006). *The necessity and sufficiency of anytime capacity for stabilization of a linear system over a noisy communication link—Part I: Scalar systems*. IEEE Trans. Inf. Theory, 52(8), 3369–3395. [doi:10.1109/TIT.2006.878169](https://doi.org/10.1109/TIT.2006.878169)
33. Pomeau, Y. (1982). *Symétrie des fluctuations dans le renversement du temps*. J. Phys. France, 43(6), 859–867. [doi:10.1051/jphys:01982004306085900](https://doi.org/10.1051/jphys:01982004306085900)
34. Cao, Y., Wang, H., Ouyang, Q., & Tu, Y. (2015). *The free-energy cost of accurate biochemical oscillations*. Nat. Phys., 11(9), 772–778. [doi:10.1038/nphys3412](https://doi.org/10.1038/nphys3412)
35. Marsland, R., III, Cui, W., & Horowitz, J. M. (2019). *The thermodynamic uncertainty relation in biochemical oscillations*. J. R. Soc. Interface, 16(154), 20190098. [doi:10.1098/rsif.2019.0098](https://doi.org/10.1098/rsif.2019.0098)
36. Zhang, M., Sweeney, W., Hsu, C. W., Yang, L., Stone, A. D., & Jiang, L. (2019). *Quantum noise theory of exceptional point amplifying sensors*. Phys. Rev. Lett., 123(18), 180501. [doi:10.1103/PhysRevLett.123.180501](https://doi.org/10.1103/PhysRevLett.123.180501)
37. Chen, C., Jin, L., & Liu, R.-B. (2019). *Sensitivity of parameter estimation near the exceptional point of a non-Hermitian system*. New J. Phys., 21(8), 083002. [doi:10.1088/1367-2630/ab32ab](https://doi.org/10.1088/1367-2630/ab32ab)
38. Glauber, R. J. (1963). *Time-dependent statistics of the Ising model*. J. Math. Phys., 4(2), 294–307. [doi:10.1063/1.1703954](https://doi.org/10.1063/1.1703954)
39. Derrida, B., Evans, M. R., Hakim, V., & Pasquier, V. (1993). *Exact solution of a 1D asymmetric exclusion model using a matrix formulation*. J. Phys. A: Math. Gen., 26(7), 1493–1517. [doi:10.1088/0305-4470/26/7/011](https://doi.org/10.1088/0305-4470/26/7/011)
40. Kolomeisky, A. B., Schütz, G. M., Kolomeisky, E. B., & Straley, J. P. (1998). *Phase diagram of one-dimensional driven lattice gases with open boundaries*. J. Phys. A: Math. Gen., 31(33), 6911–6919. [doi:10.1088/0305-4470/31/33/003](https://doi.org/10.1088/0305-4470/31/33/003)
41. Hoel, E. P., Albantakis, L., & Tononi, G. (2013). *Quantifying causal emergence shows that macro can beat micro*. Proc. Natl. Acad. Sci. USA, 110(49), 19790–19795. [doi:10.1073/pnas.1314922110](https://doi.org/10.1073/pnas.1314922110)
