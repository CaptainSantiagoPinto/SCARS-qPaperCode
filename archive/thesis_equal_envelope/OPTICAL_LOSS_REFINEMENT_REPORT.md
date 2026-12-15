# Refined anti-Stokes seeding and optical loss — 21 October 2026

This study extends the microscopic fourth-order, equal-pulse elementary Raman calculations. It was performed on the **main** branch without replacing the earlier phenomenological plots. A corresponding **exploratory** subsection and table have been inserted into \`Final_Thesis_main.tex\` under *Exploratory sensitivity to optical loss*.

## Physical model and validity

The interaction is \(H_I(t)/\hbar=r f(t)(b^\dagger F+bF^\dagger)\), where \(F=a_S^\dagger a_p+a_p^\dagger a_{aS}\). We assume initially unexcited vibrational mode, identical normalized resonant pulses and negligible vibrational dephasing over the pulse. The causal two-vertex overlap is \(K=1/2\), giving the effective forward amplitude \(G=r^2/2=10^{-12}\). This is the normalization of a *particular* microscopic equal-vertex model, not a measured universal value.

The quantum signal is the **positive Raman-induced change in anti-Stokes photon number**; noise is the **full output photon-number variance calculated consistently through fourth order in the elementary vertices**, not simply input noise and not the variance of an ad hoc output operator.

The source total mean-photon budget counts coherent displacements plus squeezing-generated photons. Every coherent SNR reference is separately optimized for the same **source** budget and loss assumptions. The constrained state families have distinct squeezing caps (16 dB per Bloch–Messiah supermode and 20 dB for a single anti-Stokes squeezer), so cross-family comparisons are not hardware-equivalent.

## Targeted lossless anti-Stokes fraction

| Source photons | Gaussian family | Refined best-sampled coherent anti-Stokes seed fraction | Quantum / coherent SNR |
| ---: | :--- | ---: | ---: |
| 10,000 | Bloch–Messiah | 1.728% | 1.850 |
| 100,000 | Anti-Stokes-only | 1.762% | 2.708 |
| 1,000,000 | Anti-Stokes-only | 1.769% | 3.977* |

The targeted fractional seed scan from 0.5% to 5% shows a broad local maximum around 1.7%–1.8% for these particular candidates. It also showed why the earlier broad search could miss a slightly better point: warm-starting the unconstrained optimizer from the promising seeded region produces a locally converged solution with an improved objective. The results are **not certified global optima**. *At \(10^6\) photons, the leading elementary event diagnostic is approximately 0.28: the fourth-order approximation is not under secure quantitative control.*

## Optical-loss model

Independent vacuum beam splitters **before** the Raman interaction:
\[
\alpha_j\to\sqrt{T_j}\alpha_j,\quad
N_{jk}\to\sqrt{T_jT_k}N_{jk},\quad
M_{jk}\to\sqrt{T_jT_k}M_{jk}.
\]
For anti-Stokes detection of quantum efficiency \(\eta_d\) **after** the Raman interaction,
\[
S_{\mathrm{det}}=\eta_d S,\qquad
V_{\mathrm{det}}=\eta_d^2V_{\mathrm{out}}
+\eta_d(1-\eta_d)\langle N_{aS}^{\mathrm{out}}\rangle.
\]
The second term is independent vacuum-loss counting noise and is particularly relevant for squeezed fields. The incident anti-Stokes mean is assumed separately calibrated *without reference-calibration uncertainty*. The reported two-stage case uses \(T_p=T_S=T_{aS}=\eta_d=T\). Thus \(T=0.8\) is **80% preparation transmission and another 80% detection efficiency**, not a single overall 80% loss channel.

## Result: loss changes the optimal seed

| Total photons | Transmission at each of two stages | Fixed lossless state: \(\eta_{\rm SNR}\) | Loss-aware reoptimized: \(\eta_{\rm SNR}\) | Reoptimized coherent seed fraction |
| ---: | ---: | ---: | ---: | ---: |
| 10,000 | 100% | 1.847 | 1.850 | 1.728% |
| 10,000 | 90% | 1.323 | 1.383 | 0.593% |
| 10,000 | 80% | 1.104 | 1.207 | 0.314% |
| 10,000 | 50% | 0.847 | 1.008 | 0.055% |
| 100,000 | 100% | 2.708 | 2.708 | 1.762% |
| 100,000 | 90% | 1.502 | 1.634 | 0.352% |
| 100,000 | 80% | 1.180 | 1.349 | 0.168% |
| 100,000 | 50% | 0.861 | 1.057 | 0.036% |

These values are **local-search candidates**, not rigorous global upper bounds. Note that at 50% in both stages the *fixed* lossless states are inferior to the optimized coherent benchmark; reoptimized candidates recover ratios only narrowly above unity. Such small excesses cannot establish a robust laboratory quantum advantage. The large shift of optimal coherent seed upon loss is a substantive reason **not** to reuse the old effective-four-operator loss curves numerically.

In the sampled **loss-aware** model, the \(10^4\)-photon case has an ideal single-shot SNR \(5.94\times10^{-7}\) at \(T=0.8\); the \(10^5\)-photon case has \(2.10\times10^{-5}\). At a hypothetical 80-MHz rate these correspond to about 3.7 days and 4.3 minutes to accumulated SNR = 3, respectively, **only if** statistically independent Raman measurements can be repeated without any losses/noises other than the two modeled pure-loss channels. These are not measured or validated acquisition times.

## Critical limitations and next physical checks

- The two-time correlator \(C_v(\Delta t)=e^{-\Delta t/T_2-i\Omega_R\Delta t}\) has been restored in the thesis, but **finite \(T_2\) and its four-time noise correlations have not been incorporated** in this fourth-order loss study. A consistent vibrational bath/dissipation model is still needed.
- Distributed Raman-medium attenuation, nonuniform optical mode loss, coupling insertion losses, squeezing-source engineering, detector dark counts, pump scattering, spontaneous sample background, and calibration/reference noise are not included.
- The numerical optima are nonconvex local searches. Convergence of the local solver is not proof of global optimality; the set of available Gaussian preparations and phase/frequency conversion may be technologically restrictive.
- The \(10^6\)-photon fourth-order SNR and corresponding ideal acquisition time should **not** be used for quantitative feasibility estimates without a higher-order or nonperturbative convergence study.
- Nominal \(G=10^{-12}\) is not calibrated to a particular Raman analyte, interaction length, pulse envelope, vibrational linewidth, or experimental mode overlap. It must be estimated from \(G_{ij;kl}\) for the experiment.

**Conclusion:** The microscopic loss calculations are a necessary sensitivity check and show that a finite anti-Stokes seed can remain beneficial after loss-aware reoptimization. However, **practical experimental feasibility has not been established**.

## Reproducibility files

- \`fourth_order_engine.py\`: normal-ordered fourth-order elementary Hamiltonian and Gaussian Wick moments.
- \`gaussian_architectures.py\`: three-mode squeezed and Bloch–Messiah state preparation.
- \`optical_loss_reoptimization.py\`: independent coherent reference search, loss channels and loss-aware Gaussian search.
- \`targeted_seed_fraction_scans.csv\`: sampled seed-fraction scans (with local convergence flags).
- \`refined_loss_aware_optima.csv\`: final warm-started local candidates at selected transmissions.
- \`elementary_raman_loss_analysis.csv\`: fixed state versus loss-aware reoptimized SNR ratios.
- \`loss_aware_optimal_parameter_vectors.csv\`: concrete optimizer parameter vectors, including all phases and squeezing settings.
- \`refined_seed_fraction_scan.svg\` and \`loss_aware_snr_comparison.svg\`: review figures.
