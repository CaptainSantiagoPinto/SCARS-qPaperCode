# Fourth-order elementary Raman study — 21 October 2026

This is a **separate, reproducible microscopic calculation on the repository's main branch**. It does not automatically replace thesis figures or their captions. Prior *phenomenological* output-operator optimization results remain unchanged until microscopic optimization and convergence are adequately established.

## Interaction and temporal coupling

The thesis contains the restored causal coupling
\[
G_{ij;kl}=\int_{-\infty}^{\infty}dt_2\int_{-\infty}^{t_2}dt_1\,
R_{kl}(t_2)e^{-(t_2-t_1)/T_2-i\Omega_R(t_2-t_1)}
P_{ij}(t_1).
\]
The working fourth-order implementation is its analytically solvable **identical, resonant pulse, negligible-dephasing limit**, with normalized Gaussian temporal envelopes \(f(t)\) of unit area. Optical beat phases cancel the Raman carrier. Then the causal integral \(K=\int_{t_2>t_1}f(t_2)f(t_1)=1/2\).

For the symmetric elementary vertices,
\[
H_I(t)/\hbar=f(t)[b^\dagger F+bF^\dagger]\,r,\qquad
F=a_S^\dagger a_p+a_p^\dagger a_{aS},\qquad
r^2=2G.
\]
Thus \(G=K r^2\), *not* an independent coefficient multiplying a phenom\-enological number shift. For these specific equal-vertex assumptions the direct anti-Stokes depletion coefficient is \(r^2=2G\).

**Finite vibrational dephasing is not included in the fourth-order optimization.** The specified two-time correlation determines the second-order response but generally does not, without a microscopic Gaussian/Markov bath assumption, uniquely specify all relevant fourth-order noise correlations. The finite-\(T_2\) version therefore requires stating an explicit vibrational bath model or four-time correlation prescription.

## Fourth-order unitary evolution and Kraus operators

For a vibration initially in \(|0_b\rangle\), set \(U=\exp[-ir(b^\dagger F+bF^\dagger)]\).
Keeping terms needed to compute optical expectations through \(r^4\), the vibrational-outcome Kraus operators are
\[
\begin{aligned}
K_0&=1-\frac{r^2}{2}A+\frac{r^4}{24}C,\\
K_1&=-irF+\frac{ir^3}{6}B,\\
K_2&=-\frac{r^2}{\sqrt{2}}F^2,
\end{aligned}
\qquad
A=F^\dagger F,\quad
B=FF^\dagger F+2F^\dagger FF,\quad
C=F^\dagger FF^\dagger F+2(F^\dagger)^2F^2.
\]
For an optical observable \(X\), apply
\(\langle X\rangle_\mathrm{out}
=\sum_{m=0}^2\langle K_m^\dagger X K_m\rangle+O(r^6)\).
The first and second anti-Stokes output number moments use the **same** map, and then the variance is expanded consistently to order \(r^4\). In particular, the interaction-induced counting noise is automatically included; the variance of a mean-shift operator is never substituted for the physical output variance.

For coherent, unseeded anti-Stokes input, the leading signal and variance are
\[
S_\mathrm{CARS}^{(4)}=V_\mathrm{CARS}^{(4)}
=G^2 n_p^2(n_S+1).
\]
This recovers the spontaneous forward CARS term and avoids the spurious zero-SNR/undefined-SNR boundary of an input-only variance calculation.

The engine uses normal-ordering identities and ordered Gaussian Wick moments, so it can evaluate coherent, squeezed, and correlated **Gaussian** optical inputs without truncating their optical Fock basis.

## Validation

Run:
\`\`\`bash
python fourth_order_engine.py
python validate_fourth_order_fock.py
\`\`\`

An independent four-mode sparse-unitary test at small coherent occupations verifies the expected **sixth-order** residual. In the unseeded \((n_p,n_S,n_{aS})=(0.3,0.5,0)\) example, halving the elementary vertex strength from 0.18 to 0.09 reduces the mean error from about \(1.93\times10^{-6}\) to \(3.07\times10^{-8}\) (approximately a factor 63); halving again gives about \(4.82\times10^{-10}\), consistent with \(O(r^6)\). Variance residuals have the same scaling.

## Optimization and saved tables

Run \`python reoptimize_fourth_order.py\` to recompute independently sampled candidates under equal total mean photons. The calculation explores:

* coherent classical benchmark with an anti-Stokes seed as small as \(10^{-30}\) photons (not fixed to \(10^{-4}\));
* ordered six-gate Gaussian circuit, each elementary gate at most 20 dB;
* general pure three-mode Bloch--Messiah state with up to 16 dB **per squeezing supermode**;
* anti-Stokes-only single-mode squeezed state with 20 dB gate limit.

The photon budget counts coherent displacements **plus all squeezing-generated photons**. Positive Raman-induced photon-number changes are maximized, and the corresponding output variance is evaluated through \(r^4\).

* \`fourth_order_seeded_vs_unseeded.csv\`: optimized coherent seeded-SCARS versus coherent unseeded CARS.
* \`fourth_order_reoptimization_candidates.csv\`: all four families, signal-to-noise ratios, enhancement, unverified local convergence flags, and illustrative ideal integration times.
* \`fourth_order_snr_enhancement.svg\`, \`fourth_order_absolute_snr.svg\`: **diagnostic** plots of sampled results.

The local searches are **not certified global optimizations**. Selected Bloch--Messiah fits at \(N=3,100,1000\) and the six-gate fit at \(N=100\) did not meet the solver's success criterion. Numerical fluctuations, minuscule seeds, and nearly flat objective functions necessitate more restarts, finer convergence tolerances and perturbative-validity checks. A larger ratio is not inherently a measurable enhancement.

Integration times are \(\mathrm{shots}=1/\mathrm{SNR}_{1}^{2}\) and \(\mathrm{years}=\mathrm{shots}/(80\,\mathrm{MHz}\times365.25\times24\times3600)\) under **ideal independent-shot averaging**. They exclude dark counts, losses, backgrounds, reference noise, duty cycle, systematic drift and multimode collection limitations.

## What is not established

1. No fourth-order finite-\(T_2\) dissipative-bath optimization has been run.
2. No global-optimality certificate for the six-squeezer or Bloch--Messiah family is available.
3. Some thesis figures concern **only forward quadratic moments** and should be retained as pathway-moment illustrations rather than renamed into complete Raman SNR figures.
4. The manuscript's main numerical optimization figures/tables have **not been overwritten**. The diagnostic tables in this directory are the only currently supported new numerical results.
5. A device-specific calibration of the causal overlap integral is still necessary to interpret the nominal \(G=10^{-12}\) as an experimentally measured coupling.

This is a physical-model correction and reproducibility study, not a direct experimental feasibility claim.
