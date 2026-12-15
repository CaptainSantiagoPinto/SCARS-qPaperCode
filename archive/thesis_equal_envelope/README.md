# Elementary Raman equal-pulse study — 21 October 2026

This directory preserves the elementary Raman computation separately from the dissertation's previously optimized **effective-operator** results. All work is on the \`main\` branch; \`Final_Thesis_main.tex\` now restores the causal response in Eq. \`eq:general_temporal_coupling\`.

## Microscopic model and time integrals

Take an initially unexcited vibrational mode and
\[
H_I(t)/\hbar=b^\dagger F(t)+bF^\dagger(t),\quad
F(t)=g_S(t)a_S^\dagger a_p+g_A^*(t)a_p^\dagger a_A.
\]
The causal correlation is
\[
C_v(t_2-t_1)=e^{-(t_2-t_1)/T_2-i\Omega_R(t_2-t_1)},\quad t_2>t_1.
\]
The optical beating factors in the vertex functions compensate the carrier on Raman resonance. For identical normalized, real Gaussian temporal envelopes of width \(\sigma\),
\[
f(t)=\frac{e^{-t^2/(2\sigma^2)}}{\sqrt{2\pi}\sigma},\quad
K=\int_{t_2>t_1}f(t_2)C_v(t_2-t_1)f(t_1)\,dt_1dt_2
=\frac12 \mathrm{erfcx}\bigl(\sigma/T_2+i\sigma\Delta\bigr),
\]
where \(\Delta=\Omega_R-\omega_{\mathrm{beat}}\). Thus \(K=1/2\) for a resonant, undephased vibration. More generally, \(G_{ij;kl}\) is the ordered double integral involving *pathway-dependent* vertex factors \(R_{kl}(t_2)\) and \(P_{ij}(t_1)\). Equal pulses do not imply equal coefficients for unlike processes.

For the demonstrative symmetric-vertex convention, \(r_S=r_A=\sqrt{2G}\), with \(G=10^{-12}\) denoting the *resonant forward causal coupling* in the zero-dephasing limit: \(G_{\mathrm{forward}}=Kr_Sr_A=G\). Consequently the loss coefficient is \(2\mathrm{Re}(K)|r_A|^2=2G\), **not \(G\)** for these particular assumptions. This factor is model-dependent.

## Consistent second-order mean AND noise

Let \(F=r_Sa_S^\dagger a_p+r_Aa_p^\dagger a_A\). The reduced optical Heisenberg map to second order, for any observable \(X\), is
\[
\Delta\langle X\rangle=(K+K^*)\langle F^\dagger X F\rangle
-K\langle F^\dagger F X\rangle-K^*\langle XF^\dagger F\rangle.
\]
The leading signal is
\[
S^{(2)}=-2\operatorname{Re}(K)|r_A|^2\langle (N_p+1)N_A\rangle
-2\operatorname{Re}[K r_A^*r_S\langle O_F\rangle],
\quad O_F=a_A^\dagger a_S^\dagger a_p^2.
\]
The optical phase is selected so the interference term is positive. Define \(T\) by the same operator-valued drift and \(N=N_A\). The second-order output variance is
\[
V_{\mathrm{out}}^{(2)}=V_{\mathrm{in}}+
2\operatorname{Cov}_{\mathrm{sym}}(N,T)
+2\operatorname{Re}(K)|r_A|^2\langle (N_p+1)N_A\rangle.
\]
The final positive term is interaction-induced anti-Stokes counting noise and must not be omitted.

The script validates \(K(0,0)=1/2\), the coherent-state formula
\[
S_{\mathrm{coh}}^{(2)}=2G[n_p\sqrt{n_Sn_A}-(n_p+1)n_A]
\]
for the selected positive-gain phase, and \(V_{\mathrm{out,coh}}=n_A+S_{\mathrm{coh}}^{(2)}+O(G^2)\).

## Reproduce

Install \`numpy\`, \`scipy\`, \`matplotlib\`. From this directory run:

\`\`\`bash
python elementary_raman_pilot.py
\`\`\`

This creates \`generated/classical_baseline.csv\`, \`generated/twin_mode_pilot.csv\`, and two PNG *diagnostic* figures.

## Limitations / validation gates before thesis replacement

1. The script is a **leading second-order microscopic pilot**, not the complete fourth-order forward/reverse CARS theory. For exactly zero anti-Stokes occupation, the first nonzero spontaneous CARS output is generally fourth order and is not included here.
2. The squeezed-input comparison is **one illustrative \(D S_{S,A}\)** preparation with classical coherent-allocation fractions, **not** the independently optimized six-squeezer or Bloch–Messiah state. The coherent baseline is an exploratory SLSQP result with explicit anti-Stokes coherent seed floor \(10^{-4}\) photons. Local optima and floor dependence remain to be tested.
3. Near cancellation of the coherent mean, a signed enhancement ratio has a pole. Inspect the actual means and mask these regions when creating publication figures; a large ratio is not an SNR advantage.
4. \(G=10^{-12}\) is a normalization choice for the **causal effective coefficient**. Calibrate the elementary time integrals to a sample and geometry before using absolute SNRs or integration-time claims as predictions.
5. Fully replacement-ready figures and tables require the **fourth-order signal / sufficiently high-order variance**, unconstrained or justified finite-seed benchmarks, convergence checks on restarts and photon numbers, and independently recomputed six-squeezer/Bloch–Messiah optimizations. Do not silently substitute these pilot plots for the existing dissertation plots.


## Saved exploratory outputs on main (not substitutions in the thesis)

- \`classical_baseline_pilot.csv\`: independently optimized coherent allocations at fixed seed floor.
- \`matched_modal_signal_pilot.svg\`: equal-modal-occupation *signed* leading-signal ratios for a Stokes/anti-Stokes two-mode-squeezed pilot. The $N=3$ curve is stopped before its coherent denominator changes sign.
- \`twin_mode_snr_pilot.svg\`: pilot squeezed-state SNR relative to the coherent optimum; coherent fractions are carried over instead of quantum-state reoptimization.
- \`bm_second_order_exploratory.py\`, \`bm_second_order_exploratory_pilot.csv\`, and \`bm_second_order_pilot.svg\`: a **16-real-parameter**, 16-dB-capped pure-Gaussian Bloch--Messiah search with only **three** starts per photon budget. These are candidate points, not certified optima; the $N=10$ selected candidate did not satisfy the optimizer convergence criterion.
- \`bm_integration_time_pilot.csv\`: idealized integration-time scaling for these same sampled BM states, assuming 80 MHz, no loss, no drift and no other noises.
- \`gaussian_temporal_overlap.csv\`: normalized suppression $2\operatorname{Re}(K)=\operatorname{erfcx}(\sigma/T_2)$ for resonant identical Gaussian pulses.

For the Bloch--Messiah study the sampled $(N,\eta_{\mathrm{SNR}})$ pairs are $(3,3.381)$, $(10,3.080)$ and $(100,1.461)$. These numbers are **not** replacements for the full thesis results: they omit microscopic fourth-order CARS terms, use a finite anti-Stokes coherent seed floor, and sample only a small number of starts. The exact single-shot signal and output variance used in the pilot are both perturbative to the same second elementary-coupling order; zero-seed and cancellation regions need a higher-order calculation.


## Independent Fock-space cross-check

Run \`python fock_space_check.py\` to compare the second-order Gaussian signal/variance against \`U=\exp[-ir(b^\dagger F_0+bF_0^\dagger)]\` in a finite four-mode Fock representation. With Fock cutoffs 9/9/9/4, test coherent occupancies $(0.35,0.5,0.25)$ and $(0.7,0.25,0.15)$ and integrated vertex strengths $r=0.025$ and $r=0.0125$. At the first point the mean residual changes from approximately $5.0\times10^{-8}$ to $3.1\times10^{-9}$ when $r$ is halved; the output-variance residual changes from approximately $5.9\times10^{-8}$ to $3.1\times10^{-9}$. This is the expected factor of roughly 16 for an $O(r^4)$ remainder, independently supporting the retained $O(r^2)$ number-noise map. This check applies to the undephased identical-pulse unitary, not to a generic dissipative $T_2$ model.
