# Correction: missing enhancement at \(N_{\rm tot}=100\)

On 22 October 2026, an independent 56-start search of the **same** equal-pulse fourth-order elementary Raman Gaussian six-gate model found a better sample than the earlier nonconverged \(N=100\) run.

| Model/search | \(N_{\rm tot}\) | \(G\) | Six-gate SNR | Optimized coherent SNR | Relative SNR |
|---|---:|---:|---:|---:|---:|
| Earlier phenomenological four-operator model | 100 | \(10^{-12}\) | \(2.30381107349\times10^{-9}\) | \(7.6979412235\times10^{-10}\) | 2.99276 |
| Initial microscopic four-vertex local search | 100 | \(10^{-12}\) | \(7.86617970096\times10^{-10}\) | \(7.69791539040\times10^{-10}\) | 1.02186 |
| **Revised microscopic multistart candidate** | 100 | \(10^{-12}\) | \(1.77990055019\times10^{-9}\) | \(7.69791539040\times10^{-10}\) | **2.31219** |

The initial microscopic solver reported failure to converge; the result near unity was **not** evidence against correlation-enhanced SNR. The new search used a better-scaled objective \(-\mathrm{SNR}_{\mathrm{six}}/\mathrm{SNR}_{\mathrm{coh}}^\star\), 56 starts from sparse and randomized squeezing configurations, L-BFGS-B local searches, and optimized optical phases/allocation. The new candidate is still **not** certified globally optimal.

## Squeezing conventions

The six optical gates are single-mode pump \(R_1\), single-mode Stokes \(R_2\), pump--Stokes \(R_{21}\), single-mode anti-Stokes \(R_3\), pump--anti-Stokes \(R_{31}\), and Stokes--anti-Stokes \(R_{32}\). The simulator allows each gate up to **20 dB** of nominal squeezing with corresponding amplitude \(r\le\ln 10\). Optical preparation is the fixed thesis circuit, not an arbitrary Bloch--Messiah decomposition. A recovered candidate used:

| Gate | dB |
|---|---:|
| \(R_1\) | 14.14982520 |
| \(R_2\) | 8.31386146 |
| \(R_{21}\) | 13.57848649 |
| \(R_3\) | 0 |
| \(R_{31}\) | 1.40005284 |
| \(R_{32}\) | 0.99764049 |

Full 16-real-parameter optimizer vector, in order of six amplitudes, six phases, pump coherent fraction, log10 coherent anti-Stokes seed photons, Stokes and anti-Stokes coherent phases:

\`[1.62905883, 0.95716867, 1.56328103, 0.0, 0.16118704, 0.11485761, -0.10488373, -0.3876538, 2.61054719, -2.16371295, 0.38951858, 2.74163578, 0.77813611, -10.68204306, 2.51953337, 0.95421249]\`.

State diagnostics: total mean photons exactly 100, squeezing-generated photons \(99.9999987984\), coherent anti-Stokes seed \(2.07949\times10^{-11}\), Raman-induced signal \(3.62108518\times10^{-10}\), output variance \(0.04138910227\), leading interaction-event diagnostic \(2G\langle F^\dagger F\rangle \simeq8.71537\times10^{-9}\). This state has essentially the entire source photon budget in squeezing; feasibility and realistic state preparation are **not** established. Its ideal time to accumulated SNR 3 at 80 MHz is about **1125 years**.

The study's \`elementary_raman_six_vs_R3_comparison_N10_to_N1e6.csv\` and its PGFPlots figure were corrected for \(N=100\), retaining the open convergence marker. The earlier 7-by-7 \(G\)-versus-\(N\) heat map is **not** a validated maximum map: most cells received only a few weak local starts, and its grid did not even contain \(N=100\) exactly. The apparently flat \(\eta=1\) regions should not be interpreted as genuine absence of enhancement. It requires a new converged multistart sweep, with seeds continued from neighboring grid points and optimization checkpoints, before thesis inclusion.

The previous approximate-Hamiltonian \(\eta=2.993\) and revised microscopic \(\eta\gtrsim2.31\) are values from *different dynamical approximations*. A difference between them is not, by itself, evidence of a real effect of depletion: global convergence is unproven and the microscopic fourth-order model omits finite-\(T_2\) dynamics.
