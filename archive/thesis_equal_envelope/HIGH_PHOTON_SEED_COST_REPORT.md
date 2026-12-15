# High-photon fourth-order elementary Raman study (21 October 2026)

## Assumptions and definitions

The calculation evaluates the **mean and output-number variance through fourth order in the microscopic Raman vertices** for identical resonant preparation/readout pulse envelopes, a vibrational vacuum, and negligible dephasing within the pulse. The forward causal coupling is normalized to \(G=10^{-12}\), so that the equal-vertex convention gives \(r^2=2G\). This is **not** the phenomenological operator used to obtain several earlier thesis optimization figures. The general vibrational correlator and double-time coupling definition have been restored in \`Final_Thesis_main.tex\`, but a finite-\(T_2\) fourth-order dissipative-bath calculation has not been performed.

The photon budget \(N_{\mathrm{tot}}\) counts **both coherent photons and squeezing-generated photons**. The coherent anti-Stokes seed is \(n_{aS}^{(\mathrm{coh})}=|\alpha_{aS}|^2\); the actual input anti-Stokes occupation includes squeezed photons. The benchmark is an independently optimized coherent state at identical total mean photons and nominal \(G\). SNR is the positive net anti-Stokes photon-number change divided by the square root of the output variance.

## High-photon comparison

| Total mean photons | Best sampled family | Candidate SNR | Relative coherent SNR | Coherent anti-Stokes seed | \(2G\langle F^\dagger F\rangle\) | Local solver succeeded? |
| ---: | :--- | ---: | ---: | ---: | ---: | :--- |
| 10,000 | Bloch–Messiah | 1.422e-6 | 1.847 | 172.45 | 2.86e-5 | Yes |
| 100,000 | Anti-Stokes-only squeezing | 6.590e-5 | 2.708 | 1,764.33 | 2.83e-3 | Yes |
| 1,000,000 | Anti-Stokes-only squeezing | 3.058e-3 | 3.977 | 17,885.39 | 2.81e-1 | **No** |

Other sampled architecture results and convergence flags are preserved in \`high_photon_architecture_candidates.csv\`.

**These numbers are exploratory local candidates rather than proven global maxima.** Their relative enhancement alone does not establish experimental detectability. In particular \(2G\langle F^\dagger F\rangle\simeq0.28\) at \(10^6\) photons does not provide a comfortably controlled perturbative expansion; higher orders and microscopic vibrational response could materially change the result. The pure Bloch–Messiah optimization uses a 16-dB **supermode** cap, whereas the six-gate and anti-Stokes-only optimizations use 20 dB per elementary squeezing gate, so raw maxima across families do not represent identical squeezing constraints.

## Cost of a practical coherent anti-Stokes seed

For each total photon budget, one comparison holds the best sampled state's squeezing circuit fixed while reallocating the coherent pump and Stokes photon budget. The **reoptimized** comparison permits the remaining Gaussian variables to change with the imposed coherent seed. The more relevant experimental comparison is usually the latter because different seed powers can require different state preparations.

| Photon budget | Seed photons per pulse | Fixed circuit: retained SNR | Reoptimized: retained SNR |
| ---: | ---: | ---: | ---: |
| 100 | 0.01 | 76.5% | 97.2% |
| 100 | 1 | 63.9% | 77.4% |
| 100 | 10 | 32.3% | 53.9% |
| 1,000 | 1 | 96.0% | 96.0% |
| 1,000 | 10 | 86.4% | 86.6% |
| 10,000 | 1,000 | 60.7% | 73.0% |
| 100,000 | 10,000 | 61.0% | 73.1% |
| 1,000,000 | 100,000 | 61.1% | 73.2% |

Thus **more seeding is not universally harmful**: at \(10^4\) photons the favorable sampled Gaussian state already uses approximately 172 coherent anti-Stokes photons, and at \(10^5\) it uses over 1,700. Increasing the seed *beyond* the favorable region eventually reduces SNR through depletion, counting noise, and reduced pump/Stokes allocation. In the low-photon regime, an input of one or ten anti-Stokes coherent photons can significantly reduce the mathematical advantage, but does not automatically eliminate it.

These percentages are ratios to **best sampled unconstrained candidate**, not independently certified exact optima. If another constrained local search slightly exceeds 100%, that is a search-convergence issue rather than evidence that a constraint improves a global maximum. Rows with no positive-SNR solution from the local optimizer should not be interpreted as formal impossibility theorems.

## Why practical feasibility remains unestablished

At an **ideal hypothetical** 80-MHz repetition rate, the sampled single-shot SNRs above imply times to accumulated SNR = 3 of roughly 15.5 hours, 25.9 seconds, and 0.012 seconds for \(10^4\), \(10^5\), and \(10^6\) photons respectively. The last estimate must **not** be extrapolated as evidence for feasible sensing because its fourth-order truncation is not securely controlled.

Even the smaller ideal times exclude detector dark counts, sample Raman background, pump scatter, collection losses, mode-matching loss, squeezed-state preparation overhead, available bandwidth, phase drift, imperfect reference subtraction, shot correlations, and a sample-calibrated connection between the normalized \(G\) and real interaction strengths.

**The present calculations do not establish practical experimental feasibility.** They show a conditional quantum SNR enhancement and quantify the cost of increasing the coherent anti-Stokes seed *within a specified microscopic model*. Establishing practical feasibility would require (i) a controlled or nonperturbative high-photon treatment, (ii) finite-\(T_2\) noise modeling from a stated vibrational bath, and (iii) a system-specific signal-and-noise budget.

## Reproducibility

- \`high_photon_architecture_candidates.csv\`: 3 photon budgets × 3 Gaussian families.
- \`selected_seed_cost.csv\`: representative fixed and reoptimized seed points.
- \`high_photon_reoptimize.py\`: rerunnable local optimizer to explore these regimes; fresh local starts can return different candidates.
- \`high_photon_snr_enhancement.svg\`, \`anti_stokes_seed_cost.svg\`: review figures; not yet replacement dissertation figures.
- \`Final_Thesis_main.tex\`: exploratory seed-cost table and explicit feasibility limitation under Experimental implications.

The independent numerical working archive also preserves the full seed grid, exact trial parameter vectors, generated PNGs, spreadsheet, and runnable local scripts.
