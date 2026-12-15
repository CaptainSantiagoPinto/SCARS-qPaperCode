# Corrected six-gate Raman SNR heatmap — October 22, 2026

**Data:** [heatmap_optimized_grid_2026_10_22.csv](heatmap_optimized_grid_2026_10_22.csv). This numerical scan supersedes the preliminary 7×7 grid that falsely suggested there was no enhancement near \(\,N_{\rm tot}=100\).

## Setup

The scan uses the fourth-order **elementary** Raman output mean and full output-number variance for identical resonant pulses, an initially unexcited collective vibrational mode, negligible dephasing during the interaction, and the equal-vertex convention \(G=r^2/2\). No optical loss is included in this particular heatmap.

- Optical resource: \(10\le N_{\rm tot}\le10^6\), 11 logarithmically spaced values, explicitly including \(100\).
- Causal coupling: \(10^{-14}\le G\le10^{-4}\), 21 logarithmically spaced values, explicitly including \(10^{-12}\).
- Optimized observable: \(\eta_{\rm SNR}=\mathrm{SNR}_{\rm six}/\mathrm{SNR}_{\rm coherent}^\star\) at the same coupling and total input photons. Coherent reference reoptimized separately at **every** grid point.
- Six-gate family: physical fixed-order \((R_1,R_2,R_{21},R_3,R_{31},R_{32})\); each squeezing operation is restricted to 0–20 dB, with all six squeezing phases, the coherent pump fraction, coherent anti-Stokes fraction, and two displacement phases independently variable. Squeezing photons are included in the budget.
- The original archived October 19 approximate-Hamiltonian six-gate optima (six squeezing strengths, six phases, and coherent displacements) were used as starting configurations. Between archived photon budgets, states were interpolated in \(\log N\) and adjusted to fit the budget.
- Other initializations included random perturbations around the archive, coherent-only, \(R_3\)-only, pump/Stokes-correlated and fully randomized circuit preparations, plus continued solutions from neighboring \(N\) and \(G\) values.
- At each point, ten to fourteen initial configurations were **evaluated**; promising ones were locally refined via L-BFGS-B using the dimensionless objective \(-\mathrm{SNR}_{\rm six}/\mathrm{SNR}_{\rm coherent}^\star\). Results are lower bounds on the best achievable SNR, not proofs of global optimality.

## Principal correction

At \(N_{\rm tot}=100\), \(G=10^{-12}\):

\[
\boxed{\eta_{\rm six}=2.993834397\quad\text{(best sampled local result)}}
\]

This reproduces the near-threefold gain from the archived effective-Hamiltonian calculation, after restoring the old right-composed Bogoliubov gate order and the full anti-Stokes optical-mode phase convention. The initial microscopic value near \(\eta=1.02\) was a numerical-state-preparation/optimization artifact.

At \(G=10^{-12}\), the sampled values for \(N=(10,10^2,10^3,10^4,10^5,10^6)\) are approximately \((3.133,2.994,2.797,2.542,2.830,3.995)\), respectively.

## Strong physical warning for high coupling

**No perturbative-validity line was calculated or drawn**, as requested. The heatmap includes the entire requested formal domain. This does **not** mean that the model is physically valid throughout it.

For **9 of 231** cells, the order-four calculation actually predicts a mean Raman-induced increase in anti-Stokes photons greater than \(N_{\rm tot}\). The microscopic Hamiltonian conserves total optical photon number, so those cells are **manifestly unphysical truncation results**. There are additional high-\(G\) cells exhibiting large ratios caused by nearly vanishing truncated output variance. Values as high as \(1.76\times10^3\) must **not** be interpreted as attainable SNR enhancements. A future perturbative diagnostic or a nonperturbative calculation should delimit the trusted region.

The selected local optimizer returned a success flag at 104 of 231 points; neither a success flag nor its absence certifies the global optimum. Some numerical regions could improve with more starts. The results are conditional on the idealized equal-pulse, zero-dephasing elementary Raman model.

## Numerical columns

The CSV stores per-point \(N_{\rm tot}\), \(G\), enhancement, raw six-gate and coherent SNR, archived-old-state SNR enhancement, output signal and variance, squeezing photon allocation, chosen initializer, convergence flag, number of starts and function evaluations, and the full 16-real-parameter best candidate vector.

Generated figures, scripts, regression checks and archived starting CSV are collected in the conversation artifact \`raman_elementary_six_gate_heatmap_2026-10-22.zip\`. The primary figure uses a logarithmic enhancement color scale; the secondary version saturates above \(\eta=5\) to expose low-coupling structure. Both display every point with **no validity boundary**.

**Do not insert this map as a global or experimental feasibility prediction without separating the formally unphysical part of the grid.**


## Coherent-reference audit (22 October 2026): correction

The first 231-point grid **did reoptimize** the coherent pump and anti-Stokes *photon fractions* independently at every \((G,N_{\rm tot})\) cell (5–6 starts and continuation in \(G\)). However, it fixed the coherent relative phases to \(\theta_S=0,\theta_{aS}=\pi\). This is **not** a complete global coherent optimization.

We independently reran the coherent reference with **all four** variables \((f_p,\log_{10}f_{aS},\theta_S,\theta_{aS})\) free and multiple phase/seed restarts at each of 231 grid points. Results are archived in [heatmap_refined_coherent_reference_2026_10_22.csv](heatmap_refined_coherent_reference_2026_10_22.csv); it preserves the original quantum numerator and reports new coherent reference and corrected enhancement.

Ten cells had coherent-reference improvements exceeding 0.1%, all concentrated in the large-\(G\), large-\(N\) part. Largest tested reference improvement: factor 1.2459, at \(N=10^6,G=10^{-4}\). At \(N=10^6,G=3.1623\times10^{-5}\), the ratio changed from \(\eta=1763.20\) to \(1428.45\). For the weak-coupling \(N=100,G=10^{-12}\) point the change was negligible, and the corrected result remains \(\eta=2.99383\).

**The original CSV/figure enhancement denominator is therefore superseded by the phase-reoptimized version.** The revised denominator is itself a best-sampled local optimization, not a proof of global optimality, especially for physically uncontrolled strong coupling. The quantum numerator has not yet been reoptimized after this denominator correction (which is not mathematically required for locating the optimum in each cell as the denominator is constant within that cell). The high-\(G\) truncation errors, including negative/near-zero formal variances and photon-number violations, remain unresolved. Neither heatmap may be interpreted as an experimentally achievable advantage without a validity analysis.


## Physics and numerical audit: October 22 — do not use high-\(G\) heatmap maxima

After concerns about the implausibly large enhancements, we independently
re-evaluated **all 231 saved best-sampled six-gate states**, decomposing their
fourth-order microscopic output variance as
\(V_{\rm out}^{[4]}=V_{\rm in}+\Delta V^{(2)}+\Delta V^{(4)}\),
and computing the *leading elementary event-weight diagnostic*
\[
\zeta = 2G\langle F^\dagger F\rangle,\qquad
F=a_S^\dagger a_p+a_p^\dagger a_{aS}.
\]
The diagnostic is not a rigorous general perturbative convergence bound;
\(\zeta\ll1\) does not guarantee small higher-order contributions.

The audit is saved in [heatmap_physical_and_numerical_diagnostics_2026_10_22.csv](heatmap_physical_and_numerical_diagnostics_2026_10_22.csv).
A cancellation amplification ratio is reported as
\(\mathcal C=(|V_{\rm in}|+|\Delta V^{(2)}|+|\Delta V^{(4)}|)/|V_{\rm out}^{[4]}|\).

**Findings:**
- 93/231 best-sampled states have \(\zeta\ge 0.1\); 74 have \(\zeta\ge1\).
- 17/231 have variance cancellation ratio \(\mathcal C\ge100\).
- 9/231 predict mean anti-Stokes gain *greater* than the total mean optical photon budget, violating exact photon-number conservation under the elementary Hamiltonian.
- **All 41 cells with a reported enhancement greater than 4 have \(\zeta\ge1\)**, so there is no controlled evidence for these enormous gains.
- At \(G=10^{-8}\), \(N_{\rm tot}=100\), \(\eta\simeq2.99398\) and \(\zeta\simeq1.42\times10^{-4}\). This is consistent with the archived fixed-order qualitative threefold advantage.
- At \(G=10^{-8}\), \(N_{\rm tot}=10^6\), the previously published \(\eta\simeq209.54\) is **spurious**. Here \(\zeta\simeq3061.6\) and the output-variance terms \(7970.361-14404.921+6434.705=0.1452\) undergo a cancellation amplification of \(1.98\times10^5\). Keeping the same optical state but increasing \(G\) by 0.5% gives a *negative* truncated photon-number variance.
- At \(G=10^{-7}\), \(N_{\rm tot}=10^5\), the huge \(\eta\simeq606.7\) comes from variance \(V_{\rm out}^{[4]}\simeq8.5\times10^{-5}\), cancellation amplification \(\simeq7.2\times10^5\), and \(\zeta\simeq466\): again a mathematical artifact.
- The original \(G=10^{-8}\) effective-Hamiltonian six-gate study used a different dynamical approximation and, for archived \(N=100\) and \(1000\) optima, 16 dB gate caps; do not compare numerically without matching both Hamiltonian and hardware resource bounds.

**Disposition:** The earlier full-domain maps remain archived as exploratory visualizations of an **uncontrolled polynomial model**, but their large-\(G\) color values cannot be called physically achievable enhancements or used as global-optimum evidence. This result is **not repaired by reoptimizing the coherent denominator**: the problem is intrinsic to using a fourth-order truncated variance as a global optimization objective where the expansion is invalid.

We have deliberately **not drawn a perturbative boundary** on the map: the proper validity region requires an independent convergence test (e.g., sixth-order or nonperturbative propagation) and must not be chosen post hoc from the apparent enhancement. A clear thesis figure should avoid claiming the implausible maxima until that calculation exists.
