# Eighth-order elementary Raman observable convergence — 22 October 2026

## Scope and normalization

The **existing elementary Raman** common-envelope model is
\[
V=b^\dagger F+bF^\dagger,\quad
F=a_S^\dagger a_p+a_p^\dagger a_{aS},\quad
U=\exp(-i\epsilon V),\quad \epsilon^2=2G_{\rm eff}.
\]
We take a vibrational vacuum, \(c_S=c_A=1\), identical resonant temporal
envelopes, and negligible dephasing *during* the interaction.
These are fixed-input convergence checks, **not reoptimizations**.
They do not apply to delayed-pulse finite-\(T_2\) dynamics.

The optical output-number moments are evaluated through **eighth order** in
\(\epsilon\), using vibration-resolved Kraus coefficients, exact rational
normal-ordering coefficients, and 70-digit Gaussian Wick contractions.
With \(A_k\) and \(B_k\) defined by
\(\langle N_{aS}\rangle_{\rm out}=\sum_k\epsilon^k A_k\)
and \(\langle N_{aS}^2\rangle_{\rm out}=\sum_k\epsilon^k B_k\),
the variance coefficient at order six is
\[
v_6=B_6-2A_0A_6-2A_2A_4.
\]
Thus interaction-generated noise is evaluated at the **same order as the
signal**, without replacing the output-number variance by the variance of
the perturbative mean shift.

The convergence quantities are \(r_S=\epsilon^6 A_6/S_{[4]}\),
\(r_V=\epsilon^6 v_6/V_{[4]}\), and
\(r_{\rm SNR}=\mathrm{SNR}_{[6]}/\mathrm{SNR}_{[4]}-1\).
The diagnostic \(\Lambda_\psi=\epsilon^2\langle F^\dagger F\rangle_\psi\)
measures the first-order interaction amplitude but is **not a rigorous
bound** on these observable remainders.

## Selected numerical results at G_eff=10^-12

| State | N_total | Lambda | abs(r_S) | abs(r_V) | abs(r_SNR) |
|---|---:|---:|---:|---:|---:|
| Optimized coherent | 100 | 4.58e-9 | 2.92e-16 | 6.91e-21 | 2.92e-16 |
| Recovered archived six-gate (20-dB gates) | 100 | 1.42e-8 | 7.51e-17 | 6.71e-24 | 7.51e-17 |
| Saved Bloch–Messiah (16-dB supermodes) | 10000 | 2.86e-5 | 5.91e-17 | 8.11e-22 | 5.91e-17 |
| Saved anti-Stokes squeezed | 100000 | 2.83e-3 | 5.67e-15 | 3.21e-20 | 5.67e-15 |
| Saved anti-Stokes squeezed | 1000000 | 0.283 | 5.65e-13 | 7.21e-17 | 5.65e-13 |
| Coherent reference | 1000000 | 0.444 | 2.57e-10 | 5.90e-13 | 2.56e-10 |

For the same states, the **eighth-order corrections are smaller** than
the sixth-order corrections. Even the \(10^6\)-photon anti-Stokes-only
squeezed candidate has \(|\delta S^{(8)}|/|S_{[4]}|\simeq 9.09\times10^{-21}\)
at this benchmark G. A large \(\Lambda_\psi\) and small measured-number
corrections can coexist because the first-order phonon excitation norm
need not measure the backaction error in the optical number observable.

The six-gate N=100 state is the *recovered October 19 20-dB-gate* family
after an anti-Stokes-mode phase rotation (see N100_ARCHIVED_OPTIMUM_RECOVERY.md);
it is **not** the separate matched-16-dB six-gate entry in the thesis
table. The saved \(10^6\)-photon anti-Stokes squeezed sample comes from the
high-photon pilot and is **not** certified globally optimal. Input-state
families and squeezing constraints differ among rows, so the table is
a convergence check, not a fair architecture ranking.

## Independent finite-Fock-space verification

We compared the perturbative optical mean and variance to a sparse
four-mode propagator \(\exp(-i\epsilon V)\) in a truncated tensor Fock
space, with dimensions \(10,10,10,8\) for pump, Stokes, anti-Stokes,
and vibration. The captured initial coherent-state norm exceeded
\(0.9999999998\). In the unseeded coherent case with occupations
\((0.3,0.5,0)\) and \(\epsilon=0.1\), the absolute signal error was
\(5.77\times10^{-8}\) at fourth order and \(4.40\times10^{-10}\)
at sixth order. In the seeded coherent case with occupations
\((0.4,0.5,0.25)\) and \(\epsilon=0.1\), the variance error fell
from \(8.35\times10^{-8}\) to \(2.06\times10^{-10}\).
Residuals follow the expected next-order scaling to the point at which
finite-Fock cutoffs begin to matter.

## What we can and cannot conclude

The numerical tests strongly support fourth-order predictions of
the **anti-Stokes signal, output variance, and SNR for the specific fixed
optical states tested** at \(G_{\rm eff}=10^{-12}\).
They do not demonstrate full unitary/operator-norm convergence,
uniform validity over squeezed photon-number tails, nor robustness
of the optimization against higher-order changes for *all* Gaussian
states. The \(10^6\) regime remains conditional on these finite-order
observable checks, and neither its SNR nor its inferred integration
time is established as experimentally feasible.

Changes in coupling, pulse shapes, vibrational bath dynamics, mode
structure, detection/collection efficiency, or total-photon resource
normalization require a fresh validation.

## Reproduction

Run, within this study directory:

    python high_order_raman_convergence.py

This source implements the exact-rational, high-precision
eighth-order optical observable evaluation. Candidate Gaussian
parameters are taken from
loss_aware_optimal_parameter_vectors.csv (T=1 rows).
The classical coherent reference is independently allocated.
The 100-photon archived six-gate candidate and its phase convention
are documented in N100_ARCHIVED_OPTIMUM_RECOVERY.md.

The thesis version of the summary is in the subsection
"Perturbative validity at large photon number" of
Final_Thesis_elementary_Raman_study.tex. No changes were
made to Final_Thesis_main.tex.
