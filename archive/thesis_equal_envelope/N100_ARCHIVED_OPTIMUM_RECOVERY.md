# Recovered archived six-gate optimum: elementary Raman \(N_{\rm tot}=100\)

**Supersedes the earlier sampled value 2.312 and the initial 1.022.**
On 22 October 2026, the original October 19 Gaussian optimum was located in
\`G1e-12_architecture_optimized_results.csv\` (archived in the user's file library). 
The exact displacement and six squeezing phases were recovered.

## Exact original optical state (effective four-operator model)

\(N_{\rm tot}=100,\;G=10^{-12},\;\eta_{\mathrm{old}}=2.9927626187381184\),
\(N_{\rm sq}=96.71559993687409\),
\(N_{\rm coh}=3.284400063125915\).

Coherent occupations:
\[
n_{p,\rm coh}=2.2582219664116745,\quad
n_{S,\rm coh}=1.0261774231209573,\quad
n_{aS,\rm coh}=6.735932828781294\times 10^{-7}.
\]

Six gate strengths \((R_1,R_2,R_{21},R_3,R_{31},R_{32})\) in dB:
\[
(20,\;5.354368249351167,\;8.693176498817387,\;
8.952185205158757\times10^{-5},\;
0.0019911624582654,\;0.0038769501685472).
\]

Corresponding six squeezing phases in radians:
\[
(0.00003938520445404482,\;0.057315843054304,\;
0.0286636410374653,\;-3.0719971520943057,\;
-0.0285628483852667,\;0.00002672337119642492).
\]
Pump coherent fraction \(f_p=0.6875600980832657\), coherent anti-Stokes
fraction \(\log_{10}f_{aS}=-6.688058304108256\), and Stokes/anti-Stokes
displacement phases \((\theta_S,\theta_{aS})
=(0.0286343267649882,-0.028639119369312)\).

## Essential simulator bug

The first new \`gaussian_architectures.py\` had a **different Bogoliubov
composition ordering** (left-multiplied transformations rather than the original
right-composed fixed Heisenberg substitution) **and incorrectly swapped the
pump and Stokes single-mode parameter indices in the final two steps**.
It was therefore not preparing the same six-gate states, even when the
squeezing strengths happened to match.

The original \`scars_gaussian.py\` uses the transformation sequence
\((aS),(p,aS),(S,aS),(p,S),(p),(S)\), with
\[
U'\!=UA+VB^*,\qquad V'\!=UB+VA^*.
\]
This is now restored in \`gaussian_architectures.py\` on main.

## Phase convention across Raman Hamiltonians

The original unchanged state gave a negative mean anti-Stokes Raman change
under the microscopic Hamiltonian's chosen elementary vertex phase, so its
positive-gain SNR was zero. A relative **pi phase rotation of the entire
anti-Stokes mode** (NOT merely its coherent displacement) restores constructive
interference. In the six-gate circuit this amounts to shifting
\(\phi_{31}\), \(\phi_{32}\), and \(\theta_{aS}\) by \(\pi\).
A direct full-mode covariance rotation yields the same Gaussian moments.

With the rotated full optical state, for the equal-resonant-pulse,
vibrational-vacuum, zero-dephasing fourth-order elementary Raman model:
\[
S=1.053312455204678\times10^{-11},\quad
V=2.091925431050671\times10^{-5},\quad
\mathrm{SNR}=2.302947936684691\times10^{-9},\quad
\eta=2.9916514015668243.
\]
This is essentially the old \(\eta=2.9927626\) without further optimization.
A 14-start local refinement initiated from the old vector and neighboring
perturbations yielded a **converged local candidate**
\[
\eta=2.993694404026216,\quad
\mathrm{SNR}=2.3045206226921694\times10^{-9},\quad
S=4.882067784334904\times10^{-13},\quad
V=4.487933490924629\times10^{-8}.
\]
This corresponds to an ideal time to accumulated SNR=3 of approximately
671.25 years at an 80 MHz independent-shot repetition rate. It is a
local candidate, not a certified global maximum or feasible prediction.

The original optically prepared state also has
\(2G\langle F^\dagger F\rangle=1.4180561250508817\times10^{-8}\)
after the phase correction; this passes a basic weak-event diagnostic,
but does not prove global perturbative convergence.

## Consequences

* **No demonstrated decrease** from \(\eta\simeq 2.993\) to \(1.02\)
  or \(2.31\) due to using the elementary Raman Hamiltonian.
* The original heat map and earlier six-gate comparison curves should
  **not** be called global maxima: optimizer convergence and the
  Gaussian-state generator mismatch invalidate that interpretation.
* Recalculate the entire \(G,N_{\rm tot}\) scan and remaining six-gate
  curves with this corrected circuit mapping, consistent coupling-phase
  convention, an independently optimized coherent reference, warm starts
  from archived optima, and multistart convergence diagnostics.
* The current microscopic calculation is still restricted to identical
  resonant pulses and negligible vibrational dephasing during the pulse.
  Optical losses and experimental feasibility require independent validation.

The executable \`test_original_six_gate_optimum.py\` preserves a numerical
regression test against this recovered original preparation.
