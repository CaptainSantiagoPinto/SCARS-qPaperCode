# Matched 16 dB elementary Raman recheck — 22 October 2026

The thesis file Final_Thesis_elementary_Raman_study.tex now uses the five rows and the full candidate state vectors in matched_16dB_revalidated_2026_10_22.csv.

## Model and constraints

The working Hamiltonian is H_I / (hbar r) = b† F + b F†, with F = a_S† a_p + a_p† a_aS, an initially unexcited vibration, identical resonant pulses, and r² = 2 G_eff. Here G_eff = 10^-12. Both anti-Stokes number change and the variance of the **output photon number** are evaluated through fourth order in the elementary Raman vertex using fourth_order_engine.py. This is not optimization of a quartic moment or the variance of a signal-shift operator.

The incident optical photon budget includes squeezing photons and coherent photons. The fixed-order six-gate circuit is D S_p S_S S_pS S_SaS S_paS S_aS acting on vacuum (the rightmost squeezer acts first). Every six-gate operation must be <=16 dB and every final effective squeezed supermode must be <=16 dB. The Bloch–Messiah family has the same effective-supermode cap. The coherent reference is independently reoptimized at each photon budget.

## Starting points and results

The recheck searched near the prior approximate-model six-gate strengths, phases and displacement allocations at all five photon budgets, with a full-mode anti-Stokes phase rotation to align with the microscopic vertex convention. These warm starts were supplemented by perturbed, phase-aligned, anti-Stokes-only and random starts. The earlier Bogoliubov gate-order/index correction is retained.

Selected feasible candidates from the fourth-order model (eta = SNR_quantum / SNR_optimized_coherent):

| Total photons | Six gates | Bloch–Messiah |
|---:|---:|---:|
| 10 | 3.0642 | 3.0642 |
| 100 | 1.4782 | 1.4783 |
| 1,000 | 1.2925 | 1.2930 |
| 10,000 | 1.8496 | 1.8498 |
| 100,000 | 2.7081 | 2.7081 |

The Bloch–Messiah values use independently refined local candidates when a higher one was found, and otherwise an exact Takagi/Bloch–Messiah decomposition of the feasible six-gate candidate. This ensures the larger Gaussian family cannot appear numerically worse than the nested six-gate family.

The archived near-eta=3 state at N=100 remains valid under the corrected fourth-order Raman Hamiltonian after rotating the complete anti-Stokes optical mode. **It does not satisfy this matched 16-dB comparison**: one gate was 20 dB and the final effective supermode was approximately 25.9 dB. In contrast, the new 16-dB six-gate N=100 value is approximately 1.478.

At large budgets, the sampled six-gate preparations can retain additional pump–Stokes squeezing, but their SNR advantage over separately optimized anti-Stokes-only squeezing is marginal. These gate allocations are not unique, and all values are best-sampled feasible local points, not certified global optima.

## Verification

With numpy and scipy installed, run the script verify_matched_16dB_2026_10_22.py from this directory. It reads the saved CSV and recomputes all five candidate pairs, checking output SNR, interaction-smallness diagnostic, total photon number, and squeezing bounds. It uses the checked-in fourth_order_engine.py and gaussian_architectures.py. The verification script does **not** rerun the multi-start optimizer or guarantee global optimality.

No full end-to-end thesis PDF compilation was performed as part of this study.
