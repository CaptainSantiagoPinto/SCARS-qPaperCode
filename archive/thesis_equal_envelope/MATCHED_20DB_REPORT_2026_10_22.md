# Elementary Raman comparison: matched 20 dB (October 22, 2026)

The dissertation file `Final_Thesis_elementary_Raman_study.tex` now uses **20 dB maximum individual six-squeezer gate strength AND 20 dB maximum final effective squeezed-supermode strength**. The separate conditions matter because cascaded gates may produce an effective supermode with more squeezing than any single gate.

## Model and objective

* Symmetric elementary Raman vertices: `F = a_S^† a_p + a_p^† a_aS`, and `H / ħ = r(b^†F + bF^†)`.
* Initially unexcited vibration; equal resonant pulses; negligible vibrational dephasing during the interaction; `G_eff = r²/2 = 1e-12`.
* SNR is **net anti-Stokes output mean-number change / sqrt(output photon-number variance)**, computed to fourth order in the elementary interaction. This is not an optimization of a Gaussian optical moment alone.
* All coherent and squeezing-generated photons count in the total mean optical photon number. Classical reference SNR was independently optimized per budget.
* This is a multistart local-search comparison, not a certified global optimization, and it does not include optical loss or technical detector noise.

## Feasible candidates

| Total photons | Six-gate eta | BM achievable bound |
| ---: | ---: | ---: |
| 10 | 3.1307 | 3.1307 |
| 100 | 1.9848 | 1.9848 |
| 1,000 | 1.3287 | 1.3287 |
| 10,000 | 1.8552 | 1.8552 |
| 100,000 | 2.7091 | 2.7091 |

For the BM column, the verified six-gate candidates were converted into exactly equivalent Bloch–Messiah states. These are physically attainable **lower bounds** on the performance of the larger BM family, **not** independently optimized BM maxima. The equal columns do not establish equivalence of the two architectures at their true optima.

The previously reported approximately threefold six-gate result at N_total=100 used a 20-dB individual gate but an effective squeezed-supermode strength around 25.9 dB. That state is excluded from this comparison because it violates the **separate** 20-dB effective-supermode limit.

## Files

* `matched_20dB_revalidated_2026_10_22.csv`: photon budget, six-gate and BM SNRs, candidate state vectors, gate allocation, squeezing checks and interaction smallness diagnostics.
* `antiStokes_only_20dB_reference.csv`: independently reoptimized reference for the incremental six-gate comparison.
* `plot_matched_20dB.py`: Python source for all four plots, using ReportLab (`pip install reportlab`).
* `../../figures/SCARS_optimum/elementary_raman_20db_python_plots.pdf`: four-page vector figure export. Pages 1–4 correspond to the matched enhancement plot, gate allocations, incremental gain and absolute SNR.

The thesis includes PDF pages through `\includegraphics[page=...]` rather than drawing these plots with TikZ.

Historical LaTeX label IDs containing `16dB` were deliberately retained to preserve references, but the text and data in that section now consistently use 20 dB.

The full thesis was not compiled end-to-end as part of this update.
