# Absolute Raman SNR figure — matched 20-dB squeezing ceiling

This data supersedes the previous plotted points for
\`fig:optimized-six-absolute-snr\` in
\`Final_Thesis_elementary_Raman_study.tex\`. The other manuscript
\`Final_Thesis_main.tex\` is not part of this revision.

## Data and plotted families

- [absolute_snr_matched20dB_results.csv](absolute_snr_matched20dB_results.csv) contains
  total photons, raw SNR, SNR enhancement, full optimized parameter vectors, squeeze budgets
  and convergence flags at \`N_total=10, 100, 1000, 10000, 100000\`.
- [plot_absolute_snr_20dB.py](plot_absolute_snr_20dB.py) creates the Python/Matplotlib PNG
  and PDF versions directly from this CSV.
- [figure_optimized_six_absolute_snr_20dB.tex](figure_optimized_six_absolute_snr_20dB.tex)
  is a PGFPlots rendering of the **same** data, included from the elementary Raman LaTeX
  manuscript. This avoids requiring a binary image upload to Overleaf.
- All input families independently optimize the **positive** Raman-induced
  change in mean anti-Stokes photon number divided by the square root of the
  full elementary fourth-order **output-number variance** at \`G=1e-12\`.
  Reference coherent occupations and relative phases are independently optimized.
- The quantum circuits share the final **20-dB effective squeezed-supermode ceiling**.
  The six-gate circuit additionally has a 20-dB ceiling on **each individual gate**.
  Total photon budgets include the photons created by squeezing. A circuit
  subject only to gate-by-gate limits can have a much stronger *effective*
  squeezed supermode and is **not** a matched-resource comparison.
- Fixed circuit order reproduces the original Heisenberg Bogoliubov sequence,
  including corrected pump and Stokes single-mode parameter indexing.
  Multistart local searches include archived preparations, nearby perturbations,
  anti-Stokes-only starts, random starts and prior-photon solutions. The reported
  points are best-sampled **feasible candidates**, not global-optimality certificates.

## Results

| N photons | coherent SNR | six-gate SNR | Bloch--Messiah SNR | six/coherent | BM/coherent |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 2.434315e-11 | 7.626989e-11 | 7.626989e-11 | 3.133116 | 3.133116 |
| 100 | 7.697915e-10 | 1.530038e-09 | 1.530039e-09 | 1.987601 | 1.987602 |
| 1,000 | 2.434234e-08 | 3.234335e-08 | 3.236216e-08 | 1.328687 | 1.329460 |
| 10,000 | 7.697115e-07 | 1.427996e-06 | 1.428003e-06 | 1.855236 | 1.855245 |
| 100,000 | 2.433434e-05 | 6.592728e-05 | 6.592729e-05 | 2.709228 | 2.709229 |

At \`N=100\`, the original nearly 3-fold candidate prepared using up to
20 dB **per elementary gate** actually has about **25.9 dB effective**
supermode squeezing. Under the **matched effective-supermode cap**, it
is not admissible; the new best sampled enhancement is ~1.99.

All results use the idealized fourth-order, equal-pulse elementary Raman model,
with an initial vibrational vacuum, negligible vibrational dephasing during
the pulse, and no optical losses, backgrounds, dead times, or calibration noise.
At large photon budgets, validity of the fourth-order approximation must be
checked separately; the plot is not an experimentally validated sensitivity
forecast. The two quantum optimizers have nearly the same SNR at these five
budgets, but individual local solver flags do not uniformly report convergence.
