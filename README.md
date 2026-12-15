# SCARS-q numerical code

Computational companion to [SCARS-q-paper](https://github.com/CaptainSantiagoPinto/SCARS-q-paper). This private repository separates the numerical work from the manuscript and supplemental LaTeX sources. It contains the current paper evaluators and data, plus the historical equal-envelope study from the [Thesis repository](https://github.com/CaptainSantiagoPinto/Thesis).

## Getting started

Requires Python 3.10+ (recommended) and a working NumPy/SciPy installation.

```bash
git clone https://github.com/CaptainSantiagoPinto/SCARS-qPaperCode.git
cd SCARS-qPaperCode
python -m venv .venv
# Git Bash on Windows:
source .venv/Scripts/activate
# Linux/macOS instead: source .venv/bin/activate
python -m pip install -r requirements.txt
python code/reproduce.py
```

The default reproduction command runs the fourth-order limiting checks, principal-state reevaluation, cap-grid and fixed-state attenuation checks, the pump-only sequential benchmark, and the current figure-generation scripts. These commands evaluate saved states rather than optimize again. Outputs are written to `data/` and `figures/`. To reproduce the higher-order audit and the expensive sequential multistart search, respectively:

```bash
python code/check_principal_high_order.py
python code/optimize_sequential_fixed_budget.py
```

Run `python code/reproduce.py --high-order` to include the eighth-order calculation in the standard workflow. The sequential optimizer is deliberately not in the default workflow because it performs new searches and large-cutoff evaluations. It writes `seq_candidates.json` in the current directory and reports refinement/cutoff values to standard output.

## Layout

| Location | Contents |
| --- | --- |
| `code/` | Current combined-manuscript Python numerical and plotting scripts |
| `data/` | Archived paper inputs and numerical results, including principal Gaussian vectors, cap and loss scans and a 40-row convergence snapshot |
| `figures/` | Generated figures (not the manuscript's hand-drawn schematic or committed PDF files) |
| `archive/thesis_equal_envelope/` | Original Python, CSV and Markdown files from the October 21–23 thesis equal-envelope study; preserved separately |
| `provenance/` | Source repository/path and original Git blob SHA for each copied file |

### Main computational routines

| Script | Purpose |
| --- | --- |
| `code/fourth_order_engine.py` | Fourth-order microscopic equal-envelope Raman signal, variance and SNR; Gaussian Wick contractions |
| `code/gaussian_architectures.py` | Six-gate, Bloch–Messiah and anti-Stokes-only Gaussian covariance construction |
| `code/check_principal_states.py` | Reevaluate the five saved main-table six-gate states |
| `code/verify_archived.py` | Reevaluate saved cap-grid states and fixed quantum inputs under optical loss |
| `code/check_principal_high_order.py` | Exact rational normal-order coefficients and 70-digit second/fourth/sixth/eighth-order moments; four coupling strengths |
| `code/check_sequential_pump_only.py` | Full-unitary pump-only coherent benchmark in conserved photon-number sectors |
| `code/optimize_sequential_fixed_budget.py` | Multistart coherent and pure-Gaussian SNR search plus cutoff checks and restricted-family refinement |
| `code/prepare_figures.py`, `code/letter_plot.py`, `code/plot_sequential.py` | Manuscript comparison, sensitivity, loss-time and sequential count plots |
| `code/plot_diagnostics.py` | Cap-grid, relative loss enhancement and perturbative-convergence figures |

### Historical optimization routines

The following are preserved exactly under `archive/thesis_equal_envelope/`, alongside their original datasets and method reports:

- `reoptimize_fourth_order.py`: local coherent, six-gate, Bloch–Messiah and anti-Stokes-only searches.
- `high_photon_reoptimize.py`: high-photon-number searches and seed-cost analysis.
- `optical_loss_reoptimization.py`: loss-aware optimization.
- `classical_seed_fraction_scan.py`: coherent seed allocation scan.
- `high_order_raman_convergence.py`, `validate_fourth_order_fock.py`, `fock_space_check.py`: earlier perturbative and finite-Fock checks.
- Original plotting scripts, data, and the methodological reports.

For example:

```bash
cd archive/thesis_equal_envelope
python reoptimize_fourth_order.py
python optical_loss_reoptimization.py
```

These are historical research scripts, not a certified replay of every archived optimization trajectory. They retain original paths and imports; some historical plotting scripts require path adaptation or missing helpers (e.g. the original gate-vs-effective plot imports a DB constant not defined in its companion Gaussian module). Use the current plotting scripts for the paper data. No historical scientific parameters have been changed.

## Physics and parameter conventions

**Equal envelope:** vacuum vibration; resonant common real temporal envelope; no vibrational damping/dephasing during the interaction. The generator is b†F + bF†, with F = a_S†a_p + a_p†a_aS, and epsilon² = 2G. The principal benchmark uses G = 1e-12, ideal direct detection and an exactly known baseline. The total photon budget includes displacement and squeezing photons.

**Sequential:** retained quantized pump mode, preparation/readout areas u = 0.05 and v = 0.005, detector efficiency 0.8, independent reference noise and total mean photon budget 0.2176893. The full-unitary sector code and the equal-envelope perturbative code do not use interchangeable SNR or coupling conventions.

**State-vector formats:** the principal six-gate table stores its first six coordinates in dB, followed by six phases, pump fraction, log10 of the seed fraction of the remaining coherent budget, and two optical phases. The cap-grid stores r directly and log10 of the absolute coherent anti-Stokes photon occupation. Mixing these conventions changes the state. The current evaluator and revised manuscript/SI use the same equal-envelope state order (operators act right-to-left): D S_aS S_paS S_SaS S_pS S_p S_S |000>. Its doubled Heisenberg matrix product is T_aS T_paS T_SaS T_pS T_p T_S. The sequential-pulse preparation circuit is a separate state family.

**Loss:** uniform pre-sample loss on all three modes and post-sample loss on anti-Stokes counts. The published loss curves compare fixed quantum states against coherent states reoptimized under loss; they are not the quantum optimum under loss.

## Reproducibility limits

- Archived local solutions are candidates, not globally certified optima. The lowest-budget main-table Gaussian solver flag remains unsuccessful.
- The original sequential count table includes inherited results from a supplied finite-pump manuscript. Its original simulation source was not located in the combined-paper package. The new sector solver is a separate reproducible calculation of the revised fixed-budget comparison.
- The high-order audit checks fixed optical states, not every state visited by an optimizer. Three coherent reference vectors are alternative archived vectors reproducing the reported fourth-order SNR rather than confirmed identical original optimizer vectors.
- The convergence snapshot was imported via a parsed CSV representation and has ordinary floating-point precision in its columns; regenerate the full 25-significant-digit output using the audit script.
- All 77 source files imported from the paper and thesis were verified against their Git blob SHAs at import. The new repository structure and runner are integration work; the full optimization campaigns have not been rerun after migration.
- The manuscript, supplement and their original repository remain separate and unchanged. No publication license has been selected; review authorship and licensing with coauthors before making this private repository public.

## Coauthor merge: independent and archived gate-removal checks

Run `python code/check_sequential_fourth_order.py` to verify all corrected fourth-order sequential mean coefficients in finite conserved sectors. Run `python code/weak_gate_ablation.py` to reproduce the archived-state weak anti-Stokes pair-gate controls; this writes `data/archived_weak_gate_ablation.csv`. The displacement-only refits keep all other squeezing settings fixed and report local candidates. The separate coauthor-supplied independent examples are documented in the revised manuscript supplement; full-precision inputs.json, orders.csv and original independent verification scripts are still needed to replay those calculations exactly.
