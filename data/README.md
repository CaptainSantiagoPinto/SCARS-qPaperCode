# Data conventions

Files copied from the combined-paper data directory retain their original bytes. See ../provenance/paper-data.json.

- matched_gate20_BM40_2026_10_23.csv: five principal equal-envelope six-gate state vectors, dB gate strengths and fractional coherent seed coordinates.
- squeezing_cap_heatmaps_2026_10_23.csv: 180 independent cap-grid candidates; dimensionless squeezing strengths and absolute coherent seed coordinates.
- antiStokes_only_20dB_reference.csv: restricted anti-Stokes-only reference.
- integration_time_vs_loss_N100_20dB.csv and integration_time_vs_loss_N10000_20dB.csv: fixed-state quantum vs reoptimized coherent SNR and target-three acquisition time.
- sequential_counts.csv: original sequential count controls plus the new fixed-budget coherent and unrestricted-Gaussian SNR candidates; the unseeded controls do not use the full matched photon budget.
- sequential_coherent_allocations.csv: modal mean-photon allocations for the occupation-matched, mean-optimized, and best fixed-budget SNR coherent candidates (each at N_tot = 0.2176893).
- principal_high_order_convergence_snapshot.csv: 40-row parsed snapshot of the December 14 convergence calculation. Regenerate data/principal_high_order_convergence.csv with code/check_principal_high_order.py for full precision; snapshot numbers are rounded to the parser's floating-point representation. The small difference columns were calculated at high precision before export, not by subtracting the rounded SNRs.

The original thesis datasets are preserved in ../archive/thesis_equal_envelope/. Reproduction scripts may rewrite recheck result files; the input archives should not be edited.
