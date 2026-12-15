# Data conventions

Files copied from the combined-paper data directory retain their original bytes. See ../provenance/paper-data.json.

- matched_gate20_BM40_2026_10_23.csv: five principal equal-envelope six-gate state vectors, dB gate strengths and fractional coherent seed coordinates.
- squeezing_cap_heatmaps_2026_10_23.csv: 180 independent cap-grid candidates; dimensionless squeezing strengths and absolute coherent seed coordinates.
- antiStokes_only_20dB_reference.csv: restricted anti-Stokes-only reference.
- integration_time_vs_loss_N100_20dB.csv and integration_time_vs_loss_N10000_20dB.csv: fixed-state quantum vs reoptimized coherent SNR and target-three acquisition time.
- sequential_counts.csv: inherited sequential count benchmark; unseeded controls in this table do not have the full matched photon budget.
- principal_high_order_convergence_snapshot.csv: 40-row parsed snapshot of the December 14 convergence calculation. Regenerate data/principal_high_order_convergence.csv with code/check_principal_high_order.py for full precision; snapshot numbers are rounded to the parser's floating-point representation. The small difference columns were calculated at high precision before export, not by subtracting the rounded SNRs.

The original thesis datasets are preserved in ../archive/thesis_equal_envelope/. Reproduction scripts may rewrite recheck result files; the input archives should not be edited.
