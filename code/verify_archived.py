#!/usr/bin/env python3
"""Fixed-state checks against archived cap and loss data; no reoptimization."""
from pathlib import Path
import numpy as np
import pandas as pd
from fourth_order_engine import signal_variance
from gaussian_architectures import prepared_state, six_squeezer_state

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
G = 1e-12

def principal_state(row):
    x = np.fromstring(row.six_phase_and_coherent_vector, sep=";")
    n, m = six_squeezer_state(x[:6] * np.log(10) / 20, x[6:12])
    c = row.N_total - np.trace(n).real
    fp, fa = x[12], 10**x[13]
    alpha = np.sqrt(c * np.array([fp*(1-fa), (1-fp)*(1-fa), fa]))
    alpha = alpha * np.exp(1j * np.array([0, x[14], x[15]]))
    return alpha, n, m

def check_caps():
    df = pd.read_csv(DATA / "squeezing_cap_heatmaps_2026_10_23.csv")
    rows = []
    for row in df.itertuples(index=False):
        x = np.fromstring(row.optimizer_parameters, sep=";")
        st = prepared_state(row.N_tot, row.family, x)
        if st is None:
            raise ValueError(f"Nonfeasible archived state: {row.N_tot}, {row.family}, {row.squeezing_cap_dB}")
        out = signal_variance(st, G)
        rel = out["snr"] / row.candidate_SNR - 1
        rows.append(dict(N=row.N_tot, family=row.family, cap=row.squeezing_cap_dB,
                         snr_relerr=rel))
    result = pd.DataFrame(rows)
    assert len(result) == 180
    assert np.max(np.abs(result.snr_relerr)) < 1e-7
    result.to_csv(DATA / "cap_grid_reproduced.csv", index=False)
    print("Cap grid: ", len(result), "states; max relative error", np.max(np.abs(result.snr_relerr)))

def check_loss():
    df = pd.read_csv(DATA / "matched_gate20_BM40_2026_10_23.csv")
    rows = []
    for total in (100, 10000):
        alpha, n, m = principal_state(df.loc[df.N_total == total].iloc[0])
        loss = pd.read_csv(DATA / f"integration_time_vs_loss_N{total}_20dB.csv")
        for row in loss.itertuples(index=False):
            T = row.transmission
            st = (np.sqrt(T)*alpha, T*n, T*m)
            out = signal_variance(st, G)
            mu_in = abs(st[0][2])**2 + st[1][2,2].real
            mu_out = mu_in + out["signal"]
            var_det = T*T*out["variance"] + T*(1-T)*mu_out
            snr = T*out["signal"] / np.sqrt(var_det)
            rows.append(dict(N=total, loss_dB=row.loss_dB,
                             snr_relerr=snr / row.SNR_six - 1))
    result = pd.DataFrame(rows)
    assert np.max(np.abs(result.snr_relerr)) < 1e-7
    result.to_csv(DATA / "loss_reproduced.csv", index=False)
    print("Fixed quantum loss:", len(result), "points; max relative error", np.max(np.abs(result.snr_relerr)))

if __name__ == "__main__":
    check_caps()
    check_loss()
