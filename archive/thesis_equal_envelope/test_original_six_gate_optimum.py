#!/usr/bin/env python3
"""Regression test: archived 2026-10-19 N=100 six-gate optimum, G=1e-12.
The original effective-operator state is evaluated under the microscopic
fourth-order Raman engine with an allowed relative aS optical phase rotation.
The entire Gaussian state must rotate (displacement AND intermode covariance),
not just the tiny coherent anti-Stokes displacement.
"""
import numpy as np
from fourth_order_engine import signal_variance
from gaussian_architectures import six_squeezer_state

N=100.
G=1e-12
REFERENCE=7.697915390404653e-10
R_DB=np.array([
    20.,5.354368249351167,8.693176498817387,
    8.952185205158757e-05,0.0019911624582654,0.0038769501685472
])
PHI=np.array([
    3.938520445404482e-05,0.057315843054304,0.0286636410374653,
    -3.0719971520943057,-0.0285628483852667,2.672337119642492e-05
])
FP=0.6875600980832657
LOG10_FA=-6.688058304108256
THETA_S=0.0286343267649882
THETA_A=-0.028639119369312

def state(correct_relative_phase):
    phases=PHI.copy()
    theta_a=THETA_A
    if correct_relative_phase:
        # Equivalent to a pi phase rotation of the entire aS optical mode.
        phases[4]+=np.pi
        phases[5]+=np.pi
        theta_a+=np.pi
    n,m=six_squeezer_state(R_DB/8.686,phases)
    sq=float(np.trace(n).real)
    assert abs(sq-96.71559993687409)<1e-7,(sq,"gate order or label mismatch")
    coh=N-sq
    fa=10**LOG10_FA
    alpha=np.sqrt(coh*np.array([FP*(1-fa),(1-FP)*(1-fa),fa]))
    alpha=alpha*np.exp(1j*np.array([0.,THETA_S,theta_a]))
    return alpha,n,m

def main():
    unrotated=signal_variance(state(False),G)
    corrected=signal_variance(state(True),G)
    ratio=corrected["snr"]/REFERENCE
    print("original unrotated signal",unrotated["signal"])
    print("rotated signal",corrected["signal"])
    print("rotated SNR",corrected["snr"])
    print("rotated eta",ratio)
    assert np.isclose(corrected["snr"],2.302947936684691e-9,rtol=1e-7)
    assert np.isclose(ratio,2.9916514015668243,rtol=1e-7)
    print("PASS: archive state restored and microscopic SNR recovered")
if __name__=="__main__":main()
