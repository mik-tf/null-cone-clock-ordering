"""Vacuum slack and lowest eigenvalue of tau_K - F(ell_K), Fock-truncated clock inequality.
usage: trunc_vacuum_scan.py eps kappa nq K1,K2,... [N=1]   (uses build() of clock_ineq.py unchanged)"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import clock_ineq as ci
from scipy.linalg import eigh
eps = float(sys.argv[1]); kap = float(sys.argv[2]); nq = int(sys.argv[3])
N = int(sys.argv[5]) if len(sys.argv) > 5 else 1
for K in [int(x) for x in sys.argv[4].split(',')]:
    tau, ell, Fl, mod, Fc = ci.build(N, eps, kap, K, nq, log=lambda s: None)
    w, U = eigh(ell); Op = tau - Fl
    lm = eigh(Op, eigvals_only=True, subset_by_index=[0, 0])[0]
    lm10 = eigh(Op[:11, :11], eigvals_only=True, subset_by_index=[0, 0])[0]
    print(f"N={N} eps={eps} kappa={kap} K={K} nq={nq} vac_tau={tau[0,0].real:.6g} vac_F={Fl[0,0].real:.6g} vac_slack={Op[0,0].real:.6g} "
          f"lam_min_full={lm:.6g} lam_min_n10={lm10:.6g} ell_top={w[-1]:.4g}", flush=True)
