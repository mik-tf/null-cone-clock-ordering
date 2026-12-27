"""Cross-check (Table 3, K=300 row) in ordinary double precision, independent of the ball-arithmetic certificate:
builds the same Fock-truncated operators with clock_ineq.build (6 point Gauss-Legendre per cell) and evaluates the
vacuum entries of tau_K and F(ell_K) directly. It checks that the double-precision vacuum tau lies below the certified
upper bound 0.93367967, that the double-precision vacuum F(ell) lies above the certified lower bound 7.3914529, and that
the vacuum slack is negative.
usage: python3 -I crosscheck_vacuum_slack_K300.py
Prints JSON {K, eps, kappa, nq, vac_tau_5sig, tau_below_cert_ub, F_above_cert_lb, slack_negative, seconds};
only seconds varies between runs. Exit code 0 iff all three checks hold."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import clock_ineq as ci
EPS, KAP, K, NQ, N = 0.1, 1.0, 300, 6, 1
TAU_UB, F_LB = 0.93367967, 7.3914529
t0 = time.time()
tau, ell, Fl, mod, Fc = ci.build(N, EPS, KAP, K, NQ, log=lambda s: None)
vt, vF = float(tau[0, 0].real), float(Fl[0, 0].real)
out = {"K": K, "eps": EPS, "kappa": KAP, "nq": NQ, "vac_tau_5sig": float("%.5g" % vt),
       "tau_below_cert_ub": vt <= TAU_UB, "F_above_cert_lb": vF >= F_LB, "slack_negative": vt - vF < 0,
       "seconds": round(time.time() - t0)}
print(json.dumps(out, indent=1))
sys.exit(0 if out["tau_below_cert_ub"] and out["F_above_cert_lb"] and out["slack_negative"] else 1)
