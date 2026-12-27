"""Certificate wrapper (Table 4 / Proposition 7, K=300 row): runs trunc_vacuum_certify.py 0.1 1 300 34 1
100% inside python-flint Arb ball arithmetic, verifies all exact rational threshold inequalities
(tau_ub <= 0.93367967, F_lb >= 7.3914529, slack_ub <= -6.4577733, slack_ub < 0) in exact Fraction arithmetic,
and prints the lossless certificate JSON (including dyadic hex and exact rational endpoints).
usage: python3 certify_vacuum_slack_K300.py
Exit code 0 iff all exact rational threshold checks and negativity hold."""
import json
import os
import subprocess
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
THRESH_TAU_UB = "0.93367967"
THRESH_F_LB = "7.3914529"
THRESH_SLACK_UB = "-6.4577733"
ARGS = [
    "0.1",
    "1",
    "300",
    "34",
    "1",
    "--thresholds",
    f"{THRESH_TAU_UB},{THRESH_F_LB},{THRESH_SLACK_UB}",
]

t0 = time.time()
r = subprocess.run(
    [sys.executable, os.path.join(HERE, "trunc_vacuum_certify.py"), *ARGS],
    capture_output=True,
    text=True,
    cwd=HERE,
)
cert = None
for line in r.stdout.splitlines():
    if line.startswith("CERT_JSON "):
        cert = json.loads(line[len("CERT_JSON "):])

if r.returncode != 0 or cert is None:
    sys.stderr.write(r.stdout[-2000:])
    sys.stderr.write(r.stderr[-2000:])
    print(json.dumps({"error": "certification failed", "rc": r.returncode, "cert": cert}))
    sys.exit(1)

tau_ub_q = Fraction(cert["tau_ub_exact_rational"])
F_lb_q = Fraction(cert["F_lb_exact_rational"])
slack_ub_q = Fraction(cert["slack_ub_exact_rational"])

ok = (
    tau_ub_q <= Fraction(THRESH_TAU_UB)
    and F_lb_q >= Fraction(THRESH_F_LB)
    and slack_ub_q <= Fraction(THRESH_SLACK_UB)
    and slack_ub_q < 0
    and cert.get("negative") is True
)
cert["wrapper_verified_exact_thresholds"] = ok
cert["seconds"] = round(time.time() - t0)
print(json.dumps(cert, indent=1))
sys.exit(0 if ok else 1)
