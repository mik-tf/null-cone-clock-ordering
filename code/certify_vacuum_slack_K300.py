"""Certificate wrapper (Table 3, K=300 row): runs trunc_vacuum_certify.py 0.1 1 300 34 1 in ball arithmetic
(python-flint, Arb) and prints its CERT line as JSON, so the check can compare the certified bounds exactly.
usage: python3 -I certify_vacuum_slack_K300.py
Prints JSON {K, eps, kappa, tau_ub, F_lb, slack_ub, negative, seconds}; only seconds varies between runs.
Exit code 0 iff the certified vacuum slack upper bound is negative."""
import os, re, sys, json, time, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = ["0.1", "1", "300", "34", "1"]
t0 = time.time()
r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "trunc_vacuum_certify.py"), *ARGS],
                   capture_output=True, text=True, cwd=HERE)
pat = re.compile(r"^CERT K=(\d+) eps=(\S+) kappa=(\S+): vac tau <= (\S+) ; vac F\(ell\) >= (\S+) ; "
                 r"slack <= (\S+) ; NEGATIVE=(True|False)$")
m = None
for line in r.stdout.splitlines():
    m = pat.match(line.strip()) or m
if r.returncode != 0 or m is None:
    sys.stderr.write(r.stderr[-2000:]); print(json.dumps({"error": "no CERT line", "rc": r.returncode})); sys.exit(1)
out = {"K": int(m.group(1)), "eps": m.group(2), "kappa": m.group(3), "tau_ub": m.group(4), "F_lb": m.group(5),
       "slack_ub": m.group(6), "negative": m.group(7) == "True", "seconds": round(time.time() - t0)}
print(json.dumps(out, indent=1))
sys.exit(0 if out["negative"] and float(out["slack_ub"]) < 0 else 1)
