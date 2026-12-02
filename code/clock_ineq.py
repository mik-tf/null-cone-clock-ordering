"""Fock-truncation kill test: operator clock inequality  tau_hat >= F_eps(ell_hat)  at finite N (the one-mode paper, Conjecture 2).

Same model as the one-mode paper (see paper9_core.py, a verbatim copy of its model, F_eps and bracket), but built SPARSE on the
Fock basis of total occupation <= nbig (dimension C(N+nbig,N)) instead of the product basis K^N:
  * linear forms Delta_k and squares Delta_k^2 are built as sparse matrices on occupation <= nbig+2 and restricted to
    occupation <= nbig (so products are correctly truncated, as in the one-mode paper);
  * tau (6 or nq point Gauss-Legendre per cell, exp by spectral calculus), ell = sum |Delta_k|, F_eps(ell) likewise,
    all in the big space (dense hermitian eigh of dimension D);
  * Rayleigh-Ritz of  Op = tau - F(ell)  on occupation <= nsub (lowest eigenpairs), slack = lowest eigenvalue.
Also: vacuum slack, and optional adversarial states (random Gaussian-like/superposition) evaluated on Op.
Usage: python3 -I clock_ineq.py N eps kappa nbig nsub [nq] [outjson]
Threads: set OMP/OPENBLAS_NUM_THREADS in the environment (default 2).
"""
import os, sys, json, time, itertools
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "2")
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.sparse as sp
from scipy.linalg import eigh
import paper9_core as pc

def basis(N, nmax):
    """occupation tuples with sum <= nmax, sorted by total occupation (so a lower nmax is a leading block)."""
    out = []
    for tot in range(nmax + 1):
        # compositions of tot into N parts
        def rec(i, left, cur):
            if i == N - 1:
                out.append(tuple(cur + [left])); return
            for x in range(left + 1):
                rec(i + 1, left - x, cur + [x])
        rec(0, tot, [])
    return out

def mode_ops(N, nmax):
    """sparse q_m, p_m (hermitian) on occupation <= nmax."""
    B = basis(N, nmax); idx = {b: i for i, b in enumerate(B)}; D = len(B)
    qs, ps = [], []
    for m in range(N):
        rows, cols, vals = [], [], []
        for b, i in idx.items():
            if b[m] + 1 <= nmax and sum(b) + 1 <= nmax:
                c = list(b); c[m] += 1; j = idx[tuple(c)]
                rows.append(j); cols.append(i); vals.append(np.sqrt(b[m] + 1))   # a^dagger
        adag = sp.csr_matrix((vals, (rows, cols)), shape=(D, D)); a = adag.T.tocsr()
        qs.append(((a + adag) / np.sqrt(2)).tocsr()); ps.append(((a - adag) / (1j * np.sqrt(2))).tocsr())
    return B, qs, ps

def linear_ops(mod, N, nbig):
    """dense Delta_k and Delta_k^2 on occupation <= nbig (products formed on nbig+2, then restricted)."""
    B2, qs, ps = mode_ops(N, nbig + 2)
    D = len(basis(N, nbig)); L = mod['L']; M = mod['M']
    R = []
    for m in range(N): R += [qs[m], ps[m]]
    Dl, D2 = [], []
    for k in range(M):
        S = sum(L[k, i] * R[i] for i in range(2 * N)).tocsr()
        Dl.append(S[:D, :D].toarray()); D2.append((S @ S)[:D, :D].toarray())
    return Dl, D2, D

def fun(A, f):
    w, U = eigh(A)
    return (U * f(w)) @ U.conj().T

def build(N, eps, kappa, nbig, nq=6, log=print):
    M = 2 * N; eta = kappa * eps ** 2
    mod = pc.model(M, eps, eta); Fc = pc.Fclock(eps); h = mod['h']
    Dl, D2, D = linear_ops(mod, N, nbig)
    log(f"  dim={D}")
    xg, wg = np.polynomial.legendre.leggauss(nq)
    tau = np.zeros((D, D), complex); Xacc = np.zeros((D, D), complex)
    for k in range(M):
        t0 = k * h
        for x, w in zip(xg, wg):
            s = (x + 1) / 2 * h
            tau += eps * (w * h / 2) * np.exp(t0 + s) * fun(Xacc + D2[k] * s / (4 * h * h), np.exp)
        Xacc = Xacc + D2[k] / (4 * h)
        log(f"  cell {k+1}/{M} done")
    ell = sum(fun(d, np.abs) for d in Dl)
    Fl = fun(ell, Fc)
    return tau, ell, Fl, mod, Fc

def analyse(N, eps, kappa, nbig, nsub_list, nq=6, nev=3, seed=20261127, nrand=0, log=print):
    t0 = time.time()
    tau, ell, Fl, mod, Fc = build(N, eps, kappa, nbig, nq, log)
    Op = tau - Fl
    res = dict(N=N, eps=eps, kappa=kappa, nbig=nbig, nq=nq, dim=Op.shape[0], vac_slack=float(Op[0, 0].real),
               vac_tau=float(tau[0, 0].real), vac_F=float(Fl[0, 0].real), runs=[])
    herm = float(np.abs(Op - Op.conj().T).max())
    res['hermiticity_err'] = herm
    rng = np.random.default_rng(seed)
    for ns in nsub_list:
        d = len(basis(N, ns)); sub = Op[:d, :d]
        sub = (sub + sub.conj().T) / 2
        w, U = eigh(sub)
        r = dict(nsub=ns, dsub=d, lam_min=float(w[0]), lam=[float(x) for x in w[:nev]],
                 ground_weights_by_occ=None)
        occ = np.array([sum(b) for b in basis(N, ns)]); g = np.abs(U[:, 0]) ** 2
        r['ground_weights_by_occ'] = [float(g[occ == o].sum()) for o in range(ns + 1)]
        # adversarial: random superpositions of the lowest 3 eigvecs and random low-occupation states
        if nrand:
            best = np.inf
            for _ in range(nrand):
                v = rng.normal(size=d) + 1j * rng.normal(size=d)
                v *= np.exp(-occ / rng.uniform(1, 4)); v /= np.linalg.norm(v)
                best = min(best, float((v.conj() @ sub @ v).real))
            r['min_random_state'] = best
        res['runs'].append(r)
    res['seconds'] = time.time() - t0
    return res

if __name__ == "__main__":
    N = int(sys.argv[1]); eps = float(sys.argv[2]); kappa = float(sys.argv[3])
    nbig = int(sys.argv[4]); nsub = [int(x) for x in sys.argv[5].split(",")]
    nq = int(sys.argv[6]) if len(sys.argv) > 6 else 6
    out = sys.argv[7] if len(sys.argv) > 7 else None
    print(f"N={N} eps={eps} kappa={kappa} nbig={nbig} nsub={nsub} nq={nq}", flush=True)
    res = analyse(N, eps, kappa, nbig, nsub, nq, nrand=200, log=lambda s: print(s, flush=True))
    for r in res['runs']:
        print(f"RESULT N={N} eps={eps} kappa={kappa} nbig={nbig} nsub={r['nsub']} nq={nq} lam_min={r['lam_min']:.9g} "
              f"vac_slack={res['vac_slack']:.9g} min_random={r.get('min_random_state', float('nan')):.6g} "
              f"herm={res['hermiticity_err']:.2e} sec={res['seconds']:.0f}", flush=True)
    if out:
        json.dump(res, open(out, "w"), indent=1)
