"""Certify (python-flint balls) that the vacuum slack tau_K - F(ell_K) is NEGATIVE, N=1.
usage: trunc_vacuum_certify.py eps kappa K [n_gl] [m_sub]
Certified statement (about the operators defined by the double-precision data eps, kappa, L of the one-mode paper's core model):
  UB  >= <e0| tau_K |e0>  (exact integral eps*int e^t exp(Xi_K(t)) dt, composite Gauss-Legendre + rigorous remainder)
  LB  <= <e0| F(ell_K) |e0>  (F = true D_max inverse, from interval dmax; spectral calculus through a rigorous
                              residual/defect certificate of float eigenpairs, Frobenius Lipschitz stability)
  slack <= UB - LB < 0.
Assumptions stated in the output: D_max increasing in tau (so F = D_max^-1 is increasing, F(0)=1-eps); L diagonal."""
import os, sys, math, time, numpy as np
T0 = time.time()
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import clock_core as pc
from scipy.linalg import eigh
from flint import arb, acb, arb_mat, acb_mat, ctx
ctx.prec = 220
eps = float(sys.argv[1]); kap = float(sys.argv[2]); K = int(sys.argv[3])
NGL = int(sys.argv[4]) if len(sys.argv) > 4 else 10
MSUB = int(sys.argv[5]) if len(sys.argv) > 5 else 16
mod = pc.model(2, eps, kap * eps ** 2); h = mod['h']; L = mod['L']
assert L[0, 1] == 0 and L[1, 0] == 0, "L must be diagonal (then Delta_k^2 = L_kk^2 q^2 or p^2)"
EPS = arb(eps); H = arb(h)
D = K + 1
# ---------- exact operators in arb ----------
def ladder(n):
    a = acb_mat(n, n)
    for m in range(1, n): a[m - 1, m] = acb(arb(m).sqrt())
    return a
a2 = ladder(D + 2); ad2 = a2.transpose()
r2 = arb(2).sqrt()
q2 = (a2 + ad2) * acb(1 / r2)                       # q = (a+a^dag)/sqrt2 on K+2 levels
p2 = (a2 - ad2) * acb(0, -1 / r2)                  # p = (a-a^dag)/(i sqrt2)
def restrict(M, n):
    out = acb_mat(n, n)
    for i in range(n):
        for j in range(n): out[i, j] = M[i, j]
    return out
Lc = [acb(arb(float(L[k, k]))) for k in range(2)]
S = [(q2 if k == 0 else p2) * Lc[k] for k in range(2)]  # Delta_k on K+2 levels (k=0 -> q, k=1 -> p)
Dl = [restrict(S[k], D) for k in range(2)]
Dsq = [restrict(S[k] * S[k], D) for k in range(2)]    # P Delta_k^2 P
def to_real(M):
    A = arb_mat(D, D)
    for i in range(D):
        for j in range(D):
            z = M[i, j]; assert z.imag == 0, "Delta^2 must be real"
            A[i, j] = z.real
    return A
D2 = [to_real(m) for m in Dsq]
def fro_ub(M):
    s = arb(0)
    for z in M.entries(): s += z.abs_upper() ** 2
    return float(s.sqrt().upper())
def tof(M):
    return np.array([[complex(float(M[i, j].real.mid()), float(M[i, j].imag.mid())) for j in range(M.ncols())] for i in range(M.nrows())])
def fromf(Y):
    n, m = Y.shape
    out = acb_mat(n, m)
    for i in range(n):
        for j in range(m): out[i, j] = acb(arb(float(Y[i, j].real)), arb(float(Y[i, j].imag)))
    return out
def ct(M): return M.conjugate().transpose()
def refine(A, Y, lam, iters=5):
    """Newton refinement in ball arithmetic: rotate by X_ij = R_ij/(lam_j-lam_i), R = Y^* A Y, then a Newton-Schulz
    step toward unitarity. Nothing here is trusted: eig_cert recomputes residual and defect afterwards."""
    I = acb_mat(D, D)
    for i in range(D): I[i, i] = acb(1)
    for it in range(iters):
        R = ct(Y) * A * Y
        lam = [arb(R[i, i].real.mid()) for i in range(D)]
        X = acb_mat(D, D)
        for i in range(D):
            for j in range(D):
                if i != j:
                    den = lam[j] - lam[i]
                    if abs(float(den.mid())) > 1e-9: X[i, j] = R[i, j] / acb(den)
        Y = (Y + Y * X).mid()
        G = ct(Y) * Y
        T = (I * acb(3) - G) * acb(arb(1) / 2)
        Y = (Y * T).mid()
    return Y, lam
def eig_cert(A):
    """float eigh + ball Newton refinement of the exact acb matrix A; return Y (acb), Lam (float, rounded), eta bound
    on ||A - Yu Lam Yu^*||_F (Yu = unitary polar factor of Y), delta bound on ||Y - Yu||_F."""
    Af = tof(A); Af = (Af + Af.conj().T) / 2
    lam, Yf = eigh(Af)
    Y, lamb = refine(A, fromf(Yf), [arb(float(x)) for x in lam])
    Lm = acb_mat(D, D)
    for i in range(D): Lm[i, i] = acb(lamb[i])
    R = A * Y - Y * Lm
    rho = fro_ub(R)
    E = ct(Y) * Y
    for i in range(D): E[i, i] = E[i, i] - 1
    delta = fro_ub(E)
    lamF = math.sqrt(sum(float(x.mid()) ** 2 for x in lamb)) * (1 + 1e-12)
    eta = rho + (fro_ub(A) + lamF) * delta
    return Y, lamb, lamF, eta, delta, rho
# ---------- (A) rigorous ell_hat and bound ||ell_true - ell_hat||_F ----------
ellhat = acb_mat(D, D); eta1 = 0.0; info = []
for k in range(2):
    Y, lam, lamF, eta, delta, rho = eig_cert(Dl[k])
    info.append((k, rho, delta))
    eta1 += math.sqrt(2) * eta + 3 * lamF * delta
    Ab = acb_mat(D, D)
    for i in range(D): Ab[i, i] = acb(abs(lam[i]))
    ellhat = ellhat + Y * Ab * ct(Y)
print("step A: (k, residual, defect)", info, "eta1=%.3e" % eta1, flush=True)
# ---------- (B) float eigendecomposition of ell_hat ----------
Z, Th, ThF, eta2, delta2, rho2 = eig_cert(ellhat)
ellmax = float(Th[-1].mid())
print("step B: ell_hat top eigenvalue %.6g, residual %.3e defect %.3e eta2=%.3e" % (ellmax, rho2, delta2, eta2), flush=True)
# ---------- F lower bounds from interval dmax ----------
def dmax_ub(x):
    """upper bound of D_max(tau), tau=(1-eps)+10^x, x arb exact; interval bisection on alpha."""
    tau = (1 - EPS) + arb(10) ** x
    lam0 = tau / EPS; Lam = (1 / EPS).log()
    beta = lambda al: (lam0 * (1 - al) / al) / (1 - lam0 * (1 - al) / al)
    f = lambda al: (beta(al) * (1 / (1 - al)).log() - al * (1 + beta(al)).log()) / (al + beta(al)) - Lam
    lo = lam0 / (1 + lam0) * (1 + arb(10) ** -30); hi = 1 - arb(10) ** -30
    lo = arb(lo.mid()); hi = arb(hi.mid())     # exact endpoints
    flo, fhi = f(lo), f(hi)
    assert flo.upper() < 0 or flo.lower() > 0
    assert (flo.upper() < 0 and fhi.lower() > 0) or (flo.lower() > 0 and fhi.upper() < 0), "no certified sign change"
    neg_lo = flo.upper() < 0
    for _ in range(300):
        mid = arb(((lo + hi) / 2).mid()); fm = f(mid)
        assert fm.upper() < 0 or fm.lower() > 0
        if (fm.upper() < 0) == neg_lo: lo = mid
        else: hi = mid
        if (hi - lo) < arb(10) ** -30 * hi: break
    al = lo.union(hi)
    b = beta(al)
    return 2 * (al * b).sqrt() / (al + b) * ((1 + b) / (1 - al)).log()
def F_lo(l):
    """rigorous lower bound of F(l): largest tau on the grid with certified D_max(tau) <= l (D_max increasing)."""
    best = 1 - EPS
    lo, hi = arb(-9), arb(36)
    if not (dmax_ub(lo).upper() <= arb(l)): return best
    for _ in range(60):
        mid = arb(((lo + hi) / 2).mid())
        try: d = dmax_ub(mid); ok = d.upper() <= arb(l)
        except AssertionError: ok = False
        if ok: lo = mid
        else: hi = mid
    return (1 - EPS) + arb(10) ** lo
CAP = float(os.environ.get("CAP", "1e40"))
w = 0.125; J = int(math.ceil(ellmax / w)) + 2
taus = [1 - EPS]
for j in range(1, J + 1):
    t = F_lo(j * w)
    taus.append(max(t, taus[-1], key=lambda z: float(z.mid())))
    if float(taus[-1].mid()) > CAP: J = j; break     # cap m at ~CAP: keeps the Lipschitz constant (hence eta*Lip) small; m <= F still holds
dts = [taus[j] - taus[j - 1] for j in range(1, J + 1)]
Lip = max(float(d.upper()) for d in dts) / w
mmax = float(taus[-1].upper())
print("F grid: F_lo(ell=%g)=%s  Lip(m)=%.3e  mmax=%.3e" % (J * w, taus[-1].str(8), Lip, mmax), flush=True)
def m_of(x):
    v = taus[0]
    for j in range(1, J + 1):
        r = (x - j * w) / w
        c = 0 if float(r.mid()) <= 0 else (1 if float(r.mid()) >= 1 else r)
        v += dts[j - 1] * c
    return v
mv = [m_of(t) for t in Th]
Ssum = arb(0)
for i in range(D):
    z = Z[0, i]; Ssum += (z.real ** 2 + z.imag ** 2) * mv[i]
Slow = (Ssum.lower() if hasattr(Ssum, 'lower') else Ssum)
sq = max(0.0, math.sqrt(max(float(Ssum.lower()), 0)) - math.sqrt(mmax) * delta2)
LB = sq ** 2 - Lip * (eta1 + eta2)
# ---------- (C) vacuum tau upper bound ----------
Dnorm = [fro_ub_r for fro_ub_r in [0.0, 0.0]]
def fro_real(M):
    s = arb(0)
    for z in M.entries(): s += z.abs_upper() ** 2
    return float(s.sqrt().upper())
def norm2_ub(M):
    # symmetric real matrix: ||M||_2 <= max absolute row sum (rigorous, sqrt(||M||_1 ||M||_inf))
    best = 0.0
    for i in range(M.nrows()):
        r = arb(0)
        for j in range(M.ncols()): r += abs(M[i, j]).upper()
        best = max(best, float(r.upper()))
    return best
N2 = [norm2_ub(D2[k]) for k in range(2)]
print("||Delta_k^2||_2 <= row-sum bounds", N2, flush=True)
Bk = [D2[k] * (1 / (4 * H * H)) for k in range(2)]
Bn = [N2[k] / (4 * h * h) + 1 for k in range(2)]                    # ||B'||, B' = D2/(4h^2) + I
Xacc = arb_mat(D, D)
def wsum(n):
    return n
tot_val = arb(0); tot_rem = 0.0
from math import factorial, exp, log
C_n = (factorial(NGL) ** 4) / ((2 * NGL + 1) * factorial(2 * NGL) ** 3)
nodes = [arb.legendre_p_root(NGL, k, True) for k in range(NGL)]
Xn = 0.0
for k in range(2):
    t0 = arb(k) * H
    A0 = Xacc.copy() if hasattr(Xacc, 'copy') else Xacc
    for sub in range(MSUB):
        a_ = H * sub / MSUB; b_ = H * (sub + 1) / MSUB; width = b_ - a_
        val = arb(0)
        for (x, wt) in nodes:
            s = a_ + (x + 1) * width / 2
            Mx = Xacc + Bk[k] * s
            for i in range(D): Mx[i, i] = Mx[i, i] + (t0 + s)
            val += wt * (Mx.exp()[0, 0])
        tot_val += val * width / 2
        lam_ub = Xn + float((t0 + b_).upper()) + float(b_.upper()) * Bn[k] if False else None
        lam_ub = Xn + float((t0 + b_).upper()) + float(b_.upper()) * (Bn[k] - 1)
        rem = C_n * float(width.upper()) ** (2 * NGL + 1) * Bn[k] ** (2 * NGL) * exp(lam_ub)
        tot_rem += rem
    Xacc = Xacc + D2[k] * (1 / (4 * H)); Xn += N2[k] / (4 * h)
UB = float((EPS * tot_val).upper()) + float(EPS) * tot_rem
print("t=%.0fs" % (time.time() - T0)); print("tau vac: quadrature %s, remainder bound %.3e (n=%d, m=%d per cell), UB=%.8g" % ((EPS * tot_val).str(12), float(EPS) * tot_rem, NGL, MSUB, UB), flush=True)
slack_ub = UB - LB
print("CERT K=%d eps=%g kappa=%g: vac tau <= %.8g ; vac F(ell) >= %.8g ; slack <= %.8g ; NEGATIVE=%s" % (K, eps, kap, UB, LB, slack_ub, slack_ub < 0))
