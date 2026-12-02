"""Verbatim copy of dmax, Fclock, model from the one-mode paper's code/shear_clock_quantum.py (same F_eps and same bracket model).
Copied so this directory is self contained; do not edit."""
import numpy as np, mpmath as mp
from scipy.linalg import schur
mp.mp.dps = 40

def dmax(tau, eps):
    """Theorem 1 of article D (closed form), as in shear_clock_deeper.py."""
    tau, eps = mp.mpf(tau), mp.mpf(eps)
    lam0, Lam = tau/eps, mp.log(1/eps)
    def beta_of(al):
        r = lam0*(1-al)/al
        return r/(1-r)
    def f(al):
        b = beta_of(al)
        return (b*mp.log(1/(1-al)) - al*mp.log(1+b))/(al+b) - Lam
    lo, hi = lam0/(1+lam0)*(1+mp.mpf(10)**-30), 1-mp.mpf(10)**-30
    flo, fhi = f(lo), f(hi)
    assert flo*fhi < 0, (tau, eps, flo, fhi)
    for _ in range(200):            # bracketing bisection (real arithmetic only)
        al = (lo+hi)/2; fa = f(al)
        if fa*flo > 0: lo, flo = al, fa
        else: hi = al
        if hi-lo < mp.mpf(10)**-34*hi: break
    al = (lo+hi)/2
    b = beta_of(al)
    return 2*mp.sqrt(al*b)/(al+b)*mp.log((1+b)/(1-al))

class Fclock:
    """F_eps(D) = inverse of D_max, tabulated; log(tau-(1-eps)) interpolated in log D; beyond the table
    log tau extrapolated linearly in D^2 (Phi ~ 4 Lambda ln tau)."""
    def __init__(self, eps, npts=400):
        self.eps = eps
        xs = []; Ds = []
        for x in np.linspace(-9, 40, npts):       # stop where the 1e-30 bracket can no longer hold the root
            try: Ds.append(float(dmax((1-eps) + mp.mpf(10)**x, eps))); xs.append(x)
            except AssertionError: break
        xs = np.array(xs); taus = [(1-eps) + 10.0**x for x in xs]
        self.lD, self.lx = np.log(Ds), xs*np.log(10.0)
        from scipy.interpolate import CubicSpline
        self.spl = CubicSpline(self.lD, self.lx)
        D0 = Ds[0]; self.D0 = D0
        self.c_lo = 10.0**xs[0]/(D0**2/(4*np.log(1/(eps*D0**2))))   # small-excess law constant
        self.D2a, self.D2b = Ds[-2]**2, Ds[-1]**2
        self.lt2a, self.lt2b = np.log(taus[-2]), np.log(taus[-1])
    def __call__(self, D):
        D = np.asarray(D, float); out = np.empty_like(D)
        lo = D <= 1e-300
        out[lo] = 1 - self.eps
        Dm = np.where(lo, 1.0, D); lD = np.log(Dm)
        sm = (~lo) & (lD < self.lD[0])
        out[sm] = (1 - self.eps) + self.c_lo*Dm[sm]**2/(4*np.log(1/(self.eps*Dm[sm]**2)))
        mid = (~lo) & (~sm) & (lD <= self.lD[-1])
        out[mid] = (1 - self.eps) + np.exp(self.spl(lD[mid]))
        hi = (~lo) & (lD > self.lD[-1])
        sl = (self.lt2b - self.lt2a)/(self.D2b - self.D2a)
        out[hi] = np.exp(self.lt2b + sl*(Dm[hi]**2 - self.D2b))
        return out

def model(M, eps, eta):
    """Increment bracket B ([Delta_j, Delta_k] = i B_jk) and L with Delta = L r, r = (q1,p1,q2,p2,...), [q,p] = i,
    r the Williamson modes of sum Delta_k^2."""
    Lam = np.log(1/eps); h = Lam/M
    v = eps*np.exp(h*np.arange(M+1))
    c = np.sign(np.subtract.outer(np.arange(M+1), np.arange(M+1)).T)/np.outer(v, v)   # sgn(k-j)/(v_j v_k)
    Dm = np.zeros((M, M+1))
    for k in range(M):
        Dm[k, k+1], Dm[k, k] = 1, -1
    B = eta*Dm @ c @ Dm.T
    T, O = schur(B, output='real')
    blocks, k = [], 0
    while k < M:
        if k+1 < M and abs(T[k+1, k]) > 1e-14*np.abs(T).max():
            s = T[k, k+1]
            cols = (O[:, k], O[:, k+1]) if s > 0 else (O[:, k+1], O[:, k])
            blocks.append((abs(s), cols)); k += 2
        else:
            blocks.append((0.0, (O[:, k],))); k += 1
    L = []
    for s, cols in blocks:
        if s == 0.0:
            raise RuntimeError("degenerate bracket: central element")
        L += [np.sqrt(s)*cols[0], np.sqrt(s)*cols[1]]
    L = np.array(L).T                     # M x 2N
    assert np.allclose(L @ np.kron(np.eye(M//2), [[0, 1], [-1, 0]]) @ L.T, B, atol=1e-12*np.abs(B).max())
    return dict(M=M, eps=eps, eta=eta, h=h, v=v, B=B, L=L, s=[b[0] for b in blocks])

