"""Certify (python-flint Arb balls, 100% inside arb/fmpq) that the vacuum slack tau_K - F(ell_K) is NEGATIVE, N=1.
usage: trunc_vacuum_certify.py eps kappa K [n_gl] [m_sub] [--json-out PATH] [--thresholds TAU_UB,F_LB,SLACK_UB]

Certified statement (about the exact operators defined by exact rational inputs eps, kappa, with
Lambda = ln(1/eps), h = Lambda/2, B_01 = kappa*(eps^(1/2) - eps + eps^(3/2)), L = sqrt(B_01)*I_2):
  UB  >= <e0| tau_K |e0>     (exact integral eps*int e^t exp(Xi_K(t)) dt, composite Gauss-Legendre + rigorous remainder)
  LB  <= <e0| F(ell_K) |e0>  (F = true D_max inverse, from interval dmax; spectral calculus through a rigorous
                              residual/defect certificate of initial eigenpairs, Frobenius Lipschitz stability)
  SLACK_UB >= UB - LB >= <e0| tau_K - F(ell_K) |e0>.

All error propagation (fro_ub, norm2_ub, Lipschitz constant, sqrt, exp, quadrature remainder,
final subtraction, and exact rational threshold checks) stays strictly inside flint.arb / flint.fmpq.
Approximate eigendecomposition (flint.acb_mat.eig at 64-bit precision) is used solely to generate an untrusted
initial eigenvector guess prior to 220-bit ball Newton refinement and exact ball residual/defect certification.

Assumptions: (a) D_max = F_eps^-1 is increasing in tau (so F is increasing, F(0)=1-eps);
(b) L is diagonal at N=1; (d) uniqueness of the bisection sign-change root of D_max in its bracket."""
import argparse
import json
import math
import os
import sys
import time
from fractions import Fraction

from flint import acb, acb_mat, arb, arb_mat, ctx, fmpq, fmpz

ctx.prec = 220


def exact_arb_to_fmpq(a):
    """Convert an exact (rad == 0) finite arb value m * 2^e losslessly to fmpq."""
    assert a.rad() == 0, f"expected exact arb (rad == 0), got rad={a.rad()}"
    m, e = a.man_exp()
    if m == 0:
        return fmpq(0)
    if e >= 0:
        return fmpq(m * (fmpz(2) ** int(e)), 1)
    return fmpq(m, fmpz(2) ** int(-e))


def exact_arb_hex(a):
    """Lossless dyadic representation (man_hex, exp2) of an exact (rad == 0) finite arb."""
    assert a.rad() == 0, f"expected exact arb (rad == 0), got rad={a.rad()}"
    m, e = a.man_exp()
    return {"man_hex": hex(int(m)), "exp2": int(e)}


def ball_hex(a):
    """Lossless dyadic representation of an arb ball's midpoint and radius."""
    mm, me = a.mid().man_exp()
    rm, re_ = a.rad().man_exp()
    return {
        "mid": {"man_hex": hex(int(mm)), "exp2": int(me)},
        "rad": {"man_hex": hex(int(rm)), "exp2": int(re_)},
    }


def format_scaled_int(n, digits):
    sign = "-" if n < 0 else ""
    n_abs = -int(n) if n < 0 else int(n)
    base = 10 ** digits
    ip, fp = divmod(n_abs, base)
    return f"{sign}{ip}.{fp:0{digits}d}"


def fmpq_to_decimal_ub(q, digits=12):
    """Exact decimal string >= q with `digits` fractional digits (outward ceiling)."""
    scale = fmpz(10) ** digits
    num = q.p * scale
    c = -((-num) // q.q)
    return format_scaled_int(c, digits)


def fmpq_to_decimal_lb(q, digits=12):
    """Exact decimal string <= q with `digits` fractional digits (outward floor)."""
    scale = fmpz(10) ** digits
    num = q.p * scale
    f = num // q.q
    return format_scaled_int(f, digits)


def str_to_fmpq(s):
    frac = Fraction(s)
    return fmpq(frac.numerator, frac.denominator)


def max_exact_arb(a, b):
    assert a.rad() == 0 and b.rad() == 0
    return a if a >= b else b


def main():
    parser = argparse.ArgumentParser(description="100% Arb ball-arithmetic vacuum slack certificate (N=1).")
    parser.add_argument("eps", help="Exact rational/decimal epsilon (e.g. 0.1 or 1/10)")
    parser.add_argument("kappa", help="Exact rational/decimal kappa (e.g. 1)")
    parser.add_argument("K", type=int, help="Total occupation cutoff K (dimension D = K + 1)")
    parser.add_argument("n_gl", type=int, nargs="?", default=10, help="Gauss-Legendre nodes per subinterval")
    parser.add_argument("m_sub", type=int, nargs="?", default=16, help="Subintervals per cell")
    parser.add_argument("--json-out", default=None, help="Optional path to write full JSON certificate")
    parser.add_argument(
        "--thresholds",
        default=None,
        help="Optional comma-separated exact decimal/rational thresholds TAU_UB,F_LB,SLACK_UB to verify",
    )
    args = parser.parse_args()

    t0 = time.time()
    K = args.K
    NGL = args.n_gl
    MSUB = args.m_sub
    D = K + 1

    eps_q = str_to_fmpq(args.eps)
    kap_q = str_to_fmpq(args.kappa)
    assert 0 < eps_q < 1, "epsilon must lie in (0, 1)"
    assert kap_q > 0, "kappa must be positive"

    EPS = arb(eps_q)
    KAP = arb(kap_q)
    Lam = (arb(1) / EPS).log()
    H = Lam / 2
    eta = KAP * (EPS ** 2)

    # Exact N=1 (M=2) increment bracket B = [[0, B01], [-B01, 0]] in Arb:
    # v_k = eps * exp(k * h) for k = 0, 1, 2; B_01 = eta * (1/(v1*v2) - 1/(v0*v2) + 1/(v0*v1)).
    v = [EPS * (H * k).exp() for k in range(3)]
    B01 = eta * (1 / (v[1] * v[2]) - 1 / (v[0] * v[2]) + 1 / (v[0] * v[1]))
    assert B01.lower() > 0, "bracket B_01 must be strictly positive"
    # For M=2 antisymmetric B = [[0, s], [-s, 0]] with s > 0, the real Schur factor is O = I_2,
    # so L = sqrt(B_01) * I_2 is strictly diagonal and satisfies L [[0,1],[-1,0]] L^T = B.
    L0 = B01.sqrt()

    # ---------- exact operators in arb/acb ----------
    def ladder(n):
        a = acb_mat(n, n)
        for m in range(1, n):
            a[m - 1, m] = acb(arb(m).sqrt())
        return a

    a2 = ladder(D + 2)
    ad2 = a2.transpose()
    r2 = arb(2).sqrt()
    q2 = (a2 + ad2) * acb(1 / r2)
    p2 = (a2 - ad2) * acb(0, -1 / r2)

    def restrict(M, n):
        out = acb_mat(n, n)
        for i in range(n):
            for j in range(n):
                out[i, j] = M[i, j]
        return out

    Lc = [acb(L0), acb(L0)]
    S = [(q2 if k == 0 else p2) * Lc[k] for k in range(2)]
    Dl = [restrict(S[k], D) for k in range(2)]
    Dsq = [restrict(S[k] * S[k], D) for k in range(2)]

    def to_real(M):
        A = arb_mat(D, D)
        for i in range(D):
            for j in range(D):
                z = M[i, j]
                assert z.imag == 0, "Delta^2 must have exact zero imaginary part"
                A[i, j] = z.real
        return A

    D2 = [to_real(m) for m in Dsq]

    def fro_ub(M):
        s = arb(0)
        for z in M.entries():
            s += z.abs_upper() ** 2
        return s.sqrt().upper()

    def ct(M):
        return M.conjugate().transpose()

    def seed_eigvecs(A):
        """Generate an untrusted initial near-unitary eigenvector matrix at 64-bit precision via acb_mat.eig
        followed by Gram-Schmidt orthogonalization. Nothing here is trusted: eig_cert certifies afterwards."""
        saved_prec = ctx.prec
        try:
            ctx.prec = 64
            A_sym = acb_mat(D, D)
            for i in range(D):
                for j in range(D):
                    z1 = A[i, j]
                    z2 = A[j, i].conjugate()
                    A_sym[i, j] = acb(((z1 + z2) / 2).real.mid(), ((z1 + z2) / 2).imag.mid())
            _, Y_raw = A_sym.eig(right=True, algorithm="approx")
            # Modified Gram-Schmidt on columns of Y_raw in case of degenerate eigenvalues
            cols = []
            for j in range(D):
                v = [Y_raw[i, j] for i in range(D)]
                for u in cols:
                    dot = sum((u[i].conjugate() * v[i] for i in range(D)), acb(0))
                    for i in range(D):
                        v[i] = v[i] - dot * u[i]
                nrm = sum((abs(v[i]) ** 2 for i in range(D)), arb(0)).sqrt()
                if nrm.mid() > 0:
                    inv = acb(1 / nrm)
                    v = [vi * inv for vi in v]
                cols.append(v)
            Y0 = acb_mat(D, D)
            for i in range(D):
                for j in range(D):
                    Y0[i, j] = acb(cols[j][i].real.mid(), cols[j][i].imag.mid())
            return Y0
        finally:
            ctx.prec = saved_prec

    def refine(A, Y, iters=5):
        """Ball Newton refinement of untrusted eigenvector guess Y. Nothing here is trusted:
        eig_cert recomputes rigorous ball residual and orthogonality defect afterwards."""
        I = acb_mat(D, D)
        for i in range(D):
            I[i, i] = acb(1)
        tol = arb(10) ** -9
        lam = [arb(0)] * D
        for _ in range(iters):
            R = ct(Y) * A * Y
            lam = [arb(R[i, i].real.mid()) for i in range(D)]
            X = acb_mat(D, D)
            for i in range(D):
                for j in range(D):
                    if i != j:
                        den = lam[j] - lam[i]
                        if abs(den.mid()) > tol:
                            X[i, j] = R[i, j] / acb(den)
            Y = (Y + Y * X).mid()
            G = ct(Y) * Y
            T = (I * acb(3) - G) * acb(arb(1) / 2)
            Y = (Y * T).mid()
        R_final = ct(Y) * A * Y
        lam = [arb(R_final[i, i].real.mid()) for i in range(D)]
        return Y, lam

    def eig_cert(A):
        """Approximate acb_mat.eig seed + 220-bit ball Newton refinement of Hermitian acb_mat A;
        returns exact point Y (acb_mat), exact real lamb (list[arb]), and exact arb upper bounds."""
        Y0 = seed_eigvecs(A)
        Y, lamb = refine(A, Y0)
        Lm = acb_mat(D, D)
        for i in range(D):
            Lm[i, i] = acb(lamb[i])
        R = A * Y - Y * Lm
        rho = fro_ub(R)
        E = ct(Y) * Y
        for i in range(D):
            E[i, i] = E[i, i] - 1
        delta = fro_ub(E)
        assert delta < 1, f"defect delta={delta} >= 1; polar unitary bound invalid"
        lamF = sum((x ** 2 for x in lamb), arb(0)).sqrt().upper()
        eta_b = (rho + (fro_ub(A) + lamF) * delta).upper()
        return Y, lamb, lamF, eta_b, delta, rho

    # ---------- (A) rigorous ell_hat and bound ||ell_true - ell_hat||_F <= eta1 ----------
    ellhat = acb_mat(D, D)
    eta1 = arb(0)
    info = []
    r2_ub = arb(2).sqrt().upper()
    for k in range(2):
        Y, lam, lamF, eta_k, delta, rho = eig_cert(Dl[k])
        info.append((k, rho.str(6), delta.str(6)))
        # Since delta < 1, 2 + delta < 3; also |||A| - |B|||_F <= ||A - B||_F <= sqrt(2) * eta_k.
        eta1 = (eta1 + r2_ub * eta_k + 3 * lamF * delta).upper()
        Ab = acb_mat(D, D)
        for i in range(D):
            Ab[i, i] = acb(abs(lam[i]))
        ellhat = ellhat + Y * Ab * ct(Y)
    print("step A: (k, residual, defect)", info, "eta1=", eta1.str(6), flush=True)

    # ---------- (B) rigorous eigendecomposition of ell_hat ----------
    Z, Th, ThF, eta2, delta2, rho2 = eig_cert(ellhat)
    ellmax_ub = Th[0].upper()
    for t in Th[1:]:
        ellmax_ub = max_exact_arb(ellmax_ub, t.upper())
    print(
        "step B: ell_hat top eigenvalue",
        ellmax_ub.str(8),
        "residual",
        rho2.str(6),
        "defect",
        delta2.str(6),
        "eta2",
        eta2.str(6),
        flush=True,
    )

    # ---------- F lower bounds from interval dmax ----------
    def dmax_ub(x):
        """Enclosure of D_max(tau), tau = (1 - EPS) + 10^x, x exact arb; interval bisection on alpha."""
        tau = (1 - EPS) + arb(10) ** x
        lam0 = tau / EPS

        def beta(al):
            r = lam0 * (1 - al) / al
            return r / (1 - r)

        def f(al):
            b = beta(al)
            return (b * (1 / (1 - al)).log() - al * (1 + b).log()) / (al + b) - Lam

        lo = (lam0 / (1 + lam0) * (1 + arb(10) ** -30)).mid()
        hi = (1 - arb(10) ** -30).mid()
        assert lo > lam0 / (1 + lam0) and hi < 1 and lo < hi
        flo, fhi = f(lo), f(hi)
        assert flo.upper() < 0 or flo.lower() > 0
        assert (flo.upper() < 0 and fhi.lower() > 0) or (flo.lower() > 0 and fhi.upper() < 0), "no certified sign change"
        neg_lo = flo.upper() < 0
        for _ in range(300):
            mid = ((lo + hi) / 2).mid()
            if not (lo < mid < hi):
                break
            fm = f(mid)
            assert fm.upper() < 0 or fm.lower() > 0
            if (fm.upper() < 0) == neg_lo:
                lo = mid
            else:
                hi = mid
            if (hi - lo) < arb(10) ** -30 * hi:
                break
        al = lo.union(hi)
        b = beta(al)
        return 2 * (al * b).sqrt() / (al + b) * ((1 + b) / (1 - al)).log()

    def F_lo(l_val):
        """Rigorous lower bound of F(l_val): largest tau on the grid with certified D_max(tau) <= l_val."""
        best = 1 - EPS
        lo, hi = arb(-9), arb(36)
        if not (dmax_ub(lo).upper() <= l_val):
            return best
        for _ in range(60):
            mid = ((lo + hi) / 2).mid()
            try:
                d = dmax_ub(mid)
                ok = d.upper() <= l_val
            except AssertionError:
                ok = False
            if ok:
                lo = mid
            else:
                hi = mid
        return (1 - EPS) + arb(10) ** lo

    W = arb(fmpq(1, 8))  # exact dyadic grid step 1/8 = 0.125
    q_ratio = exact_arb_to_fmpq((ellmax_ub / W).upper())
    J = int(q_ratio.p // q_ratio.q) + (1 if (q_ratio.p % q_ratio.q) != 0 else 0) + 2
    CAP = arb(str_to_fmpq(os.environ.get("CAP", "1e40")))
    taus = [(1 - EPS).lower()]
    for j in range(1, J + 1):
        t = F_lo(j * W).lower()
        taus.append(max_exact_arb(t, taus[-1]))
        if taus[-1] > CAP:
            J = j
            break
    dts = [taus[j] - taus[j - 1] for j in range(1, J + 1)]
    best_dt_ub = arb(0)
    for d in dts:
        du = d.upper()
        assert du >= 0
        if du > best_dt_ub:
            best_dt_ub = du
    Lip = (best_dt_ub / W).upper()
    mmax = taus[-1]
    print(
        "F grid: F_lo(ell=%s)=%s  Lip(m)=%s  mmax=%s"
        % ((J * W).str(8), taus[-1].str(8), Lip.str(6), mmax.str(6)),
        flush=True,
    )

    def clamp01_ball(r):
        r_lo = r.lower()
        r_hi = r.upper()
        c_lo = arb(0) if r_lo <= 0 else (arb(1) if r_lo >= 1 else r_lo)
        c_hi = arb(0) if r_hi <= 0 else (arb(1) if r_hi >= 1 else r_hi)
        return c_lo.union(c_hi)

    def m_of(x):
        v = taus[0]
        for j in range(1, J + 1):
            r = (x - j * W) / W
            v += dts[j - 1] * clamp01_ball(r)
        return v

    mv = [m_of(t) for t in Th]
    Ssum = arb(0)
    for i in range(D):
        z = Z[0, i]
        Ssum += (z.real ** 2 + z.imag ** 2) * mv[i]
    Ssum_lo = max_exact_arb(Ssum.lower(), arb(0))
    sq_diff = (Ssum_lo.sqrt() - mmax.sqrt() * delta2).lower()
    sq_lo = sq_diff if sq_diff > 0 else arb(0)
    LB_ball = sq_lo ** 2 - Lip * (eta1 + eta2)
    LB = LB_ball.lower()

    # ---------- (C) vacuum tau upper bound ----------
    def norm2_ub(M):
        # Symmetric real matrix: ||M||_2 <= max absolute row sum (sqrt(||M||_1 ||M||_inf)).
        best = arb(0)
        for i in range(M.nrows()):
            r = arb(0)
            for j in range(M.ncols()):
                r += abs(M[i, j]).upper()
            best = max_exact_arb(best, r.upper())
        return best

    N2 = [norm2_ub(D2[k]) for k in range(2)]
    print("||Delta_k^2||_2 <= row-sum bounds", [x.str(16) for x in N2], flush=True)
    Bk = [D2[k] * (1 / (4 * H * H)) for k in range(2)]
    B0n = [(N2[k] / (4 * H * H)).upper() for k in range(2)]  # >= ||B_k||_2
    Bn = [(b0 + 1).upper() for b0 in B0n]                    # >= ||I + B_k||_2

    Xacc = arb_mat(D, D)
    tot_val = arb(0)
    tot_rem = arb(0)
    C_n = arb(fmpq(math.factorial(NGL) ** 4, (2 * NGL + 1) * math.factorial(2 * NGL) ** 3))
    nodes = [arb.legendre_p_root(NGL, k, True) for k in range(NGL)]
    Xn = arb(0)
    for k in range(2):
        t0_c = arb(k) * H
        for sub in range(MSUB):
            a_ = H * sub / MSUB
            b_ = H * (sub + 1) / MSUB
            width = b_ - a_
            val = arb(0)
            for (x, wt) in nodes:
                s = a_ + (x + 1) * width / 2
                Mx = Xacc + Bk[k] * s
                for i in range(D):
                    Mx[i, i] = Mx[i, i] + (t0_c + s)
                val += wt * (Mx.exp()[0, 0])
            tot_val += val * width / 2
            # By Duhamel's simplex integral for exp(A + s B'), ||d^r/ds^r exp(M_k(s))||_2 <= ||B'_k||_2^r * exp(lam_max(M_k(s))).
            lam_ub = (Xn + (t0_c + b_) + b_ * B0n[k]).upper()
            rem = C_n * (width ** (2 * NGL + 1)) * (Bn[k] ** (2 * NGL)) * lam_ub.exp()
            tot_rem += rem.upper()
        Xacc = Xacc + D2[k] * (1 / (4 * H))
        Xn = (Xn + N2[k] / (4 * H)).upper()

    tau_quad_ball = EPS * tot_val
    tau_rem_ub = (EPS * tot_rem).upper()
    UB_ball = EPS * (tot_val + tot_rem)
    UB = UB_ball.upper()
    SLACK_UB = (UB - LB).upper()

    ub_q = exact_arb_to_fmpq(UB)
    lb_q = exact_arb_to_fmpq(LB)
    slack_ub_q = exact_arb_to_fmpq(SLACK_UB)

    ub_dec12 = fmpq_to_decimal_ub(ub_q, 12)
    lb_dec12 = fmpq_to_decimal_lb(lb_q, 12)
    slack_dec12 = fmpq_to_decimal_ub(slack_ub_q, 12)
    ub_dec8 = fmpq_to_decimal_ub(ub_q, 8)
    lb_dec6 = fmpq_to_decimal_lb(lb_q, 6)
    slack_dec7 = fmpq_to_decimal_ub(slack_ub_q, 7)

    elapsed = round(time.time() - t0)
    print(f"t={elapsed}s")
    print(
        "tau vac: quadrature %s, remainder bound %s (n=%d, m=%d per cell), UB_dec12=%s"
        % (tau_quad_ball.str(14), tau_rem_ub.str(8), NGL, MSUB, ub_dec12),
        flush=True,
    )
    print(
        "CERT K=%d eps=%s kappa=%s: vac tau <= %s (<= %s) ; vac F(ell) >= %s (>= %s) ; slack <= %s (<= %s) ; NEGATIVE=%s"
        % (
            K,
            args.eps,
            args.kappa,
            ub_dec12,
            ub_dec8,
            lb_dec12,
            lb_dec6,
            slack_dec12,
            slack_dec7,
            slack_ub_q < 0,
        ),
        flush=True,
    )
    print(
        "HEX_EXACT tau_ub=(%s, 2^%d) F_lb=(%s, 2^%d) slack_ub=(%s, 2^%d)"
        % (
            exact_arb_hex(UB)["man_hex"],
            exact_arb_hex(UB)["exp2"],
            exact_arb_hex(LB)["man_hex"],
            exact_arb_hex(LB)["exp2"],
            exact_arb_hex(SLACK_UB)["man_hex"],
            exact_arb_hex(SLACK_UB)["exp2"],
        ),
        flush=True,
    )

    thresh_ok = True
    thresh_report = None
    if args.thresholds is not None:
        parts = [p.strip() for p in args.thresholds.split(",")]
        assert len(parts) == 3, "--thresholds requires TAU_UB,F_LB,SLACK_UB"
        t_tau_q = str_to_fmpq(parts[0])
        t_F_q = str_to_fmpq(parts[1])
        t_slack_q = str_to_fmpq(parts[2])
        ok_tau = ub_q <= t_tau_q
        ok_F = lb_q >= t_F_q
        ok_slack = slack_ub_q <= t_slack_q
        ok_neg = slack_ub_q < 0
        thresh_ok = ok_tau and ok_F and ok_slack and ok_neg
        thresh_report = {
            "tau_ub_threshold": parts[0],
            "tau_ub_le_threshold": bool(ok_tau),
            "F_lb_threshold": parts[1],
            "F_lb_ge_threshold": bool(ok_F),
            "slack_ub_threshold": parts[2],
            "slack_ub_le_threshold": bool(ok_slack),
            "negative": bool(ok_neg),
        }
        print("THRESHOLD_CHECK", json.dumps(thresh_report), flush=True)

    cert = {
        "K": K,
        "eps": args.eps,
        "kappa": args.kappa,
        "n_gl": NGL,
        "m_sub": MSUB,
        "prec_bits": ctx.prec,
        "model_input": "exact_rational",
        "tau_ub_dec12": ub_dec12,
        "F_lb_dec12": lb_dec12,
        "slack_ub_dec12": slack_dec12,
        "tau_ub_hex": exact_arb_hex(UB),
        "F_lb_hex": exact_arb_hex(LB),
        "slack_ub_hex": exact_arb_hex(SLACK_UB),
        "tau_quad_ball_hex": ball_hex(tau_quad_ball),
        "tau_rem_ub_hex": exact_arb_hex(tau_rem_ub),
        "tau_ub_exact_rational": f"{ub_q.p}/{ub_q.q}",
        "F_lb_exact_rational": f"{lb_q.p}/{lb_q.q}",
        "slack_ub_exact_rational": f"{slack_ub_q.p}/{slack_ub_q.q}",
        "negative": bool(slack_ub_q < 0),
        "seconds": elapsed,
    }
    if thresh_report is not None:
        cert["threshold_checks"] = thresh_report

    print("CERT_JSON " + json.dumps(cert), flush=True)

    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as fh:
            json.dump(cert, fh, indent=1)
            fh.write("\n")

    sys.exit(0 if (slack_ub_q < 0 and thresh_ok) else 1)


if __name__ == "__main__":
    main()
