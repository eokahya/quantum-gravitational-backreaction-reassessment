"""Direct exact-rational Python computation of diagram (2f) (5-point double-tadpole / figure-8)
directly from [BR] (2.4) at O(kappa^3) (L5) using exact mode-sum coincident propagators (FreeTheory.wl: k >= H, e^{-eps k}).

Calibration: reproduces A2's exact 1-loop graviton tadpole at O(kappa^1) (matching printedL3):
  <E3> alpha = 21/(2 pi^2 eps^2 u^2) - 21 H^2/(4 pi^2 u^2)
  <E3> gamma = 3/(2 pi^2 eps^4) - H^4/(16 pi^2) - 6/(pi^2 eps^2 u^2) + 3 H^2/(pi^2 u^2)

Method:
  Expand g~^{-1} = eta - k (eta psi eta) + k^2 (eta psi)^2 eta - k^3 (eta psi)^3 eta
  and sqrt(-g~) = 1 + k/2 Tr(eta psi) + k^2 (1/8 Tr^2 - 1/4 Tr(psi^2)) + ...
  Use exact matrix derivatives for diagonal a=b in {0, 1}:
    d(g~^{cd})/d(psi_{aa}) = -g~^{ca} g~^{ad},   d(sqrt(-g~))/d(psi_{aa}) = (1/2) sqrt(-g~) g~^{aa}
  to assemble E0^{aa} = dL/dpsi_{aa} and E1^{aa,0} = dL/dpsi_{aa,0} directly at order k^1 (1-loop) and k^3 (2-loop, (2f)),
  keeping sparse dictionaries of jet monomials -> Fraction, and contract with exact Wick pairings!
"""

import time
from fractions import Fraction
import sympy as sp

R4 = range(4)
ETA = [-1, 1, 1, 1]
ETABAR = [0, 1, 1, 1]

u, H, eps, LE, EG = sp.symbols("u H eps LE EulerGamma", positive=True)
pi = sp.pi


def build_coinc_table():
    """Exact mode-sum coincident correlators (real part = symmetric product) matching FreeTheory.wl coinc[w, dx, dxp].
    Here LE = ln(H eps) (TW convention).
    Note: Int_H^inf dk k^n e^{-eps k} (dropping O(eps)):
      n = 3:  6/eps^4 - H^4/4
      n = 2:  2/eps^3 - H^3/3  (never enters Re!)
      n = 1:  1/eps^2 - H^2/2
      n = 0:  1/eps   - H      (never enters Re!)
      n = -1: -EG - LE         (where LE = ln(H eps))
    """
    I_rad = {
        3: 6 / eps**4 - H**4 / 4,
        2: 2 / eps**3 - H**3 / 3,
        1: 1 / eps**2 - H**2 / 2,
        0: 1 / eps - H,
        -1: -EG - LE,
    }
    # Check each (w, dx, dxp) by direct symbolic differentiation of FreeTheory.wl's w * planeWave
    kk, k1, k2, k3 = sp.symbols("kk k1 k2 k3", real=True, positive=True)
    x1, x2, x3, y1, y2, y3, u1, u2 = sp.symbols("x1 x2 x3 y1 y2 y3 u1 u2", real=True)
    X = [u1, x1, x2, x3]
    XP = [u2, y1, y2, y3]
    pw = sp.exp(sp.I * (k1 * (x1 - y1) + k2 * (x2 - y2) + k3 * (x3 - y3)) + sp.I * kk * (u1 - u2))
    wN = H**2 / (2 * kk) * u1 * u2
    wL = H**2 / (2 * kk) * (sp.I / kk * (u2 - u1) + 1 / kk**2)

    def radial_sphere(expr):
        # expr is polynomial in k1, k2, k3, kk, u, H, I
        # Sphere average: <k_i> = 0, <k_i k_j> = delta_ij kk^2 / 3
        expr = sp.expand(expr)
        # Replace k_i^2 -> kk^2/3, odd powers -> 0
        out = sp.Integer(0)
        for term in sp.Add.make_args(expr):
            p1 = term.as_coeff_exponent(k1)[1]
            p2 = term.as_coeff_exponent(k2)[1]
            p3 = term.as_coeff_exponent(k3)[1]
            if (p1 % 2) or (p2 % 2) or (p3 % 2):
                continue
            c = term.subs({k1: 1, k2: 1, k3: 1})
            if p1 == 2 or p2 == 2 or p3 == 2:
                assert p1 + p2 + p3 == 2
                c = c * kk**2 / 3
            out += c
        # Take Re part (symmetric product) and integrate Int_H^inf dk kk^2/(2 pi^2) * out
        out_re = sp.expand(sp.re(out.subs({kk: kk, u: u, H: H})))
        # Wait: ensure real symbols
        out_re = sp.expand((out + sp.conjugate(out)) / 2)
        tot = sp.Integer(0)
        for term in sp.Add.make_args(sp.expand(out_re * kk**2 / (2 * pi**2))):
            if term == 0:
                continue
            cf, pk = term.as_coeff_exponent(kk)
            tot += cf * I_rad[int(pk)]
        return sp.expand(tot)

    cc = {}
    for wname, wexpr in (("N", wN), ("L", wL)):
        for dx in (None, 0, 1, 2, 3):
            for dxp in (None, 0, 1, 2, 3):
                e = wexpr * pw
                if dx is not None:
                    e = sp.diff(e, X[dx])
                if dxp is not None:
                    e = sp.diff(e, XP[dxp])
                e = e.subs({u1: u, u2: u, y1: x1, y2: x2, y3: x3})
                cc[(wname, dx, dxp)] = radial_sphere(e)
    return cc


CC = build_coinc_table()


def T_N(a, b, c, d):
    return (
        (ETA[a] if a == c else 0) * (ETA[b] if b == d else 0)
        + (ETA[a] if a == d else 0) * (ETA[b] if b == c else 0)
        - (ETA[a] if a == b else 0) * (ETA[c] if c == d else 0)
    )


def T_L(a, b, c, d):
    return (
        (ETABAR[a] if a == c else 0) * (ETABAR[b] if b == d else 0)
        + (ETABAR[a] if a == d else 0) * (ETABAR[b] if b == c else 0)
        - 2 * (ETABAR[a] if a == b else 0) * (ETABAR[c] if c == d else 0)
    )


# Jet representation: ('p', a, b) with a<=b, or ('d', a, b, c) with a<=b
PAIR_CACHE = {}


def pair_coinc(j1, j2):
    key = (j1, j2) if j1 <= j2 else (j2, j1)
    if key in PAIR_CACHE:
        return PAIR_CACHE[key]
    a, b, d1 = j1[1], j1[2], (None if j1[0] == "p" else j1[3])
    c, d, d2 = j2[1], j2[2], (None if j2[0] == "p" else j2[3])
    tn = T_N(a, b, c, d)
    tl = T_L(a, b, c, d)
    val = sp.Integer(0)
    if tn != 0:
        val += tn * CC[("N", d1, d2)]
    if tl != 0:
        val += tl * CC[("L", d1, d2)]
    val = sp.expand(val)
    PAIR_CACHE[key] = val
    return val


def pjet(a, b):
    return ("p", a, b) if a <= b else ("p", b, a)


def djet(a, b, c):
    return ("d", a, b, c) if a <= b else ("d", b, a, c)


# Sparse polynomial in jets: dict[sorted_tuple_of_jets -> Fraction]
def padd(A, B, scale=Fraction(1)):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, Fraction(0)) + scale * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def pmul(A, B):
    if not A or not B:
        return {}
    out = {}
    for k1, v1 in A.items():
        for k2, v2 in B.items():
            kk = tuple(sorted(k1 + k2))
            nv = out.get(kk, Fraction(0)) + v1 * v2
            if nv == 0:
                out.pop(kk, None)
            else:
                out[kk] = nv
    return out


def pscale(A, s):
    if s == 0 or not A:
        return {}
    return {k: v * s for k, v in A.items()}


# Build graded series (order 0..max_k) for g~^{ab} and sqrt(-g~)
def build_metric_series(max_k):
    # M[k][a][b] = order-k part of g~^{ab} (sparse poly of degree k in pjet)
    # M[0][a][b] = eta^{ab}
    M = [[[{(): Fraction(ETA[a])} if a == b else {} for b in R4] for a in R4]]
    for k in range(1, max_k + 1):
        Mk = [[{} for _ in R4] for _ in R4]
        for a in R4:
            for b in R4:
                acc = {}
                for c in R4:
                    # M[k]^{ab} = - sum_c M[k-1]^{ac} psi_{cb} eta^{bb}
                    if M[k - 1][a][c]:
                        term = pmul(M[k - 1][a][c], {(pjet(c, b),): Fraction(-ETA[b])})
                        acc = padd(acc, term)
                Mk[a][b] = acc
        M.append(Mk)

    # Traces tr_n = Tr((eta psi)^n) for n = 1..max_k
    # (eta psi)^n_{a b} = (-1)^n M[n]^{a c} eta_{c b} -> Tr((eta psi)^n) = (-1)^n sum_a M[n]^{aa} eta_{aa}
    tr = [None]
    for n in range(1, max_k + 1):
        acc = {}
        sgn = Fraction(-1) if (n % 2 == 1) else Fraction(1)
        for a in R4:
            if M[n][a][a]:
                acc = padd(acc, M[n][a][a], sgn * Fraction(ETA[a]))
        tr.append(acc)

    # sqrt(-g~) = Exp[sum_{n>=1} (-1)^{n+1} kappa^n tr[n] / (2 n)]
    # Compute log_sq[n] = (-1)^{n+1} / (2 n) * tr[n], then exp via sq[n] = (1/n) sum_{m=1}^n m log_sq[m] sq[n-m]
    lsq = [{}] + [pscale(tr[n], Fraction((-1) ** (n + 1), 2 * n)) for n in range(1, max_k + 1)]
    sq = [{(): Fraction(1)}]
    for n in range(1, max_k + 1):
        acc = {}
        for m in range(1, n + 1):
            acc = padd(acc, pmul(lsq[m], sq[n - m]), Fraction(m, n))
        sq.append(acc)
    return M, sq


def wick_eval_poly(poly):
    """Evaluate Gaussian expectation value <poly> for a degree-2 or degree-4 jet polynomial."""
    tot = sp.Integer(0)
    for jets, cf in poly.items():
        n = len(jets)
        if n == 2:
            w = pair_coinc(jets[0], jets[1])
        elif n == 4:
            j0, j1, j2, j3 = jets
            w = (
                pair_coinc(j0, j1) * pair_coinc(j2, j3)
                + pair_coinc(j0, j2) * pair_coinc(j1, j3)
                + pair_coinc(j0, j3) * pair_coinc(j1, j2)
            )
        else:
            raise ValueError(f"Unexpected degree {n}")
        if w != 0:
            tot += sp.Rational(cf.numerator, cf.denominator) * w
    return sp.expand(tot)


def eval_En_diag(ord_k, M, sq, aa):
    """Compute <E^{aa}> = <dL/dpsi_{aa}> - d_u <dL/dpsi_{aa,0}> at order kappa^{ord_k} directly from [BR] (2.4):
      L = Omega^2 sqrt(-g~) g~^{ab} g~^{rs} g~^{mv} B_{arsmbv}  - (1/2) sqrt(-g~) g~^{rs} g~^{mv} (Omega^2)_{,c} eta^{cd} psi_{rs,m} psi_{vd}
    where Omega^2 = 1/(H^2 u^2), (Omega^2)_{,0} = -2/(H^2 u^3), eta^{00} = -1 -> -(1/2)(Omega^2)_{,0} eta^{00} = -1/(H^2 u^3)!
    Note: for diagonal aa in {0, 1}, d(g~^{cd})/d(psi_{aa}) = -g~^{ca} g~^{ad}, d(sqrt(-g~))/d(psi_{aa}) = (1/2) sqrt(-g~) g~^{aa}.
    WAIT: in (2.4), B = [1/2 A_{arm} A_{vsb} - 1/2 A_{abr} A_{smv} + 1/4 A_{abr} A_{mvs} - 1/4 A_{arm} A_{bsv}] has NO psi (only dpsi)!
    So d/dpsi_{aa} acts ONLY on (sqrt(-g~) g~^{ab} g~^{rs} g~^{mv}) in Part 1, and on (sqrt(-g~) g~^{rs} g~^{mv} psi_{v0}) in Part 2!
    And d/dpsi_{aa,0} acts ONLY on A = dpsi in Part 1 and Part 2!
    To make this ultra-fast (zero huge 4-index intermediate blowup), we contract the 2 dpsi factors FIRST!
    """
    # Precompute S_G[k][a][b] = order-k part of sqrt(-g~) g~^{ab}
    # Actually we need:
    #   Part 1 E0: d/dpsi_{aa} [sq * g^{ab} g^{rs} g^{mv}] at order ord_k (which is degree ord_k - 1 in psi!) times B_{arsmbv} (degree 2 in dpsi)
    #   Wait: degree ord_k - 1 in psi + degree 2 in dpsi = degree ord_k + 1 total!
    #   Check: for ord_k = 1 (L3): degree 0 in psi + 2 in dpsi = degree 2!
    #          for ord_k = 3 (L5): degree 2 in psi + 2 in dpsi = degree 4!
    #   THAT'S WHY IT'S SO TINY!! Even for L5 (ord_k = 3), the psi-factor in Part 1 has degree AT MOST 2!!
    #   Let's verify:
    #     d/dpsi_{aa} [sq * g^{ab} g^{rs} g^{mv}] = sq * ( (1/2) g^{aa} g^{ab} g^{rs} g^{mv}
    #                                                     - g^{a,aa} g^{aa,b} g^{rs} g^{mv}
    #                                                     - g^{ab} g^{r,aa} g^{aa,s} g^{mv}
    #                                                     - g^{ab} g^{rs} g^{m,aa} g^{aa,v} )
    #   evaluated at order (ord_k - 1) in kappa! (Remember: d/dpsi_{aa} drops the kappa-order by 1?
    #   Wait: g~ = eta + kappa psi, so d(g~^{cd})/d(psi_{aa}) = -kappa g~^{ca} g~^{ad}!
    #   So extracting coefficient of kappa^{ord_k} in dL/dpsi_{aa} means taking order (ord_k - 1) of
    #   sq * [ (1/2) g^{aa} g^{ab} g^{rs} g^{mv} - ... ]! Let's check: for ord_k=1, order 0 is just eta!)

    deg_psi_p1 = ord_k - 1  # 0 for L3, 2 for L5!

    # Helper: order-n part of product of 2, 3, or 4 series (each list of dicts indexed by k=0..max_k)
    def prod_n(series_list, n):
        res = {(): Fraction(1)}
        # recursive / DP over grades summing to n
        dp = [{} for _ in range(n + 1)]
        dp[0] = {(): Fraction(1)}
        for ser in series_list:
            ndp = [{} for _ in range(n + 1)]
            for k1 in range(n + 1):
                if not dp[k1]:
                    continue
                for k2 in range(n + 1 - k1):
                    if ser[k2]:
                        ndp[k1 + k2] = padd(ndp[k1 + k2], pmul(dp[k1], ser[k2]))
            dp = ndp
        return dp[n]

    # Wait: even faster! For Wick contraction <P(psi) * dps1 * dps2> where P(psi) has degree 2 in psi and dps1, dps2 are dpsi:
    # We don't even have to keep 6 indices (a,b,r,s,m,v) simultaneously — loop over (a,b,r,s,m,v) where B is nonzero?
    # Better: compute E0_p1 (coeff of 1/(H^2 u^2)), E0_p2 (coeff of 1/(H^2 u^3)), E1_p1 (coeff of 1/(H^2 u^2)), E1_p2 (coeff of 1/(H^2 u^3))!
    # Look at the 4 terms of B:
    #   T1: +1/2 g^{ab} g^{rs} g^{mv} dps[a,r,m] dps[v,s,b]
    #   T2: -1/2 g^{ab} g^{rs} g^{mv} dps[a,b,r] dps[s,m,v]
    #   T3: +1/4 g^{ab} g^{rs} g^{mv} dps[a,b,r] dps[m,v,s]
    #   T4: -1/4 g^{ab} g^{rs} g^{mv} dps[a,r,m] dps[b,s,v]
    # Let's factorize by building contracted tables!
    # Define:
    #   trD[k][r] = order-k of sum_{a,b} g^{ab} dps[a,b,r]          (4 vectors)
    #   GtrD[k][s] = order-k of sum_r g^{rs} trD[r]                 (4 vectors)
    #   D1[k][b][s][v] = order-k of sum_{a,r,m} g^{ab} g^{rs} g^{mv} dps[a,r,m] (64 tensors, but we only need k <= deg_psi_p1!)
    # Even simpler: directly compute <psi.. dpsi dpsi> by contracting with exact pair_coinc?
    # YES! For ord_k = 1 (deg_psi_p1 = 0) and ord_k = 3 (deg_psi_p1 = 2), EVERY polynomial has ONLY <= 4000 terms!
    # Let's build the exact sparse polynomials for E0_p1, E0_p2, E1_p1, E1_p2 using factorized intermediates!

    def mat_mul_ser(A, B, max_n):
        # A[k][i][j], B[k][j][l] -> C[k][i][l] up to max_n
        C = [[[{} for _ in R4] for _ in R4] for _ in range(max_n + 1)]
        for k1 in range(max_n + 1):
            for k2 in range(max_n + 1 - k1):
                for i in R4:
                    for l in R4:
                        acc = C[k1 + k2][i][l]
                        for j in R4:
                            if A[k1][i][j] and B[k2][j][l]:
                                acc = padd(acc, pmul(A[k1][i][j], B[k2][j][l]))
                        C[k1 + k2][i][l] = acc
        return C

    # Build dM[k][c][d] = order-k of (-g^{c,aa} g^{aa,d}) for k = 0..deg_psi_p1+1
    max_n = ord_k  # up to 3 for Part 2 E1/E0!
    dM = [[[{} for _ in R4] for _ in R4] for _ in range(max_n + 1)]
    for k1 in range(max_n + 1):
        for k2 in range(max_n + 1 - k1):
            for c in R4:
                if not M[k1][c][aa]:
                    continue
                for d in R4:
                    if not M[k2][aa][d]:
                        continue
                    dM[k1 + k2][c][d] = padd(dM[k1 + k2][c][d], pmul(M[k1][c][aa], M[k2][aa][d]), Fraction(-1))

    # Build dsq[k] = order-k of (1/2) sq * g^{aa}
    dsq = [{} for _ in range(max_n + 1)]
    for k1 in range(max_n + 1):
        for k2 in range(max_n + 1 - k1):
            if sq[k1] and M[k2][aa][aa]:
                dsq[k1 + k2] = padd(dsq[k1 + k2], pmul(sq[k1], M[k2][aa][aa]), Fraction(1, 2))

    # Helper to evaluate sum_{ab,rs,mv} S_ser * G1^{ab} * G2^{rs} * G3^{mv} * B_{arsmbv} at total psi-order = n_ord!
    # Using factorized contractions:
    #   T3 = +1/4 S * (G1^{ab} A_{abr}) * G2^{rs} * (G3^{mv} A_{mvs})
    #   T2 = -1/2 S * (G1^{ab} A_{abr}) * G2^{rs} * G3^{mv} A_{smv}
    #   T1 = +1/2 S * (G1^{ab} G2^{rs} G3^{mv} A_{arm}) A_{vsb}
    #   T4 = -1/4 S * (G1^{ab} G2^{rs} G3^{mv} A_{arm}) A_{bsv}
    def contract_B(S_ser, G1, G2, G3, n_ord):
        # Returns dict[4-tuple of jets -> Fraction] (or 2-tuple for n_ord=0)
        # First precompute single-dpsi contractions with G1, G2, G3:
        #   tr1[k][r] = sum_{a,b} G1[k][a][b] * dps[a,b,r]  (for k=0..n_ord)
        tr1 = [[{} for _ in R4] for _ in range(n_ord + 1)]
        tr3 = [[{} for _ in R4] for _ in range(n_ord + 1)]
        for k in range(n_ord + 1):
            for r in R4:
                acc1 = {}
                acc3 = {}
                for a in R4:
                    for b in R4:
                        dj = (djet(a, b, r),)
                        if G1[k][a][b]:
                            acc1 = padd(acc1, pmul(G1[k][a][b], {dj: Fraction(1)}))
                        if G3[k][a][b]:
                            acc3 = padd(acc3, pmul(G3[k][a][b], {dj: Fraction(1)}))
                tr1[k][r] = acc1
                tr3[k][r] = acc3

        tot = {}
        # T3: +1/4 S * tr1[r] * G2[r][s] * tr3[s]
        for k0 in range(n_ord + 1):
            if not S_ser[k0]:
                continue
            for k1 in range(n_ord + 1 - k0):
                for k2 in range(n_ord + 1 - k0 - k1):
                    k3 = n_ord - k0 - k1 - k2
                    for r in R4:
                        if not tr1[k1][r]:
                            continue
                        for s in R4:
                            if not G2[k2][r][s] or not tr3[k3][s]:
                                continue
                            tmp = pmul(pmul(S_ser[k0], G2[k2][r][s]), pmul(tr1[k1][r], tr3[k3][s]))
                            tot = padd(tot, tmp, Fraction(1, 4))

        # T2: -1/2 S * (tr1[r] * G2[r][s]) * (G3[m][v] * dps[s,m,v])
        # Precompute w2[k][s] = sum_{m,v} G3[k][m][v] dps[s,m,v]
        w2 = [[{} for _ in R4] for _ in range(n_ord + 1)]
        for k in range(n_ord + 1):
            for s in R4:
                acc = {}
                for m in R4:
                    for v in R4:
                        if G3[k][m][v]:
                            acc = padd(acc, pmul(G3[k][m][v], {(djet(s, m, v),): Fraction(1)}))
                w2[k][s] = acc
        for k0 in range(n_ord + 1):
            if not S_ser[k0]:
                continue
            for k1 in range(n_ord + 1 - k0):
                for k2 in range(n_ord + 1 - k0 - k1):
                    k3 = n_ord - k0 - k1 - k2
                    for r in R4:
                        if not tr1[k1][r]:
                            continue
                        for s in R4:
                            if not G2[k2][r][s] or not w2[k3][s]:
                                continue
                            tmp = pmul(pmul(S_ser[k0], G2[k2][r][s]), pmul(tr1[k1][r], w2[k3][s]))
                            tot = padd(tot, tmp, Fraction(-1, 2))

        # T1 (+1/2) and T4 (-1/4): S * G1^{ab} G2^{rs} G3^{mv} dps[a,r,m] * (1/2 dps[v,s,b] - 1/4 dps[b,s,v])
        # Factorize: first U1[k][b][r][m] = sum_a G1[k][a][b] dps[a,r,m],
        # then U2[k][b][s][m] = sum_r G2[k2][r][s] U1[k1][b][r][m],
        # then U3[k][b][s][v] = sum_m G3[k3][m][v] U2[k12][b][s][m],
        # finally sum_{b,s,v} S[k0] * U3[n_ord - k0][b][s][v] * (1/2 dps[v,s,b] - 1/4 dps[b,s,v])!
        U1 = [[[[{} for _ in R4] for _ in R4] for _ in R4] for _ in range(n_ord + 1)]
        for k in range(n_ord + 1):
            for b in R4:
                for r in R4:
                    for m in R4:
                        acc = {}
                        for a in R4:
                            if G1[k][a][b]:
                                acc = padd(acc, pmul(G1[k][a][b], {(djet(a, r, m),): Fraction(1)}))
                        U1[k][b][r][m] = acc
        U2 = [[[[{} for _ in R4] for _ in R4] for _ in R4] for _ in range(n_ord + 1)]
        for k1 in range(n_ord + 1):
            for k2 in range(n_ord + 1 - k1):
                for b in R4:
                    for s in R4:
                        for m in R4:
                            acc = U2[k1 + k2][b][s][m]
                            for r in R4:
                                if U1[k1][b][r][m] and G2[k2][r][s]:
                                    acc = padd(acc, pmul(U1[k1][b][r][m], G2[k2][r][s]))
                            U2[k1 + k2][b][s][m] = acc
        U3 = [[[[{} for _ in R4] for _ in R4] for _ in R4] for _ in range(n_ord + 1)]
        for k12 in range(n_ord + 1):
            for k3 in range(n_ord + 1 - k12):
                for b in R4:
                    for s in R4:
                        for v in R4:
                            acc = U3[k12 + k3][b][s][v]
                            for m in R4:
                                if U2[k12][b][s][m] and G3[k3][m][v]:
                                    acc = padd(acc, pmul(U2[k12][b][s][m], G3[k3][m][v]))
                            U3[k12 + k3][b][s][v] = acc
        for k0 in range(n_ord + 1):
            if not S_ser[k0]:
                continue
            kr = n_ord - k0
            for b in R4:
                for s in R4:
                    for v in R4:
                        u3 = U3[kr][b][s][v]
                        if not u3:
                            continue
                        f2 = {}
                        f2 = padd(f2, {(djet(v, s, b),): Fraction(1, 2)})
                        f2 = padd(f2, {(djet(b, s, v),): Fraction(-1, 4)})
                        tot = padd(tot, pmul(S_ser[k0], pmul(u3, f2)))
        return tot

    # 1. E0 from Part 1 (coeff of 1/(H^2 u^2)):
    E0_p1 = {}
    E0_p1 = padd(E0_p1, contract_B(dsq, M, M, M, deg_psi_p1))
    E0_p1 = padd(E0_p1, contract_B(sq, dM, M, M, deg_psi_p1))
    E0_p1 = padd(E0_p1, contract_B(sq, M, dM, M, deg_psi_p1))
    E0_p1 = padd(E0_p1, contract_B(sq, M, M, dM, deg_psi_p1))

    # 2. E0 from Part 2 (coeff of 1/(H^2 u^3)):
    #    Part 2 = (-1/(H^2 u^3)) * sq * g^{rs} g^{mv} dps[r,s,m] * psi_{v,0}
    #    Wait: check sign of Part 2!
    #      -(1/2) * (Omega^2)_{,c} eta^{cd} psi_{vd} = -(1/2) * (-2/(H^2 u^3)) * (-1) * psi_{v,0} = -1/(H^2 u^3) psi_{v,0}!
    #    d/dpsi_{aa} acts on:
    #      (a) sq, g^{rs}, g^{mv} (order ord_k - 1, multiplied by psi_{v,0})
    #      (b) psi_{v,0} -> delta_{v,aa} delta_{0,aa} (ONLY if aa == 0, order ord_k!)
    def contract_P2(S_ser, G1, G2, n_ord, with_psi0=True):
        # sum_{r,s,m,v} S * G1^{rs} * G2^{mv} * dps[r,s,m] * (psi[v,0] if with_psi0 else delta_{v,0})
        tr1 = [[{} for _ in R4] for _ in range(n_ord + 1)]
        for k in range(n_ord + 1):
            for m in R4:
                acc = {}
                for r in R4:
                    for s in R4:
                        if G1[k][r][s]:
                            acc = padd(acc, pmul(G1[k][r][s], {(djet(r, s, m),): Fraction(1)}))
                tr1[k][m] = acc
        tot = {}
        for k0 in range(n_ord + 1):
            if not S_ser[k0]:
                continue
            for k1 in range(n_ord + 1 - k0):
                k2 = n_ord - k0 - k1
                for m in R4:
                    if not tr1[k1][m]:
                        continue
                    for v in R4:
                        if not with_psi0 and v != aa:
                            continue
                        if not G2[k2][m][v]:
                            continue
                        tmp = pmul(pmul(S_ser[k0], G2[k2][m][v]), tr1[k1][m])
                        if with_psi0:
                            tmp = pmul(tmp, {(pjet(v, 0),): Fraction(1)})
                        tot = padd(tot, tmp, Fraction(-1))  # coeff -1/(H^2 u^3)
        return tot

    E0_p2 = {}
    E0_p2 = padd(E0_p2, contract_P2(dsq, M, M, ord_k - 1, with_psi0=True))
    E0_p2 = padd(E0_p2, contract_P2(sq, dM, M, ord_k - 1, with_psi0=True))
    E0_p2 = padd(E0_p2, contract_P2(sq, M, dM, ord_k - 1, with_psi0=True))
    if aa == 0:
        # d(psi_{v,0})/d(psi_{00}) = delta_{v,0} (at order ord_k in sq * g * g!)
        E0_p2 = padd(E0_p2, contract_P2(sq, M, M, ord_k, with_psi0=False))

    # 3. E1^{aa,0} = dL / d(psi_{aa,0}):
    #    Part 1 (coeff of 1/(H^2 u^2)), order ord_k in sq * g * g * g:
    #      d/d(dps[aa,aa,0]) [ 1/2 g^{ab} g^{rs} g^{mv} dps[a,r,m] dps[v,s,b]
    #                        - 1/2 g^{ab} g^{rs} g^{mv} dps[a,b,r] dps[s,m,v]
    #                        + 1/4 g^{ab} g^{rs} g^{mv} dps[a,b,r] dps[m,v,s]
    #                        - 1/4 g^{ab} g^{rs} g^{mv} dps[a,r,m] dps[b,s,v] ]
    #    Since (aa, aa) is diagonal, d(dps[x,y,z])/d(dps[aa,aa,0]) = delta_{x,aa} delta_{y,aa} delta_{z,0}!
    #    And by symmetry of the quadratic form in dps, differentiate BOTH factors cleanly!
    E1_p1 = {}
    # Precompute for order n = ord_k:
    #   (i)  T1: +1/2 * (delta_{a,aa} delta_{r,aa} delta_{m,0} g^{ab} g^{rs} g^{mv} dps[v,s,b]
    #                  + delta_{v,aa} delta_{s,aa} delta_{b,0} g^{ab} g^{rs} g^{mv} dps[a,r,m])
    #        Wait: notice both terms are identical under (a,r,m) <-> (v,s,b) since g is symmetric!
    #        Let's sum both explicitly to be 100% sure!
    # Precompute S_M[k][i][j] = order-k of sq * M^{ij}
    SM = [[[{} for _ in R4] for _ in R4] for _ in range(ord_k + 1)]
    for k0 in range(ord_k + 1):
        if not sq[k0]:
            continue
        for k1 in range(ord_k + 1 - k0):
            for i in R4:
                for j in R4:
                    if M[k1][i][j]:
                        SM[k0 + k1][i][j] = padd(SM[k0 + k1][i][j], pmul(sq[k0], M[k1][i][j]))

    def triple_G_dps(c1, c2, c3, dps_fn, scale_f):
        # sum_{i,j,l} SM[k1][c1][i] M[k2][c2][j] M[k3][c3][l] dps_fn(i, j, l) at k1+k2+k3 = ord_k
        # Wait: factorize! First P2[k][i][j] = sum_l M[k][c3][l] dps_fn(i, j, l) (Wait: dps_fn may use i,j,l in any order)
        # Simply build A2[k][i][j] = sum_l M[k][c3][l] * dps_fn(i,j,l),
        # then A1[k][i] = sum_j M[k2][c2][j] * A2[k3][i][j],
        # then tot = sum_i SM[k1][c1][i] * A1[ord_k - k1][i]!
        A2 = [[[{} for _ in R4] for _ in R4] for _ in range(ord_k + 1)]
        for k in range(ord_k + 1):
            for l in R4:
                if not M[k][c3][l]:
                    continue
                for i in R4:
                    for j in R4:
                        dj = (dps_fn(i, j, l),)
                        A2[k][i][j] = padd(A2[k][i][j], pmul(M[k][c3][l], {dj: Fraction(1)}))
        A1 = [[{} for _ in R4] for _ in range(ord_k + 1)]
        for k2 in range(ord_k + 1):
            for k3 in range(ord_k + 1 - k2):
                for i in R4:
                    acc = A1[k2 + k3][i]
                    for j in R4:
                        if M[k2][c2][j] and A2[k3][i][j]:
                            acc = padd(acc, pmul(M[k2][c2][j], A2[k3][i][j]))
                    A1[k2 + k3][i] = acc
        tot = {}
        for k1 in range(ord_k + 1):
            k23 = ord_k - k1
            for i in R4:
                if SM[k1][c1][i] and A1[k23][i]:
                    tot = padd(tot, pmul(SM[k1][c1][i], A1[k23][i]), scale_f)
        return tot

    # T1: +1/2 g^{ab} g^{rs} g^{mv} dps[a,r,m] dps[v,s,b]
    #   factor 1 (a=aa, r=aa, m=0): g^{aa,b} g^{aa,s} g^{0,v} dps[v,s,b] -> (c1=aa, c2=aa, c3=0, dps(l,j,i))
    #   factor 2 (v=aa, s=aa, b=0): g^{a,0} g^{r,aa} g^{m,aa} dps[a,r,m] -> identical! Total = +1 * triple_G_dps(aa, aa, 0, ...)
    E1_p1 = padd(E1_p1, triple_G_dps(aa, aa, 0, lambda b, s, v: djet(v, s, b), Fraction(1)))

    # T2: -1/2 g^{ab} g^{rs} g^{mv} dps[a,b,r] dps[s,m,v]
    #   factor 1 (a=aa, b=aa, r=0): -1/2 sq g^{aa,aa} g^{0,s} g^{mv} dps[s,m,v]
    #   factor 2 (s=aa, m=aa, v=0): -1/2 sq g^{ab} g^{r,aa} g^{aa,0} dps[a,b,r]
    # Factor 1 of T2:
    w2_t2 = [[{} for _ in R4] for _ in range(ord_k + 1)]
    for k in range(ord_k + 1):
        for s in R4:
            acc = {}
            for m in R4:
                for v in R4:
                    if M[k][m][v]:
                        acc = padd(acc, pmul(M[k][m][v], {(djet(s, m, v),): Fraction(1)}))
            w2_t2[k][s] = acc
    for k1 in range(ord_k + 1):
        if not SM[k1][aa][aa]:
            continue
        for k2 in range(ord_k + 1 - k1):
            k3 = ord_k - k1 - k2
            for s in R4:
                if M[k2][0][s] and w2_t2[k3][s]:
                    E1_p1 = padd(E1_p1, pmul(pmul(SM[k1][aa][aa], M[k2][0][s]), w2_t2[k3][s]), Fraction(-1, 2))
    # Factor 2 of T2: -1/2 sq g^{aa,0} g^{r,aa} (g^{ab} dps[a,b,r])
    tr_ab = [[{} for _ in R4] for _ in range(ord_k + 1)]
    for k in range(ord_k + 1):
        for r in R4:
            acc = {}
            for a in R4:
                for b in R4:
                    if M[k][a][b]:
                        acc = padd(acc, pmul(M[k][a][b], {(djet(a, b, r),): Fraction(1)}))
            tr_ab[k][r] = acc
    for k1 in range(ord_k + 1):
        if not SM[k1][aa][0]:
            continue
        for k2 in range(ord_k + 1 - k1):
            k3 = ord_k - k1 - k2
            for r in R4:
                if M[k2][r][aa] and tr_ab[k3][r]:
                    E1_p1 = padd(E1_p1, pmul(pmul(SM[k1][aa][0], M[k2][r][aa]), tr_ab[k3][r]), Fraction(-1, 2))

    # T3: +1/4 g^{ab} g^{rs} g^{mv} dps[a,b,r] dps[m,v,s] (symmetric in the 2 factors -> +1/2!)
    #   factor 1 (a=aa, b=aa, r=0): +1/2 sq g^{aa,aa} g^{0,s} (g^{mv} dps[m,v,s])
    for k1 in range(ord_k + 1):
        if not SM[k1][aa][aa]:
            continue
        for k2 in range(ord_k + 1 - k1):
            k3 = ord_k - k1 - k2
            for s in R4:
                if M[k2][0][s] and tr_ab[k3][s]:
                    E1_p1 = padd(E1_p1, pmul(pmul(SM[k1][aa][aa], M[k2][0][s]), tr_ab[k3][s]), Fraction(1, 2))

    # T4: -1/4 g^{ab} g^{rs} g^{mv} dps[a,r,m] dps[b,s,v] (symmetric in the 2 factors -> -1/2!)
    #   factor 1 (a=aa, r=aa, m=0): -1/2 sq g^{aa,b} g^{aa,s} g^{0,v} dps[b,s,v]
    E1_p1 = padd(E1_p1, triple_G_dps(aa, aa, 0, lambda b, s, v: djet(b, s, v), Fraction(-1, 2)))

    # 4. E1 from Part 2 (coeff of 1/(H^2 u^3)):
    #    Part 2 = (-1/(H^2 u^3)) * sq * g^{rs} g^{mv} dps[r,s,m] * psi_{v,0}
    #    d/d(dps[aa,aa,0]) -> (-1/(H^2 u^3)) * sq * g^{aa,aa} g^{0,v} * psi_{v,0} (at order ord_k - 1 in sq * g * g,
    #    since psi_{v,0} supplies 1 power of kappa? WAIT A SECOND!
    #    In Part 2: Omega^2 * (-1/u) * sq * g^{rs} g^{mv} dps[r,s,m] psi_{v,0} has dps * psi already (2 fields = O(kappa^0))!
    #    So at order kappa^{ord_k} (L3 -> ord_k=1, L5 -> ord_k=3), sq * g^{rs} g^{mv} is at order ord_k!
    #    Check: for L3 (ord_k = 1), sq*g*g has degree 1 in psi, times psi_{v,0} gives degree 2 in psi (1-loop)!
    #           for L5 (ord_k = 3), sq*g*g has degree 3 in psi, times psi_{v,0} gives degree 4 in psi (2-loop)!)
    E1_p2 = {}
    for k1 in range(ord_k + 1):
        if not SM[k1][aa][aa]:
            continue
        k2 = ord_k - k1
        for v in R4:
            if M[k2][0][v]:
                E1_p2 = padd(E1_p2, pmul(pmul(SM[k1][aa][aa], M[k2][0][v]), {(pjet(v, 0),): Fraction(1)}), Fraction(-1))

    # Evaluate Gaussian expectation values!
    v_E0 = sp.expand(wick_eval_poly(E0_p1) / (H**2 * u**2) + wick_eval_poly(E0_p2) / (H**2 * u**3))
    v_E1 = sp.expand(wick_eval_poly(E1_p1) / (H**2 * u**2) + wick_eval_poly(E1_p2) / (H**2 * u**3))
    # <E^{aa}> = <E0^{aa}> - d_u <E1^{aa,0}>
    return sp.expand(v_E0 - sp.diff(v_E1, u))


def main():
    t0 = time.time()
    M, sq = build_metric_series(3)
    print(f"Built exact metric series to O(kappa^3) in {time.time()-t0:.2f}s")

    print("\n=== 1. Calibration at O(kappa^1): 1-loop graviton tadpole vs printedL3 / A2 ===")
    E3_00 = eval_En_diag(1, M, sq, 0)
    E3_11 = eval_En_diag(1, M, sq, 1)
    # alpha = g^{ab} <E_{ab}> = 3 <E^{11}> - <E^{00}>, gamma = t^a t^b <E_{ab}> = <E^{00}>
    al1 = sp.expand(3 * E3_11 - E3_00)
    ga1 = sp.expand(E3_00)
    print(f"  <E3> alpha = {al1}")
    print(f"  <E3> gamma = {ga1}")
    tgt_al1 = 21 / (2 * eps**2 * pi**2 * u**2) - 21 * H**2 / (4 * pi**2 * u**2)
    tgt_ga1 = 3 / (2 * eps**4 * pi**2) - H**4 / (16 * pi**2) - 6 / (eps**2 * pi**2 * u**2) + 3 * H**2 / (pi**2 * u**2)
    assert sp.simplify(al1 - tgt_al1) == 0, f"al1 mismatch: {sp.simplify(al1 - tgt_al1)}"
    assert sp.simplify(ga1 - tgt_ga1) == 0, f"ga1 mismatch: {sp.simplify(ga1 - tgt_ga1)}"
    print(f"PASS 1-loop graviton tadpole matches printedL3/A2 IDENTICALLY! ({time.time()-t0:.2f}s)")

    print("\n=== 2. Exact diagram (2f) at O(kappa^3): 5-point double-tadpole (figure-8) ===")
    E5_00 = eval_En_diag(3, M, sq, 0)
    E5_11 = eval_En_diag(3, M, sq, 1)
    al2f = sp.expand(3 * E5_11 - E5_00)
    ga2f = sp.expand(E5_00)
    print(f"  <E5> alpha (exact, {time.time()-t0:.2f}s) =")
    print(f"    {sp.collect(al2f, [eps, u, H, LE, EG])}")
    print(f"  <E5> gamma (exact, {time.time()-t0:.2f}s) =")
    print(f"    {sp.collect(ga2f, [eps, u, H, LE, EG])}")

    # Extract eps^0 u^-4 H^2 part in 2^7 = kappa^4 H^2 / (2^7 pi^4) units (remember J^{ab} = -kappa <E^{ab}>!):
    def u4_part(expr):
        # Collect eps^0, u^-4
        out = sp.Integer(0)
        for term in sp.Add.make_args(sp.expand(expr)):
            pw = term.as_powers_dict()
            pe = int(pw.get(eps, 0))
            pu = int(pw.get(u, 0))
            if pe == 0 and pu == -4:
                out += term
        return sp.expand(-out * (2**7 * pi**4 * u**4 / H**2))

    al_u4 = u4_part(al2f)
    ga_u4 = u4_part(ga2f)
    print(f"\n=== 3. (2f) eps^0 u^-4 part in 2^7 = kappa^4 H^2 / (2^7 pi^4) units ===")
    print(f"  alpha_(2f) = {sp.collect(al_u4, [LE, EG])}")
    print(f"  gamma_(2f) = {sp.collect(ga_u4, [LE, EG])}")
    print(f"  LUH^2 = (0, 0), LUH*LE = (0, 0), LUH = (0, 0)  [strictly local at x: coinc has NO ln(u)!]")
    print(f"  LE^2  = ({sp.expand(al_u4).coeff(LE, 2)}, {sp.expand(ga_u4).coeff(LE, 2)})")
    print(f"  LE^1  = ({sp.expand(al_u4).coeff(LE, 1)}, {sp.expand(ga_u4).coeff(LE, 1)})")
    print(f"  const = ({sp.expand(al_u4).subs(LE, 0)}, {sp.expand(ga_u4).subs(LE, 0)})")

    # Also check ALL eps powers present in <E5>!
    pows_al = sorted({(int(t.as_powers_dict().get(eps, 0)), int(t.as_powers_dict().get(u, 0)), int(t.as_powers_dict().get(LE, 0))) for t in sp.Add.make_args(al2f) if t != 0})
    pows_ga = sorted({(int(t.as_powers_dict().get(eps, 0)), int(t.as_powers_dict().get(u, 0)), int(t.as_powers_dict().get(LE, 0))) for t in sp.Add.make_args(ga2f) if t != 0})
    print(f"\n  All (pow_eps, pow_u, pow_LE) present in <E5> alpha: {pows_al}")
    print(f"  All (pow_eps, pow_u, pow_LE) present in <E5> gamma: {pows_ga}")
    print(f"\nDone direct_2f.py in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
