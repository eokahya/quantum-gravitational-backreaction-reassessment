"""ghost_numeric_check.py  (KOD = B, task ghost_direct)

Independent second implementation (Python/sympy, different code organisation) of the D = 4
ghost loop at separated points, evaluated EXACTLY at a rational spacetime point:

    -i Sigma^{mu nu rho sigma}(x;x') / kappa^2
        = sum_{t1 in O^{mu nu}(x), t2 in O^{rho sigma}(x')} coef1 coef2
          * [d^{c-derivs t1}_x d^{cbar-derivs t2}_x' P^{b1 a2}(x,x')]
          * [d^{c-derivs t2}_x' d^{cbar-derivs t1}_x P^{b2 a1}(x',x)]

(-1 Fermi times (i kappa)^2 = +kappa^2).  O^{mu nu} = YTW26 (66) / (i kappa) at D = 4, with all
total derivatives expanded by the product rule by hand here (independently of the Mathematica
vertexOp).  P^{bc} = etabar^{bc} iDA - t^b t^c iDB, YTW26 (13), (21)-(22).
Numbers are carried as polynomials in L = ln(H^2 Dx2 / 4) with Fraction coefficients; the
overall 1/pi^4 is stripped (pi^4 * kernel is printed).

The result is compared with sum_i c_i B_i from ghost_pointwise.wl (exported to
ghost_pointwise_coeffs.txt by write_json.wl) at the same point.
Usage: python ghost_numeric_check.py <coeff_file>
"""
import sys
import itertools
from fractions import Fraction
import sympy as sp

ETA = [-1, 1, 1, 1]
ETABAR = [0, 1, 1, 1]
TV = [1, 0, 0, 0]
HALF = Fraction(1, 2)

# rational test point: x = (e0, y1, y2, y3), x' = (e1, 0, 0, 0), H
HV = Fraction(3, 2)
XP = [Fraction(-7, 3), Fraction(2, 7), Fraction(-3, 5), Fraction(5, 13)]
XQ = [Fraction(-5, 11), Fraction(0), Fraction(0), Fraction(0)]

zx = sp.symbols('zx0:4')
zq = sp.symbols('zq0:4')
Hs = sp.Symbol('Hs')
sep = -(zx[0] - zq[0])**2 + sum((zx[k] - zq[k])**2 for k in (1, 2, 3))
LOGSYM = sp.Symbol('LOGSYM')
# propagators times pi^2
propA = Hs**2 * zx[0] * zq[0] / (4 * sep) - Hs**2 / 8 * sp.log(Hs**2 * sep / 4)
propB = Hs**2 * zx[0] * zq[0] / (4 * sep)

_cache = {}


def to_lpoly(expr):
    """sympy number possibly containing log(...) -> {power_of_L: Fraction}"""
    expr = sp.expand(expr)
    logs = [t for t in expr.atoms(sp.log)]
    if len(logs) > 1:
        raise ValueError('more than one log atom')
    out = {}
    if logs:
        lg = logs[0]
        e2 = sp.expand(expr.subs(lg, LOGSYM))
        poly = sp.Poly(e2, LOGSYM)
        for (p,), cf in poly.terms():
            out[p] = Fraction(int(sp.numer(cf)), int(sp.denom(cf)))
    else:
        cf = sp.nsimplify(expr)
        out[0] = Fraction(int(sp.numer(cf)), int(sp.denom(cf)))
    return out


def dprop(kind, dfirst, dsecond, swap):
    """derivative of scalar propagator kind ('A'/'B') w.r.t. first-argument coords (dfirst, tuple of
    lower indices) and second-argument coords (dsecond); evaluated at (first,second)=(x,x') if
    not swap else (x',x)."""
    key = (kind, tuple(sorted(dfirst)), tuple(sorted(dsecond)), swap)
    if key in _cache:
        return _cache[key]
    base = propA if kind == 'A' else propB
    ex = base
    for k in dfirst:
        ex = sp.diff(ex, zx[k])
    for k in dsecond:
        ex = sp.diff(ex, zq[k])
    first, second = (XQ, XP) if swap else (XP, XQ)
    subs = {zx[k]: sp.Rational(first[k].numerator, first[k].denominator) for k in range(4)}
    subs.update({zq[k]: sp.Rational(second[k].numerator, second[k].denominator) for k in range(4)})
    subs[Hs] = sp.Rational(HV.numerator, HV.denominator)
    val = to_lpoly(ex.subs(subs))
    _cache[key] = val
    return val


def lmul(p, q):
    out = {}
    for i, a in p.items():
        for j, b in q.items():
            out[i + j] = out.get(i + j, 0) + a * b
    return out


def ladd(p, q, scale=1):
    out = dict(p)
    for j, b in q.items():
        out[j] = out.get(j, 0) + scale * b
    return out


def pprop(b, c, dfirst, dsecond, swap):
    """derivative of P^{bc}(first, second)"""
    out = {}
    if ETABAR[b] * (1 if b == c else 0):
        out = ladd(out, dprop('A', dfirst, dsecond, swap))
    if TV[b] and TV[c]:
        out = ladd(out, dprop('B', dfirst, dsecond, swap), -1)
    return out


def scale_factor(x0):
    return Fraction(-1) / (HV * x0)


def vertex_terms(mu, nu, x0):
    """list of (coef, cbar_index, cbar_derivs, c_index, c_derivs); derivatives lower indices"""
    av = scale_factor(x0)
    a2 = av * av
    da2 = [2 * HV * av**3, Fraction(0), Fraction(0), Fraction(0)]                    # d_alpha a^2
    dda2 = lambda al, be: 6 * HV**2 * av**4 if (al == 0 and be == 0) else Fraction(0)
    T = []
    for al in range(4):
        # T1a
        T.append((-a2 / 2 * ETA[al], mu, (al,), nu, (al,)))
        T.append((-a2 / 2 * ETA[al], nu, (al,), mu, (al,)))
        # T1b
        T.append((-a2 / 2 * ETA[mu], al, (mu,), nu, (al,)))
        T.append((-a2 / 2 * ETA[nu], al, (nu,), mu, (al,)))
        # T2: d_al[ a^2/2 (eta^{nn} cbar^mu_{,nu} + eta^{mm} cbar^nu_{,mu}) c^al ]
        for (ci, dd, eta_f) in ((mu, nu, ETA[nu]), (nu, mu, ETA[mu])):
            T.append((da2[al] / 2 * eta_f, ci, (dd,), al, ()))
            T.append((a2 / 2 * eta_f, ci, (dd, al), al, ()))
            T.append((a2 / 2 * eta_f, ci, (dd,), al, (al,)))
        # T4: (d_al a^2 cbar^al + a^2 cbar^al_{,al}) * 1/2 (eta^{nn} c^mu_{,nu} + eta^{mm} c^nu_{,mu})
        for (ci, dd, eta_f) in ((mu, nu, ETA[nu]), (nu, mu, ETA[mu])):
            T.append((da2[al] / 2 * eta_f, al, (), ci, (dd,)))
            T.append((a2 / 2 * eta_f, al, (al,), ci, (dd,)))
        # T6: eta^{mu nu} a H (d_al a^2 cbar^al + a^2 cbar^al_{,al}) c^0
        if mu == nu:
            T.append((ETA[mu] * av * HV * da2[al], al, (), 0, ()))
            T.append((ETA[mu] * av * HV * a2, al, (al,), 0, ()))
    # T3: -H a^3 (eta^{nn} cbar^mu_{,nu} + eta^{mm} cbar^nu_{,mu}) c^0
    T.append((-HV * av**3 * ETA[nu], mu, (nu,), 0, ()))
    T.append((-HV * av**3 * ETA[mu], nu, (mu,), 0, ()))
    # T5: -1/2 eta^{mu nu} d_al[ (d_be a^2 cbar^be + a^2 cbar^be_{,be}) c^al ]
    if mu == nu:
        e = Fraction(ETA[mu])
        for al in range(4):
            for be in range(4):
                T.append((-e * HALF * dda2(al, be), be, (), al, ()))
                T.append((-e * HALF * da2[be], be, (al,), al, ()))
                T.append((-e * HALF * da2[be], be, (), al, (al,)))
                T.append((-e * HALF * da2[al], be, (be,), al, ()))
                T.append((-e * HALF * a2, be, (be, al), al, ()))
                T.append((-e * HALF * a2, be, (be,), al, (al,)))
    return [t for t in T if t[0] != 0]


def kernel_component(mu, nu, rho, sg):
    v1 = vertex_terms(mu, nu, XP[0])
    v2 = vertex_terms(rho, sg, XQ[0])
    tot = {}
    for (c1, a1, dcb1, b1, dc1) in v1:
        for (c2, a2_, dcb2, b2, dc2) in v2:
            # first propagator: <c^{b1}(x) cbar^{a2}(x')>, derivs dc1 at x (first arg), dcb2 at x' (second)
            if not ((b1 == a2_ and ETABAR[b1]) or (TV[b1] and TV[a2_])):
                continue
            if not ((b2 == a1 and ETABAR[b2]) or (TV[b2] and TV[a1])):
                continue
            p1 = pprop(b1, a2_, dc1, dcb2, False)
            # second propagator: <c^{b2}(x') cbar^{a1}(x)>, derivs dc2 at x' (first arg), dcb1 at x (second)
            p2 = pprop(b2, a1, dc2, dcb1, True)
            tot = ladd(tot, lmul(p1, p2), c1 * c2)
    return tot


def main():
    coeff_file = sys.argv[1]
    # coefficient file: 21 lines "i<TAB>python expression in a, ap, s, H" (pi^4 stripped)
    a, ap, s, H = sp.symbols('a ap s H')
    coeffs = []
    with open(coeff_file) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            i, ex = line.split('\t')
            coeffs.append(sp.sympify(ex, locals={'a': a, 'ap': ap, 's': s, 'H': H, 'Pi': sp.Integer(1)}))
    y = [XP[k] - XQ[k] for k in range(4)]
    sval = -y[0]**2 + y[1]**2 + y[2]**2 + y[3]**2
    subs = {a: sp.Rational(scale_factor(XP[0]).numerator, scale_factor(XP[0]).denominator),
            ap: sp.Rational(scale_factor(XQ[0]).numerator, scale_factor(XQ[0]).denominator),
            s: sp.Rational(sval.numerator, sval.denominator),
            H: sp.Rational(HV.numerator, HV.denominator)}
    cvals = [Fraction(str(sp.nsimplify(cf.subs(subs)))) for cf in coeffs]

    def sym2(fn):
        return lambda m, n, r, q: Fraction(fn(m, n, r, q) + fn(n, m, r, q) + fn(m, n, q, r) + fn(n, m, q, r)) / 4

    E = lambda m, n: ETA[m] if m == n else 0
    t = TV
    basis = [
        lambda m, n, r, q: E(m, n) * E(r, q),
        lambda m, n, r, q: Fraction(E(m, r) * E(q, n) + E(m, q) * E(r, n), 2),
        lambda m, n, r, q: E(m, n) * t[r] * t[q],
        lambda m, n, r, q: t[m] * t[n] * E(r, q),
        lambda m, n, r, q: E(m, n) * (t[r] * y[q] + t[q] * y[r]) / 2,
        lambda m, n, r, q: (t[m] * y[n] + t[n] * y[m]) / 2 * E(r, q),
        lambda m, n, r, q: E(m, n) * y[r] * y[q],
        lambda m, n, r, q: y[m] * y[n] * E(r, q),
        sym2(lambda m, n, r, q: Fraction(t[m] * E(n, r) * t[q])),
        sym2(lambda m, n, r, q: t[m] * E(n, r) * y[q]),
        sym2(lambda m, n, r, q: y[m] * E(n, r) * t[q]),
        sym2(lambda m, n, r, q: y[m] * E(n, r) * y[q]),
        lambda m, n, r, q: t[m] * t[n] * t[r] * t[q],
        lambda m, n, r, q: t[m] * t[n] * (t[r] * y[q] + t[q] * y[r]) / 2,
        lambda m, n, r, q: (t[m] * y[n] + t[n] * y[m]) / 2 * t[r] * t[q],
        lambda m, n, r, q: t[m] * t[n] * y[r] * y[q],
        lambda m, n, r, q: y[m] * y[n] * t[r] * t[q],
        lambda m, n, r, q: (t[m] * y[n] + t[n] * y[m]) / 2 * (t[r] * y[q] + t[q] * y[r]) / 2,
        lambda m, n, r, q: (t[m] * y[n] + t[n] * y[m]) / 2 * y[r] * y[q],
        lambda m, n, r, q: y[m] * y[n] * (t[r] * y[q] + t[q] * y[r]) / 2,
        lambda m, n, r, q: y[m] * y[n] * y[r] * y[q],
    ]
    pairs = [(i, j) for i in range(4) for j in range(i, 4)]
    nbad = 0
    nlog = 0
    for (m, n) in pairs:
        for (r, q) in pairs:
            comp = kernel_component(m, n, r, q)
            pred = sum(cvals[k] * Fraction(basis[k](m, n, r, q)) for k in range(21))
            logpart = {p: v for p, v in comp.items() if p > 0 and v != 0}
            if logpart:
                nlog += 1
            if comp.get(0, 0) != pred:
                nbad += 1
                print('mismatch', (m, n, r, q), comp.get(0, 0), pred)
    print('components checked:', len(pairs) ** 2)
    print('components with nonzero log (L or L^2) part:', nlog)
    print('components where python direct != Mathematica sum c_i B_i:', nbad)


if __name__ == '__main__':
    main()
