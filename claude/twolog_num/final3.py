"""final3.py -- Route B, task twolog_num.  Final assembly of the two-log contribution of the (2a) ordered integrand
(kernel Kgrav_corrected) to alpha and gamma ([BR] (3.50) units kappa^4 H^2/(2^7 pi^4), coefficient of u^-4 ln^n(Hu)).
Supersedes final2.py (whose model spread included inadequate fit models and which predates the high-precision
small-rho tables).

Input per key = Kgrav_corrected_<proj>_k<k> and kind in {wy, yz}:
   primary   : results_hp/tint_<key>_<kind>.json  (small-rho fit nodes re-tabulated with nGL = 54, tabulate_hp.py)
   secondary : results_hpA/ (partial-hp diagnostic run, gamma k1) if present, else results/ (original nGL = 30
               tables)  -> sensitivity estimate
S_k(u) = T_wy + T_yz = 2 Re[T(++) - T(+-)] of the two-log monomials (SK sum formed at the integrand level, eps = 0).
Fit  u^{4-k} S = sum_{i<=dP} p_i L^i + u sum_{i<=dQ} q_i L^i,  L = ln(Hu), H = Lam = 1, log10 u = -6 ... -11.
   k = 0: [L^n] = p_n;  k = 1: u^4 d_u(u^-3 P(L)) -> [L^n] = -3 p_n + (n+1) p_{n+1}.
   contribution to alpha_k (gamma_k) = [L^n] / (2^5 pi^4)   (diag2b/assemble.wl normalization, constant 1).
Models: (dP, dQ) in {(4,0), (4,1), (5,0), (5,1), (6,0), (4,2), (5,2), (6,1)}; ADEQUATE = residual <= 30 x the
smallest residual of the family; base = (4,0) if adequate, else the adequate model with the fewest parameters.
fit error = max deviation of [L^n] over the adequate models and over the jackknife (one u point dropped) of the base.
Error budget on [L^2] (linear sum):  fit  +  sys_proxy (relative deviation numerical route vs library on the
validation proxies of the same kind, times |value|)  +  numerical (max of |[L^3]|, |[L^4]| of the key, which must
vanish, and of the A1 = 1/4, NT2 = 24 variant difference where it was run).  |primary - secondary| is reported as the
shift caused by the high-precision tables (it documents the size of the corrected error of the old tables).
Only n = 2 is a result; n = 0, 1 (and LUH*LE, LE^2) are scheme dependent in this route.
Usage: python final3.py [out.json]"""
import json, os, sys, re
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 40
FAMILY = [(4, 0), (4, 1), (5, 0), (5, 1), (6, 0), (4, 2), (5, 2), (6, 1)]
NORM = 1 / (2 ** 5 * mp.pi ** 4)
KEYS = ['Kgrav_corrected_%s_k%d' % (p, k) for p in ('alpha', 'gamma') for k in (0, 1)]


def load(rdir, key, kind):
    fn = os.path.join(HERE, rdir, 'tint_%s_%s.json' % (key, kind))
    if not os.path.exists(fn):
        return None
    d = json.load(open(fn))
    out = {}
    for tk, vals in d.items():
        if tk.startswith('_'):
            continue
        out[tk] = {mp.mpf(lu): mp.mpf(v) for lu, v in vals.items() if not lu.startswith('_')}
    return out


def total(sets):
    tot = {}
    for s in sets:
        for tk, pts in s.items():
            for lu, v in pts.items():
                tot.setdefault(lu, []).append(v)
    n = max(len(v) for v in tot.values())
    return {lu: mp.fsum(v) for lu, v in tot.items() if len(v) == n}


def fit(points, k, dP, dQ):
    rows, rhs = [], []
    for lu, T in sorted(points.items()):
        uu = mp.mpf(10) ** lu
        L = mp.log(uu)
        rows.append([L ** i for i in range(dP + 1)] + [uu * L ** i for i in range(dQ + 1)])
        rhs.append(uu ** (4 - k) * T)
    x, res = mp.qr_solve(mp.matrix(rows), mp.matrix(rhs))
    p = [x[i] for i in range(dP + 1)] + [mp.mpf(0)] * (8 - dP - 1)
    return p, res


def coefs(k, p):
    if k == 0:
        return [p[n] for n in range(7)]
    return [-3 * p[n] + (n + 1) * p[n + 1] for n in range(7)]


def analyse(points, k):
    res = {m: fit(points, k, *m) for m in FAMILY if len(points) >= m[0] + m[1] + 4}
    rmin = min(r for _, r in res.values())
    adequate = [m for m in FAMILY if m in res and res[m][1] <= 30 * rmin]
    base = (4, 0) if (4, 0) in adequate else min(adequate, key=lambda m: (m[0] + m[1], res[m][1]))
    cb = coefs(k, res[base][0])
    spread = [max(abs(coefs(k, res[m][0])[n] - cb[n]) for m in adequate) for n in range(7)]
    # jackknife of the base model over the u points (one point dropped at a time)
    jk = [mp.mpf(0)] * 7
    for lu in list(points):
        sub = {a: b for a, b in points.items() if a != lu}
        if len(sub) >= base[0] + base[1] + 3:
            cj = coefs(k, fit(sub, k, *base)[0])
            jk = [max(jk[n], abs(cj[n] - cb[n])) for n in range(7)]
    spread = [max(spread[n], jk[n]) for n in range(7)]
    return {'base': base, 'adequate': adequate, 'c': cb, 'spread': spread, 'jackknife': jk, 'p': res[base][0],
            'resid': {str(m): res[m][1] for m in res}}


def s(x, n=15):
    return mp.nstr(x, n)


def nearest_rational(x, qmax=24):
    """closest p/q with q <= qmax (observation only; the computed number and its error are the result)"""
    from fractions import Fraction
    fr = Fraction(str(mp.nstr(x, 30))).limit_denominator(qmax)
    return '%d/%d' % (fr.numerator, fr.denominator) if fr.denominator > 1 else '%d' % fr.numerator, abs(x - mp.mpf(fr.numerator) / fr.denominator)


def proxy_rel():
    """relative deviation numerical route vs library (eps scheme) of [L^2] on the validation proxies (alpha k0, k1)"""
    rel = {'wy': mp.mpf(0), 'yz': mp.mpf(0)}
    detail = {}
    for k in (0, 1):
        key = 'Kgrav_corrected_alpha_k%d' % k
        for st, kind in (('wy', 'pwy'), ('yz', 'pyz')):
            fl = os.path.join(HERE, 'proxy_lib_result_%s_%s.json' % (key, st))
            d, srcp = load('results_v2', key, kind), 'results_v2 (tint v2)'
            if d is None:
                d, srcp = load('results', key, kind), 'results (tint v1)'
            if d is None or not os.path.exists(fl):
                continue
            lib = json.load(open(fl))['coef(LUH^a,LE^b)']
            libv = [mp.mpf(re.sub(r'`+-?[0-9.]*', '', lib['%d,0' % a]).replace('*^', 'e')) for a in range(5)]
            a = analyse(total([d]), k)
            lib_c2 = libv[2] if k == 0 else -3 * libv[2] + 3 * libv[3]
            r = abs(a['c'][2] - lib_c2) / abs(lib_c2)
            rel[st] = max(rel[st], r)
            detail['%s_%s' % (key, st)] = {'source': srcp, 'numerical [L^2]': s(a['c'][2]), 'library [L^2]': s(lib_c2), 'rel_dev': mp.nstr(r, 3),
                                           'numerical [L^3],[L^4]': [mp.nstr(a['c'][3], 3), mp.nstr(a['c'][4], 3)],
                                           'fit_spread': mp.nstr(a['spread'][2], 3)}
    return rel, detail


def main():
    outfn = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'numeric_multilog.json')
    rel, pdetail = proxy_rel()
    out = {'description': 'Route B, task twolog_num: independent numerical route for the TWO-LOG monomials only '
                          '(Log[H^2 W2] Log[H^2 Y2] and Log[H^2 Y2] Log[H^2 Z2]) of the (2a) ordered integrand, kernel '
                          'Kgrav_corrected (decisive/B/diag2b/cache/integrand_Kgrav_corrected_*.mx). No analytic two-log '
                          'master (teammate) is used.',
           'method': {
               'spatial': 'SK-summed spatial functions Psi(al, be) = Sum s\' s\'\' SP at eps = 0 (psi.py): {w,y} by the '
                          'w-mass discontinuity (integral of the allowed library master SP[{1,m,n},y] over the mass), {y,z} '
                          'by a large-Mz representation with the library soft constants; tabulated in rho = be/al '
                          '(tabulate.py, nGL = 30; small-rho fit nodes re-tabulated with nGL = 54, tabulate_hp.py).',
               'spatial_checks': 'checks/analog_check2.py (code check on no-y-log analogs vs library masters, worst 3e-21; '
                                 'analog_ref.wl had an index-sign error for z power -1, corrected in analog_ref2.wl); '
                                 'checks/direct_psi.py: fully independent direct cubature (light-cone localization of the '
                                 'w line, exact angular reduction, complex radial contour, no library master), 9 types x '
                                 '2 rho incl. w power -1 and z power -1, all LH components: worst relative deviation 6e-15 '
                                 '(checks/direct_psi_n20.log).',
               'time': 'tint.py: own quadrature of the two time integrals at eps = 0 with local finite parts (fixed cutoffs '
                       'at the corner x = x\' = x\'\' and at the x\' = x\'\' edge, power terms dropped, ln(cutoff) -> 0); '
                       'H = Lam = 1, u = 1e-6 ... 1e-11 (11 points); the leading u^{-4+k} log polynomial by least squares; '
                       'v2 = smooth large-rho tail end (needed because single {y,z} types with w power 2 have pairwise '
                       'cancelling x\' -> x edge tails).',
               'time_checks': 'validation proxies (Log W2 -> TW^2/W2, Log Z2 -> TZ^2/Z2: single-log, done exactly in the '
                              'true eps scheme B by the allowed library): see proxy_validation; [L^3], [L^4] of the two-log '
                              'part are used as accuracy diagnostics (they vanish to ~1e-5 for alpha k0, k1 and gamma k0).',
               'combination': 'S_k = Sum_{s\',s\'\'} s\' s\'\' T = 2 Re[T(++) - T(+-)] formed at the integrand level; '
                              'alpha_k (gamma_k) = (1/(2^5 pi^4)) [u^4 (d_u)^k S_k]_{ln^2(Hu)} as in diag2b/assemble.wl.',
               'per_variation': 'separate T(++), T(+-) are NOT produced by this route (only their SK combination); the eps '
                                'expansion is replaced by the eps = 0 finite-part scheme, which differs from the eps scheme by '
                                'local terms: n = 0, 1 log coefficients and LUH*LE, LE^2 are not results of this route.'},
           'notes': ['[observed] with the original nGL = 30 tables the quadrature error of psi at small rho (1e-24..1e-21) '
                     'corrupted the subleading small-rho fit coefficients; gamma k1 was then wrong by O(100) (spurious '
                     'ln^4, ln^5 of u) and alpha k0, k1 by 0.007 and 0.03; with the nGL = 54 fit nodes every key gives '
                     '[L^3] = [L^4] = 0 to < 1e-8 and simple rationals for [L^2] (final2.py / results/ are superseded)',
                     '[observed] single {y,z} types with w power 2 have x\' -> x edge tails at large rho that diverge '
                     'individually and cancel pairwise ((Y2 - Z2) structure of the integrand); the smooth tail end of tint v2 '
                     'keeps the cancellation smooth in u',
                     '[observed] gamma k0 = -alpha k0 exactly for the two-log monomials (the two-log parts of the two k = 0 '
                     'integrands are opposite)'],
           'assumptions': ['[assumed] local terms at x\' = x\'\' (scheme differences of the edge finite part) do not '
                           'change the ln^2(Hu) coefficient (calculation ledger, continuation 10); supported by the proxies',
                           '[assumed] the al >= 1/2 region feeds only subleading powers of u (dimension count; checked '
                           'implicitly by the u fits)',
                           '[assumed] inner T* contact terms dropped (task text)'],
           'keys': {}, 'proxy_validation': pdetail, 'proxy_relative_deviation_used_as_sys': {k: mp.nstr(v, 3) for k, v in rel.items()}}
    tot = {'alpha': [mp.mpf(0)] * 7, 'gamma': [mp.mpf(0)] * 7}
    err = {'alpha': mp.mpf(0), 'gamma': mp.mpf(0)}
    complete = {'alpha': True, 'gamma': True}
    for key in KEYS:
        proj, k = key.split('_')[2], int(key[-1])
        prim, sec, src = {}, {}, {}
        for kind in ('wy', 'yz'):
            p_ = load('results_hp', key, kind)
            # secondary for the sensitivity estimate: the partial-hp diagnostic run (results_hpA: only the {y,z} types
            # with w power 2 / the {w,y} types with w power -1 re-tabulated, tint v1) where it exists, else nGL = 30
            # (for gamma k1 yz the nGL = 30 run is known to be corrupted by the small-rho fits and is not used)
            s_ = load('results_hpA', key, kind)
            if s_ is None:
                s_ = load('results', key, kind)
            prim[kind], src[kind] = (p_, 'results_hp') if p_ is not None else (s_, 'results')
            sec[kind] = s_ if p_ is not None else None
        if any(v is None for v in prim.values()):
            out['keys'][key] = 'missing'
            complete[proj] = False
            continue
        entry = {'source': src, 'per_kind': {}}
        e_key = mp.mpf(0)
        for kind in ('wy', 'yz'):
            a = analyse(total([prim[kind]]), k)
            sysv = rel[kind] * abs(a['c'][2])
            tab = abs(a['c'][2] - analyse(total([sec[kind]]), k)['c'][2]) if sec[kind] is not None else None
            entry['per_kind'][kind] = {
                '[L^n]/(2^5 pi^4), n=2..5': [s(a['c'][n] * NORM) for n in (2, 3, 4, 5)],
                'fit_spread [L^2]': mp.nstr(a['spread'][2] * NORM, 3), 'sys_proxy [L^2]': mp.nstr(sysv * NORM, 3),
                'shift vs previous tables [L^2] (|hp - secondary|; documents the correction, NOT an error of the hp value)': mp.nstr(tab * NORM, 3) if tab is not None else None,
                'base model': str(a['base']), 'adequate models': [str(m) for m in a['adequate']],
                'residuals': {m: mp.nstr(r, 3) for m, r in a['resid'].items()},
                'p (u^{-4+k} coefficients of L^0..L^5)': [s(x, 18) for x in a['p'][:6]]}
            e_key += (a['spread'][2] + sysv) * NORM
        a = analyse(total(list(prim.values())), k)
        # numerical precision of the hp route: [L^3], [L^4] must vanish (they do in every key); their size, and the
        # A1 = 1/4, NT2 = 24 variant where it exists (results/tint_<key>_<kind>_A1q.json), gauge the integration error
        num = max(abs(a['c'][3]), abs(a['c'][4])) * NORM
        var = {}
        for kind in ('wy', 'yz'):
            vb = load('results', key, kind + '_A1q')
            if vb is not None:
                d1 = analyse(total([prim[kind]]), k)['c'][2]
                d2 = analyse(total([vb]), k)['c'][2]
                var[kind] = abs(d1 - d2) * NORM
                num = max(num, var[kind])
        e_key += num
        entry['A1=1/4,NT2=24 variant |d[L^2]|'] = {kk: mp.nstr(v, 3) for kk, v in var.items()}
        entry['total'] = {'[L^n]/(2^5 pi^4), n=2..5': [s(a['c'][n] * NORM) for n in (2, 3, 4, 5)],
                          'error [L^2] (per-kind fit + sys_proxy, + numerical: max(|[L^3]|, |[L^4]|, A1 variant))': mp.nstr(e_key, 3),
                          'fit_spread [L^2] of the total': mp.nstr(a['spread'][2] * NORM, 3),
                          'base model': str(a['base']), 'adequate models': [str(m) for m in a['adequate']],
                          'p (u^{-4+k} coefficients of L^0..L^5)': [s(x, 18) for x in a['p'][:6]]}
        for n in range(7):
            tot[proj][n] += a['c'][n] * NORM
        err[proj] += e_key
        out['keys'][key] = entry
    res = {}
    for proj in ('alpha', 'gamma'):
        if not complete[proj]:
            res[proj] = 'incomplete'
            continue
        rr, dv = nearest_rational(tot[proj][2])
        res[proj] = {'LUH^2': s(tot[proj][2]), 'error_LUH^2': mp.nstr(err[proj], 3),
                     'nearest simple rational (observed, q <= 24)': rr, '|value - rational|': mp.nstr(dv, 3),
                     '[L^3], [L^4], [L^5] of the two-log part (diagnostic)': [mp.nstr(tot[proj][n], 4) for n in (3, 4, 5)]}
        res[proj]['per key k'] = {}
        for key in KEYS:
            if key.split('_')[2] == proj and not isinstance(out['keys'][key], str):
                v = mp.mpf(out['keys'][key]['total']['[L^n]/(2^5 pi^4), n=2..5'][0])
                r2, d2 = nearest_rational(v)
                res[proj]['per key k'][key] = {'LUH^2': s(v), 'error': out['keys'][key]['total']['error [L^2] (per-kind fit + sys_proxy, + numerical: max(|[L^3]|, |[L^4]|, A1 variant))'],
                                               'nearest rational': r2, '|value - rational|': mp.nstr(d2, 3)}
    out['two_log_contribution'] = res
    json.dump(out, open(outfn, 'w'), indent=1)
    print(json.dumps(res, indent=1))
    print(json.dumps(out['proxy_relative_deviation_used_as_sys']))
    for key in KEYS:
        e = out['keys'][key]
        if isinstance(e, str):
            print(key, e); continue
        print(key, 'total', e['total']['[L^n]/(2^5 pi^4), n=2..5'], 'err', e['total']['error [L^2] (per-kind fit + sys_proxy, + numerical: max(|[L^3]|, |[L^4]|, A1 variant))'], 'base', e['total']['base model'])
        for kind, v in e['per_kind'].items():
            print('   ', kind, v['[L^n]/(2^5 pi^4), n=2..5'], 'fit', v['fit_spread [L^2]'], 'sys', v['sys_proxy [L^2]'], 'shift', v['shift vs previous tables [L^2] (|hp - secondary|; documents the correction, NOT an error of the hp value)'], 'base', v['base model'], e['source'][kind])


if __name__ == '__main__':
    main()
