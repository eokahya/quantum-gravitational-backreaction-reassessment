"""compare_contrib.py -- Route B, task numcheck.  Per master type: the contribution to alpha or gamma (LUH^2, LUH LE, LE^2;
[BR] (3.50) units) from the library (fast mode, production) and the change implied by the independent numerical time
integration, from the analysis files of both variations (cache/analysis_<name>_{pp,pm}.json).

At u = 1 the u^D, Lam^0 part of T is Pi(LEP, LLAM) = sum c_ik LEP^i LLAM^k; by the exact homogeneity of T the Lam = 1 polynomial
is P(LEP, LU, 0) = Pi(LEP - LU, -LU).  Hence (S = 2 Re[T(++) - T(+-)], N = 2^5 pi^4):
  k = 0:  LU^2: sum_{i+k=2} c_ik;   LU LE: -2 c_20 - c_11;   LE^2: c_20
  k = 1 (d_u of u^-3 P): LU^2: -3 (sum_{i+k=2} c_ik + sum_{i+k=3} c_ik);  LU LE: -3(-2 c_20 - c_11) + 3 (3 c_30 + 2 c_21 + c_12);
          LE^2: -3 c_20 - 3 c_21 - 3 c_30 ... (computed below by explicit polynomial algebra, not by these formulas)
The numerical c_ik = library c_ik + delta_ik, delta_ik from the fits D_k(L) = sum_j delta_kj s^j of analyze.py.
Usage: python compare_contrib.py <tag_type> [...]   (e.g. alpha_k1_c9_1_3_0_z)"""
from pathlib import Path
import sys, json, itertools
import mpmath as mp
mp.mp.dps = 60
DIR = str(Path(__file__).resolve().parent) + '/'


def lib_c(name):
    """library (fast) coefficients c_ik of the u^D, Lam^0 part at u = 1 (i: LEP, k: LLAM), after the shift to LU = 0"""
    D = None
    P = {}
    for p, q, i, j, k, re, im in json.load(open(DIR + 'export/' + name + '_T.json')):
        P[(p, q, i, j, k)] = P.get((p, q, i, j, k), 0) + mp.mpc(mp.mpf(re), mp.mpf(im))
    return P


def contrib_from_Pi(Pi_pp, Pi_pm, kk):
    """Pi: dict (i, k) -> c (u^D part at u = 1); returns LU2, LULE, LE2 of the contribution"""
    # P(LEP, LU, 0) = Pi(LEP - LU, -LU): expand into monomials LEP^a LU^b
    def expand(Pi):
        out = {}
        for (i, k), c in Pi.items():
            # (x - z)^i (-z)^k
            for a in range(i + 1):
                coef = mp.binomial(i, a) * (-1) ** (i - a) * (-1) ** k
                key = (a, i - a + k)
                out[key] = out.get(key, 0) + c * coef
        return out
    S = {}
    for Pi, sg in ((Pi_pp, 1), (Pi_pm, -1)):
        for key, c in expand(Pi).items():
            S[key] = S.get(key, 0) + 2 * sg * mp.re(c)
    if kk == 1:      # d_u of u^-3 LEP^a LU^b -> u^-4 (-3 LU^b + b LU^(b-1)) LEP^a
        T = {}
        for (a, b), c in S.items():
            T[(a, b)] = T.get((a, b), 0) - 3 * c
            if b > 0:
                T[(a, b - 1)] = T.get((a, b - 1), 0) + b * c
        S = T
    nrm = 2 ** 5 * mp.pi ** 4
    return {'LU2': S.get((0, 2), 0) / nrm, 'LULE': S.get((1, 1), 0) / nrm, 'LE2': S.get((2, 0), 0) / nrm}


def Pi_lib(name, kk):
    D = -4 + kk
    Pi = {}
    for (p, q, i, j, k), c in lib_c(name).items():
        if p == D and q == 0 and j == 0:
            Pi[(i, k)] = Pi.get((i, k), 0) + c
    return Pi


def deltas(name, basis=None):
    a = json.load(open(DIR + 'cache/analysis_' + name + '.json'))
    d = {}
    for kname, vals in a['delta_fast'].items():
        i = int(kname[1])
        for j, (re, im) in enumerate(vals):
            if i + j >= 2:
                d[(i, j)] = mp.mpc(mp.mpf(re), mp.mpf(im))
    return d, a


if __name__ == '__main__':
    for tt in sys.argv[1:]:
        kk = int(tt.split('_k')[1][0])
        Ppp, Ppm = Pi_lib(tt + '_pp', kk), Pi_lib(tt + '_pm', kk)
        lib = contrib_from_Pi(Ppp, Ppm, kk)
        dpp, app = deltas(tt + '_pp')
        dpm, apm = deltas(tt + '_pm')
        Npp = dict(Ppp); Npm = dict(Ppm)
        for key, v in dpp.items():
            Npp[key] = Npp.get(key, 0) + v
        for key, v in dpm.items():
            Npm[key] = Npm.get(key, 0) + v
        num = contrib_from_Pi(Npp, Npm, kk)
        print('%s: library LU2 %s LULE %s LE2 %s' % (tt, mp.nstr(lib['LU2'], 15), mp.nstr(lib['LULE'], 12), mp.nstr(lib['LE2'], 12)))
        print('%s  numerical - library: dLU2 %s  dLULE %s  dLE2 %s' % (' ' * len(tt), mp.nstr(num['LU2'] - lib['LU2'], 3),
              mp.nstr(num['LULE'] - lib['LULE'], 3), mp.nstr(num['LE2'] - lib['LE2'], 3)))
        print('   deltas pp:', {k: mp.nstr(v, 3) for k, v in dpp.items()}, ' pm:', {k: mp.nstr(v, 3) for k, v in dpm.items()})
