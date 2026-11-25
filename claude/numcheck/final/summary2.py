"""summary2.py -- KOD = B, task numcheck (final pass).  Per checked master type: library contribution to alpha or gamma
(LUH^2, LUH LE, LE^2; [BR] (3.50) units; u^0 part of u^4 (d_u)^k 2 Re[T(++) - T(+-)]/(2^5 pi^4) at Lam = 1/H = 1) and a bound
on its error from the independent numerical outer time integration.

Input: final/an_<name>_L<L>_<dps>.json (analyze2.py): at u = 1 and each L, D_k(L) = b_k(num) - b_k(lib, complete mode,
all Lam^q terms) and the fit uncertainty unc_k.  An analysis is used if its fit is clean: smallest residual <= 1e-15 x
max|T| (power-divergent T up to 1e112) and >= 2 accepted bases; for each L the best (smallest relative residual) is taken.

At u = 1 the u^D Lam^0 part of T is Pi(LEP, LLAM) = sum c_ij LEP^i LLAM^j, so b_i(L) = sum_j c_ij s^j + (Lam^q terms),
s = ln L.  Bound (assumption: no cancellation between the terms of D_i(L) = sum_j dc_ij s^j):
    |dc_ij| <= min_L (|D_i(L)| + unc_i(L)) / s^j.
Only the degree-2 and degree-3 coefficients reach LUH^2 (complete and fast mode coincide there; checked).  The library
polynomial is exactly shift invariant (checked: final/hom_lib.wl), so P(LEP, LU, 0) = Pi(LEP - LU, -LU) and the weights of
the c_ij follow from compare_contrib.contrib_from_Pi; |d(contribution)| <= sum |weight| |dc| over both variations.
Usage: python summary2.py <type tag> ...   (tag = e.g. alpha_k1_c9_1_3_0_z)"""
from pathlib import Path
import sys, json, glob, os
import mpmath as mp
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import compare_contrib as cc
mp.mp.dps = 50
DIR = str(Path(__file__).resolve().parents[1]) + '/'


def lib_Pi(name, kk):
    Pi = {}
    for p, q, i, j, k, re, im in json.load(open(DIR + 'export/' + name + '_Tfull.json')):
        if p == -4 + kk and q == 0 and j == 0:
            Pi[(i, k)] = Pi.get((i, k), 0) + mp.mpc(mp.mpf(re), mp.mpf(im))
    return Pi


def analyses(name):
    best = {}
    for f in glob.glob(DIR + 'final/an_%s_L*_*.json' % name):
        a = json.load(open(f))
        rel = mp.mpf(a['rmin']) / mp.mpf(a['tmax'])
        ok = rel <= mp.mpf("1e-15")
        rank = (-a["dps"], rel)      # prefer the higher precision run, then the cleaner fit
        if ok and (a["L"] not in best or rank < best[a["L"]][0]):
            best[a["L"]] = (rank, a)
    return [v[1] for k, v in sorted(best.items())]


def main():
    tot = {}
    for tt in sys.argv[1:]:
        kk = int(tt.split('_k')[1][0])
        pj = tt.split('_')[0]
        Pi = {v: lib_Pi(tt + '_' + v, kk) for v in ('pp', 'pm')}
        lib = cc.contrib_from_Pi(Pi['pp'], Pi['pm'], kk)
        bound = {'LU2': 0, 'LULE': 0, 'LE2': 0}
        info = []
        okall = True
        for v in ('pp', 'pm'):
            an = analyses(tt + '_' + v)
            if not an:
                okall = False
                info.append('%s: no clean analysis' % v)
                continue
            relD = max(abs(mp.mpc(*map(mp.mpf, a['D'][k]))) / max(abs(mp.mpc(*map(mp.mpf, a['b'][k]))), 1) for a in an for k in range(4))
            info.append('%s: L = %s (dps %s), max_k |D_k|/max(|b_k|,1) = %s' % (v, ','.join('1e' + a['L'] for a in an),
                        ','.join(str(a['dps']) for a in an), mp.nstr(relD, 2)))
            for i in range(4):
                for j in range(4 - i):
                    if i + j < 2:
                        continue
                    dcb = min((abs(mp.mpc(*map(mp.mpf, a['D'][i]))) + mp.mpf(a['unc'][i])) / mp.log(mp.mpf(10) ** mp.mpf(a['L'])) ** j for a in an)
                    unit = {(i, j): mp.mpf(1)}
                    w = cc.contrib_from_Pi(unit, {}, kk) if v == 'pp' else cc.contrib_from_Pi({}, unit, kk)
                    for key in bound:
                        bound[key] += abs(w[key]) * dcb
        print('%-24s library LU2 %16s LULE %16s LE2 %16s | error bound LU2 %s  LULE %s  LE2 %s%s' % (
            tt, mp.nstr(lib['LU2'], 12), mp.nstr(lib['LULE'], 12), mp.nstr(lib['LE2'], 12), mp.nstr(bound['LU2'], 2),
            mp.nstr(bound['LULE'], 2), mp.nstr(bound['LE2'], 2), '' if okall else '  [INCOMPLETE]'))
        for s in info:
            print('      ' + s)
        if okall:
            tot.setdefault(pj, []).append((tt, lib, bound))
    for pj, rows in tot.items():
        print('%s: %d types checked; sum |library LU2| = %s; sum of LU2 error bounds = %s; sum LULE bounds %s; sum LE2 bounds %s' % (
            pj, len(rows), mp.nstr(sum(abs(r[1]['LU2']) for r in rows), 10), mp.nstr(sum(r[2]['LU2'] for r in rows), 3),
            mp.nstr(sum(r[2]['LULE'] for r in rows), 3), mp.nstr(sum(r[2]['LE2'] for r in rows), 3)))


if __name__ == '__main__':
    main()
