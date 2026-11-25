"""Project the x != x' differences onto the 21 [BR-SE] Table 3 basis tensors T_1..T_21
to pinpoint EVERY single discrepancy in YTW26 Tables 5, 6, and 7!"""
import os
import sys
import itertools
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ytw_tables as YT
import step1_verify_tables as S1

R = sp.Rational
R4 = range(4)


def build_T21_matrix(delta_pt):
    """Build 256 x 21 exact rational matrix of the 21 [BR-SE] Table 3 tensors transformed to YTW coords
    (including the -(1/64) prefactor and (-1)^{#0} coord transform so coeff vector = (T4a_i, T4b_i) directly!)."""
    D0, D1, D2, D3 = [R(val) for val in delta_pt]
    x_br = (-D0, D1, D2, D3)
    e = S1.metric_val
    t = S1.kron0
    x = lambda idx: x_br[idx]

    rows = []
    comps = list(itertools.product(R4, repeat=4))
    for mu, nu, rh, si in comps:
        sgn = (-1)**sum(1 for idx in (mu, nu, rh, si) if idx == 0)
        fac = -R(1, 64) * sgn
        tv = [
            R(e(mu, nu) * e(rh, si)),
            R(e(mu, rh)*e(si, nu) + e(mu, si)*e(rh, nu), 2),
            R(e(mu, nu) * t(rh) * t(si)),
            R(t(mu) * t(nu) * e(rh, si)),
            R(e(mu, nu) * (t(rh)*x(si) + t(si)*x(rh)), 2),
            R((t(mu)*x(nu) + t(nu)*x(mu)) * e(rh, si), 2),
            R(e(mu, nu) * x(rh) * x(si)),
            R(x(mu) * x(nu) * e(rh, si)),
            R(t(mu)*e(nu, rh)*t(si) + t(nu)*e(mu, rh)*t(si) + t(mu)*e(nu, si)*t(rh) + t(nu)*e(mu, si)*t(rh), 4),
            R(t(mu)*e(nu, rh)*x(si) + t(nu)*e(mu, rh)*x(si) + t(mu)*e(nu, si)*x(rh) + t(nu)*e(mu, si)*x(rh), 4),
            R(x(mu)*e(nu, rh)*t(si) + x(nu)*e(mu, rh)*t(si) + x(mu)*e(nu, si)*t(rh) + x(nu)*e(mu, si)*t(rh), 4),
            R(x(mu)*e(nu, rh)*x(si) + x(nu)*e(mu, rh)*x(si) + x(mu)*e(nu, si)*x(rh) + x(nu)*e(mu, si)*x(rh), 4),
            R(t(mu)*t(nu)*t(rh)*t(si)),
            R(t(mu)*t(nu) * (t(rh)*x(si) + t(si)*x(rh)), 2),
            R((t(mu)*x(nu) + t(nu)*x(mu)) * t(rh)*t(si), 2),
            R(t(mu)*t(nu)*x(rh)*x(si)),
            R(x(mu)*x(nu)*t(rh)*t(si)),
            R((t(mu)*x(nu) + t(nu)*x(mu)) * (t(rh)*x(si) + t(si)*x(rh)), 4),
            R((t(mu)*x(nu) + t(nu)*x(mu)) * x(rh)*x(si), 2),
            R(x(mu)*x(nu) * (t(rh)*x(si) + t(si)*x(rh)), 2),
            R(x(mu)*x(nu)*x(rh)*x(si)),
        ]
        rows.append([fac * val for val in tv])
    return sp.Matrix(rows), comps


def fit_in_T21(mat, comps, val_dict, slot):
    rhs = sp.Matrix([val_dict[c][slot] for c in comps])
    sol, params = mat.gauss_jordan_solve(rhs)
    assert params.shape[0] == 0
    return [sol[i] for i in range(21)]


def main():
    t4a, t4b, syms = S1.load_brse_tables()
    tx, ty = R(-1, 2), R(-1, 3)
    ax_v, ay_v = -R(1)/tx, -R(1)/ty
    dpt = (tx - ty, R(3, 5), R(7, 11), R(2, 7))
    s_val = -dpt[0]**2 + dpt[1]**2 + dpt[2]**2 + dpt[3]**2
    mat, comps = build_T21_matrix(dpt)

    ytw_tot, _ = S1.eval_ytw_table_at_point(YT.TABLE6_LN2, YT.TABLE7_LN1, ax_v, ay_v, dpt)
    brse_tot = S1.eval_brse_in_ytw_coords(t4a, t4b, syms, ax_v, ay_v, dpt)

    c_ytw_1 = fit_in_T21(mat, comps, ytw_tot, 1)
    c_brs_1 = fit_in_T21(mat, comps, brse_tot, 1)
    print("=== LOG^1 (T4b) IN 21-TENSOR BASIS (Table 6 vs [BR-SE] T4b) ===")
    for i in range(21):
        diff = c_ytw_1[i] - c_brs_1[i]
        if diff != 0:
            print(f"  T_{i+1:2d}: YTW={float(c_ytw_1[i]):14.6f}  BRSE={float(c_brs_1[i]):14.6f}  diff={diff}  (diff*s^4={sp.simplify(diff*s_val**4)})")
        else:
            print(f"  T_{i+1:2d}: EXACT MATCH")

    c_ytw_0 = fit_in_T21(mat, comps, ytw_tot, 0)
    c_brs_0 = fit_in_T21(mat, comps, brse_tot, 0)
    print("\n=== LOG^0 (T4a) IN 21-TENSOR BASIS (Table 6+7 vs [BR-SE] T4a) ===")
    for i in range(21):
        diff = c_ytw_0[i] - c_brs_0[i]
        if diff != 0:
            print(f"  T_{i+1:2d}: YTW={float(c_ytw_0[i]):14.6f}  BRSE={float(c_brs_0[i]):14.6f}  diff={float(diff):14.6f}")
        else:
            print(f"  T_{i+1:2d}: EXACT MATCH")

    ytw_gh, _ = S1.eval_ytw_table_at_point(YT.TABLE5_LN2, YT.TABLE5_LN1, ax_v, ay_v, dpt)
    dir_gh = S1.eval_ghost_loop_direct(ax_v, ay_v, dpt)
    c_gh_ytw = fit_in_T21(mat, comps, ytw_gh, 0)
    c_gh_dir = fit_in_T21(mat, comps, dir_gh, 0)
    print("\n=== TABLE 5 vs DIRECT GHOST LOOP IN 21-TENSOR BASIS ===")
    for i in range(21):
        diff = c_gh_ytw[i] - c_gh_dir[i]
        if diff != 0:
            print(f"  T_{i+1:2d}: YTW5={float(c_gh_ytw[i]):14.6f}  DIR={float(c_gh_dir[i]):14.6f}  diff={float(diff):14.6f}")
        else:
            print(f"  T_{i+1:2d}: EXACT MATCH")


if __name__ == '__main__':
    main()
