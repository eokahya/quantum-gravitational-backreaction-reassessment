"""Step 1 Final Verification Suite (Checks 1A, 1B, 1C, 1D) for YTW26 Tables 5, 6, 7:
  1A: Reflection symmetry (YTW26 eqs. 38-39) on all 4 tables (both PRINTED and FIXED).
  1B: Table 6 + Table 7 vs [BR-SE] Tables 4a & 4b at 3 independent generic points (x != x').
  1C: Table 5 vs direct Euler-Lagrange D=4 ghost loop (YTW26 eqs. 11 & 13) at 3 points (x != x'),
      plus check that Table 5 has ZERO logarithmic terms at x != x'.
  1D: Two-leg Ward identity (YTW26 eq. 86) at 3 independent generic points (x != x').
Avoids forbidden variable names (g, X, u, eta, d, f, w, tt).
"""
import os
import sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ytw_tables as yt
from step1_verify_tables import (
    eval_ytw_table_at_point, load_brse_tables, eval_brse_in_ytw_coords, check_ward_distinct
)
from step1_pinpoint_typos import symbolic_ghost_vertex_from_eq11, eval_ghost_from_V

R = sp.Rational


def check_refl_table(name, raw_tbl):
    bad = []
    for idx in yt.SELF_MIRROR:
        expr = sp.expand(raw_tbl[idx])
        mirr = sp.expand(expr.subs({yt.ax: yt.ay, yt.ay: yt.ax, yt.d0: -yt.d0}, simultaneous=True))
        if sp.expand(expr - mirr) != 0:
            bad.append(idx)
    status = "PASS" if not bad else f"FAIL ({bad})"
    print(f"  1A Reflection [{name:22s}]: {7 - len(bad)}/7 self-mirror -> {status}")
    return len(bad) == 0


def run_suite(label, t5_2, t5_1, t6_2, t7_1, br_data, out_V, pts):
    print("\n" + "=" * 78)
    print(f"VERIFICATION SUITE: {label}")
    print("=" * 78)
    ok_refl = all([
        check_refl_table("Table 5 LN2", t5_2),
        check_refl_table("Table 5 LN1", t5_1),
        check_refl_table("Table 6 LN2", t6_2),
        check_refl_table("Table 7 LN1", t7_1),
    ])

    t4a, t4b, syms = br_data
    ok_br, ok_gh, ok_ward = True, True, True
    for idx, (ax_v, ay_v, rvec) in enumerate(pts, 1):
        dt_v = (ax_v - ay_v) / (ax_v * ay_v)
        dpt = (dt_v, rvec[0], rvec[1], rvec[2])
        # 1B: Table 6+7 vs [BR-SE]
        y67, _ = eval_ytw_table_at_point(t6_2, t7_1, ax_v, ay_v, dpt)
        br_res = eval_brse_in_ytw_coords(t4a, t4b, syms, ax_v, ay_v, dpt)
        d0_cnt = sum(1 for k in y67 if y67[k][0] != br_res[k][0])
        d1_cnt = sum(1 for k in y67 if y67[k][1] != br_res[k][1])
        print(f"  1B Pt {idx} (ax={ax_v}, ay={ay_v}): T6+T7 vs [BR-SE] -> log0 diffs: {d0_cnt:3d}/256, log1 diffs: {d1_cnt:3d}/256")
        if d0_cnt or d1_cnt:
            ok_br = False

        # 1C: Table 5 vs direct EL ghost loop
        y5, _ = eval_ytw_table_at_point(t5_2, t5_1, ax_v, ay_v, dpt)
        gh_res = eval_ghost_from_V(out_V, ax_v, ay_v, dpt)
        g0_cnt = sum(1 for k in y5 if y5[k][0] != gh_res[k][0])
        g1_cnt = sum(1 for k in y5 if y5[k][1] != 0 or gh_res[k][1] != 0)
        print(f"  1C Pt {idx} (ax={ax_v}, ay={ay_v}): T5 vs EL ghost   -> log0 diffs: {g0_cnt:3d}/256, log1 nonzero: {g1_cnt:3d}/256")
        if g0_cnt or g1_cnt:
            ok_gh = False

        # 1D: Two-leg Ward identity (86)
        bad_w = check_ward_distinct(t6_2, t7_1, ax_v, ay_v, dpt)
        w0 = sum(1 for item in bad_w if item[1] != 0)
        w1 = sum(1 for item in bad_w if item[2] != 0)
        print(f"  1D Pt {idx} (ax={ax_v}, ay={ay_v}): Ward eq. (86)    -> log0 nonzero: {w0:2d}/16, log1 nonzero: {w1:2d}/16")
        if w0 or w1:
            ok_ward = False

    print(f"SUMMARY [{label}]: Refl={ok_refl}, BR-SE={ok_br}, Ghost={ok_gh}, Ward={ok_ward}")


def main():
    br_data = load_brse_tables()
    out_V = symbolic_ghost_vertex_from_eq11()
    pts = [
        (R(3), R(5), (R(2), R(1), R(3))),
        (R(2), R(7), (R(3), R(2), R(1))),
        (R(11), R(4), (R(5), R(3), R(2))),
    ]
    run_suite("PRINTED (literal YTW26 PDF)",
              yt.TABLE5_LN2_PRINTED, yt.TABLE5_LN1_PRINTED,
              yt.TABLE6_LN2_PRINTED, yt.TABLE7_LN1_PRINTED,
              br_data, out_V, pts)
    run_suite("FIXED (Step 1 verified typos corrected)",
              yt.TABLE5_LN2_FIXED, yt.TABLE5_LN1_FIXED,
              yt.TABLE6_LN2_FIXED, yt.TABLE7_LN1_FIXED,
              br_data, out_V, pts)


if __name__ == '__main__':
    main()
