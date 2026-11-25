"""Step 4A: Build exact Mathematica integrands for diagram (2a) = (Table 6 + Table 7) - (Table 5)
using the EXACT same pipeline calibrated on (2b) (zero changes to outer loop or normalization!).
Generates BOTH 2a_fixed (using Step 1 verified tables) and 2a_printed (literal YTW26 PDF tables).
Strictly avoids forbidden variable names (g, X, u, eta, d, f, w, tt).
"""
import os
import sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ytw_tables as yt
from step1_exact_diff import build_box_d0_table
from step3_build_integrands import build_outer_x_T21, export_diagram_integrands


def sub_tables(tbl_tot, tbl_gh):
    """Return exact difference tbl_tot - tbl_gh on all 14 non-reflected rows."""
    out = {}
    for k in tbl_tot:
        out[k] = sp.expand(tbl_tot[k] - tbl_gh[k])
    return out


def main():
    work_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'work')
    outer_json = os.path.join(work_dir, 'outer_loop.json')
    assert os.path.exists(outer_json), f"Missing {outer_json}"

    print("Building box^p d0^q symbolic cache...")
    tbl2_c, tbl3_c = build_box_d0_table(max_bx=4, max_d0=4)

    C_out_T21 = build_outer_x_T21(outer_json)

    # Pure graviton 1-loop self-energy = (Total: Table 6 + Table 7) - (Ghost: Table 5)
    grav_ln2_fixed = sub_tables(yt.TABLE6_LN2_FIXED, yt.TABLE5_LN2_FIXED)
    grav_ln1_fixed = sub_tables(yt.TABLE7_LN1_FIXED, yt.TABLE5_LN1_FIXED)
    export_diagram_integrands("2a_fixed", C_out_T21, grav_ln2_fixed, grav_ln1_fixed, tbl2_c, tbl3_c, work_dir)

    grav_ln2_printed = sub_tables(yt.TABLE6_LN2_PRINTED, yt.TABLE5_LN2_PRINTED)
    grav_ln1_printed = sub_tables(yt.TABLE7_LN1_PRINTED, yt.TABLE5_LN1_PRINTED)
    export_diagram_integrands("2a_printed", C_out_T21, grav_ln2_printed, grav_ln1_printed, tbl2_c, tbl3_c, work_dir)


if __name__ == '__main__':
    main()
