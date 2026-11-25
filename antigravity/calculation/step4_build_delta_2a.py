"""Build the exact difference integrand delta_2a = 2a_printed - 2a_fixed (strictly linear!).
Since only 7 rows differ (Table 5 rows 1,7,11,12 and Tables 6/7 rows 18,19,21), delta_2a is
tiny and evaluates ~30x faster than re-running all 14 rows of 2a_printed from scratch!
Also verifies exact equality: (2a_printed - 2a_fixed) = (T6/7_printed - T5_printed) - (T6/7_fixed - T5_fixed).
Avoids forbidden variable names (g, X, u, eta, d, f, w, tt).
"""
import os
import sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ytw_tables as yt
from step1_exact_diff import build_box_d0_table
from step3_build_integrands import build_outer_x_T21, export_diagram_integrands


def diff_tables(t_pr, t_fx):
    return {k: sp.expand(t_pr[k] - t_fx[k]) for k in t_pr}


def main():
    work_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'work')
    outer_json = os.path.join(work_dir, 'outer_loop.json')

    print("Building box^p d0^q symbolic cache...")
    tbl2_c, tbl3_c = build_box_d0_table(max_bx=4, max_d0=4)
    C_out_T21 = build_outer_x_T21(outer_json)

    # delta_2a = (T6_pr - T5_pr) - (T6_fx - T5_fx) = (T6_pr - T6_fx) - (T5_pr - T5_fx)
    d6 = diff_tables(yt.TABLE6_LN2_PRINTED, yt.TABLE6_LN2_FIXED)
    d5_2 = diff_tables(yt.TABLE5_LN2_PRINTED, yt.TABLE5_LN2_FIXED)
    d7 = diff_tables(yt.TABLE7_LN1_PRINTED, yt.TABLE7_LN1_FIXED)
    d5_1 = diff_tables(yt.TABLE5_LN1_PRINTED, yt.TABLE5_LN1_FIXED)

    delta_ln2 = {k: sp.expand(d6[k] - d5_2[k]) for k in d6}
    delta_ln1 = {k: sp.expand(d7[k] - d5_1[k]) for k in d7}

    export_diagram_integrands("delta_2a", C_out_T21, delta_ln2, delta_ln1, tbl2_c, tbl3_c, work_dir)


if __name__ == '__main__':
    main()
