"""Compare the two released representations after all tensor derivatives, off the light cone."""
import json
import sys
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'antigravity' / 'calculation'))
import ytw_tables as A
from step1_exact_diff import build_box_d0_table, dt_v, eval_table_in_BR21

symbols = {'box': A.bx, 'd0': A.d0, 'a': A.ax, 'ap': A.ay,
           'H': sp.Integer(1), 'Pi': sp.pi}
source = json.loads((ROOT / 'claude/reconcile/corrected_tables_strings.json').read_text())

def difference(antigravity, name):
    """The A matrices omit pi^-4. B gives all 21 entries including reflection partners."""
    b = {i: sp.expand(sp.pi**4 * sp.sympify(expr, locals=symbols))
         for i, expr in enumerate(source[name], 1)}
    a = A.expand_table_with_reflection(antigravity)
    assert b == A.expand_table_with_reflection({i: b[i] for i in antigravity})
    return {i: sp.expand(a[i] - b[i]) for i in antigravity}

derivatives = build_box_d0_table()
for label, log2, log1, name2, name1 in [
    ('ghost', A.TABLE5_LN2_FIXED, A.TABLE5_LN1_FIXED, 'T5ln2', 'T5ln'),
    ('total', A.TABLE6_LN2_FIXED, A.TABLE7_LN1_FIXED, 'T6ln2', 'T7ln'),
]:
    c2, c1 = difference(log2, name2), difference(log1, name1)
    assert any(c2.values()) or any(c1.values())
    log_piece, constant = eval_table_in_BR21(c2, c1, *derivatives)
    delta_eta = (A.ax - A.ay) / (A.ax * A.ay)
    for piece in [constant, log_piece]:
        assert all(sp.cancel(v.subs(dt_v, delta_eta)) == 0 for v in piece.values())
    print(label, '21/21 pointwise structures agree in both log sectors')
