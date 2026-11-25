"""Compare the independent input polynomials for YTW v1 Tables 5, 6 and 7.

Run from any directory with Python and SymPy. A and the standalone Ward
implementation use H=1 and strip pi**-4. The two B records retain both.
All comparisons use exact rational polynomial coefficients, before applying
differential operators or inferring rows by reflection.
"""

import json
import runpy
from pathlib import Path

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
A_PATH = ROOT / "antigravity/calculation/ytw_tables.py"
WARD_PATH = ROOT / "antigravity/ward/verify_ward_ytw26_v1.py"
DATA = ROOT / "claude/transcriptions"
a, ap, H, box, d0 = sp.symbols("a ap H box d0")
GENS = (a, ap, H, box, d0)
ROWS = {1, 2, 3, 5, 7, 9, 11, 12, 13, 14, 16, 18, 19, 21}
COLUMNS = [
    (5, "ln2", "table5_ghost_nonlocal", "TABLE5_LN2_PRINTED"),
    (5, "ln", "table5_ghost_nonlocal", "TABLE5_LN1_PRINTED"),
    (6, "ln2", "table6_total_double_log", "TABLE6_LN2_PRINTED"),
    (7, "ln", "table7_total_single_log", "TABLE7_LN1_PRINTED"),
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def polynomial(expression):
    expression = sp.sympify(expression)
    require(not expression.atoms(sp.Float), "Inexact table coefficient")
    return sp.Poly(expression, *GENS, domain=sp.QQ)


def h1(poly):
    return polynomial(poly.as_expr().subs(H, 1))


def from_a(expression, module):
    symbols = {module["ax"]: a, module["ay"]: ap, module["bx"]: box, module["d0"]: d0}
    return polynomial(sp.sympify(expression).xreplace(symbols))


def alternate(one, two, key):
    # Each ambiguous cell has one alternative in B2; B1 also records a minus
    # reading for Table 5 row 9, which B2 did not transcribe separately.
    left = one["alternative_readings"][key]["numerator_over_common_denominator"]
    others = two["alternative_readings"]
    require(len(others) == 1, f"Unexpected number of B2 alternatives for {key}")
    right = others[0]["numerator_over_common_denominator_expanded"]
    p = polynomial(sp.pi**4 * sp.sympify(left) / sp.sympify(one["common_denominator"]))
    q = polynomial(sp.pi**4 * sp.sympify(right) / sp.sympify(two["common_denominator_sympy"]))
    require(p == q, f"Different B alternatives for {key}")
    return p


def main():
    b1 = json.loads((DATA / "tables_1.json").read_text())
    b2 = json.loads((DATA / "tables_2.json").read_text())
    antigravity = runpy.run_path(str(A_PATH))
    ward = runpy.run_path(str(WARD_PATH))
    raw_mismatches = []
    main_entries = {}
    b_term_total = 0
    a_term_total = 0
    for table, column, name2, name_a in COLUMNS:
        left = b1[f"table{table}"][column]
        right = b2[name2]["rows"]
        entries = antigravity[name_a]
        require(set(map(int, left)) == set(map(int, right)) == set(entries) == ROWS,
                f"Unexpected row set in Table {table} ({column})")
        b_terms = a_terms = 0
        for row in sorted(ROWS):
            label = (table, column, row)
            one = left[str(row)]
            two = right[str(row)][column] if table == 5 else right[str(row)]
            p = polynomial(sp.pi**4 * sp.sympify(one["expr_sympy"]))
            q = polynomial(sp.pi**4 * sp.sympify(two["expr"]))
            require(p == q, f"B1 and B2 differ at {label}")
            av = from_a(entries[row], antigravity)
            if av != h1(p):
                raw_mismatches.append(label)
            main_entries[label] = one, two, p, av
            b_terms += len(p.terms())
            a_terms += len(av.terms())
        print(f"Table {table} {column}: 14 B1/B2 cells identical at symbolic H. "
              f"{b_terms} B primary / {a_terms} A nonzero cell-monomials.")
        b_term_total += b_terms
        a_term_total += a_terms

    require(raw_mismatches == [(5, "ln", 9)], f"A vs literal B differences: {raw_mismatches}")
    print(f"B1/B2 primary: {len(main_entries)}/56 cells, {b_term_total} expanded monomials at generic H.")
    print("A vs literal B at H=1: 55/56. Differing cell: Table 5 single-log row 9.")

    one, two, primary, av = main_entries[5, "ln", 9]
    plus = alternate(one, two, "plus")
    minus_data = one["alternative_readings"]["minus"]["numerator_over_common_denominator"]
    minus = polynomial(sp.pi**4 * sp.sympify(minus_data) / sp.sympify(one["common_denominator"]))
    require(av == h1(plus) and av != h1(minus), "Table 5 row 9 sign check failed")
    require(all(m[GENS.index(box)] >= 2 for p in (primary, plus, minus) for m in p.monoms()),
            "Table 5 row 9 has a term below box**2")
    print("Table 5 single-log row 9: both B primaries use juxtaposition (product). "
          "the plus alternatives in B1/B2 equal A. B1 also records minus. Each reading is divisible by box**2.")

    one, two, primary, av = main_entries[5, "ln", 1]
    reduced = alternate(one, two, "inner_H3_absent")
    require(primary != reduced and h1(primary) == h1(reduced) == av, "Table 5 row 1 H check failed")
    print("Table 5 single-log row 1: both B records distinguish the repeated H**3 from its removal. "
          "their polynomials coincide at A's H=1.")
    print(f"A/B1/B2 with shared Table 5 readings: 56/56 cells, {a_term_total} nonzero cell-monomials.")

    one, two, first, _ = main_entries[7, "ln", 18]
    both = alternate(one, two, "bracket_after_16")
    observed = (both - first).as_expr()
    delta = 155 * a * ap * (a - ap) * H**3 * d0 * box / 256
    require(polynomial(observed - delta).is_zero, "Unexpected row 18 difference")
    for title, table7, row18 in [("16-first", "TABLE7_PRINTED_A", first),
                                 ("16-both", "TABLE7_PRINTED_B", both)]:
        count = 0
        terms = 0
        for table, column, name in [(6, "ln2", "TABLE6_PRINTED"), (7, "ln", table7)]:
            require(set(ward[name]) == ROWS, f"Unexpected verifier rows for {title}/{table}")
            for row, item in ward[name].items():
                p = row18 if table == 7 and row == 18 else main_entries[table, column, row][2]
                require(from_a(item, ward) == h1(p), f"Ward verifier differs at {title}/{table}/{row}")
                terms += len(h1(p).terms())
                count += 1
        print(f"Ward verifier, {title}: {count}/28 total-kernel cells match B1 and B2, {terms} cell-monomials.")
    print("Table 7 single-log row 18: pi^4 times (16-both minus 16-first) = 155*a*ap*(a-ap)*H^3*d0*box/256.")
    print("Scope: the 14 printed rows per column. No reflected rows, tensor basis, contact terms, or Ward action tested.")


if __name__ == "__main__":
    main()
