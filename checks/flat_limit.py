"""Compare TW self-energy Eq. (3.6) to the pure-derivative part of YTW Table 6.

Run from any directory with Python and SymPy. Powers of pi and kappa are
stripped as in the table transcription. The five coefficients appear in
the order of YTW Table 1 indices 1, 2, 7 (also 8), 12 and 21.
"""

from pathlib import Path
from runpy import run_path

from sympy import Rational, diff, expand, log, simplify, symbols


def main():
    root = Path(__file__).resolve().parents[1]
    tables = run_path(str(root / "antigravity/calculation/ytw_tables.py"))
    box = tables["bx"]
    # Terms containing any positive power of H in these rows carry at
    # least one scale factor. Extract their scale-factor-independent part
    # from the archived H=1 polynomials, keeping the differential degree.
    zero_scales = {tables["ax"]: 0, tables["ay"]: 0}
    table6 = tables["TABLE6_LN2_PRINTED"]
    degree = {1: 4, 2: 4, 7: 3, 12: 3, 21: 2}
    flat = {}
    for row, power in degree.items():
        term = expand(table6[row].subs(zero_scales))
        flat[row] = term.coeff(box, power)
        assert term == flat[row] * box**power

    # Four-dimensional radial d'Alembertian acting on a function of s.
    s = symbols("s", positive=True)
    def radial_box(f):
        return 4 * s * diff(f, s, 2) + 8 * diff(f, s)

    ell = log(s / 4)
    assert simplify(radial_box(radial_box(ell))) == 0
    radial = simplify(s**2 * radial_box(radial_box(ell**2)))
    assert radial == -32

    # TW Eq. (3.6) is Sigma_flat with overall -i/(60*(2*pi)^4).
    # In -i Sigma the prefactor is -1/(60*16*pi^4).
    weight = -1 / (60 * 16 * radial)
    tw = {1: Rational(23, 2), 2: Rational(61, 2), 7: Rational(-23, 2),
          12: -61, 21: 42}
    print("row    TW converted    YTW Table 6 printed    printed/TW")
    for row, coefficient in tw.items():
        converted = coefficient * weight
        ratio = flat[row] / converted
        print(f"{row:>3}    {str(converted):>12}    {str(flat[row]):>19}    {ratio}")
        assert ratio == (5 if row == 21 else 1)

    a, b, c, e, printed_f = (flat[row] for row in degree)
    metric = b / 2 + e / 4
    longitudinal_without_f = a + b / 2 + 2 * c + 3 * e / 4
    required_f = -longitudinal_without_f
    assert metric == 0
    assert required_f == tw[21] * weight
    assert printed_f == 5 * required_f
    print("flat Ward metric coefficient:", metric)
    print("flat Ward required row 21:", required_f)
    print("flat Ward longitudinal coefficient with printed row 21:",
          longitudinal_without_f + printed_f)


if __name__ == "__main__":
    main()
