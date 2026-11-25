"""Recalculate the B addendum's single-log coverage with two fit bases required.

Run with Python, mpmath and the archived JSON: python -B checks/coverage_strict.py
Both contour branches must retain a qualifying fit. Use the same per-cutoff
ranking and the same conditional LUH**2 error propagation as summary2.py.
For the eight types newly assessed in ADDENDUM.md, also apply its separate
LUH**2 uncertainty threshold; earlier accepted types retain their original
selection. A small residual relative to the whole regulated integral can
coexist with a poorly constrained finite coefficient.
"""

import json
import sys
from pathlib import Path

import mpmath as mp

FIT_DIR = Path(__file__).resolve().parents[1] / "claude" / "numcheck" / "final"
sys.path.insert(0, str(FIT_DIR))
import summary2

# The eight entries under "Yeni sonuçlar" in claude/ADDENDUM.md. Their
# publication threshold applies to the combined estimate over both branches.
ADDENDUM_TYPES = {
    "gamma_k1_c17_2_4_-1_z", "gamma_k1_c17_2_3_0_z", "gamma_k1_c19_2_5_0_z",
    "alpha_k1_c8_1_2_1_n", "alpha_k1_c9_1_3_1_n", "alpha_k1_c11_1_4_1_n",
    "gamma_k1_c13_1_5_0_z", "alpha_k1_c5_0_5_1_w",
}
ADDENDUM_MAX_UNCERTAINTY = mp.mpf("3e-12")
# Lower bounds on total absolute type weight from claude/numcheck/REPORT.md.
WEIGHT_LOWER_BOUND = {"alpha": 31367, "gamma": 22311}


def select_fits(type_name, branch):
    """Filter the fits before ranking alternate precisions at each cutoff."""
    selected = {}
    candidates = []
    for path in sorted(FIT_DIR.glob(f"an_{type_name}_{branch}_L*_*.json")):
        fit = json.loads(path.read_text())
        relative_residual = mp.mpf(fit["rmin"]) / mp.mpf(fit["tmax"])
        if relative_residual > mp.mpf("1e-15"):
            continue
        basis_count = len(fit["accepted"])
        candidates.append(basis_count)
        if basis_count < 2:
            continue
        cutoff = fit["L"]
        rank = (-fit["dps"], relative_residual)
        if cutoff not in selected or rank < selected[cutoff][0]:
            selected[cutoff] = (rank, fit)
    return [item[1] for item in selected.values()], candidates


def branch_uncertainty(fits, branch, order):
    """Propagate fit differences under the addendum's no-cancellation assumption."""
    bound = mp.mpf(0)
    for i in range(4):
        for j in range(4 - i):
            if i + j < 2:
                continue
            unit = {(i, j): mp.mpf(1)}
            if branch == "pp":
                weight = summary2.cc.contrib_from_Pi(unit, {}, order)["LU2"]
            else:
                weight = summary2.cc.contrib_from_Pi({}, unit, order)["LU2"]
            estimates = []
            for fit in fits:
                delta = mp.mpc(*map(mp.mpf, fit["D"][i]))
                spread = mp.mpf(fit["unc"][i])
                log_cutoff = mp.mpf(fit["L"]) * mp.log(10)
                estimates.append((abs(delta) + spread) / log_cutoff ** j)
            bound += abs(weight) * min(estimates)
    return bound


def main():
    # Derive the available type names from the two library-polynomial exports.
    export = FIT_DIR.parent / "export"
    branches = [
        {p.name.removesuffix(f"_{branch}_Tfull.json")
         for p in export.glob(f"*_{branch}_Tfull.json")}
        for branch in ("pp", "pm")
    ]
    if branches[0] != branches[1] or not ADDENDUM_TYPES <= branches[0]:
        raise ValueError("The branch exports do not match the addendum dataset.")
    totals = {p: [] for p in WEIGHT_LOWER_BOUND}
    print("Reselection of the B addendum types: relative residual <= 1e-15, at least two accepted bases.")
    print("For the eight newly assessed addendum types, require a propagated LUH^2 uncertainty <= 3e-12.")
    for name in sorted(branches[0]):
        projection, order_tag, *_ = name.split("_")
        order = int(order_tag.removeprefix("k"))
        fits = {}
        for branch in ("pp", "pm"):
            fits[branch], counts = select_fits(name, branch)
            if not fits[branch]:
                print(f"{name} {branch}: no qualifying fit; residual-passing basis counts {counts}")
        if not all(fits.values()):
            continue
        plus = summary2.lib_Pi(name + "_pp", order)
        minus = summary2.lib_Pi(name + "_pm", order)
        weight = abs(summary2.cc.contrib_from_Pi(plus, minus, order)["LU2"])
        error = sum(branch_uncertainty(fits[b], b, order) for b in ("pp", "pm"))
        if name in ADDENDUM_TYPES and error > ADDENDUM_MAX_UNCERTAINTY:
            print(f"{name}: {len(fits['pp'])}/{len(fits['pm'])} qualifying cutoffs (++/+-); "
                  f"excluded by propagated LUH^2 uncertainty {mp.nstr(error, 8)} > 3e-12")
            continue
        totals[projection].append((weight, error))
        print(f"{name}: kept {len(fits['pp'])}/{len(fits['pm'])} cutoffs (++/+-); "
              f"absolute weight {mp.nstr(weight, 12)}")
    for projection, values in totals.items():
        weight = sum(x[0] for x in values)
        error = sum(x[1] for x in values)
        denominator = WEIGHT_LOWER_BOUND[projection]
        ratio = 100 * weight / denominator
        print(f"{projection}: {len(values)} types; absolute weight {mp.nstr(weight, 10)}; "
              f"denominator >= {denominator}; percentage at lower-bound denominator "
              f"{float(ratio):.2f}% (~{float(ratio):.0f}%); summed conditional LUH^2 "
              f"uncertainty {mp.nstr(error, 3)}")


if __name__ == "__main__":
    main()
