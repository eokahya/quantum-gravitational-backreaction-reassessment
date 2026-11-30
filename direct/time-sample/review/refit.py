"""review/refit.py -- independent re-fit (python stdlib Decimal, no Mathematica) of the T(u, ep) tables in
results/T3_<case>_<utag>.json.
Verifies fit.wl's Re and Im fits independently, checks condition numbers, diagnoses (7,3,3,3,3) and N=6 Im failure
in 0_pm, runs properly overdetermined subset tests (drop-8-hi/lo, 3/4-grid, even/odd on 28-unk model), and computes
per-case and combined bounds for alpha, gamma, h, lambda and ln^1..3(ep) residuals.
Usage: python3 refit.py [utag]"""
import json, glob, os, sys, re, math
from decimal import Decimal as D, getcontext

getcontext().prec = 600
here = os.path.dirname(os.path.abspath(__file__))
res_dir = os.path.join(here, "..", "results")
utag = sys.argv[1] if len(sys.argv) > 1 else "u2"
PI = D("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651")


def num(s):
    s = s.strip()
    if "`" in s:
        mant, rest = s.split("`", 1)
        ex = rest.split("*^")[1] if "*^" in rest else "0"
    else:
        mant, ex = (s.split("*^") + ["0"])[:2]
    return D(mant) * (D(10) ** int(ex))


def parse_cform(s):
    s = s.replace("*^", "e")
    m = re.match(r"Complex\((.*),(.*)\)", s)
    return complex(float(m.group(1)), float(m.group(2))) if m else complex(float(s))


def infer_exact_ep_bounds(eps_strs):
    """Infer exact decimal powers epHi, epLo from stored 40-digit eps strings and verify."""
    e0 = num(eps_strs[0])
    e1 = num(eps_strs[-1])
    k0 = round(float(e0.log10()))
    k1 = round(float(e1.log10()))
    epHi = D(10) ** k0
    epLo = D(10) ** k1
    # Check they actually match 10^k0, 10^k1 to 35+ digits
    assert abs(e0 - epHi) / epHi < D("1e-35"), f"epHi mismatch: {e0} vs {epHi}"
    assert abs(e1 - epLo) / epLo < D("1e-35"), f"epLo mismatch: {e1} vs {epLo}"
    return epHi, epLo


def solve_ls(A, y):
    """Least squares via column-scaled normal equations with Gaussian elimination + partial pivoting.
    Also returns a pivot ratio diagnostic (max/min diagonal of U) as a rough conditioning proxy for M = As^T As."""
    m, n = len(A), len(A[0])
    assert m > n, f"Underdetermined system: m={m} <= n={n}"
    sc = [max(abs(A[i][j]) for i in range(m)) for j in range(n)]
    As = [[A[i][j] / sc[j] for j in range(n)] for i in range(m)]
    M = [[sum(As[i][p] * As[i][q] for i in range(m)) for q in range(n)] for p in range(n)]
    b = [sum(As[i][p] * y[i] for i in range(m)) for p in range(n)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[piv] = M[piv], M[c]
        b[c], b[piv] = b[piv], b[c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f != 0:
                for q in range(c, n):
                    M[r][q] -= f * M[c][q]
                b[r] -= f * b[c]
    diag = [abs(M[c][c]) for c in range(n)]
    # M = As^T As has cond(M) = cond(As)^2; sqrt(max/min diag) is a lower-bound proxy for cond(As)
    cond_proxy = float((max(diag) / min(diag)).sqrt())
    x = [D(0)] * n
    for c in range(n - 1, -1, -1):
        x[c] = (b[c] - sum(M[c][q] * x[q] for q in range(c + 1, n))) / M[c][c]
    x_unsc = [x[j] / sc[j] for j in range(n)]
    r = [sum(A[i][j] * x_unsc[j] for j in range(n)) - y[i] for i in range(m)]
    rel = (sum(v * v for v in r).sqrt()) / (sum(v * v for v in y).sqrt())
    return x_unsc, rel, cond_proxy


def build_cols(md):
    N, jN, j0, K, jP = md
    return (
        [("n", n, j) for n in range(1, N + 1) for j in range(jN + 1)]
        + [("z", 0, j) for j in range(j0 + 1)]
        + [("p", k, j) for k in range(1, K + 1) for j in range(jP + 1)]
    )


def fit_model(eps, y, md):
    cols = build_cols(md)
    A = []
    for e in eps:
        L = e.ln()
        A.append([(e ** (-c[1]) if c[0] == "n" else (D(1) if c[0] == "z" else e ** c[1])) * (L ** c[2]) for c in cols])
    x, rel, cproxy = solve_ls(A, y)
    p0 = [x[i] for i, c in enumerate(cols) if c[0] == "z"]
    return p0, x, cols, rel, cproxy


def main():
    files = sorted(glob.glob(os.path.join(res_dir, f"T3_a_*_{utag}.json")))
    if not files:
        print(f"No files found for utag={utag}")
        return
    out = []
    # Track bounds for primary model (7,2,3,4,3) and worst over well-specified models
    well_models = [
        (6, 2, 3, 4, 3),
        (7, 2, 3, 4, 3),
        (8, 2, 3, 4, 3),
        (6, 2, 3, 5, 3),
        (7, 2, 3, 5, 3),
        (6, 3, 3, 4, 3),
        (6, 2, 3, 3, 3),
    ]
    diag_models = [(7, 3, 3, 3, 3)]

    summary_rows = {}  # case -> dict

    for f in files:
        case = os.path.basename(f)[3:-5]  # e.g. a_alpha_0_pm_shared_u2
        base_case = case.rsplit("_", 1)[0]
        d = json.load(open(f))
        sum_f = os.path.join(res_dir, f"sum_T3_{case}.json")
        sum_d = json.load(open(sum_f)) if os.path.exists(sum_f) else None

        parts = base_case.split("_")
        pj, k, var = parts[1], int(parts[2]), parts[3]
        u = D(1) / (D(10) ** int(utag[1:]))
        assert abs(u - num(d["u"])) / u < D("1e-18")
        n = len(d["eps"])
        epHi, epLo = infer_exact_ep_bounds(d["eps"])
        eps = [epHi * (epLo / epHi) ** (D(i) / D(n - 1)) for i in range(n)]
        dev = max(abs(eps[i] - num(d["eps"][i])) / eps[i] for i in range(n))

        yre = [num(t[0]) for t in d["T"]]
        yim = [num(t[1]) for t in d["T"]]
        eng_re = [num(e[0]) for e in d["engineP0"]]
        eng_im = [num(e[1]) for e in d["engineP0"]]
        norm = (u ** (4 if k == 0 else 3)) / (32 * PI ** 4)
        fac = 1 if k == 0 else 3
        lu2 = u.ln() ** 2

        lines = [f"=== {case}  (u={float(u):.1e}, ep in [{float(epLo):.1e},{float(epHi):.1e}], n={n}, eps_dev={float(dev):.1e}) ==="]

        # Compare against fit.wl on (7,2,3,4,3) and (6,2,3,4,3)
        well_re_d0 = []
        primary_re_dn = None
        primary_im_dn = None
        for md in well_models + diag_models:
            p0_re, x_re, cols, rel_re, cp = fit_model(eps, yre, md)
            p0_im, x_im, _, rel_im, _ = fit_model(eps, yim, md)
            dn_re = [(p0_re[j] - eng_re[j]) * norm for j in range(4)]
            dn_im = [(p0_im[j] - eng_im[j]) * norm for j in range(4)]
            tag = " [DIAG-ILL]" if md in diag_models else ""
            bnd = abs(dn_re[0]) / lu2 * fac
            if md in well_models:
                well_re_d0.append(dn_re[0])
            if md == (7, 2, 3, 4, 3):
                primary_re_dn = dn_re
                primary_im_dn = dn_im
                # Also inspect ep^-7 coefficient
                c7_re = [x_re[i] for i, c in enumerate(cols) if c[0] == "n" and c[1] == 7]
                c7_im = [x_im[i] for i, c in enumerate(cols) if c[0] == "n" and c[1] == 7]
                lines.append(
                    f"  [ep^-7 check in (7,2,3,4,3)] Re(c_7)={[float(z) for z in c7_re]}, Im(c_7)={[float(z) for z in c7_im]}"
                )
            lines.append(
                f"  model {md} ({len(cols):2d} unk, cond~{cp:.1e}){tag} "
                f"Re-res {float(rel_re):.1e} Im-res {float(rel_im):.1e} | "
                f"norm Re dP0 [{', '.join(f'{float(z):+.4g}' for z in dn_re)}] | "
                f"norm Im dP0 [{', '.join(f'{float(z):+.4g}' for z in dn_im)}] | "
                f"LUH2 bnd {float(bnd):.4f}"
            )
            # Cross-check against fit.wl sum_T3 JSON if model present
            if sum_d is not None and md in ((6, 2, 3, 4, 3), (7, 2, 3, 4, 3)):
                m_match = [m for m in sum_d["models"] if tuple(m["model"]) == md]
                if m_match:
                    mm = m_match[0]
                    fw_re = [parse_cform(s).real for s in mm["normRe_dP0"]]
                    fw_im = [parse_cform(s).real for s in mm["normIm_dP0"]]
                    diff_re = max(abs(float(dn_re[j]) - fw_re[j]) for j in range(4))
                    diff_im = max(abs(float(dn_im[j]) - fw_im[j]) for j in range(4))
                    lines.append(
                        f"    -> vs fit.wl {md}: max|Re diff|={diff_re:.2e}, max|Im diff|={diff_im:.2e}"
                    )

        # Properly overdetermined subset tests
        sub_tests = [
            ("drop 8 largest ep (56 pts)", slice(8, n), (7, 2, 3, 4, 3)),
            ("drop 8 smallest ep (56 pts)", slice(0, n - 8), (7, 2, 3, 4, 3)),
            ("3/4 grid i%4!=0 (48 pts)", [i for i in range(n) if i % 4 != 0], (7, 2, 3, 4, 3)),
            ("3/4 grid i%4!=2 (48 pts)", [i for i in range(n) if i % 4 != 2], (7, 2, 3, 4, 3)),
            ("even pts (32 pts) on 28-unk", slice(0, n, 2), (6, 2, 3, 2, 2)),
            ("odd pts  (32 pts) on 28-unk", slice(1, n, 2), (6, 2, 3, 2, 2)),
        ]
        for lab, idx, md in sub_tests:
            if isinstance(idx, slice):
                es, ys_re, ys_im = eps[idx], yre[idx], yim[idx]
            else:
                es = [eps[i] for i in idx]
                ys_re = [yre[i] for i in idx]
                ys_im = [yim[i] for i in idx]
            p0_re, _, cols, rel_re, cp = fit_model(es, ys_re, md)
            p0_im, _, _, rel_im, _ = fit_model(es, ys_im, md)
            dn_re = [(p0_re[j] - eng_re[j]) * norm for j in range(4)]
            dn_im = [(p0_im[j] - eng_im[j]) * norm for j in range(4)]
            if len(es) >= 48:
                well_re_d0.append(dn_re[0])
            lines.append(
                f"  {lab:28s} {md} cond~{cp:.1e} Re-res {float(rel_re):.1e} Im-res {float(rel_im):.1e} | "
                f"norm Re dP0 [{', '.join(f'{float(z):+.4g}' for z in dn_re)}]"
            )

        spread = max(well_re_d0) - min(well_re_d0)
        worst = max(abs(z) for z in well_re_d0)
        worst_bnd = worst / lu2 * fac
        prim_bnd = abs(primary_re_dn[0]) / lu2 * fac
        lines.append(
            f"  -> engine norm Re P0[0]={float(eng_re[0]*norm):.3f}; "
            f"(7,2,3,4,3) norm Re dP0[0]={float(primary_re_dn[0]):+.4f} (bnd {float(prim_bnd):.4f}); "
            f"spread over well-spec models+subsets={float(spread):.3g}; worst bnd={float(worst_bnd):.4f}"
        )
        summary_rows[base_case] = {
            "pj": pj, "k": k, "var": var, "u": float(u), "lu2": float(lu2), "lu": float(abs(u.ln())),
            "d0": float(primary_re_dn[0]), "d1": float(primary_re_dn[1]), "d2": float(primary_re_dn[2]), "d3": float(primary_re_dn[3]),
            "eng0": float(eng_re[0] * norm), "eng1": float(eng_re[1] * norm), "eng2": float(eng_re[2] * norm), "eng3": float(eng_re[3] * norm),
            "prim_bnd": float(prim_bnd), "worst_bnd": float(worst_bnd), "spread": float(spread),
        }
        block = "\n".join(lines)
        print(block, flush=True)
        out.append(block)

    # Combined bounds summary
    sum_lines = ["\n=== COMBINED BOUNDS SUMMARY (" + utag + ", primary model (7,2,3,4,3)) ==="]
    for pj in ("alpha", "gamma"):
        p_rows = [v for v in summary_rows.values() if v["pj"] == pj]
        if not p_rows:
            continue
        tot_prim = sum(r["prim_bnd"] for r in p_rows)
        tot_worst = sum(r["worst_bnd"] for r in p_rows)
        # Signed TW combination: +T0(++) - T0(+-) - 3 T1(++) + 3 T1(+-)
        signed_a = 0.0
        signed_b = 0.0
        signed_d = 0.0
        abs_b = 0.0
        abs_d = 0.0
        for r in p_rows:
            sgn = 1.0 if r["var"] == "pp" else -1.0
            kfac = 1.0 if r["k"] == 0 else -3.0
            signed_a += sgn * kfac * r["d0"] / r["lu2"]
            signed_b += sgn * kfac * r["d1"] / (-r["lu"])  # since LU = ln(u) < 0
            signed_d += sgn * kfac * r["d2"]
            abs_b += abs(kfac * r["d1"]) / r["lu"]
            abs_d += abs(kfac * r["d2"])
        sum_lines.append(
            f"  {pj:5s} ({len(p_rows)} cases): |dLUH2| prim={tot_prim:.4f}, worst={tot_worst:.4f}, signed={signed_a:+.4f} | "
            f"|d(LUH*LE)|={abs_b:.4f} (signed {signed_b:+.4f}) | |d(LE^2)|={abs_d:.4f} (signed {signed_d:+.4f})"
        )
    if all(any(v["pj"] == p for v in summary_rows.values()) for p in ("alpha", "gamma")):
        ba = sum(r["prim_bnd"] for r in summary_rows.values() if r["pj"] == "alpha")
        bg = sum(r["prim_bnd"] for r in summary_rows.values() if r["pj"] == "gamma")
        wa = sum(r["worst_bnd"] for r in summary_rows.values() if r["pj"] == "alpha")
        wg = sum(r["worst_bnd"] for r in summary_rows.values() if r["pj"] == "gamma")
        sum_lines.append(
            f"  Implied shared bounds on h=(a+10g)/18, lam=-(a+4g)/3: "
            f"|dh| <= {(ba+10*bg)/18:.4f} (worst {(wa+10*wg)/18:.4f}) vs gap +12.833; "
            f"|dlam| <= {(ba+4*bg)/3:.4f} (worst {(wa+4*wg)/3:.4f}) vs gap -14.0"
        )
        # Adding the bounds for types unique to (2a) from ledger continuation 12c (alpha <= 0.04, gamma <= 0.28)
        ba_all, bg_all = ba + 0.04, bg + 0.28
        wa_all, wg_all = wa + 0.04, wg + 0.28
        sum_lines.append(
            f"  Including (2a)-only (0.04, 0.28): |da| <= {ba_all:.3f} (worst {wa_all:.3f}), |dg| <= {bg_all:.3f} (worst {wg_all:.3f}); "
            f"|dh| <= {(ba_all+10*bg_all)/18:.4f} (worst {(wa_all+10*wg_all)/18:.4f}), "
            f"|dlam| <= {(ba_all+4*bg_all)/3:.4f} (worst {(wa_all+4*wg_all)/3:.4f})"
        )
    s_block = "\n".join(sum_lines)
    print(s_block)
    out.append(s_block)


if __name__ == "__main__":
    main()
