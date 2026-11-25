"""Step 3A: Contract our from-scratch outer loop O_out[(proj, k)] with the 21 [BR-SE] basis
tensors T_1..T_21 in exact regulated [BR] form (keeping exact Mw, My, Mz, sigz, sigy for both
++ and +- Schwinger-Keldysh variations), verify O(3) invariance, and build exact Mathematica
integrands for diagram (2b) using YTW26 Table 5 (both FIXED and PRINTED)!

Strictly avoids forbidden variable names (g, X, u, eta, d, f, w, tt) and forbidden project files.
"""
import os
import sys
import json
from fractions import Fraction
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ytw_tables as yt
from step1_exact_diff import dt_v, s_v, L_v, build_box_d0_table, decompose_D_i_into_BR_21

R = sp.Rational
R4 = range(4)
MET = (-1, 1, 1, 1)

# Clean symbolic variables (none in {g, X, u, eta, d, f, w, tt}!)
u0, u1, u2 = sp.symbols('u0 u1 u2')
W2, Y2, Z2 = sp.symbols('W2 Y2 Z2')
Mw, My, Mz = sp.symbols('Mw My Mz')
Lw, Ly, Lz = sp.symbols('Lw Ly Lz')  # Lw = ln(H^2 W2), Ly = ln(H^2 Y2), Lz = ln(H^2 Z2)
sigz, sigy = sp.symbols('sigz sigy')  # ++: (-1, -1), +-: (+1, +1)
LN2 = sp.Symbol('LN2')  # ln(2), from ln(H^2 Y2 / 4) = Ly - 2*LN2

# Temporary 2D spatial frame symbols for exact O(3)-invariant contraction:
rx, qx, qy = sp.symbols('rx qx qy')
r1sq, r2sq, rysq = sp.symbols('r1sq r2sq rysq')


def eta_val(i1, i2):
    return MET[i1] if i1 == i2 else 0


def kron0(i1):
    return 1 if i1 == 0 else 0


def build_outer_x_T21(outer_json_path):
    """Contract O_out[(proj, k)] with all 21 [BR-SE] Table 3 tensors T_1..T_21 (with upper indices
    in [BR] coords: eta^{ab}, t^a = delta^a_0, D^a = tilde y^a = (y0, -rx-qx, -qy, 0))!
    Wait: DOUBLE-CHECK the sign of t^a in [BR-SE] Table 3 vs step1_exact_diff.py!!
    In step1_exact_diff.py & step1_diagnose_21.py (which passed 0/256 diffs against [BR-SE]!):
      t^a = (1, 0, 0, 0) = delta^a_0  (note [BR] eq. (2.8a): t_mu = eta_{mu 0} = -delta^0_mu,
      so raising with eta^{mu nu} gives t^mu = eta^{mu 0} t_0 = (-1)(-1) delta^mu_0 = +delta^mu_0!)
      D^a = tilde y^a = (y0, y_vec) where y0 = -i*sigy*My = -dt_v, y_vec = -(r'_vec + r''_vec)
          = (-rx - qx, -qy, 0)!
    Returns dict:
      C_out_T21[(proj, k)][m] = sympy expr in (u0, u1, u2, W2, Y2, Z2, Mw, My, Mz, sigz, sigy, Lw, Lz)
      for m = 1..21!
    """
    with open(outer_json_path, 'r', encoding='utf-8') as fh:
        serial = json.load(fh)

    # Precompute the 21 [BR-SE] basis tensors T_m^{al be, rh si} on the 10x10 symmetric pairs
    # in the 2D frame r' = (rx, 0, 0), r'' = (qx, qy, 0), y_vec = (-rx-qx, -qy, 0), y0 = -I*sigy*My!
    y0_sym = -sp.I * sigy * My
    Dvec = [y0_sym, -rx - qx, -qy, sp.Integer(0)]
    sym_pairs = [(a, b) for a in R4 for b in range(a, 4)]

    e = eta_val
    t = kron0
    Dv = lambda idx: Dvec[idx]

    # Store T_mats[m][(p_al, p_rh)] for m = 1..21
    T_mats = {m: {} for m in range(1, 22)}
    for p1 in sym_pairs:
        mu, nu = p1
        for p2 in sym_pairs:
            rh, si = p2
            vals = [
                R(e(mu, nu) * e(rh, si)),
                R(e(mu, rh)*e(si, nu) + e(mu, si)*e(rh, nu), 2),
                R(e(mu, nu) * t(rh) * t(si)),
                R(t(mu) * t(nu) * e(rh, si)),
                R(e(mu, nu), 2) * (t(rh)*Dv(si) + t(si)*Dv(rh)),
                R(e(rh, si), 2) * (t(mu)*Dv(nu) + t(nu)*Dv(mu)),
                e(mu, nu) * Dv(rh) * Dv(si),
                Dv(mu) * Dv(nu) * e(rh, si),
                R(t(mu)*e(nu, rh)*t(si) + t(nu)*e(mu, rh)*t(si) + t(mu)*e(nu, si)*t(rh) + t(nu)*e(mu, si)*t(rh), 4),
                R(1, 4) * (t(mu)*e(nu, rh)*Dv(si) + t(nu)*e(mu, rh)*Dv(si) + t(mu)*e(nu, si)*Dv(rh) + t(nu)*e(mu, si)*Dv(rh)),
                R(1, 4) * (Dv(mu)*e(nu, rh)*t(si) + Dv(nu)*e(mu, rh)*t(si) + Dv(mu)*e(nu, si)*t(rh) + Dv(nu)*e(mu, si)*t(rh)),
                R(1, 4) * (Dv(mu)*e(nu, rh)*Dv(si) + Dv(nu)*e(mu, rh)*Dv(si) + Dv(mu)*e(nu, si)*Dv(rh) + Dv(nu)*e(mu, si)*Dv(rh)),
                R(t(mu)*t(nu)*t(rh)*t(si)),
                R(t(mu)*t(nu), 2) * (t(rh)*Dv(si) + t(si)*Dv(rh)),
                R(t(rh)*t(si), 2) * (t(mu)*Dv(nu) + t(nu)*Dv(mu)),
                t(mu)*t(nu) * Dv(rh)*Dv(si),
                Dv(mu)*Dv(nu) * t(rh)*t(si),
                R(1, 4) * (t(mu)*Dv(nu) + t(nu)*Dv(mu)) * (t(rh)*Dv(si) + t(si)*Dv(rh)),
                R(1, 2) * (t(mu)*Dv(nu) + t(nu)*Dv(mu)) * Dv(rh)*Dv(si),
                R(1, 2) * Dv(mu)*Dv(nu) * (t(rh)*Dv(si) + t(si)*Dv(rh)),
                Dv(mu)*Dv(nu)*Dv(rh)*Dv(si),
            ]
            for m_idx, v in enumerate(vals, 1):
                ve = sp.expand(v)
                if ve != 0:
                    T_mats[m_idx][(p1, p2)] = ve

    # Outer scalar propagator derivatives in 2D frame r' = (rx, 0, 0), r'' = (qx, qy, 0):
    r1_comp = [None, rx, sp.Integer(0), sp.Integer(0)]
    r2_comp = [None, qx, qy, sp.Integer(0)]

    def scalar_prop_w(kw, d2):
        if kw == 'N':
            if d2 is None:
                return 2 * u0 * u1 / W2
            elif d2 == 0:
                return 2 * u1 / W2 + 4 * sp.I * u0 * u1 * Mw / W2**2
            else:
                return -4 * u0 * u1 * r1_comp[d2] / W2**2
        else:  # 'L'
            if d2 is None:
                return Lw
            elif d2 == 0:
                return -2 * sp.I * Mw / W2
            else:
                return 2 * r1_comp[d2] / W2

    def scalar_prop_z(kz, d3):
        if kz == 'N':
            if d3 is None:
                return 2 * u0 * u2 / Z2
            elif d3 == 0:
                return 2 * u2 / Z2 - 4 * sp.I * sigz * u0 * u2 * Mz / Z2**2
            else:
                return 4 * u0 * u2 * r2_comp[d3] / Z2**2
        else:  # 'L'
            if d3 is None:
                return Lz
            elif d3 == 0:
                return 2 * sp.I * sigz * Mz / Z2
            else:
                return -2 * r2_comp[d3] / Z2

    def reduce_2d_to_scalars(expr):
        """Reduce O(3)-invariant polynomial in (rx, qx, qy) to exact polynomial in (W2, Y2, Z2, Mw, My, Mz),
        verifying strict O(3) invariance (only even qy, zero leftover rx after substitution)!"""
        e0 = sp.expand(expr)
        if e0 == 0:
            return sp.Integer(0)
        # Step 1: check all powers of qy are even and substitute qy^2 -> r2sq - qx^2
        p_qy = sp.Poly(e0, qy)
        e1 = sp.Integer(0)
        for (pq,), cf in p_qy.terms():
            assert pq % 2 == 0, f"O(3) VIOLATION: odd qy^{pq}!"
            e1 += cf * (r2sq - qx**2)**(pq // 2)
        e1 = sp.expand(e1)
        # Step 2: check qx only appears as (rx*qx)^k -> substitute qx = r12 / rx
        r12 = R(1, 2) * (rysq - r1sq - r2sq)
        e2 = sp.expand(e1.subs(qx, r12 / rx))
        # Verify NO negative powers of rx and NO odd powers of rx!
        num, den = sp.fraction(sp.together(e2))
        assert not den.has(rx), f"O(3) VIOLATION: leftover rx in denominator: {den}"
        p_rx = sp.Poly(sp.expand(num), rx)
        e3 = sp.Integer(0)
        for (pr,), cf in p_rx.terms():
            assert pr % 2 == 0, f"O(3) VIOLATION: odd rx^{pr}!"
            e3 += cf * (r1sq)**(pr // 2)
        e3 = sp.expand(e3 / den)
        # Step 3: substitute r1sq = W2 - Mw^2, r2sq = Z2 - Mz^2, rysq = Y2 - My^2!
        return sp.expand(e3.subs({r1sq: W2 - Mw**2, r2sq: Z2 - Mz**2, rysq: Y2 - My**2}))

    C_out_T21 = {}
    for ch_name, blocks in serial.items():
        print(f"Contracting channel {ch_name} ({len(blocks)} blocks) with T_1..T_21...")
        res_m = {m: sp.Integer(0) for m in range(1, 22)}
        for blk in blocks:
            kw, d2, kz, d3, upow = blk['kw'], blk['d2'], blk['kz'], blk['d3'], blk['upow']
            pw_s = scalar_prop_w(kw, d2)
            pz_s = scalar_prop_z(kz, d3)
            if pw_s == 0 or pz_s == 0:
                continue
            # Include outer vertex u0^{-2} * u0^{-upow} = u0^{-2 - upow}!
            scalar_fac = sp.expand(u0**(-2 - upow) * pw_s * pz_s)
            tens_list = blk['tens']
            for m in range(1, 22):
                Tm = T_mats[m]
                acc = sp.Integer(0)
                for a1, b1, a2, b2, cf_str in tens_list:
                    tv = Tm.get(((a1, b1), (a2, b2)), None)
                    if tv is None:
                        continue
                    m1 = 1 if a1 == b1 else 2
                    m2 = 1 if a2 == b2 else 2
                    acc += sp.Rational(cf_str) * m1 * m2 * tv
                if acc != 0:
                    res_m[m] += scalar_fac * acc

        # Reduce each res_m[m] from (rx, qx, qy) -> (W2, Y2, Z2, Mw, My, Mz) and verify O(3)!
        C_out_T21[ch_name] = {}
        nz_cnt = 0
        for m in range(1, 22):
            red = reduce_2d_to_scalars(res_m[m])
            if red != 0:
                nz_cnt += 1
            C_out_T21[ch_name][m] = red
        print(f"  {ch_name}: {nz_cnt}/21 nonzero T_m contractions (O(3) invariance PASS!)")

    return C_out_T21


def eval_ytw_in_BR21_raw(tbl_ln2, tbl_ln1, tbl2_c, tbl3_c):
    """Same as step1_exact_diff.eval_table_in_BR21, EXCEPT WITHOUT the -64 factor,
    returning exact coefficients of T_1..T_21 in -i Sigma_BR^{al be, rh si} * pi^4 / kappa^2,
    expressed in (u1, u2, My, sigy, Y2) and L_v = Ly - 2*LN2!
    Remember: ax = 1/u1, ay = 1/u2, dt_v = i*sigy*My, s_v = Y2!
    """
    full2 = yt.expand_table_with_reflection(tbl_ln2) if tbl_ln2 else {}
    full3 = yt.expand_table_with_reflection(tbl_ln1) if tbl_ln1 else {}
    tot = {m: sp.Integer(0) for m in range(1, 22)}
    for i_idx in range(1, 22):
        H_tot = sp.Integer(0)
        for tbl_c, f_cache in ((full2, tbl2_c), (full3, tbl3_c)):
            if i_idx not in tbl_c:
                continue
            poly = sp.Poly(tbl_c[i_idx], yt.bx, yt.d0)
            for (p_bx, q_d0), c_aa in poly.terms():
                H_tot += c_aa * f_cache[(p_bx, q_d0)]
        H_tot = sp.expand(H_tot)
        if H_tot == 0:
            continue
        dec = decompose_D_i_into_BR_21(i_idx, H_tot)
        for m, val in dec.items():
            tot[m] = sp.expand(tot[m] + val)

    subs_reg = {
        yt.ax: 1 / u1,
        yt.ay: 1 / u2,
        dt_v: sp.I * sigy * My,
        s_v: Y2,
        L_v: Ly - 2 * LN2,
    }
    out = {}
    for m in range(1, 22):
        out[m] = sp.expand(tot[m].subs(subs_reg))
    return out


def expr_to_wl(expr):
    """Convert sympy expression in (u0, u1, u2, W2, Y2, Z2, Mw, My, Mz, Lw, Ly, Lz, LN2)
    into clean Mathematica syntax using [BR] / Spatial.wl / TimeIntegrals.wl symbol names:
      u0 -> u, u1 -> u1, u2 -> u2, W2 -> W2, Y2 -> Y2, Z2 -> Z2,
      Mw -> Mw, My -> My, Mz -> Mz,
      Lw -> Log[H^2 W2], Ly -> Log[H^2 Y2], Lz -> Log[H^2 Z2], LN2 -> Log[2]!
    """
    s = sp.mathematica_code(expr)
    # Replace symbols carefully (word boundaries)
    import re
    s = re.sub(r'\bu0\b', 'u', s)
    s = re.sub(r'\bLw\b', 'Log[H^2 W2]', s)
    s = re.sub(r'\bLy\b', 'Log[H^2 Y2]', s)
    s = re.sub(r'\bLz\b', 'Log[H^2 Z2]', s)
    s = re.sub(r'\bLN2\b', 'Log[2]', s)
    return s


def export_diagram_integrands(diag_name, C_out_T21, tbl_ln2, tbl_ln1, tbl2_c, tbl3_c, work_dir):
    """Contract C_out_T21 with (tbl_ln2, tbl_ln1) for BOTH ++ (sigz=-1, sigy=-1) and
    +- (sigz=+1, sigy=+1), collect by (W2, Y2, Z2, log_type) master types, and write clean
    Mathematica .wl files to work_dir!"""
    print("\n" + "=" * 76)
    print(f"EXPORTING INTEGRANDS FOR DIAGRAM: {diag_name}")
    print("=" * 76)
    S_21 = eval_ytw_in_BR21_raw(tbl_ln2, tbl_ln1, tbl2_c, tbl3_c)

    # Check whether double logs (Lw*Ly or Lz*Ly) occur!
    out_wl_path = os.path.join(work_dir, f"integrand_{diag_name}.wl")
    lines = [
        f"(* Auto-generated by decisive/A/step3_build_integrands.py for {diag_name} *)",
        f"(* Convention: in [BR] (3.50) units kappa^4 H^2 / (2^7 pi^4), the contribution is",
        f"   -(2/Pi^4) * (d/du)^k * 2 Re[ T(++) - T(+-) ] where T(v) = Int_u^Lam du1 Int_u1^Lam du2 Int d^3r' d^3r'' expr[ch, v]. *)",
        f"ClearAll[intData];",
        f"intData = <||>;",
    ]

    for ch_name in ('alpha_k0', 'alpha_k1', 'gamma_k0', 'gamma_k1'):
        for var_name, (sz_v, sy_v) in (('++', (-1, -1)), ('+-', (+1, +1))):
            tot = sp.Integer(0)
            for m in range(1, 22):
                oc = C_out_T21[ch_name][m]
                sc = S_21[m]
                if oc == 0 or sc == 0:
                    continue
                oc_v = oc.subs({sigz: sz_v, sigy: sy_v})
                sc_v = sc.subs({sigz: sz_v, sigy: sy_v})
                tot += sp.expand(oc_v * sc_v)
            tot = sp.expand(tot)

            # Group terms by master key: (l_pow, m_pow, n_pow, log_tag)
            # where W2^{-l} Y2^{-m} Z2^{-n} * log_factor!
            terms = sp.Add.make_args(tot) if tot != 0 else []
            grouped = {}
            for tm in terms:
                # Extract powers of W2, Y2, Z2 and presence of Lw, Ly, Lz
                pW = tm.as_coeff_exponent(W2)[1]
                pY = tm.as_coeff_exponent(Y2)[1]
                pZ = tm.as_coeff_exponent(Z2)[1]
                # Make sure we strip W2**pW * Y2**pY * Z2**pZ cleanly:
                rest = sp.expand(tm / (W2**pW * Y2**pY * Z2**pZ))
                has_w = rest.has(Lw)
                has_y = rest.has(Ly)
                has_z = rest.has(Lz)
                if has_w:
                    assert rest.as_coeff_exponent(Lw)[1] == 1
                    rest = rest.subs(Lw, 1)
                if has_y:
                    assert rest.as_coeff_exponent(Ly)[1] == 1
                    rest = rest.subs(Ly, 1)
                if has_z:
                    assert rest.as_coeff_exponent(Lz)[1] == 1
                    rest = rest.subs(Lz, 1)
                assert not (has_w and has_z), "Unexpected Lw*Lz!"
                if has_w and has_y:
                    lt = "wy"
                elif has_z and has_y:
                    lt = "zy"
                elif has_w:
                    lt = "w"
                elif has_y:
                    lt = "y"
                elif has_z:
                    lt = "z"
                else:
                    lt = "-"
                key = (-int(pW), -int(pY), -int(pZ), lt)
                grouped[key] = grouped.get(key, sp.Integer(0)) + rest

            # Simplify each group's coefficient
            cleaned = {}
            for k_m, val in sorted(grouped.items()):
                ve = sp.expand(val)
                if ve != 0:
                    cleaned[k_m] = ve

            dlog_keys = [k for k in cleaned if k[3] in ("wy", "zy")]
            max_m = max((k[1] for k in cleaned), default=0)
            print(f"  {diag_name} | {ch_name:8s} | {var_name}: {len(cleaned):3d} master types (max m={max_m}, double-log types={len(dlog_keys)})")
            if dlog_keys:
                print(f"    double-log keys: {dlog_keys}")

            # Emit WL association entry
            wl_entries = []
            for (lp, mp, np_, lt), val in sorted(cleaned.items()):
                wl_val = expr_to_wl(val)
                wl_entries.append(f'  {{{lp}, {mp}, {np_}, "{lt}"}} -> ({wl_val})')
            body = ",\n".join(wl_entries)
            lines.append(f'intData[{{"{ch_name}", "{var_name}"}}] = <|\n{body}\n|>;')

    with open(out_wl_path, 'w', encoding='utf-8') as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"Wrote {out_wl_path} ({os.path.getsize(out_wl_path)} bytes)")


def main():
    work_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'work')
    outer_json = os.path.join(work_dir, 'outer_loop.json')
    assert os.path.exists(outer_json), f"Missing {outer_json} — run step2_props_and_outer.py first!"

    print("Building box^p d0^q symbolic cache...")
    tbl2_c, tbl3_c = build_box_d0_table(max_bx=4, max_d0=4)

    C_out_T21 = build_outer_x_T21(outer_json)

    # STOP GATE DISCIPLINE: Build ONLY (2b) integrands first!
    # Do NOT build or run (2a) until (2b) passes calibration (alpha = 234, gamma = -400/3)!
    export_diagram_integrands("2b_fixed", C_out_T21, yt.TABLE5_LN2_FIXED, yt.TABLE5_LN1_FIXED, tbl2_c, tbl3_c, work_dir)
    export_diagram_integrands("2b_printed", C_out_T21, yt.TABLE5_LN2_PRINTED, yt.TABLE5_LN1_PRINTED, tbl2_c, tbl3_c, work_dir)


if __name__ == '__main__':
    main()
