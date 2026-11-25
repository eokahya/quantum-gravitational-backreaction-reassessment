"""Pinpoint EVERY exact symbolic difference between:
  (A) YTW26 Table 6 (ln^2) and [BR-SE] Table 4b (log^1 part at x != x'),
  (B) YTW26 Table 6 + Table 7 and [BR-SE] Table 4a (log^0 part at x != x'),
  (C) YTW26 Table 5 and exact Euler-Lagrange D=4 ghost loop from YTW26 eq. (11).
"""
import os
import sys
import itertools
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ytw_tables as YT
import step1_verify_tables as S1
import step1_diagnose_21 as D21

R = sp.Rational
R4 = range(4)
MET = (-1, 1, 1, 1)


def symbolic_ghost_vertex_from_eq11():
    """Derive delta S_gh / delta h_{mu nu} directly from YTW26 eq. (11) at D=4, H=1
    using exact symbolic jet differentiation (zero hand algebra!) and verify against
    step1_verify_tables.eval_ghost_loop_direct."""
    # Coordinates: tau_x; scale factor a(tau) with da/dtau = a^2.
    # Eq. (11) at D=4:
    #   L_gh = -a^2 c_bar^{mu,nu} [ 2 g_{r(mu} d_{nu)} + g_{mu nu,r} + 2 a g_{mu nu} delta^0_r ] c^r
    #          + (a^2 c_bar^mu)_{,mu} eta^{rs} [ g_{nr} d_s + 1/2 g_{rs,n} + a g_{rs} delta^0_n ] c^n
    # Notice: g_{ab} = eta_{ab} + kappa h_{ab}. We want the O(kappa^1) piece L_gh^(1),
    # and then the Euler-Lagrange derivative:
    #   V^{al be} = dL/dh_{al be} - d_ga (dL / d(h_{al be, ga}))  (symmetrized over al, be).
    # Wait: c_bar^{mu,nu} = eta^{nu s} d_s c_bar^mu.
    # Let's represent each monomial as (coeff, p_a, pcb, Ad, qc, Bd) where:
    #   coeff * a^{p_a} * (d_{Ad} c_bar^{pcb}) * (d_{Bd} c^{qc}).
    # Taking d_ga of [a^{p_a} * (d_{Ad} c_bar^{pcb}) * (d_{Bd} c^{qc})]:
    #   gives (p_a * delta^0_ga) * a^{p_a+1} * (d_{Ad} c_bar)(d_{Bd} c)
    #       + a^{p_a} * (d_{Ad + (ga,)} c_bar)(d_{Bd} c)
    #       + a^{p_a} * (d_{Ad} c_bar)(d_{Bd + (ga,)} c).
    out_V = {}  # (al, be) -> dict {(p_a, pcb, Ad, qc, Bd): coeff}

    def add_v(al, be, cf, pa, pcb, Ad, qc, Bd):
        if cf == 0:
            return
        # symmetrize in (al, be)
        for m1, m2 in ((al, be), (be, al)):
            d_map = out_V.setdefault((m1, m2), {})
            key = (pa, pcb, tuple(sorted(Ad)), qc, tuple(sorted(Bd)))
            d_map[key] = d_map.get(key, R(0)) + cf * R(1, 2)

    def add_neg_d(al, be, ga, cf, pa, pcb, Ad, qc, Bd):
        """Add -d_ga [ cf * a^pa * (d_Ad c_bar^pcb) * (d_Bd c^qc) ] to V^{al be}."""
        if cf == 0:
            return
        if ga == 0 and pa != 0:
            add_v(al, be, -cf * pa, pa + 1, pcb, Ad, qc, Bd)
        add_v(al, be, -cf, pa, pcb, Ad + (ga,), qc, Bd)
        add_v(al, be, -cf, pa, pcb, Ad, qc, Bd + (ga,))

    # Part 1 of eq. (11): -a^2 c_bar^{mu,nu} [ g_{r mu} d_nu c^r + g_{r nu} d_mu c^r + g_{mu nu,r} c^r + 2 a g_{mu nu} delta^0_r c^r ]
    # Remember c_bar^{mu,nu} = MET[nu] * d_nu c_bar^mu!
    for mu in R4:
        for nu in R4:
            for rr in R4:
                # 1a: -a^2 MET[nu] (d_nu c_bar^mu) h_{rr mu} (d_nu c^rr) -> wait: d_nu is lower!
                # Check index positions in eq. (11):
                #   -a^{D-2} c_bar^{mu,nu} [ 2 g_{r(mu} d_{nu)} + g_{mu nu,r} + 2 a H g_{mu nu} delta^0_r ] c^r
                # Here mu, nu are contracted between c_bar^{mu,nu} (BOTH UPPER!) and [2 g_{r(mu} d_{nu)} + ...] (BOTH LOWER!).
                # So c_bar^{mu,nu} = eta^{nu s} d_s c_bar^mu -> at s=nu, factor MET[nu] * d_nu c_bar^mu!
                # Wait: 2 g_{r(mu} d_{nu)} c^r = g_{r mu} d_nu c^r + g_{r nu} d_mu c^r!
                add_v(rr, mu, -MET[nu], 2, mu, (nu,), rr, (nu,))
                add_v(rr, nu, -MET[nu], 2, mu, (nu,), rr, (mu,))
                # 1b: -a^2 MET[nu] (d_nu c_bar^mu) h_{mu nu, rr} c^rr -> EL: -d_rr [ -a^2 MET[nu] (d_nu c_bar^mu) c^rr ]
                add_neg_d(mu, nu, rr, -MET[nu], 2, mu, (nu,), rr, ())
                # 1c: -a^2 MET[nu] (d_nu c_bar^mu) * 2 a h_{mu nu} delta^0_rr c^rr
                if rr == 0:
                    add_v(mu, nu, -2 * MET[nu], 3, mu, (nu,), 0, ())

    # Part 2 of eq. (11): +(a^2 c_bar^mu)_{,mu} eta^{rs} [ h_{nr} d_s c^n + 1/2 h_{rs,n} c^n + a h_{rs} delta^0_n c^n ]
    # Expand (a^2 c_bar^mu)_{,mu} = 2 a^3 c_bar^0 + sum_mu a^2 (d_mu c_bar^mu):
    div_cb = [(R(2), 3, 0, ())] + [(R(1), 2, mu, (mu,)) for mu in R4]
    for cf_cb, pa_cb, pcb, Ad_cb in div_cb:
        for rr in R4:
            # eta^{rr ss} nonzero only for ss = rr, value MET[rr]
            ss = rr
            for nn in R4:
                # 2a: + cf_cb * MET[rr] * h_{nn rr} * (d_rr c^nn)
                add_v(nn, rr, cf_cb * MET[rr], pa_cb, pcb, Ad_cb, nn, (ss,))
                # 2b: + (1/2) cf_cb * MET[rr] * h_{rr ss, nn} * c^nn -> EL: -d_nn[...]
                add_neg_d(rr, ss, nn, R(1, 2) * cf_cb * MET[rr], pa_cb, pcb, Ad_cb, nn, ())
                # 2c: + cf_cb * MET[rr] * a * h_{rr ss} * delta^0_nn c^nn
                if nn == 0:
                    add_v(rr, ss, cf_cb * MET[rr], pa_cb + 1, pcb, Ad_cb, 0, ())

    return out_V


def eval_ghost_from_V(out_V, ax_val, ay_val, delta_pt):
    """Evaluate -i Sigma_gh^{mu nu, rh si} * pi^4 / kappa^2 directly from out_V!"""
    # Reuse propagator jet machinery from S1 by calling a clean copy:
    D0, D1, D2, D3 = [R(val) for val in delta_pt]
    s_val = -D0**2 + D1**2 + D2**2 + D3**2
    tau_x0 = -R(1) / ax_val
    tau_y0 = -R(1) / ay_val
    assert tau_x0 - tau_y0 == D0
    _, jet3, _ = S1.compute_f_jets(delta_pt, max_ord=4)

    q_poly = {}
    lin_c = [(-2*D0)/s_val, (2*D1)/s_val, (2*D2)/s_val, (2*D3)/s_val]
    quad_c = [R(-1)/s_val, R(1)/s_val, R(1)/s_val, R(1)/s_val]
    for axis in R4:
        if lin_c[axis] != 0:
            q_poly[tuple(1 if j == axis else 0 for j in R4)] = lin_c[axis]
        q_poly[tuple(2 if j == axis else 0 for j in R4)] = quad_c[axis]

    def pmul4(p1, p2):
        res = {}
        for k1, v1 in p1.items():
            d1 = sum(k1)
            for k2, v2 in p2.items():
                if d1 + sum(k2) <= 4:
                    kk = (k1[0]+k2[0], k1[1]+k2[1], k1[2]+k2[2], k1[3]+k2[3])
                    res[kk] = res.get(kk, R(0)) + v1 * v2
        return {kk: vv for kk, vv in res.items() if vv != 0}

    inv_s_poly = {(0, 0, 0, 0): R(1) / s_val}
    q_pow = {(0, 0, 0, 0): R(1)}
    for m_ord in range(1, 5):
        q_pow = pmul4(q_pow, q_poly)
        sgn = R((-1)**m_ord) / s_val
        for kk, vv in q_pow.items():
            inv_s_poly[kk] = inv_s_poly.get(kk, R(0)) + sgn * vv
    fact4 = [1, 1, 2, 6, 24]
    jet_invs = {kk: inv_s_poly.get(kk, R(0)) * fact4[kk[0]]*fact4[kk[1]]*fact4[kk[2]]*fact4[kk[3]]
                for kk in jet3}

    def deriv_PB(dx_l, dy_l):
        nx0 = sum(1 for a in dx_l if a == 0)
        ny0 = sum(1 for b in dy_l if b == 0)
        base = [0, 0, 0, 0]
        sgn_y = (-1)**len(dy_l)
        for a in dx_l: base[a] += 1
        for b in dy_l: base[b] += 1
        tot = R(0)
        for hx in range(min(2, nx0 + 1)):
            cx = tau_x0 if hx == 0 else R(nx0)
            for hy in range(min(2, ny0 + 1)):
                cy = tau_y0 if hy == 0 else R(ny0)
                tot += sgn_y * ((-1)**hy) * cx * cy * jet_invs[(base[0]-hx-hy, base[1], base[2], base[3])]
        return tot

    def deriv_PA(dx_l, dy_l):
        pb = deriv_PB(dx_l, dy_l)
        base = [0, 0, 0, 0]
        for a in dx_l: base[a] += 1
        for b in dy_l: base[b] += 1
        sgn_y = (-1)**len(dy_l)
        j0, j1 = jet3[tuple(base)]
        return pb - R(1, 2) * sgn_y * j0, -R(1, 2) * sgn_y * j1

    p_cache = {}
    def get_p(ic, icb, dx_l, dy_l):
        key = (ic, icb, dx_l, dy_l)
        if key not in p_cache:
            if ic != icb:
                p_cache[key] = (R(0), R(0))
            elif ic == 0:
                p_cache[key] = (-deriv_PB(dx_l, dy_l), R(0))
            else:
                p_cache[key] = deriv_PA(dx_l, dy_l)
        return p_cache[key]

    def eval_list(a_val, m1, m2):
        # collapse pa
        acc = {}
        for (pa, pcb, Ad, qc, Bd), cf in out_V.get((m1, m2), {}).items():
            key = (pcb, Ad, qc, Bd)
            acc[key] = acc.get(key, R(0)) + cf * (a_val**pa)
        return [(cf, k_[0], k_[1], k_[2], k_[3]) for k_, cf in acc.items() if cf != 0]

    vx = {(m, n): eval_list(ax_val, m, n) for m in R4 for n in range(m, 4)}
    vy = {(m, n): eval_list(ay_val, m, n) for m in R4 for n in range(m, 4)}

    res = {}
    for mu in R4:
        for nu in range(mu, 4):
            lx = vx[(mu, nu)]
            for rh in R4:
                for si in range(rh, 4):
                    ly = vy[(rh, si)]
                    s0, s1 = R(0), R(0)
                    for cf1, pcb1, Ad1, qc1, Bd1 in lx:
                        for cf2, pcb2, Ad2, qc2, Bd2 in ly:
                            if qc1 != pcb2 or qc2 != pcb1:
                                continue
                            a0, a1 = get_p(qc1, pcb2, Bd1, Ad2)
                            b0, b1 = get_p(qc2, pcb1, Ad1, Bd2)
                            fac = cf1 * cf2 * R(1, 16)
                            s0 += fac * a0 * b0
                            s1 += fac * (a0 * b1 + a1 * b0)
                    for mm, nn in ((mu, nu), (nu, mu)):
                        for rr, ss in ((rh, si), (si, rh)):
                            res[(mm, nn, rr, ss)] = (s0, s1)
    return res


def main():
    tx, ty = R(-1, 2), R(-1, 3)
    ax_v, ay_v = -R(1)/tx, -R(1)/ty
    dpt = (tx - ty, R(3, 5), R(7, 11), R(2, 7))
    mat, comps = D21.build_T21_matrix(dpt)

    # 1. Check exact EL ghost vertex from eq. (11) vs Table 5!
    out_V = symbolic_ghost_vertex_from_eq11()
    gh_el = eval_ghost_from_V(out_V, ax_v, ay_v, dpt)
    ytw_gh, _ = S1.eval_ytw_table_at_point(YT.TABLE5_LN2, YT.TABLE5_LN1, ax_v, ay_v, dpt)
    c_el = D21.fit_in_T21(mat, comps, gh_el, 0)
    c_t5 = D21.fit_in_T21(mat, comps, ytw_gh, 0)
    print("=== TABLE 5 vs EXACT EULER-LAGRANGE GHOST LOOP (FROM EQ. 11) ===")
    for i in range(21):
        diff = c_t5[i] - c_el[i]
        print(f"  T_{i+1:2d}: {'EXACT MATCH' if diff == 0 else f'YTW5={float(c_t5[i]):14.6f}  EL={float(c_el[i]):14.6f}  diff={float(diff):14.6f}'}")

    # 2. Check our eq. (66) hand expansion vs exact EL from eq. (11)!
    gh_hand = S1.eval_ghost_loop_direct(ax_v, ay_v, dpt)
    c_hd = D21.fit_in_T21(mat, comps, gh_hand, 0)
    diffs_el_hd = [i + 1 for i in range(21) if c_el[i] != c_hd[i]]
    print(f"  (Check EL vs hand eq.(66): differing T_i = {diffs_el_hd})")

    # 3. Check Table 5 row-by-row contribution to T_1..T_21!
    # Wait: what is the flat-space (H -> 0) limit of Table 5 vs gh_el?
    # Let's test at tiny ax_v = ay_v? Better: test scaling with H by setting ax_v = ay_v = 0!
    dpt0 = (R(1, 5), R(3, 5), R(7, 11), R(2, 7))
    mat0, comps0 = D21.build_T21_matrix(dpt0)
    ytw_gh0, _ = S1.eval_ytw_table_at_point(YT.TABLE5_LN2, YT.TABLE5_LN1, R(0), R(0), dpt0)
    # For flat space (a=1, H=0), tau_x0*tau_y0 -> 1, so skip flat-space in gh_el; instead check Table 6/7 flat space!
    ytw_tot0, _ = S1.eval_ytw_table_at_point(YT.TABLE6_LN2, YT.TABLE7_LN1, R(0), R(0), dpt0)
    t4a, t4b, syms = S1.load_brse_tables()
    # Flat limit of [BR-SE] T4a: keep only s^-4, s^-5, s^-6 terms (independent of a, b)!
    print("\n=== FLAT-SPACE (H=0) CHECK OF TABLE 6+7 vs [BR-SE] T4a ===")
    c_y0 = D21.fit_in_T21(mat0, comps0, ytw_tot0, 0)
    s0 = -dpt0[0]**2 + dpt0[1]**2 + dpt0[2]**2 + dpt0[3]**2
    # [BR-SE] flat space (3.4): T1: 1056/s^4, T2: 1808/s^4, T7,8: -1280/s^5, T12: -6528/s^5, T21: 5376/s^6
    # Wait: in [BR-SE] Table 4a, T1 has -96 a^2/b^2 - 288 a/b - 288 b/a - 96 b^2/a^2 + 1056 = (1056 - 768)/s^4 = 288/s^4 at a=b!
    # At ax=ay=0 in YTW26, ax=ay=0 kills all H terms, leaving ONLY pure box^4, box^3, box^2!
    # Check flat-space [BR-SE] (3.4) (a/b -> 1 as H -> 0):
    flat_expected = {
        1: R(288) / s0**4,     # 1056 - 96 - 288 - 288 - 96 = 288
        2: R(720) / s0**4,     # 1808 - 544 - 544 = 720
        7: R(-832) / s0**5,    # -1280 + 1152 - 704 = -832
        8: R(-832) / s0**5,
        12: R(-3712) / s0**5,  # -6528 + 1408 + 1408 = -3712
        21: R(5376) / s0**6,
    }
    for idx in range(1, 22):
        exp_v = flat_expected.get(idx, R(0))
        if c_y0[idx - 1] != exp_v:
            print(f"  T_{idx:2d}: YTW_flat={c_y0[idx-1]*s0**6} / s^6,  BRSE_flat={exp_v*s0**6} / s^6,  ratio={c_y0[idx-1]/exp_v if exp_v!=0 else 'inf'}")
        else:
            if exp_v != 0:
                print(f"  T_{idx:2d}: EXACT FLAT MATCH ({exp_v * s0**4 if idx<=2 else exp_v * s0**5})")


if __name__ == '__main__':
    main()
