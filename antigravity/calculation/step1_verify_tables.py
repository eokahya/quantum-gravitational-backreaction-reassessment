"""Step 1 verification of YTW26 (arXiv:2611.02120v1) Tables 1, 5, 6, 7 at x != x':
  1A. Reflection symmetry (38)-(39) on all self-mirror rows of Tables 5, 6, 7.
  1B. Exact comparison of (Table 6 + Table 7) at x != x' against [BR-SE] Tables 4a & 4b
      (parsed from code/A3/printed_targets.wl, allowed by prompt Sec. 5 Step 1).
  1C. Exact check that Table 5 has ZERO logarithmic terms at x != x', AND direct
      from-scratch computation of the D=4 ghost loop from YTW26 eqs. (65)-(66), (13), (21)-(22)
      compared component-by-component (all 256 components) against Table 5!
  1D. Two-leg Ward identity (86) at x != x' on (Table 6 + Table 7).

Strict variable naming rule: NO variable names g, X, u, eta, d, f, w, tt.
"""
import os
import re
import sys
import itertools
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ytw_tables as YT

R = sp.Rational
R4 = range(4)
MET = (-1, 1, 1, 1)


def metric_val(idx1, idx2):
    return MET[idx1] if idx1 == idx2 else 0


def kron0(idx1):
    return 1 if idx1 == 0 else 0


# ==============================================================================
# 1A. Reflection symmetry on self-mirror rows
# ==============================================================================
def check_reflection():
    print("=== 1A. REFLECTION SYMMETRY ON SELF-MIRROR ROWS (38)-(39) ===")
    all_ok = True
    for tname, tbl in (
        ("Table 5 ln^2", YT.TABLE5_LN2),
        ("Table 5 ln^1", YT.TABLE5_LN1),
        ("Table 6 ln^2", YT.TABLE6_LN2),
        ("Table 7 ln^1", YT.TABLE7_LN1),
    ):
        bad = []
        for idx in YT.SELF_MIRROR:
            expr = sp.expand(tbl[idx])
            refl = sp.expand(expr.subs({YT.ax: YT.ay, YT.ay: YT.ax, YT.d0: -YT.d0}, simultaneous=True))
            diff = sp.expand(expr - refl)
            if diff != 0:
                bad.append((idx, diff))
                all_ok = False
        print(f"  {tname:14s}: {'PASS (7/7)' if not bad else f'FAIL ({len(bad)} rows)'}")
        for idx, diff in bad:
            print(f"    row {idx} diff: {diff}")
    return all_ok


# ==============================================================================
# Exact fast evaluator of differential operators acting on f2 = ln^2(s/4) and f3 = ln(s/4)
# at a numerical/exact-rational 4D point (Delta = (D0, D1, D2, D3), s = -D0^2 + D1^2 + D2^2 + D3^2 != 0)
# Using multivariate truncated Taylor series in shift (s0, s1, s2, s3) around Delta!
# ==============================================================================
def compute_f_jets(delta_pt, max_ord=8):
    """Given exact rational 4-vector delta_pt = (D0, D1, D2, D3) with s_val != 0,
    compute exact Taylor coefficients of:
      f3(Delta + shift) = ln(s/4) = L0 + P3(shift)
      f2(Delta + shift) = ln^2(s/4) = L0^2 + 2*L0*P3(shift) + P3(shift)^2
    up to total derivative order max_ord, represented as dictionaries:
      {(n0, n1, n2, n3): (c_log0, c_log1)}
    representing partial_0^{n0} partial_1^{n1} partial_2^{n2} partial_3^{n3} f_j(Delta)
      = c_log0 + c_log1 * L0,   where L0 = ln(s_val / 4).
    """
    D0, D1, D2, D3 = [R(val) for val in delta_pt]
    s_val = -D0**2 + D1**2 + D2**2 + D3**2
    assert s_val != 0

    # q(shift) = (s(Delta + shift) - s_val) / s_val = (2*(-D0*s0 + D1*s1 + D2*s2 + D3*s3) + (-s0^2 + s1^2 + s2^2 + s3^2)) / s_val
    # Store polynomials in (s0, s1, s2, s3) truncated to total degree <= max_ord as dict {(k0,k1,k2,k3): Rational}
    q_poly = {}
    lin_coeffs = [(-2*D0)/s_val, (2*D1)/s_val, (2*D2)/s_val, (2*D3)/s_val]
    quad_coeffs = [R(-1)/s_val, R(1)/s_val, R(1)/s_val, R(1)/s_val]
    for axis in R4:
        if lin_coeffs[axis] != 0:
            key = tuple(1 if j == axis else 0 for j in R4)
            q_poly[key] = lin_coeffs[axis]
        key2 = tuple(2 if j == axis else 0 for j in R4)
        q_poly[key2] = quad_coeffs[axis]

    def poly_mul(p1, p2):
        res = {}
        for k1, v1 in p1.items():
            deg1 = sum(k1)
            for k2, v2 in p2.items():
                if deg1 + sum(k2) <= max_ord:
                    kk = (k1[0]+k2[0], k1[1]+k2[1], k1[2]+k2[2], k1[3]+k2[3])
                    res[kk] = res.get(kk, R(0)) + v1 * v2
        return {kk: vv for kk, vv in res.items() if vv != 0}

    def poly_add_scaled(acc, p1, scale_fac):
        for kk, vv in p1.items():
            acc[kk] = acc.get(kk, R(0)) + scale_fac * vv

    # P3 = ln(1 + q) = sum_{m=1}^{max_ord} (-1)^{m-1}/m * q^m
    p3_poly = {}
    q_pow = {(0, 0, 0, 0): R(1)}
    for m_ord in range(1, max_ord + 1):
        q_pow = poly_mul(q_pow, q_poly)
        poly_add_scaled(p3_poly, q_pow, R((-1)**(m_ord - 1), m_ord))
    p3_poly = {kk: vv for kk, vv in p3_poly.items() if vv != 0}

    # P3^2
    p3_sq = poly_mul(p3_poly, p3_poly)

    # Convert Taylor coeff c_{n0,n1,n2,n3} to derivative n0! n1! n2! n3! * c
    fact = [1]
    for nn in range(1, max_ord + 1):
        fact.append(fact[-1] * nn)

    jet_f3 = {}
    jet_f2 = {}
    for n0 in range(max_ord + 1):
        for n1 in range(max_ord + 1 - n0):
            for n2 in range(max_ord + 1 - n0 - n1):
                for n3 in range(max_ord + 1 - n0 - n1 - n2):
                    kk = (n0, n1, n2, n3)
                    ff = fact[n0] * fact[n1] * fact[n2] * fact[n3]
                    c3 = p3_poly.get(kk, R(0)) * ff
                    c3_log = R(1) if kk == (0, 0, 0, 0) else R(0)
                    jet_f3[kk] = (c3, c3_log)
                    c2_0 = p3_sq.get(kk, R(0)) * ff
                    c2_1 = 2 * c3
                    jet_f2[kk] = (c2_0, c2_1)
    return jet_f2, jet_f3, s_val


def apply_box_d0_to_jet(jet, pbox, pd0, upper_derivs):
    """Evaluate box^pbox * d0^pd0 * (prod_{mu in upper_derivs} d^mu) acting on a jet
    at Delta (where d^mu = MET[mu] * partial_mu, box = -d_0^2 + d_1^2 + d_2^2 + d_3^2).
    Returns (val_log0, val_log1)."""
    # Expand differential operator into monomials {(n0,n1,n2,n3): Rational}
    # Start with upper_derivs + d0^pd0
    sign_up = 1
    base = [pd0, 0, 0, 0]
    for mu in upper_derivs:
        sign_up *= MET[mu]
        base[mu] += 1
    op = {tuple(base): R(sign_up)}
    # Multiply by box = -d_0^2 + d_1^2 + d_2^2 + d_3^2 pbox times
    box_terms = [((2, 0, 0, 0), R(-1)), ((0, 2, 0, 0), R(1)), ((0, 0, 2, 0), R(1)), ((0, 0, 0, 2), R(1))]
    for _ in range(pbox):
        nxt = {}
        for kk, cv in op.items():
            for bk, bv in box_terms:
                nk = (kk[0]+bk[0], kk[1]+bk[1], kk[2]+bk[2], kk[3]+bk[3])
                nxt[nk] = nxt.get(nk, R(0)) + cv * bv
        op = {kk: vv for kk, vv in nxt.items() if vv != 0}

    tot0, tot1 = R(0), R(0)
    for kk, cv in op.items():
        j0, j1 = jet[kk]
        tot0 += cv * j0
        tot1 += cv * j1
    return tot0, tot1


def eval_ytw_table_at_point(tbl_ln2, tbl_ln1, ax_val, ay_val, delta_pt):
    """Evaluate -i [^{mu nu} Sigma^{rho sigma}](x; x') * pi^4 / kappa^2
    from YTW26 (tbl_ln2, tbl_ln1) at (ax_val, ay_val, delta_pt).
    Returns dict {(mu,nu,rh,si): (val_log0, val_log1)} where log = ln(s_val/4)."""
    full2 = YT.expand_table_with_reflection(tbl_ln2)
    full3 = YT.expand_table_with_reflection(tbl_ln1)

    # Extract polynomial in (bx, d0) evaluated at (ax_val, ay_val) for each i=1..21
    def poly_bx_d0(expr):
        e_sub = sp.expand(expr.subs({YT.ax: ax_val, YT.ay: ay_val}))
        if e_sub == 0:
            return []
        poly = sp.Poly(e_sub, YT.bx, YT.d0)
        return [(pbox, pd0, R(cf)) for (pbox, pd0), cf in poly.terms()]

    c2_terms = {idx: poly_bx_d0(full2[idx]) for idx in range(1, 22)}
    c3_terms = {idx: poly_bx_d0(full3[idx]) for idx in range(1, 22)}

    # Max derivative order needed: check max(2*pbox + pd0 + derivs(D_i)) <= 8 (or up to 10 for Ward check)
    jet2, jet3, s_val = compute_f_jets(delta_pt, max_ord=8)

    # Precompute scalar operator action for each (idx, upper_derivs_tuple) -> (v0, v1)
    # Actually just cache (pbox, pd0, sorted_upper_derivs) -> (v0, v1) on jet2 and jet3!
    cache2 = {}
    cache3 = {}

    def get2(pbox, pd0, ud):
        key = (pbox, pd0, tuple(sorted(ud)))
        if key not in cache2:
            cache2[key] = apply_box_d0_to_jet(jet2, pbox, pd0, ud)
        return cache2[key]

    def get3(pbox, pd0, ud):
        key = (pbox, pd0, tuple(sorted(ud)))
        if key not in cache3:
            cache3[key] = apply_box_d0_to_jet(jet3, pbox, pd0, ud)
        return cache3[key]

    def eval_C_on_ud(idx, ud):
        v0, v1 = R(0), R(0)
        for pbox, pd0, cf in c2_terms[idx]:
            a0, a1 = get2(pbox, pd0, ud)
            v0 += cf * a0
            v1 += cf * a1
        for pbox, pd0, cf in c3_terms[idx]:
            a0, a1 = get3(pbox, pd0, ud)
            v0 += cf * a0
            v1 += cf * a1
        return v0, v1

    res = {}
    for mu, nu, rh, si in itertools.product(R4, repeat=4):
        s0, s1 = R(0), R(0)

        def acc(idx, weight, ud):
            nonlocal s0, s1
            if weight == 0:
                return
            a0, a1 = eval_C_on_ud(idx, ud)
            s0 += weight * a0
            s1 += weight * a1

        # Table 1 definitions (exact same 21 tensors)
        acc(1, R(metric_val(mu, nu) * metric_val(rh, si)), ())
        acc(2, R(metric_val(mu, rh) * metric_val(si, nu) + metric_val(mu, si) * metric_val(rh, nu), 2), ())
        acc(3, R(metric_val(mu, nu) * kron0(rh) * kron0(si)), ())
        acc(4, R(kron0(mu) * kron0(nu) * metric_val(rh, si)), ())
        acc(5, R(metric_val(mu, nu) * kron0(rh), 2), (si,))
        acc(5, R(metric_val(mu, nu) * kron0(si), 2), (rh,))
        acc(6, R(kron0(mu) * metric_val(rh, si), 2), (nu,))
        acc(6, R(kron0(nu) * metric_val(rh, si), 2), (mu,))
        acc(7, R(metric_val(mu, nu)), (rh, si))
        acc(8, R(metric_val(rh, si)), (mu, nu))
        w9 = R(kron0(mu)*metric_val(nu, rh)*kron0(si) + kron0(nu)*metric_val(mu, rh)*kron0(si)
               + kron0(mu)*metric_val(nu, si)*kron0(rh) + kron0(nu)*metric_val(mu, si)*kron0(rh), 4)
        acc(9, w9, ())
        for a1, a2 in ((mu, nu), (nu, mu)):
            for b1, b2 in ((rh, si), (si, rh)):
                acc(10, R(kron0(a1) * metric_val(a2, b1), 4), (b2,))
                acc(11, R(metric_val(a2, b1) * kron0(b2), 4), (a1,))
                acc(12, R(metric_val(a2, b1), 4), (a1, b2))
        acc(13, R(kron0(mu) * kron0(nu) * kron0(rh) * kron0(si)), ())
        acc(14, R(kron0(mu) * kron0(nu) * kron0(rh), 2), (si,))
        acc(14, R(kron0(mu) * kron0(nu) * kron0(si), 2), (rh,))
        acc(15, R(kron0(mu) * kron0(rh) * kron0(si), 2), (nu,))
        acc(15, R(kron0(nu) * kron0(rh) * kron0(si), 2), (mu,))
        acc(16, R(kron0(mu) * kron0(nu)), (rh, si))
        acc(17, R(kron0(rh) * kron0(si)), (mu, nu))
        for a1, a2 in ((mu, nu), (nu, mu)):
            for b1, b2 in ((rh, si), (si, rh)):
                acc(18, R(kron0(a1) * kron0(b1), 4), (a2, b2))
        acc(19, R(kron0(mu), 2), (nu, rh, si))
        acc(19, R(kron0(nu), 2), (mu, rh, si))
        acc(20, R(kron0(rh), 2), (mu, nu, si))
        acc(20, R(kron0(si), 2), (mu, nu, rh))
        acc(21, R(1), (mu, nu, rh, si))

        res[(mu, nu, rh, si)] = (s0, s1)
    return res, s_val


# ==============================================================================
# 1B. Parse [BR-SE] Tables 4a & 4b from code/A3/printed_targets.wl and evaluate
# ==============================================================================
def load_brse_tables():
    repo = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
    path = os.path.join(repo, 'code', 'A3', 'printed_targets.wl')
    txt = open(path, encoding='utf-8').read()
    a_sym, b_sym, s_sym = sp.symbols('a b s')

    def parse_list(fn_name):
        m = re.search(rf'{fn_name}\[a_, b_, s_\] := \{{(.*?)\}};', txt, re.S)
        assert m, f"Could not find {fn_name}"
        body = m.group(1).replace('\n', ' ')
        items = [it.strip() for it in body.split(',')]
        assert len(items) == 21, len(items)
        out = []
        for it in items:
            # Convert Mathematica implicit multiplication like "96 a^2" -> "96*a**2"
            s_py = it.replace('^', '**')
            s_py = re.sub(r'(\d)\s+([abs(])', r'\1*\2', s_py)
            s_py = re.sub(r'([abs)])\s+([abs(])', r'\1*\2', s_py)
            s_py = re.sub(r'([abs)])\s+([abs(])', r'\1*\2', s_py)
            out.append(sp.sympify(s_py, locals={'a': a_sym, 'b': b_sym, 's': s_sym}))
        return out

    return parse_list('printedT4a'), parse_list('printedT4b'), (a_sym, b_sym, s_sym)


def eval_brse_in_ytw_coords(t4a_list, t4b_list, syms, ax_val, ay_val, delta_pt):
    """Evaluate -i [^{mu nu} Sigma_{BR-SE}^{rho sigma}] * pi^4 / kappa^2 in YTW26 coordinates!
    Recall:
      In [BR-SE]: u' = 1/ax, u'' = 1/ay, x_BR = (u'-u'', vec_x - vec_y) = (-D0, D1, D2, D3), s = Delta_sq.
      Sigma_{BR-SE} = -i kappa^2/(2^6 pi^4) Sum_i (T4a_i + ln(H^2 s) T4b_i) T_i,
      so -i Sigma_{BR-SE} = -(kappa^2/(64 pi^4)) Sum_i (T4a_i + ln(H^2 s) T4b_i) T_i.
      Transform contravariant components from BR (u) to YTW (eta = -u): multiply by (-1)^{#0 in (mu,nu,rh,si)}.
      Note: since T_i in [BR-SE] uses x_BR^0 = -D0 and t_BR^0 = +1, transforming T_i to YTW coords
      maps x_BR -> +Delta_YTW and t_BR -> -delta_0^YTW!
    Returns dict {(mu,nu,rh,si): (val_log0, val_log1)} where log = ln(s/4) (note: we compare
    T4a_i + ln(s) T4b_i = (T4a_i + 2*ln(2)*T4b_i) + ln(s/4)*T4b_i, so let's return the pure
    rational T4a_i and T4b_i directly to check BOTH whether YTW26 matches T4a_i (with ln(s/4)
    in [BR-SE] replaced by ln(s/4)) AND check the 2*ln(2) convention!).
    """
    a_sym, b_sym, s_sym = syms
    u1_val = R(1) / ax_val
    u2_val = R(1) / ay_val
    D0, D1, D2, D3 = [R(val) for val in delta_pt]
    s_val = -D0**2 + D1**2 + D2**2 + D3**2
    x_br = (-D0, D1, D2, D3)

    subs_d = {a_sym: u1_val, b_sym: u2_val, s_sym: s_val}
    c4a = [R(expr.subs(subs_d)) for expr in t4a_list]
    c4b = [R(expr.subs(subs_d)) for expr in t4b_list]

    res = {}
    for mu, nu, rh, si in itertools.product(R4, repeat=4):
        # Build the 21 [BR-SE] Table 3 tensor values at x_br, t_br = (1,0,0,0)
        e = metric_val
        t = kron0
        x = lambda idx: x_br[idx]
        tv = [
            R(e(mu, nu) * e(rh, si)),
            R(e(mu, rh)*e(si, nu) + e(mu, si)*e(rh, nu), 2),
            R(e(mu, nu) * t(rh) * t(si)),
            R(t(mu) * t(nu) * e(rh, si)),
            R(e(mu, nu) * (t(rh)*x(si) + t(si)*x(rh)), 2),
            R((t(mu)*x(nu) + t(nu)*x(mu)) * e(rh, si), 2),
            R(e(mu, nu) * x(rh) * x(si)),
            R(x(mu) * x(nu) * e(rh, si)),
            R(t(mu)*e(nu, rh)*t(si) + t(nu)*e(mu, rh)*t(si) + t(mu)*e(nu, si)*t(rh) + t(nu)*e(mu, si)*t(rh), 4),
            R(t(mu)*e(nu, rh)*x(si) + t(nu)*e(mu, rh)*x(si) + t(mu)*e(nu, si)*x(rh) + t(nu)*e(mu, si)*x(rh), 4),
            R(x(mu)*e(nu, rh)*t(si) + x(nu)*e(mu, rh)*t(si) + x(mu)*e(nu, si)*t(rh) + x(nu)*e(mu, si)*t(rh), 4),
            R(x(mu)*e(nu, rh)*x(si) + x(nu)*e(mu, rh)*x(si) + x(mu)*e(nu, si)*x(rh) + x(nu)*e(mu, si)*x(rh), 4),
            R(t(mu)*t(nu)*t(rh)*t(si)),
            R(t(mu)*t(nu) * (t(rh)*x(si) + t(si)*x(rh)), 2),
            R((t(mu)*x(nu) + t(nu)*x(mu)) * t(rh)*t(si), 2),
            R(t(mu)*t(nu)*x(rh)*x(si)),
            R(x(mu)*x(nu)*t(rh)*t(si)),
            R((t(mu)*x(nu) + t(nu)*x(mu)) * (t(rh)*x(si) + t(si)*x(rh)), 4),
            R((t(mu)*x(nu) + t(nu)*x(mu)) * x(rh)*x(si), 2),
            R(x(mu)*x(nu) * (t(rh)*x(si) + t(si)*x(rh)), 2),
            R(x(mu)*x(nu)*x(rh)*x(si)),
        ]
        # -i Sigma_BR * pi^4 / kappa^2 = -(1/64) * sum
        s0 = -R(1, 64) * sum(c4a[idx] * tv[idx] for idx in range(21))
        s1 = -R(1, 64) * sum(c4b[idx] * tv[idx] for idx in range(21))
        # Transform contravariant indices from BR (u) to YTW (eta = -u)
        sgn_coord = (-1)**sum(1 for idx in (mu, nu, rh, si) if idx == 0)
        res[(mu, nu, rh, si)] = (sgn_coord * s0, sgn_coord * s1)
    return res


# ==============================================================================
# 1C. Direct D=4 ghost loop from YTW26 eqs. (65)-(66), (13), (21)-(22) at x != x'
# ==============================================================================
def eval_ghost_loop_direct(ax_val, ay_val, delta_pt):
    """Compute -i [^{mu nu} Sigma_gh^{rho sigma}](x; x') * pi^4 / kappa^2 directly from
    YTW26 eq. (11)/(65)/(66) and ghost propagator eq. (13)/(21)-(22) at D=4, H=1, x != x'!

    Ghost action eq. (11) at D=4 (H=1), linear in h_{mu nu}:
      g_tilde_{ab} = eta_{ab} + kappa h_{ab},
      L_gh^(3) = -a^2 c_bar^{a,b} [ 2 h_{r(a} d_{b)} + h_{ab,r} + 2 a h_{ab} delta^0_r ] c^r
                 + (a^2 c_bar^a)_{,a} eta^{rs} [ h_{br} d_s + 1/2 h_{rs,b} + a h_{rs} delta^0_b ] c^b.
    Taking i * delta S_gh / delta h_{mu nu}(x) (integrating by parts to isolate h_{mu nu}(x),
    matching eq. (66) — note eq. (66) has a small printed typo '-i/2' instead of '-1/2' inside
    the curly braces! We derive directly from eq. (11) by Euler-Lagrange variation!):
      Let V^{mu nu}(x) = (1/kappa) * delta S_gh / delta h_{mu nu}(x), symmetric in (mu, nu):
      Term A: -a^2 c_bar^{(mu, nu)} * 2? Wait: from -a^2 c_bar^{a,b} (h_{ra} d_b c^r + h_{rb} d_a c^r):
              coeff of h_{mu nu} is -a^2 [ (c_bar^{mu,b} + c_bar^{b,mu}) d_b c^nu ]_{sym(mu,nu)}
              wait: in L_gh, c_bar^{a,b} = eta^{bc} d_c c_bar^a! Check eq. (66):
              first term: -i kappa a^{D-2} [ c_bar^{(mu}_{,a} + c_bar_{a}^{,(mu} ] c^{nu),a} -> exact match!
      Term B: from -a^2 c_bar^{a,b} h_{ab,r} c^r -> IBP gives +d_r [ a^2 c_bar^{(mu,nu)} c^r ]! Matches eq. (66)!
      Term C: from -2 a^3 c_bar^{a,b} h_{ab} c^0 -> -2 a^3 c_bar^{(mu,nu)} c^0! Matches eq. (66)!
      Term D: from +(a^2 c_bar^a)_{,a} eta^{rs} h_{br} d_s c^b -> +(a^2 c_bar^a)_{,a} c^{(mu,nu)}! Matches eq. (66)!
      Term E: from +1/2 (a^2 c_bar^a)_{,a} eta^{rs} h_{rs,b} c^b -> IBP gives -(1/2) eta^{mu nu} d_b [ (a^2 c_bar^a)_{,a} c^b ]!
              (Confirms '-i/2' in eq. (66) is indeed a typo for '-1/2'!)
      Term F: from +a (a^2 c_bar^a)_{,a} eta^{rs} h_{rs} c^0 -> +a eta^{mu nu} (a^2 c_bar^a)_{,a} c^0! Matches eq. (66)!

    Then -i Sigma_gh^{mu nu, rho sigma}(x; x') = < (i kappa V^{mu nu}(x)) (i kappa V^{rho sigma}(x')) >
      = -kappa^2 < V^{mu nu}(x) V^{rho sigma}(x') >.
    With Grassmann contraction < c_bar^a(x) c^b(x') > -> -< c^b(x') c_bar^a(x) > = -i [^{b} Delta^{a}](x'; x):
      For V(x) = sum_p A_p[c_bar(x)] B_p[c(x)] and V(x') = sum_q A_q[c_bar(x')] B_q[c(x')]:
      Connected contraction (Fermi minus sign!):
      < (c_bar_1 c_2)(x) (c_bar_3 c_4)(x') >_conn = - < c_2(x) c_bar_3(x') > < c_4(x') c_bar_1(x) >.
    So -i Sigma_gh^{mu nu, rho sigma}(x; x') = +kappa^2 * (sum over terms of <B_p(x) A_q(x')> * <B_q(x') A_p(x)>)!
    Check sign on YTW26 eq. (67):
      V_1(x) = -a^2 (d^a c_bar^mu)(d_a c^nu), V_4(x') = -2 a'^3 (d'^rho c_bar^sigma) c^0.
      (-i)(-2i) = -2? Wait: i V_1 = -i a^2 ..., i V_4 = -2i a'^3 ...
      Product of prefactors: (-i)(-2i) = -2, times Fermi minus sign (-1) = +2 a^2 a'^3 <c^nu,a(x) c_bar^{sigma,rho'}(x')> <c^0(x') c_bar^{mu,a}(x)>
      = +2 a^2 a'^3 d_a d'^rho i[^{nu} Delta^{sigma}](x; x') * d^a i[^{0} Delta^{mu}](x'; x)! Matches eq. (67) (since Delta is symmetric in (x, x') and indices)!
    """
    # Build exact 2-point ghost propagator jets at (x, x') and (x', x) for D=4, H=1!
    # i[^{a} Delta^{b}](x; x') = bar_eta^{ab} iDelta_A(x; x') - delta^a_0 delta^b_0 iDelta_B(x; x')
    # Note: in YTW26 eq. (13), indices are LOWER: i[_{mu} Delta_{rho}] = bar_eta_{mu rho} iDelta_A - delta^0_mu delta^0_rho iDelta_B.
    # Raising both indices with eta^{a mu} eta^{b rho}:
    #   bar_eta^{ab} = bar_eta_{ab} (spatial only, +1 for a=b in {1,2,3}),
    #   eta^{a 0} eta^{b 0} (-delta^0_0 delta^0_0) = (-1)(-1)(-1) = -delta^a_0 delta^b_0!
    # So i[^{a} Delta^{b}] = bar_eta^{ab} iDelta_A - delta^a_0 delta^b_0 iDelta_B!
    # At D=4, H=1 (eqs. (21)-(22)):
    #   iDelta_B(x; x') = 1/(4 pi^2) * 1/(a a' Delta_sq)
    #   iDelta_A(x; x') = 1/(4 pi^2) * 1/(a a' Delta_sq) - 1/(8 pi^2) * ln(Delta_sq / 4)
    # Multiply each propagator by (4 pi^2) so product carries 1/(16 pi^4) -> multiply final result by 1/16!
    # In units of (4 pi^2):
    #   P_B(x, x') = 1 / (a(tau_x) * a(tau_y) * s(x - x'))
    #   P_A(x, x') = P_B(x, x') - (1/2) * ln(s(x - x') / 4)
    # Note: we only need derivatives up to order 2 on each propagator (at most 1 deriv at x and 1 deriv at x',
    # or 2 derivs at x if a^2 is differentiated? Wait: in V^{mu nu}(x), c_bar has at most 2 derivatives!
    # Check Term B: d_r [a^2 c_bar^{(mu,nu)} c^r] has d_r c_bar^{(mu,nu)} -> 2 derivatives on c_bar at x!
    # Check Term E: -(1/2) eta^{mu nu} d_b [(a^2 c_bar^a)_{,a} c^b] -> 2 derivatives on c_bar at x!
    # So we need derivatives up to order 2 at x AND up to order 2 at x' on P_A(x, x') and P_B(x, x')!
    tau_x_sym, tau_y_sym = sp.symbols('tau_x tau_y')
    dx0, dx1, dx2, dx3 = sp.symbols('dx0 dx1 dx2 dx3')
    # Actually we can compute exact symbolic/numeric derivatives cleanly via Taylor series in (sx0,sx1,sx2,sx3, sy0,sy1,sy2,sy3)
    # around (tau_x = -1/ax_val, tau_y = -1/ay_val, x - x' = delta_pt)!
    # Even simpler and super fast: P_B(x, x') = (-tau_x)*(-tau_y) / s(x - x') = tau_x * tau_y / s(x - x')!
    # Wait: a(tau_x) = -1/tau_x, so 1/(a(tau_x) a(tau_y)) = tau_x * tau_y!!
    # THAT'S POLYNOMIAL IN tau_x, tau_y!!
    # Look how clean that makes P_A and P_B:
    #   P_B(x, x') = tau_x * tau_y * (1 / s(x - x'))
    #   P_A(x, x') = tau_x * tau_y * (1 / s(x - x')) - (1/2) * ln(s(x - x') / 4)
    # where s(x - x') = -(tau_x - tau_y)^2 + |vec_x - vec_y|^2!
    # Since P_A and P_B depend on (tau_x, tau_y, Delta_x), we can compute derivatives at x (d_alpha)
    # and at x' (d'_beta) EXACTLY by differentiating 1/s(Delta) and ln(s(Delta)/4) up to order 4!
    jet2_tmp, jet3, s_val = compute_f_jets(delta_pt, max_ord=4)
    # Note: 1/s = (1/4) box ln(s/4)! Let's compute jet of inv_s = 1/s(Delta) directly from jet3 (or Taylor series)
    # Better: compute jet of inv_s directly up to order 4!
    D0, D1, D2, D3 = [R(val) for val in delta_pt]
    tau_x0 = -R(1) / ax_val
    tau_y0 = -R(1) / ay_val
    # Sanity check: tau_x0 - tau_y0 MUST equal D0!!
    assert tau_x0 - tau_y0 == D0, f"Inconsistent time coords: tau_x-tau_y={tau_x0-tau_y0} vs D0={D0}"

    # Build jet of 1/s(Delta + shift) up to order 4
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
    jet_invs = {}
    for n0 in range(5):
        for n1 in range(5 - n0):
            for n2 in range(5 - n0 - n1):
                for n3 in range(5 - n0 - n1 - n2):
                    kk = (n0, n1, n2, n3)
                    jet_invs[kk] = inv_s_poly.get(kk, R(0)) * fact4[n0]*fact4[n1]*fact4[n2]*fact4[n3]

    def deriv_PB(dx_list, dy_list):
        """Exact derivative (prod_{a in dx_list} d_a) (prod_{b in dy_list} d'_b) of P_B(x, x') = tau_x * tau_y / s(x - x')."""
        # d_a acts on tau_x (only if a==0) and on Delta (with +1).
        # d'_b acts on tau_y (only if b==0) and on Delta (with -1).
        # Product rule: pick subset of dx0 hitting tau_x (0 or 1 times) and subset of dy0 hitting tau_y (0 or 1 times).
        nx0 = sum(1 for a in dx_list if a == 0)
        ny0 = sum(1 for b in dy_list if b == 0)
        base = [0, 0, 0, 0]
        sgn_y = (-1)**len(dy_list)
        for a in dx_list:
            base[a] += 1
        for b in dy_list:
            base[b] += 1
        tot = R(0)
        for hx in range(min(2, nx0 + 1)):        # 0 or 1 deriv hits tau_x
            cx = (tau_x0 if hx == 0 else R(nx0))
            for hy in range(min(2, ny0 + 1)):    # 0 or 1 deriv hits tau_y
                cy = (tau_y0 if hy == 0 else R(ny0))
                # Each dy0 hitting tau_y removes one (-1) sign from d'_0 acting on Delta!
                sgn = sgn_y * ((-1)**hy)
                kk = (base[0] - hx - hy, base[1], base[2], base[3])
                tot += sgn * cx * cy * jet_invs[kk]
        return tot

    def deriv_PA(dx_list, dy_list):
        """Exact derivative of P_A(x, x') = P_B(x, x') - (1/2) ln(s(x - x') / 4).
        Returns (val_log0, val_log1)."""
        pb = deriv_PB(dx_list, dy_list)
        base = [0, 0, 0, 0]
        for a in dx_list:
            base[a] += 1
        for b in dy_list:
            base[b] += 1
        sgn_y = (-1)**len(dy_list)
        j0, j1 = jet3[tuple(base)]
        return pb - R(1, 2) * sgn_y * j0, -R(1, 2) * sgn_y * j1

    def prop_gh(idx_c, idx_cbar, dx_list, dy_list, swapped=False):
        """Derivative of (4 pi^2) * i[^{idx_c} Delta^{idx_cbar}](x; x') (if swapped=False)
        or (4 pi^2) * i[^{idx_c} Delta^{idx_cbar}](x'; x) (if swapped=True).
        Note: iDelta_I(x'; x) = iDelta_I(x; x'), so swapped=True gives the EXACT same function of (x, x')!
        dx_list = derivatives wrt x, dy_list = derivatives wrt x'."""
        if idx_c != idx_cbar:
            return R(0), R(0)
        if idx_c == 0:
            return -deriv_PB(dx_list, dy_list), R(0)
        return deriv_PA(dx_list, dy_list)

    # Expand vertex V^{mu nu}(x) = sum_k coeff_k * (d_{A_k} c_bar^{p_k}(x)) * (d_{B_k} c^{q_k}(x))
    # where A_k, B_k are tuples of lower derivative indices at x, and p_k, q_k are upper ghost indices!
    def build_vertex_terms(a_val, mu, nu):
        """Return list of (coeff, p_cbar, A_derivs, q_c, B_derivs) for V^{mu nu}(x),
        where delta S_gh / delta h_{mu nu} = kappa * V^{mu nu},
        from YTW26 eq. (11) / (66) (with eq. (66) '-i/2' typo fixed to '-1/2' from eq. (11)):
          V^{mu nu} = -a^2 [ d_b c_bar^(mu + eta^(mu r d_r c_bar_b ] eta^{bc} d_c c^nu)
                      + d_r [ a^2 (eta^{r_not} -> d^(nu c_bar^{mu)) c^r ] ...
        Let's expand EVERY term of eq. (66) cleanly (at D=4, H=1, d_0 a = a^2):
          1) -a^2 [ c_bar^{(mu}_{,al} + c_bar_{al}^{,(mu} ] c^{nu),al}
             = -a^2 * (1/2) sum_{(m,n) in {(mu,nu),(nu,mu)}} sum_al MET[al] *
               [ (d_al c_bar^m)(d_al c^n) + MET[m]*MET[al]*(d_m c_bar^al)(d_al c^n) ]
             WAIT: check second part: c_bar_{al}^{,m} c^{n,al} = (MET[al] MET[m] d_m c_bar^al) * (MET[al] d_al c^n)
             = MET[m] (d_m c_bar^al)(d_al c^n)!! (Because MET[al]^2 = 1!)
          2) +d_al [ a^2 c_bar^{(mu,nu)} c^al ]
             = (2 a^3 delta^0_al) * MET[n] (d_n c_bar^m) c^al
               + a^2 MET[n] (d_al d_n c_bar^m) c^al
               + a^2 MET[n] (d_n c_bar^m) (d_al c^al)   [symmetrized over (m,n)]
          3) -2 a^3 c_bar^{(mu,nu)} c^0
             = -2 a^3 * (1/2) sum_{(m,n)} MET[n] (d_n c_bar^m) c^0
             NOTE: cancels the first piece of (2) (2 a^3 delta^0_al c^al = 2 a^3 c^0)!!
          4) +(a^2 c_bar^al)_{,al} c^{(mu,nu)}
             = [ 2 a^3 c_bar^0 + a^2 (d_al c_bar^al) ] * (1/2) sum_{(m,n)} MET[n] (d_n c^m)
          5) -(1/2) eta^{mu nu} d_al [ (a^2 c_bar^be)_{,be} c^al ]
             Note (a^2 c_bar^be)_{,be} = 2 a^3 c_bar^0 + a^2 (d_be c_bar^be).
             Applying d_al [... c^al]:
               d_0 (2 a^3 c_bar^0) c^0 = 6 a^4 c_bar^0 c^0 + 2 a^3 (d_0 c_bar^0) c^0
               + 2 a^3 c_bar^0 (d_al c^al)
               + 2 a^3 (d_be c_bar^be) c^0 + a^2 (d_al d_be c_bar^be) c^al + a^2 (d_be c_bar^be)(d_al c^al).
             Multiply by -(1/2) eta^{mu nu}!
          6) +a eta^{mu nu} (a^2 c_bar^al)_{,al} c^0
             = +a eta^{mu nu} [ 2 a^3 c_bar^0 + a^2 (d_al c_bar^al) ] c^0.
        """
        terms = {}

        def add_t(cf, p_cb, A_d, q_c, B_d):
            if cf == 0:
                return
            key = (p_cb, tuple(sorted(A_d)), q_c, tuple(sorted(B_d)))
            terms[key] = terms.get(key, R(0)) + cf

        a2 = a_val**2
        a3 = a_val**3
        a4 = a_val**4
        # Terms 1, 2, 3, 4 (symmetrized over (mu, nu))
        for m1, m2 in ((mu, nu), (nu, mu)):
            w_sym = R(1, 2)
            # Term 1a: -a^2 MET[al] (d_al c_bar^m1)(d_al c^m2)
            for al in R4:
                add_t(-w_sym * a2 * MET[al], m1, (al,), m2, (al,))
            # Term 1b: -a^2 MET[m1] (d_m1 c_bar^al)(d_al c^m2)
            for al in R4:
                add_t(-w_sym * a2 * MET[m1], al, (m1,), m2, (al,))
            # Term 2 + 3: +a^2 MET[m2] [ (d_al d_m2 c_bar^m1) c^al + (d_m2 c_bar^m1)(d_al c^al) ]
            # (the 2 a^3 c^0 piece of Term 2 cancels Term 3 identically!)
            for al in R4:
                add_t(w_sym * a2 * MET[m2], m1, (al, m2), al, ())
                add_t(w_sym * a2 * MET[m2], m1, (m2,), al, (al,))
            # Term 4: +(2 a^3 c_bar^0 + a^2 d_al c_bar^al) * MET[m2] (d_m2 c^m1)
            add_t(w_sym * 2 * a3 * MET[m2], 0, (), m1, (m2,))
            for al in R4:
                add_t(w_sym * a2 * MET[m2], al, (al,), m1, (m2,))

        # Terms 5 & 6 (proportional to eta^{mu nu})
        emn = metric_val(mu, nu)
        if emn != 0:
            # Term 5: -(1/2) emn * [ 6 a^4 c_bar^0 c^0 + 2 a^3 (d_0 c_bar^0) c^0 + 2 a^3 c_bar^0 (d_al c^al)
            #                        + 2 a^3 (d_be c_bar^be) c^0 + a^2 (d_al d_be c_bar^be) c^al + a^2 (d_be c_bar^be)(d_al c^al) ]
            c5 = -R(1, 2) * emn
            add_t(c5 * 6 * a4, 0, (), 0, ())
            add_t(c5 * 2 * a3, 0, (0,), 0, ())
            for al in R4:
                add_t(c5 * 2 * a3, 0, (), al, (al,))
            for be in R4:
                add_t(c5 * 2 * a3, be, (be,), 0, ())
                for al in R4:
                    add_t(c5 * a2, be, (al, be), al, ())
                    add_t(c5 * a2, be, (be,), al, (al,))
            # Term 6: +emn * [ 2 a^4 c_bar^0 c^0 + a^3 (d_al c_bar^al) c^0 ]
            add_t(emn * 2 * a4, 0, (), 0, ())
            for al in R4:
                add_t(emn * a3, al, (al,), 0, ())

        return [(cf, k_[0], k_[1], k_[2], k_[3]) for k_, cf in terms.items() if cf != 0]

    # Precompute vertex lists for all 10 symmetric index pairs at x and x'
    vx = {(m, n): build_vertex_terms(ax_val, m, n) for m in R4 for n in range(m, 4)}
    vy = {(m, n): build_vertex_terms(ay_val, m, n) for m in R4 for n in range(m, 4)}

    # Cache propagator derivatives
    p_cache = {}

    def get_p(ic, icb, dx_l, dy_l):
        key = (ic, icb, dx_l, dy_l)
        if key not in p_cache:
            p_cache[key] = prop_gh(ic, icb, dx_l, dy_l)
        return p_cache[key]

    res = {}
    for mu in R4:
        for nu in range(mu, 4):
            lx = vx[(mu, nu)]
            for rh in R4:
                for si in range(rh, 4):
                    ly = vy[(rh, si)]
                    s0, s1, s2 = R(0), R(0), R(0)
                    for cf1, pcb1, Ad1, qc1, Bd1 in lx:
                        for cf2, pcb2, Ad2, qc2, Bd2 in ly:
                            # Connected: + (cf1 * cf2 / 16) * <c^{qc1, Bd1}(x) c_bar^{pcb2, Ad2}(x')>
                            #                               * <c^{qc2, Bd2}(x') c_bar^{pcb1, Ad1}(x)>
                            if qc1 != pcb2 or qc2 != pcb1:
                                continue
                            a0, a1 = get_p(qc1, pcb2, Bd1, Ad2)
                            b0, b1 = get_p(qc2, pcb1, Ad1, Bd2)
                            fac = cf1 * cf2 * R(1, 16)
                            s0 += fac * (a0 * b0)
                            s1 += fac * (a0 * b1 + a1 * b0)
                            s2 += fac * (a1 * b1)
                    assert s2 == 0, f"Unexpected ln^2 in ghost loop at ({mu},{nu},{rh},{si}): {s2}"
                    for (mm, nn) in ((mu, nu), (nu, mu)):
                        for (rr, ss) in ((rh, si), (si, rh)):
                            res[(mm, nn, rr, ss)] = (s0, s1)
    return res


# ==============================================================================
# 1D. Two-leg Ward identity (86) at x != x'
# ==============================================================================
def check_ward_distinct(tbl_ln2, tbl_ln1, ax_val, ay_val, delta_pt):
    """Evaluate W^mu_{al be}(x) W'^rho_{ga de}(x') [ -i Sigma^{al be, ga de}(x; x') ]
    using exact finite-order shift? Even cleaner: evaluate via exact symbolic/rational
    derivatives using Taylor jet around (tau_x, tau_y, delta_pt) — or simply differentiate
    analytically in (tau_x, tau_y, x, x') at order 1 on each leg!
    Wait: W^mu_{al be} = delta^mu_(al d_be) + a delta^mu_0 eta_{al be} (eq. 84, H=1).
    Acting on F(a(tau_x), a(tau_y), x - x'):
      d_be F = (d_be|_{Delta} F) + delta^0_be * (a^2 d/da F)
      d'_de F = (-d_de|_{Delta} F) + delta^0_de * (a'^2 d/da' F)
    We can compute this EXACTLY at the point using a small dual-number (first-order jet in da, dap)
    plus jet2, jet3 up to order 10!!"""
    full2 = YT.expand_table_with_reflection(tbl_ln2)
    full3 = YT.expand_table_with_reflection(tbl_ln1)

    # Express C_{ij}(ax, ay, bx, d0) as C_00 + C_10*(da) + C_01*(dap) + C_11*(da*dap)
    # where da = ax^2 * d/d(ax), dap = ay^2 * d/d(ay)!
    def deriv_coeffs(expr):
        e00 = sp.expand(expr.subs({YT.ax: ax_val, YT.ay: ay_val}))
        e10 = sp.expand((YT.ax**2 * sp.diff(expr, YT.ax)).subs({YT.ax: ax_val, YT.ay: ay_val}))
        e01 = sp.expand((YT.ay**2 * sp.diff(expr, YT.ay)).subs({YT.ax: ax_val, YT.ay: ay_val}))
        e11 = sp.expand((YT.ax**2 * YT.ay**2 * sp.diff(expr, YT.ax, YT.ay)).subs({YT.ax: ax_val, YT.ay: ay_val}))
        out = {}
        for tag, ee in (((0, 0), e00), ((1, 0), e10), ((0, 1), e01), ((1, 1), e11)):
            if ee == 0:
                out[tag] = []
            else:
                poly = sp.Poly(ee, YT.bx, YT.d0)
                out[tag] = [(pbox, pd0, R(cf)) for (pbox, pd0), cf in poly.terms()]
        return out

    c2_d = {idx: deriv_coeffs(full2[idx]) for idx in range(1, 22)}
    c3_d = {idx: deriv_coeffs(full3[idx]) for idx in range(1, 22)}

    jet2, jet3, s_val = compute_f_jets(delta_pt, max_ord=10)
    cache2, cache3 = {}, {}

    def eval_C(idx, tag, ud_lower):
        """Evaluate C^{(tag)} * (prod_{m in ud_lower} d_m) on f_2, f_3.
        Here ud_lower is a tuple of LOWER derivative indices (not raised!)."""
        # Convert lower derivs to upper derivs with MET factor
        sgn = 1
        for m in ud_lower:
            sgn *= MET[m]
        key_ud = tuple(sorted(ud_lower))
        v0, v1 = R(0), R(0)
        for pbox, pd0, cf in c2_d[idx][tag]:
            ck = (pbox, pd0, key_ud)
            if ck not in cache2:
                cache2[ck] = apply_box_d0_to_jet(jet2, pbox, pd0, ud_lower)
            a0, a1 = cache2[ck]
            v0 += cf * sgn * a0
            v1 += cf * sgn * a1
        for pbox, pd0, cf in c3_d[idx][tag]:
            ck = (pbox, pd0, key_ud)
            if ck not in cache3:
                cache3[ck] = apply_box_d0_to_jet(jet3, pbox, pd0, ud_lower)
            a0, a1 = cache3[ck]
            v0 += cf * sgn * a0
            v1 += cf * sgn * a1
        return v0, v1

    def eval_sig_deriv(al, be, ga, de, tag, extra_lower):
        """Evaluate (d/da)^tag0 (d/da')^tag1 (prod extra_lower d_m) Sigma^{al be, ga de}."""
        s0, s1 = R(0), R(0)

        def acc(idx, weight, ud_up):
            nonlocal s0, s1
            if weight == 0:
                return
            sgn = 1
            for m in ud_up:
                sgn *= MET[m]
            a0, a1 = eval_C(idx, tag, ud_up + extra_lower)
            s0 += weight * sgn * a0
            s1 += weight * sgn * a1

        e, t = metric_val, kron0
        acc(1, R(e(al, be) * e(ga, de)), ())
        acc(2, R(e(al, ga)*e(de, be) + e(al, de)*e(ga, be), 2), ())
        acc(3, R(e(al, be) * t(ga) * t(de)), ())
        acc(4, R(t(al) * t(be) * e(ga, de)), ())
        acc(5, R(e(al, be) * t(ga), 2), (de,))
        acc(5, R(e(al, be) * t(de), 2), (ga,))
        acc(6, R(t(al) * e(ga, de), 2), (be,))
        acc(6, R(t(be) * e(ga, de), 2), (al,))
        acc(7, R(e(al, be)), (ga, de))
        acc(8, R(e(ga, de)), (al, be))
        w9 = R(t(al)*e(be, ga)*t(de) + t(be)*e(al, ga)*t(de) + t(al)*e(be, de)*t(ga) + t(be)*e(al, de)*t(ga), 4)
        acc(9, w9, ())
        for a1, a2 in ((al, be), (be, al)):
            for b1, b2 in ((ga, de), (de, ga)):
                acc(10, R(t(a1) * e(a2, b1), 4), (b2,))
                acc(11, R(e(a2, b1) * t(b2), 4), (a1,))
                acc(12, R(e(a2, b1), 4), (a1, b2))
        acc(13, R(t(al)*t(be)*t(ga)*t(de)), ())
        acc(14, R(t(al)*t(be)*t(ga), 2), (de,))
        acc(14, R(t(al)*t(be)*t(de), 2), (ga,))
        acc(15, R(t(al)*t(ga)*t(de), 2), (be,))
        acc(15, R(t(be)*t(ga)*t(de), 2), (al,))
        acc(16, R(t(al)*t(be)), (ga, de))
        acc(17, R(t(ga)*t(de)), (al, be))
        for a1, a2 in ((al, be), (be, al)):
            for b1, b2 in ((ga, de), (de, ga)):
                acc(18, R(t(a1) * t(b1), 4), (a2, b2))
        acc(19, R(t(al), 2), (be, ga, de))
        acc(19, R(t(be), 2), (al, ga, de))
        acc(20, R(t(ga), 2), (al, be, de))
        acc(20, R(t(de), 2), (al, be, ga))
        acc(21, R(1), (al, be, ga, de))
        return s0, s1

    # W^mu_{al be} = delta^mu_(al d_be) + a delta^mu_0 eta_{al be}
    # Acting on Sigma^{al be, ga de}:
    #   (W' Sigma)^{mu, ga de} = sum_be d_be Sigma^{mu be, ga de} + a delta^mu_0 sum_al MET[al] Sigma^{al al, ga de}
    #   (W'' (W' Sigma))^{mu, rho} = sum_de d'_de (W' Sigma)^{mu, rho de} + a' delta^rho_0 sum_ga MET[ga] (W' Sigma)^{mu, ga ga}
    bad = []
    for mu in R4:
        for rh in R4:
            # Expand all 4 pieces of W' W'':
            # (1) sum_{be,de} d_be d'_de Sigma^{mu be, rh de}
            # (2) + a' delta^rh_0 sum_{be,ga} MET[ga] d_be Sigma^{mu be, ga ga}
            # (3) + a delta^mu_0 sum_{al,de} MET[al] d'_de Sigma^{al al, rh de}
            # (4) + a a' delta^mu_0 delta^rh_0 sum_{al,ga} MET[al] MET[ga] Sigma^{al al, ga ga}
            tot0, tot1 = R(0), R(0)

            def add_d1_d2(al, be, ga, de, w_fac, has_d1, b1, has_d2, b2):
                nonlocal tot0, tot1
                # d_b1 = d_{b1}|_Delta + delta^0_{b1} * da
                # d'_b2 = -d_{b2}|_Delta + delta^0_{b2} * dap
                opts1 = [((0, 0), (b1,), R(1))] + ([((1, 0), (), R(1))] if b1 == 0 else []) if has_d1 else [((0, 0), (), R(1))]
                opts2 = [((0, 0), (b2,), R(-1))] + ([((0, 1), (), R(1))] if b2 == 0 else []) if has_d2 else [((0, 0), (), R(1))]
                for t1, u1, s1_ in opts1:
                    for t2, u2, s2_ in opts2:
                        tag = (t1[0] + t2[0], t1[1] + t2[1])
                        a0, a1 = eval_sig_deriv(al, be, ga, de, tag, u1 + u2)
                        tot0 += w_fac * s1_ * s2_ * a0
                        tot1 += w_fac * s1_ * s2_ * a1

            for be in R4:
                for de in R4:
                    add_d1_d2(mu, be, rh, de, R(1), True, be, True, de)
            if rh == 0:
                for be in R4:
                    for ga in R4:
                        add_d1_d2(mu, be, ga, ga, ay_val * MET[ga], True, be, False, 0)
            if mu == 0:
                for al in R4:
                    for de in R4:
                        add_d1_d2(al, al, rh, de, ax_val * MET[al], False, 0, True, de)
            if mu == 0 and rh == 0:
                for al in R4:
                    for ga in R4:
                        add_d1_d2(al, al, ga, ga, ax_val * ay_val * MET[al] * MET[ga], False, 0, False, 0)
            if tot0 != 0 or tot1 != 0:
                bad.append(((mu, rh), tot0, tot1))
    return bad


def main():
    check_reflection()

    t4a, t4b, syms = load_brse_tables()

    # Test points: (tau_x, tau_y, dx1, dx2, dx3) with tau_x, tau_y < 0 (so ax = -1/tau_x > 0, ay = -1/tau_y > 0)
    # and Delta_0 = tau_x - tau_y!
    test_pts = [
        ("spacelike generic", R(-1, 2), R(-1, 3), (R(3, 5), R(7, 11), R(2, 7))),
        ("timelike generic",  R(-1, 2), R(-3, 2), (R(1, 5), R(1, 7), R(1, 3))),
        ("reversed time",     R(-2, 3), R(-1, 5), (R(4, 7), R(-3, 5), R(5, 11))),
    ]

    print("\n=== 1B. YTW26 (TABLE 6 + TABLE 7) vs [BR-SE] TABLE 4a/4b AT x != x' ===")
    for pname, tx, ty, dvec in test_pts:
        ax_v = -R(1) / tx
        ay_v = -R(1) / ty
        dpt = (tx - ty, dvec[0], dvec[1], dvec[2])
        ytw_tot, s_val = eval_ytw_table_at_point(YT.TABLE6_LN2, YT.TABLE7_LN1, ax_v, ay_v, dpt)
        brse_tot = eval_brse_in_ytw_coords(t4a, t4b, syms, ax_v, ay_v, dpt)
        diff0 = {c: ytw_tot[c][0] - brse_tot[c][0] for c in ytw_tot if ytw_tot[c][0] != brse_tot[c][0]}
        diff1 = {c: ytw_tot[c][1] - brse_tot[c][1] for c in ytw_tot if ytw_tot[c][1] != brse_tot[c][1]}
        print(f"  Point '{pname}' (ax={ax_v}, ay={ay_v}, s={s_val}):")
        print(f"    log^1 (T4b) diffs: {len(diff1)} / 256")
        print(f"    log^0 (T4a) diffs: {len(diff0)} / 256")
        if diff1:
            for c in sorted(diff1)[:6]:
                print(f"      log1 {c}: ytw={ytw_tot[c][1]}  brse={brse_tot[c][1]}  diff={diff1[c]}")
        if diff0:
            for c in sorted(diff0)[:6]:
                print(f"      log0 {c}: ytw={ytw_tot[c][0]}  brse={brse_tot[c][0]}  diff={diff0[c]}")

    print("\n=== 1C. YTW26 TABLE 5 vs DIRECT D=4 GHOST LOOP (EQS. 11/65-66) AT x != x' ===")
    for pname, tx, ty, dvec in test_pts[:2]:
        ax_v = -R(1) / tx
        ay_v = -R(1) / ty
        dpt = (tx - ty, dvec[0], dvec[1], dvec[2])
        ytw_gh, s_val = eval_ytw_table_at_point(YT.TABLE5_LN2, YT.TABLE5_LN1, ax_v, ay_v, dpt)
        dir_gh = eval_ghost_loop_direct(ax_v, ay_v, dpt)
        t5_has_log = sum(1 for c in ytw_gh if ytw_gh[c][1] != 0)
        dir_has_log = sum(1 for c in dir_gh if dir_gh[c][1] != 0)
        diff0 = {c: ytw_gh[c][0] - dir_gh[c][0] for c in ytw_gh if ytw_gh[c][0] != dir_gh[c][0]}
        diff1 = {c: ytw_gh[c][1] - dir_gh[c][1] for c in ytw_gh if ytw_gh[c][1] != dir_gh[c][1]}
        print(f"  Point '{pname}': Table5 nonzero log1={t5_has_log}, Direct nonzero log1={dir_has_log}")
        print(f"    diff log0: {len(diff0)} / 256,  diff log1: {len(diff1)} / 256")
        if diff0:
            for c in sorted(diff0)[:6]:
                print(f"      {c}: ytw={ytw_gh[c][0]}  direct={dir_gh[c][0]}  ratio={ytw_gh[c][0]/dir_gh[c][0] if dir_gh[c][0]!=0 else 'inf'}")

    print("\n=== 1D. TWO-LEG WARD IDENTITY (86) ON (TABLE 6 + TABLE 7) AT x != x' ===")
    tx, ty, dvec = test_pts[0][1], test_pts[0][2], test_pts[0][3]
    ax_v, ay_v = -R(1) / tx, -R(1) / ty
    dpt = (tx - ty, dvec[0], dvec[1], dvec[2])
    bad_w = check_ward_distinct(YT.TABLE6_LN2, YT.TABLE7_LN1, ax_v, ay_v, dpt)
    print(f"  Ward W'W''(Table 6 + Table 7) nonzero components: {len(bad_w)} / 16")
    for item in bad_w[:6]:
        print(f"    {item}")


if __name__ == '__main__':
    main()
