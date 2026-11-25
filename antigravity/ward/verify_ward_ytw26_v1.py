#!/usr/bin/env python3
"""
Standalone symbolic/exact-rational verification of the two-leg Ward identity
Eq. (86) of Yesilyurt, Tsamis & Woodard (arXiv:2611.02120v1, YTW26)
at a single off-coincidence, spacelike, rational-coordinate point pair (x != x')
and for a single free index component (mu, rho) = (0, 0).

Zero external project dependencies: requires only Python 3 + SymPy.

Conventions (YTW26 v1, H = 1, D = 4):
  - Metric: eta_{mu nu} = diag(-1, +1, +1, +1), eta^{mu nu} = diag(-1, +1, +1, +1).
  - Conformal scale factors: a(eta) = -1/(H*eta), a'(eta') = -1/(H*eta'),
    so d_0 a = +a^2 H and d'_0 a' = +a'^2 H.
  - Conformal interval (spacelike x != x', no i*eps needed):
    Delta x^2 = |vec(x) - vec(x')|^2 - (eta - eta')^2 > 0.
  - Basis functions (Eq. 34):
    f_2(x - x') = ln^2(H^2 Delta x^2 / 4),  f_3(x - x') = ln(H^2 Delta x^2 / 4).
    (f_1 = delta^4(x - x') and all local tables 8, 11, eqs. (103)-(104) vanish for x != x'.)
  - Operator ordering (p. 7, below Eq. 36):
    In C_{ij}(a, a', d) [^{al be} D_i^{ga de}] f_j(x - x'), all factors of a, a'
    stand to the LEFT of all internal derivatives; internal derivatives act only
    on f_j(x - x').
  - Outer Ward operators (Eqs. 84 & 86; note printed typo eta_{mu nu} -> eta_{al be} in Eq. 84):
    W^mu_{al be}(x)   = delta^mu_{(al} d_{be)}   + a  H delta^mu_0  eta_{al be},
    W'^rho_{ga de}(x') = delta^rho_{(ga} d'_{de)} + a' H delta^rho_0 eta_{ga de},
    acting to the LEFT of -i [^{al be} Sigma^{ga de}](x; x'), so outer d_0 differentiates
    both a(eta) and f_j(x - x'), and outer d'_0 differentiates both a'(eta') and f_j(x - x')
    with d'_mu f_j(x - x') = -d_mu f_j(x - x') (Eq. 31).
  - Overall factor kappa^2 / pi^4 is factored out of all printed numbers.
"""

from collections import defaultdict
from math import factorial
import sympy as sp

R = sp.Rational
ax, ay, bx, d0 = sp.symbols("ax ay bx d0")
MET = (-1, 1, 1, 1)  # eta_{mu nu} = eta^{mu nu}

# =============================================================================
# 1. VERBATIM PRINTED YTW26 v1 TABLES 6 & 7 (PDF pp. 20-21; total grav + ghost)
#    Factor kappa^2 / pi^4 omitted; H = 1; bx = partial^2 = -d_0^2 + nabla^2.
# =============================================================================

REFL_PAIRS = {
    3:  (4,  +1),
    5:  (6,  -1),
    7:  (8,  +1),
    11: (10, -1),  # Tables list i=11; Eq. (38)-(39) gives C_10(a,a',d) = -C_11(a',a,-d)
    14: (15, -1),
    16: (17, +1),
    19: (20, -1),
}
SELF_MIRROR = (1, 2, 9, 12, 13, 18, 21)

TABLE6_PRINTED = {
    1:  (10*(161*ax*ay*(ay - ax)*d0 + 8*(ax**2 - 25*ax*ay + ay**2)*d0**2
             + 2*ax*ay*(24*ax**2 - 37*ax*ay + 24*ay**2))*bx**2
         - 960*ax**2*ay**2*(ay*(3*d0 + 2*ax) + (d0 - 3*ax)*d0)*bx
         + 5*(30*(ax - ay)*d0 + (3*ay + 68*ax)*ay + 3*ax**2)*bx**3
         + 960*ax**2*ay**2*((ax - ay)*d0 + 2*ax*ay)*d0**2 + 46*bx**4)/(2**13 * 3 * 5),
    2:  (-10*(131*ax*ay*(ax - ay)*d0 + 5*(ax**2 + 10*ax*ay + ay**2)*d0**2
              + 12*ax*ay*(2*ax**2 - 17*ax*ay + 2*ay**2))*bx**2
         + 240*ax*ay*(4*ax*ay*(ay - ax)*d0 - (ax - 2*ay)*(2*ax - ay)*d0**2
                      + (ay - ax)*d0**3 + 8*ax**2*ay**2)*bx
         + 5*(8*(ax - ay)*d0 + ay*(57*ay - 86*ax) + 57*ax**2)*bx**3
         + 480*ax**2*ay**2*(2*ay*(2*d0 + 3*ax) - (d0 + 4*ax)*d0)*d0**2 + 61*bx**4)/(2**12 * 3 * 5),
    3:  (-96*ax*ay**2*((3*ax - 2*ay)*d0 + 4*ax*(ay + ax))*bx*d0
         + 6*ax*ay*(8*(ax - 17*ay)*d0 + ay*(4*ay - 165*ax) + 16*ax**2)*bx**2
         - 192*ax**2*ay**3*(2*d0 + ax)*d0**2 + (11*ax**2 - 52*ax*ay - 179*ay**2)*bx**3)/(2**12 * 3),
    5:  (96*ax**2*ay**2*(ay - ax)*d0**2 + 2*(26*ay + 3*ax)*bx**3
         + (96*ax**2*ay**2*(d0 - ax) + (4*d0*(-2*ax**2 + 29*ax*ay + 19*ay**2) + ax*ay*(125*ax - 3*ay))*bx)*bx)/(2**11 * 3),
    7:  (5*(-2*d0*(19*ay + 10*ax) + ay*(61*ay - 52*ax) + 7*ax**2)*bx**2
         + 480*ax**2*ay**2*(ay - 2*ax)*d0 + 960*ax**2*ay**2*bx - 23*bx**3)/(2**12 * 3 * 5),
    9:  ((-2*ax*ay*(70*(ay - ax)*d0 + 24*ay**2 - 265*ax*ay + 24*ax**2)*bx
          + (31*ax**2 - 224*ax*ay + 31*ay**2)*bx**2)*bx
         + 48*ax**2*ay**2*(8*ax*ay - 3*d0**2)*bx + 576*ax**3*ay**3*d0**2)/(2**11 * 3),
    11: (48*ax*ay*(ay*(4*ax**2 - 2*(d0 + 2*ax)*d0) + ax*(d0 + 2*ax)*d0)*bx
         + 96*ax**2*ay**2*(-ay + d0 + 4*ax)*d0**2
         + (2*((5*ax**2 + 64*ax*ay - 23*ay**2)*d0 + ax*ay*(93*ax - 7*ay)) + (5*ax - 13*ay)*bx)*bx**2)/(2**11 * 3),
    12: -(240*ax*ay*(ay*(d0 + 5*ax) - (d0 + ax)*d0)*bx
          + 240*ax**2*ay**2*(2*ay + d0 - 2*ax)*d0 + 61*bx**3
          + 70*bx**2*(-ay*(d0 + 5*ax) + 4*ay**2 + ax*(d0 + 4*ax)))/(2**11 * 3 * 5),
    13: ax*ay*(12*ax*ay*(3*(ax - ay)*d0 + 2*ax*ay)*bx + 48*ax**2*ay**2*d0**2
               - (ax**2 - 39*ax*ay + ay**2)*bx**2)/(2**8),
    14: ax*ay*(-6*ax*(-9*ay*d0 + 4*ay**2 + 4*ax*d0)*bx - 48*ax**2*ay*d0**2
               - (41*ay + 70*ax)*bx**2)/(2**8 * 3),
    16: (-24*ax*ay*(-ay*(d0 + 7*ax) + 2*ay**2 + ax*(3*d0 + 4*ax))*bx
         - 48*ax**2*ay**2*(-4*ay + d0 + 4*ax)*d0 + (75*ax**2 + 52*ax*ay - 5*ay**2)*bx**2)/(2**11 * 3),
    18: -((16*ax**2 + 3*ax*ay + 16*ay**2)*bx**2 + 24*ax*ay*(ax - ay)*d0*bx
          + (ax*ay)**2*(28*bx + 52*d0**2 - 48*(ax - ay)*d0))/(2**9 * 3),
    19: ((19*ax + 6*ay)*bx**2 - 24*ax*ay*(d0 - ay)*bx + 24*(ax*ay)**2*d0)/(2**10 * 3),
    21: 7*bx**2 / (2**10),
}

# Reading A of Table 7 Row 18: 16 multiplies only (2a^2 - aa' + 2a'^2) d^4;
# Reading B of Table 7 Row 18: 16 multiplies BOTH terms inside unmatched "...]".
TABLE7_PRINTED_A = {
    1:  (10*(257*ax*ay*(ax - ay)*d0 - 2*(4*ax**2 - 181*ax*ay + 4*ay**2)*d0**2
             + 2*ax*ay*(54*ax**2 - 125*ax*ay + 54*ay**2))*bx**2
         + 20*ax*ay*(144*ax*ay*(ax - ay)*d0 + (108*ax**2 + 7*ax*ay + 108*ay**2)*d0**2
                     + 61*(ax - ay)*d0**3 + 144*ax**2*ay**2)*bx
         - 5*(30*(ax - ay)*d0 + ay*(3*ay - 142*ax) + 3*ax**2)*bx**3
         + 40*ax**2*ay**2*(48*ay*(ax - d0) + d0*(29*d0 + 48*ax))*d0**2 - 46*bx**4)/(2**12 * 3 * 5),
    2:  -(10*(122*ax*ay*(ay - ax)*d0 + (-5*ax**2 + 72*ax*ay - 5*ay**2)*d0**2
              + ax*ay*(36*ax**2 + 41*ax*ay + 36*ay**2))*bx**2
          + 20*ax*ay*(144*ax*ay*(ax - ay)*d0 - 3*(4*ax**2 - 11*ax*ay + 4*ay**2)*d0**2
                      + 4*(ax - ay)*d0**3 + 168*ax**2*ay**2)*bx
          + 5*(8*(ax - ay)*d0 + ay*(57*ay + 50*ax) + 57*ax**2)*bx**3
          + 40*ax**2*ay**2*(24*(ax - ay)*d0 + 72*ax*ay + 11*d0**2)*d0**2 + 61*bx**4)/(2**11 * 3 * 5),
    3:  (8*ax*ay**2*(12*ay*(ax**2 - 4*d0**2) + ax*(79*d0 + 156*ax)*d0)*bx
         + 2*ax*ay*(21*d0*(18*ay + ax) + 4*ay*(24*ay + 101*ax) + 18*d0**2)*bx**2
         + 192*ax**2*ay**3*(d0 + ax)*d0**2 + (-11*ax**2 + 199*ax*ay + 179*ay**2)*bx**3)/(2**11 * 3),
    5:  (2*ax*ay*((-60*ax**2 + 139*ax*ay - 108*ay**2)*d0 + (7*ay - 31*ax)*d0**2 + 48*ax**2*ay)*bx
         - 4*ax**2*ay**2*(48*(ax - 2*ay) + 11*d0)*d0**2
         + (-(4*(-2*ax**2 + 62*ax*ay + 19*ay**2)*d0 + 15*ax*ay*(4*ay + 9*ax)) - 2*(26*ay + 3*ax)*bx)*bx**2)/(2**10 * 3),
    7:  -(10*ax*ay*(8*(3*ax - 2*ay)*d0 + (72*ax**2 - 91*ax*ay + 108*ay**2) - 2*d0**2)*bx
          + 5*(-2*(19*ay + 10*ax)*d0 + ay*(61*ay + 41*ax) + 7*ax**2)*bx**2
          + 20*ax**2*ay**2*(48*(ax - 2*ay) + 29*d0)*d0 - 23*bx**3)/(2**11 * 3 * 5),
    9:  (2*ax*ay*(117*(ay - ax)*d0 + (36*ax**2 - 103*ax*ay + 36*ay**2) - 72*d0**2)*bx**2
         + 4*ax**2*ay**2*(204*(ay - ax)*d0 - 168*ax*ay + 91*d0**2)*bx
         - 576*ax**3*ay**3*d0**2 + (-31*ax**2 + 12*ax*ay - 31*ay**2)*bx**3)/(2**10 * 3),
    11: (-8*ax*ay*(3*(2*ax**2 + 3*ax*ay - 7*ay**2)*d0 - (11*ay + 2*ax)*d0**2 + 30*ax**2*ay)*bx
         + 2*(2*ax*ay*(8*d0 - 51*ax) + ay**2*(23*d0 + 64*ax) - 5*ax**2*d0)*bx**2
         + 8*ax**2*ay**2*d0**2*(-36*ay + 11*d0 + 24*ax) + bx**3*(13*ay - 5*ax))/(2**10 * 3),
    12: (20*ax*ay*(11*(ay - ax)*d0 + 42*(ax**2 - ax*ay + ay**2) - 5*d0**2)*bx
         + 10*(7*(ax - ay)*d0 + 4*(7*ax**2 + 4*ax*ay + 7*ay**2))*bx**2
         + 240*ax**2*ay**2*(-6*ay + d0 + 6*ax)*d0 + 61*bx**3)/(2**10 * 3 * 5),
    13: ax*ay*(-168*ax*ay*(3*(ax - ay)*d0 + 2*ax*ay)*bx
               + (9*(ay - ax)*d0 + 2*ay*(42*ay - 155*ax) + 84*ax**2)*bx**2
               - 96*ax**2*ay**2*d0**2 - 18*bx**3)/(2**9 * 3),
    14: ax*ay*(6*ax*(3*(4*ax - 7*ay)*d0 + 4*ay*(5*ay - 3*ax))*bx
               + (146*ay + 237*ax + 36*d0)*bx**2 - 96*ax**2*ay*d0**2)/(2**9 * 3),
    16: (2*ax*ay*(4*ay*d0 + 26*ax*d0 - 59*ax*ay + 12*ay**2 + 24*ax**2)*bx
         - 4*ax**2*ay**2*(24*(ax - ay) + 11*d0)*d0 + (-75*ax**2 - 112*ax*ay + 5*ay**2)*bx**2)/(2**10 * 3),
    18: (16*(2*ax**2 - ax*ay + 2*ay**2)*bx**2 + 31*ax*ay*(ax - ay)*d0*bx
         - ax*ay*((42*ax**2 - 73*ax*ay + 42*ay**2)*bx + 52*ax*ay*d0**2 - 48*ax*ay*(ax - ay)*d0))/(2**8 * 3),
    19: -((19*ax + 6*ay)*bx**2 + 6*ax*ay*(d0 + ax)*bx + 24*(ax*ay)**2*d0)/(2**9 * 3),
    21: -7*bx**2 / (2**9),
}

TABLE7_PRINTED_B = dict(TABLE7_PRINTED_A)
TABLE7_PRINTED_B[18] = (
    16*((2*ax**2 - ax*ay + 2*ay**2)*bx**2 + 31*ax*ay*(ax - ay)*d0*bx)
    - ax*ay*((42*ax**2 - 73*ax*ay + 42*ay**2)*bx + 52*ax*ay*d0**2 - 48*ax*ay*(ax - ay)*d0)
) / (2**8 * 3)

# Proposed corrections (decisive/A): Rows 18, 19, 21 only
TABLE6_FIXED = dict(TABLE6_PRINTED)
TABLE6_FIXED[21] = 7 * bx**2 / (2**10 * 5)
TABLE6_FIXED[18] = -((16*ax**2 + 57*ax*ay + 16*ay**2)*bx**2 + 24*ax*ay*(ax - ay)*d0*bx
                     + (ax*ay)**2*(60*bx + 24*d0**2 - 24*(ax - ay)*d0)) / (2**9 * 3)

TABLE7_FIXED = dict(TABLE7_PRINTED_A)
TABLE7_FIXED[21] = -7 * bx**2 / (2**9 * 5)
TABLE7_FIXED[19] = -((19*ax + 6*ay)*bx**2 + 6*ax*ay*(-2*d0 + ax + 3*ay)*bx
                     + 24*(ax*ay)**2*d0) / (2**9 * 3)
TABLE7_FIXED[18] = (16*(2*ax**2 - ax*ay + 2*ay**2)*bx**2 + 17*ax*ay*(ax - ay)*d0*bx
                    - ax*ay*((-42*ax**2 + 37*ax*ay - 42*ay**2)*bx
                             + 26*ax*ay*d0**2 - 72*ax*ay*(ax - ay)*d0)) / (2**8 * 3)


def expand_21(tbl14):
    """Expand 14-row table to all 21 rows via reflection rules Eqs. (38)-(39)."""
    full = {i: sp.expand(v) for i, v in tbl14.items()}
    for gi, (ri, si) in REFL_PAIRS.items():
        full[ri] = sp.expand(si * full[gi].subs({ax: ay, ay: ax, d0: -d0}, simultaneous=True))
    return full


# =============================================================================
# 2. TABLE 1 BASIS TENSORS [^{al be} D_i^{ga de}] EXPRESSED IN LOWER DERIVATIVES
#    Return list of (coeff, (lower_deriv_indices...)) for fixed (al, be, ga, de).
#    Note: upper partial^mu = eta^{mu nu} partial_nu = MET[mu] * partial_mu.
# =============================================================================

def _e(m, n):
    return MET[m] if m == n else 0

def _t(m):
    return 1 if m == 0 else 0

def basis_D_terms(idx, al, be, ga, de):
    """Return exact list of (rational_weight, tuple_of_lower_deriv_indices)
    for [^{al be} D_idx^{ga de}] from YTW26 Table 1 (PDF p. 7)."""
    out = []
    def add(w, upper_derivs=()):
        if w == 0:
            return
        sgn = 1
        for m in upper_derivs:
            sgn *= MET[m]  # raise -> lower conversion: d^m = MET[m] * d_m
        out.append((R(w) * sgn, upper_derivs))

    e, t = _e, _t
    if idx == 1:
        add(e(al, be) * e(ga, de))
    elif idx == 2:
        add(R(e(al, ga)*e(de, be) + e(al, de)*e(ga, be), 2))
    elif idx == 3:
        add(e(al, be) * t(ga) * t(de))
    elif idx == 4:
        add(t(al) * t(be) * e(ga, de))
    elif idx == 5:
        add(R(e(al, be) * t(ga), 2), (de,))
        add(R(e(al, be) * t(de), 2), (ga,))
    elif idx == 6:
        add(R(t(al) * e(ga, de), 2), (be,))
        add(R(t(be) * e(ga, de), 2), (al,))
    elif idx == 7:
        add(e(al, be), (ga, de))
    elif idx == 8:
        add(e(ga, de), (al, be))
    elif idx == 9:
        for a1, a2 in ((al, be), (be, al)):
            for b1, b2 in ((ga, de), (de, ga)):
                add(R(t(a1) * e(a2, b1) * t(b2), 4))
    elif idx == 10:
        for a1, a2 in ((al, be), (be, al)):
            for b1, b2 in ((ga, de), (de, ga)):
                add(R(t(a1) * e(a2, b1), 4), (b2,))
    elif idx == 11:
        for a1, a2 in ((al, be), (be, al)):
            for b1, b2 in ((ga, de), (de, ga)):
                add(R(e(a2, b1) * t(b2), 4), (a1,))
    elif idx == 12:
        for a1, a2 in ((al, be), (be, al)):
            for b1, b2 in ((ga, de), (de, ga)):
                add(R(e(a2, b1), 4), (a1, b2))
    elif idx == 13:
        add(t(al) * t(be) * t(ga) * t(de))
    elif idx == 14:
        add(R(t(al) * t(be) * t(ga), 2), (de,))
        add(R(t(al) * t(be) * t(de), 2), (ga,))
    elif idx == 15:
        add(R(t(al) * t(ga) * t(de), 2), (be,))
        add(R(t(be) * t(ga) * t(de), 2), (al,))
    elif idx == 16:
        add(t(al) * t(be), (ga, de))
    elif idx == 17:
        add(t(ga) * t(de), (al, be))
    elif idx == 18:
        for a1, a2 in ((al, be), (be, al)):
            for b1, b2 in ((ga, de), (de, ga)):
                add(R(t(a1) * t(b1), 4), (a2, b2))
    elif idx == 19:
        add(R(t(al), 2), (be, ga, de))
        add(R(t(be), 2), (al, ga, de))
    elif idx == 20:
        add(R(t(ga), 2), (al, be, de))
        add(R(t(de), 2), (al, be, ga))
    elif idx == 21:
        add(1, (al, be, ga, de))
    return out


# =============================================================================
# 3. EXACT SYMBOLIC APPLICATION OF TWO-LEG WARD OPERATOR EQ. (86) FIRST,
#    BEFORE SUBSTITUTING ANY NUMERICAL COORDINATES
# =============================================================================

p0, p1, p2, p3 = sp.symbols("p0 p1 p2 p3")
PS = (p0, p1, p2, p3)
BOX_SYM = -p0**2 + p1**2 + p2**2 + p3**2


def symbolic_ward_operator_on_row(idx, C_expr, mu, rho):
    """Apply W^mu_{al be}(x) W'^rho_{ga de}(x') SYMBOLICALLY to
       C_expr(ax, ay, bx, d0) * [^{al be} D_idx^{ga de}]
    keeping (ax, ay, p0, p1, p2, p3) completely symbolic.

    Product-rule action on P(ax, ay, p) acting on f_j(x - x'):
      hat{d}_be[P]  =  p_be * P + delta^0_be * ax^2 * dP/d(ax)
      hat{d}'_de[P] = -p_de * P + delta^0_de * ay^2 * dP/d(ay)
    """
    C_p = sp.expand(C_expr.subs({bx: BOX_SYM, d0: p0}))
    if C_p == 0:
        return sp.Integer(0)

    def apply_dx(P, be):
        res = PS[be] * P
        if be == 0:
            res = res + ax**2 * sp.diff(P, ax)
        return res

    def apply_dy(P, de):
        res = -PS[de] * P
        if de == 0:
            res = res + ay**2 * sp.diff(P, ay)
        return res

    def term_poly(al, be, ga, de):
        terms = basis_D_terms(idx, al, be, ga, de)
        if not terms:
            return sp.Integer(0)
        D_poly = sp.Integer(0)
        for w, derivs in terms:
            mon = w
            for m in derivs:
                mon = mon * PS[m]
            D_poly = D_poly + mon
        return C_p * D_poly

    # Step 1: Apply W^mu_{al be}(x) = delta^mu_{(al} d_{be)} + ax delta^mu_0 eta_{al be}
    # Because [^{al be} D_i^{ga de}] is symmetric in (al, be):
    #   (W^mu Sigma)^{ga de} = sum_be hat{d}_be[T^{mu be ga de}] + ax delta^mu_0 sum_al eta_{al al} T^{al al ga de}
    def Wx_row(ga, de):
        acc = sp.Integer(0)
        for be in range(4):
            T = term_poly(mu, be, ga, de)
            if T != 0:
                acc = acc + apply_dx(T, be)
        if mu == 0:
            for al in range(4):
                T = term_poly(al, al, ga, de)
                if T != 0:
                    acc = acc + ax * MET[al] * T
        return acc

    # Step 2: Apply W'^rho_{ga de}(x') = delta^rho_{(ga} d'_{de)} + ay delta^rho_0 eta_{ga de}
    # Because [^{al be} D_i^{ga de}] is symmetric in (ga, de):
    #   W'^rho (W^mu Sigma) = sum_de hat{d}'_de[(W^mu Sigma)^{rho de}] + ay delta^rho_0 sum_ga eta_{ga ga} (W^mu Sigma)^{ga ga}
    total = sp.Integer(0)
    for de in range(4):
        Q = Wx_row(rho, de)
        if Q != 0:
            total = total + apply_dy(Q, de)
    if rho == 0:
        for ga in range(4):
            Q = Wx_row(ga, ga)
            if Q != 0:
                total = total + ay * MET[ga] * Q

    return total


# =============================================================================
# 4. EXACT MULTIVARIATE TAYLOR JET FOR ALL PARTIAL DERIVATIVES OF f_2, f_3
#    AT ANY SPACELIKE RATIONAL POINT Delta x = (dt, r1, r2, r3), Delta x^2 > 0
# =============================================================================

def compute_exact_jets(delta_x, max_order=10):
    """Return dicts jet2, jet3 mapping multi-index (n0, n1, n2, n3) -> (c0, c1)
    where exact partial derivative (d_0^n0 d_1^n1 d_2^n2 d_3^n3) f_j(delta_x)
    equals c0 + c1 * L, with L = ln(H^2 Delta x^2 / 4) (H = 1).
    (For n_total >= 1, f_2 has L^0 and L^1 parts only; f_3 has L^0 only.)
    """
    dt, r1, r2, r3 = [R(v) for v in delta_x]
    s0 = r1**2 + r2**2 + r3**2 - dt**2
    assert s0 > 0, f"Point must be spacelike (Delta x^2 > 0), got {s0}"

    # s(eps) = s0 * (1 + u(eps)), with u(eps) = linear + quadratic in eps = (e0, e1, e2, e3)
    u = {}
    u[(1, 0, 0, 0)] = -2 * dt / s0
    u[(0, 1, 0, 0)] =  2 * r1 / s0
    u[(0, 0, 1, 0)] =  2 * r2 / s0
    u[(0, 0, 0, 1)] =  2 * r3 / s0
    u[(2, 0, 0, 0)] = -1 / s0
    u[(0, 2, 0, 0)] =  1 / s0
    u[(0, 0, 2, 0)] =  1 / s0
    u[(0, 0, 0, 2)] =  1 / s0
    u = {k: v for k, v in u.items() if v != 0}

    def poly_mul(A, B):
        C = defaultdict(lambda: R(0))
        for (a0, a1, a2, a3), va in A.items():
            da = a0 + a1 + a2 + a3
            for (b0, b1, b2, b3), vb in B.items():
                if da + b0 + b1 + b2 + b3 <= max_order:
                    C[(a0 + b0, a1 + b1, a2 + b2, a3 + b3)] += va * vb
        return {k: v for k, v in C.items() if v != 0}

    # g(eps) = ln(1 + u(eps)) = sum_{k=1}^{max_order} (-1)^(k-1)/k * u^k
    g = defaultdict(lambda: R(0))
    uk = {(0, 0, 0, 0): R(1)}
    for k in range(1, max_order + 1):
        uk = poly_mul(uk, u)
        fac = R((-1)**(k - 1), k)
        for m, v in uk.items():
            g[m] += fac * v
    g = {k: v for k, v in g.items() if v != 0}
    g2 = poly_mul(g, g)

    # f_3(x + eps) = L + g(eps)
    # f_2(x + eps) = L^2 + 2 L g(eps) + g(eps)^2
    jet3 = {}
    jet2 = {}
    all_keys = set(g.keys()) | set(g2.keys()) | {(0, 0, 0, 0)}
    for m in all_keys:
        mult = factorial(m[0]) * factorial(m[1]) * factorial(m[2]) * factorial(m[3])
        if m == (0, 0, 0, 0):
            jet3[m] = (R(0), R(1))  # 0 + 1*L
            jet2[m] = (R(0), R(0))  # L^2 (never needed since all Ward ops have >= 2 derivs)
        else:
            gv = g.get(m, R(0))
            g2v = g2.get(m, R(0))
            jet3[m] = (gv * mult, R(0))
            jet2[m] = (g2v * mult, 2 * gv * mult)
    return jet2, jet3, s0


def eval_diff_poly_on_jet(poly_sym, ax_val, ay_val, jet):
    """Substitute (ax, ay) AFTER symbolic differentiation, then apply to exact jet."""
    sub_p = sp.expand(poly_sym.subs({ax: ax_val, ay: ay_val}))
    if sub_p == 0:
        return R(0), R(0)
    P = sp.Poly(sub_p, p0, p1, p2, p3)
    c0, c1 = R(0), R(0)
    for mon, coeff in P.terms():
        assert sum(mon) >= 1, "Unexpected 0-derivative term on f_2/f_3"
        j0, j1 = jet.get(mon, (R(0), R(0)))
        c0 += R(coeff) * j0
        c1 += R(coeff) * j1
    return c0, c1


# =============================================================================
# 5. SELF-VERIFICATION TESTS (Independent Raw 8-Coordinate sympy.diff Check!)
# =============================================================================

def run_self_checks(x_pt, y_pt, mu, rho):
    print("=== INTERNAL SELF-VERIFICATION ===")
    x0, x1, x2, x3 = sp.symbols("x0 x1 x2 x3", real=True)
    y0, y1, y2, y3 = sp.symbols("y0 y1 y2 y3", real=True)
    xs = (x0, x1, x2, x3)
    ys = (y0, y1, y2, y3)

    ax_val = -1 / R(x_pt[0])
    ay_val = -1 / R(y_pt[0])
    delta_x = tuple(R(a) - R(b) for a, b in zip(x_pt, y_pt))
    jet2, jet3, s0 = compute_exact_jets(delta_x, max_order=10)
    L_sym = sp.Symbol("L")

    # (a) Verify Taylor jet vs raw sympy.diff on mixed 4th derivatives of f_2 and f_3
    s_expr = (x1 - y1)**2 + (x2 - y2)**2 + (x3 - y3)**2 - (x0 - y0)**2
    f3_raw = sp.log(s_expr / 4)
    f2_raw = f3_raw**2
    subs_xy = {xs[k]: R(x_pt[k]) for k in range(4)}
    subs_xy.update({ys[k]: R(y_pt[k]) for k in range(4)})

    for derivs in [(2, 1, 0, 0), (3, 0, 0, 0), (2, 2, 0, 0), (1, 1, 1, 1)]:
        dargs = []
        for k, n in enumerate(derivs):
            if n:
                dargs.extend([xs[k], n])
        r3 = sp.simplify(sp.diff(f3_raw, *dargs).subs(subs_xy))
        j3 = jet3.get(derivs, (R(0), R(0)))
        assert sp.simplify(r3 - (j3[0] + j3[1]*sp.log(s0/4))) == 0
        r2 = sp.simplify(sp.diff(f2_raw, *dargs).subs(subs_xy))
        j2 = jet2.get(derivs, (R(0), R(0)))
        assert sp.simplify(r2 - (j2[0] + j2[1]*sp.log(s0/4))) == 0
    print("[PASS] Taylor-jet derivatives match raw sympy.diff on f_2 and f_3.")

    # (b) Verify YTW26 Eqs. (35)-(36) at delta_x
    dt = delta_x[0]
    def apply_p(expr_p, jet):
        P = sp.Poly(sp.expand(expr_p), p0, p1, p2, p3)
        c0 = sum(R(cf)*jet.get(m, (R(0), R(0)))[0] for m, cf in P.terms())
        c1 = sum(R(cf)*jet.get(m, (R(0), R(0)))[1] for m, cf in P.terms())
        return c0, c1

    assert apply_p(dt*BOX_SYM + 2*p0, jet3) == (0, 0), "Eq. (36a) failed"
    assert apply_p(BOX_SYM**2, jet3) == (0, 0), "Eq. (36b) box^2 f_3 = 0 failed"
    lhs35a = apply_p(dt*BOX_SYM + 2*p0, jet2)
    rhs35a = apply_p(-4*p0, jet3)
    assert lhs35a == rhs35a, "Eq. (35a) failed"
    # Note: Eq. (35b) printed has -2 d_0 box f_3, whereas true identity is -4 d_0 box f_3
    lhs35b = apply_p(dt*BOX_SYM**2, jet2)
    rhs35b_true = apply_p(-4*p0*BOX_SYM, jet3)
    assert lhs35b == rhs35b_true, "True Eq. (35b) (-4 d_0 box f_3) failed"
    print("[PASS] Differential identities Eqs. (35a), (36a), (36b) verified (and Eq. 35b confirmed = -4 d_0 d^2 f_3).")

    # (c) Verify full 8-coordinate raw sympy.diff Ward operator against our symbolic
    #     differential algebra on Row 18 (Table 7, which has a, a', d_0, box, and D_18)!
    a_raw = -1 / x0
    ap_raw = -1 / y0
    def box_raw(expr):
        return -sp.diff(expr, x0, 2) + sp.diff(expr, x1, 2) + sp.diff(expr, x2, 2) + sp.diff(expr, x3, 2)

    # Take a representative nontrivial operator: C = (ax^2 * ay * d0 * bx + ax * ay^2 * d0^2) on D_18 * f_3
    # Build T^{al be ga de}(x, y) explicitly in 8 coordinates!
    def build_raw_T18(al, be, ga, de):
        # D_18 = delta^{(al}_0 d^{be)} delta^{(ga}_0 d^{de)} acting on f_3
        D_f3 = sp.Integer(0)
        for w, derivs in basis_D_terms(18, al, be, ga, de):
            t_expr = f3_raw
            for m in derivs:
                t_expr = sp.diff(t_expr, xs[m])
            D_f3 = D_f3 + w * t_expr
        # C_test = ax^2 * ay * d_0 * box + ax * ay^2 * d_0^2 (scale factors LEFT of derivatives!)
        return a_raw**2 * ap_raw * sp.diff(box_raw(D_f3), x0) + a_raw * ap_raw**2 * sp.diff(D_f3, x0, 2)

    # Apply W^mu_{al be}(x) then W'^rho_{ga de}(y) by raw 8-coordinate sympy.diff!
    def raw_Wx(ga, de):
        acc = sp.Integer(0)
        for be in range(4):
            T = build_raw_T18(mu, be, ga, de)
            if T != 0:
                acc = acc + sp.diff(T, xs[be])
        if mu == 0:
            for al in range(4):
                T = build_raw_T18(al, al, ga, de)
                if T != 0:
                    acc = acc + a_raw * MET[al] * T
        return acc

    raw_val = sp.Integer(0)
    for de in range(4):
        Q = raw_Wx(rho, de)
        if Q != 0:
            raw_val = raw_val + sp.diff(Q, ys[de])
    if rho == 0:
        for ga in range(4):
            Q = raw_Wx(ga, ga)
            if Q != 0:
                raw_val = raw_val + ap_raw * MET[ga] * Q

    raw_at_pt = sp.simplify(raw_val.subs(subs_xy))
    C_test = ax**2 * ay * d0 * bx + ax * ay**2 * d0**2
    P_sym = symbolic_ward_operator_on_row(18, C_test, mu, rho)
    j0, j1 = eval_diff_poly_on_jet(P_sym, ax_val, ay_val, jet3)
    assert sp.simplify(raw_at_pt - (j0 + j1*sp.log(s0/4))) == 0, f"Mismatch: {raw_at_pt} vs {j0}"
    print(f"[PASS] Full raw 8-coordinate sympy.diff Ward check on D_18 matches exact jet: {j0}")

    # (d) Reflection symmetry check on all 7 self-mirror rows of printed Tables 6 & 7
    for name, tbl in [("Table 6 (printed)", TABLE6_PRINTED), ("Table 7A (printed)", TABLE7_PRINTED_A),
                      ("Table 7B (printed)", TABLE7_PRINTED_B), ("Table 6 (fixed)", TABLE6_FIXED),
                      ("Table 7 (fixed)", TABLE7_FIXED)]:
        for i in SELF_MIRROR:
            diff_refl = sp.expand(tbl[i] - tbl[i].subs({ax: ay, ay: ax, d0: -d0}, simultaneous=True))
            assert diff_refl == 0, f"Reflection symmetry failed in {name} row {i}: {diff_refl}"
    print("[PASS] Reflection symmetry Eq. (38)-(39) holds for all 7 self-mirror rows in all variants.\n")


# =============================================================================
# 6. MAIN EVALUATION: ROW-BY-ROW & TOTAL WARD RESIDUAL AT CHOSEN POINT
# =============================================================================

def evaluate_ward_component(tbl6_14, tbl7_14, x_pt, y_pt, mu, rho, label):
    ax_val = -1 / R(x_pt[0])
    ay_val = -1 / R(y_pt[0])
    delta_x = tuple(R(a) - R(b) for a, b in zip(x_pt, y_pt))
    jet2, jet3, s0 = compute_exact_jets(delta_x, max_order=10)

    full6 = expand_21(tbl6_14)
    full7 = expand_21(tbl7_14)

    rows = {}
    tot0, tot1 = R(0), R(0)
    for i in range(1, 22):
        P6 = symbolic_ward_operator_on_row(i, full6[i], mu, rho)
        P7 = symbolic_ward_operator_on_row(i, full7[i], mu, rho)
        c6_0, c6_1 = eval_diff_poly_on_jet(P6, ax_val, ay_val, jet2)
        c7_0, c7_1 = eval_diff_poly_on_jet(P7, ax_val, ay_val, jet3)
        r0 = c6_0 + c7_0
        r1 = c6_1 + c7_1
        rows[i] = ((c6_0, c6_1), (c7_0, c7_1), (r0, r1))
        tot0 += r0
        tot1 += r1

    L_val = sp.log(s0 / 4)
    total_sym = tot0 + tot1 * L_val
    total_num = sp.N(total_sym, 30)

    print(f"=== {label} | (mu, rho)=({mu}, {rho}) | x={x_pt}, x'={y_pt} (a={ax_val}, a'={ay_val}, dx^2={s0}) ===")
    print(f"{'i':>2} | {'T6 (log^0)':>24} | {'T6 (log^1)':>24} | {'T7 (log^0)':>24} | {'Row Sum (log^0)':>24} | {'Row Sum (log^1)':>24}")
    print("-" * 136)
    for i in range(1, 22):
        (a0, a1), (b0, b1), (r0, r1) = rows[i]
        assert b1 == 0
        print(f"{i:>2} | {str(a0):>24} | {str(a1):>24} | {str(b0):>24} | {str(r0):>24} | {str(r1):>24}")
    print("-" * 136)
    print(f"TOTAL (exact, / (kappa^2/pi^4)):")
    print(f"  log^0 coeff = {tot0}  (~ {sp.N(tot0, 20)})")
    print(f"  log^1 coeff = {tot1}  (~ {sp.N(tot1, 20)})")
    print(f"  Full value  = ({tot0}) + ({tot1}) * ln({s0/4})")
    print(f"  Numerical   = {total_num}\n")
    return rows, (tot0, tot1), total_num


def main():
    # Primary regular spacelike rational point pair:
    #   H = 1, x = (-1/2, 1, 0, 0), x' = (-1, 0, 0, 0)
    #   a = 2, a' = 1, Delta x = (1/2, 1, 0, 0), Delta x^2 = 3/4 > 0, (1/4) H^2 Delta x^2 = 3/16
    x_pt = (R(-1, 2), R(1), R(0), R(0))
    y_pt = (R(-1),    R(0), R(0), R(0))
    mu, rho = 0, 0

    run_self_checks(x_pt, y_pt, mu, rho)

    rows_pA, tot_pA, num_pA = evaluate_ward_component(
        TABLE6_PRINTED, TABLE7_PRINTED_A, x_pt, y_pt, mu, rho,
        "PRINTED v1 (Reading A: Table 7 Row 18 -> 16(...) + 31...)"
    )
    rows_pB, tot_pB, num_pB = evaluate_ward_component(
        TABLE6_PRINTED, TABLE7_PRINTED_B, x_pt, y_pt, mu, rho,
        "PRINTED v1 (Reading B: Table 7 Row 18 -> 16[(...) + 31...])"
    )
    rows_fx, tot_fx, num_fx = evaluate_ward_component(
        TABLE6_FIXED, TABLE7_FIXED, x_pt, y_pt, mu, rho,
        "PROPOSED FIXED TABLES (Rows 18, 19, 21 corrected)"
    )

    # Also check row-by-row difference (Printed A - Fixed) to isolate exactly which rows cause the residual
    print("=== ROW-BY-ROW DIFFERENCE: PRINTED_A - FIXED (exact, / (kappa^2/pi^4)) ===")
    for i in range(1, 22):
        d0_v = rows_pA[i][2][0] - rows_fx[i][2][0]
        d1_v = rows_pA[i][2][1] - rows_fx[i][2][1]
        if d0_v != 0 or d1_v != 0:
            print(f"  Row {i:>2}: delta_log0 = {d0_v},  delta_log1 = {d1_v}")
    print()

    # Secondary cross-check at the exact point used in decisive/A (a=3, a'=5, Delta r = (2, 1, 3))
    x_pt2 = (R(-1, 3), R(2), R(1), R(3))
    y_pt2 = (R(-1, 5), R(0), R(0), R(0))
    for lbl, t6, t7 in [
        ("Audit Pt (a=3,a'=5) PRINTED_A", TABLE6_PRINTED, TABLE7_PRINTED_A),
        ("Audit Pt (a=3,a'=5) PRINTED_B", TABLE6_PRINTED, TABLE7_PRINTED_B),
        ("Audit Pt (a=3,a'=5) FIXED",     TABLE6_FIXED,   TABLE7_FIXED),
    ]:
        ax2, ay2 = R(3), R(5)
        dx2 = tuple(a - b for a, b in zip(x_pt2, y_pt2))
        j2, j3, s2 = compute_exact_jets(dx2, max_order=10)
        f6, f7 = expand_21(t6), expand_21(t7)
        s_0, s_1 = R(0), R(0)
        for i in range(1, 22):
            a0, a1 = eval_diff_poly_on_jet(symbolic_ward_operator_on_row(i, f6[i], 0, 0), ax2, ay2, j2)
            b0, b1 = eval_diff_poly_on_jet(symbolic_ward_operator_on_row(i, f7[i], 0, 0), ax2, ay2, j3)
            s_0 += a0 + b0
            s_1 += a1 + b1
        val2 = sp.N(s_0 + s_1 * sp.log(s2 / 4), 25)
        print(f"{lbl:>32}: log0={s_0}, log1={s_1}, num={val2}")


if __name__ == "__main__":
    main()
