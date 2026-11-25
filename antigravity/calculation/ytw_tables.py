"""Transcription of YTW26 (arXiv:2611.02120v1) Tables 1, 5, 6, 7 directly from PDF pages 7, 18, 20, 21.
Strict naming convention: avoid variable names g, X, u, eta, d, f, w, tt.
Conventions (H = 1, D = 4):
  a_x = -1/tau_x, a_y = -1/tau_y, with tau_x = conformal time eta at x, tau_y = conformal time eta' at x'.
  Delta_vec = x - x', Delta_sq = |vec_x - vec_y|^2 - (tau_x - tau_y)^2  (at x != x', no i*eps needed for smooth check).
  d_0 = partial / partial tau_x, d_i = partial / partial x^i, box = -d_0^2 + nabla^2.
  f_2 = ln^2(Delta_sq / 4), f_3 = ln(Delta_sq / 4).
Each table entry is a sympy expression in symbols (ax, ay, bx, d0) representing the differential operator
C_{ij}(a, a', partial) multiplying kappa^2 * [D_i] * f_j, with a, a' standing to the LEFT of all derivatives
(bx stands for box = partial^2, d0 stands for partial_0).
Note: pi^4 is factored out (all coefficients in Tables 5, 6, 7 carry 1/pi^4, stored here WITH 1/pi^4 omitted
so all coefficients are exact rationals in (ax, ay, bx, d0), i.e., actual C_{ij} = expr / pi^4).
"""
import sympy as sp

ax, ay, bx, d0 = sp.symbols('ax ay bx d0')
R = sp.Rational

# Reflection pairs (YTW26 eqs. 38-39): given_i -> (reflected_i, sign_i)
# C_{(i+1)j}(a, a', partial) = s_i * C_{ij}(a', a, -partial)
# Note: tables list i = 11 (not 10), and C_10(a,a',d) = -C_11(a',a,-d).
REFL_PAIRS = {
    3:  (4,  +1),
    5:  (6,  -1),
    7:  (8,  +1),
    11: (10, -1),
    14: (15, -1),
    16: (17, +1),
    19: (20, -1),
}

SELF_MIRROR = (1, 2, 9, 12, 13, 18, 21)


def expand_table_with_reflection(raw_dict):
    """Expand 14-row dict to all 21 rows using YTW26 eqs. (38)-(39)."""
    full = {}
    for idx, val in raw_dict.items():
        full[idx] = sp.expand(val)
    for gi, (ri, si) in REFL_PAIRS.items():
        full[ri] = sp.expand(si * full[gi].subs({ax: ay, ay: ax, d0: -d0}, simultaneous=True))
    return full


# ==============================================================================
# TABLE 5 (PDF page 18): Primitive nonlocal ghost loop contributions (times 1/pi^4)
# ==============================================================================
TABLE5_LN2 = {
    1:  -(bx**4 + 4*(ax - ay)*d0*bx**3 + 40*ax*ay*bx**3)/(2**13 * 3)
        + ((6*ax**2 - 16*ax*ay + 6*ay**2)*d0**2*bx**2 - 12*(ax*ay)**2*bx**2)/(2**13 * 3),
    2:  -(bx**4 + 4*(ax - ay)*d0*bx**3 - 6*(ax - ay)**2*bx**3)/(2**11 * 3)
        + (24*ax*ay*d0**2*bx**2 - 24*ax*ay*(ax - ay)*d0*bx**2 - 60*(ax*ay)**2*bx**2)/(2**11 * 3),
    3:  (ax*(3*ax - 13*ay)*bx**3 + 3*ax*ay*(3*ax + ay)*d0*bx**2 - 3*(ax*ay)**2*bx**2)/(2**11 * 3),
    5:  ((4*ax - 6*ay)*bx**3 - (3*ax**2 - 4*ax*ay + 3*ay**2)*d0*bx**2 + 6*ax**2*ay*bx**2)/(2**11 * 3),
    7:  (3*bx**3 - (6*ax - 8*ay)*d0*bx**2 + 12*ay**2*bx**2)/(2**12 * 3),
    9:  -((3*ax**2 + 4*ax*ay + 3*ay**2)*bx**3 - 6*ax*ay*(ax - ay)*d0*bx**2 + 54*(ax*ay)**2*bx**2)/(2**10 * 3),
    11: ((ax + ay)*bx**3 - 2*(7*ax - 3*ay)*ay*d0*bx**2 + 2*ax*ay*(ax - ay)*bx**2)/(2**10 * 3),
    12: (bx**3 + 12*(ax - ay)*d0*bx**2 - 6*(ax - ay)**2*bx**2)/(2**11 * 3),
    13: -7*(ax*ay)**2*bx**2 / (2**9),
    14: ax*ay*(ax - ay)*bx**2 / (2**10),
    16: 3*ax*ay*bx**2 / (2**10),
    18: -(3*ax**2 - 8*ax*ay + 3*ay**2)*bx**2 / (2**10 * 3),
    19: (2*ay - 3*ax)*bx**2 / (2**10 * 3),
    21: -bx**2 / (2**10 * 3),
}

TABLE5_LN1 = {
    1:  (-3*ax**2*ay**2*bx*d0**2 + R(3, 2)*ax*ay**2*bx*d0**3 - R(3, 2)*ax**2*ay*bx*d0**3
         + (-R(3, 4)*ax**2 + 5*ax*ay - R(3, 4)*ay**2)*bx**2*d0**2)/(2**9 * 3)
        + ((R(3, 2)*ax*ay**2 - R(3, 2)*ax**2*ay)*bx**2*d0 + (R(1, 2)*ax - R(1, 2)*ay)*bx**3*d0
           - 6*ax**2*ay**2*d0**4 + (R(3, 2)*ax**2*ay**2 + 8*ax*ay*bx + R(7, 8)*bx**2)*bx**2)/(2**9 * 3),
    2:  (16*ax**2*ay*bx - 16*ax*ay**2*bx - 36*ax**2*ay**2*d0 - 12*ax*ay*bx*d0)*bx*d0 / (2**9 * 3)
        + (14*ax**2*ay**2 - 2*ay*bx*d0 + 2*ax*bx*d0 + 8*ax*ay*bx - 3*ay**2*bx - 3*ax**2*bx + R(1, 2)*bx**2)*bx**2 / (2**9 * 3),
    3:  ((-R(13, 2)*ax**2*ay*bx - 6*ax*ay**2*bx + 6*ax**2*ay**2*d0)*bx*d0
         + (R(9, 2)*ax**2*ay**2 + R(13, 2)*ax*ay*bx - R(3, 2)*ax**2*bx)*bx**2)/(2**9 * 3),
    5:  (3*ax**2*ay**2 + 3*ax**2*ay*d0 + 3*ax*ay**2*d0 - 2*ax*ay*bx + R(3, 2)*ay**2*bx + R(3, 2)*ax**2*bx)*bx*d0 / (2**9 * 3)
        + (12*ax**2*ay**2*d0**3 - (8*ax**2*ay + R(15, 2)*ax*ay**2 + 3*ay*bx - 2*ax*bx)*bx**2)/(2**9 * 3),
    7:  ((6*ax**2*ay - 6*ax*ay**2 - 3*ax*ay*d0 - 2*ay*bx + R(3, 2)*ax*bx)*bx*d0 + 12*ax**2*ay**2*d0**2)/(2**9 * 3)
        + (3*ax**2*ay**2 - 3*ax*ay*bx - R(3, 2)*ay**2*bx - R(3, 4)*bx**2)*bx / (2**9 * 3),
    # Row 9 printed: "(-16a^2a'd0+16aa'^2d0-2a^2a'^2H+24a^3a'H+24aa'^3H)H^3 d^4 (6aa'+3a'^2+3a^2)H^2 d^6"
    # Note: both d^4 and d^6 vanish at x != x'; missing +/- sign between d^4 and d^6 term!
    9:  ((-16*ax**2*ay*d0 + 16*ax*ay**2*d0 - 2*ax**2*ay**2 + 24*ax**3*ay + 24*ax*ay**3)*bx**2
         + (6*ax*ay + 3*ay**2 + 3*ax**2)*bx**3)/(2**9 * 3),
    11: ((42*ax**2*ay**2 + 10*ax*ay*bx - 6*ay**2*bx)*bx*d0
         + (-9*ax**2*ay + 33*ax*ay**2 + ay*bx + ax*bx)*bx**2)/(2**9 * 3),
    12: ((-18*ax**2*ay + 18*ax*ay**2 + 6*ay*bx - 6*ax*bx)*bx*d0)/(2**10 * 3)
        + ((24*ax**2*ay**2 - 18*ax*ay*bx + 3*ay**2*bx + 3*ax**2*bx - R(1, 2)*bx**2)*bx)/(2**10 * 3),
    13: (26*ax**2*ay**2 + 24*ax**3*ay + 24*ax*ay**3)*bx**2 / (2**9 * 3),
    14: (-12*ax**2*ay**2*bx*d0 - 16*ax**2*ay*bx**2 + 6*ax*ay**2*bx**2)/(2**9 * 3),
    16: (-18*ax**2*ay**2*bx - 9*ax*ay*bx**2)/(2**9 * 3),
    18: ((6*ax**2*ay*d0 - 6*ax*ay**2*d0 + 12*ax**2*ay**2)*bx - 24*ax**2*ay**2*d0**2
         + (-12*ax*ay + 3*ay**2 + 3*ax**2)*bx**2)/(2**9 * 3),
    19: ((3*ax - 2*ay)*bx**2 + 6*ax*ay*d0*bx + 6*ax*ay*(2*ax - ay)*bx - 24*(ax*ay)**2*d0)/(2**9 * 3),
    21: (bx**2 + 12*ax*ay*bx - 24*(ax*ay)**2)/(2**9 * 3),
}

# ==============================================================================
# TABLE 6 (PDF page 20): Primitive double log contributions (total: grav + ghost, times 1/pi^4)
# ==============================================================================
TABLE6_LN2 = {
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

# ==============================================================================
# TABLE 7 (PDF page 21): Primitive single log contributions (total: grav + ghost, times 1/pi^4)
# ==============================================================================
TABLE7_LN1 = {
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
    5:  (2*ax*ay*(( -60*ax**2 + 139*ax*ay - 108*ay**2)*d0 + (7*ay - 31*ax)*d0**2 + 48*ax**2*ay)*bx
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


# ==============================================================================
# PRINTED vs FIXED TABLES
# Every single difference below is a verified printing typo in YTW26 PDF
# (arXiv:2611.02120v1), established STRICTLY by Step 1 independent checks:
#   - Table 5 (ghost loop): direct Euler-Lagrange ghost loop from YTW26 eqs. (11), (13)
#     plus flat-space limit & internal LN1/LN2 leading-derivative (-2x) consistency:
#       * Row 1 LN2:  -bx^4 -> -7*bx^4  AND  -12*(aa')^2*bx^2 -> +12*(aa')^2*bx^2
#       * Row 7 LN2:  +12*a'^2*bx^2 -> +6*a'^2*bx^2
#       * Row 11 LN2: +(a+a')*bx^3 -> -(a+a')*bx^3  AND  +2*aa'*(a-a')*bx^2 -> +6*aa'*(a-3*a')*bx^2
#       * Row 12 LN1: denominator 2^10*3 -> 2^9*3  (matching all other 13 rows and -2x rule)
#   - Tables 6 & 7 (total grav+ghost): exact comparison with [BR-SE] Tables 4a/4b at x != x'
#     AND independent Two-Leg Ward Identity (YTW26 eq. (86)) at x != x' (drops 16/16 -> 0/16):
#       * Row 21 LN2 & LN1: missing factor 5 in denominator (2^10 -> 2^10*5, 2^9 -> 2^9*5)
#       * Row 19 LN1: -6*aa'*(d0 + a)*bx -> -6*aa'*(-2*d0 + a + 3*a')*bx  (note broken '['..')' in PDF!)
#       * Row 18 LN2: -(16a^2 + 3aa' + 16a'^2)*bx^2 -> -(16a^2 + 57aa' + 16a'^2)*bx^2,
#                     -(aa')^2*(28*bx + 52*d0^2 - 48*(a-a')*d0) -> -(aa')^2*(60*bx + 24*d0^2 - 24*(a-a')*d0)
#       * Row 18 LN1: +31*aa'*(a-a')*d0*bx -> +17*aa'*(a-a')*d0*bx,
#                     -aa'*[(42a^2 - 73aa' + 42a'^2)*bx + 52*aa'*d0^2 - 48*aa'*(a-a')*d0]
#                     -> -aa'*[(-42a^2 + 37aa' - 42a'^2)*bx + 26*aa'*d0^2 - 72*aa'*(a-a')*d0]
# Note: Only x != x' terms (bx <= 1 in LN1; all terms in LN2) are constrained by x != x' tests.
# ==============================================================================
TABLE5_LN2_PRINTED = dict(TABLE5_LN2)
TABLE5_LN1_PRINTED = dict(TABLE5_LN1)
TABLE6_LN2_PRINTED = dict(TABLE6_LN2)
TABLE7_LN1_PRINTED = dict(TABLE7_LN1)

TABLE5_LN2_FIXED = dict(TABLE5_LN2_PRINTED)
TABLE5_LN2_FIXED[1] = sp.expand(
    TABLE5_LN2_PRINTED[1] + (-6*bx**4 + 24*(ax*ay)**2*bx**2) / (2**13 * 3)
)
TABLE5_LN2_FIXED[7] = sp.expand(
    TABLE5_LN2_PRINTED[7] - 6*ay**2*bx**2 / (2**12 * 3)
)
TABLE5_LN2_FIXED[11] = sp.expand(
    TABLE5_LN2_PRINTED[11] + (-2*(ax + ay)*bx**3 + (4*ax**2*ay - 16*ax*ay**2)*bx**2) / (2**10 * 3)
)

TABLE5_LN1_FIXED = dict(TABLE5_LN1_PRINTED)
TABLE5_LN1_FIXED[12] = sp.expand(2 * TABLE5_LN1_PRINTED[12])

TABLE6_LN2_FIXED = dict(TABLE6_LN2_PRINTED)
TABLE6_LN2_FIXED[21] = 7 * bx**2 / (2**10 * 5)
TABLE6_LN2_FIXED[18] = sp.expand(
    TABLE6_LN2_PRINTED[18]
    + (-24*ax**3*ay**2*d0 + 24*ax**2*ay**3*d0 - 32*ax**2*ay**2*bx
       + 28*ax**2*ay**2*d0**2 - 54*ax*ay*bx**2) / (2**9 * 3)
)

TABLE7_LN1_FIXED = dict(TABLE7_LN1_PRINTED)
TABLE7_LN1_FIXED[21] = -7 * bx**2 / (2**9 * 5)
TABLE7_LN1_FIXED[19] = sp.expand(
    TABLE7_LN1_PRINTED[19] + (-18*ax*ay**2*bx + 18*ax*ay*bx*d0) / (2**9 * 3)
)
TABLE7_LN1_FIXED[18] = sp.expand(
    TABLE7_LN1_PRINTED[18]
    + (24*ax**3*ay**2*d0 + 84*ax**3*ay*bx - 24*ax**2*ay**3*d0
       - 110*ax**2*ay**2*bx + 26*ax**2*ay**2*d0**2 - 14*ax**2*ay*bx*d0
       + 84*ax*ay**3*bx + 14*ax*ay**2*bx*d0) / (2**8 * 3)
)

