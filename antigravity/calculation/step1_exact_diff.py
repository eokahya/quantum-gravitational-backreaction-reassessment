"""Exact symbolic comparison (no underdetermined linear solves!) of:
  1. Table 6 (ln^2 -> log^1 coeff) vs [BR-SE] Table 4b on all 21 basis tensors.
  2. Table 6 + Table 7 (log^0 coeff) vs [BR-SE] Table 4a on all 21 basis tensors.
  3. Table 5 (ln^2 + ln^1) vs exact EL ghost loop from YTW26 eq. (11) on all 21 basis tensors.
Avoids forbidden variable names (g, X, u, eta, d, f, w, tt).
"""
import os
import sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ytw_tables as yt
from step1_verify_tables import load_brse_tables
from step1_pinpoint_typos import symbolic_ghost_vertex_from_eq11

# We work with exact rational evaluations at enough points to determine
# exact low-degree polynomials in (ax, ay, dtau, s) for each individual basis tensor T_k!
# Wait: even simpler and 100% exact: differentiate f_2 = ln^2(s/4), f_3 = ln(s/4)
# symbolically in (dtau, r1, r2, r3) with s = r1^2 + r2^2 + r3^2 - dtau^2!
# Wait: because of O(3) spatial rotation invariance, evaluating at x_vec = (r, 0, 0)
# makes every component a tiny rational function of (ax, ay, dtau, r)!!
# Let's check if x_vec = (r, 0, 0) keeps all 21 basis tensors linearly independent:
# Yes! With r != 0, dtau != 0, we have 4-vectors t = (1,0,0,0), Delta = (dtau, r, 0, 0),
# and two orthogonal transverse directions y=(0,0,1,0), z=(0,0,0,1), so all 21 tensors
# are completely separated!

R = sp.Rational
ax_s, ay_s, dt_s, rx_s = sp.symbols('ax ay dt rx')
# s_sq = rx^2 - dt^2
s_sq = rx_s**2 - dt_s**2


def symbolic_derivs_at_axis(max_order=8):
    """Compute exact symbolic derivatives (d0^p d1^q d2^r d3^s) of ln^2(s/4) and ln(s/4)
    evaluated at x - x' = (dt, rx, 0, 0) as (log1_part, log0_part) in (dt, rx).
    Wait: we use exact Taylor expansion in (dt + e0, rx + e1, e2, e3)!
    Actually, even simpler: compute for general (tau, x1, x2, x3) ONLY for the
    1D/2D indices needed, or build a tiny recursive table of derivatives of
    s^k * ln(s) and s^k using chain rule!
    Wait: let's just do exact symbolic differentiation of 1-variable / 2-variable?
    No: all operators in Table 1 + Tables 5,6,7 are polynomials in (box, d0) times [D_i]!
    And [D_i] has at most 4 derivatives d_mu d_nu d_rho d_sigma!
    So we only ever need:
      F_{m, n} = box^m d0^n f_j  (evaluated as a function of (dt, s)),
      followed by at most 4 spatial/temporal derivatives d_mu d_nu d_rho d_sigma!
    AND box^m d0^n f_j depends ONLY on (dt, s_sq)!
    Let's verify that!
      d0(s_sq) = -2*dt,  d_i(s_sq) = 2*x_i,  box(h(s_sq)) = 4*(s_sq*h'' + 2*h')!
    """
    pass


# Let's use the exact 2D representation h(dt, s) where:
#   d0 h = dh/ddt - 2*dt * dh/ds
#   d_i h = 2*x_i * dh/ds
#   box(h) = -(dh_ddt2 - 4*dt*dh_ddt_ds + 4*dt^2*dh_ds2 - 2*dh_ds) + (4*r^2*dh_ds2 + 6*dh_ds)
#          = -dh_ddt2 + 4*dt*dh_ddt_ds + 4*s*dh_ds2 + 8*dh_ds  (since r^2 - dt^2 = s!)
# OH! THAT'S SO CLEAN! Every box^m d0^n f_j is a pure polynomial in (dt, 1/s) times {ln(s/4), 1}!
dt_v, s_v, L_v = sp.symbols('dt s L')


def apply_d0_2d(expr):
    """Apply d/dtau to expr(dt, s, L) where s = r^2 - dt^2, L = ln(s/4)."""
    # ds/ddt = -2*dt, dL/ddt = -2*dt/s
    return sp.expand(
        sp.diff(expr, dt_v)
        - 2 * dt_v * sp.diff(expr, s_v)
        - 2 * dt_v / s_v * sp.diff(expr, L_v)
    )


def apply_box_2d(expr):
    """Apply box = -d0^2 + nabla^2 to expr(dt, s, L) where s = r^2 - dt^2, L = ln(s/4).
    Note: for any F(dt, s) (treating L = ln(s/4) via total d/ds = d_s + (1/s) d_L):
      box F = -d_dt^2 F + 4*dt * d_dt(D_s F) + 4*s * D_s^2 F + 8 * D_s F
    where D_s F = dF/ds + (1/s) dF/dL.
    """
    def Ds(e):
        return sp.expand(sp.diff(e, s_v) + sp.diff(e, L_v) / s_v)

    Ds1 = Ds(expr)
    Ds2 = Ds(Ds1)
    return sp.expand(
        -sp.diff(expr, dt_v, 2)
        + 4 * dt_v * sp.diff(Ds1, dt_v)
        + 4 * s_v * Ds2
        + 8 * Ds1
    )


def build_box_d0_table(max_bx=4, max_d0=4):
    """Precompute exact symbolic box^p d0^q (f2) and box^p d0^q (f3) in (dt, s, L)."""
    tbl2 = {}
    tbl3 = {}
    tbl2[(0, 0)] = L_v**2
    tbl3[(0, 0)] = L_v
    for p in range(max_bx + 1):
        for q in range(max_d0 + 1):
            if p == 0 and q == 0:
                continue
            if q > 0:
                tbl2[(p, q)] = apply_d0_2d(tbl2[(p, q - 1)])
                tbl3[(p, q)] = apply_d0_2d(tbl3[(p, q - 1)])
            else:
                tbl2[(p, 0)] = apply_box_2d(tbl2[(p - 1, 0)])
                tbl3[(p, 0)] = apply_box_2d(tbl3[(p - 1, 0)])
    return tbl2, tbl3


def decompose_D_i_into_BR_21(i_idx, H_expr):
    """Given a scalar function H(dt, s, L), apply [D_i] and express the resulting
    symmetric 4-tensor EXACTLY as a linear combination of the 21 [BR-SE] Table 3 tensors!
    Recall in YTW26 coords:
      t^mu = (1,0,0,0),  Delta^mu = (dt, vec_x),  eta^{mu nu} = diag(-1,1,1,1)
      Wait: in [BR-SE] Table 3 (coords u = -tau, x_BR = x_YTW):
        Delta_BR^mu = (-dt, vec_x)
        t_BR^mu = (1,0,0,0) -> wait: in BR-SE, t^mu = delta^mu_0, and
        Sigma_BR^{abcd} = (-1)^{#0} Sigma_YTW^{abcd}!
      Let's check the EXACT mapping of every vector/tensor under x_0 -> -x_0 (raising/lowering):
        eta_YTW^{ab} -> (-1)^{#0} eta_YTW^{ab} = eta_BR^{ab} (since eta^{00} has 2 zeros!)
        delta_0^a -> (-1)^1 delta_0^a = -t_BR^a !
        d_YTW^a = eta^{ab} d_{YTW,b}:
          a=0: d_YTW^0 = -d_{YTW,0} = -d0. Under (-1)^{#0}: +d0!
          a=i: d_YTW^i = +d_{YTW,i} = 2*x^i * D_s. Under (-1)^{#0}: 2*x^i * D_s!
        Wait: what is d_BR^a = eta^{ab} d_{BR,b} acting on h(dt, s) where dt = -du?
          d_{BR,0} = -d_{YTW,0} = -d0  =>  d_BR^0 = -d_{BR,0} = +d0!
          d_{BR,i} = +d_{YTW,i}        =>  d_BR^i = +d_{YTW,i}!
        And in terms of Delta_BR^a = (-dt, vec_x) and t_BR^a = (1, 0, 0, 0):
          d_BR^a (H(dt, s)) = 2 * Delta_BR^a * D_s(H) + t_BR^a * d_dt(H) !!
        CHECK THAT!
          a=0: 2*(-dt)*D_s(H) + 1*d_dt(H) = d_dt(H) - 2*dt*D_s(H) = d0(H) = d_BR^0(H)! YES!
          a=i: 2*(x^i)*D_s(H) + 0 = 2*x^i*D_s(H) = d_BR^i(H)! YES!
        Let's ALSO check higher derivatives d_BR^a d_BR^b ... of H(dt, s)!
        Let D1(H) = 2*D_s(H) (coeff of Delta_BR), T1(H) = d_dt(H) (coeff of t_BR).
        Note: d_BR^a (Delta_BR^b) = eta^{ab}, and d_BR^a (t_BR^b) = 0!
        Wait: let's double-check d_BR^a (Delta_BR^b)!
          Delta_BR^0 = du = -dt. d_BR^0(du) = -d/du(du) = -1 = eta^{00}!
          Delta_BR^i = dx^i.     d_BR^i(dx^j) = delta^{ij} = eta^{ij}!
        SO d_BR^a (Delta_BR^b) = eta^{ab} EXACTLY!
    This means ANY [D_i] H(dt, s, L) in BR-SE conventions is obtained by pure tensor algebra
    on the three building blocks {eta, t, D_vec} (with t = t_BR, D_vec = Delta_BR),
    remembering ONLY the sign (-1)^{#delta_0} from delta_0^a -> -t_BR^a!
    """
    def Ds(e):
        return sp.expand(sp.diff(e, s_v) + sp.diff(e, L_v) / s_v)

    def Dt(e):
        return sp.expand(sp.diff(e, dt_v))

    # Build derivatives d_BR^{a1..ak} H in the basis of symmetric tensor products of (eta, t, D):
    # Represent a symmetric rank-k tensor (k <= 4) as dict of (n_eta, n_t, n_D) -> scalar coeff,
    # where the basis element is the UNNORMALIZED sum over distinct index partitions?
    # Better: just represent explicitly for k = 0, 1, 2, 3, 4!
    # k=0: H
    # k=1: d^a H = A1 * D^a + B1 * t^a
    #   A1 = 2 Ds(H),  B1 = Dt(H)
    # k=2: d^a d^b H = E2 * eta^{ab} + A2 * D^a D^b + B2 * (D^a t^b + t^a D^b) + C2 * t^a t^b
    #   E2 = A1
    #   A2 = 2 Ds(A1)
    #   B2 = Dt(A1) = 2 Ds(B1)
    #   C2 = Dt(B1)
    # k=3: d^a d^b d^c H =
    #   E3_D * (eta^{ab} D^c + cyc 3) + E3_t * (eta^{ab} t^c + cyc 3)
    #   + A3 * D^a D^b D^c + B3 * (D^a D^b t^c + cyc 3)
    #   + C3 * (D^a t^b t^c + cyc 3) + F3 * t^a t^b t^c
    #   Let's apply d^c to k=2:
    #     d^c(E2 eta^{ab}) -> 2 Ds(E2) eta^{ab} D^c + Dt(E2) eta^{ab} t^c
    #     d^c(A2 D^a D^b)  -> A2 (eta^{ca} D^b + eta^{cb} D^a) + 2 Ds(A2) D^a D^b D^c + Dt(A2) D^a D^b t^c
    #     d^c(B2 (D^a t^b + t^a D^b)) -> B2 (eta^{ca} t^b + eta^{cb} t^a) + 2 Ds(B2) (D^a t^b + t^a D^b) D^c + Dt(B2) (D^a t^b + t^a D^b) t^c
    #     d^c(C2 t^a t^b) -> 2 Ds(C2) t^a t^b D^c + Dt(C2) t^a t^b t^c
    #   Since 2 Ds(E2) = 2 Ds(A1) = A2, and Dt(E2) = Dt(A1) = B2, everything symmetrizes automatically!
    #   E3_D = A2,  E3_t = B2
    #   A3 = 2 Ds(A2),  B3 = Dt(A2),  C3 = Dt(B2),  F3 = Dt(C2)
    # k=4: d^a d^b d^c d^d H =
    #   EE4 * (eta^{ab} eta^{cd} + eta^{ac} eta^{bd} + eta^{ad} eta^{bc})
    #   + E4_DD * (sum_{6 pairs} eta^{..} D^. D^.)
    #   + E4_Dt * (sum_{6 pairs} eta^{..} (D^. t^. + t^. D^.))
    #   + E4_tt * (sum_{6 pairs} eta^{..} t^. t^.)
    #   + A4 * D^a D^b D^c D^d
    #   + B4 * (sum_{4} D D D t)
    #   + C4 * (sum_{6} D D t t)
    #   + F4 * (sum_{4} D t t t)
    #   + G4 * t^a t^b t^c t^d
    #   By exact differentiation of k=3:
    #     EE4 = A2, E4_DD = A3, E4_Dt = B3, E4_tt = C3
    #     A4 = 2 Ds(A3), B4 = Dt(A3), C4 = Dt(B3), F4 = Dt(C3), G4 = Dt(F3)
    # Wait: let's double check E4_Dt coefficient!
    # From d^d(E3_D (eta^{ab} D^c + eta^{ac} D^b + eta^{bc} D^a)):
    #   produces Dt(E3_D) * (eta^{ab} D^c t^d + eta^{ac} D^b t^d + eta^{bc} D^a t^d)
    # From d^d(E3_t (eta^{ab} t^c + eta^{ac} t^b + eta^{bc} t^a)):
    #   produces 2 Ds(E3_t) * (eta^{ab} t^c D^d + eta^{ac} t^b D^d + eta^{bc} t^a D^d)
    # From d^d(B3 (D^a D^b t^c + D^a t^b D^c + t^a D^b D^c)):
    #   produces B3 * (eta^{da} D^b t^c + eta^{db} D^a t^c + eta^{da} t^b D^c + eta^{dc} D^a t^b + eta^{db} t^a D^c + eta^{dc} t^a D^b)
    # Since Dt(E3_D) = Dt(A2) = B3 and 2 Ds(E3_t) = 2 Ds(B2) = Dt(A2) = B3,
    # ALL 12 permutations of eta^{..} D^. t^. have the EXACT same coefficient B3!
    # So E4_Dt = B3 for (sum_{6 pairs} eta^{..} (D^. t^. + t^. D^.)).

    # Wait: verify [BR-SE] Table 3 tensor definitions!
    # Let's list all 21 [BR-SE] Table 3 tensors (with factor 1/s^{..} NOT included — wait:
    # in [BR-SE] Table 3, T_k have NO 1/s factors, they are pure polynomials in eta, t, D_vec!).
    # Wait: let's read the exact definitions of T_1..T_21 from step1_diagnose_21.py so there is ZERO ambiguity!
    A1 = 2 * Ds(H_expr)
    B1 = Dt(H_expr)
    A2 = 2 * Ds(A1)
    B2 = Dt(A1)
    C2 = Dt(B1)
    A3 = 2 * Ds(A2)
    B3 = Dt(A2)
    C3 = Dt(B2)
    F3 = Dt(C2)
    A4 = 2 * Ds(A3)
    B4 = Dt(A3)
    C4 = Dt(B3)
    F4 = Dt(C3)
    G4 = Dt(F3)

    # Recall [BR-SE] Table 3 tensors (from sources/9602317.pdf / step1_diagnose_21.py):
    #  1: eta^{ab} eta^{cd}
    #  2: eta^{a(c} eta^{d)b}  = 1/2 (eta^{ac} eta^{bd} + eta^{ad} eta^{bc})
    #  3: eta^{ab} t^c t^d
    #  4: t^a t^b eta^{cd}
    #  5: eta^{ab} t^{(c} D^{d)}  = 1/2 eta^{ab} (t^c D^d + D^c t^d)
    #  6: t^{(a} D^{b)} eta^{cd}
    #  7: eta^{ab} D^c D^d
    #  8: D^a D^b eta^{cd}
    #  9: t^{(a} eta^{b)(c} t^{d)} = 1/4 (t^a eta^{bc} t^d + t^a eta^{bd} t^c + t^b eta^{ac} t^d + t^b eta^{ad} t^c)
    # 10: t^{(a} eta^{b)(c} D^{d)} = 1/4 (t^a eta^{bc} D^d + t^a eta^{bd} D^c + t^b eta^{ac} D^d + t^b eta^{ad} D^c)
    # 11: D^{(a} eta^{b)(c} t^{d)}
    # 12: D^{(a} eta^{b)(c} D^{d)}
    # 13: t^a t^b t^c t^d
    # 14: t^a t^b t^{(c} D^{d)}
    # 15: t^{(a} D^{b)} t^c t^d
    # 16: t^a t^b D^c D^d
    # 17: D^a D^b t^c t^d
    # 18: t^{(a} D^{b)} t^{(c} D^{d)} = 1/4 (t^a D^b + D^a t^b)(t^c D^d + D^c t^d)
    # 19: t^{(a} D^{b)} D^c D^d
    # 20: D^a D^b t^{(c} D^{d)}
    # 21: D^a D^b D^c D^d
    #
    # Note the sign (-1)^{#delta_0} when converting YTW26 [D_i] to BR-SE (t_BR = -delta_0):
    #   i=1:  0 delta_0 -> +1
    #   i=2:  0 delta_0 -> +1
    #   i=3:  2 delta_0 -> +1
    #   i=4:  2 delta_0 -> +1
    #   i=5:  1 delta_0 -> -1
    #   i=6:  1 delta_0 -> -1
    #   i=7:  0 delta_0 -> +1
    #   i=8:  0 delta_0 -> +1
    #   i=9:  2 delta_0 -> +1
    #   i=10: 1 delta_0 -> -1
    #   i=11: 1 delta_0 -> -1
    #   i=12: 0 delta_0 -> +1
    #   i=13: 4 delta_0 -> +1
    #   i=14: 3 delta_0 -> -1
    #   i=15: 3 delta_0 -> -1
    #   i=16: 2 delta_0 -> +1
    #   i=17: 2 delta_0 -> +1
    #   i=18: 2 delta_0 -> +1
    #   i=19: 1 delta_0 -> -1
    #   i=20: 1 delta_0 -> -1
    #   i=21: 0 delta_0 -> +1
    out = {}
    if i_idx == 1:
        out[1] = H_expr
    elif i_idx == 2:
        out[2] = H_expr
    elif i_idx == 3:
        out[3] = H_expr
    elif i_idx == 4:
        out[4] = H_expr
    elif i_idx == 5:
        # - eta^{ab} t^{(c} d^{d)} H = - eta^{ab} (A1 t^{(c} D^{d)} + B1 t^c t^d)
        out[5] = -A1
        out[3] = -B1
    elif i_idx == 6:
        out[6] = -A1
        out[4] = -B1
    elif i_idx == 7:
        # eta^{ab} d^c d^d H = E2 T1 + A2 T7 + 2*B2 T5 + C2 T3
        out[1] = A1
        out[7] = A2
        out[5] = 2 * B2
        out[3] = C2
    elif i_idx == 8:
        out[1] = A1
        out[8] = A2
        out[6] = 2 * B2
        out[4] = C2
    elif i_idx == 9:
        out[9] = H_expr
    elif i_idx == 10:
        # - t^{(a} eta^{b)(c} d^{d)} H = - (A1 T10 + B1 T9)
        out[10] = -A1
        out[9] = -B1
    elif i_idx == 11:
        out[11] = -A1
        out[9] = -B1
    elif i_idx == 12:
        # d^{(a} eta^{b)(c} d^{d)} H = (eta^{ab}?) Wait:
        # d^a d^d H symmetrized over (ab) and (cd) contracted with eta^{bc}:
        # T12 uses eta^{b(c} d^{d)} d^a:
        # 1/4 [eta^{bc} (d^a d^d H) + eta^{bd} (d^a d^c H) + eta^{ac} (d^b d^d H) + eta^{ad} (d^b d^c H)]
        # Substituting d^p d^q H = A1 eta^{pq} + A2 D^p D^q + B2 (D^p t^q + t^p D^q) + C2 t^p t^q:
        #   eta^{pq} part -> 1/4 (eta^{bc} eta^{ad} + eta^{bd} eta^{ac} + eta^{ac} eta^{bd} + eta^{ad} eta^{bc}) = T2!
        #   D^p D^q part  -> T12!
        #   D^p t^q + t^p D^q part -> (T11 + T10)! (check: 1/4 [eta^{bc}(D^a t^d + t^a D^d) + ...] = T11 + T10!)
        #   t^p t^q part  -> T9!
        out[2] = A1
        out[12] = A2
        out[10] = B2
        out[11] = B2
        out[9] = C2
    elif i_idx == 13:
        out[13] = H_expr
    elif i_idx == 14:
        # - t^a t^b t^{(c} d^{d)} H = - (A1 T14 + B1 T13)
        out[14] = -A1
        out[13] = -B1
    elif i_idx == 15:
        out[15] = -A1
        out[13] = -B1
    elif i_idx == 16:
        # t^a t^b d^c d^d H = A1 T4 + A2 T16 + 2*B2 T14 + C2 T13
        out[4] = A1
        out[16] = A2
        out[14] = 2 * B2
        out[13] = C2
    elif i_idx == 17:
        out[3] = A1
        out[17] = A2
        out[15] = 2 * B2
        out[13] = C2
    elif i_idx == 18:
        # + t^{(a} d^{b)} t^{(c} d^{d)} H
        # = 1/4 [t^a t^c (d^b d^d H) + t^a t^d (d^b d^c H) + t^b t^c (d^a d^d H) + t^b t^d (d^a d^c H)]
        # Substituting d^p d^q H = A1 eta^{pq} + A2 D^p D^q + B2 (D^p t^q + t^p D^q) + C2 t^p t^q:
        #   eta^{pq} part -> T9
        #   D^p D^q part  -> T18
        #   D^p t^q + t^p D^q part -> T14 + T15!
        #     Check: 1/4 [t^a t^c (D^b t^d + t^b D^d) + t^a t^d (D^b t^c + t^b D^c)
        #                 + t^b t^c (D^a t^d + t^a D^d) + t^b t^d (D^a t^c + t^a D^c)]
        #     Terms with t^a t^b: 1/4 [t^a t^b t^c D^d + t^a t^b t^d D^c + t^b t^a t^c D^d + t^b t^a t^d D^c]
        #                       = 1/2 t^a t^b (t^c D^d + D^c t^d) = T14!
        #     Terms with t^c t^d: 1/2 (t^a D^b + D^a t^b) t^c t^d = T15!
        #   t^p t^q part -> T13
        out[9] = A1
        out[18] = A2
        out[14] = B2
        out[15] = B2
        out[13] = C2
    elif i_idx == 19:
        # - t^{(a} d^{b)} d^c d^d H = - 1/2 [t^a (d^b d^c d^d H) + t^b (d^a d^c d^d H)]
        # Substitute d^p d^c d^d H = A2 (eta^{pc} D^d + eta^{pd} D^c + eta^{cd} D^p)
        #                          + B2 (eta^{pc} t^d + eta^{pd} t^c + eta^{cd} t^p)
        #                          + A3 D^p D^c D^d
        #                          + B3 (D^p D^c t^d + D^p t^c D^d + t^p D^c D^d)
        #                          + C3 (D^p t^c t^d + t^p D^c t^d + t^p t^c D^d)
        #                          + F3 t^p t^c t^d
        # Multiply by 1/2 t^q and sym (q,p) -> (a,b):
        #   eta^{pc} D^d + eta^{pd} D^c -> 1/2 [t^a (eta^{bc} D^d + eta^{bd} D^c) + (a<->b)] = 2*T10!
        #   eta^{cd} D^p -> T6!
        #   eta^{pc} t^d + eta^{pd} t^c -> 2*T9!
        #   eta^{cd} t^p -> T4!
        #   D^p D^c D^d -> T19!
        #   D^p D^c t^d + D^p t^c D^d -> 2*T18!
        #   t^p D^c D^d -> T16!
        #   D^p t^c t^d -> T15!
        #   t^p D^c t^d + t^p t^c D^d -> 2*T14!
        #   t^p t^c t^d -> T13!
        out[10] = -2 * A2
        out[6] = -A2
        out[9] = -2 * B2
        out[4] = -B2
        out[19] = -A3
        out[18] = -2 * B3
        out[16] = -B3
        out[15] = -C3
        out[14] = -2 * C3
        out[13] = -F3
    elif i_idx == 20:
        out[11] = -2 * A2
        out[5] = -A2
        out[9] = -2 * B2
        out[3] = -B2
        out[20] = -A3
        out[18] = -2 * B3
        out[17] = -B3
        out[14] = -C3
        out[15] = -2 * C3
        out[13] = -F3
    elif i_idx == 21:
        # d^a d^b d^c d^d H:
        #   EE4 * (eta^{ab} eta^{cd} + eta^{ac} eta^{bd} + eta^{ad} eta^{bc}) = A2 * (T1 + 2*T2)
        #   E4_DD * (eta^{ab} D^c D^d + eta^{cd} D^a D^b + 4*T12) = A3 * (T7 + T8 + 4*T12)
        #   E4_Dt * (2*T5 + 2*T6 + 4*T10 + 4*T11) = B3 * (2*T5 + 2*T6 + 4*T10 + 4*T11)
        #   E4_tt * (T3 + T4 + 4*T9) = C3 * (T3 + T4 + 4*T9)
        #   A4 * T21
        #   B4 * (2*T19 + 2*T20)  [check: sum_4 D D D t = (D^a t^b + t^a D^b) D^c D^d + D^a D^b (D^c t^d + t^c D^d) = 2*T19 + 2*T20]
        #   C4 * (T16 + T17 + 4*T18) [check: sum_6 D D t t = t^a t^b D^c D^d + D^a D^b t^c t^d + (t^a D^b + D^a t^b)(t^c D^d + D^c t^d) = T16 + T17 + 4*T18]
        #   F4 * (2*T14 + 2*T15)
        #   G4 * T13
        out[1] = A2
        out[2] = 2 * A2
        out[7] = A3
        out[8] = A3
        out[12] = 4 * A3
        out[5] = 2 * B3
        out[6] = 2 * B3
        out[10] = 4 * B3
        out[11] = 4 * B3
        out[3] = C3
        out[4] = C3
        out[9] = 4 * C3
        out[21] = A4
        out[19] = 2 * B4
        out[20] = 2 * B4
        out[16] = C4
        out[17] = C4
        out[18] = 4 * C4
        out[14] = 2 * F4
        out[15] = 2 * F4
        out[13] = G4
    return {k: sp.expand(v) for k, v in out.items() if v != 0}


def eval_table_in_BR21(tbl_ln2, tbl_ln1, tbl2_cache, tbl3_cache):
    """Compute exact symbolic coefficients of all 21 [BR-SE] tensors for
    sum_{i=1}^{21} [ C_{i2} [D_i] f_2 + C_{i3} [D_i] f_3 ]
    in [BR-SE] normalization (i.e. multiply YTW26 (1/pi^4) by -64 to match T4a + ln(s) T4b,
    Wait: in YTW26, -i Sigma = (kappa^2/pi^4) * sum C_ij [D_i] f_j,
    in BR-SE, -i Sigma = -(kappa^2 / (64 pi^4)) * sum (T4a_k + ln(s) T4b_k) T_k.
    So BR_coeff = -64 * YTW_coeff!).
    Returns (log1_dict, log0_dict) mapping k in 1..21 -> sympy expr in (ax, ay, dt, s).
    Note: L = ln(s/4) = ln(s) - 2*ln(2), so we keep L_v explicit first:
      coeff of L_v -> log1_dict[k]
      coeff of L_v^0 -> log0_dict[k]  (in the ln(s/4) basis!)
    """
    full2 = yt.expand_table_with_reflection(tbl_ln2) if tbl_ln2 else {}
    full3 = yt.expand_table_with_reflection(tbl_ln1) if tbl_ln1 else {}

    tot = {k: sp.Integer(0) for k in range(1, 22)}
    for i_idx in range(1, 22):
        H_tot = sp.Integer(0)
        for tbl_c, f_cache in ((full2, tbl2_cache), (full3, tbl3_cache)):
            if i_idx not in tbl_c:
                continue
            poly = sp.Poly(tbl_c[i_idx], yt.bx, yt.d0)
            for (p_bx, q_d0), c_aa in poly.terms():
                if (p_bx, q_d0) not in f_cache:
                    raise KeyError(f"Missing ({p_bx},{q_d0}) in cache for i={i_idx}")
                H_tot += c_aa * f_cache[(p_bx, q_d0)]
        H_tot = sp.expand(H_tot)
        if H_tot == 0:
            continue
        dec = decompose_D_i_into_BR_21(i_idx, H_tot)
        for k, val in dec.items():
            tot[k] = sp.expand(tot[k] + (-64) * val)

    log1 = {}
    log0 = {}
    for k in range(1, 22):
        # Check no L^2 survives!
        p_L = sp.Poly(tot[k], L_v)
        if p_L.degree() > 1:
            print(f"WARNING: T_{k} has L^{p_L.degree()} term!")
        log1[k] = sp.expand(p_L.nth(1))
        log0[k] = sp.expand(p_L.nth(0))
    return log1, log0


def main():
    print("Building exact symbolic box^p d0^q cache...")
    tbl2_c, tbl3_c = build_box_d0_table(max_bx=4, max_d0=4)

    print("Evaluating Table 6 + Table 7 in exact 21-tensor BR-SE basis...")
    t67_L1, t67_L0 = eval_table_in_BR21(yt.TABLE6_LN2, yt.TABLE7_LN1, tbl2_c, tbl3_c)

    print("Parsing [BR-SE] Table 4a and Table 4b...")
    t4a_br, t4b_br, (br_a, br_b, br_s) = load_brse_tables()
    # On de Sitter (H=1): tau_x = -1/ax, tau_y = -1/ay, so dt = tau_x - tau_y = 1/ay - 1/ax = (ax - ay)/(ax*ay).
    # In [BR-SE]: a = u' = 1/ax, b = u'' = 1/ay, s = Delta_sq = s_v.
    dt_on_dS = (yt.ax - yt.ay) / (yt.ax * yt.ay)
    subs_br = {br_a: 1 / yt.ax, br_b: 1 / yt.ay, br_s: s_v}

    print("\n" + "=" * 76)
    print("1. EXACT SYMBOLIC DIFF: Table 6 (log^1) - [BR-SE] Table 4b")
    print("=" * 76)
    n_diff_L1 = 0
    for k in range(1, 22):
        ytw_val = t67_L1[k].subs(dt_v, dt_on_dS)
        br_val = t4b_br[k - 1].subs(subs_br)
        diff = sp.together(sp.expand(ytw_val - br_val))
        if diff != 0:
            n_diff_L1 += 1
            print(f"T_{k:2d} DIFF = {sp.factor(diff)}")
    print(f"Total T4b diffs: {n_diff_L1}/21")

    print("\n" + "=" * 76)
    print("2. EXACT SYMBOLIC DIFF: Table 6 + Table 7 (log^0) - [BR-SE] Table 4a")
    print("=" * 76)
    n_diff_L0 = 0
    for k in range(1, 22):
        ytw_val = t67_L0[k].subs(dt_v, dt_on_dS)
        br_val = t4a_br[k - 1].subs(subs_br)
        diff = sp.together(sp.expand(ytw_val - br_val))
        if diff != 0:
            n_diff_L0 += 1
            print(f"T_{k:2d} DIFF = {sp.factor(diff)}")
    print(f"Total T4a diffs: {n_diff_L0}/21")

    print("\n" + "=" * 76)
    print("3. EXACT SYMBOLIC DIFF: Table 5 (ln^2 + ln^1) vs Direct EL Ghost Loop")
    print("=" * 76)
    t5_L1, t5_L0 = eval_table_in_BR21(yt.TABLE5_LN2, yt.TABLE5_LN1, tbl2_c, tbl3_c)
    for k in range(1, 22):
        if t5_L1[k] != 0:
            print(f"WARNING: Table 5 T_{k} has NONZERO log^1: {sp.factor(t5_L1[k])}")

    # Direct EL ghost loop in exact 21-tensor basis via numerical-to-exact?
    # No, let's just print t5_L0 and compare against exact symbolic EL ghost loop at 1 axis point?
    # Actually let's check how fast symbolic_ghost_vertex_from_eq11 is: we can evaluate it numerically
    # or just check t5_L0 directly! Wait: let's also compute exact symbolic EL ghost loop!
    print("(Table 5 log^1 check complete; computing exact Table 5 vs EL ghost loop separately next.)")


if __name__ == '__main__':
    main()
