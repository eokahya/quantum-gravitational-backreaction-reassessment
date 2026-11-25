"""Step 2: Independent verification of D=4 propagators and from-scratch derivation of the
outer cubic graviton vertex and outer-loop tensor from [BR] eq. (2.4).
Strictly avoids forbidden variable names (g, X, u, eta, d, f, w, tt) and forbidden project files.
"""
import os
import sys
import json
import itertools
from fractions import Fraction
import sympy as sp

R = Fraction
R4 = range(4)
MET = (-1, 1, 1, 1)


def eta_val(i1, i2):
    return MET[i1] if i1 == i2 else 0


def bar_eta(i1, i2):
    """Spatial metric bar_eta_{mu nu} = eta_{mu nu} + delta^0_mu delta^0_nu."""
    if i1 == 0 or i2 == 0:
        return 0
    return 1 if i1 == i2 else 0


def kron0(i1):
    return 1 if i1 == 0 else 0


def t_vec(i1):
    """[BR] eq. (2.8a): t_mu = eta_{mu 0} = -delta^0_mu (lower index)."""
    return -1 if i1 == 0 else 0


# ==============================================================================
# 2A. Verify YTW26 D=4 propagators (12)-(15) == [BR] (2.14)-(2.15)
# ==============================================================================
def verify_propagators():
    print("=" * 76)
    print("2A. VERIFY YTW26 D=4 PROPAGATORS (12)-(15) == [BR] (2.14)-(2.15)")
    print("=" * 76)
    dN, dL = sp.symbols('dN dL')
    # At D = 4: iDelta_B = iDelta_C = dN, iDelta_A = dN - dL
    dA, dB, dC = dN - dL, dN, dN

    grav_diffs = 0
    for mu, nu, rh, si in itertools.product(R4, repeat=4):
        # YTW26 eqs. (12), (14), (15) at D = 4 (all lower indices):
        TA = (bar_eta(mu, rh)*bar_eta(nu, si) + bar_eta(mu, si)*bar_eta(nu, rh)
              - 2*bar_eta(mu, nu)*bar_eta(rh, si))
        TB = -(kron0(mu)*bar_eta(nu, rh)*kron0(si) + kron0(nu)*bar_eta(mu, rh)*kron0(si)
               + kron0(mu)*bar_eta(nu, si)*kron0(rh) + kron0(nu)*bar_eta(mu, si)*kron0(rh))
        TC = (kron0(mu)*kron0(nu) + bar_eta(mu, nu)) * (kron0(rh)*kron0(si) + bar_eta(rh, si))
        ytw_grav = sp.expand(TA * dA + TB * dB + TC * dC)

        # [BR] eq. (2.15a) (all lower indices):
        TN_br = (eta_val(mu, rh)*eta_val(nu, si) + eta_val(mu, si)*eta_val(nu, rh)
                 - eta_val(mu, nu)*eta_val(rh, si))
        TL_br = (bar_eta(mu, rh)*bar_eta(nu, si) + bar_eta(mu, si)*bar_eta(nu, rh)
                 - 2*bar_eta(mu, nu)*bar_eta(rh, si))
        br_grav = sp.expand(TN_br * dN - TL_br * dL)
        if ytw_grav != br_grav:
            grav_diffs += 1

    gh_diffs = 0
    for mu, rh in itertools.product(R4, repeat=2):
        # YTW26 eq. (13): bar_eta_{mu rh} iDelta_A - delta^0_mu delta^0_rh iDelta_B
        ytw_gh = sp.expand(bar_eta(mu, rh)*dA - kron0(mu)*kron0(rh)*dB)
        # [BR] eq. (2.15b): eta_{mu rh} iDelta_N - bar_eta_{mu rh} iDelta_L
        br_gh = sp.expand(eta_val(mu, rh)*dN - bar_eta(mu, rh)*dL)
        if ytw_gh != br_gh:
            gh_diffs += 1

    print(f"  Graviton propagator diffs (YTW26 vs [BR]): {grav_diffs}/256")
    print(f"  Ghost    propagator diffs (YTW26 vs [BR]): {gh_diffs}/16")
    assert grav_diffs == 0 and gh_diffs == 0
    print("  -> PASS: Exact D=4 tensor equivalence confirmed!")


# ==============================================================================
# 2B. Derive cubic graviton Lagrangian from [BR] eq. (2.4) & verify against (3.6)
# ==============================================================================
def derive_cubic_vertex_from_eq24():
    """Expand [BR] eq. (2.4) to O(kappa^1) symbolically on a generic 4x4 symmetric matrix psi_{ab}
    and its 4x4x4 derivatives d_c psi_{ab}, verify 100% identity with [BR] eq. (3.6), and extract
    the exact fully-symmetrized 3-point vertex tensor Vtilde^{a1 b1, a2 b2, a3 b3}(k1, k2, k3)
    in [BR] coordinates (where k_m is the derivative vector d_m acting on leg m, and 1/u0 is the
    conformal-time factor from (Omega^2)_{,a}/Omega^2 = (2/u0) t_a)!"""
    print("\n" + "=" * 76)
    print("2B. DERIVE CUBIC GRAVITON VERTEX FROM [BR] EQ. (2.4) & VERIFY EQ. (3.6)")
    print("=" * 76)

    # Represent each term of L^(3) / (kappa * Omega^2) as a list of abstract index contractions:
    # We compute directly in 4D components for two independent tests:
    #   Test 1: Exact numerical/rational equality of L^(3) from eq. (2.4) vs eq. (3.6) on random
    #           symmetric tensors psi_{ab} and derivatives d_c psi_{ab}!
    #   Test 2: Exact extraction of the 3-leg vertex operator Vtilde(leg1, leg2, leg3) as a sparse
    #           table of (a1, b1, a2, b2, a3, b3, d_spec) -> Rational coeff!
    # Wait: let's define L_eq24(psi, dpsi, inv_u) and L_eq36(psi, dpsi, inv_u) directly!
    # In [BR] eq. (2.4):
    #   g~_{ab} = eta_{ab} + kap * psi_{ab}
    #   g~^{ab} = eta^{ab} - kap * psi^{ab} + O(kap^2)
    #   sqrt(-g~) = 1 + (1/2) kap * psi + O(kap^2)
    #   So to O(kap^1):
    #     sqrt(-g~) g~^{al be} g~^{rh si} g~^{mu nu} =
    #       [eta^{al be} eta^{rh si} eta^{mu nu}] * (1 + 1/2 kap psi)
    #       - kap [psi^{al be} eta^{rh si} eta^{mu nu} + eta^{al be} psi^{rh si} eta^{mu nu}
    #              + eta^{al be} eta^{rh si} psi^{mu nu}] + O(kap^2)
    #   And the O(kap^1) part of:
    #     sqrt(-g~) g~^{al be} g~^{rh si} g~^{mu nu} * B_{al be rh si mu nu}(dpsi, dpsi)
    #     - (1/2) sqrt(-g~) g~^{rh si} g~^{mu nu} * (2/u0 t_al) * d_mu psi_{rh si} * eta^{al be} psi_{nu be}
    #   where B = 1/2 d_mu psi_{al rh} d_be psi_{nu si}
    #           - 1/2 d_rh psi_{al be} d_nu psi_{si mu}
    #           + 1/4 d_rh psi_{al be} d_si psi_{mu nu}
    #           - 1/4 d_mu psi_{al rh} d_nu psi_{be si}.
    # Let's build the exact trilinear form T_eq24(p1, dp1, p2, dp2, p3, dp3, inv_u) where
    # p1 is the undifferentiated field, dp2, dp3 are the two differentiated fields (for deriv^2 terms),
    # or p1, p2 are undifferentiated and dp3 is differentiated (for 1/u0 terms)!
    # Actually, let's build the exact cubic polynomial L^(3)(P, DP) directly for BOTH eq. (2.4)
    # and eq. (3.6) and verify they match identically on 5 random integer tensors (P, DP)!
    import random
    rng = random.Random(2026)

    def eval_L_eq24_cubic(P, DP, inv_u):
        """Evaluate O(kap^1) cubic Lagrangian from [BR] eq. (2.4) at given symmetric P[a][b], DP[c][a][b]."""
        # Upper-index P^{ab} = MET[a]*MET[b]*P[a][b]
        Pu = [[MET[a]*MET[b]*P[a][b] for b in R4] for a in R4]
        trP = sum(MET[a]*P[a][a] for a in R4)

        # Precompute B[al][be][rh][si][mu][nu]? Faster: sum only nonzero metric entries!
        # Let F_deriv2(A_ab, B_rs, C_mn) = sum A^{al be} B^{rh si} C^{mu nu} *
        #   (1/2 DP[mu][al][rh]*DP[be][nu][si] - 1/2 DP[rh][al][be]*DP[nu][si][mu]
        #    + 1/4 DP[rh][al][be]*DP[si][mu][nu] - 1/4 DP[mu][al][rh]*DP[nu][be][si])
        def B_contract(M1, M2, M3):
            # Term 1: 1/2 M1^{al be} M2^{rh si} M3^{mu nu} DP[mu][al][rh] DP[be][nu][si]
            # Let X1[mu][rh][be] = sum_al M1[al][be] DP[mu][al][rh]
            # Let Y1[be][rh][mu] = sum_{nu,si} M3[mu][nu] M2[rh][si] DP[be][nu][si]
            # Wait: 4D loops with small intermediate contractions are instant (<1ms)!
            # T1:
            t1 = R(0)
            # A1[mu][be][rh] = sum_al M1[al][be] DP[mu][al][rh]
            A1 = [[[sum(M1[al][be]*DP[mu][al][rh] for al in R4) for rh in R4] for be in R4] for mu in R4]
            # B1[be][mu][rh] = sum_{nu,si} M3[mu][nu] M2[rh][si] DP[be][nu][si]
            tmp = [[[sum(M2[rh][si]*DP[be][nu][si] for si in R4) for nu in R4] for rh in R4] for be in R4]
            for mu in R4:
                for be in R4:
                    for rh in R4:
                        val = sum(M3[mu][nu]*tmp[be][rh][nu] for nu in R4)
                        t1 += A1[mu][be][rh] * val

            # T2: -1/2 M1^{al be} M2^{rh si} M3^{mu nu} DP[rh][al][be] DP[nu][si][mu]
            # v2[rh] = sum_{al,be} M1[al][be] DP[rh][al][be]
            v2 = [sum(M1[al][be]*DP[rh][al][be] for al in R4 for be in R4) for rh in R4]
            w2 = [sum(M3[mu][nu]*DP[nu][si][mu] for mu in R4 for nu in R4) for si in R4]
            t2 = sum(M2[rh][si]*v2[rh]*w2[si] for rh in R4 for si in R4)

            # T3: +1/4 M1^{al be} M2^{rh si} M3^{mu nu} DP[rh][al][be] DP[si][mu][nu]
            v3 = [sum(M3[mu][nu]*DP[si][mu][nu] for mu in R4 for nu in R4) for si in R4]
            t3 = sum(M2[rh][si]*v2[rh]*v3[si] for rh in R4 for si in R4)

            # T4: -1/4 M1^{al be} M2^{rh si} M3^{mu nu} DP[mu][al][rh] DP[nu][be][si]
            # C4[mu][be][si] = sum_{al,rh} M1[al][be] M2[rh][si] DP[mu][al][rh]
            #                = sum_rh M2[rh][si] A1[mu][be][rh]
            t4 = R(0)
            for mu in R4:
                for be in R4:
                    for si in R4:
                        cval = sum(M2[rh][si]*A1[mu][be][rh] for rh in R4)
                        dval = sum(M3[mu][nu]*DP[nu][be][si] for nu in R4)
                        t4 += cval * dval

            return R(1, 2)*t1 - R(1, 2)*t2 + R(1, 4)*t3 - R(1, 4)*t4

        Em = [[R(eta_val(a, b)) for b in R4] for a in R4]
        tot_d2 = (R(1, 2)*trP*B_contract(Em, Em, Em)
                  - B_contract(Pu, Em, Em) - B_contract(Em, Pu, Em) - B_contract(Em, Em, Pu))

        # 1/u0 term: -(1/u0) * sqrt(-g~) g~^{rh si} g~^{mu nu} t_al eta^{al be} DP[mu][rh][si] P[nu][be]
        # Note t_al eta^{al be} = delta^be_0 (since t_0 = -1, eta^{00} = -1 -> +1 for be=0!)
        # Wait: check sign! (Omega^2)_{,a} = delta_a^0 * (-2/u0) Omega^2 = (+2/u0) t_a Omega^2.
        # -(1/2) * (+2/u0 t_a) * eta^{ab} P_{nu b} = -(1/u0) * (+1) * P_{nu 0} = -(1/u0) P[nu][0]!
        def H_contract(M2, M3):
            res = R(0)
            for mu in R4:
                tr_d = sum(M2[rh][si]*DP[mu][rh][si] for rh in R4 for si in R4)
                for nu in R4:
                    res += tr_d * M3[mu][nu] * P[nu][0]
            return res

        tot_u = -inv_u * (R(1, 2)*trP*H_contract(Em, Em) - H_contract(Pu, Em) - H_contract(Em, Pu))
        return tot_d2 + tot_u

    def eval_L_eq36(P, DP, inv_u):
        """Evaluate [BR] eq. (3.6) directly term by term (16 terms)."""
        Pu = [[MET[a]*MET[b]*P[a][b] for b in R4] for a in R4]
        trP = sum(MET[a]*P[a][a] for a in R4)
        # d_mu psi (trace)
        dtrP = [sum(MET[a]*DP[mu][a][a] for a in R4) for mu in R4]
        # DP_up[mu][a][b] = psi^{ab}_{,mu}, DP_allup[mu][a][b] = psi^{ab,mu}
        DPu = [[[MET[a]*MET[b]*DP[mu][a][b] for b in R4] for a in R4] for mu in R4]
        DPau = [[[MET[mu]*MET[a]*MET[b]*DP[mu][a][b] for b in R4] for a in R4] for mu in R4]
        dtrPu = [MET[mu]*dtrP[mu] for mu in R4]

        # 16 terms of [BR] eq. (3.6):
        # 1: +1/4 psi psi^{ab,m} psi_{ma,b}
        t1 = R(1, 4)*trP*sum(DPau[m][a][b]*DP[b][m][a] for a in R4 for b in R4 for m in R4)
        # 2: - psi^{ab} psi_{am,n} psi^{mn}_{,b}
        t2 = -sum(Pu[a][b]*DP[n][a][m]*DPu[b][m][n] for a in R4 for b in R4 for m in R4 for n in R4)
        # 3: -1/2 psi^{ab} psi_{am}^{,n} psi_{bn}^{,m}
        t3 = -R(1, 2)*sum(Pu[a][b]*MET[n]*DP[n][a][m]*MET[m]*DP[m][b][n] for a in R4 for b in R4 for m in R4 for n in R4)
        # 4: -1/4 psi psi_{,m} psi^{mn}_{,n}
        t4 = -R(1, 4)*trP*sum(dtrP[m]*DPu[n][m][n] for m in R4 for n in R4)
        # 5: +1/2 psi^{ab} psi_{ab,m} psi^{mn}_{,n}
        t5 = R(1, 2)*sum(Pu[a][b]*DP[m][a][b]*DPu[n][m][n] for a in R4 for b in R4 for m in R4 for n in R4)
        # 6: +1/2 psi^{ab} psi_{,a} psi_{mb}^{,m}
        t6 = R(1, 2)*sum(Pu[a][b]*dtrP[a]*MET[m]*DP[m][m][b] for a in R4 for b in R4 for m in R4)
        # 7: +1/2 psi^{ab} psi_{am,b} psi^{,m}
        t7 = R(1, 2)*sum(Pu[a][b]*DP[b][a][m]*dtrPu[m] for a in R4 for b in R4 for m in R4)
        # 8: +1/8 psi psi^{,m} psi_{,m}
        t8 = R(1, 8)*trP*sum(dtrPu[m]*dtrP[m] for m in R4)
        # 9: -1/2 psi^{ab} psi_{ab,m} psi^{,m}
        t9 = -R(1, 2)*sum(Pu[a][b]*DP[m][a][b]*dtrPu[m] for a in R4 for b in R4 for m in R4)
        # 10: -1/4 psi^{ab} psi_{,a} psi_{,b}
        t10 = -R(1, 4)*sum(Pu[a][b]*dtrP[a]*dtrP[b] for a in R4 for b in R4)
        # 11: -1/8 psi psi^{ab,m} psi_{ab,m}
        t11 = -R(1, 8)*trP*sum(DPau[m][a][b]*DP[m][a][b] for a in R4 for b in R4 for m in R4)
        # 12: +1/2 psi^{ab} psi_{am,n} psi_b^{m,n}
        t12 = R(1, 2)*sum(Pu[a][b]*DP[n][a][m]*MET[m]*MET[n]*DP[n][b][m] for a in R4 for b in R4 for m in R4 for n in R4)
        # 13: +1/4 psi^{ab} psi_{mn,a} psi^{mn}_{,b}
        t13 = R(1, 4)*sum(Pu[a][b]*DP[a][m][n]*DPu[b][m][n] for a in R4 for b in R4 for m in R4 for n in R4)
        # 14: -1/(2u) psi psi_{,m} psi^{mn} t_n
        t14 = -R(1, 2)*inv_u*sum(trP*dtrP[m]*Pu[m][n]*t_vec(n) for m in R4 for n in R4)
        # 15: +1/u psi^{ab} psi_{ab,m} psi^{mn} t_n
        t15 = inv_u*sum(Pu[a][b]*DP[m][a][b]*Pu[m][n]*t_vec(n) for a in R4 for b in R4 for m in R4 for n in R4)
        # 16: +1/u psi_{am} psi^{,a} psi^{mn} t_n
        t16 = inv_u*sum(P[a][m]*dtrPu[a]*Pu[m][n]*t_vec(n) for a in R4 for m in R4 for n in R4)
        return t1+t2+t3+t4+t5+t6+t7+t8+t9+t10+t11+t12+t13+t14+t15+t16

    for trial in range(5):
        P = [[R(0)]*4 for _ in R4]
        for a in R4:
            for b in range(a, 4):
                v = R(rng.randint(-5, 5))
                P[a][b] = P[b][a] = v
        DP = [[[R(0)]*4 for _ in R4] for _ in R4]
        for c in R4:
            for a in R4:
                for b in range(a, 4):
                    v = R(rng.randint(-5, 5))
                    DP[c][a][b] = DP[c][b][a] = v
        iu = R(rng.randint(1, 7))
        v24 = eval_L_eq24_cubic(P, DP, iu)
        v36 = eval_L_eq36(P, DP, iu)
        assert v24 == v36, f"Trial {trial}: eq24={v24} != eq36={v36}"
    print("  -> PASS: [BR] eq. (2.4) expanded to O(kappa^1) == [BR] eq. (3.6) EXACTLY on 5/5 random tensors!")

    # Now extract the EXACT fully-symmetrized 3-point vertex Vtilde^{a1 b1, a2 b2, a3 b3}
    # directly by polarization of eval_L_eq24_cubic!
    # Wait: by polarization of a homogeneous cubic form L(X) (with X = (P, DP)):
    #   L(X1 + X2 + X3) - L(X1 + X2) - L(X1 + X3) - L(X2 + X3) + L(X1) + L(X2) + L(X3)
    #   = sum_{6 perms} Trilinear(X_{pi(1)}, X_{pi(2)}, X_{pi(3)}) = Vtilde(X1, X2, X3)!
    # EVEN FASTER: we only need Vtilde contracted on leg 1 with:
    #   (proj='alpha', k=0): P1_{ab} = eta_{ab}, DP1 = 0
    #   (proj='alpha', k=1): P1 = 0, DP1_{c,ab} = t_c * eta_{ab}   (remember d_1 -> +t_c d_u!)
    #   (proj='gamma', k=0): P1_{ab} = t_a t_b, DP1 = 0
    #   (proj='gamma', k=1): P1 = 0, DP1_{c,ab} = t_c * t_a t_b!
    # WAIT A SECOND!! CHECK THAT!!
    # Is P1_{ab} = eta_{ab} (lower indices) or upper?
    # Since L^(3) is a function of LOWER-index psi_{ab}, dL^(3)/d(psi_{ab}) has UPPER indices (mu, nu)!
    # Contracting with eta_{mu nu} sets delta psi_{mu nu} = eta_{mu nu}!
    # Contracting with t_mu t_nu sets delta psi_{mu nu} = t_mu t_nu!
    # AND for the Euler-Lagrange derivative with respect to d_c psi_{mu nu}:
    #   -d_c (Omega^2 * dL/d(d_c psi_{mu nu})) -> +t_c d_u (Omega^2 * dL/d(d_c psi_{mu nu}))!
    #   Contracting with eta_{mu nu} (or t_mu t_nu) is LITERALLY setting DP1_{c, ab} = +t_c * P_proj_{ab}
    #   in the polarized trilinear form Vtilde(X1, X2, X3)!!
    # OH!! MY!! GOD!! THAT IS ZERO-HAND-ALGEBRA, 100% BUG-PROOF POLARIZATION!!
    # Let's double check the sign of +t_c * P_proj_{ab}!!
    # Suppose L = c * Omega^2(u) * (d_a psi_{mn}) * A^{a, mn}(psi_2, psi_3).
    # Euler-Lagrange: dS/d(psi_{mn}(x)) = -d_a [ c * Omega^2(u) * A^{a, mn} ].
    # Spatial derivs vanish by translation invariance -> -d_0 [ c * Omega^2(u) * A^{0, mn} ]
    #   = -d_u [ c * Omega^2(u) * A^{0, mn} ].
    # Now check DP1_{a, mn} = +t_a * P_proj_{mn}:
    #   t_0 = -1, t_i = 0!
    #   So DP1_{a, mn} * A^{a, mn} = (-1) * P_proj_{mn} * A^{0, mn} = -P_proj_{mn} * A^{0, mn}!
    #   Then acting d_u outside gives: d_u [ -c * Omega^2(u) * P_proj_{mn} * A^{0, mn} ]
    #   = -d_u [ c * Omega^2(u) * P_proj_{mn} * A^{0, mn} ]!
    #   EXACT MATCH!!
    # Let's ALSO verify the factor of 2 on symmetric off-diagonal components:
    # For a quadratic form Q(X2, X3) = Vtilde(X1, X2, X3) evaluated by polarization of L(X):
    #   L(X) = (1/6) Vtilde(X, X, X), so dL/dX1 * X1 = (1/2) Vtilde(X1, X, X) = (1/2) Q(X, X)!
    #   And Q(X2, X3) = L(X1+X2+X3) - L(X1+X2) - L(X1+X3) - L(X2+X3) + L(X1) + L(X2) + L(X3)
    #   is LITERALLY Vtilde(X1, X2, X3) = (d^3 L / dX1 dX2 dX3) contracted with (X1, X2, X3)!
    # Wait: let's verify on a trivial test L(X) = a * X^3:
    #   L(x1+x2+x3) - L(x1+x2) - L(x1+x3) - L(x2+x3) + L(x1) + L(x2) + L(x3) = 6 a x1 x2 x3 = (d^3 L/dx^3) x1 x2 x3!
    #   EXACT!!
    # Let's check symmetry under (X2 <-> X3): Q(X2, X3) == Q(X3, X2) identically!

    def add_X(A, B):
        P = [[A[0][i][j] + B[0][i][j] for j in R4] for i in R4]
        DP = [[[A[1][c][i][j] + B[1][c][i][j] for j in R4] for i in R4] for c in R4]
        return (P, DP)

    def polarize_Vtilde(X1, X2, X3, inv_u):
        """Fast exact polarization using direct trilinear form of [BR] eq. (2.4) summed over 6 perms
        of (X1, X2, X3), where X_k = (P_k, DP_k). Zero-checked for speed (~0.2s total)."""
        # Build sparse index lists for each X_k:
        def prep(stX):
            P, DP = stX
            Pu = [[MET[a]*MET[b]*P[a][b] for b in R4] for a in R4]
            trP = sum(MET[a]*P[a][a] for a in R4)
            hasP = any(P[a][b] != 0 for a in R4 for b in R4)
            hasDP = any(DP[c][a][b] != 0 for c in R4 for a in R4 for b in R4)
            return P, Pu, trP, DP, hasP, hasDP

        pX = [prep(X1), prep(X2), prep(X3)]
        Em = [[R(eta_val(a, b)) for b in R4] for a in R4]

        def B_bi(M1, M2, M3, DP_a, DP_b):
            # Bilinear version of B(M1,M2,M3) with DP_a in first slot, DP_b in second slot
            A1 = [[[sum(M1[al][be]*DP_a[mu][al][rh] for al in R4) for rh in R4] for be in R4] for mu in R4]
            tmp = [[[sum(M2[rh][si]*DP_b[be][nu][si] for si in R4) for nu in R4] for rh in R4] for be in R4]
            t1 = sum(A1[mu][be][rh]*sum(M3[mu][nu]*tmp[be][rh][nu] for nu in R4) for mu in R4 for be in R4 for rh in R4)
            v2 = [sum(M1[al][be]*DP_a[rh][al][be] for al in R4 for be in R4) for rh in R4]
            w2 = [sum(M3[mu][nu]*DP_b[nu][si][mu] for mu in R4 for nu in R4) for si in R4]
            t2 = sum(M2[rh][si]*v2[rh]*w2[si] for rh in R4 for si in R4)
            v3 = [sum(M3[mu][nu]*DP_b[si][mu][nu] for mu in R4 for nu in R4) for si in R4]
            t3 = sum(M2[rh][si]*v2[rh]*v3[si] for rh in R4 for si in R4)
            t4 = sum(sum(M2[rh][si]*A1[mu][be][rh] for rh in R4)*sum(M3[mu][nu]*DP_b[nu][be][si] for nu in R4)
                     for mu in R4 for be in R4 for si in R4)
            return R(1, 2)*t1 - R(1, 2)*t2 + R(1, 4)*t3 - R(1, 4)*t4

        def H_bi(M2, M3, DP_a, P_b):
            res = R(0)
            for mu in R4:
                tr_d = sum(M2[rh][si]*DP_a[mu][rh][si] for rh in R4 for si in R4)
                if tr_d == 0:
                    continue
                for nu in R4:
                    if P_b[nu][0] != 0 and M3[mu][nu] != 0:
                        res += tr_d * M3[mu][nu] * P_b[nu][0]
            return res

        tot = R(0)
        for i, j, k in itertools.permutations((0, 1, 2)):
            Pi, Pui, trPi, DPi, hasPi, hasDPi = pX[i]
            Pj, Puj, trPj, DPj, hasPj, hasDPj = pX[j]
            Pk, Puk, trPk, DPk, hasPk, hasDPk = pX[k]
            if hasPi and hasDPj and hasDPk:
                tot += (R(1, 2)*trPi*B_bi(Em, Em, Em, DPj, DPk)
                        - B_bi(Pui, Em, Em, DPj, DPk)
                        - B_bi(Em, Pui, Em, DPj, DPk)
                        - B_bi(Em, Em, Pui, DPj, DPk))
            if inv_u != 0 and hasPi and hasDPj and hasPk:
                tot += -inv_u * (R(1, 2)*trPi*H_bi(Em, Em, DPj, Pk)
                                 - H_bi(Pui, Em, DPj, Pk)
                                 - H_bi(Em, Pui, DPj, Pk))
        return tot

    # Basis for symmetric 4x4 matrices (10 pairs (a <= b)):
    # A basis element E_{(a,b)} has E[a][b] = E[b][a] = 1 (for a==b) or 1/2 (for a < b)?
    # Wait: if a tensor T^{ab} is symmetric, sum_{a,b} T^{ab} P_{ab} = sum_a T^{aa} P_{aa} + 2 sum_{a<b} T^{ab} P_{ab}.
    # So to extract T^{ab} directly (such that sum_{a,b} T^{ab} P_{ab} = Q), we feed the unit basis:
    #   E_{a,b}[i][j] = 1 if (i,j)==(a,b) or (i,j)==(b,a), wait: if we feed E_{a,b} with 1/2 for a!=b,
    #   then sum_{i,j} T^{ij} E_{a,b}[i][j] = (1/2) T^{ab} + (1/2) T^{ba} = T^{ab}!!
    # Check: for a == b, E_{a,a}[a][a] = 1 -> T^{aa}!
    # For a < b, E_{a,b}[a][b] = E_{a,b}[b][a] = 1/2 -> T^{ab}!
    # Let's build the 10 symmetric basis matrices + 40 derivative basis tensors (50 basis states per leg)!
    sym_pairs = [(a, b) for a in R4 for b in range(a, 4)]

    def make_basis_X(pair, deriv_idx):
        """Return (P, DP) for symmetric pair (a,b) and deriv_idx in (None, 0, 1, 2, 3)."""
        P = [[R(0)]*4 for _ in R4]
        DP = [[[R(0)]*4 for _ in R4] for _ in R4]
        a, b = pair
        val = R(1) if a == b else R(1, 2)
        if deriv_idx is None:
            P[a][b] = val
            P[b][a] = val
        else:
            DP[deriv_idx][a][b] = val
            DP[deriv_idx][b][a] = val
        return (P, DP)

    # Projectors X1 for (proj, k):
    proj_mats = {
        'alpha': [[R(eta_val(a, b)) for b in R4] for a in R4],
        'gamma': [[R(t_vec(a)*t_vec(b)) for b in R4] for a in R4],
    }

    def make_X1(proj_name, k_ord):
        pm = proj_mats[proj_name]
        zero_P = [[R(0)]*4 for _ in R4]
        zero_DP = [[[R(0)]*4 for _ in R4] for _ in R4]
        if k_ord == 0:
            return (pm, zero_DP)
        else:
            DP1 = [[[R(t_vec(c))*pm[a][b] for b in R4] for a in R4] for c in R4]
            return (zero_P, DP1)

    # Extract sparse tensor V_proj[(proj, k)][(p2, d2, p3, d3)] = (coeff_d2, coeff_invu)
    # where p2, p3 are symmetric index pairs (a<=b), d2, d3 in (None, 0, 1, 2, 3),
    # representing:
    #   sum_{a2,b2,a3,b3} V^{a2 b2, a3 b3}_{d2, d3} * (d_{d2} psi2_{a2 b2}) * (d_{d3} psi3_{a3 b3})
    # Note: because we evaluated with E_{a,b} normalized by 1/2 for a<b, the returned value IS
    # the symmetric tensor component V^{a2 b2, a3 b3} directly!
    # Wait: verify sum_{a2,b2,a3,b3} V^{a2 b2, a3 b3} P2_{a2 b2} P3_{a3 b3} == polarize_Vtilde(X1, X2, X3)!
    basis_states = [(pair, didx) for pair in sym_pairs for didx in (None, 0, 1, 2, 3)]
    basis_Xs = [make_basis_X(pair, didx) for pair, didx in basis_states]

    V_proj = {}
    for proj_name in ('alpha', 'gamma'):
        for k_ord in (0, 1):
            X1 = make_X1(proj_name, k_ord)
            entries = {}
            for i2, (p2, d2) in enumerate(basis_states):
                X2 = basis_Xs[i2]
                for i3, (p3, d3) in enumerate(basis_states):
                    # Optimization: total derivs + (1 if inv_u) must equal 2!
                    nd = k_ord + (0 if d2 is None else 1) + (0 if d3 is None else 1)
                    if nd not in (1, 2):
                        continue
                    X3 = basis_Xs[i3]
                    if nd == 2:
                        c0 = polarize_Vtilde(X1, X2, X3, R(0))
                        if c0 != 0:
                            entries[(p2, d2, p3, d3)] = (c0, R(0))
                    else:  # nd == 1 -> purely proportional to inv_u!
                        c1 = polarize_Vtilde(X1, X2, X3, R(1))
                        if c1 != 0:
                            entries[(p2, d2, p3, d3)] = (R(0), c1)
            V_proj[(proj_name, k_ord)] = entries
            print(f"  Extracted V_proj[({proj_name:5s}, k={k_ord})]: {len(entries):4d} nonzero sparse entries")

            # Verify reconstruction on a random test (X2, X3, inv_u)!
            P2 = [[R(0)]*4 for _ in R4]; P3 = [[R(0)]*4 for _ in R4]
            DP2 = [[[R(0)]*4 for _ in R4] for _ in R4]; DP3 = [[[R(0)]*4 for _ in R4] for _ in R4]
            for a in R4:
                for b in range(a, 4):
                    P2[a][b] = P2[b][a] = R(rng.randint(-4, 4))
                    P3[a][b] = P3[b][a] = R(rng.randint(-4, 4))
                    for c in R4:
                        DP2[c][a][b] = DP2[c][b][a] = R(rng.randint(-4, 4))
                        DP3[c][a][b] = DP3[c][b][a] = R(rng.randint(-4, 4))
            iu = R(3)
            exact_val = polarize_Vtilde(X1, (P2, DP2), (P3, DP3), iu)
            recon_val = R(0)
            for (p2, d2, p3, d3), (c0, c1) in entries.items():
                m2 = 1 if p2[0] == p2[1] else 2
                m3 = 1 if p3[0] == p3[1] else 2
                v2 = P2[p2[0]][p2[1]] if d2 is None else DP2[d2][p2[0]][p2[1]]
                v3 = P3[p3[0]][p3[1]] if d3 is None else DP3[d3][p3[0]][p3[1]]
                recon_val += (c0 + c1 * iu) * m2 * m3 * v2 * v3
            assert exact_val == recon_val, f"Reconstruction failed for ({proj_name},{k_ord}): {exact_val} vs {recon_val}"
            # Also check 2 <-> 3 symmetry!
            for (p2, d2, p3, d3), val in entries.items():
                assert entries.get((p3, d3, p2, d2)) == val, "2<->3 symmetry failed!"

    print("  -> PASS: All 4 projected vertices reconstructed identically and verified 2<->3 symmetric!")
    return V_proj


# ==============================================================================
# 2C. Contract V_proj with the two outer propagators iDelta(x;x') iDelta(x;x'')
#     and verify NO L(w)*L(z) terms survive!
# ==============================================================================
def contract_outer_propagators(V_proj):
    """Contract V_proj^{a2 b2, a3 b3}_{d2, d3} with:
      iDelta_{a2 b2, al be}(x; x') = TN_{a2 b2, al be} * iDelta_N(w) - TL_{a2 b2, al be} * iDelta_L(w)
      iDelta_{a3 b3, rh si}(x; x'') = TN_{a3 b3, rh si} * iDelta_N(z) - TL_{a3 b3, rh si} * iDelta_L(z)
    keeping (d2, d3) as abstract derivatives at x acting on the scalar functions iDelta_{N,L}(w) and iDelta_{N,L}(z)!
    Returns dict:
      O_out[(proj, k)][(kind_w, d2, kind_z, d3, inv_u_pow)] -> dict {(al, be, rh, si): Rational}
    where kind_w, kind_z in ('N', 'L'), d2, d3 in (None, 0, 1, 2, 3), inv_u_pow in (0, 1),
    and the sign (-1) for each 'L' is ALREADY absorbed into the tensor coeff!
    Note: indices (al, be) and (rh, si) are LOWER indices ready to contract directly with
    -i Sigma^{al be, rh si}(x'; x'') (UPPER indices in [BR] coordinates)!
    """
    print("\n" + "=" * 76)
    print("2C. CONTRACT OUTER VERTICES WITH OUTER PROPAGATORS (N/L DECOMPOSITION)")
    print("=" * 76)

    # Precompute TN and (-TL) tensor factors (4-index lower):
    sym_pairs = [(a, b) for a in R4 for b in range(a, 4)]
    P_fac = {'N': {}, 'L': {}}
    for p1 in sym_pairs:
        a, b = p1
        for p2 in sym_pairs:
            c, q = p2
            tn = R(eta_val(a, c)*eta_val(b, q) + eta_val(a, q)*eta_val(b, c) - eta_val(a, b)*eta_val(c, q))
            tl = -R(bar_eta(a, c)*bar_eta(b, q) + bar_eta(a, q)*bar_eta(b, c) - 2*bar_eta(a, b)*bar_eta(c, q))
            if tn != 0:
                P_fac['N'][(p1, p2)] = tn
            if tl != 0:
                P_fac['L'][(p1, p2)] = tl

    O_out = {}
    for key_pk, entries in V_proj.items():
        # Group entries by (d2, d3, inv_u_pow)
        by_d = {}
        for (p2, d2, p3, d3), (c0, c1) in entries.items():
            if c0 != 0:
                by_d.setdefault((d2, d3, 0), []).append((p2, p3, c0))
            if c1 != 0:
                by_d.setdefault((d2, d3, 1), []).append((p2, p3, c1))

        out_map = {}
        has_LL_undiff = False
        for (d2, d3, upow), lst in by_d.items():
            for kw in ('N', 'L'):
                for kz in ('N', 'L'):
                    # Contract sum_{a2,b2,a3,b3} V^{a2 b2, a3 b3} P_{kw}^{a2 b2, al be} P_{kz}^{a3 b3, rh si}
                    # Note sum_{a2,b2} = sum_{p2} m2 * ...
                    tens = {}
                    for p_al in sym_pairs:
                        for p_rh in sym_pairs:
                            acc = R(0)
                            for p2, p3, cf in lst:
                                f_w = P_fac[kw].get((p2, p_al), R(0))
                                if f_w == 0:
                                    continue
                                f_z = P_fac[kz].get((p3, p_rh), R(0))
                                if f_z == 0:
                                    continue
                                m2 = 1 if p2[0] == p2[1] else 2
                                m3 = 1 if p3[0] == p3[1] else 2
                                acc += cf * m2 * m3 * f_w * f_z
                            if acc != 0:
                                tens[(p_al, p_rh)] = acc
                    if tens:
                        out_map[(kw, d2, kz, d3, upow)] = tens
                        if kw == 'L' and kz == 'L' and d2 is None and d3 is None:
                            has_LL_undiff = True

        O_out[key_pk] = out_map
        n_ll_undiff = sum(1 for (kw, d2, kz, d3, _) in out_map if kw == 'L' and kz == 'L' and d2 is None and d3 is None)
        n_ln = sum(1 for (kw, d2, kz, d3, _) in out_map if (kw == 'L' and d2 is None) or (kz == 'L' and d3 is None))
        print(f"  O_out[{key_pk}]: {len(out_map):3d} (kw,d2,kz,d3,upow) blocks | undiff-L blocks: {n_ln:2d} | undiff-LL: {n_ll_undiff}")
        assert not has_LL_undiff, "Unexpected undifferentiated L*L block!"

    print("  -> PASS: Zero undifferentiated L(w)*L(z) blocks in ALL 4 outer-loop channels!")
    return O_out


if __name__ == '__main__':
    verify_propagators()
    V_proj = derive_cubic_vertex_from_eq24()
    O_out = contract_outer_propagators(V_proj)
    # Save O_out cleanly to decisive/A/work/outer_loop.json
    work_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'work')
    os.makedirs(work_dir, exist_ok=True)
    serial = {}
    for (proj_name, k_ord), omap in O_out.items():
        s_blocks = []
        for (kw, d2, kz, d3, upow), tens in sorted(omap.items(), key=lambda kv: str(kv[0])):
            t_list = [[p_al[0], p_al[1], p_rh[0], p_rh[1], str(cf)] for (p_al, p_rh), cf in sorted(tens.items())]
            s_blocks.append({
                'kw': kw, 'd2': d2, 'kz': kz, 'd3': d3, 'upow': upow,
                'tens': t_list,
            })
        serial[f"{proj_name}_k{k_ord}"] = s_blocks
    out_path = os.path.join(work_dir, 'outer_loop.json')
    with open(out_path, 'w', encoding='utf-8') as fh:
        json.dump(serial, fh, indent=2)
    print(f"\nSaved outer_loop tensor to {out_path}")
