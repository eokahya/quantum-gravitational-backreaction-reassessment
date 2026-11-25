(* ::Package:: *)
(* Lagrangian.wl -- the Lagrangians of [BR] built from their defining equations, as jet expressions:
     LinvJet[n]  : [BR] (2.4) expanded to order kappa^n (n <= 2 gives the quadratic, cubic and quartic parts),
     LgfJet      : the gauge-fixing term -1/2 eta^{mu nu} F_mu F_nu with F_mu of (2.5),
     LghostJet[n]: the ghost Lagrangian (2.6) expanded to order kappa^n,
   and EHField, which gives the Euler-Lagrange expression of (1/kappa^2) sqrt(-g) (R - 2 Lambda) on explicit fields
   through the Einstein tensor. Requires Core.wl. *)

truncK[e_, n_] := Expand[e] /. kappa^m_ /; m > n -> 0;

(* inverse and determinant of g~ = eta + kappa psi as series in kappa *)
PsiMat = Table[ps[a, b], {a, 0, 3}, {b, 0, 3}];
gtInv[n_] := gtInv[n] = truncK[Sum[(-kappa)^k MatrixPower[eta . PsiMat, k] . eta, {k, 0, n}], n];
sqrtGt[n_] := sqrtGt[n] = Module[{tr, ser, z},
  tr[k_] := Tr[MatrixPower[eta . PsiMat, k]];
  ser = Normal@Series[Exp[Sum[(-1)^(k + 1) z^k tr[k]/(2 k), {k, 1, n}]], {z, 0, n}];
  truncK[ser /. z -> kappa, n]
];

LinvJet[n_] := LinvJet[n] = Module[{gi = gtInv[n], sq = sqrtGt[n], A, U, trA, t1, t2, t3, t4, br, dO2, V, second},
  A[a_, r_, m_] := dps[a, r, m];
  (* U^{b s v} = g^{ab} g^{rs} g^{mv} psi_{ar,m} *)
  U = Table[truncK[Sum[gi[[a + 1, b + 1]] gi[[r + 1, s + 1]] gi[[m + 1, v + 1]] A[a, r, m],
      {a, 0, 3}, {r, 0, 3}, {m, 0, 3}], n], {b, 0, 3}, {s, 0, 3}, {v, 0, 3}];
  trA = Table[truncK[Sum[gi[[a + 1, b + 1]] A[a, b, m], {a, 0, 3}, {b, 0, 3}], n], {m, 0, 3}];
  (* the four terms of the bracket of (2.4): 1/2 psi_{ar,m} psi_{vs,b} - 1/2 psi_{ab,r} psi_{sm,v}
     + 1/4 psi_{ab,r} psi_{mv,s} - 1/4 psi_{ar,m} psi_{bs,v}, contracted with g^{ab} g^{rs} g^{mv} *)
  t1 = 1/2 Sum[U[[b + 1, s + 1, v + 1]] A[v, s, b], {b, 0, 3}, {s, 0, 3}, {v, 0, 3}];
  t2 = -1/2 Sum[trA[[r + 1]] gi[[r + 1, s + 1]] gi[[m + 1, v + 1]] A[s, m, v], {r, 0, 3}, {s, 0, 3}, {m, 0, 3}, {v, 0, 3}];
  t3 = 1/4 Sum[gi[[r + 1, s + 1]] trA[[r + 1]] trA[[s + 1]], {r, 0, 3}, {s, 0, 3}];
  t4 = -1/4 Sum[U[[b + 1, s + 1, v + 1]] A[b, s, v], {b, 0, 3}, {s, 0, 3}, {v, 0, 3}];
  br = truncK[sq (t1 + t2 + t3 + t4), n];
  (* second term: -1/2 sqrt(-g~) g^{rs} g^{mv} (Omega^2)_{,a} psi_{rs,m} psi_v^a *)
  dO2 = Table[D[Omega^2, X[[c]]], {c, 4}];
  V = Table[Sum[dO2[[a + 1]] sg[a] ps[v, a], {a, 0, 3}], {v, 0, 3}];
  second = truncK[-1/2 sq Sum[gi[[m + 1, v + 1]] trA[[m + 1]] V[[v + 1]], {m, 0, 3}, {v, 0, 3}], n];
  truncK[Omega^2 br + second, n]
];

(* gauge fixing, (2.5): F_mu = Omega (psi^r_{mu,r} - 1/2 psi_{,mu} + 2 psi^r_mu (ln Omega)_{,r}) *)
Fgf = Table[Omega (Sum[sg[r] dps[r, m, r], {r, 0, 3}] - 1/2 Sum[sg[r] dps[r, r, m], {r, 0, 3}] +
    2 Sum[sg[r] ps[r, m] dlnOmega[[r + 1]], {r, 0, 3}]), {m, 0, 3}];
LgfJet = Expand[-1/2 Sum[sg[m] Fgf[[m + 1]]^2, {m, 0, 3}]];

(* ghost Lagrangian, (2.6), with g~_{mu nu} = eta + kappa psi *)
LghostJet[n_] := LghostJet[n] = Module[{gt, dgt, wbU, first, second, divWb},
  gt[a_, b_] := eta[[a + 1, b + 1]] + kappa ps[a, b];
  dgt[a_, b_, c_] := kappa dps[a, b, c];
  wbU[m_, v_] := sg[v] dgb[m, v];   (* omega-bar^{m,v} *)
  first = -Omega^2 Sum[wbU[m, v] (gt[r, m] dgh[r, v] + gt[r, v] dgh[r, m] + dgt[m, v, r] gh[r] +
        2 gt[m, v] dlnOmega[[r + 1]] gh[r]), {m, 0, 3}, {v, 0, 3}, {r, 0, 3}];
  divWb = Sum[D[Omega^2, X[[m + 1]]] gb[m] + Omega^2 dgb[m, m], {m, 0, 3}];   (* (Omega^2 omega-bar^mu)_{,mu} *)
  second = divWb Sum[sg[r] (gt[v, r] dgh[v, r] + 1/2 dgt[r, r, v] gh[v] + gt[r, r] dlnOmega[[v + 1]] gh[v]),
      {r, 0, 3}, {v, 0, 3}];
  truncK[first + second, n]
];

(* Euler-Lagrange expression of (1/kappa^2) Int sqrt(-g) (R - 2 Lambda), Lambda = 3 H^2, with respect to the
   independent components psi_{ab} (a <= b), on explicit fields at x0, to order kappa^nmax:
     dS/dpsi_{ab} = -(1/kappa) sqrt(-g) Omega^2 (G^{ab} + Lambda g^{ab}) x (2 - delta_{ab}).
   Curvature conventions: R_{sv} = d_r Gamma^r_{vs} - d_v Gamma^r_{rs} + Gamma^r_{rl} Gamma^l_{vs} - Gamma^r_{vl} Gamma^l_{rs}. *)
EHField[fields_, x0_, nmax_] := Module[{at = Thread[X -> x0], g, gin, dg, Gam, GamAt, dGamAt, Ric, Rs, Gup, sqg, f = fields},
  g = Omega^2 (eta + kappa f);
  gin = truncK[Omega^-2 Sum[(-kappa)^k MatrixPower[eta . f, k] . eta, {k, 0, nmax + 1}], nmax + 1];
  dg = Table[D[g[[a, b]], X[[c]]], {a, 4}, {b, 4}, {c, 4}];
  Gam = Table[truncK[1/2 Sum[gin[[l, s]] (dg[[s, v, m]] + dg[[s, m, v]] - dg[[m, v, s]]), {s, 4}], nmax + 1],
    {l, 4}, {m, 4}, {v, 4}];
  GamAt = Gam /. at;
  dGamAt = Table[D[Gam[[l, m, v]], X[[c]]] /. at, {l, 4}, {m, 4}, {v, 4}, {c, 4}];
  Ric = Table[truncK[Sum[dGamAt[[r, v, s, r]] - dGamAt[[r, r, s, v]], {r, 4}] +
      Sum[GamAt[[r, r, l]] GamAt[[l, v, s]] - GamAt[[r, v, l]] GamAt[[l, r, s]], {r, 4}, {l, 4}], nmax + 1],
    {s, 4}, {v, 4}];
  gin = gin /. at;
  Rs = truncK[Sum[gin[[a, b]] Ric[[a, b]], {a, 4}, {b, 4}], nmax + 1];
  Gup = Table[truncK[Sum[gin[[a, c]] gin[[b, d]] Ric[[c, d]], {c, 4}, {d, 4}] - 1/2 gin[[a, b]] Rs + 3 H^2 gin[[a, b]],
      nmax + 1], {a, 4}, {b, 4}];
  sqg = truncK[(Omega^4 /. at) (Normal@Series[Sqrt[-Det[eta + z (f /. at)]], {z, 0, nmax + 1}] /. z -> kappa), nmax + 1];
  {Table[truncK[-sqg (Omega^2 /. at) Gup[[a, b]] (2 - KroneckerDelta[a, b]), nmax + 1]/kappa, {a, 4}, {b, 4}],
   Rs /. kappa -> 0}
];
