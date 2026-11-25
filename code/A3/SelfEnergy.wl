(* ::Package:: *)
(* SelfEnergy.wl -- the one-loop graviton self-energy at non-coincident points, x' != x''.
   Definition ([BR-SE] hep-ph/9602317 (2.3), (2.8)): Gamma contains -1/2 Int psi Sigma psi, so
     Sigma^{ab,cd}(x';x'') = -i < T E^{ab}(x') E^{cd}(x'') >_connected,   E^{ab} = dS_3/dpsi_{ab},
   with E evaluated on the quantum fields (graviton loop) or E_gh = dS_gh^(3)/dpsi_{ab} (ghost loop).
   E is the Euler-Lagrange derivative of the cubic Lagrangian, so the external derivatives are already partially
   integrated onto everything at the same point, as in [BR-SE] (2.23).
   Writing E = q^T A q over jets q_J (field component and derivative), <(qAq)(q'Bq')>_c = 2 Tr(A P B P^T) with
   P_{JJ'} = <q_J(x') q_{J'}(x'')>; for ghosts E = omega-bar^T g omega and <E1 E2>_c = -Tr(g1 Q g2 R).
   Propagators: the forms (2.19) of [BR] (verified in A1), at x' != x'' with eps -> 0. Requires Core.wl,
   Lagrangian.wl, FreeTheory.wl. *)

(* coordinates of x' and x'' *)
X1 = {u1, xa1, xa2, xa3}; X2 = {u2, xb1, xb2, xb3};
dist2 = (xa1 - xb1)^2 + (xa2 - xb2)^2 + (xa3 - xb3)^2 - (u1 - u2)^2;
propN = H^2/(8 Pi^2) 2 u1 u2/dist2;           (* iDelta_N *)
propL = H^2/(8 Pi^2) lnH2x2[dist2];           (* iDelta_L, lnH2x2[z] = ln(H^2 z) *)
Derivative[1][lnH2x2] = (1/#) &;

(* derivative labels: {} , {c}, {c,d} with c <= d *)
derivLabels = Join[{{}}, Table[{c}, {c, 0, 3}], Flatten[Table[{c, d}, {c, 0, 3}, {d, c, 3}], 1]];
compLabels = Flatten[Table[{a, b}, {a, 0, 3}, {b, a, 3}], 1];
gJets = Flatten[Table[{cp, dl}, {cp, compLabels}, {dl, derivLabels}], 1];          (* 150 graviton jets *)
ghJets = Flatten[Table[{a, dl}, {a, 0, 3}, {dl, derivLabels}], 1];                  (* 60 ghost jets *)
jetSymbolG[{{a_, b_}, {}}] := ps[a, b];
jetSymbolG[{{a_, b_}, {c_}}] := dps[a, b, c];
jetSymbolG[{{a_, b_}, {c_, d_}}] := ddps[a, b, c, d];
jetSymbolGb[{a_, {}}] := gb[a]; jetSymbolGb[{a_, {c_}}] := dgb[a, c]; jetSymbolGb[{a_, {c_, d_}}] := ddgb[a, c, d];
jetSymbolGh[{a_, {}}] := gh[a]; jetSymbolGh[{a_, {c_}}] := dgh[a, c]; jetSymbolGh[{a_, {c_, d_}}] := ddgh[a, c, d];

(* scalar propagator derivatives F[f][D1, D2] = d'^D1 d''^D2 f *)
Fder[f_, d1_, d2_] := Module[{e = f}, Do[e = D[e, X1[[c + 1]]], {c, d1}]; Do[e = D[e, X2[[c + 1]]], {c, d2}]; e];

(* E as a symmetric quadratic form over graviton jets: A[[J,K]] *)
quadForm[E_, jets_, sym_] := Module[{n = Length[jets], vars = sym /@ jets, pos, cr, A},
  pos = AssociationThread[vars -> Range[n]];
  A = SparseArray[{}, {n, n}, 0];
  cr = CoefficientRules[E, vars];
  Do[With[{ix = Flatten[Position[r[[1]], _?Positive]]},
      Which[r[[2]] === 0, Null,   (* E identically zero *)
        Length[ix] == 1, A[[ix[[1]], ix[[1]]]] += r[[2]],
        True, A[[ix[[1]], ix[[2]]]] += r[[2]]/2; A[[ix[[2]], ix[[1]]]] += r[[2]]/2]], {r, cr}];
  A];
(* E_gh as a bilinear form g[[J (omega-bar jet), K (omega jet)]] *)
bilinForm[E_, jb_, jh_] := Module[{vb = jetSymbolGb /@ jb, vh = jetSymbolGh /@ jh, cr, g, pb, ph},
  pb = AssociationThread[vb -> Range[Length[vb]]]; ph = AssociationThread[vh -> Range[Length[vh]]];
  g = SparseArray[{}, {Length[vb], Length[vh]}, 0];
  cr = CoefficientRules[E, Join[vb, vh]];
  Do[With[{ix = Flatten[Position[r[[1]], _?Positive]]},
      If[r[[2]] =!= 0, g[[ix[[1]], ix[[2]] - Length[vb]]] += r[[2]]]], {r, cr}];
  g];

(* the cubic vertex derivative E^{ab} (independent components a <= b) and its ghost analogue, with Omega^2 *)
TotDgh[e_, c_Integer] := TotD[e, c] +
  Sum[D[e, gb[a]] dgb[a, c] + D[e, gh[a]] dgh[a, c], {a, 0, 3}] +
  Sum[D[e, dgb[a, d]] ddgb[a, d, c] + D[e, dgh[a, d]] ddgh[a, d, c], {a, 0, 3}, {d, 0, 3}];
vertexE[] := vertexE[] = Module[{L3 = Coefficient[LinvJet[1], kappa, 1]},
  Association@Table[{a, b} -> Expand[D[L3, ps[a, b]] - Sum[TotD[D[L3, dps[a, b, c]], c], {c, 0, 3}]], {a, 0, 3}, {b, a, 3}]];
vertexEgh[] := vertexEgh[] = Module[{Lg3 = Coefficient[LghostJet[1], kappa, 1]},
  Association@Table[{a, b} -> Expand[D[Lg3, ps[a, b]] - Sum[TotDgh[D[Lg3, dps[a, b, c]], c], {c, 0, 3}]], {a, 0, 3}, {b, a, 3}]];

(* Sigma^{abcd} (all upper, symmetric pairs) at a numerical point. pt = {u1 -> .., u2 -> .., xa1 -> .., ...}.
   Returns {Sigma array 4x4x4x4 as polynomial in Lg = ln(H^2 x^2), with kappa = 1}. *)
(* flat space: H -> 0 at fixed t, u = 1/H - t, so Omega -> 1, 1/u -> 0, H^2 u' u'' -> 1, iDelta_L -> 0 *)
flatLimit[e_] := Normal@Series[e /. u -> (1 - H tau)/H, {H, 0, 0}];
vertexEflat[] := vertexEflat[] = flatLimit /@ vertexE[];
vertexEghflat[] := vertexEghflat[] = flatLimit /@ vertexEgh[];
sigmaAtPoint[pt0_, opts___] := sigmaGen[pt0, propN, propL, vertexE[], vertexEgh[], opts];
sigmaFlatAtPoint[pt0_, opts___] := sigmaGen[pt0, 1/(4 Pi^2 dist2), 0, vertexEflat[], vertexEghflat[], opts];
sigmaGen[pt0_, pN_, pL_, Egr_, Egh_, opts___] := Module[{pt = Append[pt0, H -> 1], FN, FL, P, Q, R, res,
    ghostOn = ! MemberQ[{opts}, "noGhost"], gravOn = ! MemberQ[{opts}, "noGraviton"], A1, A2, g1, g2, nc = Length[compLabels]},
  FN = Association@Flatten@Table[{d1, d2} -> (Fder[pN, d1, d2] /. pt), {d1, derivLabels}, {d2, derivLabels}];
  FL = Association@Flatten@Table[{d1, d2} -> (Fder[pL, d1, d2] /. lnH2x2[_] -> Lg /. pt), {d1, derivLabels}, {d2, derivLabels}];
  (* graviton jet propagator matrix <q_J(x') q_J'(x'')> = TN F_N - TL F_L (lower indices) *)
  P = Table[With[{c1 = J[[1]], c2 = K[[1]]},
      TNlow[[c1[[1]] + 1, c1[[2]] + 1, c2[[1]] + 1, c2[[2]] + 1]] FN[{J[[2]], K[[2]]}] -
      TLlow[[c1[[1]] + 1, c1[[2]] + 1, c2[[1]] + 1, c2[[2]] + 1]] FL[{J[[2]], K[[2]]}]], {J, gJets}, {K, gJets}];
  (* ghosts, upper indices: Q[[K,J]] = <omega^K(x') omega-bar^J(x'')>, R[[K,J]] = <omega^K(x'') omega-bar^J(x')> *)
  Q = Table[sg[K[[1]]] sg[J[[1]]] (eta[[K[[1]] + 1, J[[1]] + 1]] FN[{K[[2]], J[[2]]}] -
        etabarL[[K[[1]] + 1, J[[1]] + 1]] FL[{K[[2]], J[[2]]}]), {K, ghJets}, {J, ghJets}];
  R = Table[sg[K[[1]]] sg[J[[1]]] (eta[[K[[1]] + 1, J[[1]] + 1]] FN[{J[[2]], K[[2]]}] -
        etabarL[[K[[1]] + 1, J[[1]] + 1]] FL[{J[[2]], K[[2]]}]), {K, ghJets}, {J, ghJets}];
  A1 = Association@Table[p -> (quadForm[Egr[p] /. u -> u1 /. pt, gJets, jetSymbolG]), {p, compLabels}];
  A2 = Association@Table[p -> (quadForm[Egr[p] /. u -> u2 /. pt, gJets, jetSymbolG]), {p, compLabels}];
  g1 = Association@Table[p -> (bilinForm[Egh[p] /. u -> u1 /. pt, ghJets, ghJets]), {p, compLabels}];
  g2 = Association@Table[p -> (bilinForm[Egh[p] /. u -> u2 /. pt, ghJets, ghJets]), {p, compLabels}];
  res = Table[
    With[{p = compLabels[[i]], q = compLabels[[j]]},
      Expand[(If[gravOn, -I 2 Tr[A1[p] . P . A2[q] . Transpose[P]], 0] +
          If[ghostOn, -I (-Tr[g1[p] . Q . g2[q] . R]), 0])/((2 - KroneckerDelta @@ p) (2 - KroneckerDelta @@ q))]],
    {i, nc}, {j, nc}];
  Table[res[[Position[compLabels, Sort[{a, b}]][[1, 1]], Position[compLabels, Sort[{c, d}]][[1, 1]]]],
    {a, 0, 3}, {b, 0, 3}, {c, 0, 3}, {d, 0, 3}]
];

(* Table 3 of [BR-SE]: the 21 tensor factors, each pair (alpha beta), (rho sigma) symmetrized with unit weight.
   xv = x^mu = (x' - x'')^mu (upper), t^mu = (1, 0, 0, 0). *)
symAB[f_] := Table[1/4 (f[a, b, c, d] + f[b, a, c, d] + f[a, b, d, c] + f[b, a, d, c]), {a, 4}, {b, 4}, {c, 4}, {d, 4}];
tensorBasis[xv_] := Module[{e = eta, t = tU, x = xv},
  symAB /@ {
    e[[#1, #2]] e[[#3, #4]] &,            (* 1  eta^ab eta^rs *)
    e[[#1, #3]] e[[#4, #2]] &,            (* 2  eta^a(r eta^s)b *)
    e[[#1, #2]] t[[#3]] t[[#4]] &,        (* 3  eta^ab t^r t^s *)
    t[[#1]] t[[#2]] e[[#3, #4]] &,        (* 4  t^a t^b eta^rs *)
    e[[#1, #2]] t[[#3]] x[[#4]] &,        (* 5  eta^ab t^(r x^s) *)
    t[[#1]] x[[#2]] e[[#3, #4]] &,        (* 6  t^(a x^b) eta^rs *)
    e[[#1, #2]] x[[#3]] x[[#4]] &,        (* 7  eta^ab x^r x^s *)
    x[[#1]] x[[#2]] e[[#3, #4]] &,        (* 8  x^a x^b eta^rs *)
    t[[#1]] e[[#2, #3]] t[[#4]] &,        (* 9  t^(a eta^b)(r t^s) *)
    t[[#1]] e[[#2, #3]] x[[#4]] &,        (* 10 t^(a eta^b)(r x^s) *)
    x[[#1]] e[[#2, #3]] t[[#4]] &,        (* 11 x^(a eta^b)(r t^s) *)
    x[[#1]] e[[#2, #3]] x[[#4]] &,        (* 12 x^(a eta^b)(r x^s) *)
    t[[#1]] t[[#2]] t[[#3]] t[[#4]] &,    (* 13 t^a t^b t^r t^s *)
    t[[#1]] t[[#2]] t[[#3]] x[[#4]] &,    (* 14 t^a t^b t^(r x^s) *)
    t[[#1]] x[[#2]] t[[#3]] t[[#4]] &,    (* 15 t^(a x^b) t^r t^s *)
    t[[#1]] t[[#2]] x[[#3]] x[[#4]] &,    (* 16 t^a t^b x^r x^s *)
    x[[#1]] x[[#2]] t[[#3]] t[[#4]] &,    (* 17 x^a x^b t^r t^s *)
    t[[#1]] x[[#2]] t[[#3]] x[[#4]] &,    (* 18 t^(a x^b) t^(r x^s) *)
    t[[#1]] x[[#2]] x[[#3]] x[[#4]] &,    (* 19 t^(a x^b) x^r x^s *)
    x[[#1]] x[[#2]] t[[#3]] x[[#4]] &,    (* 20 x^a x^b t^(r x^s) *)
    x[[#1]] x[[#2]] x[[#3]] x[[#4]] &     (* 21 x^a x^b x^r x^s *)
  }];
(* decompose a 4-index array into the 21 tensors; returns {coefficients, residual} *)
decompose[S_, xv_] := Module[{B = tensorBasis[xv], c, sol, eqs},
  eqs = Flatten[S - Sum[c[i] B[[i]], {i, 21}]];
  sol = Solve[Thread[eqs == 0], Table[c[i], {i, 21}]];
  If[sol === {}, {$Failed, eqs}, {Table[c[i], {i, 21}] /. sol[[1]], 0}]
];
