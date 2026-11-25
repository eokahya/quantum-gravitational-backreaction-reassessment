(* ::Package:: *)
(* A3 -- the one-loop graviton self-energy at x' != x'' ([BR-SE] = hep-ph/9602317; the inner loop of the 3-3-3
   diagrams of [BR]). Method (independent of [BR-SE]'s partial vertex tables and FeynCalc reduction):
     Sigma^{ab,cd}(x';x'') = -i < T E^{ab}(x') E^{cd}(x'') >_c,  E^{ab} = dS_3/dpsi_{ab},
   computed with our own cubic graviton and ghost interactions (A1) and the propagators (2.19) of [BR-SE],
   in exact rational arithmetic at points (u', u'', x' - x''), then decomposed on the 21 tensors of Table 3.
   Printed results (Tables 4a, 4b, (3.4)-(3.15), (4.8), (4.12)-(4.14), (4.22)) are used only for comparison.
   Run:  wolframscript -file derived.wl   (about 8 minutes) *)

here = DirectoryName[$InputFileName];
Get[FileNameJoin[{here, "..", "lib", "Core.wl"}]];
Get[FileNameJoin[{here, "..", "lib", "Lagrangian.wl"}]];
Get[FileNameJoin[{here, "..", "lib", "FreeTheory.wl"}]];
Get[FileNameJoin[{here, "SelfEnergy.wl"}]];
Get[FileNameJoin[{here, "printed_targets.wl"}]];
results = {};
rec[label_, expr_] := AppendTo[results, check[label, expr]];
section[s_] := Print["\n== ", s, " =="];
pref = -I/(2^6 Pi^4);   (* -i kappa^2/(2^6 pi^4) with kappa = 1 *)
xvOf[pt_] := {u1 - u2, xa1 - xb1, xa2 - xb2, xa3 - xb3} /. pt;

(* ------------------------------------------------------------------------------------------------------------ *)
section["1. Self-energy at x' != x'' versus Tables 4a and 4b"];
points = {
  {"spacelike, x along axis 1", {u1 -> 3/7, u2 -> 2/9, xa1 -> 5/3, xa2 -> 0, xa3 -> 0, xb1 -> 0, xb2 -> 0, xb3 -> 0}},
  {"spacelike, general direction", {u1 -> 5/11, u2 -> 7/13, xa1 -> 2/3, xa2 -> -1/5, xa3 -> 3/7, xb1 -> 1/8, xb2 -> 0, xb3 -> -1/9}},
  {"timelike", {u1 -> 4/5, u2 -> 1/6, xa1 -> 1/3, xa2 -> 0, xa3 -> 0, xb1 -> 0, xb2 -> 0, xb3 -> 0}},
  {"spacelike, u' < u''", {u1 -> 1/3, u2 -> 9/10, xa1 -> 3/2, xa2 -> 1/2, xa3 -> 0, xb1 -> 0, xb2 -> 0, xb3 -> 0}}};
Do[Module[{name = p[[1]], pt = p[[2]], S, cs, ours, pr, a0, b0, s0},
    S = sigmaAtPoint[pt];
    {cs, res} = decompose[S, xvOf[pt]];
    rec[name <> ": Sigma is a combination of the 21 tensors of Table 3", If[cs === $Failed, 1, 0]];
    ours = Expand[cs/pref];
    {a0, b0, s0} = {u1, u2, dist2} /. pt;
    pr = printedT4a[a0, b0, s0] + Lg printedT4b[a0, b0, s0];
    rec[name <> ": no ln^2(H^2 x^2) terms", Coefficient[ours, Lg, 2]];
    rec[name <> ": log-free coefficients = Table 4a (21 entries)", Coefficient[ours - pr, Lg, 0]];
    rec[name <> ": ln(H^2 x^2) coefficients = Table 4b (21 entries)", Coefficient[ours - pr, Lg, 1]];
    If[name == "spacelike, x along axis 1", S1 = S; pt1 = pt]],
  {p, points}];

(* ------------------------------------------------------------------------------------------------------------ *)
section["2. Reflection symmetry Sigma^{ab cd}(x'; x'') = Sigma^{cd ab}(x''; x')"];
Module[{ptSwap, S2},
  ptSwap = {u1 -> (u2 /. pt1), u2 -> (u1 /. pt1), xa1 -> (xb1 /. pt1), xa2 -> (xb2 /. pt1), xa3 -> (xb3 /. pt1),
    xb1 -> (xa1 /. pt1), xb2 -> (xa2 /. pt1), xb3 -> (xa3 /. pt1)};
  S2 = sigmaAtPoint[ptSwap];
  rec["our Sigma at a point and at the reflected point (all 256 components)", Flatten[S1 - Transpose[S2, {3, 4, 1, 2}]]]];
(* the same property of the printed tables, as functions *)
Module[{xs = {x0, xx1, xx2, xx3}, Sf, Sr},
  Sf[a_, b_, xv_] := Module[{s = xv . eta . xv, B = tensorBasis[xv]},
    Sum[(printedT4a[a, b, s][[i]] + Lg printedT4b[a, b, s][[i]]) B[[i]], {i, 21}]];
  rec["Tables 4a, 4b: reflection pairs (3,4), (5,6), (7,8), (10,11), (14,15), (16,17), (19,20) consistent",
    Flatten[Simplify[Sf[aa, bb, xs] - Transpose[Sf[bb, aa, -xs], {3, 4, 1, 2}]]]]];

(* ------------------------------------------------------------------------------------------------------------ *)
section["3. Flat-space limit (3.1)-(3.6) and Capper's result (3.10)-(3.15), (4.22)"];
(* (3.4): coefficients of tensors 1, 2, 7, 8, 12, 21 *)
printedFlat[s_] := Module[{c = ConstantArray[0, 21]},
  c[[1]] = 288/s^4; c[[2]] = 720/s^4; c[[7]] = -832/s^5; c[[8]] = -832/s^5; c[[12]] = -3712/s^5; c[[21]] = 5376/s^6; c];
Module[{pt = points[[2, 2]], S, cs},
  S = sigmaFlatAtPoint[pt];
  cs = decompose[S, xvOf[pt]][[1]];
  rec["our flat-space self-energy (Omega = 1, 1/u -> 0, iDelta = TN/(4 pi^2 x^2)) = (3.4)",
    Expand[cs/pref - printedFlat[dist2 /. pt]]]];
Module[{lim, T4a, T4b},
  (* H -> 0 at fixed t: u = 1/H - t, so u'/u'' -> 1 and 1/u -> 0 *)
  lim[e_] := Limit[e /. {aa -> 1/h - t1, bb -> 1/h - t2}, h -> 0];
  T4a = lim /@ printedT4a[aa, bb, ss];
  T4b = lim /@ printedT4b[aa, bb, ss];
  rec["flat limit of Table 4a = (3.4)", Simplify[T4a - printedFlat[ss]]];
  rec["flat limit of Table 4b vanishes (the logarithm terms cancel)", Simplify[T4b]];
  (* how fast: H ln(H) behaviour of the log coefficients *)
];
Module[{xs = {x0, xx1, xx2, xx3}, d, dU, box, inv4, sym4, lhs, rhs, s, tens, Ops, flat34, capperOp},
  d[e_, m_] := D[e, xs[[m]]];
  dU[e_, m_] := Sum[eta[[m, n]] d[e, n], {n, 4}];            (* d^mu *)
  box[e_] := Sum[eta[[m, m]] D[e, {xs[[m]], 2}], {m, 4}];
  s = xs . eta . xs; inv4 = 1/s^2;
  rec["(3.5a): 1/x^8 = (1/192) d^4 (1/x^4)", Simplify[1/s^4 - 1/192 box[box[inv4]]]];
  rec["(3.5b): x^m x^n/x^10 = [(1/384) d^m d^n d^2 + (1/1536) eta^mn d^4](1/x^4)",
    Simplify[Flatten@Table[xs[[m]] xs[[n]]/s^5 -
       (1/384 dU[dU[box[inv4], n], m] + 1/1536 eta[[m, n]] box[box[inv4]]), {m, 4}, {n, 4}]]];
  (* normalized average over the 24 permutations of the index positions (Permutations[] of a list with repeated
     entries would return only the distinct ones) *)
  sym4[f_] := Table[1/24 Total[f @@@ ({m, n, r, q}[[#]] & /@ Permutations[Range[4]])], {m, 4}, {n, 4}, {r, 4}, {q, 4}];
  rec["(3.5c): x^4/x^12 = [(1/1920) d^4 + (1/640) eta^(mn d^r d^s) d^2 + (1/5120) eta^(mn eta^rs) d^4](1/x^4)",
    Simplify[Flatten[Table[xs[[m]] xs[[n]] xs[[r]] xs[[q]]/s^6, {m, 4}, {n, 4}, {r, 4}, {q, 4}] -
       (1/1920 Table[dU[dU[dU[dU[inv4, q], r], n], m], {m, 4}, {n, 4}, {r, 4}, {q, 4}] +
        1/640 sym4[Function[{m, n, r, q}, eta[[m, n]] dU[dU[box[inv4], q], r]]] +
        1/5120 sym4[Function[{m, n, r, q}, eta[[m, n]] eta[[r, q]] box[box[inv4]]]])]]];
  (* (3.4) and (3.6) as explicit tensors (overall -i kappa^2 stripped) *)
  tens = tensorBasis[xs];
  flat34 = 1/2^6/Pi^4 Sum[printedFlat[s][[i]] tens[[i]], {i, 21}];
  (* operator form, pair-symmetrized: c1 eta eta d^4 + c2 eta(eta) d^4 + c3 [eta d d + d d eta] d^2 + c4 d(eta)d d^2 + c5 dddd *)
  capperOp[c_] := Module[{dd4 = Table[dU[dU[dU[dU[inv4, q], r], n], m], {m, 4}, {n, 4}, {r, 4}, {q, 4}],
      dd2 = Table[dU[dU[box[inv4], n], m], {m, 4}, {n, 4}], b2 = box[box[inv4]]},
    Table[1/4 Sum[c[[1]] eta[[m1, n1]] eta[[r1, q1]] b2 + c[[2]] eta[[m1, r1]] eta[[q1, n1]] b2 +
         c[[3]] (eta[[m1, n1]] dd2[[r1, q1]] + dd2[[m1, n1]] eta[[r1, q1]]) + c[[4]] eta[[n1, r1]] dd2[[m1, q1]] +
         c[[5]] dd4[[m1, n1, r1, q1]],
        {pp, {{m, n, r, q}, {n, m, r, q}, {m, n, q, r}, {n, m, q, r}}}, {m1, {pp[[1]]}}, {n1, {pp[[2]]}}, {r1, {pp[[3]]}}, {q1, {pp[[4]]}}],
      {m, 4}, {n, 4}, {r, 4}, {q, 4}]];
  (* (3.6): -i kappa^2/(60 (2pi)^4) {23/2 eta eta d^4 + 61/2 eta(eta) d^4 - 23/2 [..] d^2 - 61 d(eta)d d^2 + 42 dddd} (1/x^4) *)
  rec["(3.6) = (3.4) via (3.5)", Simplify[Flatten[flat34 - 1/(60 (2 Pi)^4) capperOp[{23/2, 61/2, -23/2, -61, 42}]]]];
  (* Capper (3.10)-(3.15): D -> 4 limit of (3.15a) with (3.11) *)
  Module[{T1, T2, T3, T4, T5, Dd, pre, cap},
    T1[Dd_] := 9/16 Dd^4 - 21/16 Dd^3 - 9/8 Dd^2;
    T2[Dd_] := 1/(Dd - 2) (9/16 Dd^5 - 39/16 Dd^4 - 25/8 Dd^3 + 123/8 Dd^2 + 33/4 Dd - 8);
    T3[Dd_] := 1/(Dd - 2) (1/4 Dd^4 + 17/16 Dd^3 - 97/16 Dd^2 - 17/8 Dd + 4);
    T4[Dd_] := 1/(Dd - 2) (-9/16 Dd^5 + 43/16 Dd^4 + 15/8 Dd^3 - 119/8 Dd^2 - 25/4 Dd + 8);
    T5[Dd_] := -T3[Dd];
    pre = Limit[Gamma[(Dd - 2)/2]^2/(2^6 Pi^Dd (Dd^2 - 1)), Dd -> 4];
    (* (3.15a) at D = 4; the operator structure is the same as capperOp with
       {T2, 2 T3, T4, 4 T5, T1} on {eta eta d^4, eta(eta) d^4, [..] d^2, d(eta)d d^2, dddd} *)
    cap = pre capperOp[{T2[4], 2 T3[4], T4[4], 4 T5[4], T1[4]}];
    rec["(3.15a) at D = 4 with Capper's T_i(D) of (3.11) = (3.15b) = (3.6) = (3.4)", Simplify[Flatten[flat34 - cap]]];
    rec["(4.22a): T1 + T2 + T3 + 2 T4 + 3 T5 = 0 for all D", Simplify[T1[Dd] + T2[Dd] + T3[Dd] + 2 T4[Dd] + 3 T5[Dd]]];
    rec["(4.22b): T3 + T5 = 0", Simplify[T3[Dd] + T5[Dd]]]]];

(* ------------------------------------------------------------------------------------------------------------ *)
section["4. Ward identity (4.6)-(4.14)"];
Module[{iDA, iDB, d1, d2, x1v = X1, x2v = X2, TA, TB, TC, prop, Fop, lhs, rhs, tb, t},
  iDB = propN; iDA = propN - propL;
  (* (4.9): i Delta = iDelta_A T^A + iDelta_B (T^B + T^C) equals (2.15a) *)
  TA = TLlow;
  TB = Table[-1/4 (tL[[a]] etabarL[[b, c]] tL[[d]] + tL[[a]] etabarL[[b, d]] tL[[c]] + tL[[b]] etabarL[[a, c]] tL[[d]] +
       tL[[b]] etabarL[[a, d]] tL[[c]]) 4, {a, 4}, {b, 4}, {c, 4}, {d, 4}];
  TC = Table[(tL[[a]] tL[[b]] + etabarL[[a, b]]) (tL[[c]] tL[[d]] + etabarL[[c, d]]), {a, 4}, {b, 4}, {c, 4}, {d, 4}];
  rec["(4.9b-d): T^A = T_L and T^B + T^C = T_N - T_L", Flatten[{TA - TLlow, TB + TC - (TNlow - TLlow)}]];
  (* (4.8): scalar kinetic operators at x' *)
  d1[e_, m_] := D[e, x1v[[m]]]; d2[e_, m_] := D[e, x2v[[m]]];
  Module[{bx = Sum[eta[[m, m]] D[#, {x1v[[m]], 2}], {m, 4}] &, Om1 = 1/(H u1)},
    rec["(4.8a): D_A = Omega^2 (d^2 + (2/u) d_0) annihilates iDelta_A", Simplify[Om1^2 (bx[iDA] + 2/u1 D[iDA, u1])]];
    rec["Omega (d^2) Omega = Omega^2 (d^2 + (2/u) d_0 - 2/u^2) annihilates iDelta_B",
      Simplify[Om1^2 (bx[iDB] + 2/u1 D[iDB, u1] - 2/u1^2 iDB)]];
    Print["      (4.8b) prints D_B = Omega^2 d^2; on iDelta_B it gives ", Simplify[Om1^2 bx[iDB]] // Short, " (not zero)"]];
  (* (4.12a-c) *)
  rec["(4.12a): d'_0 iDelta_A = -(d''_0 - 2/u'') iDelta_B", Simplify[D[iDA, u1] + (D[iDB, u2] - 2/u2 iDB)]];
  rec["(4.12b): (d'_0 - 2/u') iDelta_B = -d''_0 iDelta_A", Simplify[(D[iDB, u1] - 2/u1 iDB) + D[iDA, u2]]];
  rec["(4.12c): (d'_0 - 1/u') iDelta_B = -(d''_0 - 1/u'') iDelta_B", Simplify[(D[iDB, u1] - iDB/u1) + (D[iDB, u2] - iDB/u2)]];
  (* (4.13): Omega'^-1 F'_mu^{ab} i[ab Delta rs](x'; x''), F of (4.5a) = (2.5) *)
  prop = Table[iDA TA[[a, b, c, d]] + iDB (TB[[a, b, c, d]] + TC[[a, b, c, d]]), {a, 4}, {b, 4}, {c, 4}, {d, 4}];
  lhs = Table[Sum[eta[[r, r]] d1[prop[[mu, r, c, dd]], r], {r, 4}] - 1/2 d1[Sum[eta[[r, r]] prop[[r, r, c, dd]], {r, 4}], mu] +
      2/u1 Sum[eta[[r, r]] prop[[mu, r, c, dd]] tL[[r]], {r, 4}], {mu, 4}, {c, 4}, {dd, 4}];
  rhs = Table[-(etabarL[[mu, c]] d2[iDA, dd] + etabarL[[mu, dd]] d2[iDA, c]) +
      2 tL[[mu]] (1/2 (tL[[c]] d2[iDB, dd] + tL[[dd]] d2[iDB, c]) - 1/u2 eta[[c, dd]] iDB), {mu, 4}, {c, 4}, {dd, 4}];
  rec["(4.13c): the gauge operator reflects through the propagator", Simplify[Flatten[lhs - rhs]]];
];
(* (4.14) on the self-energy: (eta_{mu a} d'_b - t_mu eta_ab/u')(eta_{nu r} d''_s - t_nu eta_rs/u'') Sigma^{ab rs} = 0 *)
wardResidual[c4a_, c4b_, pt_] := Module[{xv = X1 - X2, s = dist2, B, Sig, W1, W2},
  B = tensorBasis[xv];
  Sig = Sum[(c4a[u1, u2, s][[i]] + lnH2x2[s] c4b[u1, u2, s][[i]]) B[[i]], {i, 21}];
  (* first leg: W1[mu, r, s] = d'_b Sigma_mu^{b rs} - t_mu eta_ab Sigma^{ab rs}/u' *)
  W1 = Table[Sum[eta[[mu, mu]] D[Sig[[mu, b, r, q]], X1[[b]]], {b, 4}] -
      tL[[mu]]/u1 Sum[eta[[a, a]] Sig[[a, a, r, q]], {a, 4}], {mu, 4}, {r, 4}, {q, 4}];
  W2 = Table[Sum[eta[[nu, nu]] D[W1[[mu, nu, q]], X2[[q]]], {q, 4}] -
      tL[[nu]]/u2 Sum[eta[[r, r]] W1[[mu, r, r]], {r, 4}], {mu, 4}, {nu, 4}];
  Expand[Flatten[W2] /. lnH2x2[_] -> Lg /. Append[pt, H -> 1]]
];
Do[rec["(4.14) holds for the self-energy (= Tables 4a, 4b) at point " <> ToString[k],
    wardResidual[printedT4a, printedT4b, points[[k, 2]]]], {k, {1, 2, 3}}];
Module[{bad = printedT4a[##] + {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1/#3^3, 0, 0, 0, 0, 0, 0, 0, 0, 0} &},
  Print[If[Union[wardResidual[bad, printedT4b, points[[2, 2]]]] =!= {0}, "PASS  ", "FAIL  "],
    "negative control: changing one coefficient of tensor 12 by 1/x^6 violates (4.14)"]];

Print["\nSUMMARY: ", Count[results, True], " PASS, ", Count[results, False], " FAIL"];
