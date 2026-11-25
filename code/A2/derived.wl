(* ::Package:: *)
(* A2 -- external leg, effective Hubble constant, gauge independence, Schwinger-Keldysh signs and the one-loop
   tadpole of [BR] = hep-ph/9602316, Secs. 2.3, 2.5, 2.6, 2.9 and Table 1.
   Inputs: the free theory verified in A1 (lib/FreeTheory.wl), the Lagrangians of lib/Lagrangian.wl and the
   definitions (2.19), (2.20), (2.23), (1.4), (2.26). Printed results are used only for comparison.
   Run:  wolframscript -file derived.wl *)

here = DirectoryName[$InputFileName];
Get[FileNameJoin[{here, "..", "lib", "Core.wl"}]];
Get[FileNameJoin[{here, "..", "lib", "Lagrangian.wl"}]];
Get[FileNameJoin[{here, "..", "lib", "FreeTheory.wl"}]];
Get[FileNameJoin[{here, "printed_targets.wl"}]];
results = {};
rec[label_, expr_] := AppendTo[results, check[label, expr]];
section[s_] := Print["\n== ", s, " =="];
tt = Outer[Times, tL, tL];   (* t_mu t_nu = delta^0_mu delta^0_nu *)

(* ------------------------------------------------------------------------------------------------------------ *)
section["1. Amputated versus full 1-point function, (2.19)-(2.21)"];
Module[{psi, Dpsi, aD, cD},
  psi = AA[u] etabarL + CC[u] tt;
  Dpsi = Table[Sum[PA[[m, v, r, s]] DAop[psi[[r, s]]] + (PB[[m, v, r, s]] + PC[[m, v, r, s]]) DBop[psi[[r, s]]],
      {r, 4}, {s, 4}], {m, 4}, {v, 4}];
  aD = Dpsi[[2, 2]]; cD = Dpsi[[1, 1]];
  rec["D (A bar-eta + C t t) has the form a bar-eta + c t t", Flatten[Dpsi - (aD etabarL + cD tt)]];
  rec["a = -1/4 D_A[A - C]", aD + 1/4 DAop[AA[u] - CC[u]]];
  rec["c = 3/4 D_A[A - C] + D_C[C]", cD - (3/4 DAop[AA[u] - CC[u]] + DBop[CC[u]])];
  Print["      hence D_A[A - C] = -4a and D_C[C] = 3a + c; with A, C, A', C' = 0 at u = 1/H (interactions begin there)\n",
    "      this is (2.21): C = G_C[3a + c], A = -4 G_A[a] + G_C[3a + c]."]];

(* ------------------------------------------------------------------------------------------------------------ *)
section["2. Retarded Green's functions (2.22)"];
Module[{z, src},
  src = u^-4 (H u)^z;
  rec["D_A G_A[u^-4 (Hu)^z] = u^-4 (Hu)^z with (2.22a)", Simplify[DAop[printedGA[z]] - src, H > 0 && u > 0]];
  rec["(2.22a) vanishes with its first derivative at u = 1/H", Simplify[{printedGA[z], D[printedGA[z], u]} /. u -> 1/H, H > 0]];
  rec["D_C G_C[u^-4 (Hu)^z] = u^-4 (Hu)^z with (2.22b)", Simplify[DBop[printedGC[z]] - src, H > 0 && u > 0]];
  rec["(2.22b) vanishes with its first derivative at u = 1/H", Simplify[{printedGC[z], D[printedGC[z], u]} /. u -> 1/H, H > 0]];
  (* logarithmic sources u^-4 ln^n(Hu) = d^n/dz^n at z = 0; these are what the two-loop result needs *)
  Do[With[{gA = n! Coefficient[Normal@Series[printedGA[z], {z, 0, n}], z, n],
           gC = n! Coefficient[Normal@Series[printedGC[z], {z, 0, n}], z, n]},
      rec["G_A and G_C on u^-4 ln^" <> ToString[n] <> "(Hu): equation and initial conditions",
        Simplify[{DAop[gA] - u^-4 Log[H u]^n, DBop[gC] - u^-4 Log[H u]^n,
          gA /. u -> 1/H, D[gA, u] /. u -> 1/H, gC /. u -> 1/H, D[gC, u] /. u -> 1/H}, H > 0 && u > 0]]], {n, 0, 3}];
  (* the threshold: late-time (u -> 0+) behaviour *)
  Print["      late times: G_A[u^-4 (Hu)^z] -> ", Limit[printedGA[z], u -> 0, Assumptions -> z > 0], " for z > 0;  ",
    "G_A[u^-4] = ", Simplify[Normal@Series[printedGA[z], {z, 0, 0}]], " grows like ln(Hu)"]];

(* ------------------------------------------------------------------------------------------------------------ *)
section["3. Effective Hubble constant (2.23)-(2.24) and its linearization (2.32)"];
Module[{aOfU, dtdu, heff},
  (* (2.23): -dt^2 + a^2 dx^2 = Omega^2 {-(1 - C) du^2 + (1 + A) dx^2};  t grows as u falls *)
  aOfU = Omega Sqrt[1 + AA[u]];
  dtdu = -Omega Sqrt[1 - CC[u]];
  heff = D[Log[aOfU], u]/dtdu;   (* (1.4): H_eff = d ln a/dt *)
  rec["H_eff from (2.23) and (1.4) = (2.24)", Simplify[heff - printedHeff[AA[u], CC[u]], H > 0 && u > 0]];
  rec["linearization: delta H_eff = H {-1/2 u delta A' + 1/2 delta C}  (2.32)",
    Simplify[(D[printedHeff[s dA[u], s dC[u]], s] /. s -> 0) - H (-1/2 u dA'[u] + 1/2 dC[u])]]];

(* ------------------------------------------------------------------------------------------------------------ *)
section["4. Gauge independence of H_eff, (2.25)-(2.32)"];
Module[{dF, Ldelta, Jder, Jpr, Jsym, da, dc, z, phiZ, dA, dC},
  (* (2.27a): change of -1/2 eta^{mu nu} F_mu F_nu under F_mu -> F_mu + delta^0_mu Omega^-1 phi, linear part *)
  dF = {phi[u]/Omega, 0, 0, 0};
  Ldelta = Coefficient[Expand[-1/2 Sum[sg[m] (Fgf[[m + 1]] + s dF[[m + 1]])^2, {m, 0, 3}]], s, 1];
  rec["(2.27a): linear change of the gauge-fixing term = F_0 Omega^-1 phi", Expand[Ldelta - Fgf[[1]] phi[u]/Omega]];
  (* sources J^{ab} = dS/dpsi_{ab} (independent components) of (2.27a) and of the printed (2.27b) *)
  Jder = Table[D[Ldelta, ps[a, b]] - Sum[D[D[Ldelta, dps[a, b, c]], X[[c + 1]]], {c, 0, 3}], {a, 0, 3}, {b, 0, 3}];
  Jpr = Table[D[printedLdelta, ps[a, b]], {a, 0, 3}, {b, 0, 3}];
  rec["(2.27b) = (2.27a) up to a total derivative (same source J)", Simplify[Flatten[Jder - Jpr]]];
  (* response: S = 1/2 psi D psi + J psi  =>  (2 - delta_ab)(D psi)^{ab} = -J^{ab}  =>  D<kappa psi>_{ab} = -kappa J_ab *)
  Jsym = Table[sg[a] sg[b] Jder[[a + 1, b + 1]]/(2 - KroneckerDelta[a, b]), {a, 0, 3}, {b, 0, 3}];
  rec["the source has the form J = j_a bar-eta + j_c t t", Simplify[Flatten[Jsym - (Jsym[[2, 2]] etabarL + Jsym[[1, 1]] tt)]]];
  da = -kappa Jsym[[2, 2]]; dc = -kappa Jsym[[1, 1]];
  rec["derived delta a = -(printed (2.28) delta a)", Simplify[da + printedDa]];
  rec["derived delta c = -(printed (2.28) delta c)", Simplify[dc + printedDc]];
  Print["      => (2.28) has the overall sign reversed: delta a = -kappa/2 phi', delta c = -kappa/2 phi' - 2 kappa phi/u.\n",
    "         Each vertex carries i and amputation another i, so a one-vertex source gives i^2 = -1.\n",
    "         delta H_eff is linear in phi, so the conclusion delta H_eff = 0 is unaffected."];
  (* (2.30), (2.31) from (2.28) [printed sign] and the verified Green's functions; delta H_eff = 0 *)
  phiZ = printedPhi[z];
  rec["(2.29) obeys the initial condition phi(1/H) = 0", Simplify[phiZ /. u -> 1/H]];
  rec["(2.30a) from (2.28)", Simplify[(printedDa /. phi -> Function[uu, Evaluate[phiZ /. u -> uu]]) - printedDa30[z]]];
  rec["(2.30b) from (2.28)", Simplify[(printedDc /. phi -> Function[uu, Evaluate[phiZ /. u -> uu]]) - printedDc30[z]]];
  (* G applied to (2.30): delta a = kappa/2 (z-3) u^-4 (Hu)^z ; 3 delta a + delta c = kappa (2z - 4) u^-4 (Hu)^z - 2 kappa H^3/u,
     and H^3/u = u^-4 (Hu)^3 *)
  dC = kappa (2 z - 4) printedGC[z] - 2 kappa Limit[printedGC[w], w -> 3];
  dA = -4 kappa/2 (z - 3) printedGA[z] + dC;
  rec["(2.31a) = -4 G_A[delta a] + G_C[3 delta a + delta c]", Simplify[dA - printedDA31[z]]];
  rec["(2.31b) = G_C[3 delta a + delta c]", Simplify[dC - printedDC31[z]]];
  rec["delta H_eff = 0 for every z (and for either overall sign of (2.28))", Simplify[-1/2 u D[dA, u] + 1/2 dC]]];

(* ------------------------------------------------------------------------------------------------------------ *)
section["5. Schwinger-Keldysh variations (2.16) and Table 1"];
(* From the mode sums: <psi(x) psi(x')> = sum Psi(x) Psi*(x') goes as e^{-i k du}, sum Psi*(x) Psi(x') as e^{+i k du},
   du = u' - u (u decreases toward the future). A '-' field is later on the closed time path than any '+' field.
   Writing each variation as e^{-i k s}, the quantity of (2.14) becomes r^2 + (eps + i s)^2 (A1, normal part). *)
sOf[{"+", "+"}, du_] := Abs[du];    (* time ordered *)
sOf[{"+", "-"}, du_] := -du;        (* <psi-(x') psi+(x)> = sum Psi*(x) Psi(x') *)
sOf[{"-", "+"}, du_] := du;         (* <psi-(x) psi+(x')> = sum Psi(x) Psi*(x') *)
sOf[{"-", "-"}, du_] := -Abs[du];   (* anti time ordered *)
Do[With[{v = var},
    rec["(2.16) " <> StringJoin[v] <> ": printed factorization = r^2 + (eps + i s)^2",
      Simplify[{(printed216[v] - (rr^2 + (ep + I sOf[v, du])^2)) /. du -> dpos /. Abs[dpos] -> dpos,
                (printed216[v] - (rr^2 + (ep + I sOf[v, du])^2)) /. du -> -dpos /. Abs[-dpos] -> dpos}, dpos > 0]]],
  {var, Keys[printed216]}];
Module[{ord = {u -> 0, upr -> 1, upp -> 2}, derived},
  (* w: (x, x'), du = u' - u;  z: (x, x''), du = u'' - u;  y: (x', x''), du = u'' - u'; x is '+' *)
  derived[{v1_, v2_}] := {sOf[{"+", v1}, upr - u], sOf[{"+", v2}, upp - u], sOf[{v1, v2}, upp - upr]};
  Do[With[{v = var},
      rec["Table 1 row " <> StringJoin[v] <> " (u <= u' <= u'')",
        Simplify[derived[v] - printedTable1[v], u < upr < upp]]], {var, Keys[printedTable1]}]];
Module[{f},
  (* full per-mode integrand (normal + logarithm parts), times the real angular factor *)
  f[s_] := Exp[-ep k] (uu/(2 k) Exp[-I k s] + (1 + I k s)/(2 k^3) Exp[-I k s]);
  rec["(++) = (+-) when u' < u (x' later than x): s = |du| = -du", (f[Abs[du]] - f[-du]) /. du -> -dpos /. Abs[-dpos] -> dpos];
  rec["(+-) = (++)* when u <= u': f(-s) = f(s)* for real k, eps, s",
    Simplify[ComplexExpand[Conjugate[f[sv]]] - ComplexExpand[f[-sv]]]]];

(* ------------------------------------------------------------------------------------------------------------ *)
section["6. One-loop tadpole (Fig. 1): growth of the amputated 1-point function"];
(* D <kappa psi> = -kappa <E>, E^{ab} = dS_3/dpsi_{ab}; coincident products from the exact mode sums, symmetrized
   (real part); positive powers of eps dropped. Graviton loop (1a) and ghost loop (1b). *)
jetInfo[ps[a_, b_]] := {a, b, {}};
jetInfo[dps[a_, b_, c_]] := {a, b, {c}};
jetInfo[ddps[a_, b_, c_, d_]] := {a, b, Sort[{c, d}]};
jetInfo[gb[a_]] := {a, {}}; jetInfo[dgb[a_, c_]] := {a, {c}}; jetInfo[ddgb[a_, c_, d_]] := {a, Sort[{c, d}]};
jetInfo[gh[a_]] := {a, {}}; jetInfo[dgh[a_, c_]] := {a, {c}}; jetInfo[ddgh[a_, c_, d_]] := {a, Sort[{c, d}]};
coincM[w_, dx_, dxp_] := coincM[w, dx, dxp] = coinc[w, dx, dxp];
(* <X(x) Y(x)> for graviton jets X, Y: Re[ coinc(wN) TN + coinc(wL) TL ] *)
pairGG[X_, Y_] := Module[{i = jetInfo[X], j = jetInfo[Y]},
  ComplexExpand@Re[coincM[wN, i[[3]], j[[3]]] TNlow[[i[[1]] + 1, i[[2]] + 1, j[[1]] + 1, j[[2]] + 1]] +
    coincM[wL, i[[3]], j[[3]]] TLlow[[i[[1]] + 1, i[[2]] + 1, j[[1]] + 1, j[[2]] + 1]]]];
(* <omega-bar^a-jet(x) omega^b-jet(x)> = -<omega^b omega-bar^a> (Grassmann), <omega_b omega-bar_a> = wN eta + wL bar eta *)
pairGhost[Wb_, W_] := Module[{i = jetInfo[Wb], j = jetInfo[W], a, b},
  a = i[[1]]; b = j[[1]];
  -sg[a] sg[b] ComplexExpand@Re[coincM[wN, j[[2]], i[[2]]] eta[[b + 1, a + 1]] + coincM[wL, j[[2]], i[[2]]] etabarL[[b + 1, a + 1]]]];
expect2[E_, vars_, pairF_] := Module[{cr = CoefficientRules[E, vars]},
  Total[Function[r, Module[{pos = Flatten[Position[r[[1]], _?Positive]], js},
      js = Flatten[Table[ConstantArray[vars[[p]], r[[1, p]]], {p, pos}]];
      r[[2]] pairF @@ js]] /@ cr]];
TotDgh[e_, c_Integer] := TotD[e, c] +
  Sum[D[e, gb[a]] dgb[a, c] + D[e, gh[a]] dgh[a, c], {a, 0, 3}] +
  Sum[D[e, dgb[a, d]] ddgb[a, d, c] + D[e, dgh[a, d]] ddgh[a, d, c], {a, 0, 3}, {d, 0, 3}];
Module[{L3 = Coefficient[LinvJet[1], kappa, 1], Lg3 = Coefficient[LghostJet[1], kappa, 1], Eg, Egh, jg, jgb, jgh,
    oneG, oneGh, amp, report},
  jg = Join[psiVars, dpsiVars, ddpsiVars];
  jgb = Join[Table[gb[a], {a, 0, 3}], Union@Flatten@Table[dgb[a, c], {a, 0, 3}, {c, 0, 3}],
    Union@Flatten@Table[ddgb[a, c, d], {a, 0, 3}, {c, 0, 3}, {d, 0, 3}]];
  jgh = jgb /. {gb -> gh, dgb -> dgh, ddgb -> ddgh};
  Eg = Table[Expand[D[L3, ps[a, b]] - Sum[TotD[D[L3, dps[a, b, c]], c], {c, 0, 3}]], {a, 0, 3}, {b, a, 3}];
  Egh = Table[Expand[D[Lg3, ps[a, b]] - Sum[TotDgh[D[Lg3, dps[a, b, c]], c], {c, 0, 3}]], {a, 0, 3}, {b, a, 3}];
  oneG = Map[Simplify[expect2[#, jg, pairGG]] &, Eg, {2}];
  oneGh = Map[Simplify[expect2[#, Join[jgb, jgh], Function[{p, q}, If[MemberQ[jgb, p], pairGhost[p, q], pairGhost[q, p]]]]] &, Egh, {2}];
  (* amputated: D<kappa psi>_{ab} = -kappa E_sym, E_sym = E/(2 - delta); a = 11 component, c = 00 component *)
  amp[E_] := Module[{Es = Table[If[a <= b, E[[a + 1, b - a + 1]], E[[b + 1, a - b + 1]]] sg[a] sg[b]/(2 - KroneckerDelta[a, b]),
      {a, 0, 3}, {b, 0, 3}]},
    {Simplify[-kappa^2 Es[[2, 2]]], Simplify[-kappa^2 Es[[1, 1]]], Simplify[Flatten[Es - (Es[[2, 2]] etabarL + Es[[1, 1]] tt)]]}];
  report[name_, r_] := (
    rec[name <> ": isotropic form a bar-eta + c t t", r[[3]]];
    Print["      a(u) = ", Collect[Expand[r[[1]]], {eps, u}, Simplify]];
    Print["      c(u) = ", Collect[Expand[r[[2]]], {eps, u}, Simplify]];
    rec[name <> ": no power of 1/u beyond u^-2 (threshold for a late-time effect is u^-4)",
      If[Max[Exponent[Expand[{r[[1]], r[[2]]}] /. u -> 1/v, v]] <= 2, 0, 1]];
    rec[name <> ": no ln(Hu) (no undifferentiated logarithm survives)", If[FreeQ[Expand[{r[[1]], r[[2]]}], Log[w_] /; ! FreeQ[w, u]], 0, 1]]);
  report["graviton loop (Fig. 1a)", amp[oneG]];
  report["ghost loop (Fig. 1b)", amp[oneGh]];
];

(* ------------------------------------------------------------------------------------------------------------ *)
section["7. External leg applied to the printed amputated result (5.1): (5.2) and (5.3)"];
(* Only the leading logarithms are meaningful: ln^3 in A, ln^2 in C, (Ht)^2 = ln^2(Hu) in H_eff. *)
Get[FileNameJoin[{here, "..", "lib", "ExternalLeg.wl"}]];
Module[{lead, res},
  lead[e_, n_] := Coefficient[Expand[e] /. Log[H u] -> Lg /. u -> 0, Lg, n];   (* u -> 0 kills (Hu)^k terms *)
  res = Table[Module[{a = H^-2 Kf u^-4 printedNa[[i]] Log[H u]^2, c = H^-2 Kf u^-4 printedNc[[i]] Log[H u]^2, AC, dH},
      AC = fullFromAmputated[a, c];
      dH = -1/2 u D[AC[[1]], u] + 1/2 AC[[2]];   (* (2.32): first order in K *)
      {lead[AC[[1]], 3]/Kf, lead[AC[[2]], 2]/Kf, -lead[dH, 2]/Kf}], {i, 4}];
  Print["      per diagram (2a)-(2d): {A ln^3, C ln^2, H_eff bracket} = ", res];
  rec["(5.2a): ln^3 coefficients of A(u), with prefactor (kappa H/4 pi)^4", res[[All, 1]] - printedA3];
  Print["      FINDING: (5.2b) prints ", printedC2, "; G_C[3a + c] gives ", res[[All, 2]], " (twice the printed numbers)."];
  rec["(5.2b) printed numbers are exactly half of G_C[3a + c]", res[[All, 2]] - 2 printedC2];
  rec["(5.3a): H_eff bracket per diagram", res[[All, 3]] - printedHeffCoef];
  rec["(5.3b): total = 1/6", Total[res[[All, 3]]] - 1/6]];

Print["\nSUMMARY: ", Count[results, True], " PASS, ", Count[results, False], " FAIL"];
