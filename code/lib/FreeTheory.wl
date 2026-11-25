(* ::Package:: *)
(* FreeTheory.wl -- the free pseudo-graviton and ghost theory of [BR], as verified in task A1
   (code/A1/derived.wl): kinetic operator (2.7), propagator tensor factors (2.15) and the exact mode-sum form of the
   Wightman functions (2.11)-(2.12a). Requires Core.wl. *)

dbar[m_, r_] := KroneckerDelta[m, r] + tL[[m + 1]] tU[[r + 1]];   (* bar delta_m^r *)
etabarL = eta + Outer[Times, tL, tL];                              (* bar eta_{mu nu} *)
etabarU = eta + Outer[Times, tU, tU];                              (* bar eta^{mu nu} *)

(* kinetic operator (2.7): D = PA D_A + (PB + PC) D_B, mixed indices P[[m,v,r,s]] = P_{mv}^{rs} *)
symPairT[f_] := Table[1/2 (f[m, v, r, s] + f[m, v, s, r]), {m, 0, 3}, {v, 0, 3}, {r, 0, 3}, {s, 0, 3}];
PA = symPairT[Function[{m, v, r, s}, 1/2 dbar[m, r] dbar[v, s] - 1/4 eta[[m + 1, v + 1]] eta[[r + 1, s + 1]] -
    1/2 tL[[m + 1]] tL[[v + 1]] tU[[r + 1]] tU[[s + 1]]]];
PB = symPairT[Function[{m, v, r, s}, -1/2 (tL[[m + 1]] dbar[v, r] + tL[[v + 1]] dbar[m, r]) tU[[s + 1]]]];
PC = symPairT[Function[{m, v, r, s}, tL[[m + 1]] tL[[v + 1]] tU[[r + 1]] tU[[s + 1]]]];
dalem[ff_] := -D[ff, {u, 2}] + D[ff, {x1, 2}] + D[ff, {x2, 2}] + D[ff, {x3, 2}];
DAop[ff_] := Omega (dalem[Omega ff] + 2/u^2 Omega ff);   (* massless minimally coupled scalar *)
DBop[ff_] := Omega dalem[Omega ff];                     (* conformally coupled scalar, D_B = D_C *)

(* propagator tensor factors, all indices lower: <psi_ab psi_cd> = iDelta_N TN - iDelta_L TL (2.15a) *)
TNlow = Table[eta[[a, c]] eta[[b, d]] + eta[[a, d]] eta[[b, c]] - eta[[a, b]] eta[[c, d]], {a, 4}, {b, 4}, {c, 4}, {d, 4}];
TLlow = Table[etabarL[[a, c]] etabarL[[b, d]] + etabarL[[a, d]] etabarL[[b, c]] - 2 etabarL[[a, b]] etabarL[[c, d]],
  {a, 4}, {b, 4}, {c, 4}, {d, 4}];
(* ghost: <omega_a omega-bar_b> = iDelta_N eta_ab - iDelta_L bar eta_ab (2.15b) *)

(* Exact mode-sum Wightman functions (x on the left, x' = (up1, y1, y2, y3) on the right), from (2.9)-(2.11):
     <psi_ab(x) psi_cd(x')> = Int_{k>H} d^3k/(2pi)^3 e^{-eps k} e^{i kv.(x - x')} e^{i k (u - u')} H^2/(2k)
                              { u u' TN_abcd + [(i/k)(u' - u) + 1/k^2] TL_abcd },
   the second bracket being the extra part of the A-mode functions (1 + i/(k u)). The ghost Wightman function has
   eta_ab in place of TN and bar eta_ab in place of TL. kv = (k1, k2, k3), kk = |kv|. *)
xp = {up1, y1, y2, y3};
kv = {k1, k2, k3};
planeWave = Exp[I kv . ({x1, x2, x3} - {y1, y2, y3})] Exp[I kk (u - up1)];
wN = H^2/(2 kk) u up1;
wL = H^2/(2 kk) (I/kk (up1 - u) + 1/kk^2);

(* coincidence limit of derivatives of e^{-eps k} planeWave (wN or wL), averaged over directions and integrated over
   k > H; positive powers of eps are dropped. dx, dxp: lists of coordinate indices 0..3 differentiated at x and x'. *)
(* <khat_1^a khat_2^b khat_3^c> over the unit sphere = (a-1)!! (b-1)!! (c-1)!!/(a+b+c+1)!! for even a, b, c *)
sphereAvg[e_] := Total[Function[r, With[{a = r[[1, 1]], b = r[[1, 2]], c = r[[1, 3]]},
     If[EvenQ[a] && EvenQ[b] && EvenQ[c], r[[2]] kk^(a + b + c) (a - 1)!! (b - 1)!! (c - 1)!!/(a + b + c + 1)!!, 0]]] /@
   CoefficientRules[Expand[e], {k1, k2, k3}]];
radialInt[e_] := Module[{ex = Expand[e kk^2/(2 Pi^2)], terms},
  If[ex === 0, Return[0]];
  terms = If[Head[ex] === Plus, List @@ ex, {ex}];
  Total[Function[t, Module[{n = Exponent[t, kk], c = t /. kk -> 1},
      c Normal@Series[Gamma[n + 1, H eps]/eps^(n + 1), {eps, 0, 0}]]] /@ terms]
];
coinc[w_, dx_List, dxp_List] := Module[{e = w planeWave},
  Do[e = D[e, X[[c + 1]]], {c, dx}];
  Do[e = D[e, xp[[c + 1]]], {c, dxp}];
  e = e /. {up1 -> u, y1 -> x1, y2 -> x2, y3 -> x3};
  radialInt[sphereAvg[Simplify[e]]]
];
