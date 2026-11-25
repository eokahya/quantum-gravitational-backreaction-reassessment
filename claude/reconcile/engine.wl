(* ::Package:: *)
(* engine.wl -- pointwise evaluation of the YTW26 operator form at separated points.

   -i[Sigma](x;x') = kappa^2 Sum_i Sum_j C_ij(a,ap,d0,box) [D_i] f_j(x-x'),  j = 2,3 only (x != x').
   a, ap stand to the left of all derivatives (YTW26 p.7), so derivatives act only on f_j.

   Method (own construction): contract the free indices with polarisations p_mu p_nu q_rho q_sigma.
   A tensor symmetric in (mu nu) and in (rho sigma) built from eta, t, y is fixed uniquely by this
   scalar, and each pointwise basis element B_i (YTW26 Table 1 with d^mu -> y^mu, delta^mu_0 -> t^mu,
   unit-weight symmetrisation) maps to a distinct monomial of bidegree (2,2).

   Scalar variables (YTW coordinates, x^0 = conformal time eta, metric diag(-1,1,1,1)):
     sY  = y.y   (y = x - x', regulated in scheme B),  tY = t.y  (t^mu = delta^mu_0, t.t = -1)
     pp = p.p, qq = q.q, pq = p.q, pt = p.t, qt = q.t, py = p.y, qy = q.y
   f_2 = LL^2, f_3 = LL with LL = Log[H^2 sY/4]   (YTW26 (34)); D = 4.
   d0 F  = t.partial F  = 2 tY F_s - F_T
   box F = 8 F_s + 4 sY F_ss + 4 tY F_sT - F_TT
   (p.partial) F = 2 py F_s + pt F_T + pp F_py + pq F_qy ;  (q.partial) analogous.
*)

ClearAll[sY, tY, LL, pp, qq, pq, pt, qt, py, qy];
fJ[2] = LL^2; fJ[3] = LL;
(* LL is Log[H^2 sY/4]; dLL/dsY = 1/sY *)
dS[F_] := D[F /. LL -> Log[H^2 sY/4], sY] /. Log[H^2 sY/4] -> LL;
dT[F_] := D[F, tY];
d0Op[F_] := Expand[2 tY dS[F] - dT[F]];
boxOp[F_] := Expand[8 dS[F] + 4 sY dS[dS[F]] + 4 tY dT[dS[F]] - dT[dT[F]]];

(* cache of d0^m box^n f_j *)
ClearAll[opCache];
opCache[j_, m_, n_] := opCache[j, m, n] = Module[{F = fJ[j]},
   Do[F = boxOp[F], {n}]; Do[F = d0Op[F], {m}]; Together /@ Collect[F, LL]];

applyC[cexpr_, j_] := Module[{rules},
  rules = CoefficientRules[Expand[cexpr], {d0, box}];
  Total[(#[[2]] opCache[j, #[[1, 1]], #[[1, 2]]]) & /@ rules]];

pD[F_] := 2 py dS[F] + pt dT[F] + pp D[F, py] + pq D[F, qy];
qD[F_] := 2 qy dS[F] + qt dT[F] + pq D[F, py] + qq D[F, qy];

(* polarised D_i acting on a scalar G(sY,tY) *)
Dpol[1][G_] := pp qq G;
Dpol[2][G_] := pq^2 G;
Dpol[3][G_] := pp qt^2 G;
Dpol[4][G_] := pt^2 qq G;
Dpol[5][G_] := pp qt qD[G];
Dpol[6][G_] := qq pt pD[G];
Dpol[7][G_] := pp qD[qD[G]];
Dpol[8][G_] := qq pD[pD[G]];
Dpol[9][G_] := pt pq qt G;
Dpol[10][G_] := pt pq qD[G];
Dpol[11][G_] := qt pq pD[G];
Dpol[12][G_] := pq pD[qD[G]];
Dpol[13][G_] := pt^2 qt^2 G;
Dpol[14][G_] := pt^2 qt qD[G];
Dpol[15][G_] := qt^2 pt pD[G];
Dpol[16][G_] := pt^2 qD[qD[G]];
Dpol[17][G_] := qt^2 pD[pD[G]];
Dpol[18][G_] := pt qt pD[qD[G]];
Dpol[19][G_] := pt pD[qD[qD[G]]];
Dpol[20][G_] := qt qD[pD[pD[G]]];
Dpol[21][G_] := pD[pD[qD[qD[G]]]];

basisMono = {pp qq, pq^2, pp qt^2, pt^2 qq, pp qt qy, pt py qq, pp qy^2, py^2 qq,
   pt pq qt, pt pq qy, py pq qt, py pq qy, pt^2 qt^2, pt^2 qt qy, pt py qt^2,
   pt^2 qy^2, py^2 qt^2, pt py qt qy, pt py qy^2, py^2 qt qy, py^2 qy^2};
nT = {0, 0, 2, 2, 1, 1, 0, 0, 2, 1, 1, 0, 4, 3, 3, 2, 2, 2, 1, 1, 0};
polVars = {pp, qq, pq, pt, qt, py, qy};

(* decompose a bidegree-(2,2) polynomial into the 21 basis coefficients *)
decompose[poly_] := Module[{cr, assoc, res},
  cr = CoefficientRules[Expand[poly], polVars];
  assoc = Association[(Times @@ (polVars^#[[1]]) -> #[[2]]) & /@ cr];
  If[! SubsetQ[basisMono, Keys[assoc]], Print["WARNING: non-basis monomials: ", Complement[Keys[assoc], basisMono]]];
  Lookup[assoc, basisMono, 0]];

(* pointwise kernel coefficients c_i^{YTW}(a,ap,H,sY,tY,LL) (without the overall kappa^2)
   from tables: tab2[i] = C_i2, tab3[i] = C_i3 (functions of a,ap,H,d0,box) *)
pointwiseFromTables[tab2_, tab3_] := Module[{poly = 0, G},
  Do[
   G = applyC[tab2[i], 2] + applyC[tab3[i], 3];
   poly += Dpol[i][G], {i, 1, 21}];
  Map[Together[Collect[#, LL]] &, decompose[poly]]];

(* on-shell value of tY at separated points: tY = t.y = -(eta-eta') = (ap-a)/(H a ap) *)
onShell = {tY -> (ap - a)/(H a ap)};

(* map YTW pointwise coefficients to [BR] coordinates (scheme B):
   x(YTW) -> x', x'(YTW) -> x''; t_YTW = -t_BR ; tY -> -TY ; sY -> Y2 ; a -> 1/(H u1), ap -> 1/(H u2);
   LL = Log[H^2 Y2] - 2 Log[2]; c_i^BR = (-1)^nT(i) c_i^YTW *)
toBR[cY_List] := Table[(-1)^nT[[i]] (cY[[i]] /. {tY -> -TY, sY -> Y2, a -> 1/(H u1), ap -> 1/(H u2),
        LL -> LY - 2 Log[2]}), {i, 21}];
