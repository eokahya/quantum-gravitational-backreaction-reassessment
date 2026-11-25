(* ::Package:: *)
(* TwoLogTime.wl -- KOD = B, task twolog (M2).  Time integrals of the two-log monomials
     c u^a u1^b u2^c TW^i TY^j TZ^k W2^-l Y2^-m Z2^-n Log[H^2 W2] Log[H^2 Y2]   (and the {y,z} reflection)
   with the two-log masters of TwoLogMasters.wl, for one variation v.  Needs Spatial.wl, TwoLogMasters.wl, TimeIntegrals2.wl,
   Assemble333.wl.
   Masses per variation: (Mw, My, Mz) = I dVar[v] + ep; S = Mw + My + Mz, A = Mw - My + Mz.  In the variations +- and -+,
   A = ep and S is a be-form: every logarithm and the dilogarithm Li2(-A/(2My)) depend on be only (standard engine).
   In ++ and -- the terms with ln S ln My or Li2(-A/(2My)) depend on two time directions ("mixed" class); they are
   integrated with outer variable v = ga = al + be and inner variable x = be in [0, v] (al = v - x):
     q = I s ep, sig = v - (3/2) I s ep (s = +1 for ++, -1 for --), r = (x - q)/sig in [r0, r1], r0 = -q/sig, r1 = (v-q)/sig,
     ln My = ln(I s) + ln(x - q) = ln(I s) + ln sig + ln r,  Li2(-A/(2My)) = Li2(1 - 1/r) =: D(r),  A = 2 I s sig (1 - r),
     u1 = u + v - x = sig (rp - r), rp = (u + v - q)/sig.
   Inner poles in r: 0 (My, TY), 1 (A), rp (u1).  Partial fractions in r:
     poles 0, 1 and the polynomial part ("matched" family): exact antiderivatives in ln r, ln(1-r), Li2(r), Li2(1-r), Li3(r)
       (continuous along the path: r crosses the real axis only once, at r ~ 2/3; checked in the derivation), evaluated
       at r0, r1 -> logs of linear forms in v and PolyLog[n, ratio of linear forms]; valid in every region;
     pole rp with a transcendental factor (ln r or D): weight-3 functions; they are treated by region:
       S region (v ~ ep << u): u1 Taylor-expanded in (v - x)/u (then matched family);
       M, L regions: the ep -> 0 limit is uniform (no matched pole), closed forms at ep = 0 in rp (real, > 1),
       G_n^T(rp) = Int_0^1 dr (r - rp)^-n T(r), T = ln r, D(r) [derived with Integrate, checked numerically].
   Output per type: T = asymptotic (ep^0 with ln ep, u^p, p <= pmax) of Int dal dbe weight x master, fast mode. *)

AssociateTo[dVar, {"--" -> {-al, -be, -al - be}, "-+" -> {-al, be, al + be}}];
tlTSub = <|"++" -> {TW -> al - I ep, TY -> be - I ep, TZ -> -al - be + I ep},
   "+-" -> {TW -> al - I ep, TY -> be + I ep, TZ -> -al - be - I ep},
   "--" -> {TW -> al + I ep, TY -> be + I ep, TZ -> -al - be - I ep},
   "-+" -> {TW -> al + I ep, TY -> be - I ep, TZ -> -al - be + I ep}|>;
tlSign = <|"++" -> 1, "--" -> -1|>;

(* ---------- grouping of the two-log monomials ---------- *)
tlLogPair[t_] := Which[! FreeQ[t, Log[H^2 W2]] && ! FreeQ[t, Log[H^2 Y2]], "wy", ! FreeQ[t, Log[H^2 Y2]] && ! FreeQ[t, Log[H^2 Z2]], "yz",
   True, Print["tlLogPair: unexpected two-log monomial ", Short[t, 3]]; Abort[]];
tlType[t_] := Module[{tt = t /. Log[_] -> 1}, {-Exponent[tt, W2], -Exponent[tt, Y2], -Exponent[tt, Z2], tlLogPair[t]}];
tlWeights[e_] := GroupBy[termList[e], tlType, Total[Function[t, Module[{ty = tlType[t]},
       t/(W2^-ty[[1]] Y2^-ty[[2]] Z2^-ty[[3]] Log[H^2 Y2] If[ty[[4]] === "wy", Log[H^2 W2], Log[H^2 Z2]])/(u u1 u2)^2]] /@ #] &];
(* master of a type, in the normal-form symbols of TwoLogMasters.wl *)
tlMaster[{l_, m_, n_, "wy"}] := SP2[{l, m, n}];
tlMaster[{l_, m_, n_, "yz"}] := SP2[{n, m, l}] /. {Mw -> mzTmp} /. {Mz -> Mw} /. {mzTmp -> Mz};   (* S, A symmetric *)

(* ---------- time integrand for a variation ---------- *)
(* logs of mass forms in canonical form (library canonLog), powers via canonPow, Li2(-A/(2My)) as PolyLog of forms *)
tlLi2Arg[v_] := Module[{ms = I dVar[v] + ep, s},
  If[MemberQ[{"++", "--"}, v], s = tlSign[v];
    1 - (al + be - 3/2 I s ep)/(be - I s ep),     (* = 1 - S/(2 My) = -A/(2 My) *)
    Expand[-(ms[[1]] - ms[[2]] + ms[[3]])]/Expand[2 ms[[2]]]]];
tlTimeIntegrand[ty_, w_, v_] := Module[{m = tlMaster[ty], ms = I dVar[v] + ep, sub, res},
  sub = {LS -> Log[Expand[Total[ms]]], LMy -> Log[ms[[2]]], LA -> Log[Expand[ms[[1]] - ms[[2]] + ms[[3]]]], LMz -> Log[ms[[3]]], LMw -> Log[ms[[1]]],
    LH -> -LLAM, LN2 -> Log[2], LI2 -> PolyLog[2, tlLi2Arg[v]]};
  m = m /. sub /. Thread[{Mw, My, Mz} -> ms];
  (* the canonical-form rules must not act inside the polylog arguments *)
  plTab = {}; m = m /. PolyLog[k_, x_] :> (AppendTo[plTab, x]; plHold[k, Length[plTab]]);
  m = m /. {Log[b_] /; ! FreeQ[b, al | be | ep] :> canonLog[b]} /.
      {Power[b_, n_Integer] /; ! FreeQ[b, al | be | ep] && Head[b] === Plus && FreeQ[b, Log | plHold] :> canonPow[b, n]};
  m = m /. plHold[k_, i_Integer] :> PolyLog[k, plTab[[i]]];
  (* bare linear factors (power 1) of masses also to canonical form *)
  res = Expand[(w /. tlTSub[v] /. {u1 -> U1, u2 -> U2}) m];
  res];

(* ---------- classification ---------- *)
tlArgDirs[t_] := Module[{args = Join[logArgs[t], Flatten[plTypeArgs /@ plArgs[t]]]},
   DeleteDuplicates[Which[FreeQ[#, al | be], Nothing, FreeQ[#, be], "al", FreeQ[#, al], "be",
       Expand[Coefficient[#, al] - Coefficient[#, be]] === 0, "ga", True, "mixed"] & /@ args]];
tlMixedQ[t_] := Length[tlArgDirs[t]] > 1 || MemberQ[tlArgDirs[t], "mixed"];

(* ---------- matched-family antiderivatives in r (symbols LR = ln r, L1R = ln(1-r), LI2R = Li2(r), LI2C = Li2(1-r),
   LI3R = Li3(r), DR = Li2(1 - 1/r)) ---------- *)
mfIntLog[j_] := If[j == -1, LR^2/2, rr^(j + 1) (LR/(j + 1) - 1/(j + 1)^2)];      (* Int r^j ln r *)
mfIntRat[j_] := If[j == -1, LR, rr^(j + 1)/(j + 1)];                              (* Int r^j *)
mfQ[j_] := Which[j >= 0, Sum[mfIntLog[i], {i, 0, j - 1}] - LI2C, j <= -2, -LI2C - Sum[mfIntLog[-i], {i, 1, -j}], True, Print["mfQ"]; Abort[]]; (* Int r^j ln r/(r-1) *)
mfIntD[j_] := If[j == -1, -(LR LI2C + L1R LR^2 + 2 LR LI2R - 2 LI3R) - LR^3/6, rr^(j + 1) DR/(j + 1) - mfQ[j]/(j + 1)];
(* (r-1)^-k {1, ln r} *)
mfIntB[k_, 0] := If[k == 1, L1R, (rr - 1)^(1 - k)/(1 - k)];
mfIntB[k_, 1] := If[k == 1, -LI2C,
   (* (r-1)^(1-k)/(1-k) ln r - 1/(1-k) Int [Sum_{j=0}^{k-2} (-1)^j (r-1)^(j-k+1) + (-1)^(k-1)/r] *)
   (rr - 1)^(1 - k)/(1 - k) LR - (Sum[(-1)^j If[j - k + 1 == -1, L1R, (rr - 1)^(j - k + 2)/(j - k + 2)], {j, 0, k - 2}] + (-1)^(k - 1) LR)/(1 - k)];
(* evaluation at the end points: r1 = (v - q)/sig, r0 = -q/sig; logs as logs of linear forms in vv *)
mfEnd[F_, s_] := Module[{q = I s ep, sig = vv - 3/2 I s ep, e1, e0, at},
  at[r_, lr_, l1r_, i2c_, i2r_, i3r_, dr_, i3c_] := F /. {rr -> r, LR -> lr, L1R -> l1r, LI2C -> i2c, LI2R -> i2r, LI3R -> i3r, DR -> dr, LI3C -> i3c};
  e1 = at[(vv - q)/sig, Log[vv - q] - Log[sig], Log[-I s/2] + Log[ep] - Log[sig], PolyLog[2, (-I s ep/2)/sig], PolyLog[2, (vv - q)/sig],
    PolyLog[3, (vv - q)/sig], PolyLog[2, (I s ep/2)/(vv - q)], PolyLog[3, (-I s ep/2)/sig]];
  e0 = at[-q/sig, Log[-I s] + Log[ep] - Log[sig], Log[vv - I s ep/2] - Log[sig], PolyLog[2, (vv - I s ep/2)/sig], PolyLog[2, -q/sig],
    PolyLog[3, -q/sig], PolyLog[2, (vv - I s ep/2)/(I s ep)], PolyLog[3, (vv - I s ep/2)/sig]];
  Expand[(e1 - e0) /. Power[b_Plus, n_Integer] /; ! FreeQ[b, vv | ep] :> tlLinFactor[b]^n]];


(* ---------- mixed class: inner integral over x = be at fixed v = ga ---------- *)
$tlTaylorOrder = 8; $tlAdaptive = True;
(* identify the pole label of a linear form a x + b in r = (x - q)/sig *)
tlPoleLabel[rf_, s_] := Module[{q = I s ep, sig = vv - 3/2 I s ep, rpv},
   rpv = (u + vv - q)/sig;
   Which[Simplify[rf] === 0, 0, Simplify[rf - 1] === 0, 1, Simplify[rf - rpv] === 0, RP, Simplify[rf - (vv - 2 I s ep)/sig] === 0, RW, True, Print["tlPoleLabel: unexpected pole ", rf]; Abort[]]];
(* returns {gExact, gSextra, gEps0} for one term t (already in al, be, ep, u; no U1, U2) of a ++/-- variation *)
tlMixedInner[t_, s_] := Module[{q = I s ep, sig = vv - 3/2 I s ep, rpv, t2, fs, outer = 1, Tf = Null, kap, pw = {}, pf, gE = 0, gS = 0, g0 = 0, Tkind},
  rpv = (u + vv - q)/sig;
  t2 = t /. {al -> vv - xx, be -> xx};
  fs = facList[t2];
  Do[Which[
      FreeQ[f, xx], outer *= f,
      MatchQ[f, Log[_]], If[Tf =!= Null, Print["tlMixedInner: two inner transcendentals"]; Abort[]];
        If[Expand[f[[1]] - (xx - q)] =!= 0, Print["tlMixedInner: unexpected inner log ", f]; Abort[]]; Tf = "L1",
      MatchQ[f, PolyLog[2, _]], If[Tf =!= Null, Print["tlMixedInner: two inner transcendentals"]; Abort[]];
        If[Simplify[f[[2]] - (1 - sig/(xx - q))] =!= 0, Print["tlMixedInner: unexpected inner polylog ", f]; Abort[]]; Tf = "D",
      MatchQ[f, Power[_, _Integer]] && PolynomialQ[f[[1]], xx] && Exponent[f[[1]], xx] == 1, AppendTo[pw, {f[[1]], f[[2]]}],
      PolynomialQ[f, xx] && Exponent[f, xx] == 1, AppendTo[pw, {f, 1}],
      PolynomialQ[f, xx], AppendTo[pw, {f, 1}],
      True, Print["tlMixedInner: unexpected factor ", f]; Abort[]], {f, fs}];
  If[Tf === Null, Print["tlMixedInner: no inner transcendental"]; Abort[]];
  (* change of variable x = q + sig r: a x + b = a sig (r - rf) *)
  kap = sig;   (* Jacobian *)
  pw = Function[pp, If[pp[[2]] > 0 || Exponent[pp[[1]], xx] != 1, {Expand[pp[[1]] /. xx -> q + sig rr], pp[[2]]},
       Module[{a = Coefficient[pp[[1]], xx], b = Expand[pp[[1]] - Coefficient[pp[[1]], xx] xx], rf},
       rf = -(a q + b)/(a sig); kap *= (a sig)^pp[[2]]; {rr - tlPoleLabel[rf, s], pp[[2]]}]]] /@ pw;
  pf = pfDecomp[pw, rr];   (* {A, p, n}: A (r - p)^-n; {c, 0, -j}: c r^j *)
  Do[Module[{A = pc[[1]], p = pc[[2]], n = pc[[3]], antiR, antiL, anti},
      Which[
        n <= 0 || p === 0,   (* polynomial r^-n (n <= 0) or pole at 0 *)
        Module[{j = -n}, antiR = mfIntRat[j]; antiL = mfIntLog[j];
          gE += If[Tf === "L1", A (Log[sig] mfEnd[antiR, s] + mfEnd[antiL, s]), A mfEnd[mfIntD[j], s]]],
        p === 1,
        If[Tf === "D", If[n != 1, Print["tlMixedInner: A pole of order ", n, " with the dilogarithm"]; Abort[]]; gE += A mfEnd[mfIntBD1, s],
          gE += A (Log[sig] mfEnd[mfIntB[n, 0], s] + mfEnd[mfIntB[n, 1], s])],
        p === RW,   (* Mw pole, r_W = 1 - (1/2) I s ep/sig: Log[sig] part exact; ln r and D parts with 1/(r - r_W) -> 1/(r - 1) *)
        If[n != 1, Print["tlMixedInner: Mw pole of order ", n]; Abort[]];
        If[Tf === "L1", gE += A (Log[sig] ((Log[-I s] + Log[ep] - Log[sig]) - (Log[vv - I s ep] - Log[sig])) + mfEnd[mfIntB[1, 1], s]),
          gE += A mfEnd[mfIntBD1, s]],
        p === RP,
        (* the rational part (Log[sig] of L1) exactly: Int (r - rp)^-n dr *)
        If[Tf === "L1", gE += A Log[sig] (If[n == 1, (Log[u] - Log[sig]) - (Log[u + vv] - Log[sig]),
             ((-u/sig)^(1 - n) - (-(u + vv)/sig)^(1 - n))/(1 - n)])];
        (* transcendental part: S region by Taylor expansion of u1, M/L regions at ep = 0 *)
        Module[{tay, Tsym = If[Tf === "L1", "ln", "D"], dS, ord},
          (* S-region power counting (vv, ep ~ lambda): leading lambda-degree of the piece incl. dv; Taylor order needed to reach ep^0 *)
          dS = tlLamDeg[(outer kap A (-sig)^n u^-n /. Log[_] -> 1) /. RP -> rpv /. RW -> (vv - 2 I s ep)/sig] + 1;
          ord = If[TrueQ[$tlAdaptive], Min[-dS, $tlTaylorOrder], $tlTaylorOrder];
          tay = If[ord < 0, 0, (-sig)^n u^-n Sum[Binomial[-n, j] ((vv - q - sig rr)/u)^j, {j, 0, ord}]];
          tay = Expand[tay];
          If[tay =!= 0, gS += A Total[Function[tm, Module[{c = tm /. rr -> 1, j = Exponent[tm, rr]}, c mfEnd[If[Tsym === "ln", mfIntLog[j], mfIntD[j]], s]]] /@ termList[tay]]];
          g0 += (A /. ep -> 0) gTerm[n, Tsym]],
        True, Print["tlMixedInner: unknown pole ", p]; Abort[]]],
    {pc, pf}];
  (* RPZ = (u + vv)/vv : rp at ep = 0 ; gTerm[n, T] stands for G_n^T(RPZ) *)
  {Expand[outer kap gE], Expand[outer kap gS], Expand[(outer kap /. ep -> 0) g0]}];

(* ---------- weight-3 functions at ep = 0:  G_n^T(rp) = Int_0^1 dr (r - rp)^-n T(r), rp > 1 ----------
   [derived by the moment series, y = 1/rp; checked against Integrate and NIntegrate to 30 digits, gclosed2.wl]
   G_1^ln = Li2(y);  G_1^D = -z2 ln(1-y) + ln(1-y) Li2(y) + ln y ln^2(1-y) + 2 ln(1-y) Li2(1-y) - 2 Li3(1-y) + 2 z3;
   G_n = (1/(n-1)!) d^(n-1)/drp^(n-1) G_1 *)
g1Form["ln", y_] := PolyLog[2, y];
g1Form["D", y_] := -Zeta[2] Log[1 - y] + Log[1 - y] PolyLog[2, y] + Log[y] Log[1 - y]^2 + 2 Log[1 - y] PolyLog[2, 1 - y] - 2 PolyLog[3, 1 - y] + 2 Zeta[3];
gNrp[n_, T_] := gNrp[n, T] = Expand[D[g1Form[T, 1/rpq], {rpq, n - 1}]/(n - 1)!];
(* M region: rp = (1 + t)/t, y = t/(1+t), 1 - y = 1/(1+t); logs split into Log[t], Log[1+t] *)
gM[n_, T_] := gM[n, T] = Expand[(gNrp[n, T] /. rpq -> (1 + tM)/tM) /. {Log[x_] :> tlLogT[x]} /.
     {PolyLog[k_, x_] :> PolyLog[k, Together[x]]}];
tlLogT[x_] := Module[{tg = Together[x], num, den},
   num = FactorList[Numerator[tg]]; den = FactorList[Denominator[tg]];
   Total[#[[2]] tlLogFac[#[[1]]] & /@ num] - Total[#[[2]] tlLogFac[#[[1]]] & /@ den]];
tlLogFac[f_] := Which[NumericQ[f] && f > 0, Log[f], f === tM, Log[tM], Expand[f - (1 + tM)] === 0, Log[1 + tM],
   True, Print["tlLogFac: unexpected factor ", f]; Abort[]];
(* L region: rp = 1 + dq, dq = u/vv -> 0 *)
$tlLOrder = 5;
gL[n_, T_] := gL[n, T] = Expand[Normal[Series[gNrp[n, T] /. rpq -> 1 + dq, {dq, 0, $tlLOrder}, Assumptions -> dq > 0]] /. Log[dq] -> LDQ];

(* M-region integrand of an ep = 0 piece g0 (function of vv, u, gTerm[n, T]): vv = u tM, Jacobian u *)
tlLogU[x_] := Module[{tg = Together[x], num, den},   (* x positive for u, tM > 0 *)
   num = FactorList[Numerator[tg]]; den = FactorList[Denominator[tg]];
   Total[#[[2]] tlLogFacU[#[[1]]] & /@ num] - Total[#[[2]] tlLogFacU[#[[1]]] & /@ den]];
tlLogFacU[f_] := Which[NumericQ[f], Log[f], f === u, LU, f === tM, Log[tM], Expand[f - (1 + tM)] === 0, Log[1 + tM],
   PolynomialQ[f, {u, tM}] && Expand[f - u (1 + tM)] === 0, LU + Log[1 + tM],
   True, Print["tlLogFacU: unexpected factor ", f]; Abort[]];
tlRegionM[g0_] := Module[{e = u g0 /. vv -> u tM},
   e = e /. gTerm[n_, T_] :> gM[n, T];
   e = e /. Log[x_] /; ! FreeQ[x, u | tM] :> tlLogU[x];
   Expand[e]];
(* L-region integrand: vv = (Lam - u)(1 - sL), Jacobian (Lam - u), expanded in u, powers u^p with p <= pmax *)
tlRegionL[g0_, pmax_] := Module[{e, ser},
   e = (Lam - u) g0 /. gTerm[n_, T_] :> gL[n, T];
   e = e /. LDQ -> LU - LVV /. Log[vv] -> LVV;
   If[! FreeQ[e, Log[_?(! FreeQ[#, vv | u] &)]], Print["tlRegionL: unexpected logarithm in ", Short[Select[termList[e], ! FreeQ[#, Log[_?(! FreeQ[#, vv | u] &)]] &], 3]]; Abort[]];
   e = e /. dq -> u/vv /. LVV -> LLAM + Log[1 - sL] + LOG1U /. vv -> Lam (1 - sL) (1 - u/Lam);
   ser = Normal[Series[e /. LOG1U -> Log[1 - u/Lam], {u, 0, pmax}]];
   leadingPart[Expand[ser], pmax]];
tlLogLU[x_] := Module[{tg = Together[x], num, den},
   num = FactorList[Numerator[tg]]; den = FactorList[Denominator[tg]];
   Total[#[[2]] tlLogFacLU[#[[1]]] & /@ num] - Total[#[[2]] tlLogFacLU[#[[1]]] & /@ den]];
tlLogFacLU[f_] := Which[NumericQ[f] && f > 0, Log[f], NumericQ[f] && f < 0, Log[-f], f === u, LU, f === Lam, LLAM, Expand[f - (1 - sL)] === 0, Log[1 - sL],
   Expand[f + (1 - sL)] === 0, Log[1 - sL], f === sL, Log[sL],
   True, Log[f]];

(* ---------- one master type, one variation ---------- *)
(* acc accumulation of an outer integrand g of a given outer type *)
tlAccAdd[acc_, ty_, g_] := Module[{a = acc},
  Do[Module[{c, p, m}, {c, p, m} = coefSplit[t]; a[{ty, p, m}] = Lookup[a, Key[{ty, p, m}], 0] + c], {t, termList[g]}];
  a];
tlTypeT[ty_, w_, v_, pmax_] := Module[{ig, terms, mixed, std, g, acc = <||>, accS = <||>, R, gE = 0, gS = 0, g0 = 0, s, out, tm},
  ig = fromU[tlTimeIntegrand[ty, w, v]];
  terms = termList[ig];
  mixed = Select[terms, tlMixedQ]; std = Complement[terms, mixed];
  If[mixed =!= {} && ! MemberQ[{"++", "--"}, v], Print["tlTypeT: mixed terms in variation ", v]; Abort[]];
  g = innerIntegrate2[Total[std]];
  Do[If[g[k] =!= 0, acc = tlAccAdd[acc, k, g[k]]], {k, Keys[g]}];
  If[mixed =!= {}, s = tlSign[v];
    Do[Module[{res = tlMixedInner[t, s], q = I s ep, sig},
        sig = vv - 3/2 I s ep;
        gE += tlSubRP[res[[1]], {RP -> (u + vv - q)/sig, RW -> (vv - 2 I s ep)/sig}]; gS += tlSubRP[res[[2]], {RP -> (u + vv - q)/sig, RW -> (vv - 2 I s ep)/sig}];
        g0 += tlSubRP[res[[3]], {RP -> (u + vv)/vv, RW -> 1}]], {t, mixed}];
    gE = Expand[gE]; gS = Expand[gS]; g0 = Expand[g0];
    (* the inner integral of the mixed class is written in the outer variable vv = ga *)
    acc = tlAccAdd[acc, "ga", gE];
    accS = tlAccAdd[accS, "ga", gS]];
  R = accRegions[acc, pmax, emptyRegions[], Keys[regSpec]];
  If[accS =!= <||>, R = accRegions[accS, pmax, R, {"S"}]];
  If[g0 =!= 0, Module[{rm = tlRegionM[g0], rl = tlRegionL[g0, pmax]},
      R["ga", "Ml"] = Expand[R["ga", "Ml"] + rm]; R["ga", "Mu"] = Expand[R["ga", "Mu"] + rm];
      R["ga", "L"] = Expand[R["ga", "L"] + rl]]];
  out = Expand[Total[Table[If[AllTrue[Values[R[k]], # === 0 &], 0, outerFinish[Expand /@ R[k], pmax]], {k, {"al", "be", "ga"}}]]];
  <|"T" -> leadingPart[out, pmax], "nStd" -> Length[std], "nMixed" -> Length[mixed]|>];

(* substitute the rp label and bring every coefficient to a product of powers of linear forms (needed by the engine) *)
tlLinFactor[c_] := Module[{tg = Together[c], nl, dl},
   nl = FactorList[Numerator[tg], GaussianIntegers -> True]; dl = FactorList[Denominator[tg], GaussianIntegers -> True];
   (Times @@ (#[[1]]^#[[2]] & /@ nl)) (Times @@ (#[[1]]^-#[[2]] & /@ dl))];
tlSubRP[e_, rules_List] := Module[{x = Expand[e]},
   If[FreeQ[x, RP | RW], x,
    Total[Function[t, Module[{fs = facList[t], rp, rest},
        rp = Select[fs, ! FreeQ[#, RP | RW] &]; rest = Complement[fs, rp];
        (Times @@ rest) tlLinFactor[(Times @@ rp) /. rules]]] /@ termList[x]]]];
(* Int D(r)/(r - 1) dr = -Li3(1 - r) - (1/2)[ln^2 r ln(1 - r) + 2 ln r Li2(r) - 2 Li3(r)]  (LI3C = Li3(1 - r)) *)
mfIntBD1 = -LI3C - (LR^2 L1R + 2 LR LI2R - 2 LI3R)/2;
(* lowest power of lambda of e(vv -> lambda vv, ep -> lambda ep) as lambda -> 0 (u, rr fixed); logs removed beforehand *)
tlLamDeg[e_] := Module[{x = Together[e /. {vv -> lamq vv, ep -> lamq ep}], nu, de},
   nu = Numerator[x]; de = Denominator[x];
   tlLowExp[nu] - tlLowExp[de]];
tlLowExp[p_] := Module[{c = CoefficientList[Expand[p], lamq]}, First[FirstPosition[c, _?(# =!= 0 &)]] - 1];
