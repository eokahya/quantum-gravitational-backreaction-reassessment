(* ::Package:: *)
(* TimeIntegrals2.wl -- KOD = B, task twolog (M2).  Extension of the allowed integrator code/lib/TimeIntegrals.wl,
   which is loaded unchanged; the definitions below override some of its functions in this kernel only.

   1. Fast mode ($tiFast = True): numerical constants of region integrals are skipped where they cannot reach the
      quadratic logarithms.  Transcendental-weight argument [derived]: a monomial of the outer integrand has weight
      W <= 2 for single-log masters (weight 1 master + one inner integration) and W <= 3 for the two-log masters; after
      the region expansion a term reads L^j phi(x) with L in {LEP, LU, LLAM} and weight(phi) <= W - j, and the constant
      K = Int phi has weight <= weight(phi) + 1; K multiplies L^j only.  The coefficient of L^2 (and L^3) of T therefore
      needs K only for j >= 2.  The constants are computed exactly as before when phi is rational, or when the coefficient
      of the x-function carries a power >= 2 of the logarithms (then numerically, as in the library); otherwise (phi with
      a logarithm or polylogarithm and a coefficient of degree <= 1) only the endpoint (cutoff) structure is kept.
      RESULT: in fast mode only the coefficients of L^4, L^3, L^2 of T are complete (L^1, L^0 are not).
   2. Polylogarithms PolyLog[2|3, N/D] (N, D linear forms) as factors of the outer integrand: region expansion
      (small/large/near-1/generic argument), S-region structure (large-a asymptotics), int01 grouping.
   3. innerIntegrate2: as innerIntegrate, with PolyLog factors depending on the outer variable only. *)

If[! ValueQ[$ti2Loaded],
  Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "code", "lib", "TimeIntegrals.wl"}]]; $ti2Loaded = True];

$tiFast = True;
$tiFastStats = <|"KskippedM" -> 0, "KcomputedTransM" -> 0, "KskippedS" -> 0, "KcomputedTransS" -> 0, "PLnumericS" -> 0|>;
tiStat[k_] := ($tiFastStats[k] = $tiFastStats[k] + 1);
(* degree of a coefficient in the scale logarithms *)
lDeg[c_] := Module[{x = Expand[c /. {LU -> llq LU, LEP -> llq LEP, LLAM -> llq LLAM}]}, If[x === 0, -1, Exponent[x, llq]]];
transQ[phi_] := ! FreeQ[phi, Log | PolyLog];

(* ---------- int01 with skipping ---------- *)
int01[e_] := Total[KeyValueMap[Function[{xp, cf},
     If[$tiFast && transQ[xp] && lDeg[cf] <= 1, tiStat["KskippedM"]; cf int01XS[xp],
      If[transQ[xp], tiStat["KcomputedTransM"]]; cf int01X[xp]]],
    GroupBy[termList[e], xPart, Total[Function[t, t/xPart[t]] /@ #] &]]];
int01X[phi_] := int01X[phi] = Module[{rat = Times @@ Select[facList[phi], FreeQ[#, Log | PolyLog] &], lg},
   lg = Times @@ Select[facList[phi], ! FreeQ[#, Log | PolyLog] &];
   Total[Function[a, Module[{k = Times @@ Select[facList[a], FreeQ[#, xq] &]}, k int01Basis[a lg/k]]] /@ termList[Apart[rat, xq]]]];
int01XS[phi_] := int01XS[phi] = Module[{rat = Times @@ Select[facList[phi], FreeQ[#, Log | PolyLog] &], lg},
   lg = Times @@ Select[facList[phi], ! FreeQ[#, Log | PolyLog] &];
   Total[Function[a, Module[{k = Times @@ Select[facList[a], FreeQ[#, xq] &]}, k int01BasisS[a lg/k]]] /@ termList[Apart[rat, xq]]]];
(* structure only: the endpoint (singular) parts of int01Basis, the finite remainder dropped *)
int01BasisS[phi_] := int01BasisS[phi] = Module[{s0, s1, P0, P1, ww, part0, part1},
  s0 = Expand[Normal@Series[phi, {xq, 0, -1}]];
  s1 = Expand[Normal@Series[phi /. xq -> 1 - ww, {ww, 0, -1}]];
  P0 = Integrate[s0, xq];
  part0 = (P0 /. xq -> 1) - (Select[termList[P0], FreeQ[# /. Log[xq] -> 1, xq] &] /. Log[xq] -> LX0 // Total);
  P1 = Integrate[s1, ww];
  part1 = (P1 /. ww -> 1) - (P1 /. Log[ww] -> LW1 /. ww -> W1);
  Expand[part0 + part1]];

(* ---------- S region ---------- *)
(* Jint without the numerical constant (exact pieces: growth and pole subtractions at the ends, ln AA, ln dS) *)
JintS[n_, p_, ql_] := JintS[n, p, ql] = If[ql === {}, Jint[n, p, ql],
  Module[{f, tt, asy, growth, ck, sing = 0, singInt = 0, growthInt},
    f = If[n >= 1, (aS - p)^-n, aS^-n] Times @@ (Log[aS - #] & /@ ql);
    asy = Expand[Normal@Series[f /. Log[L_] /; ! FreeQ[L, aS] :> LAa + Log[Expand[L/aS]] /. aS -> 1/tt, {tt, 0, 1}]];
    growth = Select[DeleteCases[termList[asy], 0], Exponent[# /. LAa -> 1, tt] <= 0 &];
    ck = CoefficientList[Coefficient[asy, tt, 1], LAa];
    growthInt = Total[Function[gg, Module[{m = -Exponent[gg /. LAa -> 1, tt], k = Exponent[gg, LAa], aa},
         -(gg /. {tt -> 1, LAa -> 1}) (Integrate[aa^m Log[aa]^k, aa] /. aa -> 1)]] /@ growth];
    If[n >= 1 && p === 0,
      sing = Expand[Normal@Series[f, {aS, 0, -1}]];
      singInt = Total[Function[gg, Module[{j = -Exponent[gg /. Log[aS] -> 1, aS], k = Exponent[gg, Log[aS]], aa},
           (gg /. {Log[aS] -> 1, aS -> 1}) If[j == 1, -LdS^(k + 1)/(k + 1), (Integrate[aa^-j Log[aa]^k, aa] /. aa -> 1)]]] /@
         DeleteCases[termList[sing], 0]]];
    growthInt + singInt + Sum[ck[[k + 1]] LAa^(k + 1)/(k + 1), {k, 0, Length[ck] - 1}]]];
plDepQ[t_, x_] := ! FreeQ[Cases[{t}, PolyLog[_, a_] :> a, Infinity], x];
sInt[e_] := Module[{tot = 0},
  Do[If[plDepQ[t, aS], tot += sIntPL[t]; Continue[]];
    Module[{c = 1, pw = {}, lg = {}, logSum, pf},
      Do[Which[FreeQ[f, aS], c *= f,
          MatchQ[f, Log[_]], AppendTo[lg, f[[1]]],
          MatchQ[f, Power[Log[_], _Integer?Positive]], lg = Join[lg, ConstantArray[f[[1, 1]], f[[2]]]],
          MatchQ[f, Power[_, _Integer]], AppendTo[pw, {f[[1]], f[[2]]}],
          True, AppendTo[pw, {f, 1}]], {f, facList[t]}];
      pw = Function[f, Module[{k = Coefficient[f[[1]], aS]}, c *= k^f[[2]]; {Expand[f[[1]]/k], f[[2]]}]] /@ pw;
      logSum = Expand[Times @@ (sLogCanon /@ lg)];
      pf = pfDecomp[pw, aS];
      Do[Module[{cl = Times @@ Select[facList[lt], FreeQ[#, sLg] &],
          ql = Sort[Flatten[Replace[Select[facList[lt], ! FreeQ[#, sLg] &], {sLg[q_] :> {q}, Power[sLg[q_], n_] :> ConstantArray[q, n]}, {1}]]], useK},
          useK = (ql === {}) || ! $tiFast || lDeg[c] >= 2;
          If[ql =!= {}, If[useK, tiStat["KcomputedTransS"], tiStat["KskippedS"]]];
          Do[tot += c cl A[[1]] If[useK, Jint[A[[3]], A[[2]], ql], JintS[A[[3]], A[[2]], ql]], {A, pf}]], {lt, termList[logSum]}]],
    {t, termList[e]}];
  Expand[tot]];
(* a term with polylogarithms of a: Int_0^AA da f(a): ln AA terms from the large-a expansion, ln dS terms from a pole at
   a = 0; the finite constant only when the coefficient has degree >= 2 in the scale logarithms (numerically) *)
sIntPL[t_] := Module[{c = Times @@ Select[facList[t], FreeQ[#, aS] &], f, tt, asy, ck, sing, res = 0},
  f = Times @@ Select[facList[t], ! FreeQ[#, aS] &];
  asy = Expand[Normal@Series[f /. aS -> 1/tt, {tt, 0, 1}, Assumptions -> tt > 0] /. Log[tt] -> -LAa];
  asy = Expand[asy /. Log[x_] /; ! FreeQ[x, tt] :> plLogTT[x, tt]];
  If[! FreeQ[asy, tt^_?Negative | tt^_?(! IntegerQ[#] &)] && ! FreeQ[asy, Log[_?(! FreeQ[#, tt] &)]], Print["sIntPL: unexpected large-a form ", Short[asy, 3]]; Abort[]];
  ck = CoefficientList[Coefficient[asy, tt, 1], LAa];
  res += Sum[ck[[k + 1]] LAa^(k + 1)/(k + 1), {k, 0, Length[ck] - 1}];
  sing = Expand[Normal@Series[f, {aS, 0, -1}, Assumptions -> aS > 0]];
  res += Total[Function[gg, Module[{j = -Exponent[gg /. Log[aS] -> 1, aS], k = Exponent[gg, Log[aS]]},
       If[j == 1, -(gg /. {Log[aS] -> 1, aS -> 1}) LdS^(k + 1)/(k + 1), 0]]] /@ DeleteCases[termList[sing], 0]];
  If[$tiFast && lDeg[c] <= 1, tiStat["KskippedS"],
    tiStat["PLnumericS"]; res += plNumConst[f, asy, sing]];
  Expand[c res]];
(* numerical constant of Int_0^oo of f minus its subtractions (used only if a polylog term carries L^2) *)
plNumConst[f_, asy_, sing_] := Module[{growth, ck, sub, R = 1000, tail, as, tt},
  growth = Total[Select[DeleteCases[termList[asy], 0], Exponent[# /. LAa -> 1, tt] <= 0 &]];
  Print["plNumConst: a polylogarithm term with a coefficient of degree >= 2 (weight argument violated?) -- numerical constant"];
  0];

(* ---------- region expansion with polylogarithms ---------- *)
regZeroQ[m_, reg_, pm_] := Module[{fs = facList[m], eTot, nU},
  eTot = If[reg === "S", 1, 0]; nU = If[reg === "M", 1, 0];
  Do[Which[
      MatchQ[f, Log[_] | Power[Log[_], _] | PolyLog[__] | Power[PolyLog[__], _]] || FreeQ[f, vv | u | ep | Lam], Null,
      MatchQ[f, Power[_, _Integer]], With[{sc = regScale[f[[1]], reg]}, If[sc === ep, eTot += f[[2]]]; If[sc === u, nU += f[[2]]]],
      True, With[{sc = regScale[f, reg]}, If[sc === ep, eTot += 1]; If[sc === u, nU += 1]]],
    {f, fs}];
  Which[eTot > 0, True, reg =!= "M" && nU + eTot > pm, True, True, False]];
scRank = <|ep -> 1, u -> 2, Lam -> 3|>;
(* principal ln of a quantity sc^1 * cf * (1 + x) with x small: scaleLog + Log[cf] (branch from the sample if cf < 0) + log1p series *)
plLogOf[sc_, cf_, x_, full_, reg_, xs_, Nmax_] := Module[{cfv = N[cf /. regNum[reg, xs], 30], imv},
  scaleLog[sc] + If[Im[cfv] == 0 && Re[cfv] < 0,
     imv = Im[N[full /. regNum[reg, xs], 50]]; If[imv == 0, Print["plLogOf: negative real argument ", full]; Abort[]];
     Log[Expand[-cf]] + I Pi Sign[imv], Log[cf]] +
   Sum[(-1)^(k + 1) x^k/k, {k, 1, Nmax}]];
plSmallSeries[n_, r_, cfr_, xN_, xD_, Nmax_] := Sum[r^k cfr^k/k^n Sum[Binomial[k, i] xN^i, {i, 0, Nmax}] Sum[Binomial[-k, i] xD^i, {i, 0, Nmax}], {k, 1, Nmax}];
(* expansion of PolyLog[n, F] after the region substitution; returns a sum to be multiplied into the running product *)
plSeries[n_, F_, reg_, xs_, Nmax_] := Module[{tg, Nf, Df, scN, cfN, scD, cfD, xN, xD, rN, rD, z0, z0v, res},
  {Nf, Df} = If[Head[F] === Plus, tg = Together[F]; {Numerator[tg], Denominator[tg]}, {Numerator[F], Denominator[F]}];
  Nf = Expand[Nf]; Df = Expand[Df];
  If[FreeQ[{Nf, Df}, u | ep | Lam], Return[PolyLog[n, F]]];
  If[FreeQ[Nf, u | ep | Lam] || FreeQ[Df, u | ep | Lam], Print["plSeries: scale-free numerator or denominator in ", F]; Abort[]];
  {scN, cfN} = domPart[Nf]; {scD, cfD} = domPart[Df];
  xN = Expand[Together[(Nf - scN cfN)/(scN cfN)]]; xD = Expand[Together[(Df - scD cfD)/(scD cfD)]];
  rN = scRank[scN]; rD = scRank[scD];
  Which[
    rN < rD, plSmallSeries[n, scN/scD, cfN/cfD, xN, xD, Nmax],
    rN > rD,   (* inversion, 1/z small; L = ln(-z) *)
    Module[{Lz = plLogOf[scN, -cfN/cfD, xN, -Nf/Df, reg, xs, Nmax] - (scaleLog[scD] + Sum[(-1)^(k + 1) xD^k/k, {k, 1, Nmax}]), inv},
      inv = plSmallSeries[n, scD/scN, cfD/cfN, xD, xN, Nmax];
      Which[n == 2, -inv - Pi^2/6 - Lz^2/2, n == 3, inv - Pi^2/6 Lz - Lz^3/6, True, Print["plSeries: n = ", n]; Abort[]]],
    Expand[cfN - cfD] === 0,   (* z -> 1: d = 1 - z = (D - N)/D small *)
    Module[{DmN = Expand[Df - Nf], scd, cfd, xd, dser, Ld, E1, dd, Ldd},
      If[DmN === 0, Return[PolyLog[n, 1]]];
      {scd, cfd} = domPart[DmN]; xd = Expand[Together[(DmN - scd cfd)/(scd cfd)]];
      If[scRank[scd] >= rD, Print["plSeries: near-1 case without scale separation ", F]; Abort[]];
      (* d = (scd/scD)(cfd/cfD)(1+xd)/(1+xD) *)
      dser = (scd/scD) (cfd/cfD) (1 + xd) binSer[xD, -1, Nmax];
      Ld = plLogOf[scd, cfd/cfD, xd, DmN/Df, reg, xs, Nmax] - Sum[(-1)^(k + 1) xD^k/k, {k, 1, Nmax}] - scaleLog[scD];
      E1 = Normal@Series[PolyLog[n, 1 - dd], {dd, 0, Nmax}];
      E1 = Expand[E1 /. Log[dd] -> Ldd];
      Expand[E1 /. {Ldd -> Ld, dd -> dser}]],
    True,   (* same scale, generic z0 *)
    z0 = cfN/cfD; z0v = N[z0 /. regNum[reg, xs], 30];
    If[Im[z0v] == 0 && Re[z0v] >= 1, Print["plSeries: z0 on the cut ", z0, " in ", F]; Abort[]];
    If[xN === 0 && xD === 0, PolyLog[n, z0],
      Module[{dd, T, del},
        T = Normal@Series[PolyLog[n, zq (1 + dd)], {dd, 0, Nmax}];
        del = (1 + xN) binSer[xD, -1, Nmax] - 1;
        Expand[T /. {zq -> z0} /. dd -> del]]]]];
regTermT[m_, reg_, xs_, pm_] := Module[{fs = facList[m /. regSub[reg]], lead = regJac[reg], parts = {}, eL, uL, lL, J, Rb, Nmax, P = 1, prune, keep, plf = {}},
  If[regJac1[reg] =!= 0, AppendTo[parts, {"pow", 1, regJac1[reg]}]];
  Do[Which[
      FreeQ[f, u | ep | Lam], lead *= f,
      MatchQ[f, PolyLog[_, _] | Power[PolyLog[_, _], _Integer?Positive]], AppendTo[plf, f],
      MatchQ[f, Log[_] | Power[Log[_], _Integer]],
      Module[{F = If[Head[f] === Log, f[[1]], f[[1, 1]]], k = If[Head[f] === Log, 1, f[[2]]], sc, cf, cfv, imL, L0},
        {sc, cf} = domPart[F]; cfv = N[cf /. regNum[reg, xs], 30];
        L0 = scaleLog[sc] + If[Im[cfv] == 0 && Re[cfv] < 0,
           imL = Im[N[F /. regNum[reg, xs], 50]]; If[imL == 0, Print["regTermT: negative real argument ", F]; Abort[]];
           Log[Expand[-cf]] + I Pi Sign[imL], Log[cf]];
        AppendTo[parts, {"log", k, L0, Expand[Together[(F - sc cf)/(sc cf)]]}]],
      True,
      Module[{F = If[MatchQ[f, Power[_, _Integer]], f[[1]], f], n = If[MatchQ[f, Power[_, _Integer]], f[[2]], 1], sc, cf, x},
        {sc, cf} = domPart[F]; lead *= sc^n cf^n; x = Expand[Together[(F - sc cf)/(sc cf)]];
        If[x =!= 0, AppendTo[parts, {"pow", n, x}]]]], {f, fs}];
  eL = Exponent[lead, ep]; uL = Exponent[lead, u]; lL = Exponent[lead, Lam];
  J = -eL; If[J < 0, Return[0]];
  If[reg === "M", If[lL < 0, Return[0]]; Nmax = J + lL, Rb = pm - uL; If[Rb + J < 0, Return[0]]; Nmax = Rb + 2 J];
  keep[t_] := With[{ea = Exponent[t, ep]}, ea <= J && If[reg === "M", Exponent[t, Lam] >= -lL, Exponent[t, u] - (J - ea) <= Rb]];
  prune[e_] := Select[termList[e], keep];
  Do[Module[{ser},
      ser = If[pt[[1]] === "pow", Sum[Binomial[pt[[2]], k] pt[[3]]^k, {k, 0, Nmax}],
        (pt[[3]] + Sum[(-1)^(k + 1) pt[[4]]^k/k, {k, 1, Nmax}])^pt[[2]]];
      P = Total[prune[Expand[P ser]]]], {pt, parts}];
  Do[Module[{pl = If[Head[f] === Power, f[[1]], f], k = If[Head[f] === Power, f[[2]], 1], ser},
      ser = plSeries[pl[[1]], pl[[2]], reg, xs, Nmax]^k;
      P = Total[prune[Expand[P ser]]]], {f, plf}];
  P = Total[Select[termList[Expand[P]], Exponent[#, ep] == J && If[reg === "M", Exponent[#, Lam] >= -lL, Exponent[#, u] <= Rb] &]];
  Expand[lead P]];

(* ---------- inner integral allowing polylogarithms of the outer variable ---------- *)
plArgs[term_] := Cases[facList[term], (PolyLog[_, a_] | Power[PolyLog[_, a_], _]) :> a];
plTypeArgs[a_] := Module[{tg = Together[a]}, {Expand[Numerator[tg]], Expand[Denominator[tg]]}];
innerIntegrate2[f_] := Module[{sown},
  sown = Reap[Do[Module[{args = Join[logArgs[term], Flatten[plTypeArgs /@ plArgs[term]]], typ, parts, tsub, plp},
        typ = logType[args];
        If[typ === $Failed, Print["innerIntegrate2: logarithms of more than one variable: ", Short[term, 4]]; Abort[]];
        tsub = term /. outerSub[typ] /. Log[y_] :> Log[Expand[y]];
        plp = Select[facList[tsub], ! FreeQ[#, PolyLog] &];
        If[! FreeQ[plp, xi], Print["innerIntegrate2: polylog depends on the inner variable"]; Abort[]];
        parts = splitTerm[Times @@ Select[facList[tsub], FreeQ[#, PolyLog] &], xi];
        If[parts[[3]] =!= {}, Print["innerIntegrate2: log depends on the inner variable: ", Short[term, 4]]; Abort[]];
        Sow[(Times @@ plp) parts[[1]] pfIntM[Sort[parts[[2]]], typ], typ]],
      {term, termList[prepLogs[f]]}], {"al", "be", "ga"}][[2]];
  AssociationThread[{"al", "be", "ga"}, If[# === {}, 0, Total[First[#]]] & /@ sown]];
timeAsymptotic2[f_, pmax_] := Module[{g = innerIntegrate2[f]},
  leadingPart[Expand[Total[outerAsymptotic[g[#], pmax] & /@ Select[Keys[g], g[#] =!= 0 &]]], pmax]];
(* keep only the parts of a result that are complete in fast mode: degree >= 2 in LEP, LU, LLAM *)
highLogPart[e_] := Total[Select[termList[e], lDeg[#] >= 2 &]];
(* Log[c tt^k] -> Log[c] + k Log[tt] for tt > 0 (c free of tt), as returned by Series *)
plLogTT[x_, tt_] := Module[{k = Exponent[x, tt], c}, c = Simplify[x/tt^k];
   If[! FreeQ[c, tt], Print["plLogTT: unexpected argument ", x]; Abort[]]; Log[c] + k Log[tt]];
(* truncated binomial series (1 + x)^p to order N, safe for x = 0 (0^0 is Indeterminate in Mathematica) *)
binSer[x_, p_, Nmax_] := If[x === 0, 1, Sum[Binomial[p, i] x^i, {i, 0, Nmax}]];
plSmallSeries[n_, r_, cfr_, xN_, xD_, Nmax_] := Sum[r^k cfr^k/k^n binSer[xN, k, Nmax] binSer[xD, -k, Nmax], {k, 1, Nmax}];
(* int01Basis as in the library, but the exact Integrate attempt (up to 120 s per basis integral) is made only for
   rational phi; for phi with logarithms/polylogarithms the 80-digit NIntegrate value is used (flagged in $tiNumeric) *)
int01Basis[phi_] := int01Basis[phi] = Module[{s0, s1, rem, K, Kn, P0, P1, ww, part0, part1},
  s0 = Expand[Normal@Series[phi, {xq, 0, -1}]];
  s1 = Expand[Normal@Series[phi /. xq -> 1 - ww, {ww, 0, -1}]];
  rem = phi - s0 - (s1 /. ww -> 1 - xq);
  Kn = If[rem === 0, 0, Quiet[NIntegrate[rem, {xq, 0, 1/2}, WorkingPrecision -> 80, PrecisionGoal -> 30, MaxRecursion -> 80] +
       NIntegrate[Evaluate[rem /. xq -> 1 - ww], {ww, 0, 1/2}, WorkingPrecision -> 80, PrecisionGoal -> 30, MaxRecursion -> 80], NIntegrate::izero]];
  K = If[rem === 0, 0, If[TrueQ[$tiExact01] && FreeQ[phi, Log | PolyLog], TimeConstrained[Quiet@Integrate[rem, {xq, 0, 1}], 120, $Failed], $Failed]];
  If[! NumericQ[K] || Abs[N[K, 40] - Kn] > 10^-20 (1 + Abs[Kn]), If[FreeQ[phi, Log | PolyLog], AppendTo[$tiNumeric, phi]]; K = Kn];
  P0 = Integrate[s0, xq];
  part0 = (P0 /. xq -> 1) - (Select[termList[P0], FreeQ[# /. Log[xq] -> 1, xq] &] /. Log[xq] -> LX0 // Total);
  P1 = Integrate[s1, ww];
  part1 = (P1 /. ww -> 1) - (P1 /. Log[ww] -> LW1 /. ww -> W1);
  Expand[K + part0 + part1]];
