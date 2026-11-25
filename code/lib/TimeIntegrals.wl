(* ::Package:: *)
(* TimeIntegrals.wl -- the conformal time integrals of [BR] Sec. 3.6 and their late-time asymptotics.
   T[f] = Int_u^Lam du1 Int_u1^Lam du2 f,  al = u1 - u, be = u2 - u1 (u2 - u = al + be), Lam = 1/H, Lp = Lam - u.
   Input f: a sum of terms, each a product of numbers, powers of u, ep, Lam and integer powers of linear forms in
   al, be, u, ep, Lam (complex coefficients allowed), times logarithms of such forms (positive constant factors such
   as 2 H inside a logarithm are split off by prepLogs). Every form must keep a fixed sign or a nonzero imaginary
   part on the domain, so that the principal logarithm is continuous there.
   Output: the asymptotic form for ep -> 0 (coefficient of ep^0 with ln ep kept) and then u -> 0 at fixed Lam
   (powers u^p with p <= pmax kept), as a polynomial in LEP = ln ep, LU = ln u, LLAM = ln Lam.
   Method:
     1. Inner integral, exact, by partial fractions (pfInt), over the variable the logarithms do not depend on:
          no log or a log of al: outer v = al, inner be in [0, Lp - v];  log of be: outer v = be, inner al in
          [0, Lp - v];  log of al + be: outer v = al + be, inner al in [0, v].
     2. Outer integral by regions, with cutoffs ep << Dl, Dl' << u << V, V' << Lam:
          S  v = ep a,            a in [0, Dl/ep]       ep -> 0 at fixed a (then u/Lam -> 0),
          M  v = u t,             t in [Dl/u, V/u]      ep -> 0, then Lam -> oo at fixed t,
          L  v = Lp (1 - s),      s in [V'/Lp, 1 - V/Lp] ep -> 0, then u -> 0 at fixed s,
          M' v = Lp - u t,        t in [Dl'/u, V'/u]    as M,
          S' v = Lp - ep a,       a in [0, Dl'/ep]      as S.
        Neighbouring regions meet at the same v, so the powers of the cutoffs cancel between them and can be dropped.
        (With v = Lam - u - Lam s the L region started at v = V - u: the strip [V - u, V] was counted twice, an error
        u g(V) that is not a power of V when g does not decay, e.g. Int dv u^-4 lost its -u^-3.)
        M' and S' are the corner v -> Lp, where the inner range Lp - v of the outer types al and be shrinks to the scales
        u and ep of the inner integrand (forms Lam - v, Lp - v - i c ep of the inner limit). For be the corner is
        u2 -> Lam at small u1 and is not power suppressed (e.g. Int dbe Int_0^{Lp-be} dal ln(be - i ep)/((al - i ep)
        u^2 u1^2) gets -ln Lam/u^3 from it). M', S' are the regions M, S of g(Lp - w); terms of g free of Lam (all of
        type ga, and for al and be the terms of the lower inner limit) are regular at v = Lp, give only powers of the
        cutoffs there and are skipped.
        M is split at t = 1 (t > 1 is mapped to tau = 1/t). For a log of be the partial fractions in al have spurious
        poles at v = u (the poles of 1/u1 and 1/(al + be) coincide there); the split is then at t = 1 -+ etaC and the
        etaC dependence must cancel (checked).
     3. Region integrals are expanded at their cutoffs and only cutoff^0 terms are kept; the logarithms of the cutoffs
        must cancel between neighbouring regions (checked).
     4. Constants of the regularized region integrals: exact when the integrand is rational; otherwise Integrate,
        accepted only if it agrees with NIntegrate, else the NIntegrate value (flagged in $tiNumeric). *)

(* ---------- generic helpers ---------- *)
facList[e_] := If[Head[e] === Times, List @@ e, {e}];
termList[e_] := Module[{x = Expand[e]}, If[Head[x] === Plus, List @@ x, {x}]];
$tiNumeric = {};

(* split positive constant factors (numbers, H, Lam) off the arguments of logarithms; H = 1/Lam *)
prepLogs[e_] := e /. H -> 1/Lam /. Log[x_] :> splitLog[x];
splitLog[x_] := Module[{fs = facList[Together[x]], pos, rest},
  pos = Select[fs, (NumericQ[#] && Positive[#]) || MatchQ[#, Lam | Power[Lam, _]] &];
  rest = Expand[Times @@ Complement[fs, pos]];
  Total[Log /@ pos] + If[rest === 1, 0, Log[rest]] /. Log[Lam] -> LLAM /. Log[Power[Lam, n_]] :> n LLAM];

(* {factor free of x, {{base, exponent}} with bases linear in x, {log arguments depending on x}} *)
splitTerm[term_, x_] := Module[{c = 1, pw = {}, lg = {}},
  Do[Which[
      FreeQ[f, x], c *= f,
      MatchQ[f, Log[_]], AppendTo[lg, f[[1]]],
      MatchQ[f, Power[Log[_], _Integer?Positive]], lg = Join[lg, ConstantArray[f[[1, 1]], f[[2]]]],
      MatchQ[f, Power[_, _Integer]], AppendTo[pw, {f[[1]], f[[2]]}],
      True, AppendTo[pw, {f, 1}]], {f, facList[term]}];
  If[! AllTrue[pw, Exponent[#[[1]], x] == 1 &], Print["splitTerm: base not linear in ", x, ": ", term]; Abort[]];
  {c, pw, lg}];

(* ---------- 1. inner integral: Int_x0^x1 dx Prod base^n, bases linear in x, poles off the path ---------- *)
pfInt[pw_, x_, x0_, x1_] := Module[{num = 1, pl = <||>, k, p, keys, den, q, Q, res, others, m, A, y},
  Do[k = Coefficient[f[[1]], x];
    If[f[[2]] > 0, num *= f[[1]]^f[[2]],
      p = Expand[-(f[[1]] - k x)/k]; num *= k^f[[2]]; pl[p] = Lookup[pl, Key[p], 0] - f[[2]]], {f, pw}];
  keys = Keys[pl];
  den = Product[(x - pp)^pl[pp], {pp, keys}];
  q = PolynomialQuotient[Expand[num], Expand[den], x];
  Q = Integrate[q, x];
  res = (Q /. x -> x1) - (Q /. x -> x0);
  Do[m = pl[pp];
    others = num Product[(x - qq)^-pl[qq], {qq, DeleteCases[keys, pp]}] /. x -> pp + y;
    Do[A = SeriesCoefficient[others, {y, 0, r}];
      res += A If[m - r == 1, Log[x1 - pp] - Log[x0 - pp], ((x1 - pp)^(1 - m + r) - (x0 - pp)^(1 - m + r))/(1 - m + r)],
      {r, 0, m - 1}], {pp, keys}];
  res];

logArgs[term_] := Cases[facList[term], (Log[a_] | Power[Log[a_], _]) :> a];
logType[args_] := Module[{t = DeleteDuplicates[Which[FreeQ[#, al | be], Nothing, FreeQ[#, be], "al", FreeQ[#, al], "be",
        Expand[Coefficient[#, al] - Coefficient[#, be]] === 0, "ga", True, "mixed"] & /@ args]},
  Which[t === {}, "al", MatchQ[t, {"al" | "be" | "ga"}], t[[1]], True, $Failed]];
outerSub = <|"al" -> {al -> vv, be -> xi}, "be" -> {be -> vv, al -> xi}, "ga" -> {al -> xi, be -> vv - xi}|>;
innerLims = <|"al" -> {0, Lam - u - vv}, "be" -> {0, Lam - u - vv}, "ga" -> {0, vv}|>;

(* outer integrands g[type](vv); the inner integral of a given x-structure is computed once (pfIntM) *)
pfIntM[pw_, typ_] := pfIntM[pw, typ] = pfInt[pw, xi, Sequence @@ innerLims[typ]];
innerIntegrate[f_] := Module[{sown},
  sown = Reap[Do[Module[{typ = logType[logArgs[term]], parts},
        If[typ === $Failed, Print["innerIntegrate: logarithms of more than one variable: ", term]; Abort[]];
        parts = splitTerm[term /. outerSub[typ] /. Log[y_] :> Log[Expand[y]], xi];
        If[parts[[3]] =!= {}, Print["innerIntegrate: log depends on the inner variable: ", term]; Abort[]];
        Sow[parts[[1]] pfIntM[Sort[parts[[2]]], typ], typ]],
      {term, termList[prepLogs[f]]}], {"al", "be", "ga"}][[2]];
  AssociationThread[{"al", "be", "ga"}, If[# === {}, 0, Total[First[#]]] & /@ sown]];

(* ---------- 2. region expansion of the outer integrand ---------- *)
regSub = <|"S" -> {vv -> ep aS}, "M" -> {vv -> u tM}, "L" -> {vv -> (Lam - u) (1 - sL)}|>;
(* Jacobian = regJac (1 + regJac1): leading monomial and relative correction *)
regJac = <|"S" -> ep, "M" -> u, "L" -> Lam|>;
regJac1 = <|"S" -> 0, "M" -> 0, "L" -> -u/Lam|>;
regVar = <|"S" -> aS, "M" -> tM, "L" -> sL|>;
regNum[reg_, xs_] := {Lam -> 10^6, u -> 1, ep -> 10^-12, regVar[reg] -> xs};
scaleLog = <|Lam -> LLAM, u -> LU, ep -> LEP|>;

(* dominant part of a form homogeneous of degree one in Lam, u, ep: {scale, coefficient} *)
domPart[L_] /; ! FreeQ[L, _Real | _Complex?InexactNumberQ] := (Print["domPart: inexact number in ", L]; Abort[]);
domPart[L_] := Module[{e = Expand[L], A, B, C},
  A = Coefficient[e, Lam]; B = Coefficient[e, u]; C = Coefficient[e, ep];
  If[Expand[e - Lam A - u B - ep C] =!= 0 || ! FreeQ[{A, B, C}, Lam | u | ep],
    Print["domPart: not a homogeneous linear form: ", L]; Abort[]];
  Which[A =!= 0, {Lam, A}, B =!= 0, {u, B}, C =!= 0, {ep, C}, True, Print["domPart: zero form"]; Abort[]]];
regPow[L_, n_, reg_, xs_] := Module[{sc, cf}, {sc, cf} = domPart[L];
  sc^n cf^n (1 + Together[(L - sc cf)/(sc cf)])^n];
regLog[L_, reg_, xs_] := Module[{sc, cf, cfv, imL, out},
  {sc, cf} = domPart[L];
  cfv = N[cf /. regNum[reg, xs], 30];
  out = scaleLog[sc] + Log[1 + Together[(L - sc cf)/(sc cf)]];
  If[Im[cfv] == 0 && Re[cfv] < 0,
    imL = Im[N[L /. regNum[reg, xs], 50]];
    If[imL == 0, Print["regLog: negative real argument ", L]; Abort[]];
    out + Log[Expand[-cf]] + I Pi Sign[imL],
    out + Log[cf]]];
regFac[f_, reg_, xs_] := Which[
  FreeQ[f, Lam | u | ep], f,
  MatchQ[f, Log[_]], regLog[f[[1]], reg, xs],
  MatchQ[f, Power[Log[_], _Integer]], regLog[f[[1, 1]], reg, xs]^f[[2]],
  MatchQ[f, Power[_, _Integer]], regPow[f[[1]], f[[2]], reg, xs],
  True, regPow[f, 1, reg, xs]];

(* region integrand at ep^0; S, L: powers u^p, p <= pmax; M: powers Lam^q, q >= 0.
   A term c u^p m (c: numbers and the symbols LEP, LU, LLAM) is expanded as c u^p regTerm[m, ..., pmax - p], memoized *)
coefSplit[t_] := Module[{fs = facList[t], c, p, m},
  c = Select[fs, FreeQ[#, vv | ep | Lam | u] &];
  p = Total[Cases[fs, u -> 1] ~Join~ Cases[fs, Power[u, n_] :> n]];
  m = Select[fs, ! FreeQ[#, vv | ep | Lam | u] && ! MatchQ[#, u | Power[u, _]] &];
  {Times @@ c, p, Times @@ m}];
(* power counting before the expansion (exact bounds, no approximation): in each region every factor is ep-, u- or
   Lam-scaled; a net positive power of ep cannot be cancelled by the expansions (they only add powers of ep), and
   the expansions can lower the power of u at most by one per power of ep they supply. *)
regScale[F_, reg_] := Module[{e = Expand[F], av, au, al, ae},
  av = Coefficient[e, vv]; au = Coefficient[e, u]; al = Coefficient[e, Lam]; ae = Coefficient[e, ep];
  Switch[reg,
    "S", Which[al =!= 0, Lam, au =!= 0, u, True, ep],
    "M", Which[al =!= 0, Lam, au =!= 0 || av =!= 0, u, True, ep],
    "L", Which[al =!= 0 || av =!= 0, Lam, au =!= 0, u, True, ep]]];
regZeroQ[m_, reg_, pm_] := Module[{fs = facList[m], eTot, nU},
  eTot = If[reg === "S", 1, 0]; nU = If[reg === "M", 1, 0];
  Do[Which[
      MatchQ[f, Log[_] | Power[Log[_], _]] || FreeQ[f, vv | u | ep | Lam], Null,
      MatchQ[f, Power[_, _Integer]], With[{sc = regScale[f[[1]], reg]}, If[sc === ep, eTot += f[[2]]]; If[sc === u, nU += f[[2]]]],
      True, With[{sc = regScale[f, reg]}, If[sc === ep, eTot += 1]; If[sc === u, nU += 1]]],
    {f, fs}];
  Which[eTot > 0, True, reg =!= "M" && nU + eTot > pm, True, True, False]];
regTerm[m_, reg_, xs_, pm_] := regTerm[m, reg, xs, pm] = If[regZeroQ[m, reg, pm], 0, regTermT[m, reg, xs, pm]];
(* the expansion as a product of truncated series: every factor is (leading monomial) x (1 + x)^n or L0 + ln(1 + x),
   with x a sum of terms carrying ep, u or 1/Lam; the running product keeps only terms that can still reach ep^0 and,
   in S and L, a power of u <= pm (an ep can lower the power of u by at most one), in M a power of Lam >= 0 (the
   powers of Lam only decrease). Same result as regTermX (Series), checked in test_time.wl. *)
regTermT[m_, reg_, xs_, pm_] := Module[{fs = facList[m /. regSub[reg]], lead = regJac[reg], parts = {}, eL, uL, lL, J, Rb, Nmax, P = 1, prune, keep},
  If[regJac1[reg] =!= 0, AppendTo[parts, {"pow", 1, regJac1[reg]}]];
  Do[Which[
      FreeQ[f, u | ep | Lam], lead *= f,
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
  P = Total[Select[termList[Expand[P]], Exponent[#, ep] == J && If[reg === "M", Exponent[#, Lam] >= -lL, Exponent[#, u] <= Rb] &]];
  Expand[lead P]];
regTermX[m_, reg_, xs_, pm_] := Module[{s = regJac[reg] (1 + regJac1[reg]) Times @@ (regFac[#, reg, xs] & /@ facList[m /. regSub[reg]])},
  s = Coefficient[Normal@Series[s, {ep, 0, 0}], ep, 0];
  Expand[Total[If[reg === "M", Normal@Series[#, {Lam, Infinity, 0}], Normal@Series[#, {u, 0, pm}]] & /@ termList[s]]]];
regionIntegrand[0, __] := 0;
regionIntegrand[g_, reg_, xs_, pmax_] := Total[Function[t, Module[{c, p, m}, {c, p, m} = coefSplit[t];
     c u^p regTerm[m, reg, xs, pmax - p]]] /@ termList[g]];

(* ---------- 3. integrals over (0,1): basis x^n (1+x)^m (1-x)^k Log[x]^a Log[1+x]^b Log[1-x]^c ---------- *)
(* result in LX0 = ln x0 (x0 -> 0, powers dropped) and W1 = 1 - x1, LW1 = ln W1 (powers <= 0 kept) *)
int01Basis[phi_] := int01Basis[phi] = Module[{s0, s1, rem, K, Kn, P0, P1, ww, part0, part1},
  s0 = Expand[Normal@Series[phi, {xq, 0, -1}]];
  s1 = Expand[Normal@Series[phi /. xq -> 1 - ww, {ww, 0, -1}]];
  rem = phi - s0 - (s1 /. ww -> 1 - xq);
  (* the subtracted terms cancel near the endpoints, hence the high working precision *)
  Kn = If[rem === 0, 0, Quiet[NIntegrate[rem, {xq, 0, 1/2}, WorkingPrecision -> 80, PrecisionGoal -> 30, MaxRecursion -> 80] +
       NIntegrate[Evaluate[rem /. xq -> 1 - ww], {ww, 0, 1/2}, WorkingPrecision -> 80, PrecisionGoal -> 30, MaxRecursion -> 80], NIntegrate::izero]];
  K = If[rem === 0, 0, If[TrueQ[$tiExact01], TimeConstrained[Quiet@Integrate[rem, {xq, 0, 1}], 120, $Failed], $Failed]];
  If[! NumericQ[K] || Abs[N[K, 40] - Kn] > 10^-20 (1 + Abs[Kn]), AppendTo[$tiNumeric, phi]; K = Kn];
  P0 = Integrate[s0, xq];
  part0 = (P0 /. xq -> 1) - (Select[termList[P0], FreeQ[# /. Log[xq] -> 1, xq] &] /. Log[xq] -> LX0 // Total);
  P1 = Integrate[s1, ww];
  part1 = (P1 /. ww -> 1) - (P1 /. Log[ww] -> LW1 /. ww -> W1);
  Expand[K + part0 + part1]];
(* integral of a sum of terms in xq over [x0, x1]: terms collected by their xq-dependent part, each part integrated once *)
xPart[t_] := Times @@ Select[facList[t], ! FreeQ[#, xq] &];
int01X[phi_] := int01X[phi] = Module[{rat = Times @@ Select[facList[phi], FreeQ[#, Log] &], lg},
  lg = Times @@ Select[facList[phi], ! FreeQ[#, Log] &];
  Total[Function[a, Module[{k = Times @@ Select[facList[a], FreeQ[#, xq] &]}, k int01Basis[a lg/k]]] /@ termList[Apart[rat, xq]]]];
int01[e_] := Total[KeyValueMap[#2 int01X[#1] &, GroupBy[termList[e], xPart, Total[Function[t, t/xPart[t]] /@ #] &]]];

(* canonical logarithms of positive forms in x on (0,1) *)
canon01[e_, x_] := e /. Log[L_] /; ! FreeQ[L, x] :> Module[{k = Coefficient[L, x], b = Expand[L - Coefficient[L, x] x]},
     Which[b === 0, Log[k] + Log[x], Expand[k - b] === 0, Log[k] + Log[1 + x], Expand[k + b] === 0, Log[b] + Log[1 - x],
       True, Print["canon01: unexpected logarithm ", L]; Abort[]]];

(* ---------- 4. S region: Int_0^A da g0(a), A = Dl/ep -> oo, complex poles ---------- *)
symQ[f_] := FreeQ[f, aS] && ! NumericQ[f];
symPart[t_] := Times @@ Select[facList[t], symQ];
sGroups[e_] := GroupBy[termList[e], symPart, Total[Function[t, t/symPart[t]] /@ #] &];
(* ln(k a + b) - ln a for a = 1/tt -> oo, with the branch fixed when k < 0 lies on the cut *)
logLarge[k_, b_, tt_] := If[Im[k] == 0 && k < 0,
  If[Im[b] == 0, Print["logLarge: real negative argument"]; Abort[]]; Log[-k] + I Pi Sign[Im[b]] + Log[1 + b tt/k],
  Log[k] + Log[1 + b tt/k]];
sIntGroup[ph_] := Module[{asy, ck, hasLog, rat, Kn, K, tt, growth, sub, xx},
  (* large-a behaviour: ln(k a + b) = LAa + ln k + ln(1 + b/(k a)) *)
  asy = Expand[Normal@Series[ph /. Log[L_] /; ! FreeQ[L, aS] :> LAa + logLarge[Coefficient[L, aS], Expand[L - Coefficient[L, aS] aS], tt] /.
      aS -> 1/tt, {tt, 0, 1}]];
  (* terms that do not decay (a^m ln^k a, m >= 0) integrate to (Dl/ep)^(m+1) ln^k: power divergences in ep, dropped *)
  growth = Total[Select[DeleteCases[termList[asy], 0], Exponent[# /. LAa -> 1, tt] <= 0 &]];
  ck = CoefficientList[Coefficient[asy, tt, 1], LAa];
  hasLog = ! FreeQ[ph, Log[_?(! FreeQ[#, aS] &)]];
  If[! hasLog,
    (* exact: partial fractions from a lower cutoff dS, large-A expansion *)
    rat = Total[Function[t, Module[{p = splitTerm[t, aS]}, p[[1]] pfInt[p[[2]], aS, dS, AA]]] /@ termList[ph]];
    rat = rat /. Log[L_] /; ! FreeQ[L, AA] :> LAa + logLarge[Coefficient[L, AA], Expand[L - Coefficient[L, AA] AA], 1/AA];
    rat = rat /. Log[L_] /; ! FreeQ[L, dS] :> Module[{l0 = L /. dS -> 0}, If[l0 === 0, LdS + Log[Expand[L/dS]], Log[l0] + Log[Expand[L/l0]]]];
    rat = Coefficient[Expand[Normal@Series[rat /. AA -> 1/tt, {tt, 0, 0}]], tt, 0];
    rat = Coefficient[Expand[Normal@Series[rat, {dS, 0, 0}]], dS, 0];
    If[! FreeQ[rat, LdS], Print["sInt: ln of the lower cutoff does not cancel"]; Abort[]];
    rat,
    (* logarithms: Int_0^A [ph - growth - sum_k ck ln^k(1+a)/(1+a)] -> K; the subtracted terms are integrated exactly *)
    sub = ph - (growth /. tt -> 1/aS /. LAa -> Log[aS]) - Sum[ck[[k + 1]] Log[1 + aS]^k/(1 + aS), {k, 0, Length[ck] - 1}];
    Kn = sNumConst[sub];
    K = If[TrueQ[$tiExact], TimeConstrained[Quiet@Integrate[sub, {aS, 0, Infinity}], 30, $Failed], $Failed];
    If[! NumericQ[K] || Abs[N[K, 30] - Kn] > 10^-14 (1 + Abs[Kn]), AppendTo[$tiNumeric, ph]; K = Kn];
    K + Sum[ck[[k + 1]] LAa^(k + 1)/(k + 1), {k, 0, Length[ck] - 1}]]];
(* Int_0^oo sub da for sub = O(ln^k a/a^2): NIntegrate on [0, R], tail from the large-a expansion *)
sNumConst[sub_] := Module[{R = 1000, tt, as, tail},
  as = Expand[Normal@Series[sub /. Log[L_] /; ! FreeQ[L, aS] :> LAa + logLarge[Coefficient[L, aS], Expand[L - Coefficient[L, aS] aS], tt] /.
       aS -> 1/tt, {tt, 0, 8}]];
  If[! AllTrue[DeleteCases[termList[as], 0], Exponent[# /. LAa -> 1, tt] >= 2 &], Print["sNumConst: subtracted integrand not O(1/a^2)"]; Abort[]];
  tail = Total[Function[t, Module[{m = Exponent[t /. LAa -> 1, tt], k = Exponent[t, LAa]},
       (t /. {tt -> 1, LAa -> 1}) Integrate[aa^-m Log[aa]^k, {aa, R, Infinity}, Assumptions -> m > 1]]] /@ DeleteCases[termList[as], 0]];
  Quiet[NIntegrate[Evaluate[sub], {aS, 0, 1, 10, 100, R}, WorkingPrecision -> 40, PrecisionGoal -> 20, MaxRecursion -> 50],
    {NIntegrate::izero}] + N[tail, 40]];
$tiExact = True; $tiExact01 = True;
(* the memo tables of the universal basis integrals, kept on disk between runs *)
saveBasisCache[file_] := Module[{d1 = DownValues[int01Basis], d2 = DownValues[Jint]}, basisCacheData = {d1, d2}; DumpSave[file, basisCacheData]];
loadBasisCache[file_] := If[FileExistsQ[file], Get[file];
   DownValues[int01Basis] = Union[DownValues[int01Basis], basisCacheData[[1]]]; DownValues[Jint] = Union[DownValues[Jint], basisCacheData[[2]]]];
sIntOld[e_] := Total[KeyValueMap[#1 sIntGroup[#2] &, sGroups[e]]];

(* S region by universal basis integrals. Every term is brought to c a^m Prod (a - q)^n Prod Log[a - q'], partial
   fractions in a give A (a - p)^-n, and each Jint[n, p, {q'}] = Int_dS^AA (a - p)^-n Prod Log[a - q'] da is computed
   once: as LAa = ln AA, LdS = ln dS and a constant (powers of AA and dS dropped). The slopes k of the forms k a + b
   are real and Im b is constant, so the principal logarithms are continuous on a >= 0. *)
sLogCanon[L_] := Module[{k = Coefficient[L, aS], b, q},
  b = Expand[L - k aS];
  If[k === 0, Return[Log[L]]];
  If[! (NumericQ[k] && Im[k] == 0), Print["sLogCanon: complex slope in ", L]; Abort[]];
  q = -b/k;
  If[k > 0, Log[k] + sLg[q],
    If[Im[q] == 0, Print["sLogCanon: negative slope and real point in ", L]; Abort[]];
    Log[-k] + sLg[q] + I Pi Sign[Im[q]]]];      (* k (a - q) = -|k| (a - q), ln(-z) = ln z + i pi sgn(Im q) *)
(* partial fractions of Prod base^n in x: {A, p, n} = A (x - p)^-n (n >= 1); {A, 0, -m} = A x^m (polynomial part) *)
pfDecomp[pw_, x_] := Module[{num = 1, pl = <||>, k, p, keys, den, q, res = {}, others, m, y},
  Do[k = Coefficient[f[[1]], x];
    If[f[[2]] > 0, num *= f[[1]]^f[[2]],
      p = Expand[-(f[[1]] - k x)/k]; num *= k^f[[2]]; pl[p] = Lookup[pl, Key[p], 0] - f[[2]]], {f, pw}];
  keys = Keys[pl];
  den = Product[(x - pp)^pl[pp], {pp, keys}];
  q = If[keys === {}, Expand[num], PolynomialQuotient[Expand[num], Expand[den], x]];
  If[q =!= 0, res = Join[res, Table[{Coefficient[q, x, j], 0, -j}, {j, 0, Exponent[q, x]}]]];
  Do[m = pl[pp];
    others = num Product[(x - qq)^-pl[qq], {qq, DeleteCases[keys, pp]}] /. x -> pp + y;
    Do[AppendTo[res, {SeriesCoefficient[others, {y, 0, r}], pp, m - r}], {r, 0, m - 1}], {pp, keys}];
  DeleteCases[res, {0, _, _}]];
sInt[e_] := Module[{tot = 0},
  Do[Module[{c = 1, pw = {}, lg = {}, logSum, pf},
      Do[Which[FreeQ[f, aS], c *= f,
          MatchQ[f, Log[_]], AppendTo[lg, f[[1]]],
          MatchQ[f, Power[Log[_], _Integer?Positive]], lg = Join[lg, ConstantArray[f[[1, 1]], f[[2]]]],
          MatchQ[f, Power[_, _Integer]], AppendTo[pw, {f[[1]], f[[2]]}],
          True, AppendTo[pw, {f, 1}]], {f, facList[t]}];
      pw = Function[f, Module[{k = Coefficient[f[[1]], aS]}, c *= k^f[[2]]; {Expand[f[[1]]/k], f[[2]]}]] /@ pw;
      logSum = Expand[Times @@ (sLogCanon /@ lg)];
      pf = pfDecomp[pw, aS];
      Do[Module[{cl = Times @@ Select[facList[lt], FreeQ[#, sLg] &],
          ql = Sort[Flatten[Replace[Select[facList[lt], ! FreeQ[#, sLg] &], {sLg[q_] :> {q}, Power[sLg[q_], n_] :> ConstantArray[q, n]}, {1}]]]},
          Do[tot += c cl A[[1]] Jint[A[[3]], A[[2]], ql], {A, pf}]], {lt, termList[logSum]}]],
    {t, termList[e]}];
  Expand[tot]];
Jint[n_, p_, ql_] := Jint[n, p, ql] = If[ql === {},
  Which[n == 1, If[p === 0, LAa - LdS, LAa - Log[-p]], n >= 2, If[p === 0, 0, -(-p)^(1 - n)/(1 - n)], True, 0],
  Module[{f, tt, asy, growth, ck, sing = 0, singInt = 0, growthInt, R = 1000, as, tail, K, xx},
    f = If[n >= 1, (aS - p)^-n, aS^-n] Times @@ (Log[aS - #] & /@ ql);
    (* large a: growth a^m ln^k a (m >= 0) and ck ln^k a/a; Int_1^AA: powers of AA dropped *)
    asy = Expand[Normal@Series[f /. Log[L_] /; ! FreeQ[L, aS] :> LAa + Log[Expand[L/aS]] /. aS -> 1/tt, {tt, 0, 1}]];
    growth = Select[DeleteCases[termList[asy], 0], Exponent[# /. LAa -> 1, tt] <= 0 &];
    ck = CoefficientList[Coefficient[asy, tt, 1], LAa];
    growthInt = Total[Function[g, Module[{m = -Exponent[g /. LAa -> 1, tt], k = Exponent[g, LAa], aa},
         -(g /. {tt -> 1, LAa -> 1}) (Integrate[aa^m Log[aa]^k, aa] /. aa -> 1)]] /@ growth];
    (* small a (pole at 0): singular terms a^-j ln^k a, Int_dS^1 exactly *)
    If[n >= 1 && p === 0,
      sing = Expand[Normal@Series[f, {aS, 0, -1}]];
      singInt = Total[Function[g, Module[{j = -Exponent[g /. Log[aS] -> 1, aS], k = Exponent[g, Log[aS]], aa},
           (g /. {Log[aS] -> 1, aS -> 1}) If[j == 1, -LdS^(k + 1)/(k + 1), (Integrate[aa^-j Log[aa]^k, aa] /. aa -> 1)]]] /@
         DeleteCases[termList[sing], 0]]];
    (* constant: [0,1] and [1,R] numerically, [R, oo) from the large-a expansion *)
    as = Expand[Normal@Series[(f - Total[growth /. tt -> 1/aS /. LAa -> Log[aS]] - Sum[ck[[k + 1]] Log[aS]^k/aS, {k, 0, Length[ck] - 1}]) /.
          Log[L_] /; ! FreeQ[L, aS] :> LAa + Log[Expand[L/aS]] /. aS -> 1/tt, {tt, 0, 8}]];
    If[! AllTrue[DeleteCases[termList[as], 0], Exponent[# /. LAa -> 1, tt] >= 2 &], Print["Jint: subtraction incomplete ", {n, p, ql}]; Abort[]];
    tail = Total[Function[g, Module[{m = Exponent[g /. LAa -> 1, tt], k = Exponent[g, LAa], aa},
         (g /. {tt -> 1, LAa -> 1}) Integrate[aa^-m Log[aa]^k, {aa, R, Infinity}]]] /@ DeleteCases[termList[as], 0]];
    K = Quiet[NIntegrate[Evaluate[f - sing], {aS, 0, 1/10, 1}, WorkingPrecision -> 50, PrecisionGoal -> 30, MaxRecursion -> 60] +
        NIntegrate[Evaluate[f - Total[growth /. tt -> 1/aS /. LAa -> Log[aS]] - Sum[ck[[k + 1]] Log[aS]^k/aS, {k, 0, Length[ck] - 1}]],
          {aS, 1, 10, 100, R}, WorkingPrecision -> 50, PrecisionGoal -> 30, MaxRecursion -> 60], {NIntegrate::izero}] + N[tail, 50];
    K + growthInt + singInt + Sum[ck[[k + 1]] LAa^(k + 1)/(k + 1), {k, 0, Length[ck] - 1}]]];

(* ---------- 5. assembly ---------- *)
(* outer integral of g(vv) for a given outer type, in two stages: the region integrands (linear in g, so they can be
   accumulated over many integrands of the same outer type) and the region integrals *)
(* corner regions M', S': the regions M, S of g(Lp - w), only for the terms of g that depend on Lam *)
reflectOuter[e_] := e /. vv -> Lam - u - vv;
cornerPart[g_] := reflectOuter[Total[Select[termList[g], ! FreeQ[#, Lam] &]]];
outerRegions[g_, pmax_] := Module[{gc = cornerPart[g]},
  <|"S" -> regionIntegrand[g, "S", 1/3, pmax], "Ml" -> regionIntegrand[g, "M", 1/2, pmax],
    "Mu" -> regionIntegrand[g, "M", 3, pmax], "L" -> regionIntegrand[g, "L", 1/2, pmax],
    "S2" -> regionIntegrand[gc, "S", 1/3, pmax], "Ml2" -> regionIntegrand[gc, "M", 1/2, pmax],
    "Mu2" -> regionIntegrand[gc, "M", 3, pmax]|>];
(* S region from a = 0 to a = Dl/ep, ldl = ln Dl *)
sFinish[0, _] := 0;
sFinish[RS_, ldl_] := Module[{S = sInt[RS] /. LAa -> ldl - LEP},
  If[Chop[N[D[S, LdS], 30], 10^-12] =!= 0, Print["outerFinish: ln of the S cutoff at a = 0 does not cancel: ", Short[Chop[N[D[S, LdS], 20], 10^-12], 5]]];
  S /. LdS -> 0];
(* M region from t = Dl/u to t = V/u, split at t = 1 -+ etaC (t > 1: tau = 1/t); ldl, lv, leta = ln Dl, ln V, ln etaC *)
mFinish[0, 0, __] := 0;
mFinish[Rl_, Ru_, ldl_, lv_, leta_] := Module[{Ml, Mu, Mr},
  Ml = int01[canon01[Rl, tM] /. tM -> xq] /. {LX0 -> ldl - LU, W1 -> etaC, LW1 -> Log[etaC]};
  Mu = Ru /. Log[L_] /; ! FreeQ[L, tM] :> Log[Expand[(L /. tM -> 1/tq) tq]] - Log[tq];
  Mu = Expand[Mu /. tM -> 1/tq] /tq^2;
  Mr = int01[canon01[Mu, tq] /. tq -> xq] /. {LX0 -> LU - lv, W1 -> etaC/(1 + etaC), LW1 -> Log[etaC/(1 + etaC)]};
  (* the eta dependence sits in exact terms only; Series on the numerical constants would lose their precision *)
  Mu = GroupBy[termList[Ml + Mr], FreeQ[#, etaC] &, Total];
  Mu = Expand[Normal@Series[Lookup[Mu, False, 0], {etaC, 0, 0}] /. Log[etaC] -> leta] + Lookup[Mu, True, 0];
  If[! AllTrue[Table[Chop[N[Coefficient[Mu, etaC, -k], 30], 10^-12], {k, 1, 8}], # === 0 &], Print["outerFinish: powers of eta do not cancel"]];
  Coefficient[Mu, etaC, 0]];
outerFinish[R_, pmax_] := Module[{S, M, L, Cor, kU, tot, chk, cut = {LDL, LV, LETA, LDL2, LV2, LETA2}},
  S = sFinish[R["S"], LDL];
  M = mFinish[R["Ml"], R["Mu"], LDL, LV, LETA];
  (* L: s from x0 = V'/Lp to x1 = 1 - V/Lp; powers of x0 and W1 = 1 - x1 are powers of V', V: they cancel against M',
     M or vanish. ln W1 = ln V - ln Lam - ln(1 - u/Lam), ln x0 likewise; the series as far as it can reach u^pmax *)
  L = int01[canon01[R["L"], sL] /. sL -> xq];
  L = Coefficient[Expand[L], W1, 0];
  kU = pmax - Min[Append[Exponent[# /. LU -> 1, u] & /@ DeleteCases[termList[D[L, LW1] + D[L, LX0]], 0], pmax]];
  L = Expand[L /. {LW1 -> LV - LLAM + Sum[(u/Lam)^k/k, {k, 1, kU}], LX0 -> LV2 - LLAM + Sum[(u/Lam)^k/k, {k, 1, kU}]}];
  (* corner *)
  Cor = sFinish[Lookup[R, "S2", 0], LDL2] + mFinish[Lookup[R, "Ml2", 0], Lookup[R, "Mu2", 0], LDL2, LV2, LETA2];
  tot = leadingPart[Expand[S + M + L + Cor], pmax];
  chk = Chop[Expand[N[D[tot, #] & /@ cut, 30]], 10^-12];
  If[! AllTrue[chk, # === 0 &], Print["outerFinish: cutoff logarithms do not cancel: ", Short[chk, 5]]];
  tot = Expand[tot /. Thread[cut -> 0]];
  tot];
outerAsymptotic[g_, pmax_] := outerFinish[outerRegions[g, pmax], pmax];
(* the same for outer terms collected over many integrands, acc[{outer type, power p of u, monomial m}] = c for the sum
   of c u^p m. Region names: {region, sample point, corner}; a corner region takes the reflected monomial, and only
   monomials that depend on Lam, as cornerPart does *)
regSpec = <|"S" -> {"S", 1/3, False}, "Ml" -> {"M", 1/2, False}, "Mu" -> {"M", 3, False}, "L" -> {"L", 1/2, False},
   "S2" -> {"S", 1/3, True}, "Ml2" -> {"M", 1/2, True}, "Mu2" -> {"M", 3, True}|>;
regMono[m_, r_, pm_] := With[{sp = regSpec[r]}, Which[! sp[[3]], regTerm[m, sp[[1]], sp[[2]], pm],
   FreeQ[m, Lam], 0, True, regTerm[reflectOuter[m], sp[[1]], sp[[2]], pm]]];
emptyRegions[] := Module[{ty, rg}, Association[Table[ty -> Association[Table[rg -> 0, {rg, Keys[regSpec]}]], {ty, {"al", "be", "ga"}}]]];
(* region integrands of the regions regs added to R0 (outer type -> region -> integrand), collected in chunks and expanded
   once per chunk (adding term by term to one growing sum costs time quadratic in the number of monomials) *)
accRegions[acc_, pmax_, R0_, regs_] := Module[{R = R0, ch, k, rg, s},
  If[! SubsetQ[Keys[regSpec], regs] || ! AllTrue[Values[R0], SubsetQ[Keys[#], regs] &], Print["accRegions: unknown region in ", regs]; Abort[]];
  Do[Module[{sown = Reap[Do[Module[{c = acc[k], ty = k[[1]], p = k[[2]], m = k[[3]]}, If[c =!= 0,
            Do[Sow[c u^p regMono[m, rg, pmax - p], regTag[ty, rg]], {rg, regs}]]], {k, ch}], _regTag, Rule][[2]]},
      Do[R[s[[1, 1]], s[[1, 2]]] = Expand[R[s[[1, 1]], s[[1, 2]]] + Total[s[[2]]]], {s, sown}]],
    {ch, Partition[Keys[acc], UpTo[5000]]}];
  R];
accAsymptotic[acc_, pmax_] := Module[{R = accRegions[acc, pmax, emptyRegions[], Keys[regSpec]], ty},
  Expand[Total[Table[If[AllTrue[Values[R[ty]], # === 0 &], 0, outerFinish[Expand /@ R[ty], pmax]], {ty, {"al", "be", "ga"}}]]]];

(* keep u^p with p <= pmax (Lam^q, q >= 0) *)
leadingPart[e_, pmax_] := Total[Select[termList[e], Exponent[# /. {LU -> 1}, u] <= pmax &]];
timeAsymptotic[f_, pmax_] := Module[{g = innerIntegrate[f]},
  leadingPart[Expand[Total[outerAsymptotic[g[#], pmax] & /@ Select[Keys[g], g[#] =!= 0 &]]], pmax]];

(* in TW's variables: LE = ln(H ep), LUH = ln(H u); ln Lam must drop out (relative to the size of the coefficients:
   the numerical constants carry about 20 digits) *)
toTW[e_] := Module[{r = Expand[e /. {LEP -> LE + LLAM, LU -> LUH + LLAM}], sc},
  sc = Max[Join[{1}, Abs[Cases[Quiet[N[r, 30], N::meprec], _Real | _Complex, Infinity]]]];
  If[Quiet[Chop[N[Expand[D[r, LLAM]], 30], 10^-12 sc], N::meprec] =!= 0, Print["toTW: ln Lam does not drop out"]];
  Expand[r /. LLAM -> 0]];

(* ---------- numerical check: inner integral exact, outer by NIntegrate ---------- *)
timeNumeric[f_, vals_] := Module[{g = innerIntegrate[f], lp, tot = 0, uu = u /. vals, ee = ep /. vals},
  lp = (Lam - u) /. vals;
  Do[If[g[k] =!= 0,
      tot += NIntegrate[Evaluate[g[k] /. LLAM -> Log[Lam] /. vals], {vv, 0, ee, 10 ee, uu/10, uu, 10 uu, lp},
        WorkingPrecision -> 30, PrecisionGoal -> 12, MaxRecursion -> 40]], {k, Keys[g]}];
  tot];
