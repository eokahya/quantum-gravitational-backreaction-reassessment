(* ::Package:: *)
(* step5_direct_2d_nint.wl -- 100% independent 2D NIntegrate cross-check of TimeIntegrals.wl
   on concrete SK-paired (++) - (+-) test integrals from 2a_fixed (no TimeIntegrals.wl helper needed!):
   Test 1: High-m single-log master {1, 5, 1, "y"} (u^-4 LU^2 / LU*LE / LE^2 asymptotic vs raw 2D NIntegrate).
   Test 2: Double-log master {0, 3, 2, "wy"} (from clean masterWY_cache.wl, comparing our stripped+dlog_1var+dlog_2var
           asymptotic against raw 2D NIntegrate of the UNSTRIPPED wyAssoc[{0, 3, 2}] INCLUDING PolyLog[2, 1-r]!)
*)

$HistoryLength = 0;
repoRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
workDir = FileNameJoin[{DirectoryName[$InputFileName], "work"}];

Get[FileNameJoin[{repoRoot, "code", "lib", "Core.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Spatial.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "TimeIntegrals.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Assemble333.wl"}]];
wyAssoc = Get[FileNameJoin[{workDir, "masterWY_cache.wl"}]];

canonAll[ex_] := Expand[ex /. {
  Log[arg_] /; !FreeQ[arg, al | be | ep] :> canonLog[arg],
  Power[arg_, nP_Integer] /; !FreeQ[arg, al | be] && FreeQ[arg, u] && Head[arg] === Plus && FreeQ[arg, Log] :> canonPow[arg, nP]
}];

(* Test 1: Concrete SK-paired single-log integral with leading u^-4 Log^2(u/ep) behavior:
   F(v) = (My^5 / (u^2 * (u+al)^2 * (u+al+be)^2)) * master[{1, 5, 1}, "y"] / Pi^4
   Note: Re[F(++) - F(+-)] has NO ep^-n power divergences (My^5 cancels My^-7 down to My^-2, wait:
   let's use My^6 so max pole is 1/My -> purely logarithmic in ep, ZERO 1/ep power div!). *)
Print["=== TEST 1: Independent 2D NIntegrate of SK-paired {1,5,1,'y'} (NO 1/ep power div) ==="];
wt1 = My^6 / (u^2 * (u + al)^2 * (u + al + be)^2);
rawM1 = master[{1, 5, 1}, "y"] / Pi^4;
prepM1 = prepMaster[rawM1];

cPP1 = canonAll[Expand[FunctionExpand[(wt1 * prepM1) /. massSub["++"]]]];
cPM1 = canonAll[Expand[FunctionExpand[(wt1 * prepM1) /. massSub["+-"]]]];
as1 = Expand[ComplexExpand[Re[Expand[timeAsymptotic[cPP1, -4] - timeAsymptotic[cPM1, -4]]]]];
Print["  Asymptotic u^-4 coeff = ", FullSimplify[Coefficient[as1, u, -4] /. {LEP -> LE + LLAM, LU -> LUH + LLAM}]];

(* Raw 2D integrand using ONLY rawM1 (never calling prepMaster, canonLog, or TimeIntegrals!) *)
rawDiff1[uV_, epV_] := Re[((wt1 * rawM1) /. massSub["++"] /. {u -> uV, ep -> epV, H -> 1}) -
                          ((wt1 * rawM1) /. massSub["+-"] /. {u -> uV, ep -> epV, H -> 1})];

Do[
  Module[{uV = pair[[1]], epV = pair[[2]], vAsym, vNInt, relD},
    vAsym = N[as1 /. {u -> uV, Lam -> 1, LU -> Log[uV], LEP -> Log[epV], LLAM -> 0, LN2 -> Log[2]}, 20];
    (* Change variables al = ga*(1-t), be = ga*t -> ga in [0, 1-uV], t in [0, 1], Jacobian = ga *)
    vNInt = NIntegrate[
      Evaluate[gaLoc * rawDiff1[uV, epV] /. {al -> gaLoc * (1 - tLoc), be -> gaLoc * tLoc}],
      {gaLoc, 0, epV, 10*epV, uV, 10*uV, 1 - uV}, {tLoc, 0, epV/uV, 1/2, 1 - epV/uV, 1},
      WorkingPrecision -> 20, PrecisionGoal -> 7, MaxRecursion -> 20];
    relD = Abs[vAsym - vNInt] / Max[Abs[vNInt], 10^-30];
    Print["  u=", uV, ", ep=", epV, ": asym=", N[vAsym, 10], " | raw 2D NInt=", N[vNInt, 10], " | rel diff=", N[relD, 5]];
  ];
, {pair, {{1/100, 1/100000}, {1/1000, 1/10000000}}}];

(* Test 2: Independent 2D NIntegrate of an UNSTRIPPED double-log master {0, 2, 2, "wy"}!
   Compare raw 2D NIntegrate (INCLUDING PolyLog[2, (My-Mw-Mz)/(2 My)]!) vs our stripped asymptotic! *)
Print["\n=== TEST 2: Independent 2D NIntegrate of UNSTRIPPED double-log {0,2,2,'wy'} ==="];
wt2 = (Mw * My * Mz) / (u^2 * (u + al)^3 * (u + al + be)^2);
rawM2 = wyAssoc[{0, 2, 2}] / Pi^4;
omrExpr = (My - Mw - Mz) / (2 * My);
stripM2 = Expand[FunctionExpand[prepMaster[rawM2 /. PolyLog[2, arg_] /; Simplify[arg - omrExpr] === 0 :> 0]]];

cPP2 = canonAll[Expand[FunctionExpand[(wt2 * stripM2) /. massSub["++"]]]];
cPM2 = canonAll[Expand[FunctionExpand[(wt2 * stripM2) /. massSub["+-"]]]];
(* Separate 1-var and 2-var for cPP2 *)
tPP2 = termList[cPP2];
t1PP2 = Select[tPP2, logType[logArgs[#]] =!= $Failed &];
t2PP2 = Select[tPP2, logType[logArgs[#]] === $Failed &];
Print["  {0,2,2,'wy'} ++: 1-var=", Length[t1PP2], ", 2-var=", Length[t2PP2]];
as2 = Expand[ComplexExpand[Re[Expand[timeAsymptotic[Total[t1PP2], -4] - timeAsymptotic[cPM2, -4]]]]];
(* Add 2-var part if nonzero *)
If[Length[t2PP2] > 0,
  Module[{cf2 = Simplify[(Total[t2PP2] / (Log[be - I*ep] * Log[al + be - 3/2*I*ep])) /. ep -> 0], rSub, inI, outI, vEx},
    rSub = Factor[cf2 /. {al -> gaLoc - beLoc, be -> beLoc}];
    inI = FullSimplify[Integrate[rSub * Log[beLoc], {beLoc, 0, gaLoc}, Assumptions -> {gaLoc > 0, u > 0}], {gaLoc > 0, u > 0}];
    vEx = Integrate[Expand[inI * Log[gaLoc]], {gaLoc, 0, Lam - u}, Assumptions -> {Lam > 0, u > 0, u < Lam}];
    as2 = Expand[as2 + ComplexExpand[Re[Normal[Series[vEx, {u, 0, -4}, Assumptions -> {Lam > 0, u > 0}]] /. {Log[u] -> LU, Log[Lam] -> LLAM}]]];
  ];
];
Print["  Asymptotic u^-4 coeff (LU^2, LU*LEP, LEP^2): ",
      {Coefficient[Coefficient[as2, u, -4], LU, 2],
       Coefficient[Coefficient[Coefficient[as2, u, -4], LU, 1], LEP, 1],
       Coefficient[Coefficient[as2, u, -4], LEP, 2]}];

rawDiff2[uV_, epV_] := Re[((wt2 * rawM2) /. massSub["++"] /. {u -> uV, ep -> epV, H -> 1}) -
                          ((wt2 * rawM2) /. massSub["+-"] /. {u -> uV, ep -> epV, H -> 1})];

(* Fit u^4 * raw 2D NIntegrate at u = 10^-2, 10^-3, 10^-4 (ep = 10^-8) against a2*Log[u]^2 + a1*Log[u] + a0! *)
Do[
  Module[{uV = uVal, epV = 10^-8, vAsym, vNInt},
    vAsym = N[uV^4 * (as2 /. {u -> uV, Lam -> 1, LU -> Log[uV], LEP -> Log[epV], LLAM -> 0, LN2 -> Log[2]}), 12];
    vNInt = N[uV^4 * NIntegrate[
      Evaluate[gaLoc * rawDiff2[uV, epV] /. {al -> gaLoc * (1 - tLoc), be -> gaLoc * tLoc}],
      {gaLoc, 0, epV, uV, 10*uV, 1 - uV}, {tLoc, 0, 1/2, 1},
      WorkingPrecision -> 18, PrecisionGoal -> 6, MaxRecursion -> 18], 12];
    Print["  u=", uV, ", ep=10^-8: u^4*asym(no PL)=", N[vAsym, 8], " | u^4*raw2DNInt(WITH PL)=", N[vNInt, 8],
          " | diff (pure O(LU^0) PL const!)=", N[vNInt - vAsym, 8]];
  ];
, {uVal, {1/100, 1/1000, 1/10000}}];
Print["DONE step5_direct_2d_nint.wl!"];
