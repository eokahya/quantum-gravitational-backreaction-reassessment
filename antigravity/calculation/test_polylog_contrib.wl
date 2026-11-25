(* test_polylog_contrib.wl -- Check if totPL * PolyLog[2, -al/be] on ++ contributes to u^-4 LUH^2! *)
$HistoryLength = 0;
repoRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
workDir = FileNameJoin[{DirectoryName[$InputFileName], "work"}];

Get[FileNameJoin[{repoRoot, "code", "lib", "Core.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Spatial.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "TimeIntegrals.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Assemble333.wl"}]];
Get[FileNameJoin[{workDir, "integrand_2a_fixed.wl"}]];
wyAssoc = Get[FileNameJoin[{workDir, "masterWY_cache.wl"}]];

omrExpr = (My - Mw - Mz) / (2 * My);
coeffPL[expr_] := Module[{e1},
  e1 = expr /. PolyLog[2, arg_] :> Which[
    Simplify[arg - omrExpr] === 0, plSym,
    True, Print["UNEXPECTED PL: ", arg]; Abort[]
  ];
  Coefficient[e1, plSym]
];
masterDLogPL[{lPow_, mPow_, nPow_, "wy"}] := masterDLogPL[{lPow, mPow, nPow, "wy"}] =
  coeffPL[wyAssoc[{lPow, mPow, nPow}]];
masterDLogPL[{lPow_, mPow_, nPow_, "zy"}] := masterDLogPL[{lPow, mPow, nPow, "zy"}] =
  coeffPL[wyAssoc[{nPow, mPow, lPow}] /. {Mw -> Mz, Mz -> Mw}];

Do[
  Module[{chName = spec[[1]], pMax = spec[[2]], assocMap, dKeys, totPL, rSub, innerInt, gaLoc, beLoc, outerInt, valExact, resAsym, valNum, valExNum},
    assocMap = intData[{chName, "++"}];
    dKeys = Select[Keys[assocMap], MemberQ[{"wy", "zy"}, #[[4]]] &];
    totPL = Simplify[Total[Table[
      (assocMap[kk] /. {u1 -> u + al, u2 -> u + al + be}) * masterDLogPL[kk] /. massSub["++"],
      {kk, dKeys}]] /. ep -> 0];
    Print["=== ", chName, " (pMax=", pMax, ") ==="];
    Print["  totPL = ", Short[Factor[totPL], 4]];
    If[totPL === 0, Print["  ZERO!"]; Continue[]];
    (* Exact analytic integral of totPL * PolyLog[2, -al/be]:
       Change variables al = gaLoc * (1 - t), be = gaLoc * t? Or al = gaLoc - beLoc, be = beLoc!
       Note: -al/be = -(gaLoc - beLoc)/beLoc = 1 - gaLoc/beLoc!
       Even better: set al = be * s (s = al/be), OR al = gaLoc * (1 - t), be = gaLoc * t (dal dbe = gaLoc dga dt),
       so PolyLog[2, -al/be] = PolyLog[2, -(1 - t)/t] depends ONLY on t!
       Let's integrate wrt gaLoc FIRST from 0 to Lam - u (elementary rational function of gaLoc!),
       then integrate wrt t from 0 to 1! *)
    rSub = Factor[gaLoc * (totPL /. {al -> gaLoc * (1 - tLoc), be -> gaLoc * tLoc})];
    (* Wait: check behavior at al << be (tLoc -> 1) and be << al (tLoc -> 0) *)
    Print["  rSub = ", Short[rSub, 4]];
    (* First integrate over gaLoc from 0 to Lam - u! *)
    innerInt = Integrate[rSub, {gaLoc, 0, Lam - u}, Assumptions -> {0 < tLoc < 1, u > 0, Lam > u}];
    (* Expand innerInt as Series in u up to u^pMax! *)
    serIn = Normal[Series[innerInt, {u, 0, pMax}, Assumptions -> {0 < tLoc < 1, Lam > 0, u > 0}]];
    serIn = Expand[FunctionExpand[serIn] /. {Log[u] -> LU, Log[Lam] -> LLAM}];
    Print["  Series of ga-integral (order ", pMax, ") has LU^2 coeff = ",
          Simplify[Coefficient[Coefficient[serIn, u, pMax], LU, 2]],
          " | LU^1 coeff = ", Short[Simplify[Coefficient[Coefficient[serIn, u, pMax], LU, 1]], 4]];
    (* Also test exact 2D NIntegrate at Lam=1, u=10^-3 vs u=10^-4 to see if there's ANY LU^2! *)
    Do[
      Module[{uVal = uV, nVal},
        nVal = NIntegrate[
          Evaluate[(rSub * PolyLog[2, -(1 - tLoc)/tLoc]) /. {u -> uVal, Lam -> 1}],
          {gaLoc, 0, uVal, 10*uVal, 1 - uVal}, {tLoc, 0, 1},
          WorkingPrecision -> 20, PrecisionGoal -> 8, MaxRecursion -> 20];
        Print["    2D NIntegrate (-(4/Pi^4)*Re) at u=", uVal, ": u^", -pMax, "*val = ",
              N[-(4/Pi^4) * Re[nVal] * uVal^(-pMax), 10]];
      ];
    , {uV, {10^-2, 10^-3, 10^-4}}];
  ];
, {spec, {{"alpha_k0", -4}, {"alpha_k1", -3}, {"gamma_k0", -4}, {"gamma_k1", -3}}}];
