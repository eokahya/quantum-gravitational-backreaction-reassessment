(* ::Package:: *)
(* step3_eval_diagram.wl -- Evaluate 3-3-3 diagram integrals from decisive/A/work/integrand_<diag>.wl
   using ONLY allowed libraries: Core.wl, Spatial.wl, TimeIntegrals.wl, Assemble333.wl.
   Strictly avoids defining any new local variables named g, X, u, eta, d, f, w, tt.
*)

$HistoryLength = 0;

repoRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
workDir = FileNameJoin[{DirectoryName[$InputFileName], "work"}];

Get[FileNameJoin[{repoRoot, "code", "lib", "Core.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Spatial.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "TimeIntegrals.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Assemble333.wl"}]];

diagName = If[Length[$ScriptCommandLine] >= 2, $ScriptCommandLine[[2]], "2b_fixed"];
inFile = FileNameJoin[{workDir, "integrand_" <> diagName <> ".wl"}];
If[!FileExistsQ[inFile],
  Print["ERROR: Missing integrand file ", inFile]; Exit[1];
];

Print["============================================================================"];
Print["EVALUATING DIAGRAM: ", diagName];
Print["Input: ", inFile];
Print["============================================================================"];

Get[inFile];

(* Convert one (masterType, weight, variation) into a time integrand ready for innerIntegrate.
   Note: weight may contain u, u1, u2, Mw, My, Mz, Log[2].
   masterTime[ty] returns spatial integral in Mw, My, Mz, LLAM (with Pi^4 inside). *)
buildTimeExpr[mType_, wtExpr_, varTag_] := Module[
  {mVal, wtSub, prodExpr, resExpr},
  (* Check for PolyLog or double-log types *)
  If[MemberQ[{"wy", "zy"}, mType[[4]]],
    Print["ERROR: Double-log master type encountered: ", mType, " -- needs double-log master!"];
    Abort[];
  ];
  If[mType === {1, 1, 1, "y"},
    Print["NOTE: {1,1,1,y} encountered -- fPart333 must be added separately!"];
  ];
  mVal = masterTime[mType] /. massSub[varTag];
  If[!FreeQ[mVal, PolyLog],
    Print["ERROR: Unexpected PolyLog in masterTime[", mType, "]" ];
    Abort[];
  ];
  mVal = mVal /. {Log[arg_] /; !FreeQ[arg, al | be | ep] :> canonLog[arg]} /.
         {Power[arg_, nPow_Integer] /; !FreeQ[arg, al | be] && Head[arg] === Plus && FreeQ[arg, Log] :> canonPow[arg, nPow]};
  (* Substitute massSub[varTag] and u1 -> U1, u2 -> U2 into weight, keeping U1, U2 unexpanded *)
  wtSub = Expand[wtExpr /. {u1 -> U1, u2 -> U2} /. massSub[varTag]];
  (* Canonicalize any powers of (I al + ep) etc. inside wtSub just in case *)
  wtSub = wtSub /. {Power[arg_, nPow_Integer] /; !FreeQ[arg, al | be] && Head[arg] === Plus && FreeQ[arg, Log] :> canonPow[arg, nPow]};
  prodExpr = Expand[wtSub * mVal];
  (* Convert U1 -> u + al, U2 -> u + al + be *)
  resExpr = fromU[prodExpr];
  resExpr
];

(* Accumulate innerIntegrate output into an association acc[{typ, pU, mono}] -> coeff
   exactly as expected by TimeIntegrals.wl's accAsymptotic[acc, pmax]! *)
evalChannelVar[chName_, varTag_, pMax_] := Module[
  {assocMap, keysList, accMap, idx, mType, wtExpr, tExpr, gAssoc, typ, termListLoc, spParts, kAcc},
  assocMap = intData[{chName, varTag}];
  keysList = Keys[assocMap];
  accMap = <||>;
  Do[
    mType = keysList[[idx]];
    wtExpr = assocMap[mType];
    If[wtExpr === 0, Continue[]];
    tExpr = buildTimeExpr[mType, wtExpr, varTag];
    If[tExpr === 0, Continue[]];
    gAssoc = innerIntegrate[tExpr];
    Do[
      If[gAssoc[typ] === 0, Continue[]];
      termListLoc = termList[gAssoc[typ]];
      Do[
        spParts = coefSplit[tmLoc];
        kAcc = {typ, spParts[[2]], spParts[[3]]};
        accMap[kAcc] = Lookup[accMap, Key[kAcc], 0] + spParts[[1]];
      , {tmLoc, termListLoc}];
    , {typ, {"al", "be", "ga"}}];
  , {idx, Length[keysList]}];
  (* Drop zero entries *)
  accMap = Select[accMap, # =!= 0 &];
  Print["  [", chName, " | ", varTag, "] ", Length[keysList], " master types -> ", Length[accMap], " accumulated outer monomials"];
  If[Length[accMap] === 0, Return[0]];
  accAsymptotic[accMap, pMax]
];

(* Evaluate one channel (e.g. alpha_k0) with resumable caching *)
evalChannel[chName_, pMax_] := Module[
  {cacheFile, tPP, tPM, combTW, resOut},
  cacheFile = FileNameJoin[{workDir, "res_" <> diagName <> "_" <> chName <> ".wl"}];
  If[FileExistsQ[cacheFile],
    Print["Loading cached result: ", cacheFile];
    Return[Get[cacheFile]];
  ];
  tPP = evalChannelVar[chName, "++", pMax];
  tPM = evalChannelVar[chName, "+-", pMax];
  (* Overall first-principles factor in [BR] (3.50) units kappa^4 H^2 / (2^7 Pi^4):
       -(2 / Pi^4) * 2 Re[ T(++) - T(+-) ]
     First take toTW on (tPP - tPM) to verify ln(Lam) cancels before taking Re! *)
  combTW = toTW[Expand[tPP - tPM]];
  (* Extract real part cleanly: symbols u, LUH, LE, Log[2], Pi are real! *)
  resOut = Expand[-(4 / Pi^4) * ComplexExpand[Re[combTW]]];
  Put[resOut, cacheFile];
  Print["  Saved ", cacheFile];
  resOut
];

(* Apply d/du to k=1 result (remembering LUH = Log[H u], so d(LUH)/du = 1/u) *)
diffU[exprIn_] := Expand[D[exprIn /. LUH -> Log[H * u], u] /. Log[H * u] -> LUH];

(* Extract coefficients of u^p and {LUH^3, LUH^2, LUH*LE, LE^2} *)
reportProjection[projLabel_, resK0_, resK1_] := Module[
  {dResK1, totExpr, uPows, pw, cfU, cL3, cL2, cLL, cE2, chkLog2},
  dResK1 = diffU[resK1];
  totExpr = Expand[resK0 + dResK1];
  Print["\n--- PROJECTION: ", projLabel, " ---"];
  (* Check all powers of u present *)
  uPows = Sort[DeleteDuplicates[Exponent[# /. {LUH -> 1, LE -> 1}, u] & /@ termList[totExpr]]];
  Print["  Powers of u present: ", uPows];
  Do[
    cfU = Expand[Coefficient[totExpr, u, pw]];
    If[pw < -4,
      Print["  CHECK u^", pw, " (must be 0): ", Short[Chop[N[cfU, 20], 10^-10], 3]];
    ];
  , {pw, uPows}];

  cfU = Expand[Coefficient[totExpr, u, -4]];
  cL3 = Expand[Coefficient[cfU, LUH, 3]];
  cL2 = Expand[Coefficient[cfU, LUH, 2]];
  cLL = Expand[Coefficient[Coefficient[cfU, LUH, 1], LE, 1]];
  cE2 = Expand[Coefficient[cfU, LE, 2]];
  Print["  u^-4 LUH^3  (must be 0): ", Chop[N[cL3, 25], 10^-12], "  [exact: ", Simplify[cL3], "]"];
  Print["  u^-4 LUH^2  (exact)    : ", Simplify[cL2], "  [num: ", N[cL2, 20], "]"];
  Print["  u^-4 LUH*LE (exact)    : ", Simplify[cLL], "  [num: ", N[cLL, 20], "]"];
  Print["  u^-4 LE^2   (exact)    : ", Simplify[cE2], "  [num: ", N[cE2, 20], "]"];
  If[!FreeQ[cL2, Log[2]],
    Print["  WARNING: Log[2] present in LUH^2: ", Expand[cL2]];
  ];
  <|"LUH3" -> Simplify[cL3], "LUH2" -> Simplify[cL2], "LUH_LE" -> Simplify[cLL], "LE2" -> Simplify[cE2]|>
];

t0 = AbsoluteTime[];
aK0 = evalChannel["alpha_k0", -4];
aK1 = evalChannel["alpha_k1", -3];
gK0 = evalChannel["gamma_k0", -4];
gK1 = evalChannel["gamma_k1", -3];

aRes = reportProjection["alpha", aK0, aK1];
gRes = reportProjection["gamma", gK0, gK1];

Print["\n============================================================================"];
Print["FINAL SUMMARY FOR ", diagName, " (elapsed: ", Round[AbsoluteTime[] - t0, 0.1], " s)"];
Print["============================================================================"];
aL2 = aRes["LUH2"];
gL2 = gRes["LUH2"];
hL2 = Simplify[(aL2 + 10 * gL2) / 18];
lamL2 = Simplify[-(aL2 + 4 * gL2) / 3];
Print["  alpha (LUH^2) = ", aL2, "  (num: ", N[aL2, 18], ")"];
Print["  gamma (LUH^2) = ", gL2, "  (num: ", N[gL2, 18], ")"];
Print["  h     (LUH^2) = ", hL2, "  (num: ", N[hL2, 18], ")"];
Print["  lam   (LUH^2) = ", lamL2, "  (num: ", N[lamL2, 18], ")"];
If[StringStartsQ[diagName, "2b"],
  Print["  CALIBRATION CHECK vs [BR] (3.50) target (alpha = 234, gamma = -400/3):"];
  Print["    ratio alpha / 234       = ", Simplify[aL2 / 234], "  (num: ", N[aL2 / 234, 18], ")"];
  Print["    ratio gamma / (-400/3)  = ", Simplify[gL2 / (-400/3)], "  (num: ", N[gL2 / (-400/3), 18], ")"];
  Print["    diff  alpha - 234       = ", Simplify[aL2 - 234]];
  Print["    diff  gamma - (-400/3)  = ", Simplify[gL2 - (-400/3)]];
];
Print["  $tiNumeric entries: ", Length[$tiNumeric]];

summaryFile = FileNameJoin[{workDir, "summary_" <> diagName <> ".wl"}];
Put[<|"diag" -> diagName, "alpha" -> aRes, "gamma" -> gRes, "h_LUH2" -> hL2, "lam_LUH2" -> lamL2, "tiNumericCount" -> Length[$tiNumeric]|>, summaryFile];
Print["Saved summary to ", summaryFile];
