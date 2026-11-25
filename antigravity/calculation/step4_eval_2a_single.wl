(* ::Package:: *)
(* step4_eval_2a_single.wl -- FAST exact evaluator for the 164 single-log / no-log master types of (2a).
   Optimization:
     1. FunctionExpand on masterTime collapses all PolyGamma[0, n+1/2] BEFORE innerIntegrate (~3x fewer terms).
     2. Canonical unexpanded mass substitution Mw -> I (al - I ep) etc. cancels (al - I ep)^k directly
        against masterTime denominators BEFORE innerIntegrate (~10x fewer outer monomials!).
   Strictly uses ONLY allowed libraries: Core.wl, Spatial.wl, TimeIntegrals.wl, Assemble333.wl.
*)

$HistoryLength = 0;

repoRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
workDir = FileNameJoin[{DirectoryName[$InputFileName], "work"}];

Get[FileNameJoin[{repoRoot, "code", "lib", "Core.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Spatial.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "TimeIntegrals.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Assemble333.wl"}]];

diagName = If[Length[$ScriptCommandLine] >= 2, $ScriptCommandLine[[2]], "2a_fixed"];
chFilter = If[Length[$ScriptCommandLine] >= 3, $ScriptCommandLine[[3]], "ALL"];

inFile = FileNameJoin[{workDir, "integrand_" <> diagName <> ".wl"}];
If[!FileExistsQ[inFile], Print["ERROR: Missing ", inFile]; Exit[1]];

Print["============================================================================"];
Print["EVALUATING SINGLE-LOG PART OF: ", diagName, " (channel=", chFilter, ")"];
Print["============================================================================"];
Get[inFile];

(* Canonical unexpanded mass substitutions:
   ++: Mw = I (al - I ep), My = I (be - I ep), Mz = I (al + be - I ep)
   +-: Mw = I (al - I ep), My = -I (be + I ep), Mz = -I (al + be + I ep)
   Hold the linear forms (al - I ep) etc. as opaque symbols during Expand[wtSub * mVal] so
   powers cancel directly without binomial explosion! *)
canonHoldSub = <|
  "++" -> {Mw -> I * fAl, My -> I * fBe, Mz -> I * fGa},
  "+-" -> {Mw -> I * fAl, My -> -I * fBeP, Mz -> -I * fGaP}
|>;
releaseHoldSub = {
  fAl -> (al - I * ep), fBe -> (be - I * ep), fGa -> (al + be - I * ep),
  fBeP -> (be + I * ep), fGaP -> (al + be + I * ep),
  fGaS -> (al + be - (3 * I / 2) * ep), fBeS -> (be + (3 * I / 2) * ep),
  fAlS -> (al - (I / 2) * ep),
  U1 -> (u + al), U2 -> (u + al + be)
};
(* Convert canonPow / canonLog forms into held symbols for fast polynomial multiplication *)
toHoldRules = {
  (al - I * ep) -> fAl, (be - I * ep) -> fBe, (al + be - I * ep) -> fGa,
  (be + I * ep) -> fBeP, (al + be + I * ep) -> fGaP,
  (al + be - (3 * I / 2) * ep) -> fGaS, (be + (3 * I / 2) * ep) -> fBeS,
  (al - (I / 2) * ep) -> fAlS
};

masterTimeClean[mType_] := masterTimeClean[mType] = Expand[FunctionExpand[masterTime[mType]]];

buildTimeExprSingle[mType_, wtExpr_, varTag_] := Module[
  {mVal, wtSub, prodExpr},
  If[MemberQ[{"wy", "zy"}, mType[[4]]], Return[0]];
  mVal = masterTimeClean[mType] /. massSub[varTag];
  If[!FreeQ[mVal, PolyLog],
    Print["ERROR: Unexpected PolyLog in masterTime[", mType, "]"];
    Abort[];
  ];
  mVal = mVal /. {Log[arg_] /; !FreeQ[arg, al | be | ep] :> canonLog[arg]} /.
         {Power[arg_, nPow_Integer] /; !FreeQ[arg, al | be] && Head[arg] === Plus && FreeQ[arg, Log] :> canonPow[arg, nPow]};
  mVal = Expand[mVal /. toHoldRules /. Log[arg_] :> Log[arg /. releaseHoldSub]];
  wtSub = Expand[(wtExpr /. {u1 -> U1, u2 -> U2}) /. canonHoldSub[varTag]];
  prodExpr = Expand[wtSub * mVal];
  prodExpr /. releaseHoldSub
];

evalChannelVarSingle[chName_, varTag_, pMax_] := Module[
  {assocMap, keysList, accMap, idx, mType, wtExpr, tExpr, gAssoc, typ, termListLoc, spParts, kAcc},
  assocMap = intData[{chName, varTag}];
  keysList = Select[Keys[assocMap], !MemberQ[{"wy", "zy"}, #[[4]]] &];
  accMap = <||>;
  Do[
    mType = keysList[[idx]];
    wtExpr = assocMap[mType];
    If[wtExpr === 0, Continue[]];
    tExpr = buildTimeExprSingle[mType, wtExpr, varTag];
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
  accMap = Select[accMap, # =!= 0 &];
  Print["  [", chName, " | ", varTag, "] ", Length[keysList], " single keys -> ", Length[accMap], " accumulated outer monomials"];
  If[Length[accMap] === 0, Return[0]];
  accAsymptotic[accMap, pMax]
];

evalChannelSingle[chName_, pMax_] := Module[
  {cacheFile, tPP, tPM, resOut, tStart},
  cacheFile = FileNameJoin[{workDir, "res_" <> diagName <> "_single_" <> chName <> ".wl"}];
  If[FileExistsQ[cacheFile],
    Print["Loading cached: ", cacheFile];
    Return[Get[cacheFile]];
  ];
  tStart = AbsoluteTime[];
  tPP = evalChannelVarSingle[chName, "++", pMax];
  tPM = evalChannelVarSingle[chName, "+-", pMax];
  resOut = Expand[-(4 / Pi^4) * ComplexExpand[Re[Expand[tPP - tPM]]]];
  Put[resOut, cacheFile];
  Print["  Saved ", cacheFile, " (", Round[AbsoluteTime[] - tStart, 0.1], " s)"];
  resOut
];

chSpecs = {{"alpha_k0", -4}, {"alpha_k1", -3}, {"gamma_k0", -4}, {"gamma_k1", -3}};
If[chFilter =!= "ALL",
  chSpecs = Select[chSpecs, #[[1]] === chFilter &];
];

Do[
  evalChannelSingle[spec[[1]], spec[[2]]];
, {spec, chSpecs}];
Print["DONE step4_eval_2a_single for ", diagName, " (filter=", chFilter, ")"];
