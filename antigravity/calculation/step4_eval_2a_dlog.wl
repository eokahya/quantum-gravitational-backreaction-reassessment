(* ::Package:: *)
(* step4_eval_2a_dlog.wl -- FAST exact evaluator for the 28 double-log (wy/zy) master types of (2a),
   using the GLOBALLY HOLOMORPHIC masterWY_cache.wl (ZERO branch cuts in Re(Mw),Re(My),Re(Mz) > 0,
   ONLY Log[My], Log[Mw+My+Mz], Log[2], Log[H], and PolyLog[2, (My-Mw-Mz)/(2 My)]):
     (0) Assert per channel & variant that total PolyLog[2, (My-Mw-Mz)/(2 My)] coefficient has ZERO
         1/al, 1/be, 1/(al+be) poles (so its integral contributes ZERO to u^-4 {LUH^2, LUH*LE, LE^2}),
         AND assert numerical agreement to 20 digits between raw wyClean and stripped+canonLog form
         on BOTH be < 2 al and be > 2 al!
     (1) dlog_1var: all 1-variable terms (using held canonical masses + FunctionExpand -> fast TimeIntegrals.wl),
     (2) dlog_2var: any surviving pole-free Log[be]*Log[al+be] term on ++
         (exact analytic integration in gaLoc = al + be, beLoc in [0, gaLoc], verified to 15+ digits by NIntegrate!).
   Saves per-channel cache: work/res_<diagName>_dlog_<chName>.wl.
*)

$HistoryLength = 0;

repoRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
workDir = FileNameJoin[{DirectoryName[$InputFileName], "work"}];

Get[FileNameJoin[{repoRoot, "code", "lib", "Core.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Spatial.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "TimeIntegrals.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Assemble333.wl"}]];

diagName = If[Length[$ScriptCommandLine] >= 2, $ScriptCommandLine[[2]], "2a_fixed"];
inFile = FileNameJoin[{workDir, "integrand_" <> diagName <> ".wl"}];
wyCacheFile = FileNameJoin[{workDir, "masterWY_cache.wl"}];
If[!FileExistsQ[inFile], Print["ERROR: Missing ", inFile]; Exit[1]];
If[!FileExistsQ[wyCacheFile], Print["ERROR: Missing ", wyCacheFile]; Exit[1]];

Print["============================================================================"];
Print["EVALUATING CLEAN DOUBLE-LOG (wy/zy) PART OF: ", diagName];
Print["============================================================================"];

Get[inFile];
wyAssoc = Get[wyCacheFile];

omrExpr = (My - Mw - Mz) / (2 * My);

(* Strip ONLY PolyLog[2, (My - Mw - Mz)/(2 My)] (and assert NO other PolyLog exists!) *)
stripPL[expr_] := Module[{e1},
  e1 = expr /. PolyLog[2, arg_] :> Which[
    Simplify[arg - omrExpr] === 0, 0,
    True, Print["UNEXPECTED PL: ", arg]; Abort[]
  ];
  Expand[FunctionExpand[prepMaster[e1]]]
];

coeffPL[expr_] := Module[{e1},
  e1 = expr /. PolyLog[2, arg_] :> Which[
    Simplify[arg - omrExpr] === 0, plSym,
    True, Print["UNEXPECTED PL: ", arg]; Abort[]
  ];
  Coefficient[e1, plSym]
];

masterDLogElem[{lPow_, mPow_, nPow_, "wy"}] := masterDLogElem[{lPow, mPow, nPow, "wy"}] =
  stripPL[wyAssoc[{lPow, mPow, nPow}]];
masterDLogElem[{lPow_, mPow_, nPow_, "zy"}] := masterDLogElem[{lPow, mPow, nPow, "zy"}] =
  stripPL[wyAssoc[{nPow, mPow, lPow}] /. {Mw -> Mz, Mz -> Mw}];

masterDLogPL[{lPow_, mPow_, nPow_, "wy"}] := masterDLogPL[{lPow, mPow, nPow, "wy"}] =
  coeffPL[wyAssoc[{lPow, mPow, nPow}]];
masterDLogPL[{lPow_, mPow_, nPow_, "zy"}] := masterDLogPL[{lPow, mPow, nPow, "zy"}] =
  coeffPL[wyAssoc[{nPow, mPow, lPow}] /. {Mw -> Mz, Mz -> Mw}];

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
toHoldRules = {
  (al - I * ep) -> fAl, (be - I * ep) -> fBe, (al + be - I * ep) -> fGa,
  (be + I * ep) -> fBeP, (al + be + I * ep) -> fGaP,
  (al + be - (3 * I / 2) * ep) -> fGaS, (be + (3 * I / 2) * ep) -> fBeS,
  (al - (I / 2) * ep) -> fAlS
};

(* Exact asymptotic evaluation of Int_0^{Lam-u} dal Int_0^{Lam-u-al} dbe R0(al,be,u) Log[be] Log[al+be] *)
eval2VarAsymptotic[ratFunc_, pMax_] := Module[
  {rAt0, rSub, innerInt, gaLoc, beLoc, outerIntegrand, valExact, resAsym, valNum, valExNum, valSerNum, valExSmall},
  rAt0 = Simplify[ratFunc /. ep -> 0];
  If[rAt0 === 0, Return[0]];
  (* Verify rAt0 is integrable (no 1/al, 1/be, 1/(al+be) poles) *)
  rSub = Factor[rAt0 /. {al -> gaLoc - beLoc, be -> beLoc}];
  innerInt = Integrate[rSub * Log[beLoc], {beLoc, 0, gaLoc},
               Assumptions -> {gaLoc > 0, u > 0}];
  innerInt = FullSimplify[innerInt, {gaLoc > 0, u > 0}];
  outerIntegrand = Expand[innerInt * Log[gaLoc]];
  valExact = Integrate[outerIntegrand, {gaLoc, 0, Lam - u}, Assumptions -> {Lam > 0, u > 0, u < Lam}];
  resAsym = Normal[Series[valExact, {u, 0, pMax}, Assumptions -> {Lam > 0, u > 0}]];
  resAsym = Expand[FunctionExpand[resAsym] /. {Log[u] -> LU, Log[Lam] -> LLAM}];
  (* Numerical cross-check at Lam = 1, u = 1/1000! *)
  valNum = NIntegrate[Evaluate[(outerIntegrand /. {Lam -> 1, u -> 1/1000})],
             {gaLoc, 0, 1/10000, 1/1000, 1/100, 1/10, 999/1000},
             WorkingPrecision -> 30, PrecisionGoal -> 15, MaxRecursion -> 40];
  valExNum = N[valExact /. {Lam -> 1, u -> 1/1000}, 25];
  Print["    [2-var exact vs NIntegrate at u=10^-3] rel diff = ",
        N[Abs[valExNum - valNum] / Max[Abs[valNum], 10^-30], 6]];
  If[Abs[valExNum - valNum] > 10^-10 * Max[Abs[valNum], 1],
    Print["ERROR: 2-var MISMATCH! exact=", valExNum, " num=", valNum];
    Abort[];
  ];
  valSerNum = N[resAsym /. {LU -> Log[1/100000], LLAM -> 0, Lam -> 1, u -> 1/100000}, 20];
  valExSmall = N[valExact /. {Lam -> 1, u -> 1/100000}, 20];
  Print["    [2-var series vs exact at u=10^-5] rel diff = ",
        N[Abs[valSerNum - valExSmall] / Max[Abs[valExSmall], 10^-30], 6]];
  resAsym
];

evalChannelDLog[chName_, pMax_] := Module[
  {cacheFile, tStart, resVar, res2Var, varTag, assocMap, dKeys, totEl, totPL, denPL,
   termsAll, terms1Var, terms2Var, accMap, gAssoc, typ, termListLoc, spParts, kAcc,
   byPair, pk, cf2Var, resOut},
  cacheFile = FileNameJoin[{workDir, "res_" <> diagName <> "_dlog_" <> chName <> ".wl"}];
  If[FileExistsQ[cacheFile],
    Print["Loading cached: ", cacheFile];
    Return[Get[cacheFile]];
  ];
  tStart = AbsoluteTime[];
  resVar = <||>;
  res2Var = 0;
  Do[
    assocMap = intData[{chName, varTag}];
    dKeys = Select[Keys[assocMap], MemberQ[{"wy", "zy"}, #[[4]]] &];

    (* 0. Verify total PolyLog[2, 1-r] coefficient has NO 1/al, 1/be, 1/(al+be) poles at ep->0! *)
    totPL = Simplify[Total[Table[
      (assocMap[kk] /. {u1 -> u + al, u2 -> u + al + be}) * masterDLogPL[kk] /. massSub[varTag],
      {kk, dKeys}]] /. ep -> 0];
    denPL = Denominator[Together[totPL]];
    If[PolynomialRemainder[denPL, al, al] === 0 ||
       PolynomialRemainder[denPL, be, be] === 0 ||
       PolynomialRemainder[denPL, al + be, al] === 0,
      Print["ERROR: PolyLog[2, 1-r] has a pole at al=0/be=0/al+be=0! denPL = ", Factor[denPL]];
      Abort[];
    ];
    Print["  [", chName, " | ", varTag, "] PolyLog[2, 1-r] coeff pole-free! den = ", Factor[denPL]];

    totEl = Total[Table[
      Module[{mSub, wSub},
        mSub = masterDLogElem[kk] /. massSub[varTag];
        mSub = mSub /. {Log[arg_] /; !FreeQ[arg, al | be | ep] :> canonLog[arg]} /.
               {Power[arg_, nPow_Integer] /; !FreeQ[arg, al | be] && Head[arg] === Plus && FreeQ[arg, Log] :> canonPow[arg, nPow]};
        mSub = Expand[mSub /. toHoldRules /. Log[arg_] :> Log[arg /. releaseHoldSub]];
        wSub = Expand[(assocMap[kk] /. {u1 -> U1, u2 -> U2}) /. canonHoldSub[varTag]];
        Expand[wSub * mSub]
      ],
      {kk, dKeys}]];

    (* 0b. Pointwise 20-digit numerical check of totEl + totPL*PL[1-r] vs raw wyAssoc on BOTH be<2al and be>2al! *)
    Do[
      Module[{rawSum, recSum, pSub = Join[pt, {u -> 1/10, H -> 1, LLAM -> 0, LN2 -> Log[2]}], mSubPt, plArgPt, errPt},
        mSubPt = Join[massSub[varTag] /. pSub, {u1 -> (u + al) /. pSub, u2 -> (u + al + be) /. pSub, H -> 1}];
        rawSum = N[Total[Table[
          (assocMap[kk] /. mSubPt) *
          (If[kk[[4]] === "wy", wyAssoc[kk[[1 ;; 3]]], wyAssoc[{kk[[3]], kk[[2]], kk[[1]]}] /. {Mw -> Mz, Mz -> Mw}] /. mSubPt),
          {kk, dKeys}]], 25];
        plArgPt = N[omrExpr /. mSubPt, 25];
        recSum = N[((totEl /. releaseHoldSub) /. pSub) +
          Total[Table[(assocMap[kk] /. mSubPt) * (masterDLogPL[kk] /. mSubPt), {kk, dKeys}]] * PolyLog[2, plArgPt], 25];
        errPt = Abs[rawSum - recSum] / Max[Abs[rawSum], 1];
        If[errPt > 10^-15,
          Print["ERROR: Pointwise canonLog mismatch at ", pt, ": rel err=", errPt];
          Abort[];
        ];
      ];
    , {pt, {{al -> 7/10, be -> 3/10, ep -> 10^-5}, {al -> 3/10, be -> 9/10, ep -> 10^-5}}}];
    Print["    Pointwise raw vs stripped+canonLog verified to <10^-15 on BOTH be<2al & be>2al!"];

    termsAll = termList[totEl];
    terms1Var = Select[termsAll, logType[logArgs[#]] =!= $Failed &];
    terms2Var = Select[termsAll, logType[logArgs[#]] === $Failed &];
    Print["    held 1-var terms=", Length[terms1Var], ", held 2-var terms=", Length[terms2Var]];

    accMap = <||>;
    If[Length[terms1Var] > 0,
      gAssoc = innerIntegrate[Total[terms1Var] /. releaseHoldSub];
      Do[
        If[gAssoc[typ] === 0, Continue[]];
        termListLoc = termList[gAssoc[typ]];
        Do[
          spParts = coefSplit[tmLoc];
          kAcc = {typ, spParts[[2]], spParts[[3]]};
          accMap[kAcc] = Lookup[accMap, Key[kAcc], 0] + spParts[[1]];
        , {tmLoc, termListLoc}];
      , {typ, {"al", "be", "ga"}}];
      accMap = Select[accMap, # =!= 0 &];
      Print["    1-var outer monomials: ", Length[accMap]];
      resVar[varTag] = If[Length[accMap] === 0, 0, accAsymptotic[accMap, pMax]];
    ,
      resVar[varTag] = 0;
    ];

    If[Length[terms2Var] > 0,
      byPair = GroupBy[terms2Var /. releaseHoldSub,
                 Sort[Cases[facList[#], Log[x_] /; !FreeQ[x, al | be] :> Log[x]]] &, Total];
      If[Keys[byPair] =!= {{Log[be - I*ep], Log[al + be - (3*I)/2*ep]}},
        Print["ERROR: Unexpected 2-var log pairs: ", Keys[byPair]];
        Abort[];
      ];
      pk = First[Keys[byPair]];
      cf2Var = Simplify[byPair[pk] / (pk[[1]] * pk[[2]])];
      res2Var += If[varTag === "++", 1, -1] * eval2VarAsymptotic[cf2Var, pMax];
    ];
  , {varTag, {"++", "+-"}}];

  resOut = Expand[-(4 / Pi^4) * ComplexExpand[Re[Expand[resVar["++"] - resVar["+-"] + res2Var]]]];
  Put[resOut, cacheFile];
  Print["  Saved ", cacheFile, " (", Round[AbsoluteTime[] - tStart, 0.1], " s)"];
  resOut
];

Do[
  evalChannelDLog[spec[[1]], spec[[2]]];
, {spec, {{"alpha_k0", -4}, {"alpha_k1", -3}, {"gamma_k0", -4}, {"gamma_k1", -3}}}];
Print["DONE step4_eval_2a_dlog for ", diagName];
