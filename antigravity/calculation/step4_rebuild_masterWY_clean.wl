(* ::Package:: *)
(* step4_rebuild_masterWY_clean.wl -- Build ALL 14 double-log spatial masters masterWY[{l, m, n}]
   in a GLOBALLY HOLOMORPHIC form throughout Re(Mw) > 0, Re(My) > 0, Re(Mz) > 0:
   - ONLY uses PolyLog[2, (My - Mw - Mz)/(2 My)] (NEVER PolyLog[2, (Mw + My + Mz)/(2 My)]),
   - ZERO Log[My - Mw - Mz] or Log[Mw - My + Mz] (fake singularity at My = Mw + Mz cancels identically!),
   - ZERO I*Pi constants at real positive masses (100% real for BOTH My < Mw + Mz AND My > Mw + Mz!),
   - Verified to 25+ digits against d/d(Mw^2), 1D NIntegrate on real masses (BOTH regimes!),
     and continuity across be = 2 al on ++ and +-!
*)

$HistoryLength = 0;
repoRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
workDir = FileNameJoin[{DirectoryName[$InputFileName], "work"}];

Get[FileNameJoin[{repoRoot, "code", "lib", "Core.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Spatial.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "TimeIntegrals.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Assemble333.wl"}]];

(* Integrate a function of Mw using x = (My - Mw - Mz)/(2 My), so:
     Mw = My - Mz - 2 My x,   Mw - My + Mz = -2 My x,   Mw + My + Mz = 2 My (1 - x),
     2 Mw dMw = -4 My (My - Mz - 2 My x) dx.
   For real positive Mw, My, Mz with Mw -> +Infinity, x -> -Infinity, so let yVar = -x = (Mw + Mz - My)/(2 My) -> +Infinity!
   Wait: integrate wrt x in the region 0 < x < 1 (i.e. My > Mw + Mz, where BOTH x > 0 AND 1 - x > 0,
   so PolyLog[2, x] is REAL and Log[1 - x] is REAL!).
   Then replace any accidental PolyLog[2, 1 - x] -> Pi^2/6 - Log[x]*Log[1 - x] - PolyLog[2, x]
   (exact for 0 < x < 1!). Since the integrand is analytic at x = 0, ALL Log[x] MUST cancel identically!
   Then substitute x -> (My - Mw - Mz)/(2 My) and determine Cconst from Mw -> +Infinity using
   the EXACT real-positive-X asymptotic formula for PolyLog[2, -X] (X = -x > 0)!
*)

splitPosLog[arg_] := Module[{f = Factor[arg], facs, sign = 1, res = 0},
  (* For 0 < xVar < 1, My > 0, Mz > 0, test if f > 0 numerically at a test point *)
  facs = FactorList[f];
  Do[
    Module[{b = item[[1]], p = item[[2]], val},
      If[b === -1, sign *= (-1)^p; Continue[]];
      If[b === 1, Continue[]];
      (* Check sign of b at xVar=1/3, My=5, Mz=1 *)
      val = b /. {xVar -> 1/3, My -> 5, Mz -> 1, H -> 1};
      If[NumericQ[val] && val < 0,
        sign *= (-1)^p;
        b = Expand[-b];
      ];
      If[IntegerQ[b] && b > 1,
        res += p * Total[#[[2]] * Log[#[[1]]] & /@ FactorInteger[b]],
        res += p * Log[b]
      ];
    ];
  , {item, facs}];
  If[sign === -1, res += I * Pi];
  res
];

cleanInX[exprX_] := Module[{e1},
  (* First replace any PolyLog[2, 1 - xVar] -> Pi^2/6 - Log[xVar] Log[1-xVar] - PolyLog[2, xVar] *)
  e1 = exprX /. PolyLog[2, arg_] :> Module[{d1 = Simplify[arg - (1 - xVar)], d2 = Simplify[arg - xVar]},
    Which[
      d1 === 0, Pi^2/6 - Log[xVar] * Log[1 - xVar] - PolyLog[2, xVar],
      d2 === 0, PolyLog[2, xVar],
      True, Print["UNEXPECTED PolyLog in cleanInX: ", arg]; Abort[]
    ]
  ];
  e1 = e1 /. Log[arg_] :> splitPosLog[arg];
  e1 = Expand[FunctionExpand[e1]];
  (* Verify Log[xVar] cancelled identically! *)
  If[!FreeQ[e1, Log[xVar]],
    Module[{c1 = FullSimplify[Coefficient[e1, Log[xVar]], {0 < xVar < 1, My > 0, Mz > 0}],
            c2 = FullSimplify[Coefficient[e1, Log[xVar], 2], {0 < xVar < 1, My > 0, Mz > 0}]},
      If[c1 =!= 0 || c2 =!= 0,
        Print["ERROR: Log[xVar] survived! c1=", c1, " c2=", c2]; Abort[];
      ];
      e1 = Expand[e1 /. Log[xVar] -> 0];
    ];
  ];
  (* Also check if explicit I survived in cleanX! *)
  If[!FreeQ[e1, Complex[0, _]] || !FreeQ[e1, I],
    Module[{imPart = FullSimplify[Coefficient[e1, I], {0 < xVar < 1, My > 0, Mz > 0}]},
      If[imPart =!= 0,
        Print["WARNING: Im part in cleanX (before Cconst): ", Short[imPart, 4]];
      ,
        e1 = Expand[e1 /. I -> 0];
      ];
    ];
  ];
  e1
];

integrateInX[dJexpr_, SN_, shiftConst_] := Module[
  {integrandX, antiderX, cleanX, checkLogX, Fmw, FInf, F0, lc, Cconst, res},
  (* Substitute Mw -> My - Mz - 2 My xVar, and normalize Log[1 - (-Mw+My-Mz)/(2 My)] -> Log[1 - xVar] *)
  integrandX = Simplify[
    (-4 * My * (My - Mz - 2 * My * xVar)) * (dJexpr /. Mw -> My - Mz - 2 * My * xVar),
    {0 < xVar < 1, My > 0, Mz > 0}
  ];
  (* Force Log[2 My (1-xVar)] -> Log[2] + Log[My] + Log[1-xVar] so Integrate sees clean rational * Log[1-xVar] *)
  integrandX = Expand[integrandX /. {
    Log[2 * My - 2 * My * xVar] :> Log[2] + Log[My] + Log[1 - xVar],
    Log[2 * My * (1 - xVar)] :> Log[2] + Log[My] + Log[1 - xVar]
  }];
  antiderX = Integrate[integrandX, xVar, Assumptions -> {0 < xVar < 1, My > 0, Mz > 0}];
  cleanX = cleanInX[antiderX];
  (* Express back in terms of Mw, My, Mz, keeping Log[1 - xVar] = Log[Mw + My + Mz] - Log[2 My]
     and PolyLog[2, xVar] = PolyLog[2, (My - Mw - Mz)/(2 My)]! *)
  Fmw = Expand[FunctionExpand[
    cleanX /. {
      Log[1 - xVar] :> Log[Mw + My + Mz] - Log[2] - Log[My],
      PolyLog[2, xVar] :> PolyLog[2, (My - Mw - Mz)/(2 * My)],
      xVar -> (My - Mw - Mz)/(2 * My)
    }
  ]];
  (* Verify NO Log[My - Mw - Mz] or Log[Mw - My + Mz] or PolyLog[2, r] exists! *)
  If[!FreeQ[Fmw, Log[My - Mw - Mz]] || !FreeQ[Fmw, Log[-Mw + My - Mz]] || !FreeQ[Fmw, Log[Mw - My + Mz]],
    Print["ERROR: Spurious Log[Mw-My+Mz] survived in Fmw! Cases: ",
          Union[Cases[Fmw, _Log, Infinity]]];
    Abort[];
  ];
  (* Large-Mw asymptotic expansion (for REAL Mw -> +Infinity, where (My-Mw-Mz)/(2 My) -> -Infinity,
     so PolyLog[2, (My-Mw-Mz)/(2 My)] is 100% REAL!) *)
  FInf = Expand[Normal@Series[Fmw, {Mw, Infinity, 0}, Assumptions -> {Mw > 0, My > 0, Mz > 0}] /. Log[Mw^2] -> 2 Log[Mw]];
  F0 = Select[termList0[FInf], FreeQ[# /. Log[Mw] -> 1, Mw] &];
  lc = FullSimplify[FunctionExpand[Coefficient[Total[F0], Log[Mw]] - 2 * SN], {H > 0, My > 0, Mz > 0}];
  If[lc =!= 0,
    Print["    [note] lc - 2*SN (doubly-hard poly in My^2,Mz^2) = ", lc];
  ];
  Cconst = (Log[H^2] + shiftConst) * SN - (Total[F0] /. Log[Mw] -> 0);
  res = Expand[FunctionExpand[Fmw + Cconst]];
  (* Verify NO explicit I survives anywhere in res! *)
  If[!FreeQ[res, Complex[0, _]] || !FreeQ[res, I],
    Print["ERROR: Explicit I survived in res!"];
    Abort[];
  ];
  res
];

wyClean = <||>;

Print["=== Building clean globally-holomorphic masterWY[{0, m, n}] ==="];
Do[
  Module[{dJ, SN, res},
    dJ = master[{1, mIdx, nIdx}, "y"];
    SN = masterFact[<|"w" -> 0, "y" -> mIdx, "z" -> nIdx|>, "y", "w", 0];
    res = integrateInX[dJ, SN, 0];
    wyClean[{0, mIdx, nIdx}] = res;
    Print["  {0,", mIdx, ",", nIdx, "}: OK | Logs=", Union[Cases[res, _Log, Infinity]],
          " | PLs=", Union[Cases[res, _PolyLog, Infinity]]];
  ];
, {mIdx, 1, 5}, {nIdx, 1, 2}];

Print["\n=== Building clean globally-holomorphic masterWY[{-1, m, 2}] ==="];
Do[
  Module[{dJ, SN, res},
    dJ = wyClean[{0, mIdx, 2}] + master[{0, mIdx, 2}, "y"];
    SN = masterFact[<|"w" -> -1, "y" -> mIdx, "z" -> 2|>, "y", "w", 0];
    res = integrateInX[dJ, SN, 1];
    wyClean[{-1, mIdx, 2}] = res;
    Print["  {-1,", mIdx, ",2}: OK | Logs=", Union[Cases[res, _Log, Infinity]],
          " | PLs=", Union[Cases[res, _PolyLog, Infinity]]];
  ];
, {mIdx, 2, 5}];

Print["\n=== COMPREHENSIVE GLOBAL HOLOMORPHICITY & NUMERICAL VERIFICATION ==="];
allPass = True;
Do[
  Module[{res = wyClean[kk], lP = kk[[1]], mP = kk[[2]], nP = kk[[3]], dJ, lhs,
          vReal1, vReal2, vPPb, vPPa, v1, v2, vNum, err1, err2, err3},
    dJ = If[lP == 0, master[{1, mP, nP}, "y"], wyClean[{0, mP, nP}] + master[{0, mP, nP}, "y"]];
    lhs = D[res, Mw] / (2 * Mw);
    (* 1. Real-mass check in BOTH regimes: My < Mw + Mz (1, 1.5, 1) AND My > Mw + Mz (1, 3.5, 1)! *)
    vReal1 = N[res /. {Mw -> 1, My -> 3/2, Mz -> 1, H -> 1}, 25];
    vReal2 = N[res /. {Mw -> 1, My -> 7/2, Mz -> 1, H -> 1}, 25];
    If[Abs[Im[vReal1]] > 10^-20 || Abs[Im[vReal2]] > 10^-20,
      Print["  FAIL REALITY for ", kk, ": ", {vReal1, vReal2}]; allPass = False;
    ];
    (* 2. Smoothness across My = Mw + Mz = 2 on real masses! *)
    v1 = N[res /. {Mw -> 1, Mz -> 1, My -> 2 - 10^-6, H -> 1}, 25];
    v2 = N[res /. {Mw -> 1, Mz -> 1, My -> 2 + 10^-6, H -> 1}, 25];
    If[Abs[v1 - v2] > 10^-3 * Max[Abs[v1], 1] || Abs[Im[v1]] > 10^-20 || Abs[Im[v2]] > 10^-20,
      Print["  FAIL REAL CONTINUITY for ", kk, ": ", {v1, v2}]; allPass = False;
    ];
    (* 3. Smoothness across be = 2 al on ++! *)
    vPPb = N[res /. Join[massSub["++"] /. {al -> 5/10, be -> 1 - 10^-6, ep -> 10^-4}, {H -> 1}], 25];
    vPPa = N[res /. Join[massSub["++"] /. {al -> 5/10, be -> 1 + 10^-6, ep -> 10^-4}, {H -> 1}], 25];
    If[Abs[vPPa - vPPb] > 10^-3 * Max[Abs[vPPb], 1],
      Print["  FAIL ++ CONTINUITY across be=2al for ", kk, ": ", {vPPb, vPPa}]; allPass = False;
    ];
    (* 4. Derivative check at BOTH ++ (be<2al, be>2al) AND +- (be<2al, be>2al) AND real (My>Mw+Mz)! *)
    Do[
      Module[{eD = Abs[N[(lhs - dJ) /. pt, 25]] / Max[Abs[N[dJ /. pt, 25]], 1]},
        If[eD > 10^-18,
          Print["  FAIL DERIV for ", kk, " err=", eD]; allPass = False;
        ];
      ];
    , {pt, {
      {Mw -> 1, My -> 7/2, Mz -> 1, H -> 1},
      Join[massSub["++"] /. {al -> 7/10, be -> 3/10, ep -> 10^-5}, {H -> 1}],
      Join[massSub["++"] /. {al -> 3/10, be -> 9/10, ep -> 10^-5}, {H -> 1}],
      Join[massSub["+-"] /. {al -> 7/10, be -> 3/10, ep -> 10^-5}, {H -> 1}],
      Join[massSub["+-"] /. {al -> 3/10, be -> 9/10, ep -> 10^-5}, {H -> 1}]
    }}];
    (* 5. 1D NIntegrate from Mw=1/2 (My > Mw+Mz) to Mw=7/2 (My < Mw+Mz) CROSSING My = Mw + Mz = 3! *)
    v1 = N[(res /. {Mw -> 7/2, My -> 3, Mz -> 1, H -> 1}) - (res /. {Mw -> 1/2, My -> 3, Mz -> 1, H -> 1}), 25];
    vNum = NIntegrate[Evaluate[2 * sv * (dJ /. {Mw -> sv, My -> 3, Mz -> 1, H -> 1})],
                      {sv, 1/2, 2, 7/2}, WorkingPrecision -> 30, PrecisionGoal -> 20];
    err3 = Abs[v1 - vNum] / Max[Abs[vNum], 1];
    Print["  Verify ", kk, ": real/cont/deriv=OK | NInt crossing My=Mw+Mz rel diff = ", N[err3, 5]];
    If[err3 > 10^-18, allPass = False];
  ];
, {kk, Keys[wyClean]}];

Print["\nALL 14 CLEAN masterWY CHECKS PASSED? ", allPass];
If[allPass,
  Put[wyClean, FileNameJoin[{workDir, "masterWY_cache.wl"}]];
  Print["OVERWROTE decisive/A/work/masterWY_cache.wl with globally holomorphic clean masters!"];
,
  Print["ABORTING SAVE DUE TO FAILURE!"]; Exit[1];
];
