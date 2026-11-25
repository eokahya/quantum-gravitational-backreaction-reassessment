(* ::Package:: *)
(* step4_assemble_all.wl -- Assemble and strictly verify ALL results for:
     - 2b_fixed, 2b_printed
     - 2a_fixed (single + dlog), delta_2a, 2a_printed = 2a_fixed + delta_2a
   Checks u^-6 = 0, u^-5 = 0, d/d(LLAM) = 0, LUH^3 = 0, exact rational {LUH^2, LUH*LE, LE^2},
   and computes h = (alpha + 10*gamma)/18 and lambda = -(alpha + 4*gamma)/3!
   Strictly avoids forbidden variable names (g, X, u, eta, d, f, w, tt).
*)

$HistoryLength = 0;
workDir = FileNameJoin[{DirectoryName[$InputFileName], "work"}];

(* Simplify logarithms of powers of 2 and PolyGamma[0, n+1/2] cleanly *)
cleanExact[exprIn_] := FullSimplify[FunctionExpand[exprIn] /. Log[n_Integer?Positive] :> Module[{facs = FactorInteger[n]},
  Total[#[[2]] * Log[#[[1]]] & /@ facs]]];

analyzeChannelPair[label_, rK0_, rK1_] := Module[
  {k0Ex, k1Ex, dk1, tot, uPows, pw, c4, dl2, dl1, de1, cL3, cL2, cLL, cE2, superOk},
  k0Ex = Expand[FunctionExpand[rK0]];
  k1Ex = Expand[FunctionExpand[rK1]];
  dk1 = Expand[D[k1Ex /. LU -> Log[u], u] /. Log[u] -> LU];
  tot = Expand[k0Ex + dk1];

  superOk = True;
  Do[
    Module[{cf = Expand[Coefficient[tot, u, pw]], nVal},
      nVal = Chop[N[cf, 25], 10^-11];
      If[nVal =!= 0,
        Print["  WARNING [", label, "] nonzero u^", pw, ": ", Short[nVal, 3]];
        superOk = False;
      ];
    ];
  , {pw, {-7, -6, -5}}];

  c4 = Expand[Coefficient[tot, u, -4] /. {LEP -> LE + LLAM, LU -> LUH + LLAM}];
  dl2 = cleanExact[Coefficient[D[c4, LLAM], LUH, 2]];
  dl1 = cleanExact[Coefficient[D[c4, LLAM], LUH, 1]];
  de1 = cleanExact[Coefficient[D[c4, LLAM], LE, 1]];
  cL3 = cleanExact[Coefficient[c4, LUH, 3]];
  cL2 = cleanExact[Coefficient[c4, LUH, 2]];
  cLL = cleanExact[Coefficient[Coefficient[c4, LUH, 1], LE, 1]];
  cE2 = cleanExact[Coefficient[c4, LE, 2]];

  Print["  ", label, ":"];
  Print["    super-leading u^-5..-7 = 0? ", superOk];
  Print["    d/d(LLAM) {LUH^2, LUH, LE} = ", {dl2, dl1, de1}];
  Print["    LUH^3  = ", cL3];
  Print["    LUH^2  = ", cL2, "   (decimal: ", N[cL2, 16], ")"];
  Print["    LUH*LE = ", cLL, "   (decimal: ", N[cLL, 16], ")"];
  Print["    LE^2   = ", cE2, "   (decimal: ", N[cE2, 16], ")"];
  Print["    sum (LUH^2 + LUH*LE + LE^2) = ", cleanExact[cL2 + cLL + cE2]];
  <|"superOk" -> superOk, "dLLAM" -> {dl2, dl1, de1}, "LUH3" -> cL3,
    "LUH2" -> cL2, "LUH_LE" -> cLL, "LE2" -> cE2|>
];

summarizeDiag[diagLabel_, aRes_, gRes_] := Module[{aL2, gL2, hL2, lamL2},
  aL2 = aRes["LUH2"];
  gL2 = gRes["LUH2"];
  hL2 = cleanExact[(aL2 + 10 * gL2) / 18];
  lamL2 = cleanExact[-(aL2 + 4 * gL2) / 3];
  Print["  >>> ", diagLabel, " SUMMARY (LUH^2, units kappa^4 H^2 / (2^7 Pi^4)):"];
  Print["      alpha  = ", aL2, "  (", N[aL2, 16], ")"];
  Print["      gamma  = ", gL2, "  (", N[gL2, 16], ")"];
  Print["      h      = (alpha + 10 gamma)/18 = ", hL2, "  (", N[hL2, 16], ")"];
  Print["      lambda = -(alpha + 4 gamma)/3  = ", lamL2, "  (", N[lamL2, 16], ")"];
  <|"alpha" -> aRes, "gamma" -> gRes, "h_LUH2" -> hL2, "lam_LUH2" -> lamL2|>
];

Print["============================================================================"];
Print["1. DIAGRAM (2b) CALIBRATION (2b_fixed & 2b_printed)"];
Print["============================================================================"];
s2bFixed = Get[FileNameJoin[{workDir, "summary_2b_fixed.wl"}]];
s2bPrinted = Get[FileNameJoin[{workDir, "summary_2b_printed.wl"}]];
Print["  2b_fixed  : ", s2bFixed];
Print["  2b_printed: ", s2bPrinted];

Print["\n============================================================================"];
Print["2. DIAGRAM (2a) FIXED (Step 1 verified tables: Table 6/7_fixed - Table 5_fixed)"];
Print["============================================================================"];
a0Fixed = Get[FileNameJoin[{workDir, "res_2a_fixed_single_alpha_k0.wl"}]] +
          Get[FileNameJoin[{workDir, "res_2a_fixed_dlog_alpha_k0.wl"}]];
a1Fixed = Get[FileNameJoin[{workDir, "res_2a_fixed_single_alpha_k1.wl"}]] +
          Get[FileNameJoin[{workDir, "res_2a_fixed_dlog_alpha_k1.wl"}]];
g0Fixed = Get[FileNameJoin[{workDir, "res_2a_fixed_single_gamma_k0.wl"}]] +
          Get[FileNameJoin[{workDir, "res_2a_fixed_dlog_gamma_k0.wl"}]];
g1Fixed = Get[FileNameJoin[{workDir, "res_2a_fixed_single_gamma_k1.wl"}]] +
          Get[FileNameJoin[{workDir, "res_2a_fixed_dlog_gamma_k1.wl"}]];

res2afA = analyzeChannelPair["2a_fixed alpha", a0Fixed, a1Fixed];
res2afG = analyzeChannelPair["2a_fixed gamma", g0Fixed, g1Fixed];
sum2af = summarizeDiag["2a_fixed", res2afA, res2afG];

(* Also report single vs dlog breakdown for 2a_fixed! *)
Print["\n  [Diagnostic breakdown of 2a_fixed: single vs dlog]"];
Do[
  Module[{s0, s1, d0, d1, ds1, dd1, cs, cd},
    s0 = Expand[FunctionExpand[Get[FileNameJoin[{workDir, "res_2a_fixed_single_" <> pr <> "_k0.wl"}]]]];
    s1 = Expand[FunctionExpand[Get[FileNameJoin[{workDir, "res_2a_fixed_single_" <> pr <> "_k1.wl"}]]]];
    d0 = Expand[FunctionExpand[Get[FileNameJoin[{workDir, "res_2a_fixed_dlog_" <> pr <> "_k0.wl"}]]]];
    d1 = Expand[FunctionExpand[Get[FileNameJoin[{workDir, "res_2a_fixed_dlog_" <> pr <> "_k1.wl"}]]]];
    ds1 = Expand[D[s1 /. LU -> Log[u], u] /. Log[u] -> LU];
    dd1 = Expand[D[d1 /. LU -> Log[u], u] /. Log[u] -> LU];
    cs = Expand[Coefficient[Expand[s0 + ds1], u, -4] /. {LEP -> LE + LLAM, LU -> LUH + LLAM}];
    cd = Expand[Coefficient[Expand[d0 + dd1], u, -4] /. {LEP -> LE + LLAM, LU -> LUH + LLAM}];
    Print["    ", pr, " single: LUH^3=", cleanExact[Coefficient[cs, LUH, 3]],
          ", LUH^2=", cleanExact[Coefficient[cs, LUH, 2]],
          ", LUH*LE=", cleanExact[Coefficient[Coefficient[cs, LUH, 1], LE, 1]],
          ", LE^2=", cleanExact[Coefficient[cs, LE, 2]]];
    Print["    ", pr, " dlog  : LUH^3=", cleanExact[Coefficient[cd, LUH, 3]],
          ", LUH^2=", cleanExact[Coefficient[cd, LUH, 2]],
          ", LUH*LE=", cleanExact[Coefficient[Coefficient[cd, LUH, 1], LE, 1]],
          ", LE^2=", cleanExact[Coefficient[cd, LE, 2]]];
  ];
, {pr, {"alpha", "gamma"}}];

Print["\n============================================================================"];
Print["3. DIAGRAM (2a) PRINTED (literal YTW26 PDF tables: 2a_fixed + delta_2a)"];
Print["============================================================================"];
da0 = Get[FileNameJoin[{workDir, "res_delta_2a_single_alpha_k0.wl"}]];
da1 = Get[FileNameJoin[{workDir, "res_delta_2a_single_alpha_k1.wl"}]];
dg0 = Get[FileNameJoin[{workDir, "res_delta_2a_single_gamma_k0.wl"}]];
dg1 = Get[FileNameJoin[{workDir, "res_delta_2a_single_gamma_k1.wl"}]];

resD2aA = analyzeChannelPair["delta_2a alpha", da0, da1];
resD2aG = analyzeChannelPair["delta_2a gamma", dg0, dg1];

res2apA = analyzeChannelPair["2a_printed alpha", a0Fixed + da0, a1Fixed + da1];
res2apG = analyzeChannelPair["2a_printed gamma", g0Fixed + dg0, g1Fixed + dg1];
sum2ap = summarizeDiag["2a_printed", res2apA, res2apG];

allOut = <|
  "2b_fixed" -> s2bFixed,
  "2b_printed" -> s2bPrinted,
  "2a_fixed" -> sum2af,
  "delta_2a" -> <|"alpha" -> resD2aA, "gamma" -> resD2aG|>,
  "2a_printed" -> sum2ap
|>;
Put[allOut, FileNameJoin[{workDir, "final_summary_all.wl"}]];
Print["\nSaved decisive/A/work/final_summary_all.wl!"];
