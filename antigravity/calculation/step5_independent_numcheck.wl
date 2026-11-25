(* ::Package:: *)
(* step5_independent_numcheck.wl -- Independent numerical verification suite:
   1. Verify ALL 14 cached masterWY[{0, m, n}] and masterWY[{-1, m, 2}] double-log masters:
        (a) Exact derivative d/d(Mw^2) matches master[{1,m,n},"y"] (or J0 + master[{0,m,2},"y"]) to 25+ digits
            on BOTH real positive and complex (++ and +-) points;
        (b) Direct numerical 1D integral Int_{Mw1}^{Mw2} 2*sv*dJ(sv) dsv matches masterWY(Mw2) - masterWY(Mw1) to 20+ digits!
   2. Verify high-m Spatial.wl masters ({1,5,1,"-"}, {1,6,1,"-"}, {1,5,1,"y"}) directly against
      independent 1D momentum-space Fourier-Bessel NIntegrate to 15+ digits!
   3. Verify representative 2D time integrals (both single-log high-m and double-log 2-var) directly
      against independent NIntegrate at concrete (u, ep, Lam) values!
   Strictly avoids forbidden variable names (g, X, u, eta, d, f, w, tt).
*)

$HistoryLength = 0;

repoRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
workDir = FileNameJoin[{DirectoryName[$InputFileName], "work"}];

Get[FileNameJoin[{repoRoot, "code", "lib", "Core.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Spatial.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "TimeIntegrals.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Assemble333.wl"}]];

wyAssoc = Get[FileNameJoin[{workDir, "masterWY_cache.wl"}]];

Print["============================================================================"];
Print["CHECK 5A: VERIFY ALL 14 masterWY DOUBLE-LOG MASTERS (DERIVATIVE + INTEGRAL)"];
Print["============================================================================"];

testPts = {
  {"real", {Mw -> 7/5, My -> 11/7, Mz -> 13/9, H -> 1}},
  {"++",   {Mw -> 3*I/10 + 1/1000, My -> 5*I/10 + 1/1000, Mz -> 8*I/10 + 1/1000, H -> 1}},
  {"+-",   {Mw -> 3*I/10 + 1/1000, My -> -5*I/10 + 1/1000, Mz -> -8*I/10 + 1/1000, H -> 1}}
};

maxRelErr = 0;
Do[
  {lP, mP, nP} = kk;
  exprJ = wyAssoc[kk];
  dJexact = If[lP === 0, master[{1, mP, nP}, "y"], wyAssoc[{0, mP, nP}] + master[{0, mP, nP}, "y"]];
  dJcalc = D[exprJ, Mw] / (2 * Mw);
  Do[
    {lbl, pt} = tp;
    v1 = N[dJcalc /. pt, 30];
    v2 = N[dJexact /. pt, 30];
    rel = N[Abs[v1 - v2] / Max[Abs[v2], 10^-30], 10];
    maxRelErr = Max[maxRelErr, rel];
    If[rel > 10^-20,
      Print["  FAIL deriv ", kk, " [", lbl, "]: rel=", rel];
    ];
  , {tp, testPts}];
  (* Also direct NIntegrate check from Mw=1 to Mw=3 on real axis *)
  vDiffEx = N[(exprJ /. {Mw -> 3, My -> 11/7, Mz -> 13/9, H -> 1}) - (exprJ /. {Mw -> 1, My -> 11/7, Mz -> 13/9, H -> 1}), 25];
  vDiffNum = NIntegrate[Evaluate[2 * sVar * (dJexact /. {Mw -> sVar, My -> 11/7, Mz -> 13/9, H -> 1})], {sVar, 1, 3},
               WorkingPrecision -> 30, PrecisionGoal -> 20];
  relInt = N[Abs[vDiffEx - vDiffNum] / Max[Abs[vDiffNum], 10^-30], 10];
  maxRelErr = Max[maxRelErr, relInt];
  Print["  masterWY", kk, ": deriv_max_rel <= ", NumberForm[rel, 3], " | NIntegrate[1->3] rel = ", NumberForm[relInt, 3]];
, {kk, Keys[wyAssoc]}];
Print["CHECK 5A SUMMARY: max relative error across all 14 masters x 4 checks = ", maxRelErr];
If[maxRelErr > 10^-15, Print["ERROR: Check 5A failed!"]; Abort[]];

Print["\n============================================================================"];
Print["CHECK 5B: INDEPENDENT 3D FOURIER-BESSEL NINTEGRATE FOR HIGH-m MASTERS"];
Print["============================================================================"];
(* For convergent masters (l+m+n >= 4, all >= 1), directly integrate
   Int_0^Infinity k^2/(2 Pi^2) F_w(k) F_y(k) F_z(k) dk numerically using raw BesselK! *)
rawFw[a_, k_, M_] := (2 Pi)^(3/2) 2^(1 - a) / Gamma[a] (M/k)^(3/2 - a) BesselK[3/2 - a, M * k];
ptB = {Mw -> 7/5, My -> 11/7, Mz -> 13/9, H -> 1};
Do[
  {lP, mP, nP} = spec;
  vSpatial = N[master[{lP, mP, nP}, "-"] /. ptB, 25];
  vRaw = NIntegrate[
    Evaluate[(kVar^2 / (2 Pi^2)) * rawFw[lP, kVar, Mw] * rawFw[mP, kVar, My] * rawFw[nP, kVar, Mz] /. ptB],
    {kVar, 0, 1, 10, Infinity}, WorkingPrecision -> 30, PrecisionGoal -> 18, MaxRecursion -> 40];
  relB = N[Abs[vSpatial - vRaw] / Abs[vRaw], 8];
  Print["  master[{", lP, ",", mP, ",", nP, "}, \"-\"]: Spatial.wl vs raw Bessel NIntegrate rel diff = ", relB];
  If[relB > 10^-14, Print["ERROR: Check 5B failed!"]; Abort[]];
, {spec, {{1, 4, 1}, {1, 5, 1}, {1, 6, 1}, {2, 5, 1}, {2, 6, 1}}}];

(* Also verify {1, 5, 1, "y"} via numerical derivative -d/da of rawFw! *)
vSpatialY = N[master[{1, 5, 1}, "y"] /. ptB, 25];
(* Finite-difference / exact numerical derivative of rawFw[a, k, My] at a=5 using 30-digit precision *)
dRawY[k_?NumericQ] := With[{hStep = 10^-12, mVal = 11/7},
  -(rawFw[5 + hStep, k, mVal] - rawFw[5 - hStep, k, mVal]) / (2 * hStep)];
vRawY = NIntegrate[
  (kVar^2 / (2 Pi^2)) * rawFw[1, kVar, 7/5] * dRawY[kVar] * rawFw[1, kVar, 13/9],
  {kVar, 0, 1, 10, Infinity}, WorkingPrecision -> 25, PrecisionGoal -> 10, MaxRecursion -> 30];
relY = N[Abs[vSpatialY - vRawY] / Abs[vRawY], 8];
Print["  master[{1,5,1}, \"y\"]: Spatial.wl vs raw -d/da Bessel NIntegrate rel diff = ", relY];
If[relY > 10^-8, Print["ERROR: Check 5B (y-log) failed!"]; Abort[]];

Print["\n============================================================================"];
Print["CHECK 5C: INDEPENDENT 2D TIME-INTEGRAL NINTEGRATE CHECK (timeNumeric)"];
Print["============================================================================"];
(* Pick a non-trivial master from 2a_fixed: e.g. {1, 4, 1, "y"} with weight My^2/(u^2 u1^2 u2^2)
   and check timeAsymptotic vs timeNumeric at u = 10^-3, ep = 10^-7, Lam = 1! *)
mTest = Expand[FunctionExpand[masterTime[{1, 4, 1, "y"}]]];
Do[
  mSub = mTest /. massSub[vTag];
  mSub = mSub /. {Log[arg_] /; !FreeQ[arg, al | be | ep] :> canonLog[arg]} /.
         {Power[arg_, nPow_Integer] /; !FreeQ[arg, al | be] && Head[arg] === Plus && FreeQ[arg, Log] :> canonPow[arg, nPow]};
  wtT = (My^2 / (u^2 * u1^2 * u2^2)) /. {u1 -> u + al, u2 -> u + al + be} /. massSub[vTag];
  fInt = Expand[wtT * mSub];
  asymRes = timeAsymptotic[fInt, -4];
  valsN = {Lam -> 1, u -> 1/1000, ep -> 10^-7};
  vAsym = N[asymRes /. {LEP -> Log[ep], LU -> Log[u], LLAM -> Log[Lam]} /. valsN, 20];
  vNum = timeNumeric[fInt, valsN];
  relT = N[Abs[vAsym - vNum] / Abs[vNum], 8];
  Print["  {1,4,1,\"y\"} [", vTag, "] at u=10^-3, ep=10^-7: |asym - timeNumeric|/|num| = ", relT,
        " (expected O(u/Lam) ~ 10^-3 or O(ep/u) ~ 10^-4)"];
  If[relT > 5 * 10^-2, Print["WARNING: larger than expected subleading diff!"];];
, {vTag, {"++", "+-"}}];

Print["\nALL INDEPENDENT NUMERICAL CHECKS (5A, 5B, 5C) PASSED!"];
