(* check_lnH2_sum.wl -- Independently compute the EXACT (ln H)^2 coefficient (= c_LUH2 + c_LUH_LE + c_LE2)
   directly from the pure no-log master[{l,m,n}, "-"] of the wy/zy terms!
   Since ln(H^2 w^2) * ln(H^2 y^2) = 4 (ln H)^2 + ..., the (ln H)^2 coeff MUST equal
   4 * (pure no-log integral of the wy/zy weights)! *)
$HistoryLength = 0;
repoRoot = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
workDir = FileNameJoin[{DirectoryName[$InputFileName], "work"}];

Get[FileNameJoin[{repoRoot, "code", "lib", "Core.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Spatial.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "TimeIntegrals.wl"}]];
Get[FileNameJoin[{repoRoot, "code", "lib", "Assemble333.wl"}]];
Get[FileNameJoin[{workDir, "integrand_2a_fixed.wl"}]];
wyAssoc = Get[FileNameJoin[{workDir, "masterWY_cache.wl"}]];

(* First check: in wyAssoc[{l,m,n}], does Coefficient[wyAssoc[{l,m,n}], Log[H], 2] == 4 * master[{l,m,n}, "-"]? *)
Print["=== CHECK 1: Does Coeff[wyAssoc, Log[H]^2] == 4 * master[{l,m,n}, \"-\"]? ==="];
Do[
  Module[{w = Expand[wyAssoc[kk] /. Log[H^2] -> 2*Log[H]], cH2, m0, diff},
    cH2 = Simplify[Coefficient[w, Log[H], 2]];
    m0 = Simplify[4 * master[kk, "-"]];
    diff = Simplify[cH2 - m0];
    Print["  ", kk, ": cH2 - 4*master[-] = ", diff, "   (4*master[-] = ", Short[m0, 3], ")"];
  ];
, {kk, Keys[wyAssoc]}];

(* Second check: compute the FULL u^-4 coefficient of 4 * (no-log master[{l,m,n}, "-"]) for wy/zy keys! *)
Print["\n=== CHECK 2: Direct no-log (ln H)^2 integral for alpha & gamma! ==="];
evalNoLogH2[chName_, pMax_] := Module[{resVar = <||>, assocMap, dKeys, tot, gAssoc, accMap, termListLoc, spParts, kAcc},
  Do[
    assocMap = intData[{chName, varTag}];
    dKeys = Select[Keys[assocMap], MemberQ[{"wy", "zy"}, #[[4]]] &];
    tot = Total[Table[
      Module[{mSub = 4 * master[kk[[1 ;; 3]], "-"] /. massSub[varTag], wSub},
        wSub = (assocMap[kk] /. {u1 -> u + al, u2 -> u + al + be}) /. massSub[varTag];
        Expand[wSub * mSub]
      ], {kk, dKeys}]];
    tot = Expand[tot /. {Power[arg_, nPow_Integer] /; !FreeQ[arg, al | be] && FreeQ[arg, u] && Head[arg] === Plus :> canonPow[arg, nPow]}];
    If[tot === 0,
      resVar[varTag] = 0;
    ,
      gAssoc = innerIntegrate[tot];
      accMap = <||>;
      Do[
        If[gAssoc[typ] === 0, Continue[]];
        Do[
          spParts = coefSplit[tmLoc];
          kAcc = {typ, spParts[[2]], spParts[[3]]};
          accMap[kAcc] = Lookup[accMap, Key[kAcc], 0] + spParts[[1]];
        , {tmLoc, termList[gAssoc[typ]]}];
      , {typ, {"al", "be", "ga"}}];
      accMap = Select[accMap, # =!= 0 &];
      resVar[varTag] = If[Length[accMap] === 0, 0, accAsymptotic[accMap, pMax]];
    ];
  , {varTag, {"++", "+-"}}];
  Expand[-(4 / Pi^4) * ComplexExpand[Re[Expand[resVar["++"] - resVar["+-"]]]]]
];

a0H2 = evalNoLogH2["alpha_k0", -4];
a1H2 = evalNoLogH2["alpha_k1", -3];
g0H2 = evalNoLogH2["gamma_k0", -4];
g1H2 = evalNoLogH2["gamma_k1", -3];

aTotH2 = Expand[a0H2 + (D[a1H2 /. LU -> Log[u], u] /. Log[u] -> LU)];
gTotH2 = Expand[g0H2 + (D[g1H2 /. LU -> Log[u], u] /. Log[u] -> LU)];

Print["alpha (ln H)^2 u^-4 coeff = ", FullSimplify[Coefficient[aTotH2, u, -4]]];
Print["gamma (ln H)^2 u^-4 coeff = ", FullSimplify[Coefficient[gTotH2, u, -4]]];
