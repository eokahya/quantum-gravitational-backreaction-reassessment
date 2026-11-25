(* ::Package:: *)
(* TwoLogMasters.wl -- KOD = B, task twolog (M1).  Two-logarithm spatial masters
     SP2[{l, m, n}] = Int d^3r' d^3r'' (w^2)^-l (y^2)^-m (z^2)^-n ln(H^2 w^2) ln(H^2 y^2),   l = -N <= 0, m, n >= 1,
   with w^2 = r'^2 + Mw^2, y^2 = (r' + r'')^2 + My^2, z^2 = r''^2 + Mz^2 (conventions of code/lib/Spatial.wl, which is
   loaded and only CALLED here: master[], masterFact[], T1, T1L).
   Method (generalization of Spatial.wl masterAnti to a second logarithm on the y line):
     d SP2[{-N, m, n}] / d(Mw^2) = N SP2[{-N+1, m, n}] + master[{-N+1, m, n}, "y"],
   so SP2 is an antiderivative in Mw^2 plus a constant C(My, Mz) fixed by the large-Mw expansion: the Mw^0 terms of
   SP2 are (soft region, r' ~ My, Mz) [ln(H^2 Mw^2) + H_N] S_N with S_N = masterFact[{-N, m, n}, "y", "w", 0], plus
   (doubly hard region) polynomials in My^2, Mz^2 (times 1, ln Mw, ln^2 Mw), which are dropped; they are independent of
   Mw (x' flip) and polynomial, so they cancel in the Schwinger-Keldysh sum as in Spatial.wl.
   The antiderivative is built by hand in a basis of functions analytic on the physical domain
     Re Mw, Re My, Re Mz > 0 and Re A > 0,  A = Mw - My + Mz,  S = Mw + My + Mz:
     ln S, ln My, ln A, Li2(-A/(2 My))   (A/My and S/My are never real negative there, so ln(S/(2My)) = ln S - ln 2 - ln My
     and Li2(-A/(2My)) does not cross its cut).
   All masses of the four variations have Re = ep, so Re A = ep > 0. *)

If[! ValueQ[$tlmLibLoaded], Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "code", "lib", "Spatial.wl"}]]; $tlmLibLoaded = True];

tlmTerms[e_] := Module[{x = Expand[e]}, If[Head[x] === Plus, List @@ x, {x}]];
(* normal form of a master: logs split into the basis LS = ln S, LMy = ln My, LA = ln A, LH = ln H, LN2 = ln 2;
   Li2(-A/(2My)) -> LI2 *)
tlmS = Mw + My + Mz; tlmA = Mw - My + Mz;
tlmNorm[e_] := Module[{x = e},
  x = x /. PolyLog[2, z_] :> If[Simplify[z + tlmA/(2 My)] === 0, LI2, If[Simplify[z - (My - Mw - Mz)/(2 My)] === 0, LI2, PolyLog[2, z]]];
  x = x /. Log[z_] :> tlmLog[z];
  If[! FreeQ[x, Log | PolyLog], Print["tlmNorm: unrecognized function in ", Short[Select[tlmTerms[x], ! FreeQ[#, Log | PolyLog] &], 3]]; Abort[]];
  Expand[x]];
tlmLog[z_] := Module[{zz = Together[z], fl, res = 0},
  If[NumericQ[zz] && zz > 0, Return[If[zz == 1, 0, tlmNumLog[zz]]]];
  fl = FactorList[zz];   (* factors: numbers, H, My, Mz, Mw, S, A (up to sign) *)
  Do[Module[{b = f[[1]], k = f[[2]]},
      res += k Which[
        NumericQ[b] && b > 0, tlmNumLog[b],
        b === H, LH,
        b === My, LMy, b === Mz, LMz, b === Mw, LMw,
        Expand[b - tlmS] === 0, LS,
        Expand[b - tlmA] === 0, LA,
        Expand[b + tlmA] === 0, LA + LMINUS,   (* ln(-A) only inside a product with another sign; checked below *)
        NumericQ[b] && b < 0, LMINUS + tlmNumLog[-b],
        True, Print["tlmLog: unexpected factor ", b, " in ", z]; Abort[]]], {f, fl}];
  (* signs must cancel: ln of a quotient of positive-real-part quantities *)
  If[Coefficient[res, LMINUS] =!= 0 && EvenQ[Coefficient[res, LMINUS]], res = res /. LMINUS -> 0];
  If[! FreeQ[res, LMINUS], Print["tlmLog: log of a negative combination ", z]; Abort[]];
  res];
tlmNumLog[x_] := Module[{fi = FactorInteger[x]}, Total[#[[2]] Log[#[[1]]] & /@ fi]] /. Log[2] -> LN2;
tlmToLog = {LS -> Log[Mw + My + Mz], LMy -> Log[My], LMz -> Log[Mz], LMw -> Log[Mw], LA -> Log[Mw - My + Mz], LH -> Log[H], LN2 -> Log[2],
   LI2 -> PolyLog[2, -(Mw - My + Mz)/(2 My)]};

(* ---------- antiderivative in Mw of R(Mw) x tau, tau in {1, LS, LI2} (LMy, LH, LN2 are Mw-free) ---------- *)
(* partial fractions of a rational function of Mw with poles only at S = 0 and A = 0:
   {poly coefficients c_j Mw^j}, {k -> coefficient of S^-k}, {k -> coefficient of A^-k} *)
tlmPF[r_] := Module[{x = Together[r], num, den, ap, terms, out = <|"poly" -> 0, "S" -> <||>, "A" -> <||>|>},
  ap = Apart[x, Mw];
  terms = tlmTerms[ap];
  Do[Module[{t = Together[tt], dn, nm, fl, kS = 0, kA = 0, c, other},
      dn = Denominator[t]; nm = Numerator[t];
      fl = FactorList[dn];
      c = 1; other = 1;
      Do[Which[FreeQ[f[[1]], Mw], c /= f[[1]]^f[[2]],
          Expand[f[[1]] - tlmS] === 0, kS += f[[2]],
          Expand[f[[1]] + tlmS] === 0, kS += f[[2]]; c *= (-1)^f[[2]],
          Expand[f[[1]] - tlmA] === 0, kA += f[[2]],
          Expand[f[[1]] + tlmA] === 0, kA += f[[2]]; c *= (-1)^f[[2]],
          True, other *= f[[1]]^f[[2]]], {f, fl}];
      If[other =!= 1, Print["tlmPF: unexpected pole ", other]; Abort[]];
      If[kS > 0 && kA > 0, Print["tlmPF: Apart left a mixed term"]; Abort[]];
      Which[kS > 0, If[Exponent[nm, Mw] > 0, Print["tlmPF: numerator depends on Mw"]; Abort[]]; out["S"][kS] = Lookup[out["S"], kS, 0] + c nm,
        kA > 0, If[Exponent[nm, Mw] > 0, Print["tlmPF: numerator depends on Mw"]; Abort[]]; out["A"][kA] = Lookup[out["A"], kA, 0] + c nm,
        True, out["poly"] += c nm]], {tt, terms}];
  out];
(* Int R dMw (no transcendental factor) *)
tlmIntRat[r_] := Module[{pf = tlmPF[r], res},
  res = Integrate[pf["poly"], Mw];
  res += Total[KeyValueMap[If[#1 == 1, #2 LS, #2 tlmS^(1 - #1)/(1 - #1)] &, pf["S"]]];
  res += Total[KeyValueMap[If[#1 == 1, #2 LA, #2 tlmA^(1 - #1)/(1 - #1)] &, pf["A"]]];
  res];
(* Int R ln S dMw *)
tlmIntLS[r_] := Module[{pf = tlmPF[r], res = 0, P},
  (* polynomial: Int Mw^j ln S = P ln S - Int P/S, P = (Mw^(j+1) - (-My-Mz)^(j+1))/(j+1) vanishes at S = 0 *)
  Do[Module[{cj = Coefficient[pf["poly"], Mw, j]},
      If[cj =!= 0, P = (Mw^(j + 1) - (-My - Mz)^(j + 1))/(j + 1);
        res += cj (P LS - tlmIntRat[Cancel[P/tlmS]])]], {j, 0, Max[-1, Exponent[pf["poly"], Mw]]}];
  (* S^-k ln S *)
  res += Total[KeyValueMap[If[#1 == 1, #2 LS^2/2, #2 tlmS^(1 - #1) (LS/(1 - #1) - 1/(1 - #1)^2)] &, pf["S"]]];
  (* A^-k ln S, S = A + 2 My *)
  res += Total[KeyValueMap[If[#1 == 1, #2 ((LN2 + LMy) LA - LI2),
       #2 (tlmA^(1 - #1) LS/(1 - #1) - tlmIntRat[tlmA^(1 - #1)/((1 - #1) tlmS)])] &, pf["A"]]];
  res];
(* Int R ln^2 S dMw: polynomial and S-poles only (A-poles would need Li3) *)
tlmIntLS2[r_] := Module[{pf = tlmPF[r], res = 0, P},
  If[pf["A"] =!= <||>, Print["tlmIntLS2: A pole with ln^2 S"]; Abort[]];
  Do[Module[{cj = Coefficient[pf["poly"], Mw, j]},
      If[cj =!= 0, P = (Mw^(j + 1) - (-My - Mz)^(j + 1))/(j + 1);
        res += cj (P LS^2 - 2 tlmIntLS[Cancel[P/tlmS]])]], {j, 0, Max[-1, Exponent[pf["poly"], Mw]]}];
  res += Total[KeyValueMap[If[#1 == 1, #2 LS^3/3, #2 tlmS^(1 - #1) (LS^2/(1 - #1) - 2 LS/(1 - #1)^2 + 2/(1 - #1)^3)] &, pf["S"]]];
  res];
(* Int R LI2 dMw, R polynomial in Mw only (the only case met: {1,1,1}): Int Mw^j LI2 = Mw^(j+1)/(j+1) LI2 - Int Mw^(j+1)/(j+1) dLI2,
   dLI2/dMw = -ln(S/(2My))/A *)
tlmIntLI2[r_] := Module[{pf = tlmPF[r], res = 0},
  If[pf["S"] =!= <||> || pf["A"] =!= <||>, Print["tlmIntLI2: rational coefficient of Li2 not polynomial"]; Abort[]];
  Do[Module[{cj = Coefficient[pf["poly"], Mw, j], P},
      If[cj =!= 0, P = (Mw^(j + 1) - (My - Mz)^(j + 1))/(j + 1);   (* vanishes at A = 0: P/A polynomial *)
        res += cj (P LI2 + tlmIntLS[Cancel[P/tlmA]] - (LN2 + LMy) tlmIntRat[Cancel[P/tlmA]])]], {j, 0, Max[-1, Exponent[pf["poly"], Mw]]}];
  res];
tlmAnti[e_] := Module[{x = Expand[e], cls, res = 0},
  If[! FreeQ[x, LA | LMz | LMw], Print["tlmAnti: unexpected log in integrand"]; Abort[]];
  (* collect by the transcendental monomial *)
  cls = GroupBy[tlmTerms[x], (Times @@ Cases[{#}, LS | LMy | LH | LN2 | LI2 | Power[LS | LMy | LH | LN2 | LI2, _], {2}]) &, Total];
  KeyValueMap[Function[{tau, tot}, Module[{r = Together[tot/tau], lsP = Exponent[tau, LS], li = Exponent[tau, LI2], rest},
      rest = tau/(LS^lsP LI2^li);
      Which[lsP == 0 && li == 0, res += rest tlmIntRat[r],
        lsP == 1 && li == 0, res += rest tlmIntLS[r],
        lsP == 2 && li == 0, res += rest tlmIntLS2[r],
        lsP == 0 && li == 1, res += rest tlmIntLI2[r],
        True, Print["tlmAnti: transcendental ", tau, " not supported"]; Abort[]]]], cls];
  Expand[res]];

(* ---------- large-Mw expansion (My, Mz > 0 real, Mw -> +oo) ---------- *)
(* in terms of LW = ln Mw and dl = 1/Mw; Li2(-x) = -pi^2/6 - ln^2(x)/2 - Li2(-1/x) for x > 0 *)
tlmLarge[e_, order_] := Module[{x, sub},
  sub = {LS -> LW + Log[1 + (My + Mz) tlmDl], LA -> LW + Log[1 + (Mz - My) tlmDl],
    LI2 -> -Pi^2/6 - (LW + Log[1 + (Mz - My) tlmDl] - LN2 - LMy)^2/2 - PolyLog[2, -2 My tlmDl/(1 + (Mz - My) tlmDl)]};
  x = e /. sub /. Mw -> 1/tlmDl;
  Expand[Normal[Series[x, {tlmDl, 0, order}]]]];

(* ---------- the masters ---------- *)
(* SP2[{-N, m, n}] for N = 0, 1 in normal form (symbols LS, LMy, LA, LH, LN2, LI2, rational in Mw, My, Mz) *)
SP2[{l_, m_, n_}] := SP2[{l, m, n}] = Module[{NN = -l, dJ, F, Finf, F0, lc, lc2, SN, C, chk, res},
  If[! (NN >= 0 && m >= 1 && n >= 1), Print["SP2: type not supported ", {l, m, n}]; Abort[]];
  dJ = If[NN == 0, 0, NN SP2[{l + 1, m, n}]] + tlmNorm[master[{l + 1, m, n}, "y"]];
  F = tlmAnti[Expand[2 Mw dJ]];
  Finf = tlmLarge[F, 0];
  F0 = Select[tlmTerms[Finf], FreeQ[#, tlmDl] &];
  F0 = Total[F0];
  lc = Coefficient[F0, LW, 1]; lc2 = Coefficient[F0, LW, 2];
  SN = tlmNorm[masterFact[<|"w" -> l, "y" -> m, "z" -> n|>, "y", "w", 0] /. {EulerGamma -> -PolyGamma[0, 1] }];
  SN = Expand[FunctionExpand[SN] /. Log[x_] :> tlmLog[x]];
  (* soft region: Mw^0 terms of SP2 are [2 LH + 2 LW + H_N] S_N + (polynomial in My^2, Mz^2) x {1, LW, LW^2} *)
  chk = {Expand[lc - 2 SN], Expand[lc2]};
  If[! AllTrue[chk, tlmPolySqQ], Print["SP2 ", {l, m, n}, ": large-Mw check FAILED: ln Mw coefficient - 2 S_N = ", chk[[1]], "; ln^2 Mw coefficient = ", chk[[2]]]];
  C = (2 LH + HarmonicNumber[NN]) SN - (F0 /. LW -> 0);
  (* drop the part of C that is a polynomial in My^2, Mz^2 (doubly hard region, Mw independent) *)
  C = Total[Select[tlmTerms[C], ! tlmPolySqQ[#] &]];
  res = Expand[F + C];
  res];
(* polynomial in My^2 and Mz^2 with mass-free (numerical, LH, LN2) coefficients *)
tlmPolySqQ[e_] := Module[{x = Expand[e]}, x === 0 || (FreeQ[x, LS | LMy | LA | LI2 | LMz | LMw | LW | Mw] &&
     PolynomialQ[x /. {My -> Sqrt[s1], Mz -> Sqrt[s2]}, {s1, s2}])];

(* the {y,z} masters by r' <-> r'' : SP2yz[{n, m, l}](Mw, My, Mz) = SP2[{l, m, n}](Mz, My, Mw) *)
SP2yz[{n_, m_, l_}] := SP2[{l, m, n}] /. {Mw -> Mz, Mz -> Mw};
