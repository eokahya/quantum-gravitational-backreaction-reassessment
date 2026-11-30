(* ::Package:: *)
(* outer_tensor.wl -- Route B, outer team.  Own code (no project tensor/vertex/loop library is used).

   The outer part of the 3-3-3 diagrams (2a)/(2b) of [BR] = hep-ph/9602316: the cubic vertex at the external point x
   (YTW26 eq. (79) at D = 4, transcribed from the PDF, 4th term corrected -- see CONVENTIONS.md and vertex_check.wl),
   contracted with the two outer graviton lines x-x' and x-x'' ([BR] (2.14)-(2.15) = YTW26 (12)-(15),(21)-(23) at D = 4),
   with the line indices at x' (iA iB) and at x'' (iR iS) left free for the inner kernel K^{iA iB, iR iS}(x', x'').

   Conventions (full list in CONVENTIONS.md):
     [BR] coordinates x^0 = u, eta = diag(-1,1,1,1), t^mu = delta^mu_0, t_mu = -delta^0_mu, Omega = 1/(H u).
     w = x - x', y = x' - x'', z = x'' - x ([BR] (3.1)); scheme B: t.w = TW, t.y = TY, t.z = TZ are regulated symbols,
     w.w = W2, y.y = Y2, z.z = Z2, mixed products from the spatial closure r_w + r_y + r_z = 0.
     Index notation is position-free: every repeated index is contracted with eta; et[a,b] = eta, vec[p,a] = vector p.
     The outer vertex is the symmetric bilinear form E(psi2, psi3) = (1/2) P(.; 2, 3) of the cubic E^{mu nu} = dS_3/dpsi_{mu nu},
     split as E = E0 - d_c E1^c; k = 0: E0, k = 1: t_c E1^c with d_u outside ([BR] (3.17), (3.26)).
     "hat" normalization: vertex without kappa Omega(u)^2, propagators without H^2/(8 pi^2):
       i Delta = H^2/(8 pi^2) [pN N - pL L],  pN = 2 u u'/Dx^2,  pL = ln(H^2 Dx^2).

   Main entry points:
     otOuter[proj, k, i]      proj = "alpha" (eta^{mu nu}) or "gamma" (t^mu t^nu), k = 0, 1, i = 1..21: the scalar
                              outer function  Ohat_k . B_i  (u -> uE internally; library symbols on output).
     otIntegrand[c, proj, k]  c = list of the 21 coefficients of K = -i Sigma (YTW26 normalization, [BR] coordinates,
                              scheme B) in the basis otBasis; returns I_k (the A4/Assemble333 integrand) as a sum of
                              monomials in u, u1, u2, W2, Y2, Z2, TW, TY, TZ, Log[H^2 W2], Log[H^2 Y2], Log[H^2 Z2].
     otIntegrandTensor[K, proj, k]  the same for K given as a tensor expression in et, vec[tV|yV, .], etb (eta-bar),
                              with free indices iA, iB (at x') and iR, iS (at x'').
     otReflect[e]             x' <-> x'':  u1 <-> u2, W2 <-> Z2, TW -> -TZ, TZ -> -TW, TY -> -TY.
     otTSub[v]                TW, TY, TZ for the variation v = "++", "+-" in the variables al, be, ep of TimeIntegrals.wl. *)

(* ===================== 1. abstract index algebra ===================== *)
SetAttributes[et, Orderless]; SetAttributes[dot, Orderless];
otVecs = {tV, wV, yV, zV};
otCtrRules = {
   et[a_, a_] :> 4, Power[et[a_, b_], 2] :> 4,
   et[a_, b_] et[b_, c_] :> et[a, c],
   et[a_, b_] vec[p_, b_] :> vec[p, a],
   vec[p_, a_] vec[q_, a_] :> dot[p, q], Power[vec[p_, a_], 2] :> dot[p, p]};
otTerms[e_] := Module[{x = Expand[e]}, If[Head[x] === Plus, List @@ x, {x}]];
otContract[e_] := Total[(# //. otCtrRules) & /@ otTerms[e]];

(* ===================== 2. the cubic vertex (79) at D = 4 in [BR] coordinates ===================== *)
(* fields: fld[a,b] = psi_{ab}, dfld[a,b,c] = psi_{ab,c}; kp = kappa marker; first-order metric factors *)
gti[a_, b_] := et[a, b] - kp fld[a, b];                      (* g~^{ab} *)
sqg[] := Module[{c}, 1 + kp/2 fld[c, c]];                   (* sqrt(-g~) *)
kap1[e_] := Coefficient[Expand[e], kp, 1];
symMN[A_, p_, q_, mu_, nu_] := (A[p, mu] A[nu, q] + A[p, nu] A[mu, q])/2;   (* A^{p(mu} A^{nu)q} *)
etaS[p_, q_, mu_, nu_] := (et[p, mu] et[nu, q] + et[p, nu] et[mu, q])/2;
(* E^{mu nu} = d_al Y^{mu nu al} + Z^{mu nu}; hat normalization (Omega^2 and kappa stripped; a^{D-1} H = Omega^2/u) *)
otYbulk[mu_, nu_, al_] := Module[{be, ga, de},
   sqg[] (-gti[al, ga] symMN[gti, de, be, mu, nu] + 1/2 gti[al, ga] gti[be, de] gti[mu, nu] + 1/2 symMN[gti, al, be, mu, nu] gti[ga, de] -
       1/2 gti[al, be] gti[ga, de] gti[mu, nu] + 1/2 gti[al, be] symMN[gti, ga, de, mu, nu]) dfld[ga, de, be]];
(* -(D/2-1) d_al{a^{D-1} H sqrt g~^{mu nu} g~^{al be} h_{be 0}},  h_{be 0} = -psi_{be rh} t^rh *)
otYH[mu_, nu_, al_] := Module[{be, rh}, (1/uE) sqg[] gti[mu, nu] gti[al, be] fld[be, rh] vec[tV, rh]];
(* second line of (79): d/dpsi_{mu nu}{sqrt g~ g~^{ab} g~^{cd} g~^{kl}} at psi = 0, divided by kappa *)
dF4[a_, b_, c_, e_, k_, l_, mu_, nu_] := 1/2 et[mu, nu] et[a, b] et[c, e] et[k, l] - etaS[a, b, mu, nu] et[c, e] et[k, l] -
   et[a, b] etaS[c, e, mu, nu] et[k, l] - et[a, b] et[c, e] etaS[k, l, mu, nu];
dF2[a_, b_, c_, e_, mu_, nu_] := 1/2 et[mu, nu] et[a, b] et[c, e] - etaS[a, b, mu, nu] et[c, e] - et[a, b] etaS[c, e, mu, nu];
otZ1[mu_, nu_] := Module[{al, be, ga, de, ka, la},
   dF4[al, be, ga, de, ka, la, mu, nu] (1/2 dfld[al, ga, ka] dfld[la, de, be] - 1/2 dfld[al, be, ka] dfld[la, ga, de] +
      1/4 dfld[al, be, ka] dfld[ga, de, la] - 1/4 dfld[al, ga, ka] dfld[be, de, la])];
(* fourth term, corrected (as it follows from YTW26 (9); confirmed by [BR] (2.4) and by Einstein-Hilbert):
   +(D/2-1) a^{D-1} H sqrt g~ g~^{al(mu} delta^{nu)}_0 g~^{ga de} h_{ga de, al},  delta^nu_0 = -t^nu.
   As printed in YTW26: g~^{al ga} g~^{de(mu} delta^{nu)}_0 h_{ga de, al}  (selected with otFourth = "printed"). *)
otFourth = "corrected";
otZ2[mu_, nu_] := Module[{al, ga, de}, If[otFourth === "corrected",
    -(1/uE) sqg[] (gti[al, mu] vec[tV, nu] + gti[al, nu] vec[tV, mu])/2 gti[ga, de] dfld[ga, de, al],
    -(1/uE) sqg[] gti[al, ga] (gti[de, mu] vec[tV, nu] + gti[de, nu] vec[tV, mu])/2 dfld[ga, de, al]]];
(* fifth term: +(D/2-1) a^{D-1} H d/dh_{mu nu}{sqrt g~ g~^{ab} g~^{cd}} h_{ab,c} h_{d0} *)
otZ3[mu_, nu_] := Module[{al, be, ga, de, rh}, -(1/uE) dF2[al, be, ga, de, mu, nu] dfld[al, be, ga] fld[de, rh] vec[tV, rh]];

(* hat vertex, quadratic in the field: E0 (k = 0), E1^{mu nu al} (free al), and t_al E1^{mu nu al} (k = 1) *)
otE0[mu_, nu_] := Expand[kap1[otZ2[mu, nu]] + otZ1[mu, nu] + otZ3[mu, nu]];
otE1[mu_, nu_, al_] := Expand[-kap1[otYbulk[mu, nu, al] + otYH[mu, nu, al]]];
otEk[0][mu_, nu_] := otE0[mu, nu];
otEk[1][mu_, nu_] := Module[{al}, Expand[vec[tV, al] otE1[mu, nu, al]]];

(* symmetric polarization: a monomial A B (A, B field factors) -> (A[2] B[3] + A[3] B[2])/2 *)
otFieldQ[x_] := MatchQ[x, _fld | _dfld];
otPolarize[e_] := Total[Function[t, Module[{fs = If[Head[t] === Times, List @@ t, {t}], fl, rest},
      fs = Flatten[fs /. Power[x_?otFieldQ, 2] :> {x, x}];
      fl = Select[fs, otFieldQ]; rest = Times @@ Select[fs, ! otFieldQ[#] &];
      If[Length[fl] =!= 2, Print["otPolarize: not bilinear: ", t]; Abort[]];
      rest/2 (lab[fl[[1]], 2] lab[fl[[2]], 3] + lab[fl[[1]], 3] lab[fl[[2]], 2])]] /@ otTerms[e]];
lab[fld[a_, b_], n_] := F[n][a, b];
lab[dfld[a_, b_, c_], n_] := dF[n][a, b, c];

(* ===================== 3. outer lines, scheme B ===================== *)
etb[a_, b_] := et[a, b] + vec[tV, a] vec[tV, b];
tN[a_, b_, c_, e_] := et[a, c] et[b, e] + et[a, e] et[b, c] - et[a, b] et[c, e];          (* 2 delta^(c_a delta^e)_b - eta eta *)
tL[a_, b_, c_, e_] := etb[a, c] etb[b, e] + etb[a, e] etb[b, c] - 2 etb[a, b] etb[c, e];  (* 2 etab etab - 2 etab etab *)
(* line 2: x -> x' (free indices iA iB), line 3: x -> x'' (free iR iS); derivative vectors dN2.. are symbolic first *)
otLineRules = {
   F[2][a_, b_] :> pN2 tN[a, b, iA, iB] - LW tL[a, b, iA, iB],
   dF[2][a_, b_, c_] :> vec[dN2, c] tN[a, b, iA, iB] - vec[dL2, c] tL[a, b, iA, iB],
   F[3][a_, b_] :> pN3 tN[a, b, iR, iS] - LZ tL[a, b, iR, iS],
   dF[3][a_, b_, c_] :> vec[dN3, c] tN[a, b, iR, iS] - vec[dL3, c] tL[a, b, iR, iS]};
(* d_c pN2 = 2 u1 (-t_c/W2 - 2 u w_c/W2^2), d_c pL2 = 2 w_c/W2, d_c pN3 = 2 u2 (-t_c/Z2 + 2 u z_c/Z2^2), d_c pL3 = -2 z_c/Z2
   (d_c u = -t_c; d_c W2 = 2 w_c, d_c Z2 = -2 z_c with the regulated vectors of scheme B) *)
otDerVec = {dN2 -> {{tV, -2 u1/W2}, {wV, -4 u1 uE/W2^2}}, dL2 -> {{wV, 2/W2}},
   dN3 -> {{tV, -2 u2/Z2}, {zV, 4 u2 uE/Z2^2}}, dL3 -> {{zV, -2/Z2}}};
otExpandDer[e_] := e /. {dot[p : (dN2 | dL2 | dN3 | dL3), q_] :> Total[#[[2]] dot[#[[1]], q] & /@ (p /. otDerVec)],
      vec[p : (dN2 | dL2 | dN3 | dL3), a_] :> Total[#[[2]] vec[#[[1]], a] & /@ (p /. otDerVec)]} //.
    {dot[p : (dN2 | dL2 | dN3 | dL3), q_] :> Total[#[[2]] dot[#[[1]], q] & /@ (p /. otDerVec)]};
otProj["alpha"][mu_, nu_] := et[mu, nu];
otProj["gamma"][mu_, nu_] := vec[tV, mu] vec[tV, nu];

(* the open outer tensor: Ohat_k contracted with the projector, the line indices free; a sum of
   (scalar) x (structure in et, vec with free indices iA iB iR iS) *)
otStructQ[x_] := ! FreeQ[x, iA | iB | iR | iS];
otOpenRaw[proj_, k_] := Module[{mu, nu, v, terms, out = 0},
   v = otPolarize[otEk[k][mu, nu] otProj[proj][mu, nu]];
   terms = otTerms[v];
   Do[out += otExpandDer[otContract[t /. otLineRules]], {t, terms}];
   Expand[out]];
otCollectStruct[e_] := Module[{tl = otTerms[e]},
   Normal@GroupBy[tl, (Times @@ Select[If[Head[#] === Times, List @@ #, {#}], otStructQ]) &, Total[(# /. {x_et :> 1, x_vec :> 1}) & /@ #] &]];
(* NB: the scalar part is obtained by dropping et/vec factors, valid since structure factors carry only free indices
   after full contraction (checked in otOpen) *)
otOpen[proj_, k_] := otOpen[proj, k] = Module[{raw = otOpenRaw[proj, k], bad},
   bad = Select[otTerms[raw], ! FreeQ[# /. {et[_?(MemberQ[{iA, iB, iR, iS}, #] &), _?(MemberQ[{iA, iB, iR, iS}, #] &)] -> 1,
          vec[_, _?(MemberQ[{iA, iB, iR, iS}, #] &)] -> 1}, et | vec] &];
   If[bad =!= {}, Print["otOpen: uncontracted dummy indices left: ", Short[bad, 3]]; Abort[]];
   otCollectStruct[raw]];

(* ===================== 4. kernel basis (YTW26 Table 1 order, delta^0 -> t, d -> y) ===================== *)
(* unsymmetrized representatives; the outer tensor is symmetric in (iA iB) and in (iR iS), so contraction with the
   representative equals contraction with the symmetrized, unit-normalized basis tensor B_i:
   B1 eta^{ab} eta^{rs}  B2 eta^{a(r} eta^{s)b}  B3 eta^{ab} t^r t^s  B4 t^a t^b eta^{rs}  B5 eta^{ab} t^(r y^s)
   B6 t^(a y^b) eta^{rs}  B7 eta^{ab} y^r y^s  B8 y^a y^b eta^{rs}  B9 t^(a eta^b)(r t^s)  B10 t^(a eta^b)(r y^s)
   B11 y^(a eta^b)(r t^s)  B12 y^(a eta^b)(r y^s)  B13 t^a t^b t^r t^s  B14 t^a t^b t^(r y^s)  B15 t^(a y^b) t^r t^s
   B16 t^a t^b y^r y^s  B17 y^a y^b t^r t^s  B18 t^(a y^b) t^(r y^s)  B19 t^(a y^b) y^r y^s  B20 y^a y^b t^(r y^s)
   B21 y^a y^b y^r y^s     (a b = iA iB at x', r s = iR iS at x'') *)
tt$[a_] := vec[tV, a]; yy$[a_] := vec[yV, a];
otBasis = {
   et[iA, iB] et[iR, iS], et[iA, iR] et[iB, iS], et[iA, iB] tt$[iR] tt$[iS], tt$[iA] tt$[iB] et[iR, iS],
   et[iA, iB] tt$[iR] yy$[iS], tt$[iA] yy$[iB] et[iR, iS], et[iA, iB] yy$[iR] yy$[iS], yy$[iA] yy$[iB] et[iR, iS],
   tt$[iA] et[iB, iR] tt$[iS], tt$[iA] et[iB, iR] yy$[iS], yy$[iA] et[iB, iR] tt$[iS], yy$[iA] et[iB, iR] yy$[iS],
   tt$[iA] tt$[iB] tt$[iR] tt$[iS], tt$[iA] tt$[iB] tt$[iR] yy$[iS], tt$[iA] yy$[iB] tt$[iR] tt$[iS],
   tt$[iA] tt$[iB] yy$[iR] yy$[iS], yy$[iA] yy$[iB] tt$[iR] tt$[iS], tt$[iA] yy$[iB] tt$[iR] yy$[iS],
   tt$[iA] yy$[iB] yy$[iR] yy$[iS], yy$[iA] yy$[iB] tt$[iR] yy$[iS], yy$[iA] yy$[iB] yy$[iR] yy$[iS]};
(* symmetrized basis tensors (for decomposition checks) *)
otSymm[e_] := Expand[(e + (e /. {iA -> iB, iB -> iA}) + (e /. {iR -> iS, iS -> iR}) + (e /. {iA -> iB, iB -> iA, iR -> iS, iS -> iR}))/4];
otBasisSym = otSymm /@ otBasis;

(* scheme B dot products; the formal (unregulated) limit is TW + TY + TZ = 0 *)
otDotRules = {dot[tV, tV] -> -1, dot[tV, wV] -> TW, dot[tV, yV] -> TY, dot[tV, zV] -> TZ,
   dot[wV, wV] -> W2, dot[yV, yV] -> Y2, dot[zV, zV] -> Z2,
   dot[wV, zV] -> (Y2 - W2 - Z2)/2 + (TY^2 - (TW + TZ)^2)/2,
   dot[wV, yV] -> (Z2 - W2 - Y2)/2 + (TZ^2 - (TW + TY)^2)/2,
   dot[yV, zV] -> (W2 - Y2 - Z2)/2 + (TW^2 - (TY + TZ)^2)/2};

(* ===================== 5. outer functions ===================== *)
otLineSub = {pN2 -> 2 uE u1/W2, pN3 -> 2 uE u2/Z2};
otOuterRaw[proj_, k_, b_] := Module[{op = otOpen[proj, k]},
   Expand[Total[(#[[2]] otContract[#[[1]] b]) & /@ op] /. otDotRules /. otLineSub]];
otOuter[proj_, k_, i_Integer] := otOuter[proj, k, i] = otOuterRaw[proj, k, otBasis[[i]]];
otToLib[e_] := e /. {uE -> Global`u, LW -> Log[H^2 W2], LZ -> Log[H^2 Z2], LY -> Log[H^2 Y2]};

(* I_k from K = -i Sigma (YTW26 normalization):  I_k = -(2^6 pi^4/kappa^2) u1^2 u2^2 Sum_i Ohat_{k,i} c_i
   (derivation in CONVENTIONS.md, Sec. 7). The coefficients c_i may contain Log[H^2 Y2] (or LY), kappa, H, Pi. *)
otIntegrand[c_List, proj_, k_] := Module[{s},
   If[Length[c] =!= 21, Print["otIntegrand: need 21 coefficients"]; Abort[]];
   s = Sum[otOuter[proj, k, i] (c[[i]] /. Log[H^2 Y2] -> LY), {i, 21}];
   otToLib[Expand[-(2^6 Pi^4/kappa^2) u1^2 u2^2 s]]];

(* K given as a tensor expression with free iA iB iR iS (et, etb, vec[tV|yV, .], scalars): decomposed term by term *)
otIntegrandTensor[K_, proj_, k_] := Module[{op = otOpen[proj, k], s},
   s = Total[(#[[2]] otContract[#[[1]] (K /. etb[a_, b_] :> et[a, b] + vec[tV, a] vec[tV, b])]) & /@ op];
   otToLib[Expand[-(2^6 Pi^4/kappa^2) u1^2 u2^2 (s /. otDotRules /. otLineSub /. Log[H^2 Y2] -> LY)]]];

(* integrand of the ordered region u <= u1 <= u2 ([BR] (3.24b)): I(x,x',x'') + I(x,x'',x') *)
otOrdered[Iexpr_] := Expand[Iexpr + otReflect[Iexpr]];
(* census of the logarithms per monomial: keys {} (none), {"w"}, {"y"}, {"z"}, {"w","y"}, ...; the Assemble333 masters
   (Spatial.wl) take AT MOST ONE logarithm per monomial, so any key with two entries (or a squared log) is flagged *)
otLogKey[t_] := Module[{ks = {}},
   If[! FreeQ[t, Log[Global`H^2 W2]], AppendTo[ks, "w"]]; If[! FreeQ[t, Log[Global`H^2 Y2]], AppendTo[ks, "y"]];
   If[! FreeQ[t, Log[Global`H^2 Z2]], AppendTo[ks, "z"]];
   If[! FreeQ[t, Power[Log[_], n_ /; n > 1]], AppendTo[ks, "sq"]]; ks];
otLogCensus[Iexpr_] := Counts[otLogKey /@ otTerms[Iexpr]];
otMultiLogQ[Iexpr_] := AnyTrue[Keys[otLogCensus[Iexpr]], Length[#] > 1 || MemberQ[#, "sq"] &];
(* load the cached outer functions written by build_outer.wl (otherwise they are computed on demand, ~10 s) *)
otLoadCache[] := Module[{f = FileNameJoin[{Directory[], "claude", "outer", "outer_functions.mx"}]},
   If[FileExistsQ[f], Get[f];
    Do[otOuter[pj, k, i] = outerTable[{pj, k, i}], {pj, {"alpha", "gamma"}}, {k, {0, 1}}, {i, 21}];
    Do[otOpen[pj, k] = openTable[{pj, k}], {pj, {"alpha", "gamma"}}, {k, {0, 1}}]]];

(* ===================== 6. reflection and variations ===================== *)
otReflect[e_] := e /. {Global`u1 -> Global`u2, Global`u2 -> Global`u1, W2 -> Z2, Z2 -> W2, TW -> -TZ, TZ -> -TW, TY -> -TY};
(* T_X = sigma_X (d_X - i ep) with the d's of [BR] Table 1 (u <= u1 <= u2, al = u1 - u, be = u2 - u1); the formal limit
   is TW = u1 - u, TY = u2 - u1, TZ = u - u2. Consistent with massSub of Assemble333.wl: T_X^2 = -M_X^2. *)
otTSub["++"] = {TW -> Global`al - I Global`ep, TY -> Global`be - I Global`ep, TZ -> -Global`al - Global`be + I Global`ep};
otTSub["+-"] = {TW -> Global`al - I Global`ep, TY -> Global`be + I Global`ep, TZ -> -Global`al - Global`be - I Global`ep};
otTSub["formal"] = {TW -> Global`u1 - Global`u, TY -> Global`u2 - Global`u1, TZ -> Global`u - Global`u2};

(* ===================== 7. component evaluation (for verification only) ===================== *)
(* all factors with lower indices, every repeated index contracted with eta^{-1} = diag(-1,1,1,1) *)
otMink = DiagonalMatrix[{-1, 1, 1, 1}];
otElimEt = {et[a_, b_] (h : (fld | dfld))[s___, b_, r___] :> h[s, a, r],
   et[a_, b_] vec[p_, b_] :> vec[p, a], et[a_, b_] et[b_, c_] :> et[a, c], et[a_, a_] :> 4, Power[et[a_, b_], 2] :> 4};
otEvalTerm[t_, psi0_, dpsi0_, free_] := Module[{tt0 = t //. otElimEt, idx, dum, vals, fs},
   fs = Flatten[If[Head[tt0] === Times, List @@ tt0, {tt0}] /. Power[x_, n_Integer?Positive] :> ConstantArray[x, n]];
   idx = Cases[fs, (fld | dfld | et | vec)[s__] :> Cases[{s}, _Symbol], {1}] // Flatten;
   idx = DeleteCases[idx, tV | wV | yV | zV];
   dum = Select[DeleteDuplicates[idx], ! MemberQ[Keys[free], #] &];
   Total[Function[vv, Module[{rule = Join[Normal[free], Thread[dum -> vv]], wgt},
       wgt = Times @@ (otMink[[# + 1, # + 1]] & /@ vv);
       wgt (Times @@ fs /. rule /. {fld[a_Integer, b_Integer] :> psi0[[a + 1, b + 1]], dfld[a_Integer, b_Integer, c_Integer] :> dpsi0[[a + 1, b + 1, c + 1]],
            et[a_Integer, b_Integer] :> otMink[[a + 1, b + 1]], vec[tV, a_Integer] :> {-1, 0, 0, 0}[[a + 1]]})]] /@
     Tuples[Range[0, 3], Length[dum]]]];
otEval[e_, psi0_, dpsi0_, free_] := Total[otEvalTerm[#, psi0, dpsi0, free] & /@ otTerms[e]];
