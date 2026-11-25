(* ::Package:: *)
(* Assemble333.wl -- time integrands of the 3-3-3 diagrams from the A4 integrands and the spatial masters.
   Needs Spatial.wl and TimeIntegrals.wl.
   For a diagram, projection and k (I_0 or the I_1 of d_u I_1) the contribution is
     kappa^4 H^2/(2^12 pi^8) (d_u)^k Sum_{s', s''} s' s'' Int_u^Lam du1 Int_u1^Lam du2 (u u1 u2)^-2
        Int d^3r' d^3r'' [I(x, x', x'') + I(x, x'', x')]                          ([BR] (3.24b), (3.26), (3.28))
   with the regulated squares of Table 1 for each variation (s', s''). The "--" and "-+" variations are the complex
   conjugates of "++" and "+-", so the sum over variations is 2 Re[T(++) - T(+-)].
   Each monomial c u^a u1^b u2^c (w^2)^-l (y^2)^-m (z^2)^-n {1, ln} becomes c u^(a-2) u1^(b-2) u2^(c-2) master[{l,m,n}, lt]. *)

swap333[e_] := e /. {u1 -> u2, u2 -> u1, W2 -> Z2, Z2 -> W2};
masterLogType[t_] := Which[! FreeQ[t, Log[H^2 W2]], "w", ! FreeQ[t, Log[H^2 Y2]], "y", ! FreeQ[t, Log[H^2 Z2]], "z", True, "-"];
masterType[t_] := Module[{tt = t /. Log[_] -> 1}, {-Exponent[tt, W2], -Exponent[tt, Y2], -Exponent[tt, Z2], masterLogType[t]}];
(* Association: master type -> time weight (u u1 u2)^-2 times the polynomial in u, u1, u2 *)
weightsByType[e_] := GroupBy[termList[e], masterType, Total[Function[t, Module[{ty = masterType[t]},
       t/(W2^-ty[[1]] Y2^-ty[[2]] Z2^-ty[[3]] If[ty[[4]] === "-", 1, Log[H^2 ToExpression[ToUpperCase[ty[[4]]] <> "2"]]])/(u u1 u2)^2]] /@ #] &];

(* ---------- masters prepared for the time integrals ---------- *)
(* logarithms of products and ratios of mass combinations (each of positive real part) split; H = 1/Lam *)
massQ[x_] := ! FreeQ[x, Mw | My | Mz];
splitMassLog[x_] := Module[{tg = Together[x], num, den},
  num = FactorList[Numerator[tg]]; den = FactorList[Denominator[tg]];
  Total[#[[2]] Log[#[[1]]] & /@ num] - Total[#[[2]] Log[#[[1]]] & /@ den]];
(* powers of rational functions of the masses (the 1 - z = S/(2 My) of the 2F1 terms) -> powers of linear factors *)
splitMassPow[b_, n_] := Module[{tg = Together[b]},
  Times @@ (#[[1]]^(n #[[2]]) & /@ FactorList[Numerator[tg]]) Times @@ (#[[1]]^(-n #[[2]]) & /@ FactorList[Denominator[tg]])];
prepMaster[m_] := Expand[m /. Log[x_] /; massQ[x] :> splitMassLog[x] /.
      Power[b_, n_Integer] /; massQ[b] && ! PolynomialQ[b, {Mw, My, Mz}] :> splitMassPow[b, n] /.
      {Log[H^2] -> -2 LLAM, Log[H] -> -LLAM} /. Log[1] -> 0];
(* {1,1,1,y}: 4 pi^4 [f(r) - ln S ln(H^2 S) - ln^2(2)/2]; the bounded f(r) = ln^2(r)/2 + Li2(1 - r), r = S/(2 My), tends
   to -Li2(al/(al + be)) for ++ and -- and to 0 for +- and -+ as ep -> 0, and is integrated separately (fPart333) *)
masterTime[ty_] := masterTime[ty] = If[ty === {1, 1, 1, "y"},
  prepMaster[4 Pi^4 (-Log[Mw + My + Mz] (Log[H^2] + Log[Mw + My + Mz]) - Log[2]^2/2)],
  prepMaster[master[Take[ty, 3], ty[[4]]]]];

(* ---------- variations and canonical linear forms ---------- *)
dVar = <|"++" -> {al, be, al + be}, "+-" -> {al, -be, -al - be}|>;
massSub[v_] := Thread[{Mw, My, Mz} -> (I dVar[v] + ep)];
(* b = I s + n ep (s real linear in al, be): b = ph (lam - I c ep) with lam in {al, be, al + be}, or b = n ep *)
canonForm[b_] := Module[{e = Expand[b], n, s, ka, kb, k, lam},
  n = Coefficient[e, ep];
  If[NumericQ[n] && n < 0, Return[{-1, 1, 1} canonForm[-e]]];   (* only for powers: b = -(-b) *)
  s = Expand[(e - n ep)/I];
  If[s === 0, Return[{n, ep, 0}]];
  ka = Coefficient[s, al]; kb = Coefficient[s, be];
  If[! FreeQ[{n, ka, kb}, al | be | ep | u] || ! (NumericQ[n] && n > 0), Print["canonForm: unexpected form ", b]; Abort[]];
  {k, lam} = Which[kb === 0, {ka, al}, ka === 0, {kb, be}, ka === kb, {ka, al + be}, True, Print["canonForm: mixed form ", b]; Abort[]];
  {I k, lam, n/k}];
(* ln b = ln ph + ln(lam - I c ep): the arguments add without crossing the cut (Re b > 0) *)
canonLog[b_] := Module[{f = canonForm[b]},
  If[! (NumericQ[Coefficient[Expand[b], ep]] && Coefficient[Expand[b], ep] > 0), Print["canonLog: Re b <= 0: ", b]; Abort[]];
  If[f[[2]] === ep, Log[f[[1]]] + Log[ep], Log[f[[1]]] + Log[f[[2]] - I f[[3]] ep]]];
canonPow[b_, n_] := Module[{f = canonForm[b]}, If[f[[2]] === ep, (f[[1]] ep)^n, f[[1]]^n (f[[2]] - I f[[3]] ep)^n]];
(* the time integrand of one master type and variation: logarithms and powers of the mass forms in canonical form
   (positive powers then expand into polynomials); u1 = U1 = u + al and u2 = U2 = u + al + be are kept as factors *)
timeIntegrandVar[ty_, w_, v_] := Module[{m = masterTime[ty] /. massSub[v]},
  m = m /. {Log[b_] /; ! FreeQ[b, al | be | ep] :> canonLog[b]} /.
      {Power[b_, n_Integer] /; ! FreeQ[b, al | be] && Head[b] === Plus && FreeQ[b, Log] :> canonPow[b, n]};
  Expand[(w /. {u1 -> U1, u2 -> U2}) m]];
fromU[e_] := e /. {U1 -> u + al, U2 -> u + al + be};

(* ---------- basis terms ---------- *)
(* a term = coefficient (free of al, be, ep except ln ep) x basis; the basis carries all al, be, ep dependence *)
(* {coefficient, basis}: the basis carries the dependence on al, be, ep (forms, U1, U2, powers of ep, logarithms of
   forms); u, LLAM, ln ep and numbers go to the coefficient *)
basisSplit[t_] := Module[{fs = facList[t], b},
  b = Select[fs, ! FreeQ[#, al | be | ep | U1 | U2] && ! MatchQ[#, Log[ep] | Power[Log[ep], _]] &];
  {Times @@ Complement[fs, b] /. Log[ep] -> LEP, Times @@ b}];
(* homogeneity degree of Int dal dbe basis = time dimension of the basis integral *)
basisDim[b_] := Exponent[b /. Log[_] -> 1 /. {al -> lam al, be -> lam be, U1 -> lam U1, U2 -> lam U2, ep -> lam ep}, lam] + 2;
