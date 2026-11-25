(* ::Package:: *)
(* Core.wl -- conventions, jet symbols, an index language for printed expressions, and the
   Euler-Lagrange operator, for the D = 4 re-derivation of Tsamis & Woodard, hep-ph/9602316 [BR].

   Conventions of [BR] Sec. 2.1:
     x^mu = (u, x1, x2, x3), with u the conformal time of (2.2): Omega = 1/(H u), onset of inflation at u = 1/H.
     eta = diag(-1, 1, 1, 1) (spacelike metric), t_mu = eta_{mu 0} = -delta^0_mu (2.8a), so t^mu = (1, 0, 0, 0).
     g_{mu nu} = Omega^2 (eta_{mu nu} + kappa psi_{mu nu}) (2.3); pseudo-graviton indices move with eta.
   Arrays are 1-based in Mathematica; a spacetime index i in 0..3 sits at position i+1. *)

X = {u, x1, x2, x3};
eta = DiagonalMatrix[{-1, 1, 1, 1}];
sg[i_Integer] := eta[[i + 1, i + 1]];
tL = {-1, 0, 0, 0};
tU = eta . tL;
Omega = 1/(H u);
dlnOmega = Table[D[Log[Omega], X[[c]]], {c, 4}];   (* (ln Omega)_{,c} = t_c / u *)

(* ---------- jet symbols ----------
   ps[a,b] = psi_{ab}, dps[a,b,c] = psi_{ab,c}, ddps[a,b,c,d] = psi_{ab,cd}, all lower indices, canonically ordered.
   gb[a] = ghost-bar omega-bar^a, gh[a] = ghost omega^a (upper indices, as in (2.6)); dgb[a,c], dgh[a,c] their
   derivatives with a lower derivative index. *)
ps[a_Integer, b_Integer] /; a > b := ps[b, a];
dps[a_Integer, b_Integer, c_Integer] /; a > b := dps[b, a, c];
ddps[a_Integer, b_Integer, c_Integer, d_Integer] /; a > b := ddps[b, a, c, d];
ddps[a_Integer, b_Integer, c_Integer, d_Integer] /; c > d := ddps[a, b, d, c];
ddgb[a_Integer, c_Integer, d_Integer] /; c > d := ddgb[a, d, c];
ddgh[a_Integer, c_Integer, d_Integer] /; c > d := ddgh[a, d, c];

psiVars = Union@Flatten@Table[ps[a, b], {a, 0, 3}, {b, 0, 3}];
dpsiVars = Union@Flatten@Table[dps[a, b, c], {a, 0, 3}, {b, 0, 3}, {c, 0, 3}];
ddpsiVars = Union@Flatten@Table[ddps[a, b, c, d], {a, 0, 3}, {b, 0, 3}, {c, 0, 3}, {d, 0, 3}];

(* ---------- index language ----------
   up[i], dn[i] mark index positions; every index name that occurs twice is summed over 0..3.
   psi[A,B] = psi with the given index positions; psid[A,B,C] = psi_{AB,C} (derivative index last);
   tr[] = psi = psi^mu_mu; trd[C] = psi_{,C}; tt[A] = t; et[A,B] = eta (or a Kronecker delta);
   wb[A], wbd[A,C] = omega-bar, its derivative; w[A], wd[A,C] = omega, its derivative. *)
pos[up[i_]] := i; pos[dn[i_]] := i;
fup[up[i_]] := sg[i]; fup[dn[_]] := 1;   (* raising a natural lower index *)
fdn[dn[i_]] := sg[i]; fdn[up[_]] := 1;   (* lowering a natural upper index *)
isInt[(up | dn)[_Integer]] := True; isInt[_] := False;

evalRules = {
  psi[A_?isInt, B_?isInt] :> fup[A] fup[B] ps[pos[A], pos[B]],
  psid[A_?isInt, B_?isInt, Cc_?isInt] :> fup[A] fup[B] fup[Cc] dps[pos[A], pos[B], pos[Cc]],
  tr[] :> Sum[sg[i] ps[i, i], {i, 0, 3}],
  trd[Cc_?isInt] :> fup[Cc] Sum[sg[i] dps[i, i, pos[Cc]], {i, 0, 3}],
  tt[up[i_Integer]] :> tU[[i + 1]], tt[dn[i_Integer]] :> tL[[i + 1]],
  et[up[i_Integer], up[j_Integer]] :> eta[[i + 1, j + 1]],
  et[dn[i_Integer], dn[j_Integer]] :> eta[[i + 1, j + 1]],
  et[up[i_Integer], dn[j_Integer]] :> KroneckerDelta[i, j],
  et[dn[i_Integer], up[j_Integer]] :> KroneckerDelta[i, j],
  wb[A_?isInt] :> fdn[A] gb[pos[A]], w[A_?isInt] :> fdn[A] gh[pos[A]],
  wbd[A_?isInt, Cc_?isInt] :> fdn[A] fup[Cc] dgb[pos[A], pos[Cc]],
  wd[A_?isInt, Cc_?isInt] :> fdn[A] fup[Cc] dgh[pos[A], pos[Cc]]
};

indexNames[term_] := Union@Cases[term, (up | dn)[s_Symbol] :> s, {0, Infinity}];

evTerm[term_] := Module[{names = indexNames[term], vals},
  If[names === {}, Return[term //. evalRules]];
  Total[Table[term /. Thread[names -> vals] //. evalRules, {vals, Tuples[Range[0, 3], Length[names]]}]]
];
Ev[expr_] := Module[{e = Expand[expr]},
  If[Head[e] === Plus, Total[evTerm /@ (List @@ e)], evTerm[e]]
];

(* ---------- multi-field version (vertex operators of [BR] Tables 2-5) ----------
   A vertex operator is written with et[], tt[], 1/u and derivative markers d[k, A] (derivative acting on line k)
   or dd[k, l] (the contracted derivative d_k . d_l). Line k carries the indices given in lineIdx[[k]]; the field on
   it is F[k][...] (graviton, natural lower indices) or a ghost line. lineKinds lists "g" (graviton), "gb" (ghost-bar)
   or "gh" (ghost) for each line. *)
fieldRules = {
  F[k_][A_?isInt, B_?isInt] :> fup[A] fup[B] f[k][pos[A], pos[B]],
  dF[k_][A_?isInt, B_?isInt, Cc_?isInt] :> fup[A] fup[B] fup[Cc] df[k][pos[A], pos[B], pos[Cc]],
  G[k_][A_?isInt] :> fdn[A] gf[k][pos[A]],
  dG[k_][A_?isInt, Cc_?isInt] :> fdn[A] fup[Cc] dgf[k][pos[A], pos[Cc]]
};
f[k_][a_Integer, b_Integer] /; a > b := f[k][b, a];
df[k_][a_Integer, b_Integer, c_Integer] /; a > b := df[k][b, a, c];

attachFields[term_, lineIdx_, lineKinds_] := Module[{t = term, ders, m, prod = 1},
  t = t /. dd[k_, l_] :> (m = Unique["m"]; d[k, up[m]] d[l, dn[m]]);
  ders = Cases[{t}, d[k_, A_] :> {k, A}, Infinity];
  If[Length[Union[First /@ ders]] < Length[ders], Abort[]];  (* at most one derivative per line *)
  t = t /. d[__] -> 1;
  Do[
    With[{der = Select[ders, First[#] == k &]},
      prod *= Switch[lineKinds[[k]],
        "g", If[der === {}, F[k] @@ (dn /@ lineIdx[[k]]), dF[k] @@ Join[dn /@ lineIdx[[k]], {der[[1, 2]]}]],
        _, If[der === {}, G[k][dn[lineIdx[[k, 1]]]], dG[k][dn[lineIdx[[k, 1]]], der[[1, 2]]]]]],
    {k, Length[lineIdx]}];
  t prod
];
EvLines[op_, lineIdx_, lineKinds_] := Module[{e = Expand[op], terms},
  terms = If[Head[e] === Plus, List @@ e, {e}];
  Total[(Ev[attachFields[#, lineIdx, lineKinds]] //. fieldRules) & /@ terms]
];

(* ---------- polarization of a monomial Lagrangian onto distinct lines ----------
   polarize[L, {k1, k2, ...}] puts psi -> sum_j s_j f[k_j] (and the same for derivatives) and keeps the coefficient
   of s_1 s_2 ...: the sum over all assignments of the fields of each monomial to the lines. Ghost fields stay. *)
polarize[L_, lines_List] := Module[{s, rules, e},
  rules = Join[
    (# -> Sum[s[j] f[lines[[j]]] @@ (List @@ #), {j, Length[lines]}]) & /@ psiVars,
    (# -> Sum[s[j] df[lines[[j]]] @@ (List @@ #), {j, Length[lines]}]) & /@ dpsiVars];
  e = Expand[L /. rules];
  Coefficient[e, Times @@ Table[s[j], {j, Length[lines]}]] /. s[_] -> 0
];

(* ---------- jets: total derivative and Euler-Lagrange operator ---------- *)
(* TotD[e, c]: total derivative d/dx^c of a jet expression (explicit u dependence included). *)
TotD[e_, c_Integer] := D[e, X[[c + 1]]] +
  Sum[D[e, v] dps @@ Append[List @@ v, c], {v, psiVars}] +
  Sum[D[e, v] ddps @@ Join[List @@ v, {c}], {v, dpsiVars}];

(* field substitution: ps -> fields[[a,b]] (explicit functions of X) and its derivatives *)
fieldSubs[fields_] := Join[
  Flatten@Table[ps[a, b] -> fields[[a + 1, b + 1]], {a, 0, 3}, {b, a, 3}],
  Flatten@Table[dps[a, b, c] -> D[fields[[a + 1, b + 1]], X[[c + 1]]], {a, 0, 3}, {b, a, 3}, {c, 0, 3}],
  Flatten@Table[ddps[a, b, c, d] -> D[fields[[a + 1, b + 1]], X[[c + 1]], X[[d + 1]]], {a, 0, 3}, {b, a, 3}, {c, 0, 3}, {d, c, 3}]
];

(* EL[L, fields, x0]: Euler-Lagrange expressions dS/d psi_{ab} (a <= b, independent components) of a first-order
   jet Lagrangian L, evaluated on explicit fields at the point x0. Returned as a symmetric 4x4 matrix
   E[[a,b]] = dS/d psi_{ab} for the independent component (so off-diagonal entries are 2 x the symmetric derivative). *)
EL[L_, fields_, x0_] := Module[{subs = fieldSubs[fields], at = Thread[X -> x0], res},
  res = Table[
    (D[L, ps[a, b]] /. subs /. at) -
      Sum[D[D[L, dps[a, b, c]] /. subs, X[[c + 1]]] /. at, {c, 0, 3}],
    {a, 0, 3}, {b, 0, 3}];
  res
];

(* random polynomial fields of degree 2 around x0 with small integer coefficients (generic 2-jets at x0) *)
randomFields[x0_, seed_] := Module[{mons, dx = X - x0, m = ConstantArray[0, {4, 4}]},
  SeedRandom[seed];
  mons = Join[{1}, dx, Flatten@Table[dx[[i]] dx[[j]], {i, 4}, {j, i, 4}]];
  Do[m[[a, b]] = RandomInteger[{-4, 4}, Length[mons]] . mons; m[[b, a]] = m[[a, b]], {a, 4}, {b, a, 4}];
  m
];

isZero[e_] := Module[{x = Expand[e]}, x === 0 || (LeafCount[x] < 20000 && TrueQ[Simplify[x] === 0])];
check[label_, expr_] := Module[{vals = Flatten[{expr}], ok},
  ok = AllTrue[vals, isZero];
  Print[If[ok, "PASS  ", "FAIL  "], label];
  If[! ok, Print["      residual: ", Short[Select[Expand[vals], ! isZero[#] &], 6]]];
  ok
];
