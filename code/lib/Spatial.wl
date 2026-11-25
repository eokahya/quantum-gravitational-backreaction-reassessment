(* ::Package:: *)
(* Spatial.wl -- the spatial integrals of [BR] Sec. 3.4-3.5 as three-dimensional "vacuum" integrals.
   With the regulated Lorentz squares of [BR] (3.2)/(3.30), w^2 = r'^2 - dw^2 = r'^2 + Mw^2 with Mw = i dw (dw stands for
   d_w - i eps, so Re Mw = eps > 0), and similarly for y (r' + r'') and z (r''):
     SP[{l, m, n}, lt] = Int d^3r' d^3r'' (w^2)^-l (y^2)^-m (z^2)^-n  x  {1, ln(H^2 w^2), ln(H^2 y^2), ln(H^2 z^2)}.
   Individual Schwinger-Keldysh variations need not converge at large r; their sum does. Every master is therefore
   evaluated as a linear functional that agrees with the integral whenever it converges (analytic continuation,
   i.e. dimensional regularization of the three space dimensions), and terms independent of all three masses are
   dropped: they are the same for the four variations, whose signs add up to zero ([BR] Table 1, "-1 for each -").
   Methods:
     all powers >= 1  : Fourier (convolution) form  SP = Int d^3k/(2 pi)^3 F_w(k) F_y(k) F_z(k), F the 3D transforms,
                        small-k region continued analytically (k^x), mass-independent pole and constant terms dropped;
     a pure polynomial factor : expansion and angular average -> products of one-loop integrals (dim. reg., finite). *)

(* ---------- Bessel order derivatives at half-integers ---------- *)
DKh[1/2, z_] := Sqrt[Pi/(2 z)] ExpIntegralE[1, 2 z] Exp[z];
DKh[-1/2, z_] := -DKh[1/2, z];
DKh[nu_, z_] /; nu > 1/2 := DKh[nu - 2, z] + (2/z) BesselK[nu - 1, z] + (2 (nu - 1)/z) DKh[nu - 1, z];
DKh[nu_, z_] /; nu < -1/2 := -DKh[-nu, z];

(* ---------- 3D Fourier transforms (k > 0, Re M > 0) ---------- *)
PtGen[a_, k_, M_] := (2 Pi)^(3/2) 2^(1 - a)/Gamma[a] (M/k)^(3/2 - a) BesselK[3/2 - a, M k];
(* expressions in the global symbols kq, Mq (a Function built inside Module would rename its arguments) *)
PtrExpr[a_Integer?Positive] := PtrExpr[a] = FullSimplify[PtGen[a, kq, Mq], {kq > 0, Mq > 0}];
Ptr[a_Integer?Positive][k_, M_] := PtrExpr[a] /. {kq -> k, Mq -> M};
(* transform of (r^2+M^2)^-a ln(H^2 (r^2+M^2)) = ln(H^2) P_a - dP_a/da, a >= 1 *)
LtrExpr[a_Integer?Positive] := LtrExpr[a] = Module[{dP},
  dP = D[PtGen[aa, kq, Mq], aa] /. aa -> a;
  dP = dP /. Derivative[1, 0][BesselK][nu_, z_] :> DKh[nu, z];
  (* FullSimplify writes E1(x) as -Ei(-x); keep the E1 form for kIntegrate *)
  Expand[FullSimplify[Log[H^2] PtGen[a, kq, Mq] - dP, {kq > 0, Mq > 0}] /. ExpIntegralEi[x_] :> -ExpIntegralE[1, Expand[-x]]]];
Ltr[a_Integer?Positive][k_, M_] := LtrExpr[a] /. {kq -> k, Mq -> M};

(* ---------- k integrals with the small-k regulator k^xx, to O(xx^0) (k is the symbol kFT) ---------- *)
kTerm[c_, j_, A_] := c Normal@Series[Gamma[j + 1 + xx] A^(-j - 1 - xx), {xx, 0, 0}];
kTermLog[c_, j_, A_] := c Normal@Series[D[Gamma[j + 1 + xx] A^(-j - 1 - xx), xx], {xx, 0, 0}];
kTermE1[c_, j_, A_, B_] := c Normal@Series[Gamma[j + 1 + xx]/((j + 1 + xx) B^(j + 1 + xx)) *
      Hypergeometric2F1[j + 1 + xx, j + 1 + xx, j + 2 + xx, -A/B], {xx, 0, 0}];
(* integrate an expression sum_t c k^j E^(-A k) {1, Log[k], E^(B' k) ExpIntegralE[1, B k]} over k > 0 *)
kIntegrate[e_] := Module[{ex = Expand[e /. ExpIntegralEi[x_] :> -ExpIntegralE[1, Expand[-x]]], terms},
  terms = If[Head[ex] === Plus, List @@ ex, {ex}];
  Total[Function[t, Module[{ee = Cases[{t}, Exp[x_] :> x, Infinity], ex1 = Cases[{t}, ExpIntegralE[1, x_] :> x, Infinity],
       lg = ! FreeQ[t, Log[kFT]], A, j, c},
      A = -Coefficient[Total[ee], kFT];
      c = t /. Exp[_] -> 1 /. ExpIntegralE[1, _] -> 1 /. Log[kFT] -> 1;
      j = Exponent[c, kFT]; c = c /. kFT -> 1;
      Which[ex1 =!= {}, kTermE1[c, j, A, Coefficient[ex1[[1]], kFT]],
        lg, kTermLog[c, j, A],
        True, kTerm[c, j, A]]]] /@ terms]];
ClearAll[kFT];

(* ---------- masters with all powers >= 1 (Fourier form) ---------- *)
masterK[{l_, m_, n_}, lt_] := masterK[{l, m, n}, lt] = Module[{Fw, Fy, Fz, integrand, res},
  Fw = If[lt === "w", Ltr[l][kFT, Mw], Ptr[l][kFT, Mw]];
  Fy = If[lt === "y", Ltr[m][kFT, My], Ptr[m][kFT, My]];
  Fz = If[lt === "z", Ltr[n][kFT, Mz], Ptr[n][kFT, Mz]];
  integrand = Expand[kFT^2/(2 Pi^2) Fw Fy Fz, kFT] /. Exp[a_] Exp[b_] :> Exp[Expand[a + b]];
  integrand = Expand[PowerExpand[integrand] /. Exp[a_] :> Exp[Expand[a]]];
  res = kIntegrate[integrand] /. f2Rule;
  dropConst[res]];
(* 2F1(a, b; c; z) = 1 at a = b = 0 for all c: the only nonzero parameter derivative of order <= 2 there is
   d_a d_b 2F1 = Li2(z) (c = 1); these arise from the k^-1 (dimension zero) masters, here only {1, 1, 1, y} *)
f2Rule = {Derivative[1, 1, 0, 0][Hypergeometric2F1][0, 0, 1, z_] :> PolyLog[2, z],
   Derivative[i_, j_, k_, 0][Hypergeometric2F1][0, 0, _, _] /; i + j + k <= 2 :> 0};

(* drop xx-poles and terms independent of all masses, after checking that the poles are mass independent *)
massFreeQ[t_] := FreeQ[t, Mw | My | Mz];
dropConst[e_] := Module[{ex = Expand[e], poles, keep},
  poles = Select[If[Head[ex] === Plus, List @@ ex, {ex}], ! FreeQ[#, xx] &];
  If[! AllTrue[poles, massFreeQ], Print["WARNING: mass-dependent pole: ", Short[Select[poles, ! massFreeQ[#] &], 3]]];
  If[! FreeQ[ex, Derivative[__][Hypergeometric2F1]], Print["WARNING: unevaluated 2F1 parameter derivative"]];
  keep = Select[If[Head[ex] === Plus, List @@ ex, {ex}], FreeQ[#, xx] && ! massFreeQ[#] &];
  Total[keep]];

(* ---------- one-loop integrals, 3D dimensional regularization ---------- *)
(* Int d^3r r^(2p) (r^2 + M^2)^-a, and the same with ln(H^2 (r^2 + M^2)) = (ln H^2 - d/da); for a <= 0 the plain
   integral vanishes (1/Gamma(a) = 0) and -d/da acts on 1/Gamma(a): -(-1)^L L! at a = -L *)
T1[p_, a_, M_] := If[a <= 0, 0, Pi^(3/2) Gamma[p + 3/2] Gamma[a - p - 3/2]/(Gamma[3/2] Gamma[a]) M^(3 + 2 p - 2 a)];
T1L[p_, a_, M_] := If[a >= 1, T1[p, a, M] (Log[H^2] + 2 Log[M] + PolyGamma[a] - PolyGamma[a - p - 3/2]),
  -Pi^(3/2) Gamma[p + 3/2] Gamma[a - p - 3/2]/Gamma[3/2] M^(3 + 2 p - 2 a) (-1)^(-a) (-a)!];

(* ---------- a polynomial line P (power <= 0, no logarithm): factorization ---------- *)
(* the momentum of P squared is A^2 + B^2 + 2 A.B (up to the sign of A.B) in terms of the momenta of the other two
   lines (w: r', y: r' + r'', z: r''); expand (A^2 + B^2 + 2 A.B + mP^2)^NP, angular average <(A.B)^k> = A^k B^k/(k+1)
   for even k; mP is the mass of P (0 for the soft-region integrals of masterAnti) *)
lineMass = <|"w" -> Mw, "y" -> My, "z" -> Mz|>;
masterFact[pw_Association, lt_, P_, mP_] := Module[{A, B, NP = -pw[P], one, res = 0},
  {A, B} = DeleteCases[{"w", "y", "z"}, P];
  one[X_, p_] := If[lt === X, T1L[p, pw[X], lineMass[X]], T1[p, pw[X], lineMass[X]]];
  Do[If[EvenQ[k], Do[With[{q = NP - k - i - j},
        res += Binomial[NP, k] 2^k/(k + 1) Multinomial[i, j, q] If[q == 0, 1, mP^(2 q)] one[A, i + k/2] one[B, j + k/2]],
      {i, 0, NP - k}, {j, 0, NP - k - i}]], {k, 0, NP}];
  res];

(* ---------- the logarithm on a line X of power -N <= 0, the other two lines non-polynomial ---------- *)
(* J_N = Int (X^2)^N ln(H^2 X^2) ...:  dJ_N/dM_X^2 = N J_{N-1} + I_{N-1}  (I without the logarithm); J_N is the
   antiderivative in M_X^2 plus a constant fixed by the large-M_X expansion: the only M_X^0 terms are those of the
   soft region, [ln(H^2 M_X^2) + H_N] S_N with S_N = Int (A)(B) |p_X|^(2N), and those of the doubly hard region,
   polynomials in the other masses squared (times ln M_X), which cancel in the Schwinger-Keldysh sum (x' flip).
   Check: the M_X^0 ln M_X coefficient must be 2 S_N up to such a polynomial. *)
masterAnti[pw_Association, X_] := Module[{NN = -pw[X], M = lineMass[X], pwl = pw, dJ, F, sv, Finf, SN, F0, lc, C},
  pwl[X] = pw[X] + 1;
  dJ = NN master[Values[pwl], X] + master[Values[pwl], "-"];
  F = Integrate[Expand[2 sv (dJ /. M -> sv)], sv, Assumptions -> {sv > 0, Mw > 0, My > 0, Mz > 0}] /. sv -> M;
  Finf = Expand[Normal@Series[F, {M, Infinity, 0}, Assumptions -> {Mw > 0, My > 0, Mz > 0}] /. Log[M^2] -> 2 Log[M]];
  F0 = Select[termList0[Finf], FreeQ[# /. Log[M] -> 1, M] &];
  lc = Coefficient[Total[F0], Log[M]];
  SN = masterFact[pw, "-", X, 0];
  (* the doubly hard region adds M_X^0 terms polynomial in the other masses squared (with ln M_X): harmless *)
  If[! PolynomialQ[Expand[lc - 2 SN] /. Thread[DeleteCases[{Mw, My, Mz}, M] -> Sqrt /@ {s1, s2}], {s1, s2}],
    Print["masterAnti ", Values[pw], " ", X, ": ln M coefficient ", lc, " vs 2 S_N = ", 2 SN]];
  C = (Log[H^2] + HarmonicNumber[NN]) SN - (Total[F0] /. Log[M] -> 0);
  Expand[F + C]];
termList0[e_] := If[Head[e] === Plus, List @@ e, {e}];

(* ---------- dispatcher ---------- *)
master[{l_, m_, n_}, lt_] := master[{l, m, n}, lt] = Module[{pw = <|"w" -> l, "y" -> m, "z" -> n|>, polys},
  polys = Select[{"w", "y", "z"}, pw[#] <= 0 && # =!= lt &];
  Which[
    polys =!= {}, masterFact[pw, lt, First[polys], lineMass[First[polys]]],
    lt =!= "-" && pw[lt] <= 0, masterAnti[pw, lt],
    True, masterK[{l, m, n}, lt]]];
