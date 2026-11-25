(* ::Package:: *)
(* printed_targets.wl -- printed formulas of [BR] Secs. 2.3, 2.5, 2.6 and 3 (Table 1), used ONLY for comparison. *)

(* (2.21): A = -4 G_A[a] + G_C[3a + c],  C = G_C[3a + c]  (encoded as the differential relations they imply) *)

(* (2.22a,b): retarded Green's functions on u^-4 (H u)^zeta *)
printedGA[z_] := H^2/(3 z (1 - z/3)) ((H u)^z - (1 - z/3) - z/3 (H u)^3);
printedGC[z_] := H^2/(2 (1 - z) (1 - z/2)) (-(H u)^z + 2 (1 - z/2) H u - (1 - z) (H u)^2);

(* (2.24) *)
printedHeff[A_, C_] := H/Sqrt[1 - C] (1 - (1/2 u D[A, u])/(1 + A));

(* (2.27b): the 1-point interaction induced by delta F_mu = delta^0_mu Omega^-1 phi(u) *)
printedLdelta = ps[0, 0] D[phi[u], u] + 1/2 Sum[sg[i] ps[i, i], {i, 0, 3}] D[phi[u], u] + 2/u ps[0, 0] phi[u];

(* (2.28) *)
printedDa = kappa/2 D[phi[u], u];
printedDc = kappa/2 D[phi[u], u] + 2 kappa/u phi[u];

(* (2.29)-(2.31) *)
printedPhi[z_] := u^-3 (H u)^z - H^3;
printedDa30[z_] := kappa/2 (z - 3) u^-4 (H u)^z;
printedDc30[z_] := kappa/2 (z + 1) u^-4 (H u)^z - 2 kappa H^3/u;
printedDA31[z_] := 2 kappa H^2 (-(H u)^z/(z (z - 1)) + (z - 3)/(3 z) - (z - 3)/(z - 1) H u/2 + (H u)^3/6);
printedDC31[z_] := 2 kappa H^2 (-(H u)^z/(z - 1) - (z - 3)/(z - 1) H u/2 + (H u)^3/2);

(* (2.16a-d): the quantity Delta x^2 - Delta u^2 + 2 i eps |Delta u| + eps^2 of (2.14) for the four variations,
   labelled (sign at x, sign at x'); Delta u = u' - u, rr = Delta x *)
printed216 = <|
  {"+", "+"} -> (rr - Abs[du] + I ep) (rr + Abs[du] - I ep),
  {"-", "+"} -> (rr - du + I ep) (rr + du - I ep),
  {"+", "-"} -> (rr - du - I ep) (rr + du + I ep),
  {"-", "-"} -> (rr - Abs[du] - I ep) (rr + Abs[du] + I ep)|>;

(* Table 1: d_w, d_z, d_y for (V(x'), V(x'')), assuming u <= u' <= u'' <= 1/H; w = x - x', z = x'' - x, y = x' - x'' *)
printedTable1 = <|
  {"+", "+"} -> {upr - u, upp - u, upp - upr},
  {"+", "-"} -> {upr - u, u - upp, upr - upp},
  {"-", "+"} -> {u - upr, upp - u, upp - upr},
  {"-", "-"} -> {u - upr, u - upp, upr - upp}|>;

(* (5.1a,b): amputated coefficients, leading ln^2(Hu) term, per diagram (2a), (2b), (2c), (2d), in units of
   H^-2 (kappa H/(4 pi u))^4 = H^-2 K u^-4 with K = (kappa H/(4 pi))^4 *)
printedNa = {-1795/9, 604/9, 320/3, -52/3};
printedNc = {1157/3, -800/3, -112, 8};
(* (5.2a,b): full coefficients, printed with the prefactor (kappa H/(4 pi u))^4; leading ln^3 for A, ln^2 for C *)
printedA3 = {7180/81, -2416/81, -1280/27, 208/27};
printedC2 = {319/6, 49/3, -52, 11};
(* (5.3a): H_eff = H {1 - K [sum of these] (Ht)^2 + ...} *)
printedHeffCoef = {4309/54, -1649/27, -172/9, 5/9};
