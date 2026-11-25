(* ::Package:: *)
(* ExternalLeg.wl -- attaching the external leg and forming H_eff, as verified in task A2 (code/A2/derived.wl).
   Amputated 1-point function:  D <kappa psi_{mu nu}> = a(u) bar-eta_{mu nu} + c(u) t_mu t_nu   (2.19)
   Full 1-point function:       <kappa psi_{mu nu}> = A(u) bar-eta_{mu nu} + C(u) t_mu t_nu    (2.20)
   with C = G_C[3a + c], A = -4 G_A[a] + G_C[3a + c] (2.21), retarded from the onset of inflation u = 1/H. *)

(* (2.22): G on u^-4 (H u)^z *)
GAz[z_] := H^2/(3 z (1 - z/3)) ((H u)^z - (1 - z/3) - z/3 (H u)^3);
GCz[z_] := H^2/(2 (1 - z) (1 - z/2)) (-(H u)^z + 2 (1 - z/2) H u - (1 - z) (H u)^2);
(* G on u^-4 ln^n(H u), n = 0, 1, 2, ... (the z-derivatives at z = 0) *)
GAlog[n_Integer] := GAlog[n] = Module[{z}, Expand[n! Coefficient[Normal@Series[GAz[z], {z, 0, n}], z, n]]];
GClog[n_Integer] := GClog[n] = Module[{z}, Expand[n! Coefficient[Normal@Series[GCz[z], {z, 0, n}], z, n]]];

(* apply G_A, G_C to a source that is a polynomial in L = ln(H u) times u^-4 *)
applyG[g_, src_] := Module[{p = Expand[src u^4 /. Log[H u] -> Lg]},
  Sum[Coefficient[p, Lg, n] g[n], {n, 0, Exponent[p, Lg]}]];
fullFromAmputated[a_, c_] := Module[{CC = applyG[GClog, 3 a + c]}, {Expand[-4 applyG[GAlog, a] + CC], Expand[CC]}];

(* (2.24) *)
HeffOf[A_, C_] := H/Sqrt[1 - C] (1 - (1/2 u D[A, u])/(1 + A));
