# Outer loop (implementation B) — conventions, interface, and prefactor

**[computed]** denotes a check performed with our own code using exact rational arithmetic. **[derived]** denotes a derivation by hand. **[observed]** denotes a result seen in the output. **[assumed]** denotes an input from the task description or a source that was not tested here.

[BR] denotes `sources/9602316v3.pdf` and YTW26 denotes `sources/2611.02120v1-2.pdf`.

## 0. Files

| File | Contents |
|---|---|
| `outer_tensor.wl` | The package implements vertex (79), the outer lines, abstract-index contractions, the 21-element basis, and `otOuter`, `otIntegrand`, `otIntegrandTensor`, `otOrdered`, `otReflect`, `otTSub`, `otLogCensus`, and `otLoadCache`. |
| `runner333.wl` | A small driver for the integrators allowed in this calculation (`Spatial.wl`, `TimeIntegrals.wl`, and `Assemble333.wl`). Its entry points are `rnTime` and `rnAssemble`. |
| `build_outer.wl` → `cache/outer_functions.mx`, `outer_functions.m` | Two projections × two values of k × 21 basis elements give 84 outer functions. The human-readable version uses the library symbols. |
| `vertex_check.wl` | Component-level comparison of (79), the Euler–Lagrange expression from [BR] (2.4), and the Einstein–Hilbert result. |
| `test_vertex_abstract.wl` | Equality of the abstract-index and component forms of the vertex. |
| `test_322.wl` | Known result for $\gamma_{1,13}$ in [BR] (3.22). |
| `test_outer_components.wl` | Check of the 84 outer functions against an independent component calculation. |
| `test_outer_props.wl` | Reflection, logarithmic structure, cancellation of H, κ, and π, and interface consistency. |
| `test_propagator.wl` | Equality of the YTW26 propagator at D = 4 and [BR] (2.14)–(2.15). |
| `test_runner.wl` | The driver and unit conversion take [BR] (3.44) to (3.49). |
| `test_smoke_schemeB.wl` | End-to-end execution with weights containing TW, TY, and TZ. No reference value was available. |
| `src/` | Text extracted from the PDFs and cropped images of (79), (9), (3.22), and (14)–(15) documenting the transcription. |

In the original calculation directory, each `*.wl` script writes its output to the corresponding `*.out` file. All checks recorded in §9 passed. Run a script with `wolframscript -file X.wl`. The recorded runtimes were approximately 8 s for `build_outer.wl`, 95 s for `test_runner.wl`, and under 20 s for the others.

## 1. Coordinates and the dictionary from YTW26 to [BR]

- In [BR] coordinates, $x^0=u$ (conformal time, $u=-\eta_{\rm YTW}$), $\eta={\rm diag}(-1,1,1,1)$, $t^\mu=\delta^\mu_0$, $t_\mu=-\delta^0_\mu$, $\Omega=a=1/(Hu)$, $g=\Omega^2(\eta+\kappa\psi)$, and $\kappa^2=16\pi G$. YTW26's $h$ and [BR]'s $\psi$ denote the same geometric tensor. **[derived]**
- The following geometric identities follow from $\partial_\eta=-\partial_u$. **[derived and checked in components with `test_propagator.wl`]**
  - $\delta^0_\mu$ (lower index, YTW) $= t_\mu$ ([BR]), whereas $\delta^\mu_0$ (upper index, YTW) $= -t^\mu$. Two factors of the latter give a positive sign.
  - $h_{\beta0}$ (YTW) $= -\psi_{\beta\rho}t^\rho$, $\partial_0^{\rm YTW}=-\partial_u$, and $a^{D-1}H\big|_{D=4}=\Omega^2/u$.
  - Under the identification $x\to x'$, $x'\to x''$, YTW's $\Delta\eta=\eta-\eta'$ becomes $=u''-u'$ (in the formal limit, $=TY$).
  - YTW (33) and (105) give $\Delta x^2_{++}$ as in [BR] (2.16a). YTW (106) gives $\Delta x^2_{+-}$ as in [BR] (2.16c).
- The index notation suppresses index position. Each repeated index is contracted with $\eta$. In the code, `et[a,b]` $=\eta$ is the metric, `vec[tV|wV|yV|zV, a]` denotes a vector, and `dot[p,q]` denotes an inner product.

## 2. Regulation (scheme B), scalar products, branch assignments, and reflection

- The separation vectors in [BR] (3.1) are $w=x-x'$, $y=x'-x''$, and $z=x''-x$. Their regulated squares are $W2, Y2, Z2$ ([BR] (3.2) and Table 1).
- **Exact differentiation rule (task convention)** **[assumed]**. Differentiate the regulated propagator as a function of its regulated argument. This gives $\partial_\mu W2=2w_\mu$ (with respect to $x$), $\partial_\mu Z2=-2z_\mu$, and $\partial'_\mu Y2=2y_\mu$. The time components of the vectors are represented by the regulated quantities $t\cdot w=TW$, $t\cdot y=TY$, and $t\cdot z=TZ$. The explicit conformal factors involving $u,u_1,u_2$ are unregulated.
- The scalar-product rules (`otDotRules`) follow from spatial closure $\vec r_w+\vec r_y+\vec r_z=0$. **[derived]**
  $t\cdot t=-1$, $w\cdot w=W2$, $y\cdot y=Y2$, $z\cdot z=Z2$,
  $w\cdot z=\tfrac12(Y2-W2-Z2)+\tfrac12(TY^2-(TW+TZ)^2)$,
  $w\cdot y=\tfrac12(Z2-W2-Y2)+\tfrac12(TZ^2-(TW+TY)^2)$,
  $y\cdot z=\tfrac12(W2-Y2-Z2)+\tfrac12(TW^2-(TY+TZ)^2)$.
  The formal limit ($TW+TY+TZ=0$) recovers [BR] (3.21). **[computed]**
- On the ordered domain $u\le u_1\le u_2$, set $\alpha=u_1-u$ and $\beta=u_2-u_1$. In `otTSub` and `rnTSub` the branch assignments follow from [BR] Table 1. They obey $T_X=\sigma_X(d_X-i\epsilon)$, where $\sigma_Xd_X$ is the formal value of $t\cdot X$. **[derived]**
  - For $++$, $TW=\alpha-i\epsilon$, $TY=\beta-i\epsilon$, and $TZ=-\alpha-\beta+i\epsilon$.
  - For $+-$, $TW=\alpha-i\epsilon$, $TY=\beta+i\epsilon$, and $TZ=-\alpha-\beta-i\epsilon$.
  These assignments agree with `massSub` in `Assemble333.wl`, with $T_X^2=-M_X^2$ and $M_X=i(d_X-i\epsilon)$. As $\epsilon\to0$, one has $TW=u_1-u$, $TY=u_2-u_1$, and $TZ=u-u_2$.
- Reflection $x'\leftrightarrow x''$, implemented in `otReflect`, maps $u_1\leftrightarrow u_2$, $W2\leftrightarrow Z2$, $TW\to-TZ$, $TZ\to-TW$, and $TY\to-TY$. The closure identities respect this transformation. **[computed with `test_outer_props.wl`, check (1)]**

## 3. The cubic vertex in YTW26 (79) at D = 4

- Equation (79) was transcribed by hand from the PDF (`src/eq79.png`) and translated into [BR] notation using the dictionary (`outer_tensor.wl` §2, with the component form in `vertex_check.wl`). Here $E^{\mu\nu}=\delta S_3/\delta\psi_{\mu\nu}$ is a symmetric functional derivative and $E=E_0-\partial_cE_1^c$. The $\partial_\alpha\{\dots\}$ terms in (79) give $-\partial_cE_1^c$.
- **Printed index contraction in the fourth term of YTW26 (79)** **[computed]**. The printed expression is $\;+(\tfrac D2-1)a^{D-1}H\sqrt{-\tilde g}\,\tilde g^{\alpha\gamma}\tilde g^{\delta(\mu}\delta^{\nu)}_0h_{\gamma\delta,\alpha}$.
  Differentiating the explicit $h_{\delta0}$ in YTW26's own Eq. (9) instead gives $\;+(\tfrac D2-1)a^{D-1}H\sqrt{-\tilde g}\,\tilde g^{\alpha(\mu}\delta^{\nu)}_0\,\tilde g^{\gamma\delta}h_{\gamma\delta,\alpha}$.
  Three independent checks of the contraction were made without reference to the target result.
  1. The corrected (79) equals the Euler–Lagrange expression for the cubic part of [BR] (2.4) on random field two-jets with three seeds. The equality also holds separately for $E_0$ and $E_1$, so the k = 0 and k = 1 pieces agree with [BR]. The printed form differs only in the $E^{0\nu}$ components.
  2. The corrected (79) equals the order-$\kappa^1$ term in the Einstein–Hilbert variation, $-(\Omega^2/\kappa)\sqrt{-g}(G^{\mu\nu}+3H^2g^{\mu\nu})$, for two seeds. The background term ($\kappa^{-1}$) vanishes. The printed form fails the comparison.
  3. The corrected fourth term reproduces [BR] (3.22). The printed fourth term fails this test (§5).
  All calculations reported here use the corrected vertex. Select the printed vertex with `otFourth = "printed"` for diagnostic comparisons.
- The normalization of the hatted expressions is $E_0=\kappa\Omega^2\hat E_0$ and $t_cE_1^c=\kappa\Omega^2\hat E_1$, with $\Omega=\Omega(u)$. The abstract vertex has 39 terms in $\hat E_0$ and 35 in $E_1^{\mu\nu\alpha}$. It agrees exactly with the component vertex. **[computed with `test_vertex_abstract.wl`]**
- For a two-field vertex, symmetric polarization $E(\psi_2,\psi_3)=\tfrac12P(\cdot;2,3)$ replaces each monomial according to $AB\to\tfrac12(A_2B_3+A_3B_2)$.

## 4. Outer propagators

- $`i[\Delta](x;x')=\frac{H^2}{8\pi^2}\big[p_N\,N-p_L\,L\big]`$, $p_N=2uu'/\Delta x^2$, $p_L=\ln(H^2\Delta x^2)$, $N_{ab,cd}=\eta_{ac}\eta_{bd}+\eta_{ad}\eta_{bc}-\eta_{ab}\eta_{cd}$, $L_{ab,cd}=\bar\eta_{ac}\bar\eta_{bd}+\bar\eta_{ad}\bar\eta_{bc}-2\bar\eta_{ab}\bar\eta_{cd}$, $\bar\eta=\eta+tt$ ([BR] (2.14)–(2.15)).
- At D = 4, YTW26 (12)–(15) and (21)–(23) give the same decomposition, with $T^A+T^B+T^C=N$, $T^A=L$, $i\Delta_B=i\Delta_C=i\Delta_N$, and $i\Delta_A=i\Delta_N-\frac{H^2}{8\pi^2}\ln(\tfrac14H^2\Delta x^2)$. Equation (16) holds at separated points, and the ghost propagator (13) equals [BR] (2.15b). **[computed with `test_propagator.wl`]**
- The factor $\tfrac14$ inside the logarithm, corresponding to the additive constant $L\cdot\frac{H^2}{8\pi^2}\ln4$, was dropped from the outer propagators. The outer lines carry `Log[H^2 W2]` and `Log[H^2 Z2]`. The task description and LEDGER K1 assume that this constant leaves $\ln^2(Hu)$ unchanged. **[assumed]** The original note recommends a consistent convention for the inner kernel and gives $f_3=\ln(H^2Y2)-2\ln2$ and $f_2=(\ln(H^2Y2)-2\ln2)^2$. It asks the inner-kernel team to state explicitly whether it retains the constant.
- Each outer propagator carries at most one derivative, supplied by the vertex at $x$. The $x'$ and $x''$ endpoints carry no derivatives because Σ is one-particle irreducible. The outer lines therefore generate neither an equal-time contact term nor a δ distribution. **[derived]** At $x$, the derivatives are $\partial_c p_N(x,x')=2u_1(-t_c/W2-2u\,w_c/W2^2)$ and $\partial_cp_L=2w_c/W2$. For the line ending at $x''$ they are $\partial_cp_N=2u_2(-t_c/Z2+2u\,z_c/Z2^2)$ and $\partial_cp_L=-2z_c/Z2$, with $\partial_cu=-t_c$.

## 5. The outer tensor

- Define $\hat O^{(k)}_{iA\,iB,\,iR\,iS}=\Pi^{\mu\nu}\,\hat E_k(\cdot;2,3)_{\mu\nu}\big[\hat\Delta_{(2)}(x;x')_{\cdot\cdot,iA\,iB}\,\hat\Delta_{(3)}(x;x'')_{\cdot\cdot,iR\,iS}\big]$, with $\hat\Delta=p_NN-p_LL$. The projection $\Pi$ is `"alpha"` $=\eta^{\mu\nu}$ or `"gamma"` $=t^\mu t^\nu$ ([BR] (3.18)). Use $\hat E_0$ for $k=0$ and $t_c\hat E_1^c$ for $k=1$. In the latter case $\partial_u$ acts outside the integrals ([BR] (3.17) and (3.26)).
- Homogeneity gives $\langle E\rangle=\langle E_0\rangle+\partial_u\langle t_cE_1^c\rangle$, since $t_cE_1^c=-E_1^0$. **[derived]**
- For $a\bar\eta_{\mu\nu}+c\,t_\mu t_\nu$ the projections are $\alpha=3a-c$ and $\gamma=c$. Inverting gives $a=\tfrac13(\alpha+\gamma)$ and $c=\gamma$ ([BR] (3.27)). **[derived]**
- `otOuter[proj,k,i]` $=\hat O^{(k)}\cdot B_i$ is rational in $u$ (represented internally by `uE`), $u_1,u_2,W2,Y2,Z2,TW,TY,TZ$, and `LW` and `LZ` (respectively `Log[H^2 W2]` and `Log[H^2 Z2]`). The readable version, `outer_functions.m`, uses the library symbols. Summing over all 21 basis elements gives 1280 monomials for α at $k=0$, 410 for α at $k=1$, 1441 for γ at $k=0$, and 360 for γ at $k=1$. **[observed]**
- **Normalization and symmetry factor.** The outer tensor $\hat O$ constructed with $\tfrac12P$ is symmetric under $x'\leftrightarrow x''$. All 84 functions obey $O_i(x;x'',x')=s_iO_{\pi(i)}(x;x',x'')$, with $s_i=-1$ for the pairs (5,6), (10,11), (14,15), and (19,20), as in YTW26 (38)–(39). **[computed]** [BR] constructs $I$ using $\sum_iV_i(1;2,3)$, which gives an unsymmetrized expression. The two forms are equivalent under the integral, with $\hat O = \tfrac12[I_{\rm BR}+I_{\rm BR}^{\rm yans}]$. The superscript “yans” denotes reflection.
- **Known-result test** **[computed with `test_322.wl`]**. In the formal limit, $u^{-2}\hat O^{(k)}_{\gamma,13}$ equals [BR] (3.22) symmetrized under $x'\leftrightarrow x''$, exactly for both $k=0$ and $k=1$. The prefactor of (3.22) is $\kappa H^2/(2^6\pi^4)=\kappa\Omega^2(H^2/8\pi^2)^2u^2$, so the expression in brackets is $=u^{-2}\hat O$. This agrees with the counting in A5_design §6, in which the A4 tensor includes both attachments and the result carries a factor of ½. Our $\hat O$ equals half the A4 tensor.
- **Independent component check** **[computed with `test_outer_components.wl`]**. All 84 functions agree with the component vertex evaluated on explicit propagator fields using $\tfrac12[E(\psi_2+\psi_3)-E(\psi_2)-E(\psi_3)]$. This check used the formal limit at one numerical point and kept the logarithms exact.
- Every outer monomial contains at most one outer logarithm, either $\ln W2$ or $\ln Z2$. **[computed]** For α and γ at $k=0$, the basis elements carrying logarithms are $\{1,2,7,8,12\}$. For α at $k=1$, $\ln W2$ occurs in $\{1,2,3,5,7,8,12,17,20,21\}$ and $\ln Z2$ occurs in $\{1,2,4,6,7,8,12,16,19,21\}$. For γ at $k=1$, the list also includes element 11 for $\ln W2$ and element 10 for $\ln Z2$. **[observed]**

## 6. Inner-kernel interface

- **Input.** Supply $`K^{iA\,iB,\,iR\,iS}(x',x'')=-i\big[{}^{iA\,iB}\Sigma^{iR\,iS}\big](x';x'')`$ in the YTW26 normalization, including $\kappa^2$, $H$, $\pi$, $a=1/(Hu_1)$, and $a'=1/(Hu_2)$. Use the **$++$ functional form without the branch sign**. The driver implements the $-1$ factors of YTW rule 4 through $2\,{\rm Re}[T(++)-T(+-)]$. Express the input in [BR] coordinates in scheme B (the time component of $y$ is $TY$) at separated points. The task specifies omission of the local tables and the inner T* contact terms. **[assumed]** The indices $iA\,iB$ belong to the $x'$ endpoint (outer line 2), and $iR\,iS$ belong to the $x''$ endpoint (outer line 3). YTW's unprimed $\partial$ denotes $\partial/\partial x'$. Acting on $f_j(x'-x'')$ gives $\partial_\mu F(Y2)=2y_\mu F'$.
- **Basis.** Use the order of YTW26 Table 1, with $\delta_0\to t$ and $\partial\to y$. Symmetrization has unit weight, e.g., $t^{(a}y^{b)}=\tfrac12(t^ay^b+t^by^a)$. Set $a\,b=iA\,iB$ and $r\,s=iR\,iS$. The numbered elements are
  1 $\eta^{ab}\eta^{rs}$; 2 $\eta^{a(r}\eta^{s)b}$; 3 $\eta^{ab}t^rt^s$; 4 $t^at^b\eta^{rs}$; 5 $\eta^{ab}t^{(r}y^{s)}$; 6 $t^{(a}y^{b)}\eta^{rs}$; 7 $\eta^{ab}y^ry^s$; 8 $y^ay^b\eta^{rs}$; 9 $t^{(a}\eta^{b)(r}t^{s)}$; 10 $t^{(a}\eta^{b)(r}y^{s)}$; 11 $y^{(a}\eta^{b)(r}t^{s)}$; 12 $y^{(a}\eta^{b)(r}y^{s)}$; 13 $t^at^bt^rt^s$; 14 $t^at^bt^{(r}y^{s)}$; 15 $t^{(a}y^{b)}t^rt^s$; 16 $t^at^by^ry^s$; 17 $y^ay^bt^rt^s$; 18 $t^{(a}y^{b)}t^{(r}y^{s)}$; 19 $t^{(a}y^{b)}y^ry^s$; 20 $y^ay^bt^{(r}y^{s)}$; 21 $y^ay^by^ry^s$.
  YTW writes $\delta^\mu_0$ with an upper index. Conversion to [BR] coordinates introduces a factor of $-1$ for basis elements containing an odd number of $\delta_0$ factors (5, 6, 10, 11, 14, 15, 19, 20). Elements with an even number (3, 4, 9, 13, 16, 17, 18) retain their sign (§1). For explicit $\partial_0$ factors in $C_{ij}$, use $\partial_0^{\rm YTW}=-\partial_{u_1}$. The covariantly written $\partial^\mu$ retains its sign.
- **Function calls.** For coefficient input, use `otIntegrand[{c1,...,c21}, proj, k]`. Each $c_i$ may contain $u_1,u_2,Y2,TY$, `Log[H^2 Y2]`, `kappa`, `H`, and `Pi`. For tensor input, use `otIntegrandTensor[K, proj, k]` with `et`, `etb`, `vec[tV, .]`, and `vec[yV, .]` and free indices `iA iB iR iS`. The output $I_k$ consists of monomials in $u,u_1,u_2,W2,Y2,Z2,TW,TY,TZ$ and `Log[H^2 W2|Y2|Z2]`, in the `weightsByType` format of `Assemble333.wl`. For the ordered domain, use `otOrdered[I] = I + otReflect[I]` ([BR] (3.24b)).
- **Normalization check.** For a physical $K$, $I_k$ should contain no residual $\kappa$, $H$ (outside logarithms), or $\pi$.
- **Products of logarithms** **[derived and observed]**. With the derivatives inside Σ, multiplying an outer-line logarithm by a separated-point $\ln(H^2Y2)$ term of Σ produces monomials of the form `Log[H^2 W2] Log[H^2 Y2]` (or the analogous $Z2\cdot Y2$ product). The [BR] arrangement places $\partial'_1,\partial''_1$ on the outer lines and has at most one logarithm. The difference comes from transferring derivatives by integration by parts at $x'$ and $x''$. Both `Spatial.wl` and `TimeIntegrals.wl` accept only one logarithm per monomial. The `rnCheck` check in `runner333.wl` stops on these products, and `otLogCensus`/`otMultiLogQ` identify them. For (2b), the inner line contributes no logarithm if the separated-point ghost self-energy contains no explicit logarithm, as stated in the task description. The inner-kernel team was responsible for the Table 5 check. For (2a), one needs either master integrals with two logarithms or a transfer of derivatives back onto the outer lines in the logarithmic terms, including the δ and initial-surface terms. The list of logarithmic basis elements in §5 identifies the affected $c_i$.

## 7. Derivation of the prefactor from first principles **[derived]**

1. **Amputation.** The Schwinger–Dyson relation for $S_2=\tfrac12\psi D\psi$ gives $D^{\alpha\beta}{}_{\mu\nu}\langle\kappa\psi_{\alpha\beta}\rangle=a\bar\eta_{\mu\nu}+c\,t_\mu t_\nu=-\kappa\langle E_{\mu\nu}(x)\rangle$, where $E=\delta S_3/\delta\psi$ (LEDGER A2 convention).
2. For the 3-3-3 topology, $\langle E\rangle=\langle Q(\psi,\psi)\rangle$ and $`\delta\langle\psi(x_2)\psi(x_3)\rangle=\sum_{s's''}\int\!\!\int i\Delta^{+s'}(x_2;x')\,[-i\Sigma^{s's''}](x';x'')\,i\Delta^{s''+}(x'';x_3)`$, where $-i\Sigma=i^2\langle E'E''\rangle_c$ (YTW (78)) and the branch factor is $s's''$. Equivalently, start from $\tfrac{i^2}{2!}\langle E(x)S_3S_3\rangle$. The two attachments are equal under $x'\leftrightarrow x''$ and cancel the $2!$. The result is $\langle E_{\mu\nu}\rangle=\sum s's''\int d^4x'd^4x''\,O^{\rm tam}_{\mu\nu}\cdot K^{s's''}$, where $O^{\rm tam}=\tfrac12P[i\Delta\,i\Delta]=\kappa\Omega^2\big(\tfrac{H^2}{8\pi^2}\big)^2\hat O$. The superscript “tam” denotes the full tensor.
3. It follows that $\alpha_k=-\kappa\cdot\kappa\Omega^2\big(\tfrac{H^2}{8\pi^2}\big)^2\sum s's''(\partial_u)^k\int\!\!\int\hat O_k\cdot K=\frac{\kappa^4H^2}{2^{12}\pi^8}\sum s's''(\partial_u)^k\int\!\!\int(uu_1u_2)^{-2}I_k$, where
   $$I_k=-\frac{2^6\pi^4}{\kappa^2}\,u_1^2u_2^2\;\hat O_k\cdot K\;=\;-\hat O_k\cdot\hat K,\qquad K=\frac{\kappa^2}{2^6\pi^4u_1^2u_2^2}\hat K,\quad \hat K=-\langle\hat E'\hat E''\rangle .$$
   The prefactor $\kappa^4H^2/(2^{12}\pi^8)$ is that of [BR] (3.28). The overall sign is $-\kappa\cdot(-\langle E'E''\rangle)=+$, in agreement with the positive sign in [BR] (3.9a). For (2b), the Fermi factor $-1$ is already included in YTW's ghost $-i\Sigma$.
4. **In-in integration.** The branch contributions cancel when either $x'$ or $x''$ lies outside the past light cone of $x$. The time domain is $u',u''\in[u,1/H]$, and the spatial domain is $\mathbb R^3$. Ordering the time variables as in [BR] (3.24b) gives $\int_u^{\Lambda}\!du'\!\int_u^{\Lambda}\!du''\,I=\int_u^\Lambda\!du_1\!\int_{u_1}^\Lambda\!du_2\,[I(x,x',x'')+I(x,x'',x')]$, with $\Lambda=1/H$ and no additional factor of $\tfrac12$.
5. **Schwinger–Keldysh sum.** On $u\le u_1\le u_2$, the relations $T(--)=T(++)^*$ and $T(-+)=T(+-)^*$ ([BR] p. 40, LEDGER A2 item 5) give $\sum s's''T=2\,{\rm Re}[T(++)-T(+-)]$.
6. **Unit conversion.** Define $T(v)=\int_u^\Lambda du_1\int_{u_1}^\Lambda du_2\,(uu_1u_2)^{-2}\int d^3r'd^3r''\,[I+I^{\rm yans}]_v$. The master integrals contain all spatial factors, including $8\pi^2$ and $(2\pi)^2$. Then
   $$\frac{\alpha,\gamma}{\kappa^4H^2/(2^7\pi^4)}=\frac{1}{2^5\pi^4}\,(\partial_u)^k\,2\,{\rm Re}\big[T(++)-T(+-)\big].$$
   For $k=1$, differentiation gives $u^{-3}P(L_{UH},L_E)\to u^{-4}[-3P+\partial P/\partial L_{UH}]$, where $L_{UH}=\ln(Hu)$ and $L_E=\ln(H\epsilon)$. The coefficient of $L_{UH}^aL_E^b$ for $a+b=2$ is $-3c_{ab}+(a+1)c_{a+1,b}$. Thus the $\ln^3$ terms in $I_1$ contribute to $\ln^2$ ([BR] (3.48a) to (3.49)).
7. **Checks** **[computed]**. The test of (3.22) in §5 checks the outer normalization. For the full integration chain and the unit conversion, `test_runner.wl` uses $I=u_1^2u_2\ln(H^2Y2)/(W2\,Y2^2Z2)$ and $k=1$. It gives a coefficient of $1/16$ for $\ln^3$ and $7/32+\tfrac3{16}\ln2$ for $\ln^2$, exactly reproducing [BR] (3.49).
8. **Calibration constant.** When $K$ is supplied in YTW normalization, the derived overall constant equals 1. This follows from the formula for $I_k$ above and the conversion in step 6, with no further factor or sign. A constant fitted to (2b) should be compared with this value.

## 8. Integration driver (`runner333.wl`)

- `rnTime[I, k, v]` begins with `weightsByType`. It substitutes the branch-specific values of $TW,TY,TZ$ in the weight of each master type. This step is needed because `timeIntegrandVar` assumes mass-free weights. It then applies `timeIntegrandVar`, `fromU`, and `timeAsymptotic` in order, retaining $u^p$ for $p\le-4+k$. `rnCheck` stops if it encounters a monomial containing multiple logarithms or if $W2,Y2,Z2$ or a logarithm remains in a weight.
- `rnAssemble[I, k]` forms $2\,{\rm Re}[T(++)-T(+-)]$, applies `toTW` and $(\partial_u)^k$, and includes the conversion factor $1/(2^5\pi^4)$. It returns the $u^{-4}$ coefficients as {LUH3, LUH2, LUH.LE, LE2, ...}. Its input is the ordered-domain integrand `otOrdered[otIntegrand[...]]`.
- The bounded $f(r)$ part of the $\{1,1,1,y\}$ master is omitted. It gives $u^{-4}\times$ a constant with no logarithm (A5_design §2). The basis integrals use this calculation's own cache, `cache/basis_integrals_B.mx`, independently of the `code/A5` cache.
- **Smoke test.** The chain ran successfully with weights containing TW, TY, and TZ, and the cutoff logarithms canceled. This test used a mock kernel with no known reference value. **[observed]**

## 9. Checks

| Check | File | Recorded result |
|---|---|---|
| Corrected (79) equals the Euler–Lagrange expression for the cubic part of (2.4), for the total and for $E_0$ and $E_1$ separately (three seeds). Includes the negative control. | `vertex_check.wl` | PASS |
| Corrected (79) equals the Einstein–Hilbert result at order $\kappa^1$ (two seeds). The background vanishes. | `vertex_check.wl` | PASS |
| Printed (79) differs from both the Euler–Lagrange expression from (2.4) and the Einstein–Hilbert result, diagnosing the printed error. | `vertex_check.wl` | PASS |
| Abstract and component vertices agree for $E_0$ and $E_1$ (two seeds). Polarization is also checked. | `test_vertex_abstract.wl` | PASS |
| $\hat O_{\gamma,13}$ agrees with symmetrized (3.22) for $k=0,1$. The printed (79) fails the comparison. | `test_322.wl` | PASS |
| All 84 outer functions agree with the independent component calculation. | `test_outer_components.wl` | PASS |
| Reflection (84 functions), a single outer logarithm, cancellation of H/κ/π, interface consistency, and the formal limit of the closure identities. | `test_outer_props.wl` | PASS |
| At D = 4 the YTW propagator agrees with the [BR] N/L form. Eq. (16) and the ghost propagator are also checked. | `test_propagator.wl` | PASS |
| The driver and the unit conversion carry (3.44) into (3.49). | `test_runner.wl` | PASS |

## 10. Assumptions and open issues

- **[assumed]** The task specifies exact differentiation in scheme B and omission of the inner T* contact terms (local sector).
- **[assumed]** The task description and LEDGER K1/Continuation 10 assume that the constant factor $\tfrac14$ inside the logarithm and the local terms leave $\ln^2(Hu)$ unchanged.
- **[assumed]** In this representation, distributional integration by parts accounts for the outer-line δ terms of [BR] (3.52)–(3.53) without separate entries. Whether boundary terms on the initial surface ($u'=1/H$) contribute to the leading logarithm was not tested here.
- **[derived and observed]** The available master integrals in this calculation cannot integrate the products of logarithms in (2a) (§6). This was an outstanding issue for the integration team.
- This calculation covers (2a) and (2b), both with graviton outer lines. Diagram (2c) has ghost outer lines and lies outside its scope.
