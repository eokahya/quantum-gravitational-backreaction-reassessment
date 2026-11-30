# Calculation A. Diagrams (2b) and (2a) with the YTW graviton self-energy

**Original report dated 23 November 2026.** English translation by Codex of the archived Antigravity calculation report. The source directory was `decisive/A/`. Its packaged counterpart is `antigravity/calculation/`. Script names below are relative to this directory unless a path beginning with `code/` is given, in which case the path is relative to the repository root. The reproduction guide identifies the supplied inputs, saved outputs and historical checks. [Guide](../README.md) · [Archival errata](../../ERRATA.md)

**Units and conventions.** BR denotes the Tsamis–Woodard two-loop calculation, BR-SE their companion self-energy calculation, and YTW26 the v1 one-loop self-energy of Yeşilyurt, Tsamis and Woodard (arXiv:2611.02120v1). We give the coefficient of $u^{-4}$ in units of $\kappa^4H^2/(2^7\pi^4)$, as in BR Eq. (3.50). Write $L_{UH}=\ln(Hu)$ and $L_E=\ln(H\epsilon)$. Differentiation of the regulated external lines includes their equal-time $\delta$ contributions.

**Scope.** The inner kernel uses only the nonlocal terms in YTW26 Tables 5, 6 and 7. This calculation excludes local Tables 2, 3, 4, 8, 11 and 13 and the terms proportional to $\ln(2\mu a/H)$ in Eqs. (103)–(104). Calculation A constructed its outer integrands independently within the project and used the common integration routines listed in Sec. 4.1. Calibration against BR and the comparison of leading secular growth use $L_{UH}^2$. The tables also give the coefficients of $L_{UH}L_E$ and $L_E^2$. The report's code label `FIXED` denotes one proposed differential representation of the separated-point kernel. Section 3.2 gives the historical interpretation and the subsequent qualification.

## 1. Ghost-loop calibration and graviton-loop result

For each projection we extract the coefficients of $(L_{UH}^2,L_{UH}L_E,L_E^2)$ at order $u^{-4}$. The assembly found zero for the cubic logarithm, for the terms in $u^{-5}$, $u^{-6}$ and $u^{-7}$, and for the residual dependence on $\ln\Lambda$ in the tested logarithmic coefficients. The final coefficients in the tables contain no residual $\ln 2$, Euler's constant $\gamma_E$, or $\pi^2$. The numerical precision of the terms involving $L_E$ is specified below. [Assembly output](../../checks/antigravity-assembly-output.txt)

### 1.1. Candidate YTW26 tables (`FIXED`)

| Diagram | Projection | $L_{UH}^3$ | $L_{UH}^2$ (exact) | $L_{UH} L_E$ | $L_E^2$ | $L_{UH}^2$ (decimal) |
|---|---|---:|---:|---:|---:|---:|
| **`(2b)` (`2b_fixed`, ghost)** | $\alpha$ | $0$ | **$234$** | $-460$ | $226$ | $234.0000000000$ |
| **`(2b)` (`2b_fixed`, ghost)** | $\gamma$ | $0$ | **$-\frac{400}{3}$** | $\frac{668}{3}$ | $-\frac{268}{3}$ | $-133.3333333333$ |
| **`(2b)` derived quantities** | $h = \frac{\alpha+10\gamma}{18}$ | $0$ | **$-\frac{1649}{27}$** | — | — | $-61.0740740741$ |
| **`(2b)` derived quantities** | $\lambda = -\frac{\alpha+4\gamma}{3}$ | $0$ | **$\frac{898}{9}$** | — | — | $+99.7777777778$ |
| **`(2a)` (`2a_fixed`, graviton)** | $\alpha$ | $0$ | **$-576$** | $672$ | $-640$ | $-576.0000000000$ |
| **`(2a)` (`2a_fixed`, graviton)** | $\gamma$ | $0$ | **$\frac{673}{3}$** | $-\frac{1394}{3}$ | $\frac{769}{3}$ | $+224.3333333333$ |
| **`(2a)` derived quantities** | $h = \frac{\alpha+10\gamma}{18}$ | $0$ | **$\frac{2501}{27}$** | — | — | $+92.6296296296$ |
| **`(2a)` derived quantities** | $\lambda = -\frac{\alpha+4\gamma}{3}$ | $0$ | **$-\frac{964}{9}$** | — | — | $-107.1111111111$ |

The $L_{UH}^2$ entries for (2a) are exact symbolic rationals. The double-log evaluation in `TimeIntegrals.wl` uses high-precision numerical basis integrals. For the mixed and pure regulator logarithms, the report gives about 44–48 digits of precision and differences smaller than $10^{-41}$ from the rational values displayed. [Saved coefficients](work/final_summary_all.wl)

#### Single- and double-log sectors of (2a)

The sector names count logarithms in the integrand. The `single` sector includes integrands with zero or one logarithm. The `dlog` sector contains products of logarithms on distinct lines ($wy$ or $zy$).

| Projection | Sector | $L_{UH}^2$ | $L_{UH} L_E$ | $L_E^2$ | Sum of the three coefficients |
|---|---|---:|---:|---:|---:|
| $\alpha$ (`2a_fixed`) | Zero/single log (`single`) | $-\frac{1144}{3}$ | $\frac{3562}{3}$ | $-806$ | $0$ |
| $\alpha$ (`2a_fixed`) | Double log (`dlog`, `wy`/`zy`) | $-\frac{584}{3}$ | $-\frac{1546}{3}$ | $166$ | $-544$ |
| $\alpha$ (`2a_fixed`) | **Total** | **$-576$** | **$672$** | **$-640$** | **$-544$** |
| $\gamma$ (`2a_fixed`) | Zero/single log (`single`) | $\frac{845}{3}$ | $-683$ | $\frac{1204}{3}$ | $0$ |
| $\gamma$ (`2a_fixed`) | Double log (`dlog`, `wy`/`zy`) | $-\frac{172}{3}$ | $\frac{655}{3}$ | $-145$ | $+16$ |
| $\gamma$ (`2a_fixed`) | **Total** | **$\frac{673}{3}$** | **$-\frac{1394}{3}$** | **$\frac{769}{3}$** | **$+16$** |

To check the $(\ln H)^2$ term, write the quadratic logarithmic polynomial as $c_2L_{UH}^2+c_1L_{UH}L_E+c_0L_E^2$. An input with at most one logarithm has no quadratic dependence on $\ln H$, so $c_2+c_1+c_0=0$ in the single-log sector. A double-log input such as $\ln(H^2w^2)\ln(H^2y^2)$ contains $4(\ln H)^2$. Its coefficient sum must therefore be the integral of the $wy$ or $zy$ weights against four times the corresponding log-free spatial master, `master[{l,m,n}, "-"]`. The original report records that `check_lnH2_sum.wl` gave exactly $-544$ for $\alpha$ and $+16$ for $\gamma$ by this method.

### 1.2. Outer-integral diagnostic using the printed v1 entries (`PRINTED`)

The same calculation was also performed with the transcribed v1 entries in Tables 5–7. In Table 7 row 18 it used the reading in which 16 multiplies only the first term. This is an outer-integral diagnostic performed by calculation A. YTW26 reports a one-loop self-energy. By linearity, `2a_printed = 2a_fixed + delta_2a`. The difference contains only no/single-log master integrals.

| Diagram | Projection | $L_{UH}^3$ | $L_{UH}^2$ (exact) | $L_{UH} L_E$ | $L_E^2$ | $L_{UH}^2$ (decimal) |
|---|---|---:|---:|---:|---:|---:|
| `(2b)` (`2b_printed`) | $\alpha$ | $0$ | $103$ | $-94$ | $-9$ | $+103.0000000000$ |
| `(2b)` (`2b_printed`) | $\gamma$ | $0$ | $-\frac{551}{6}$ | $\frac{359}{3}$ | $-\frac{167}{6}$ | $-91.8333333333$ |
| `(2b)` (`2b_printed`) | $h,\; \lambda$ | $0$ | $h = -\frac{1223}{27},\; \lambda = \frac{793}{9}$ | — | — | $-45.2963,\; +88.1111$ |
| `delta_2a` (`printed - fixed`) | $\alpha$ | $0$ | $\frac{943}{3}$ | $-1086$ | $\frac{2315}{3}$ | $+314.3333333333$ |
| `delta_2a` (`printed - fixed`) | $\gamma$ | $0$ | $-\frac{1715}{16}$ | $433$ | $-\frac{5213}{16}$ | $-107.1875000000$ |
| `(2a)` (`2a_printed`) | $\alpha$ | $0$ | $-\frac{785}{3}$ | $-414$ | $\frac{395}{3}$ | $-261.6666666667$ |
| `(2a)` (`2a_printed`) | $\gamma$ | $0$ | $\frac{5623}{48}$ | $-\frac{95}{3}$ | $-\frac{3335}{48}$ | $+117.1458333333$ |
| `(2a)` (`2a_printed`) | $h = \frac{\alpha+10\gamma}{18}$ | $0$ | $\frac{21835}{432}$ | — | — | $+50.5439814815$ |
| `(2a)` (`2a_printed`) | $\lambda = -\frac{\alpha+4\gamma}{3}$ | $0$ | $-\frac{2483}{36}$ | — | — | $-68.9722222222$ |

With printed Table 5, the ratios to the two ghost calibration targets are $\alpha/\alpha_{\rm target}=103/234$ and $\gamma/\gamma_{\rm target}=551/800$. No overall multiplier can bring both projections into agreement. This is a second indication of the Table 5 discrepancies found by the direct Euler–Lagrange ghost-loop check in Sec. 3.

## 2. Normalization and (2b) calibration

### 2.1. Derivation of the overall factor

The normalization in `step3_build_integrands.py` and `step3_eval_diagram.wl` connects the external loop to the inner self-energy in the units of BR Eq. (3.50).

1. The factor $+i$ in the amplitude and $+i$ at the outer cubic vertex give $-1$.
2. The symmetry factor $1/2$ cancels the factor 2 from exchanging $x'$ and $x''$ and integrating over the ordered region $u\leq u'\leq u''$.
3. The measured field supplies an external $\kappa$. The cubic vertex $E_k$ contributes $\kappa/H^2$ after extracting its time dependence from $\Omega^2=(Hu)^{-2}$. Each of the two outer $N/L$ propagators supplies $H^2/(8\pi^2)$, and the tabulated one-loop self-energy supplies $\kappa^2/\pi^4$. Their product is

   $$
   \kappa\,\frac{\kappa}{H^2}
   \left(\frac{H^2}{8\pi^2}\right)^2
   \frac{\kappa^2}{\pi^4}
   =\frac{\kappa^4H^2}{2^6\pi^8}.
   $$

   The factor list in the original report left the external $\kappa$ implicit. It is shown here to make the reported fourth power explicit.

4. Dividing by $\kappa^4H^2/(2^7\pi^4)$ gives $2/\pi^4$. With the sign from step 1 and the Schwinger–Keldysh sum over branches, the expression is

   $$
   -\frac{4}{\pi^4}\operatorname{Re}\!\left[T(++)-T(+-)\right].
   $$

Thus the normalization derived from the diagram is $C_{\rm derived}=1$.

### 2.2. Comparison with the calibrated ghost loop (`2b_fixed`)

| Projection | `[BR]` (3.50) target (including $\delta$ terms) | `2b_fixed` ($C=1$) | Ratio ($C_{\text{fitted}}$) | Difference |
|---|---:|---:|---:|---:|
| $\alpha\;(L_{UH}^2)$ | $234$ | $234$ | **$1$ (exact)** | **$0$** |
| $\gamma\;(L_{UH}^2)$ | $-\frac{400}{3}$ | $-\frac{400}{3}$ | **$1$ (exact)** | **$0$** |

Both projections give $C_{\rm fitted}=C_{\rm derived}=1$. Calculation A then used the same factor in (2a), with no parameter adjustment.

## 3. Step 1. Transcription and checks of YTW26 Tables 1, 5, 6 and 7

The original transcription used the archived PDF `sources/2611.02120v1-2.pdf`. The table operators are in `ytw_tables.py`. The component tests in `step1_final_verify.py` use three generic separated pairs with $(a,a')=(3,5),(2,7),(11,4)$. [YTW26 v1](https://arxiv.org/pdf/2611.02120v1) · [Component-test output](../../checks/antigravity-suite-output.txt)

- **1A. Reflection.** Apply YTW26 Eqs. (38)–(39) to the seven self-reflected rows $i\in\{1,2,9,12,13,18,21\}$.
- **1B. Comparison with BR-SE Tables 4a and 4b.** Compare the constant and logarithmic parts of all 256 tensor components at $x\ne x'$ with the targets in `code/A3/printed_targets.wl`.
- **1C. Direct ghost loop.** Derive the $D=4$ ghost loop from the Euler–Lagrange vertex and propagator in YTW26 Eqs. (11) and (13). Compare all 256 components with Table 5 and check that its logarithmic part vanishes at separated points.
- **1D. Two-leg Ward identity.** Apply YTW26 Eq. (86) to all 16 components of the total in-out self-energy at separated points. Tables 6 and 7 already include the ghost contribution.

### 3.1. Component-test results

The ordered pairs below count differences in the constant and logarithmic parts respectively. For the Ward test the count is the number of nonzero components.

| Input | 1A. Reflection | 1B. BR-SE comparison | 1C. Euler–Lagrange ghost | 1D. Ward Eq. (86) |
|---|---|---|---|---|
| `PRINTED`, 16 on the first term | Pass, 7/7 | Fail, 256/256 and 49/256 | Fail, 232/256 and 0/256 | Fail, 16/16 and 16/16 |
| `FIXED`, candidate below | Pass, 7/7 | Pass, 0/256 and 0/256 at all three pairs | Pass, 0/256 and 0/256 at all three pairs | Pass, 0/16 and 0/16 at all three pairs |

### 3.2. Eight groups of proposed changes to v1

The original report called these eight groups of replacements verified misprints. In the package, they specify **candidate A**. The ghost-loop reconstruction uses the direct Euler–Lagrange calculation, its flat-space limit and the relative factor $-2$ for the leading derivatives in the double- and single-log columns. For the total kernel, A used both agreement with BR-SE Tables 4a and 4b and the two-leg Ward check as justification. The comparisons constrain the separated tensor. Different differential expressions can give the same tensor there. In particular, the flat-space tests isolate the factor of five in the double-log entry of row 21, while the single-log change in that row acts only at coincidence. [Archival qualifications](../../ERRATA.md)

**Table 5, ghost self-energy**

1. **Row 1, double logarithm.** Replace $-\partial^8$ by $-7\partial^8$ and $-12(aa')^2H^4\partial^4$ by $+12(aa')^2H^4\partial^4$. The report also uses the flat-space ghost loop and the leading-derivative ratio to the single-log entry $+\tfrac78\partial^8$.
2. **Row 7, double logarithm.** Replace $+12a'^2H^2\partial^4$ by $+6a'^2H^2\partial^4$.
3. **Row 11, double logarithm.** Replace $+(a+a')H\partial^6$ by $-(a+a')H\partial^6$, as required by the relative sign and factor $-2$ with the single-log column. Replace $+2aa'(a-a')H^3\partial^4$ by $+6aa'(a-3a')H^3\partial^4$.
4. **Row 12, single logarithm.** Change the denominator from $2^{10}\cdot3\cdot\pi^4$ to $2^9\cdot3\cdot\pi^4$. The report cites the same denominator in the other 13 printed rows of the single-log column and its leading-derivative relation to the double-log column.

The single-log entry in row 9 omits the sign between the $\partial^4$ and $\partial^6$ terms. The transcription uses a plus sign. Both terms vanish at separated points.

**Tables 6 and 7, total graviton and ghost self-energy**

With the changes below, the constant-sector disagreements with BR-SE fall from 256/256 to zero, and the Ward residual falls from 16/16 to zero in each logarithmic sector at the three tested pairs.

5. **Row 21, both logarithms.** In Table 6, change the denominator $2^{10}\pi^4$ to $2^{10}\cdot5\pi^4$. In Table 7, change $2^9\pi^4$ to $2^9\cdot5\pi^4$.
6. **Row 19, Table 7, single logarithm.** The printed entry has the unmatched delimiters `[19a+6a')`. Replace $-6aa'(\partial_0+aH)\partial^2$ by $-6aa'(-2\partial_0+aH+3a'H)\partial^2$.
7. **Row 18, Table 6, double logarithm.** In the first affected term replace $-(16a^2+3aa'+16a'^2)H^2\partial^4$ by $-(16a^2+57aa'+16a'^2)H^2\partial^4$. In the second, replace $-(aa')^2H^4[28\partial^2+52\partial_0^2-48(a-a')H\partial_0]$ by $-(aa')^2H^4[60\partial^2+24\partial_0^2-24(a-a')H\partial_0]$.
8. **Row 18, Table 7, single logarithm.** Replace $+31aa'(a-a')H^3\partial_0\partial^2$ by $+17aa'(a-a')H^3\partial_0\partial^2$. For the remaining change, replace

   $$
   -aa'H^2\left[(42a^2-73aa'+42a'^2)H^2\partial^2
   +52aa'H^2\partial_0^2-48aa'(a-a')H^3\partial_0\right]
   $$

   by

   $$
   -aa'H^2\left[(-42a^2+37aa'-42a'^2)H^2\partial^2
   +26aa'H^2\partial_0^2-72aa'(a-a')H^3\partial_0\right].
   $$

## 4. Scope, software, methods and status of the checks

### 4.1. Shared routines and code written for calculation A

The integration uses the common project routines `code/lib/Core.wl`, `code/lib/Spatial.wl`, `code/lib/TimeIntegrals.wl` and `code/lib/Assemble333.wl`. Step 1 alone uses `code/A3/printed_targets.wl` as comparison data.

- `ytw_tables.py` transcribes the YTW26 tables. `step1_final_verify.py` implements the four checks in Sec. 3.
- `step2_props_and_outer.py` checks the $D=4$ propagators, derives the outer cubic vertex from BR Eq. (2.4) and compares it with Eq. (3.6) on five random tensor samples. It constructs the outer-loop tensor `O_out` and checks that no block contains two undifferentiated logarithmic propagator factors $L(w)L(z)$.
- `step3_build_integrands.py`, `step4_build_2a_integrands.py` and `step4_build_delta_2a.py` contract the 21 BR-SE basis tensors with the outer loop. They use the full regulated derivatives, check $O(3)$ invariance and generate the `++` and `+-` integrands.
- `step4_rebuild_masterWY_clean.wl` constructs the 14 double-log spatial integrals $\mathrm{masterWY}[\{l,m,n\}]$ in a form holomorphic for $\mathrm{Re}\,M_w,\mathrm{Re}\,M_y,\mathrm{Re}\,M_z>0$. The mass-dependent transcendental functions are $\operatorname{Li}_2[(M_y-M_w-M_z)/(2M_y)]$, $\ln M_y$ and $\ln(M_w+M_y+M_z)$. This form avoids spurious branch cuts at $M_y=M_w+M_z$ and $\beta=2\alpha$. The original report records that all 14 masters were real in both regimes $M_y<M_w+M_z$ and $M_y>M_w+M_z$, and agreed with one-dimensional numerical quadrature to about $10^{-25}$–$10^{-27}$.
- `step4_eval_2a_single.wl` evaluates the zero- and single-log sector. `step4_eval_2a_dlog.wl` handles both the one-variable and two-variable terms in the double-log sector. The latter include $\ln\beta\,\ln(\alpha+\beta)$, for which the report compares an analytic integral with high-precision `NIntegrate`.
- `test_polylog_contrib.wl`, `check_lnH2_sum.wl`, `step5_independent_numcheck.wl` and `step5_direct_2d_nint.wl` carry out additional numerical checks and the $(\ln H)^2$ sum-rule test.

### 4.2. What the calculation report records for each step

The original report marks the first nine entries as completed. Its numerical spot-check precisions below are reported historical results. The package supplies the four diagnostic drivers in Sec. 4.1 and records the component suite and channel assembly separately. [Component suite](../../checks/antigravity-suite-output.txt) · [Channel assembly](../../checks/antigravity-assembly-output.txt) · [Scope of the numerical runs](../README.md#numerical-coverage)

| Step | Status in the original report | Evidence or qualification |
|---|---|---|
| YTW26 Tables 5–7 and the eight groups of changes | Computed and checked | The seven self-reflections pass. The candidate produces 0/256 BR-SE differences, 0/256 ghost differences and 0/16 Ward residuals in each log sector at the three pairs. The interpretation of the eight changes is given in Sec. 3.2. |
| $D=4$ propagators and BR Eq. (2.4) outer vertex | Derived and computed | Zero differences among 256 graviton and 16 ghost components. Eqs. (2.4) and (3.6) agree on 5/5 sampled tensors. There are zero undifferentiated $L(w)L(z)$ blocks. |
| Outer loop contracted with $T_1,\ldots,T_{21}$ | Computed | $O(3)$ invariance holds in every channel. The candidate (2b) integral calibrates with $C=1$. |
| Candidate and printed (2b) | Computed | The candidate gives $\alpha=234$ and $\gamma=-400/3$, with zero difference from the targets and $C_{\rm derived}=C_{\rm fitted}=1$. |
| Fourteen double-log spatial masters, `masterWY_cache.wl` | Derived and checked numerically | The report gives 14/14 holomorphic forms, mass-derivative checks with respect to $M_w^2$ and a one-dimensional quadrature across $M_y=M_w+M_z$ agreeing to about $10^{-25}$. The rebuild driver generates this cache. |
| High-$m$ spatial masters, $m\leq6$ | Checked numerically | `step5_independent_numcheck.wl` compares selected masters with Fourier–Bessel quadrature. The reported discrepancies range from $10^{-17}$ to $10^{-25}$. |
| Contribution of `PolyLog[2, (My-Mw-Mz)/(2 My)]` to the quadratic logarithms | Examined analytically and numerically | `test_polylog_contrib.wl` and the additional checks find only $O(u^{-4}L^0)$ for $k=0$ and at most $O(u^{-3}L^1)$ for $k=1$, with linear terms $-48L_{UH}$ and $+16L_{UH}$. The coefficients of $L_{UH}^2$, $L_{UH}L_E$ and $L_E^2$ vanish. |
| Two-variable $\ln\beta\,\ln(\alpha+\beta)$ in the `++` double-log sector | Derived and checked numerically | For all four channels the report gives an analytic-versus-quadrature difference below $10^{-25}$ in `step4_eval_2a_dlog.wl`. |
| (2a) single-log, double-log and `delta_2a` channels | Computed and checked | The assembly reports cancellation of $u^{-5}$ through $u^{-7}$, of residual $\ln\Lambda$ dependence in the tested coefficients, and of $L_{UH}^3$. The $(\ln H)^2$ sums are $-544$ and $+16$. Representative raw two-dimensional checks gave discrepancies of order $3\times10^{-4}$ to $10^{-3}$. |
| Local YTW26 tables and $\ln(2\mu a/H)$ | Scope assumption | The calculation excludes terms supported at $x'=x''$ on the assumption that they do not change $L_{UH}^2$ in this comparison. The separated-point tests cannot determine that extension. |

### 4.3. Additional checks

- For the omitted $f(r)$ term of the `{1,1,1,"y"}` master and the `PolyLog[2, -al/be]` contribution, the report finds zero coefficients of $L_{UH}^2$, $L_{UH}L_E$ and $L_E^2$ by analytic examination, supported by two-dimensional quadrature.
- For a polynomial shift in the region where both integration variables are hard, the report finds `(wt*poly)(++) - (wt*poly)(+-)` identically zero at $\epsilon=0$ in all four channels and finds no denominator pole.
- The separate log-free calculation of the $(\ln H)^2$ coefficient gives $\alpha\to-544$ and $\gamma\to+16$, in agreement with Sec. 1.1.
