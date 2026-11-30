# Implementation B — Diagrams (2b) and (2a) from the YTW26 self-energy

This report records the calculation in `decisive/B/`. The numbers are coefficients of $u^{-4}$, in units of $\kappa^4 H^2/(2^7\pi^4)$ as in [BR] Eq. (3.50). Here $\mathrm{LUH}=\ln(Hu)$ and $\mathrm{LE}=\ln(H\epsilon)$. [BR] denotes the 1996 backreaction paper, [BR-SE] its companion self-energy paper, and YTW26 the 2026 self-energy preprint.

The calculation was assigned to fresh coding agents without an explicit target value for (2a). The coordinator who designed the comparison knew the targets. The reported values came directly from the calculation scripts, without selection or adjustment by the coordinator. Section 6 describes a limitation of the blinding.

## 1. Results

| Diagram and kernel | α, in the order LUH² / LUH·LE / LE² | γ, in the order LUH² / LUH·LE / LE² |
|---|---|---|
| **(2b)** (`Kghost_corrected`) | **234** / −460 / 226 | **−400/3** / 668/3 / −268/3 |
| **(2a)** (`Kgrav_corrected`) | **−576** / 672 / −640 | **673/3** / −1394/3 / 769/3 |

- For (2a) alone, the LUH² coefficients give $h=(\alpha+10\gamma)/18=\mathbf{2501/27}$ and $\lambda=-(\alpha+4\gamma)/3=\mathbf{-964/9}$.
- The LUH² coefficients reduce symbolically to exact rational numbers. The Euler–Mascheroni constant, $\ln 2$, and the digamma terms $\psi(n+\tfrac12)$ cancel in both Wolfram and SymPy (`diag2a/exact_check.py`). The LUH·LE and LE² entries obtained from constants evaluated to at least 40 digits agree with the stated rational numbers to within 1e-25.
- The comparison uses only LUH². The LUH·LE and LE² coefficients depend on local terms, and the calculation omits the local YTW26 tables.

## 2. Calibration with diagram (2b)

- Fitting the single overall constant to α gives 1. Fitting it to γ also gives 1. The first-principles normalization in `outer/CONVENTIONS.md`, Sec. 7, gives the same value. The difference from either calibration target is zero.
- For each projection α or γ, the prefactor and derivative give $u^4(2^5\pi^4)^{-1}(\partial_u)^k\,2\operatorname{Re}[T(++)-T(+-)]$. The integrand is $I_k=-(2^6\pi^4/\kappa^2)u_1^2u_2^2\,\widehat O_k\cdot K$.
- With printed Table 5, (2b) gives $(103,-551/6)$. A single normalization cannot match both targets (Sec. 4).
- For (2a) the same code uses the same prefactor and overall constant. Only the inner kernel changes.
- For (2b) the separate contributions are $\alpha_0=96,\ \alpha_1=138,\ \gamma_0=-383/6,\ \gamma_1=-139/2$. For (2a) they are $\alpha_0=-78,\ \alpha_1=-498,\ \gamma_0=443/6,\ \gamma_1=301/2$.

## 3. Organization and checks

**Inner kernel.** Two independent transcriptions covered YTW26 Tables 1, 5, 6 and 7. The two records agreed in all 56 printed coefficient cells of Tables 5–7. The original transcription check also recorded agreement with the PDF text layer. The graviton-loop contribution is the total from Tables 6–7 minus the ghost contribution from Table 5 (`reconcile/`).

**Outer loop.** The cubic vertex at $x$ was obtained from YTW26 Eq. (79), with the fourth term discussed in Sec. 4. The outer lines were obtained from the YTW26 propagator. An explicit calculation at $D=4$ reproduced the normal and logarithmic parts of [BR] Eqs. (2.14)–(2.15). The outer calculation used its own tensor code and respected the restrictions on shared libraries. For $k=0,1$, the result reproduced the $x'\leftrightarrow x''$ symmetrization of the outer-loop coefficient in [BR] Eq. (3.22) exactly. It also reproduced the worked example from [BR] Eq. (3.44) to Eq. (3.49), including the $\ln^3$ coefficient $1/16$ and the $\ln^2$ coefficient $7/32+(3/16)\ln 2$ (`outer/`).

**Placement of derivatives.** All inner derivatives act within the self-energy. The outer propagators are undifferentiated at $x'$ and $x''$. This decomposition differs from the earlier calculation and produces terms proportional to `Log[H²W2]·Log[H²Y2]` and its reflection. The integrands contain 120–306 such terms per kernel key.

**Integration.**

- The single-log terms were integrated with the shared `Spatial.wl` and `TimeIntegrals.wl` routines and a separate driver, `diag2b/run_time.wl`, using the fast mode of `twolog/TimeIntegrals2.wl`.
- The two-log terms required 14 types of spatial master integral (`twolog/TwoLogMasters.wl`) and a time integrator for products of logarithms (`twolog/TwoLogTime.wl`).
- The spatial checks included the mass-derivative recursion at 75 digits and reproduced all eight single-log masters in the library. Relative differences from direct six-dimensional numerical integration ranged from 2e-15 to 3e-8.
- For four UV-finite types, direct two-dimensional integration and the time integrator differed by $O(u)$. For three UV-sensitive types, a second-difference check in $\ln\epsilon$ gave differences from 3e-6 to 7e-4.

**Independent numerical checks.**

- For the two-log contribution, separate cubature and time quadrature gave $\alpha=-194.666666678\pm 8\times10^{-6}$ and $\gamma=-57.333333383\pm 3\times10^{-6}$ (`twolog_num/`). This calculation used no analytic two-log masters. The differences from $-584/3$ and $-172/3$ were 1.1e-8 and 4.9e-8, respectively. The results also agreed by key and type.
- At the time of this report, high-precision outer quadrature (130–200 decimal digits) checked the single-log library time integral on 12 types to relative accuracy of 1e-10 or better (`numcheck/`). The reported coverage, measured by the sum of the absolute type contributions to LUH², was 46% for α and 31% for γ. The estimated error from the checked types was below 1e-9. The same integrator was tested on 12 distinct structures. The unchecked types had no separate numerical bound.
- For single-log terms of degree at least 2, the fast and full library evaluations agreed exactly. The comparison covered 23 chunks at $k=1$ and another 24 chunks examined at $k=0$.

**Structure of the answer.** In each contribution, $\ln\Lambda$ cancels, cubic and quartic logarithms vanish, only the power $u^{-4}$ survives, and the imaginary part is zero. The Schwinger–Keldysh conjugation relations were also checked directly for α at $k=1$, giving $T(--)=T(++)^*$ and $T(-+)=T(+-)^*$.

**Dependence on the extension.** A second extension of the separated-point self-energy (`Kgrav_correctedX`) gave a different integrand with different term counts. It reproduced every coefficient and each of its constituent parts. A separate calculation found that the constant $-2\ln 2$ in the inner logarithm does not enter the leading coefficients.

**Factor of $\mathrm{LUH}-\mathrm{LE}$.** Every part of (2b) and of the single-log sector of (2a) has this factor. For the full (2a), the sum of the coefficients of LUH², LUH·LE and LE² is −544 for α and 16 for γ. The nonzero sums arise entirely from two-log terms of type `{y,z}`, whose integrals were checked by two independent methods. Because this decomposition omits local terms, the calculation did not impose the factor as a consistency condition. It assumed that the omitted local terms leave the LUH² coefficient unchanged.

## 4. Checks of the YTW26 transcription and discrepancies in print

- **Tables 6–7, total nonlocal contribution.** The printed result differs from [BR-SE] Tables 4a and 4b in all 21 of 21 separated-point structures. It fails the two-leg YTW26 Ward identity (86) in all 32 of 32 components tested. The [BR-SE] result satisfies the identity. The original report identified a missing factor of 5 in the denominator in row 21, giving $7\partial^4/(2^{10}\cdot5\cdot\pi^4)$, and attributed that factor to the flat-space Ward identity alone. The fit reported a minimal set of 21 monomial changes that removed the remaining differences. The resulting total agrees with [BR-SE] at separated points and satisfies the Ward test. The representation is nonunique. The report did not identify each of those monomial changes as an individual printing error.
- **Table 5, ghost contribution.** The printed result differs from a direct four-dimensional ghost loop in seven structures, numbered 1, 2, 7, 8, 10, 11 and 12. A ten-monomial correction gives exact agreement. The single-log entry of row 1 contains $H^3$ twice. The single-log entry of row 9 has no operator between two consecutive factors. This ambiguity has no effect at separated points.
- **Table 7, row 18.** A square bracket is unmatched. Both plausible readings fail the independent checks, which leave the intended grouping unresolved.
- **Equation (79).** The printed fourth term is $\widetilde g^{\alpha\gamma}\widetilde g^{\delta(\mu}\delta^{\nu)}_0 h_{\gamma\delta,\alpha}$. The calculation uses $\widetilde g^{\alpha(\mu}\delta^{\nu)}_0\widetilde g^{\gamma\delta}h_{\gamma\delta,\alpha}$. The evidence consists of the cubic Euler–Lagrange variation of [BR] Eq. (2.4), the order-$\kappa^1$ expansion of the Einstein–Hilbert action, and the test against [BR] Eq. (3.22).
- **Other entries.** The report reads the coefficient in Eq. (66) as $-1/2$ in place of $-i/2$. The $D_{13}$ single-log coefficient in Eq. (77) is dimensionally inconsistent. The report gives $-4$ for the coefficient in the second identity in Eq. (35) and reads the metric in Eq. (84) as $\eta_{\alpha\beta}$ in place of $\eta_{\mu\nu}$.
- The printed tables fail the (2b) calibration, whereas the corrected kernel reproduces it exactly. Implementation B did not integrate (2a) with the printed tables (Sec. 5).

## 5. Scope, assumptions and limits

- The corrected inner graviton kernel equals the [BR-SE] total minus the directly calculated ghost loop at separated points **by construction**. Its agreement therefore supplies no independent check of the YTW26 inner graviton kernel. This calculation independently tested the outer loop and vertex derived from YTW26 Eq. (79), the placement of derivatives inside the self-energy, the Schwinger–Keldysh bookkeeping and the outer integration, including the new two-log masters.
- Time constraints left the two printed (2a) kernels, `Kgrav_printed` and its `_r18bracket` variant, and the `Kgrav_correctedB` extension without integrated results. Given the Ward failure of the printed Tables 6–7, the original report questioned the interpretation of any coefficient obtained from those tables.
- The calculation dropped the equal-time contact terms of the inner $T^*$ product. It omitted the YTW26 local tables and Eqs. (103)–(104), dropped the factor $1/4$ inside the outer-line logarithm, and omitted the bounded $f(r)$ part of the `{1,1,1,y}` master, which contributes $u^{-4}$ times a constant. Contributions from the initial surface $u'=1/H$ were untested.
- At this stage the single-log numerical check covered 46% of the absolute type weight for α and 31% for γ. Additional types were still being evaluated in `numcheck/`. The later [addendum](ADDENDUM.md) records their results.
- A search of the code found that it used only the shared libraries `code/lib/Core.wl`, `Spatial.wl`, `TimeIntegrals.wl` and `Assemble333.wl`. The file `code/A3/printed_targets.wl` was read solely for the comparison with [BR-SE].

## 6. Blinding

The code review found no use of the excluded files and no references to the withheld sections of the project ledger. The outer-loop work did, however, use a full-text extraction of [BR], which contained the withheld Eqs. (3.50), (3.51) and (5.1)–(5.3). A reviewer reported inadvertently seeing part of Eq. (3.51b). The original report judged that this exposure had not affected the coefficients, citing the absence of any adjustment to (2a) and the exact rational reduction. It documented the exposure as a limitation of the blinding.

## 7. Files in the original calculation

| Directory | Contents |
|---|---|
| `transcribe_1/`, `transcribe_2/` | Independent transcriptions |
| `ghost_direct/` | Direct ghost loop and the pointwise [BR-SE] total |
| `outer/` | Outer tensor, `CONVENTIONS.md` and `runner333.wl` |
| `reconcile/` | Assembly, consistency checks and `K_inner_BR.wl` |
| `diag2b/` | Diagram (2b), integrand construction, integration driver and `HOWTO_2a.md` |
| `twolog/` | Two-log masters, time integrator, (2a) runs and `logs/assemble_final.log` |
| `twolog_num/` | Independent numerical evaluation of the two-log sector |
| `diag2a/` | Reconciliation, `reconcile_results.m` and `exact_check.py` |
| `numcheck/` | Numerical check of the single-log sector and `REPORT.md` |
| `review/` | Adversarial review of the calculation |
