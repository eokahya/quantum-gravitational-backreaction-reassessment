# Claude calculation records

These records come from implementation B, prepared with Claude Code in the two-loop research project. The numerical claims below come from its scripts and outputs. The archived [result](RESULT.md), [dated addendum](ADDENDUM.md), and [outer-loop conventions](outer/CONVENTIONS.md) retain the terminology used in that calculation. The two hash inventories are [here](provenance.tsv) and [at the repository root](../checks/source-sha256.tsv).

## Reproduce the stored results

Run these commands from the repository root with Python, SymPy and mpmath. The first command checks the exact special-function reduction. The second independently contracts the ghost vertices at one rational separated pair and compares all 100 symmetric-index-pair combinations with the stored Mathematica tensor. The remaining three reassemble the archived numerical data.

```sh
python -B claude/diag2a/exact_check.py
python -B claude/ghost_direct/ghost_numeric_check.py claude/ghost_direct/ghost_pointwise_coeffs.txt
python -B claude/twolog_num/final3.py /dev/null
python -B checks/coverage.py
python -B checks/coverage_strict.py
```

On macOS and Linux, `/dev/null` sends the regenerated JSON to a sink while the fitter prints the answers. To keep a fresh JSON report, pass a new filename as the output argument. The original script’s default output path is the archived `numeric_multilog.json`.

## How the coefficient is assembled

The B calculation uses the corrected separated-point total constrained to the 1996 self-energy tables. It computes the ghost loop in four dimensions and subtracts it to obtain the graviton kernel. The outer cubic vertex and tensor contraction were implemented separately. The integrals use shared single-log routines and new two-log masters. The overall factor inferred from each projection of the (2b) calibration is one. For (2a), the implementation uses that same factor and changes the inner kernel. The party that designed the comparison knew the published target. The calculation received no explicit (2a) target according to the result record, but the working material contained the full TW paper, including Eq. (3.51b).

Each entry below is the coefficient of the late-time logarithm squared, in TW Eq. (3.50) units, for the corrected (2a) kernel. “Single-log” and “two-log” count the logarithms in the input integrand. Both sectors contribute to the squared logarithm after integration.

| Input sector | α | γ |
|---|---:|---:|
| Single-log sector (including log-free terms) | −1144/3 | 845/3 |
| Two-log sector | −584/3 | −172/3 |
| Sum | −576 | 673/3 |

The sum gives a diagram contribution of `h = 2501/27` and `λ = −964/9`. Applied to the corrected ghost kernel, the same assembly returns (234, −400/3) for (2b). B integrated two separated-point-equivalent corrected representations of (2a). The numerical result for the printed (2a) kernel was obtained by [the A calculation](../antigravity/).

## What the numerical refit checks

`twolog_num/final3.py` fits the saved double-log Schwinger–Keldysh combination of the ordered time integrals, sampled at 11 times from `Hu = 10⁻⁶` to `10⁻¹¹`. The central values use the eight tables in `results_hp/`. The other included samples and four reference polynomials enter the original resolution, proxy and quadrature-variation checks. Reassembly returns α = −194.666666677749 with an estimated numerical uncertainty of 7.59 × 10⁻⁶ and γ = −57.3333333828175 with an estimated uncertainty of 2.71 × 10⁻⁶. The differences from the two exact values are 1.11 × 10⁻⁸ and 4.95 × 10⁻⁸. The uncertainty estimate includes model spread, jackknife fits, proxy deviations and numerical diagnostics.

The quadrature used a finite-part prescription at the coincident edge and corner and custom time integration. The spatial calculation reused single-log masters and soft constants. A separate direct spatial cubature checked nine types at each of two ratios, with worst relative deviation 6.15 × 10⁻¹⁵. The packaged command repeats the fits from the integrated samples. The upstream evaluation of those samples, the symbolic integrals over the full set of times, and the direct cubature are documented historical runs. For the archived computation and its assumptions see [the B result](RESULT.md) and [the numerical output](twolog_num/numeric_multilog.json).

## Single-log coverage

The dated addendum identifies the types accepted by its archived `summary2.py` implementation. Its docstring also describes a two-fit-basis condition. The strict check explicitly applies that condition to each retained cutoff fit and requires both contour branches to pass. The α type `k1_c9_1_3_0_z` has only one accepted basis at each of the four stored cutoffs in both branches. This explains the difference between the two selections.

| Selection | α types | α absolute weight | α percentage | γ types | γ absolute weight | γ percentage |
|---|---:|---:|---:|---:|---:|---:|
| Dated addendum | 11 | 17499.67102 | 55.79% | 6 | 11276.31346 | 50.54% |
| Require two accepted fit bases | 10 | 12856.95776 | 40.99% | 6 | 11276.31346 | 50.54% |

The percentages use lower bounds of 31367 and 22311 for the total absolute weights. Larger denominators reduce the fractions. The summed conditional uncertainties for checked types are 1.62 × 10⁻¹² (α) and 3.55 × 10⁻¹¹ (γ), assuming no cancellation across coefficient differences. No numerical bound was established for the omitted types. In particular, the (++) fits of `alpha_k1_c5_0_5_1_w` and `gamma_k1_c13_1_5_0_z` gave relative differences of order one with uninformative propagated bounds. See the [single-log report](numcheck/REPORT.md) and the [dated addendum](ADDENDUM.md).

The Wolfram source excerpts include [the spatial masters](twolog/TwoLogMasters.wl), [the time integrator](twolog/TwoLogTime.wl), and [its asymptotic integration extension](twolog/TimeIntegrals2.wl), which loads the bundled common library by a relative path. The full research tree also used additional contraction drivers and large intermediate tensors. The commands above enter at the exact-expression, independent ghost-contraction and archived-fit stages. The reported late-time coefficients assume the specified external state and cutoff prescription. The finite-part calculation omits local contact terms and leaves initial-surface contributions untested.

## Printed-table comparison

B contains two separately recorded transcriptions of the rendered v1 pages. The JSON excerpts retain the source cells, denominators, alternate readings and transcription notes for Tables 5–7, along with Table 1 for reference. The table coefficients were transcribed from B. Yeşilyurt, N. C. Tsamis and R. P. Woodard, *Dimensionally Regulated Graviton Self-Energy from Gravitons on de Sitter*, v1. The transcriptions convert printed mathematics to symbolic expressions. [Source preprint](https://arxiv.org/abs/2611.02120v1), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), [first transcription](transcriptions/tables_1.json), [second transcription](transcriptions/tables_2.json).

From the repository root run `python -B checks/compare_transcriptions.py`. It strips the common factor π⁻⁴, compares the two B inputs at symbolic H, then compares them to A in A’s units (H = 1). Equality is coefficient by coefficient over the rationals. Each count includes a monomial once in every cell in which it occurs. [Comparison script](../checks/compare_transcriptions.py), [expected output](../checks/transcriptions-output.txt).

| Inputs and reading | Matching printed cells | Expanded monomials in the matching convention |
|---|---:|---:|
| B1 and B2, literal primary entries at symbolic H | 56/56 | 509 |
| A, B1 and B2 at H = 1, with the plus reading of Table 5 single-log row 9 | 56/56 | 508 |
| Standalone Ward verifier and B1/B2, Tables 6–7, for each reading of Table 7 row 18 | 28/28 | 347 per reading |

A’s primary entries agree with the literal B entries in 55 of 56 cells. The remaining cell, Table 5 single-log row 9, omits a binary operator between consecutive factors. B1 and B2 retain the juxtaposition as a product in their primary expressions. A inserts a plus. Both B records give the same plus alternative. B1 also provides a minus alternative. All three readings contain at least two powers of the d’Alembertian, which annihilate the single logarithm away from coincidence in four dimensions. Table 5 single-log row 1 contains a repeated factor of H³ in the print. Only the B records retain symbolic H, so A’s data cannot distinguish that reading from removing the duplicate. These two ghost-table ambiguities do not enter the total used for the Ward test.

Both B records parse the unmatched closing bracket in Table 7 row 18 in two ways. In the first, 16 multiplies only the first term. In the second, it also multiplies the term with coefficient 31. The standalone verifier records both as inputs. Their difference is printed by the comparison script. At row 19, the readings treat the mismatched closing parenthesis as closing the first sum. Other recorded conventions include addition across unsigned continuation lines and a harmless unclosed outer bracket in Table 5 double-log row 9. The comparison covers the 14 printed rows in each of four coefficient columns. Reflection, tensor differentiation and the Ward contraction are separate calculations. The standalone verifier belongs to the A calculation. The B records document two source transcriptions, with an original statement about comparison to the PDF text layer. This command compares their algebra and does not reread the PDF. [Original B Ward output](reconcile/ward_out.txt).

## Archived evidence and changes to source files

The following headline checks run with Python from the included data: the printed-table comparison above, the exact [Ward counterexample](../antigravity/ward/verify_ward_ytw26_v1.py), the [comparison of corrected kernels](../checks/compare_kernels.py), and the [direct coefficient chain](../direct/recompute.py). The direct cubature over nine types and two ratios is documented by its [original output](twolog_num/checks/direct_psi_n20.log). It gives a maximum relative deviation of 6.15 × 10⁻¹⁵. The packaged refit starts from saved time samples. Recomputing those samples by quadrature or running the complete Wolfram outer integration requires additional original drivers and intermediate expressions.

`outer/outer_tensor.wl` includes an optional `otLoadCache[]` for `claude/outer/outer_functions.mx`. The MX file is absent. Its loader checks file existence and the source defines tensor components on demand. The numerical and symbolic Python commands above use the packaged text and JSON inputs.

`numcheck/compare_contrib.py` and `numcheck/final/summary2.py` now resolve their data and imports relative to their script locations. In `outer/outer_tensor.wl`, the optional MX lookup is relative to the repository root. In `twolog/TwoLogMasters.wl` and `twolog/TimeIntegrals2.wl`, the paths to the shared Wolfram libraries are relative to the package files. All five adaptations affect paths. The two transcription files are selected JSON excerpts from their complete records. The cell objects for all 56 printed entries are preserved without changes. [Supplementary hash inventory](provenance.tsv), [main hash inventory](../checks/source-sha256.tsv).

The [result](RESULT.md), [single-log report](numcheck/REPORT.md) and [addendum](ADDENDUM.md) are English translations of the dated research records. Their terminology and interim assessments reflect the stage at which each record was written. The first two show interim coverage estimates of 46% and 31%. The selection and uncertainties in the table above supersede those estimates. The earlier use of “misprint” for a proposed kernel edit describes the original interpretation. The revised manuscript identifies changes to the printed expressions as tests of equality at separated points and documents the freedom in their differential representation.
