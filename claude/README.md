# Claude calculation records

The source for this directory is `decisive/B/` in the local two-loop research tree. The project’s Claude Code thread **Graviton_Loop**, under **Loop_Calculations**, was inspected on the Mac for provenance. The numerical claims below come from the calculation files. The archived [result](RESULT.md), [dated addendum](ADDENDUM.md), and [outer-loop conventions](outer/CONVENTIONS.md) retain the terminology used in that calculation. The two hash inventories are [here](provenance.tsv) and [at the repository root](../checks/source-sha256.tsv).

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

The B calculation uses the corrected separated-point total constrained to the 1996 self-energy tables. It computes the ghost loop in four dimensions and subtracts it to obtain the graviton kernel. The outer cubic vertex and tensor contraction were implemented separately. The integrals use shared single-log routines and new two-log masters. The overall factor inferred from each projection of the (2b) calibration is one. For (2a), the implementation uses that same factor and changes the inner kernel. The coordinator knew the comparison values. The workers received no explicit (2a) target according to the result record. A reviewer reported seeing part of TW Eq. (3.51b) in a paper text extraction.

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
