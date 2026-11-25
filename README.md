# Quantum Gravitational Backreaction at One and Two Loops: A Reassessment

[Read the manuscript (PDF)](manuscript.pdf) · [Editable REVTeX source](manuscript.tex) · [Ward calculation section](ward.tex) · [Bibliography](references.bib) · [Feynman diagrams](figures/topologies.tex)

This private pre-submission draft reassesses the leading two-loop logarithm in Tsamis and Woodard’s metric one-point function and tests the one-loop graviton self-energy printed in Yeşilyurt, Tsamis and Woodard, arXiv:2611.02120v1. Author information awaits confirmation. The archive includes the direct four-dimensional calculation records and the separate [Claude](claude/) and [Antigravity](antigravity/) implementations of the self-energy insertion.

## What changes in the two-loop calculation

The pair in each diagram column gives the flat-trace and time-time projections $(\alpha,\gamma)$ of $u^{-4}\ln^2(Hu)$, in units of $\kappa^4H^2/(2^7\pi^4)$. After retarded propagation the fractional decrease in $H_{\rm eff}$ has leading term $[(\kappa H)/(4\pi)]^4 h(Ht)^2$, with $h_i=(\alpha_i+10\gamma_i)/18$ in the specified gauge and comoving-cutoff convention.

| Calculation | (2a), graviton pair | (2b), ghost pair | $h_{2a}$ | $h$, all graphs |
|---|---:|---:|---:|---:|
| TW Eqs. (3.50), (5.3) | $(−492,1157/6)$ | $(234,−400/3)$ | $4309/54$ | $1/6$ |
| Direct four-dimensional rederivation | **$(−576,673/3)$** | $(234,−400/3)$ | $2501/27$ | **$13$** |
| Printed YTW v1 coefficients inserted into the outer integral | $(−785/3,5623/48)$ | $(103,−551/6)$ | $21835/432$ | Unassigned |
| Corrected candidate, Antigravity and Claude | **$(−576,673/3)$** | $(234,−400/3)$ | $2501/27$ | **$13$** |

The YTW paper calculates a **one-loop** kernel. The third row is this project’s insertion of its printed tables. Antigravity evaluated (2a) for the reading in which the factor 16 multiplies only the first term of Table 7 row 18. The printed ghost projections fail a common normalization check, so the row has no assigned total. The candidate total includes the direct results for (2c–f). The two implementations use different differential expressions for the candidate and coincide on all 21 smooth tensor structures for both ghost and total.

The other direct diagrams contribute $(216,−56)$ for (2c), $(−30,4)$ for (2d), and zero pure squared logarithm for (2e,f). With the ghost diagram they give $−2150/27$ to $h$. The change in (2a) accounts for the full difference, $\Delta h=77/6$. A separate check starts with TW’s own amputated source. Retarded propagation gives $C_2=57$ and their reported $h=1/6$ in Eq. (5.3). The four coefficients printed in Eq. (5.2b) are each smaller by a factor of two and sum to $57/2$. [Direct calculation and diagram outputs](direct/README.md)

## Exact Ward counterexample

We applied both legs of YTW Eq. (86) to the renormalized **in-out total** from Tables 6–7. Those tables already include the ghost loop. At $H=1$, $x=(-1/2,1,0,0)$ and $x'=(-1,0,0,0)$, the interval is $\Delta x^2=3/4$. With $\ell=\ln(3/16)$, define $\mathcal R^{00}$ by removing the common $\kappa^2/\pi^4$ from the contracted kernel.

| Input to Eq. (86) | Exact $\mathcal R^{00}$ | Approximate |
|---|---:|---:|
| Printed Table 7 row 18, factor 16 on the first term | $10965700/2187-(310672/729)\ell$ | $+5727.422414$ |
| Printed Table 7 row 18, factor 16 on both terms | $-9401300/2187-(310672/729)\ell$ | $-3585.334788$ |
| Corrected candidate | $0$ | $0$ |

Contact terms and their derivatives have support at coincidence and cannot change these residuals. The causal in-in combination in YTW Sec. 5.1 vanishes at this spacelike pair. One nonzero component refutes the printed identity. A zero for the candidate supplies a necessary test that leaves its uniqueness and its extension to coincidence open. [Standalone verifier](antigravity/ward/verify_ward_ytw26_v1.py) · [Row-by-row output](antigravity/ward/verified-output.txt) · [Calculation report](antigravity/ward/WARD_EQ86_REPORT.md)

## Reproduce the checks

From the repository root, use Python 3 with SymPy 1.14 and mpmath. The Python checks below print their results. Use an environment with `python3 -m pip install sympy==1.14.0 mpmath==1.3.0` if those packages are missing.

```sh
python3 -B antigravity/ward/verify_ward_ytw26_v1.py
python3 -B checks/compare_kernels.py
python3 -B direct/recompute.py
python3 -B claude/diag2a/exact_check.py
python3 -B claude/twolog_num/final3.py /dev/null
python3 -B checks/coverage.py
python3 -B checks/coverage_strict.py
```

- [Direct calculation](direct/README.md) includes the loop and retarded-propagation program (44 checks), diagram (2f), the raw two-loop diagram assembly, and two 64-point grids with their finite-term refit.
- [Antigravity](antigravity/README.md) gives commands to regenerate the outer tensor and all five regulated integrands, assemble the 20 archived projection channels, or recompute the longer integration from the tables in a disposable copy. The five integrands regenerated byte for byte during preparation.
- [Claude](claude/README.md) documents an independent ghost contraction, the analytic and numerical two-log calculations, and the single-log fits. Refitting the saved two-log samples regenerated the archived result. The complete long-running two-loop quadrature was not repeated for this release.
- [Check outputs and file inventory](checks/) include the symbolic kernel comparison, fit coverage, direct totals and Antigravity assembly. The source/package hash inventories preserve changes such as portable paths and removed local file links. [Base inventory](checks/source-sha256.tsv) · [Antigravity additions](antigravity/provenance-extra.tsv) · [Claude additions](claude/provenance.tsv) · [Direct additions](direct/provenance-extra.tsv)

## Limits of the evidence

The two implementations both match the older four-dimensional total and a directly evaluated ghost loop. The principal independent work lies in their outer contractions and integration checks. They share physical inputs and some master-integral software. The B addendum’s numerical checks cover at most 55.8% of the absolute single-log $\alpha$ weight and 50.5% for $\gamma$ under its implemented selection rule. Applying its documented two-fit-basis requirement reduces $\alpha$ to **41.0%** and leaves $\gamma$ at **50.5%**. The denominators are lower bounds on total absolute weight. Untested contributions have no numerical error bound. The analytic coefficients are unchanged. [B addendum](claude/ADDENDUM.md) · [Strict check](checks/coverage-strict-output.txt)

The agreement between the direct and insertion calculations concerns the pure secular squared logarithm. Mixed and pure cutoff-log slots differ. The infrared completion of the torus mode sum, finite-regulator triple coincidence, local and initial-surface terms, and the dimensionally regulated outer loop require further work. In particular, $O(D-4)$ terms of the inner loop can multiply outer ultraviolet poles. A gauge-independent expansion observable requires its own calculation. The Ward finding concerns the equations and tables of the published v1 preprint.

## Build the PDF

Run `tectonic -X compile manuscript.tex` in this directory with a Tectonic bundle containing REVTeX 4.2, PGF/TikZ and the APS BibTeX style. Alternatively use `latexmk -xelatex manuscript.tex` with a full TeX Live installation. Both commands build `manuscript.pdf`. The graphs are drawn from the editable TikZ source. To keep auxiliary files outside the checkout, pass an existing directory to Tectonic’s `--outdir` option.

## Papers and source attribution

The papers supply the conventions, numbered equations and comparison targets. The graphics here are new drawings of the two graph topologies. The research records retain their original terminology; the manuscript and dated addendum specify the checks and numerical coverage used in this release.

- N. C. Tsamis and R. P. Woodard, *The Quantum Gravitational Back-Reaction on Inflation*. See Eqs. (2.19)–(2.24), (3.50), (4.22), (5.1)–(5.3) and Figs. 2 and 4. [arXiv v3](https://arxiv.org/abs/hep-ph/9602316v3)
- N. C. Tsamis and R. P. Woodard, *One Loop Graviton Self-Energy in a Locally de Sitter Background*. See Eq. (3.6) and Tables 4a,b. [arXiv v3](https://arxiv.org/abs/hep-ph/9602317v3)
- B. Yeşilyurt, N. C. Tsamis and R. P. Woodard, *Dimensionally Regulated Graviton Self-Energy from Gravitons on de Sitter*. The verifier and calculation files transcribe tabulated mathematical coefficients, expand the reflected rows and implement alternative readings and proposed corrections. The original work is distributed under CC BY 4.0. [arXiv v1](https://arxiv.org/abs/2611.02120v1) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- L. Tan, N. C. Tsamis and R. P. Woodard, *Graviton Self-Energy from Gravitons in Cosmology*, Eq. (5). [arXiv](https://arxiv.org/abs/2103.08547)
