# Quantum Gravitational Backreaction at One and Two Loops: A Reassessment

Author preprint, submitted to Physical Review D

[Read the manuscript (PDF)](manuscript.pdf) · [Editable REVTeX source](manuscript.tex) · [Ward calculation section](ward.tex) · [Bibliography](references.bib) · [Feynman diagrams](figures/topologies.tex)

**Emre O. Kahya** · Department of Physics, Istanbul Technical University, Maslak 34469 Istanbul, Türkiye · eokahya@itu.edu.tr · [ORCID](https://orcid.org/0000-0003-2760-7091)

**Does backreaction still slow inflation?** Yes, for the expansion rate inferred from the mean metric in the matched calculation. The leading two-loop correction to H<sub>eff</sub>/H changes from −K(Ht)²/6 to −13K(Ht)², where K = (κH/4π)⁴. Both signs indicate slowing. At equal coupling and elapsed time, the decrease is **78 times larger** in the exact-derivative calculation. This comparison requires a fixed comoving cutoff and 13K(Ht)² ≪ 1. The behavior of a gauge-independent expansion observable and the fate of inflation at late times remain open.

**What changed?** The new two-loop coefficient comes entirely from the cubic graviton diagram (2a). The other leading-log contributions reproduce TW. At one loop the 1996 self-energy (Tables 4a,b) passes the Ward test. The 2026 v1 nonlocal total (Tables 6–7) fails it at separated points under either reading of Table 7 row 18. The manuscript’s opening comparison table gives the published quantities, the results here and their equation or table locations.

This repository accompanies the author preprint. It contains the direct four-dimensional calculation records and the separate [Claude](claude/) and [Antigravity](antigravity/) implementations of the self-energy insertion.

## What changes in the two-loop calculation

The pair in each diagram column gives the flat-trace and time-time projections (α, γ) of u⁻⁴ ln²(Hu), in units of κ⁴H²/(2⁷π⁴). After retarded propagation the fractional decrease in H<sub>eff</sub> has leading term [(κH)/(4π)]⁴ h(Ht)², with hᵢ = (αᵢ + 10γᵢ)/18 in the specified gauge and comoving-cutoff convention.

| Calculation | (2a), graviton pair | (2b), ghost pair | h (2a) | Total h |
|---|---:|---:|---:|---:|
| TW Eqs. (3.50), (5.3) | (−492, 1157/6) | (234, −400/3) | 4309/54 | 1/6 |
| Direct 4D rederivation | **(−576, 673/3)** | (234, −400/3) | 2501/27 | **13** |
| Corrected insertion (Antigravity and Claude) | **(−576, 673/3)** | (234, −400/3) | 2501/27 | **13** |

The direct calculation differentiates the regulated lines before integration. Dropping the imaginary displacement from the derivative numerators gives **h = −3769/72** and loses the agreement with TW for (2b) and (2c). The exact derivative reproduces both and gives a vanishing leading bulk conservation diagnostic. Diagram (2d) agrees in both prescriptions. The insertion implementations independently construct (2a,b) and take (2c–f) from the direct calculation. Their differential representations agree on all 21 tensor structures **at separated points**, for the total and for the ghosts.

YTW v1 reports a **one-loop self-energy**. As a diagnostic, this project inserted the printed coefficients into a four-dimensional outer integral. For the first reading of row 18 it obtained (−785/3, 5623/48) for (2a). The printed ghost coefficients yield (103, −551/6) and cannot match both ghost projections by a common normalization. The manuscript gives the diagnostic in its own appendix. [Insertion record](antigravity/calculation/RESULT.md)

The other direct diagrams contribute (216, −56) for (2c), (−30, 4) for (2d), and zero pure squared logarithm for (2e,f). With the ghost diagram they give −2150/27 to h. The change in (2a) accounts for the full difference, Δh = 77/6. A separate check starts with TW’s own amputated source. Retarded propagation gives C₂ = 57 and their reported h = 1/6 in Eq. (5.3). The four coefficients printed in Eq. (5.2b) are each smaller by a factor of two and sum to 57/2. [Direct calculation and diagram outputs](direct/README.md)

## Exact Ward counterexample

We applied both legs of YTW Eq. (86) to the renormalized **in-out total** from Tables 6–7. Those tables already include the ghost loop. At H = 1, x = (−1/2, 1, 0, 0) and x′ = (−1, 0, 0, 0), the interval is Δx² = 3/4. With ℓ = ln(3/16), define R⁰⁰ by removing the common κ²/π⁴ from the contracted kernel.

| Input to Eq. (86) | Exact R⁰⁰ | Approximate |
|---|---:|---:|
| Printed Table 7 row 18, factor 16 on the first term | 10965700/2187 − (310672/729)ℓ | +5727.422414 |
| Printed Table 7 row 18, factor 16 on both terms | −9401300/2187 − (310672/729)ℓ | −3585.334788 |
| Corrected candidate | 0 | 0 |

The total kernel as printed in v1 does not satisfy Eq. (86) at this spacelike pair under either reading. A contact term or its derivatives vanish there. The causal in-in kernel has different support. A printing or transcription error could account for the discrepancy. The corrected representations match the 1996 separated-point total by construction. This test leaves their uniqueness and their extension to coincidence open. [Standalone verifier](antigravity/ward/verify_ward_ytw26_v1.py) · [Exact row contributions](antigravity/ward/verified-output.txt)

The direct calculation from the action matches all 21 constant and 21 logarithmic coefficients of TW Tables 4a,b at four exact test pairs. Its archived run reports 38 checks plus a negative control. A separate two-leg test yields zero for the 1996 total in 32 of 32 component evaluations (16 at each of two pairs). Under like readings, the Antigravity transcription and the two Claude transcriptions agree in all 28 independent entries of YTW Tables 6–7. A literal product versus a supplied plus sign changes one separate ghost-table cell. [Direct A3 calculation](code/A3/derived.wl) · [A3 output](code/A3/expected_output/derived.txt) · [32-component test](claude/reconcile/ward_out.txt) · [Transcription comparison](checks/transcriptions-output.txt)

Capper’s dimensionally regulated flat-space one-loop graviton self-energy provides a check on the normalization. TW matched the propagators at α = 1, β = −1/2 and gave the general-D coefficient functions in Eq. (3.11) of their self-energy paper. They report that Capper’s article printed the pole terms. In the separated-point D → 4 limit, the five relative coefficients in TW Eq. (3.15b) are (23/2, 61/2, −23/2, −61, 42) in the order of Eq. (3.6). Four converted coefficients agree with YTW Table 6. Row 21 gives 7/5120, versus 7/1024 as printed, after stripping the common normalization. This flat-space comparison fixes neither the curved-space contact terms nor the two-loop expansion coefficient. [Capper (1980)](https://doi.org/10.1088/0305-4470/13/1/022) · [TW, Sec. III](https://arxiv.org/pdf/hep-ph/9602317v3) · [Archived tensor check](code/A3/expected_output/derived.txt) · [Flat-limit comparison](checks/flat-limit-output.txt)

## Reproduce the checks

Run the full [Python regression suite](checks/verify_archive.py) with `python3 -B checks/verify_archive.py`. It compares the output with the archived references, including the two saved numerical grids. Individual commands appear below.

The Python checks run from the repository root with SymPy 1.14.0 and mpmath 1.3.0. Python 3.13.1 and 3.14.6 have been tested. Install the pinned dependencies with `python3 -m pip install -r requirements.txt` in your Python environment. See the [scope and provenance notes](ERRATA.md) for the status of historical checks.

```sh
python3 -B antigravity/ward/verify_ward_ytw26_v1.py
python3 -B checks/compare_kernels.py
python3 -B checks/compare_transcriptions.py
python3 -B checks/flat_limit.py
python3 -B direct/recompute.py
python3 -B claude/diag2a/exact_check.py
python3 -B claude/twolog_num/final3.py /dev/null
python3 -B checks/coverage.py
python3 -B checks/coverage_strict.py
```

- [Direct calculation](direct/README.md) includes the loop and retarded-propagation program (44 checks), diagram (2f), the raw two-loop diagram assembly, and two 64-point grids with their finite-term refit.
- [Antigravity](antigravity/README.md) gives commands to regenerate the outer tensor and all five regulated integrands, assemble the 20 archived projection channels, or recompute the longer integration from the tables in a disposable copy. The Python suite starts from the packaged one-loop expressions; the stored channel files document the later integration. The full reconstruction from the original integrals also requires Wolfram.
- [Claude](claude/README.md) documents an independent ghost contraction, the analytic and numerical two-log calculations, and the single-log fits. Refitting the saved two-log samples regenerated the archived result. The complete long-running two-loop quadrature was not repeated for this release.
- [Check outputs and file inventory](checks/) include the symbolic kernel comparison, fit coverage, direct totals and Antigravity assembly. The source/package hash inventories preserve changes such as portable paths and removed local file links. [Base inventory](checks/source-sha256.tsv) · [Antigravity additions](antigravity/provenance-extra.tsv) · [Claude additions](claude/provenance.tsv) · [Direct additions](direct/provenance-extra.tsv)

## Limits of the evidence

The two implementations match the older four-dimensional total and a directly evaluated ghost loop. Their principal independent work lies in their outer contractions and double-log integrations. The sector with at most one line logarithm contributes (−1144/3, 845/3) to (2a) and uses the direct project’s integration software. There the agreement verifies the integrand construction; separate checks test the integration. The B addendum’s numerical checks cover at most 55.8% of the absolute single-log α weight and 50.5% for γ under its implemented selection rule. Applying its documented two-fit-basis requirement reduces α to **41.0%** and leaves γ at **50.5%**. The denominators are lower bounds on total absolute weight. Untested contributions have no numerical error bound. The analytic coefficients are unchanged. [B addendum](claude/ADDENDUM.md) · [Strict check](checks/coverage-strict-output.txt)

In the direct calculation the coefficients of L², LE and E² sum to zero diagram by diagram in each projection, including the retained local additions. Their total contributions to h are (13, −2, −11). Uniformly replacing E by E<sub>ph</sub> + L in that polynomial removes its L² term and leaves a mixed logarithm. This substitution is a diagnostic. Converting the regulator separately at the integration vertices also requires an outer-loop term that has not been determined. Both TW’s 1/6 and the direct 13 refer to a fixed comoving cutoff.

The agreement between the direct and insertion calculations concerns the pure secular squared logarithm. Mixed and pure cutoff-log slots differ. The infrared completion of the torus mode sum, finite-regulator triple coincidence, local and initial-surface terms, and the dimensionally regulated outer loop require further work. In particular, O(D − 4) terms of the inner loop can multiply outer ultraviolet poles. A gauge-independent expansion observable requires its own calculation. The Ward finding concerns the equations and tables of the published v1 preprint.

## AI resource accounting

The selected Claude Code and Google Antigravity records contain **3,821,608,938 tokens for research and calculation checks**. Including the separately commissioned drafts and their review brings the recorded total to **3,919,757,487**. Cache reads account for **92.6%** of this sum. A cached passage counts each time a model reads it. The output column gives the generated tokens.

| Work | Application | Metered records | Input¹ | Cache writes¹ | Cache reads | Output | Recorded total |
|---|---|---:|---:|---:|---:|---:|---:|
| Research and checks | Claude Code | 12,028 | 24,644 | 220,082,185 | 3,184,574,683 | 33,561,408 | **3,438,242,920** |
| Research and checks | Antigravity | 1,728 | 28,681,453 | — | 352,106,264 | 2,578,301 | **383,366,018** |
| Drafting and review | Claude Code | 351 | 726 | 2,073,225 | 83,563,594 | 594,628 | **86,232,173** |
| Drafting and review | Antigravity | 40 | 684,512 | — | 11,047,059 | 184,805 | **11,916,376** |
| **All selected work** | **Both applications** | 14,147 | 29,391,335 | 222,155,410 | 3,631,291,600 | 36,919,142 | **3,919,757,487** |

¹ Input is the application's reported input field. Claude Code reports cache creation separately. Antigravity transcripts expose input, cache reads and output, with no separate cache-write counter. The total sums exposed fields; tokenizers and billing conventions vary by model.

**Scope and counting.** The snapshot ends at 15:40 UTC on 25 November 2026. For Claude Code, we identified two research sessions and one drafting/review session, with their linked workers. Counting begins at each project prompt and includes records in the research tree, the common working directory used by these sessions, and the designated draft folder for editorial work. Messages logged in unrelated directories and synthetic messages were excluded. Repeated output blocks with the same model message ID count once. For Antigravity we used four research conversations, their recorded worker conversations, and one independent draft conversation (34 metered streams altogether). Each metered planner or checkpoint step counts once in its native full transcript. We excluded shorter or chunked copies of the same transcript. We group by application because Antigravity ran both Gemini and Claude. These figures cover the identified local sessions. Codex usage and calls without retained usage fields are outside the count.

**Time.** The first and last metered records span **728.5 calendar hours** (26 October to 25 November). As a separate measure of logged activity, we retained all distinct timestamps of metered blocks in each stream (including blocks of the same Claude response), joined consecutive timestamps when they were at most five minutes apart, then took the union across parallel workers and applications. This gives **57.3 hours** for research and checks, **1.7 hours** for drafting and review, and **59.0 hours** across both. With two- and fifteen-minute gap thresholds the combined figure is **47.0** and **88.1 hours**, respectively. Long computations without model events can fall outside these intervals, while short waits are included. Human supervision, processor time, and total model inference time were not independently metered.

## Build the PDF

Run `tectonic -X compile manuscript.tex` in this directory with a Tectonic bundle containing REVTeX 4.2, PGF/TikZ and the APS BibTeX style. Alternatively use `latexmk -xelatex manuscript.tex` with a full TeX Live installation. Both commands build `manuscript.pdf`. The graphs are drawn from the editable TikZ source. To keep auxiliary files outside the checkout, pass an existing directory to Tectonic’s `--outdir` option.

## Papers and source attribution

Antigravity and Claude are AI coding tools used to produce the insertion calculations under human direction. AI coding tools also assisted the direct calculation. OpenAI Codex prepared this draft and archive. Emre O. Kahya directed the work and is responsible for its scientific interpretation. The submitted PDF cites the historical calculation snapshot at commit `527f5f3`. The calculation guides and reports linked here are the English edition. The papers supply the conventions, numbered equations and comparison targets. The figure redraws the six two-loop one-point topologies in TW Fig. 2. The linked calculation reports and ledger extracts are English translations. Original source hashes are retained in the provenance inventories. The manuscript and dated addendum specify the checks and numerical coverage used in this release.

- N. C. Tsamis and R. P. Woodard, *Quantum Gravity Slows Inflation*. Eqs. (18b,c) and (19b,c) provide a second printed source for the propagated metric and expansion coefficients. [arXiv v3](https://arxiv.org/abs/hep-ph/9602315v3)
- N. C. Tsamis and R. P. Woodard, *The Quantum Gravitational Back-Reaction on Inflation*. See Eqs. (2.19)–(2.24), (3.50), (4.22), (5.1)–(5.3) and Figs. 2 and 4. [arXiv v3](https://arxiv.org/abs/hep-ph/9602316v3)
- N. C. Tsamis and R. P. Woodard, *One Loop Graviton Self-Energy in a Locally de Sitter Background*. See Eq. (3.6) and Tables 4a,b. [arXiv v3](https://arxiv.org/abs/hep-ph/9602317v3)
- B. Yeşilyurt, N. C. Tsamis and R. P. Woodard, *Dimensionally Regulated Graviton Self-Energy from Gravitons on de Sitter*. The verifier and calculation files transcribe tabulated mathematical coefficients, expand the reflected rows and implement alternative readings and proposed corrections. The original work is distributed under CC BY 4.0. [arXiv v1](https://arxiv.org/abs/2611.02120v1) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- L. Tan, N. C. Tsamis and R. P. Woodard, *Graviton Self-Energy from Gravitons in Cosmology*, Eq. (5). [arXiv](https://arxiv.org/abs/2103.08547)
