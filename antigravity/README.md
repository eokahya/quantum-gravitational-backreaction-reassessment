# Antigravity calculation and Ward check

This directory preserves the four-dimensional corrected-kernel calculation labeled **A** in the research archive, and the subsequent standalone test of Yeşilyurt, Tsamis and Woodard (YTW) v1 Eq. (86). The dated route-A report and generated expressions are contemporaneous calculation records. The manuscript gives the interpretation of those records and the limits of the result. [Route-A report](calculation/RESULT.md) · [Ward report](ward/WARD_EQ86_REPORT.md) · [File provenance](../checks/source-sha256.tsv) · [Additional script provenance](provenance-extra.tsv)

## Outputs and interpretation

For each diagram the two numbers below are the coefficients of $u^{-4}\ln^2(Hu)$ in the $\alpha$ and $\gamma$ projections, in the units of Tsamis and Woodard (TW) Eq. (3.50). The diagram calculation forms the Schwinger–Keldysh combination $-4\,\mathrm{Re}(T_{++}-T_{+-})/\pi^4$ after factoring out $\kappa^4H^2/(2^7\pi^4)$. The ghost loop uses YTW Table 5. Subtracting Table 5 from the total in Tables 6 and 7 isolates the graviton loop.

| Inputs used in route A | Diagram (2b), ghost | Diagram (2a), graviton |
|---|---:|---:|
| YTW v1 as transcribed, Table 7 row 18 reading A | $(103,-551/6)$ | $(-785/3,5623/48)$ |
| Proposed corrected kernel | $(234,-400/3)$ | $(-576,673/3)$ |
| TW reported coefficients in matched conventions | $(234,-400/3)$ | $(-492,1157/6)$ |

Both ghost projections give a calibration ratio of one with the corrected kernel. For corrected (2a), the no/single-log master sector gives $(-1144/3,845/3)$ and the double-log sector gives $(-584/3,-172/3)$. The change from corrected to printed reading A is $(943/3,-1715/16)$. It has only no/single-log masters. Reading B has a separate Ward test below. Its integrated two-loop coefficients have not been calculated here. Mixed regulator-log and pure regulator-log coefficients for (2a) in the archived double-log sector include high-precision numerical basis integrals. The leading $\ln^2(Hu)$ numbers shown here are exact. [Saved Wolfram results](calculation/work/final_summary_all.wl)

## Exact Ward counterexample

From the repository root, use Python 3 with SymPy. The preparation checks used Python 3.14.6 and SymPy 1.14.0.

```sh
python3 -B antigravity/ward/verify_ward_ytw26_v1.py
python3 -B antigravity/calculation/step1_final_verify.py
```

The first command applies both Ward operators to the full **in-out** total from YTW Tables 6–7. It includes the ghosts already present in those tables. At $H=1$, $x=(-1/2,1,0,0)$ and $x'=(-1,0,0,0)$, one has $\Delta x^2=3/4$ and $\ell=\ln(3/16)$. In units of $\kappa^2/\pi^4$ the $00$ residual is

| Table 7 row 18 | Coefficient of 1 | Coefficient of $\ell$ |
|---|---:|---:|
| Printed A, factor 16 acting on the first term | $10965700/2187$ | $-310672/729$ |
| Printed B, factor 16 acting on both bracketed terms | $-9401300/2187$ | $-310672/729$ |
| Candidate correction | $0$ | $0$ |

The spacelike separation puts the test point outside the support of coincidence-local terms and their derivatives. The witness establishes a failure of the two transcriptions of the printed identity at this pair. A zero for the candidate tests a necessary condition and leaves multiple possible representatives. Its distributional extension and initial-surface terms require additional information. [Exact row-by-row output](ward/verified-output.txt)

The second command tests reflection, the separated total against TW self-energy Tables 4a–4b, the ghost loop against a direct Euler–Lagrange calculation, and the Ward tensor. At each of three specified rational pairs, printed reading A differs from TW in 256/256 constant components and 49/256 logarithmic components. Its ghost constant sector differs in 232/256 components. Its Ward residual has 16/16 nonzero components in both sectors. The candidate has zero differences in these comparisons, and zero Ward components at each pair. The program prints a summary for each input. [Three-point output](../checks/antigravity-suite-output.txt)

## Reassemble the archived channel integrals

The Wolfram programs write summaries and may reuse a channel file named `work/res_*.wl`. Make a disposable working copy from the repository root. The relative locations of `antigravity/calculation`, `code/A3` and `code/lib` are significant.

```sh
scratch=$(mktemp -d)
cp -R antigravity code "$scratch/"
cd "$scratch/antigravity/calculation"
WOLFRAM=wolframscript
```

Use an active local Wolfram installation. On the preparation Mac its launcher was `/Applications/Wolfram.app/Contents/MacOS/wolframscript`. Assign this path to `WOLFRAM` if the launcher is outside your shell's search path.

```sh
"$WOLFRAM" -file step3_eval_diagram.wl 2b_fixed
"$WOLFRAM" -file step3_eval_diagram.wl 2b_printed
"$WOLFRAM" -file step4_assemble_all.wl
```

These commands read the archived channel results, assemble the two ghost summaries, and apply $I_0+\partial_u I_1$ to the graviton channels. The final summary is `work/final_summary_all.wl`. [Preparation run](../checks/antigravity-assembly-output.txt)

## Recompute the integrals from the tables

Start with a fresh disposable working copy as above. Move its archived work directory aside so that each evaluator computes its channel results. Step 2 creates a new `work/` directory. The four common Wolfram files under `code/lib` provide basis, spatial integration, time integration and assembly routines.

```sh
set -e
mv work work.archived
python3 -B step1_final_verify.py
python3 -B step2_props_and_outer.py
python3 -B step3_build_integrands.py
"$WOLFRAM" -file step3_eval_diagram.wl 2b_fixed
"$WOLFRAM" -file step3_eval_diagram.wl 2b_printed
python3 -B step4_build_2a_integrands.py
python3 -B step4_build_delta_2a.py
"$WOLFRAM" -file step4_rebuild_masterWY_clean.wl
"$WOLFRAM" -file step4_eval_2a_single.wl 2a_fixed
"$WOLFRAM" -file step4_eval_2a_dlog.wl 2a_fixed
"$WOLFRAM" -file step4_eval_2a_single.wl delta_2a
"$WOLFRAM" -file step4_assemble_all.wl
```

Step 2 checks the $D=4$ propagator tensors and reconstructs a projected outer vertex from TW Eq. (2.4). Its check against Eq. (3.6) uses five seeded integer tensor samples. The resulting four projected channels contain 78, 23, 78 and 21 outer blocks for $\alpha_0,\alpha_1,\gamma_0,\gamma_1$, respectively. The preparation audit regenerated those blocks and all five regulated integrand files. Each new integrand matched the archived file byte for byte. An independent symbolic check also verified the printed-minus-candidate identity across all 1,136 graviton branch, projection and master combinations. Step 3 combines them with the 21 separated self-energy structures and tests the ghost calibration. Step 4 uses the same outer vertex and normalization for the graviton graph. Its candidate integrands have 192 distinct master labels, including 28 double-log labels related by leg exchange to 14 spatial masters. Integration is over the regulated time-ordering triangle $u\leq u'\leq u''\leq\Lambda$, with $H\Lambda=1$. The common spatial integration analytically continues the small-momentum behavior of individual branches. The derivation addresses the nonlocal contribution with the regulator, boundary prescription and gauge specified in the manuscript.

## Numerical coverage

Run the following from the disposable calculation directory after the cold calculation. After a warm reassembly, first run `"$WOLFRAM" -file step4_rebuild_masterWY_clean.wl` to generate the 14 spatial master expressions. Each listed driver uses the repository's shared Wolfram libraries.

```sh
"$WOLFRAM" -file step5_independent_numcheck.wl
"$WOLFRAM" -file step5_direct_2d_nint.wl
"$WOLFRAM" -file test_polylog_contrib.wl
"$WOLFRAM" -file check_lnH2_sum.wl
```

- The master test differentiates each of 14 double-log spatial expressions at a real and two complex mass points. It compares their finite differences across a real interval with one-dimensional quadrature. It also checks five convergent no-log Fourier–Bessel integrals and one single-log integral at a fixed mass triple. Its time test samples the $\{1,4,1,y\}$ master for both branches at $u=10^{-3}$, $\epsilon=10^{-7}$ and $\Lambda=1$.
- The direct two-dimensional quadrature uses $\{1,5,1,y\}$ with $(u,\epsilon)=(10^{-2},10^{-5})$ and $(10^{-3},10^{-7})$. It also uses the unstripped $\{0,2,2,wy\}$ master at $u=10^{-2},10^{-3},10^{-4}$ with $\epsilon=10^{-8}$. These are representative weighted integrals. The remaining masters enter through the analytic assembly.
- The polylogarithm driver isolates the $++$ branch's dilogarithm weight in each of four projected channels, expands the inner integral, and samples its weighted two-dimensional integral at three times. The last driver checks the coefficient of $\ln^2 H$ via log-free masters. The archived report gives $-544$ and $+16$ for the two projected sum rules.
- A separate legacy helper named `step5_check5c_timenum.wl` uses a four-argument `timeNumeric` call. The shared library accepts an expression and a rule list. The compatible drivers above supply the documented numerical checks.

The package retains the command inputs and the original report for these numerical tests. The fresh checks during manuscript preparation included the exact Ward and component tests and reassembly from saved projection channels. The full cold Wolfram integration and numerical diagnostic suite are optional reproduction runs. The related outer-integral calculation in the [Claude directory](../claude/) shares physical inputs and integral machinery.
