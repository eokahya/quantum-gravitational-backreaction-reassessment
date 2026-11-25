# Direct four-dimensional calculation

The direct calculation uses the Tsamis–Woodard gauge and initial state, a fixed comoving ultraviolet length ε, and the four-dimensional propagators of Eqs. (2.14)–(2.15) with the contour prescriptions of Eq. (2.16). The two-loop comparison concerns the coefficient of `u⁻⁴ ln²(Hu)`. With source units `κ⁴H²/(2⁷π⁴)`, diagram (2a) gives `(α,γ) = (−576,673/3)`. Eq. (3.50) prints `(−492,1157/6)`. Applying the retarded external leg gives a dimensionless two-loop coefficient `h = 13` for the direct total and `h = 1/6` for the printed total. The original assembly log records the individual contributions. The repository contains the coefficient-chain program and selected numerical checks. Regenerating all two-loop master integrals would require additional original calculation files. [Original paper, v3](https://arxiv.org/abs/hep-ph/9602316v3) · [Assembly output](assemble_rerun.log) · [Calculation ledger extracts](ledger-extracts.md)

## Run the checks

Run these commands from the repository root. The tadpole and self-energy checks require a local Wolfram kernel. The coefficient chain and diagram (2f) use Python 3 with SymPy. The numerical refit uses only the Python standard library.

```sh
WolframKernel -noinit -noprompt -script code/A2/derived.wl
WolframKernel -noinit -noprompt -script code/A3/derived.wl
python3 -B direct/check_2f.py
python3 -B direct/recompute.py
python3 -B direct/time-sample/review/refit.py u2 | diff - direct/time-sample/refit-u2-reference.txt
python3 -B direct/time-sample/review/refit.py u3 | diff - direct/time-sample/refit-u3-reference.txt
```

With the macOS desktop installation, the kernel executable is `/Applications/Wolfram.app/Contents/MacOS/WolframKernel`. The tadpole program passed its 44 assertions on Wolfram 14.1.0. The archived self-energy run reports 38 checks passed and a separate successful negative control. The self-energy status comes from that archived run. The (2f) check passed on Python 3.14.6 with SymPy 1.14.0. The reviewer also reproduced the Python checks on 3.13.1. Each refit reference contains the case output for its stored grid and a summary restricted to that case. The two case sections match the original full-dataset refit output byte for byte. The diagram (2f) checker masks exactly five elapsed-time fields in both outputs before comparing every remaining character. [Timing comparison](check_2f.py) · [Refit at 10⁻²](time-sample/refit-u2-reference.txt) · [Refit at 10⁻³](time-sample/refit-u3-reference.txt)

| Check | Inputs and observed result |
|---|---|
| One-loop tadpole and external leg | The graviton and ghost loops each contain cutoff-dependent terms. Their amputated sources grow at most as `u⁻²` and contain no `ln(Hu)`. The program also applies Eqs. (2.21)–(2.24) to the printed Eq. (5.1). It obtains twice the four coefficients printed in Eq. (5.2b) and reproduces all four terms of Eq. (5.3a) and the sum in Eq. (5.3b). [Source](../code/A2/derived.wl) · [Recorded output](../code/A2/expected_output/derived.txt) |
| Separated one-loop self-energy | The driver forms the graviton and ghost loop contributions from the cubic Euler–Lagrange vertices. It projects their sum onto the 21 tensors of TW self-energy Table 3 at four separated rational pairs. At each pair the 21 nonlogarithmic and 21 logarithmic coefficients agree with Tables 4a and 4b. The flat-space checks and the two-leg Ward check of Eq. (4.14) use the published conventions. The latter differentiates the tabulated functions and evaluates all 16 components at three pairs. A perturbation of coefficient 12 gives a nonzero residual. [Driver](../code/A3/derived.wl) · [Implementation](../code/A3/SelfEnergy.wl) · [Archived output](../code/A3/expected_output/derived.txt) · [1996 self-energy paper](https://arxiv.org/abs/hep-ph/9602317v3) |
| Quintic double tadpole (2f) | Wick contraction of the order-five vertex uses regulated continuum coincidence integrals from `k = H`. The one-loop graviton calibration agrees exactly. Both `u⁻⁴` projections vanish, and the program lists the powers of ε and u present in each projection. [Source](direct_2f.py) · [Recorded output](diagram-2f-reference.txt) |
| Two-loop coefficient chain | SymPy reconstructs the retarded projection from the published Green functions and sums the archived diagram coefficients. The large space and time integrations enter through the archived coefficients. [Source](recompute.py) |
| One numerical group from (2a) | The refit reads 64 complex quadrature values at each of `Hu = 10⁻²` and `10⁻³` with `H = 1`. This is the α projection, zero exterior time derivatives, mixed contour branch, for the group shared with other diagrams. It contains 204 master types in this projection. The primary model `(7,2,3,4,3)` gives normalized real differences from the leading-power prediction of `+5.9164` and `+0.6003` in the finite ε⁰ coefficient. Assigning the whole difference to the squared log gives the single-group estimates `0.2790` and `0.0126`. [Refit code](time-sample/review/refit.py) · [Original grids and fit summaries](time-sample/results/) |

## Dependence on the numerator prescription

TW's Eqs. (3.52)–(3.53) single out terms from two time derivatives of a normal outer-leg propagator joining two positive-contour vertices. The line joins the fixed cubic vertex to an integrated vertex. The direct calculation retains these equal-time contributions. Keeping unshifted derivative numerators and differentiating the regulated line give integrands differing by order ε at fixed separation. The collapse regions give finite contributions after integration. [TW, p. 42](https://arxiv.org/pdf/hep-ph/9602316v3#page=42)

| Prescription | (2a) h | (2b) h | (2c) h | (2d) h | Total h | Total λ |
|---|---:|---:|---:|---:|---:|---:|
| Unshifted numerators | 1970/27 | −22465/216 | −787/36 | 5/9 | −3769/72 | 1399/12 |
| Differentiate the regulated lines | 2501/27 | −1649/27 | −172/9 | 5/9 | 13 | 0 |
| TW published coefficients | 4309/54 | −1649/27 | −172/9 | 5/9 | 1/6 | 14 |

TW Eq. (5.3a) gives the four published h entries. The last-column value for TW follows from Eq. (5.1). Differentiating the regulated line reproduces both ghost-loop results (2b,c), whereas (2d) agrees in either prescription. The total moves by 4705/72 between the two direct calculations. [Arithmetic and original results](../checks/direct-output.txt)

For a homogeneous source, the linearized background Bianchi relation gives `u c′ + c − 3a = F₀″/(2H)` in the TW conventions. A homogeneous switch-on solution with `F₀″ = 0` leaves the leading bulk relation intact. At order `u⁻⁴ ln²(Hu)`, the normalized residual is `−3(â+ĉ) = 6λ`. This tests the component associated with conservation in the unshifted gauge. The difference `(−84,63/2)` splits into `(70,−7)`, with `Δλ=−14` and `Δh=0`, and `(−154,77/2)`, with `Δλ=0` and `Δh=77/6`. The conservation test leaves this second component undetermined. The comparison of the explicit integrations supplies its value. [Source calculations](ledger-extracts.md)

TW's worked contractions in Eqs. (3.13) and (3.15) agree with the checks recorded in the ledger. The γ term counts immediately above Eq. (3.50) are 842, 301, 301 and 1663 for the y, w, z logarithms and the log-free terms. The direct calculation gives 842, 292, 292 and 1667 when collecting its monomials. Collection conventions affect these counts. The original record also flags the coefficient label in (3.16a), a factor of two in the mixed products in (3.23b), and a dimensionally inconsistent term in (3.23c). Tests of contact terms, a global symmetry factor, mixed-propagator doubling and selected blocks of master integrals did not locate the discrepancy. [TW worked examples and counts](https://arxiv.org/pdf/hep-ph/9602316v3#page=29) · [Direct comparison](ledger-extracts.md)

## Comoving and proper ultraviolet lengths

Let `L = ln(Hu) = −Ht`, `E = ln(Hε)`. Each triple gives the coefficients of `(L², LE, E²)` in the indicated direct four-dimensional source projection. The first four rows follow TW's treatment of inner terms. The following row supplies the inner graviton contacts and (2e) in the local completion. The other inner contact contributions to these coefficients vanish. The mixed and pure cutoff coefficients refer to the recorded bare subtraction convention. [Assembly output](assemble_rerun.log)

| Contribution | α triple | γ triple |
|---|---|---|
| (2a) | (−576, 1984, −1408) | (673/3, −2555/3, 1882/3) |
| (2b) | (234, −460, 226) | (−400/3, 668/3, −268/3) |
| (2c) | (216, −204, −12) | (−56, 70, −14) |
| (2d) | (−30, 0, 30) | (4, 0, −4) |
| Inner graviton contacts and (2e) | (0, −1296, 1296) | (0, 553, −553) |
| (2f) | (0, 0, 0) | (0, 0, 0) |
| Total | **(−156, 24, 132)** | **(39, −6, −33)** |

Each displayed triple sums to zero. The h projection of the three total columns is `(13,−2,−11)`. Replacing `E` uniformly by `E_phys+L` eliminates the `L²` term in this polynomial and gives source coefficients `(288,−72)` multiplying `L E_phys`, where `E_phys = ln(H ε_phys)`. The sign reverses when the same term is expressed using `Ht = −L`. This substitution assumes that the conversion also holds inside nested integrals. It omits power divergences and counterterm changes. TW's deliberate comoving prescription also enters their reported 1/6. [Ledger cutoff analysis](ledger-extracts.md) · [TW regulator choice and log counting](https://arxiv.org/pdf/hep-ph/9602316v3#page=12)

Converting the inner cutoff at the vertex while holding the outer cutoff comoving gives `Δh = −2` for the specified local insertion. With a proper outer cutoff the calculated inner-conversion piece becomes `−2−22 = −24` in the recorded decomposition. Converting the original outer diagrams is a separate unevaluated contribution. [Cutoff and local-term record](ledger-extracts.md)

## Interpretation and provenance

The two-loop corrected-kernel routes target the separated-point 1996 total in a different operator basis. Their graviton-loop contribution subtracts a directly evaluated ghost loop from that total. In B, matching the old total supplied the fit target, and the Ward calculation checked the implementation. A reports agreement with both the 1996 total and the Ward test among its reconstruction criteria. B reports zero for all 16 two-leg components of the 1996 total at each of two points. Both readings of the printed v1 tables give 32 nonzero components across the same two points. Its one-sided control gives 64 nonzero components at the first point. [Ward results](../claude/reconcile/ward_out.txt) · [Claude methods](../claude/RESULT.md) · [Antigravity methods](../antigravity/calculation/RESULT.md)

The source archive distinguishes 212 shared master types and 40 unique to (2a) across all sectors. Its full direct numerical study used all eight projection, derivative and contour combinations at `Hu = 10⁻²` and the four mixed contour combinations at `10⁻³`. The packaged sample refits one combination at both times. For the original full dataset, assigning the finite-time disagreements to the leading term gives `|Δh| ≤ 1.36` using the larger time alone, or `≤ 0.84` using the smaller time for the mixed contour. Data at a single time cannot resolve a cancellation between leading and subleading time dependences. These estimates refer to the direct calculation. The numerical checks for the corrected self-energy insertion are described separately. [Claude calculation](../claude/) · [Antigravity calculation](../antigravity/)

One-loop tadpole subtraction, initial-surface terms and the extension of the self-energy to coincidence are distinct questions. TW approximate the discrete nonzero torus modes by a continuum integral with infrared lower limit `k = H`. Additional limitations include the unintegrated higher-order infrared remainders of the three-cubic-vertex diagrams, the finite lower-limit remainder on the logarithmic propagator, and the absence of a full finite-ε triple-coincidence calculation. A comoving ultraviolet length corresponds to proper length `ε/(Hu)`. A complete fixed-proper-cutoff result and a regulator- and gauge-independent two-loop observable remain open.

The one-loop files come from `code/A2`, `code/A3` and `code/lib` in the working research tree. The (2f) program and the numerical grids come from `agy/d12g_local_pkg` and `agy/d12d_time212`, respectively. The manifest gives relative original paths, SHA-256 digests and the packaged paths. The refit prints to standard output with the original automatic report-file write removed. The sample uses the original raw quadrature values and the original Wolfram fit summaries. [File provenance](provenance-extra.tsv)
