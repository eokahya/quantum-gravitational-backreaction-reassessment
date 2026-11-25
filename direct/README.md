# Direct four-dimensional calculation

The direct calculation uses the Tsamis–Woodard gauge and initial state, a fixed comoving ultraviolet length ε, and the four-dimensional propagators of Eqs. (2.14)–(2.16). The two-loop comparison concerns the coefficient of `u⁻⁴ ln²(Hu)`. With source units `κ⁴H²/(2⁷π⁴)`, diagram (2a) gives `(α,γ) = (−576,673/3)`. Eq. (3.50) prints `(−492,1157/6)`. Applying the retarded external leg gives a dimensionless two-loop coefficient `h = 13` for the direct total and `h = 1/6` for the printed total. The original assembly log records the individual contributions. [Original paper, v3](https://arxiv.org/abs/hep-ph/9602316v3) · [Assembly output](assemble_rerun.log) · [Calculation ledger extracts](ledger-extracts.md)

## Run the checks

Run these commands from the repository root. The one-loop check requires a local Wolfram kernel. The coefficient chain and diagram (2f) use Python 3 with SymPy. The numerical refit uses only the Python standard library.

```sh
WolframKernel -noinit -noprompt -script code/A2/derived.wl
python3 -B direct/direct_2f.py
python3 -B direct/recompute.py
python3 -B direct/time-sample/review/refit.py u2
python3 -B direct/time-sample/review/refit.py u3
```

With the macOS desktop installation, the kernel executable is `/Applications/Wolfram.app/Contents/MacOS/WolframKernel`. The one-loop check passed all 44 assertions on Wolfram 14.1.0. The (2f) check passed on Python 3.14.6 with SymPy 1.14.0. The refits completed for both stored grids.

| Check | Inputs and observed result |
|---|---|
| One-loop tadpole and external leg | The graviton and ghost loops each contain cutoff-dependent terms. Their amputated sources grow at most as `u⁻²` and contain no `ln(Hu)`. The program also applies Eqs. (2.21)–(2.24) to the printed Eq. (5.1). It obtains twice the four coefficients printed in Eq. (5.2b) and reproduces all four terms of Eq. (5.3a) and the sum in Eq. (5.3b). [Source](../code/A2/derived.wl) · [Recorded output](../code/A2/expected_output/derived.txt) |
| Quintic double tadpole (2f) | Wick contraction of the order-five vertex uses regulated continuum coincidence integrals from `k = H`. The one-loop graviton calibration agrees exactly. Both `u⁻⁴` projections vanish, and the program lists the powers of ε and u present in each projection. [Source](direct_2f.py) · [Recorded output](diagram-2f-reference.txt) |
| Two-loop coefficient chain | SymPy reconstructs the retarded projection from the published Green functions and sums the archived diagram coefficients. The large space and time integrations enter through the archived coefficients. [Source](recompute.py) |
| One numerical group from (2a) | The refit reads 64 complex quadrature values at each of `Hu = 10⁻²` and `10⁻³` with `H = 1`. This is the α projection, zero exterior time derivatives, mixed contour branch, for the group shared with other diagrams. It contains 204 master types in this projection. The primary model `(7,2,3,4,3)` gives normalized real differences from the leading-power prediction of `+5.9164` and `+0.6003` in the finite ε⁰ coefficient. Assigning the whole difference to the squared log gives the single-group estimates `0.2790` and `0.0126`. [Refit code](time-sample/review/refit.py) · [Original grids and fit summaries](time-sample/results/) |

## Interpretation and provenance

The source archive distinguishes 212 shared master types and 40 unique to (2a) across all sectors. Its full direct numerical study used all eight projection, derivative and contour combinations at `Hu = 10⁻²` and the four mixed contour combinations at `10⁻³`. The packaged sample refits one combination at both times. For the original full dataset, assigning the finite-time disagreements to the leading term gives `|Δh| ≤ 1.36` using the larger time alone, or `≤ 0.84` using the smaller time for the mixed contour. Data at a single time cannot resolve a cancellation between leading and subleading time dependences. These estimates refer to the direct calculation. The numerical checks for the corrected self-energy insertion are described separately. [Claude calculation](../claude/) · [Antigravity calculation](../antigravity/)

The direct diagram assembly includes equal-time terms from the external differentiated lines in TW Eqs. (3.52)–(3.53). One-loop tadpole subtraction, initial-surface terms and the extension of the self-energy to coincidence are distinct questions. TW approximate the discrete nonzero torus modes by a continuum integral with infrared lower limit `k = H`. Additional limitations include the unintegrated higher-order infrared remainders of the three-cubic-vertex diagrams, the finite lower-limit remainder on the logarithmic propagator, and the absence of a full finite-ε triple-coincidence calculation. A comoving ultraviolet length corresponds to proper length `ε/(Hu)`. A complete fixed-proper-cutoff result and a regulator- and gauge-independent two-loop observable remain open.

The one-loop files come from `code/A2` and `code/lib` in the working research tree. The (2f) program and the numerical grids come from `agy/d12g_local_pkg` and `agy/d12d_time212`, respectively. The manifest gives relative original paths, SHA-256 digests and the packaged paths. The refit prints to standard output with the original automatic report-file write removed. The sample uses the original raw quadrature values and the original Wolfram fit summaries. [File provenance](provenance-extra.tsv)
