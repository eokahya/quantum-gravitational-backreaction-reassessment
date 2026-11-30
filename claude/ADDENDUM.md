# Implementation B addendum — Extended numerical check of the single-log sector

**25 November 2026.** The original `RESULT.md` and its `RESULT.sha256` were left intact when this addendum was issued. The update concerns the coverage of the single-log numerical check in Sec. 3 of that report. The calculated coefficients remain the same.

## Completed calculations

- The `numcheck/final/numworker.sh` integrations that were running when `RESULT.md` was written finished. Their queues were `final/nq_a` and `final/nq_b`. The analysis is recorded in `final/analyze2_new.log`.
- `final/summary2.py` was run for each integral type by the method described in [the numerical report](numcheck/REPORT.md). The single-type command was `python final/summary2.py <type>`. For the combined summaries, the script processed 11 α types and 6 γ types, listed below.
- The original analysis used the project's Python environment at `agy/py_check/.venv/bin/python`. It read the existing `final/an_*.json` files without restarting any integration.

## Additional results

The entries are contributions to LUH² in the units of [BR] Eq. (3.50). Each quoted error bound is the value returned by `summary2.py` under the assumption that errors in distinct coefficient terms do not cancel.

| Integral type | Library LUH² | Largest \|D\|/\|b\| (++ / +−) | LUH² error bound | Assessment |
|---|---:|---:|---:|---|
| `gamma_k1_c17_2_4_-1_z` (+− branch added) | 2171.7717 | 5.2e-10 / 9.5e-18 | 8.5e-13 | Passed |
| `gamma_k1_c17_2_3_0_z` | −1461.6679 | 2.5e-16 / 5.8e-18 | 4.6e-13 | Passed |
| `gamma_k1_c19_2_5_0_z` | 766.2260 | 2.0e-5 / 2.6e-7 | 3.0e-12 | Passed |
| `alpha_k1_c8_1_2_1_n` | −1116.9716 | 1.9e-18 / 8.9e-19 | 5.4e-20 | Passed |
| `alpha_k1_c9_1_3_1_n` | −1015.4634 | 8.5e-18 / 9.9e-18 | 8.7e-20 | Passed |
| `alpha_k1_c11_1_4_1_n` | 918.7528 | 1.0e-19 / 1.9e-5 | 3.8e-14 | Passed |
| `gamma_k1_c13_1_5_0_z` | −874.7926 | 1.0 / 2.3e-7 | Inconclusive (3.8e+11) | Unresolved |
| `alpha_k1_c5_0_5_1_w` | 806.1127 | 1.0 / 3.7e-15 | Inconclusive (71) | Unresolved |

For the additional types in this table, “passed” records an acceptable fit on each branch and a LUH² error bound at or below 3e-12. The largest relative discrepancy is taken over the selected fits at the available cutoffs $L$. The bound uses the most constraining $L$, as described in `summary2.py`.

For the two unresolved types, the difficulty occurred only on the ++ branch. The independent outer quadrature did not produce a satisfactory fit to the $\epsilon$ dependence. For example, for `alpha_k1_c5_0_5_1_w_pp` at $L=10^{20}$, the minimum residual was 9.31 and three bases were accepted. The fits could neither establish a discrepancy nor give a useful bound for these two types. On the +− branch, agreement with the library reached 2.3e-7 for the γ type and 3.7e-15 for the α type.

## Updated coverage of all accepted types

| Projection | Types | Sum of absolute library LUH² contributions | Lower bound on total absolute type weight | Coverage at that lower bound | Sum of LUH² error bounds |
|---|---:|---:|---:|---:|---:|
| α | 11 | 17499.67 | ≥ 31367 | ≈ 56% (previously 46%) | 1.6e-12 |
| γ | 6 | 11276.31 | ≥ 22311 | ≈ 51% (previously 31%) | 3.6e-11 |

- The α types were `c9_1_3_0_z`, `c12_1_5_0_z`, `c8_1_2_0_z`, `c14_2_2_0_z`, `c27_2_4_0_n` (k0), `c2_0_3_1_w`, `c27_2_4_0_y` (k0), `c9_1_3_1_y`, `c8_1_2_1_n`, `c9_1_3_1_n` and `c11_1_4_1_n`.
- The γ types were `c18_2_5_-1_z`, `c18_2_4_0_z`, `c10_1_3_0_z`, `c17_2_4_-1_z`, `c17_2_3_0_z` and `c19_2_5_0_z`.
- The denominators are the lower bounds on the sum of absolute type contributions in `numcheck/REPORT.md`. A larger actual denominator gives a smaller coverage fraction.
- Under the no-cancellation assumption, the aggregate error in LUH² from the checked types is below 1e-10 for both α and γ. The analysis gives no separate numerical bound for untested types.

## Conclusion

The checks found no discrepancy. For diagram (2a), Sec. 1 of `RESULT.md` gives $\alpha=-576$ and $\gamma=673/3$, including single-log contributions of $-1144/3$ and $845/3$, respectively. The coverage figures of 46% and 31% in Secs. 3 and 5 of that report were updated by this addendum to approximately 56% and 51%.
