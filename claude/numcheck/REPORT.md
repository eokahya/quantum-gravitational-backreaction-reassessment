# Implementation B, step 7 — Independent numerical check of the time integral for the single-log part of (2a)

## Method

- **Integrand.** For each master-integral type and contour branch, `pertype_lib.wl` ran the same library calculation used in production. This comprised `Spatial.wl`, `timeIntegrandVar` from `Assemble333`, and `innerIntegrate2` from `TimeIntegrals2`. It exported the integrand `f(al,be)`, the inner integral `g(vv)`, and the library time integral $T$. Summing the types reproduced the production chunks exactly through all retained log degrees $\geq 2$, with difference zero.
- **Inner integral $g$.** `inner_check.wl` checked 22 branch cases using `NIntegrate`, with relative differences at or below 2e-10. The separate quadrature in `test_g.py` checked `alpha_k1_c9_1_3_0_z_pp` at seven points, with relative differences from 1e-26 down to 1e-30.
- **Outer time integral.** `numeval.py` and `numT.py` used an independent Gauss–Legendre quadrature without the production integration library. The standard calculation used 130 decimal digits and 96 nodes. Where needed, the higher-precision calculation used 200 digits and 160 nodes. The standard grid comprised 45 values of $\epsilon$ from $10^{-5.5}$ to $10^{-11}$, and the higher-precision grid comprised 57 values from $10^{-5}$ to $10^{-12}$. The cutoffs were $L=10^{16}$ and $10^{20}$, with a range from $10^{16}$ to $10^{28}$ for `c9_1_3_0_z`.
- **Fit in $\epsilon$.** `final/analyze2.py` used about 85 candidate bases. The comparison used the full-mode library result for $T$, including all terms in `Lam^q`. For each logarithmic coefficient, $D_k=b_k(\mathrm{numerical})-b_k(\mathrm{library})$. The fast and full modes gave exactly equal terms of degree $\geq 2$, with difference zero.
- **Dependence on $u$.** `final/homog2.wl` verified that $f$ is exactly homogeneous. `final/hom_lib.wl` verified exact shift invariance of the $u^D\Lambda^0$ polynomial in the library result. A direct test at $u=10^{-3}$ used `final/numT_u.py` and `analyze_u.py` for `c9_1_3_0_z_pp` at $L=10^{13},10^{17}$. It gave $|D_0|/|b_0|\simeq 2\times10^{-17}$ and $|D_2|/|b_2|\simeq 2\times10^{-22}$.
- **Error bound.** With $s=\ln L$, `final/summary2.py` used $|\delta c_{kj}|\leq\min_L[(|D_k|+\mathrm{unc}_k)/s^j]$. This bound assumes no cancellations among coefficient errors. The weights used to convert them to a LUH² contribution come from `contrib_from_Pi`.

## Discrepancies in the first numerical pass

- For γ type `c18_2_5_-1_z`, the initial difference was purely imaginary. The fit basis lacked terms of the form $\epsilon^m\ln^3\epsilon$. With the enlarged basis, the relative difference was 1e-15.
- For α type `c12_1_5_0_z_pp`, 130 decimal digits were insufficient for the quadrature because $T$ was of order $10^{113}$. With 200 digits, $|D|/|b|\leq 5\times10^{-17}$.
- For γ type `c18_2_4_0_z` at $L=10^{24}$, a 23-point fit was insufficient. At $L=10^{16}$ and $10^{20}$, the relative difference was 1e-16.
- The earlier `summary.py` omitted the `Lam^q` terms. `summary2.py` includes them. The original report traced all first-pass differences to the numerical comparison.

## Results

The table gives the coefficient of LUH² in the units of [BR] Eq. (3.50). The final column bounds the error contributed by each checked type.

| Integral type | Library LUH² | Maximum \|D\|/\|b\| | LUH² error bound |
|---|---:|---:|---:|
| `alpha_k1_c9_1_3_0_z` | −4642.7133 | 1e-16 (four cutoffs) | < 1e-10 |
| `alpha_k1_c12_1_5_0_z` | 2873.7776 | 5e-17 (higher precision) | < 1e-10 |
| `alpha_k1_c8_1_2_0_z` | 1766.2614 | 4e-15 | 7e-17 |
| `alpha_k1_c14_2_2_0_z` | −1633.2898 | 1e-18 | 3e-20 |
| `alpha_k0_c27_2_4_0_n` | −1215.6081 | 2e-18 | 2e-19 |
| `alpha_k1_c2_0_3_1_w` | −1208.4777 | 3e-16 | 2e-16 |
| `alpha_k0_c27_2_4_0_y` | −554.3919 | 5e-16 | 1e-12 |
| `alpha_k1_c9_1_3_1_y` | 553.9634 | 3e-16 | 4e-13 |
| `gamma_k1_c18_2_5_-1_z` | −3384.7249 | 4e-15 (higher precision, one cutoff) | 3e-11 |
| `gamma_k1_c18_2_4_0_z` | 1815.3066 | 2e-16 | 8e-13 |
| `gamma_k1_c10_1_3_0_z` | 1676.6163 | 7e-16 | 2e-17 |
| `gamma_k1_c17_2_4_-1_z` (++ branch only) | 2171.7717 | 2e-16 | +− branch still running |

## Coverage and limits at the time of this report

- The single-log sector of the production calculation gave LUH² coefficients $\alpha=-1144/3$ and $\gamma=845/3$. The transcendental terms in the individual type contributions cancelled exactly in the sums.
- The total absolute type weights were bounded below by 31367 for α and 22311 for γ. The checked absolute weights were 14448.5 (46%) and 6876.6 (31%), respectively, using those lower bounds as denominators. Completing the +− branch of `c17_2_4_-1_z` was expected to bring the γ figure to 40%. Further integrations were still running when the report was written. Their analyses are recorded in `final/analyze2_new.log` and can be included with `final/summary2.py`.
- Under the no-cancellation assumption, the sum of the error bounds from the checked types was below 1e-9 for the α and γ LUH² coefficients. The unchecked types had no independent numerical bound. The report records that the integration code was validated on 12 distinct structures at relative accuracy of 1e-14. Extending that accuracy to the remaining types was an assumption. The check found no discrepancy.
