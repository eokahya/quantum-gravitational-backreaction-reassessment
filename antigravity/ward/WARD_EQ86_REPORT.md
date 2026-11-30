# Single-component test of the two-leg Ward identity at one separated pair of points in Yeşilyurt–Tsamis–Woodard (`arXiv:2611.02120v1`), Eq. (86)

**Primary source.** B. Yeşilyurt, N. C. Tsamis and R. P. Woodard, *Dimensionally Regulated Graviton Self-Energy from Gravitons on de Sitter*, `arXiv:2611.02120v1` (abbreviated `YTW26`). The [v1 PDF](https://arxiv.org/pdf/2611.02120v1) is the edition transcribed here.

**Standalone verification script.** [verify_ward_ytw26_v1.py](verify_ward_ytw26_v1.py) requires only Python 3 and SymPy and has no dependencies on other project files.

---

## 1. Summary of results for the printed v1 tables and the proposed corrections

In units with $H = 1$, the selected pair of points is spacelike and lies away from coincidence and the light cone.
$$x = \left(-\tfrac{1}{2},\, 1,\, 0,\, 0\right), \qquad x' = (-1,\, 0,\, 0,\, 0) \qquad \Longrightarrow \qquad a = 2,\;\; a' = 1,\;\; \Delta x^2 = \tfrac{3}{4} > 0,$$
For the single free-index component $(\mu, \rho) = (0, 0)$, the normalized left-hand side of the two-leg Ward identity, Eq. (86), is
$$\mathcal{R}^{00}(x; x') \;\equiv\; \frac{\pi^4}{\kappa^2}\,\mathcal{W}^0_{\ \alpha\beta}(x)\,\mathcal{W}'^0_{\ \gamma\delta}(x')\,\Big(-i\big[{}^{\alpha\beta}\Sigma^{\gamma\delta}_{\mathrm{grav}}\big](x; x')\Big)$$
The calculation uses exact rational arithmetic. **The derivatives are evaluated symbolically before the coordinates are substituted.**

| Version | Coefficient of $\log^0$ (exact) | Coefficient of $\ln\!\big(\tfrac{3}{16}\big)$ (exact) | Numerical value (30 significant digits) | Eq. (86) satisfied ($=0$)? |
|---|---:|---:|---:|---|
| **Printed v1, reading A** (Table 7, row 18, $16(\dots)\partial^4 + 31\dots$) | $+\dfrac{10965700}{2187}$ | $-\dfrac{310672}{729}$ | $+5727.42241413430956921436358798$ | **No ($\neq 0$)** |
| **Printed v1, reading B** (Table 7, row 18, $16[(\dots)\partial^4 + 31\dots]$) | $-\dfrac{9401300}{2187}$ | $-\dfrac{310672}{729}$ | $-3585.33478751178096576506028033$ | **No ($\neq 0$)** |
| **Proposed corrected tables** (`decisive/A`, independent rows 18, 19 and 21 only) | **$0$** | **$0$** | **$0$** | **Yes ($= 0$, exactly)** |

For both readings of the brackets, the rational constant and the coefficient of $\ln(\tfrac{3}{16})$ are nonzero. By the Lindemann–Weierstrass theorem, $\ln(\tfrac{3}{16})$ is transcendental, so $1$ and $\ln(\tfrac{3}{16})$ are linearly independent over $\mathbb{Q}$. It follows **exactly** that $\mathcal{R}^{00}(x; x') \neq 0$ for the printed v1 total, independently of numerical rounding.

---

## 2. The full renormalized self-energy, local terms and the ghost contribution

### 2.1. The full renormalized result in the paper’s conclusions
In Sec. 6 (*Conclusions*, paper p. 36, PDF p. 37), `YTW26` describes the full renormalized graviton self-energy as follows.
> *"The final, fully renormalized result consists of the nonlocal contributions in Tables 6 and 7, plus the local contributions of Tables 8 and 11, and the important local logarithms terms on the second lines of expressions (103) and (104). This final result obeys the Ward identity (86)."*

### 2.2. Local terms that vanish away from coincidence ($x \neq x'$)
Each of the four additional contributions identified in the conclusions has an explicit factor of $i\delta^4(x - x')$ in the source and is supported only at coincidence ($x = x'$).

1. **Table 8** (paper p. 23, PDF p. 24) gives *“Coefficients of $[{}^{\mu\nu} D_i^{\rho\sigma}] i\delta^4(x - x')$ from the finite part of $L_{1b}$ and from $L_{1c}$”* in its caption. Equation (102) on the same page also displays the factor $i\delta^4(x - x')$.
2. **Table 11** (paper p. 27, PDF p. 28) labels its column *“Coefficient of $\frac{\kappa^2}{\pi^2}[{}^{\mu\nu} D_i^{\rho\sigma}] i\delta^4(x - x')$”*.
3. **The second line of Eq. (103)** (paper p. 24, PDF p. 25) contains
   $$+\frac{13\kappa^2}{2^6 \cdot 3^2 \cdot \pi^2}\,\mathcal{F}^{\mu\nu} \times \mathcal{F}'^{\rho\sigma}\left\{\ln\!\left(\frac{4\mu^2 a a'}{H^2}\right) i\delta^4(x - x')\right\}.$$
4. **The second line of Eq. (104)** (paper p. 24, PDF p. 25) contains
   $$+\frac{61\kappa^2}{2^6 \cdot 3 \cdot 5 \cdot \pi^2}\,\mathcal{C}^{\alpha\beta\gamma\delta\mu\nu} \times \mathcal{C}'_{\alpha\beta\gamma\delta}{}^{\rho\sigma}\left\{\ln\!\left(\frac{4\mu^2 a a'}{H^2}\right) i\delta^4(x - x')\right\}.$$

*(The primitive divergent contributions in Tables 2, 3 and 4 and the optional finite counterterm $\Delta\mathcal{L}_{\mathrm{Extra}}$ in Sec. 5, Table 13, likewise contain factors of $i\delta^D(x - x')$ or $i\delta^4(x - x')$.)* For a pair with $x \neq x'$, there is an open neighborhood disjoint from the diagonal $x = x'$. The distribution $\delta^4(x - x')$ and all of its finite-order derivatives vanish identically there. None of these local terms contributes at the chosen pair.

### 2.3. Counting the ghost contribution once
Section 3.4 of `YTW26` (paper p. 18, PDF p. 19) states:
> *"Tables 4, 6 and 7 list the total local and nonlocal 3-point contributions from ghost and graviton loops."*

Section 6 (*Conclusions*, p. 36) also identifies Tables 6 and 7 alone as the total nonlocal result. We infer that the separate ghost-loop contribution in Table 5 (paper p. 17, PDF p. 18) **is included** in that total. The calculation uses Tables 6 and 7 once.

Consequently, for $x \neq x'$ the full renormalized graviton self-energy is given by Eq. (30) (paper p. 6, PDF p. 7). This is the in-out kernel with the Feynman interval of Eq. (33). The causal in-in combination uses different scalar functions.
$$-i\big[{}^{\mu\nu}\Sigma^{\rho\sigma}_{\mathrm{grav}}\big](x; x')\Big|_{x \neq x'} = \kappa^2 \sum_{i=1}^{21} \Big[ C_{i2}(a, a', \partial)\, [{}^{\mu\nu} D_i^{\rho\sigma}]\, f_2(x - x') + C_{i3}(a, a', \partial)\, [{}^{\mu\nu} D_i^{\rho\sigma}]\, f_3(x - x') \Big],$$
Here Eq. (34) defines
$$f_2(x - x') \equiv \ln^2\!\left(\tfrac{1}{4} H^2 \Delta x^2\right), \qquad f_3(x - x') \equiv \ln\!\left(\tfrac{1}{4} H^2 \Delta x^2\right),$$
The coefficients $C_{i2}$ (Table 6) and $C_{i3}$ (Table 7) are expanded from 14 independent rows to 21 structures by the reflection rules in Eqs. (38)–(39) (paper p. 7, PDF p. 8).
$$C_{(i+1)j}(a, a', \partial) = s_i\, C_{ij}(a', a, -\partial), \qquad s_i = \begin{cases} +1, & i \in \{3, 7, 16\}, \\ -1, & i \in \{5, 10, 14, 19\}. \end{cases}$$
*(Tables 6 and 7 omit $i = 10$ and list $i = 11$. Inverting Eqs. (38)–(39) gives $C_{10,j}(a, a', \partial) = -C_{11,j}(a', a, -\partial)$.)*

---

## 3. Transcription of printed v1 Tables 1, 6 and 7

### 3.1. Table 1. The 21 basis tensor differential operators (paper p. 6, PDF p. 7)

| $i$ | $[{}^{\mu\nu} D_i^{\rho\sigma}]$ | $i$ | $[{}^{\mu\nu} D_i^{\rho\sigma}]$ | $i$ | $[{}^{\mu\nu} D_i^{\rho\sigma}]$ |
|---:|---|---:|---|---:|---|
| 1 | $\eta^{\mu\nu}\eta^{\rho\sigma}$ | 8 | $\partial^\mu\partial^\nu\eta^{\rho\sigma}$ | 15 | $\delta^{(\mu}_0\partial^{\nu)}\delta^\rho_0\delta^\sigma_0$ |
| 2 | $\eta^{\mu(\rho}\eta^{\sigma)\nu}$ | 9 | $\delta^{(\mu}_0\eta^{\nu)(\rho}\delta^{\sigma)}_0$ | 16 | $\delta^\mu_0\delta^\nu_0\partial^\rho\partial^\sigma$ |
| 3 | $\eta^{\mu\nu}\delta^\rho_0\delta^\sigma_0$ | 10 | $\delta^{(\mu}_0\eta^{\nu)(\rho}\partial^{\sigma)}$ | 17 | $\partial^\mu\partial^\nu\delta^\rho_0\delta^\sigma_0$ |
| 4 | $\delta^\mu_0\delta^\nu_0\eta^{\rho\sigma}$ | 11 | $\partial^{(\mu}\eta^{\nu)(\rho}\delta^{\sigma)}_0$ | 18 | $\delta^{(\mu}_0\partial^{\nu)}\delta^{(\rho}_0\partial^{\sigma)}$ |
| 5 | $\eta^{\mu\nu}\delta^{(\rho}_0\partial^{\sigma)}$ | 12 | $\partial^{(\mu}\eta^{\nu)(\rho}\partial^{\sigma)}$ | 19 | $\delta^{(\mu}_0\partial^{\nu)}\partial^\rho\partial^\sigma$ |
| 6 | $\delta^{(\mu}_0\partial^{\nu)}\eta^{\rho\sigma}$ | 13 | $\delta^\mu_0\delta^\nu_0\delta^\rho_0\delta^\sigma_0$ | 20 | $\partial^\mu\partial^\nu\delta^{(\rho}_0\partial^{\sigma)}$ |
| 7 | $\eta^{\mu\nu}\partial^\rho\partial^\sigma$ | 14 | $\delta^\mu_0\delta^\nu_0\delta^{(\rho}_0\partial^{\sigma)}$ | 21 | $\partial^\mu\partial^\nu\partial^\rho\partial^\sigma$ |

*(Symmetrization has unit weight, $A^{(\mu} B^{\nu)} \equiv \frac{1}{2}(A^\mu B^\nu + A^\nu B^\mu)$.)*

### 3.2. Table 6. Coefficients of $\kappa^2[{}^{\mu\nu}D_i^{\rho\sigma}]\ln^2(\frac{1}{4}H^2\Delta x^2)$ (printed v1, paper p. 19, PDF p. 20)

The original verification compared each row character by character with the image of PDF page 20 ([v1 PDF, page 20](https://arxiv.org/pdf/2611.02120v1#page=20)).

| $i$ | Printed v1 coefficient $C_{i2}(a, a', \partial)$ |
|---:|---|
| **1** | $\dfrac{10\big(161aa'H(a'-a)\partial_0 + 8(a^2-25aa'+a'^2)\partial_0^2 + 2aH^2a'(24a^2-37aa'+24a'^2)\big)H^2\partial^4 - 960a^2a'^2\big(a'H(3\partial_0+2aH)+(\partial_0-3aH)\partial_0\big)H^4\partial^2 + 5\big(30(a-a')\partial_0+(3a'+68a)a'H+3a^2H\big)H\partial^6 + 960a^2H^5a'^2\big((a-a')\partial_0+2aa'H\big)\partial_0^2 + 46\partial^8}{2^{13}\cdot 3\cdot 5\cdot \pi^4}$ |
| **2** | $\dfrac{-10\big(131aa'H(a-a')\partial_0 + 5(a^2+10aa'+a'^2)\partial_0^2 + 12aa'H^2(2a^2-17aa'+2a'^2)\big)H^2\partial^4 + 240aa'\big(4aa'H^2(a'-a)\partial_0 - H(a-2a')(2a-a')\partial_0^2 + (a'-a)\partial_0^3 + 8a^2a'^2H^3\big)H^3\partial^2 + 5H\big[8(a-a')\partial_0+Ha'(57a'-86a)+57a^2H\big]\partial^6 + 480a^2H^4a'^2\big[2Ha'(2\partial_0+3aH)-(\partial_0+4aH)\partial_0\big]\partial_0^2 + 61\partial^8}{2^{12}\cdot 3\cdot 5\cdot \pi^4}$ |
| **3** | $\dfrac{\big(-96aa'^2H^2((3a-2a')\partial_0+4aH(a'+a))\partial^2\partial_0 + 6aa'H(8(a-17a')\partial_0+a'H(4a'-165a)+16a^2H)\partial^4\big)H^2 + H^2\big(-192a^2a'^3H^3(2\partial_0+aH)\partial_0^2 + (11a^2-52aa'-179a'^2)\partial^6\big)}{2^{12}\cdot 3\cdot \pi^4}$ |
| **5** | $\dfrac{\big(+96a^2H^4a'^2(a'-a)\partial_0^2 + 2(26a'+3a)\partial^6\big)H + \big(96a^2a'^2H^3(\partial_0-aH) + H(4\partial_0(-2a^2+29aa'+19a'^2)+aHa'(125a-3a'))\partial^2\big)H\partial^2}{2^{11}\cdot 3\cdot \pi^4}$ |
| **7** | $\dfrac{5H\big(-2\partial_0(19a'+10a)+Ha'(61a'-52a)+7a^2H\big)\partial^4 + 480a^2a'^2H^5(a'-2a)\partial_0 + 960a^2a'^2H^4\partial^2 - 23\partial^6}{2^{12}\cdot 3\cdot 5\cdot \pi^4}$ |
| **9** | $\dfrac{\big(-2aa'H(70(a'-a)\partial_0+24a'^2H-265aa'H+24a^2H)\partial^2 + (31a^2-224aa'+31a'^2)\partial^4\big)H^2\partial^2 + 48a^2a'^2H^4(8aa'H^2-3\partial_0^2)\partial^2 + 576a^3H^6a'^3\partial_0^2}{2^{11}\cdot 3\cdot \pi^4}$ |
| **11** | $\dfrac{H\big(48aa'H^2(a'(4a^2H^2-2(\partial_0+2aH)\partial_0)+a(\partial_0+2aH)\partial_0)\partial^2 + 96a^2a'^2H^3(-Ha'+\partial_0+4aH)\partial_0^2\big) + \big(+2H((5a^2+64aa'-23a'^2)\partial_0+aa'H(93a-7a')) + (5a-13a')\partial^2\big)H\partial^4}{2^{11}\cdot 3\cdot \pi^4}$ |
| **12** | $-\dfrac{240aa'H^2\big(a'H(\partial_0+5aH)-(\partial_0+aH)\partial_0\big)\partial^2 + 240a^2a'^2H^4(2Ha'+\partial_0-2aH)\partial_0 + 61\partial^6 + 70\partial^4H\big(-a'(\partial_0+5aH)+4Ha'^2+a(\partial_0+4aH)\big)}{2^{11}\cdot 3\cdot 5\cdot \pi^4}$ |
| **13** | $\dfrac{aa'H^4\big(12aa'H(3(a-a')\partial_0+2aa'H)\partial^2 + 48a^2a'^2H^2\partial_0^2 - (a^2-39aa'+a'^2)\partial^4\big)}{2^8\cdot \pi^4}$ |
| **14** | $\dfrac{aa'H^3\big(-6aH(-9a'\partial_0+4a'^2H+4a\partial_0)\partial^2 - 48a^2a'H^2\partial_0^2 - (41a'+70a)\partial^4\big)}{2^8\cdot 3\cdot \pi^4}$ |
| **16** | $\dfrac{-24aa'\big(-a'(\partial_0+7aH)+2Ha'^2+a(3\partial_0+4aH)\big)H^3\partial^2 + \big(-48a^2H^2a'^2(-4Ha'+\partial_0+4aH)\partial_0 + (75a^2+52aa'-5a'^2)\partial^4\big)H^2}{2^{11}\cdot 3\cdot \pi^4}$ |
| **18** | $-\dfrac{\big[(16a^2+3aa'+16a'^2)H^2\partial^4 + 24aa'(a-a')H^3\partial_0\partial^2\big] + (aa')^2H^4\big[28\partial^2 + 52\partial_0^2 - 48(a-a')H\partial_0\big]}{2^9\cdot 3\cdot \pi^4}$ |
| **19** | $\dfrac{\big[(19a+6a')H\partial^4 - 24aa'H^2(\partial_0-a'H)\partial^2 + 24(aa')^2H^4\partial_0\big]}{2^{10}\cdot 3\cdot \pi^4}$ |
| **21** | $\dfrac{7\partial^4}{2^{10}\cdot \pi^4}$ |

### 3.3. Table 7. Coefficients of $\kappa^2[{}^{\mu\nu}D_i^{\rho\sigma}]\ln(\frac{1}{4}H^2\Delta x^2)$ (printed v1, paper p. 20, PDF p. 21)

The original verification compared each row character by character with the image of PDF page 21 ([v1 PDF, page 21](https://arxiv.org/pdf/2611.02120v1#page=21)).

| $i$ | Printed v1 coefficient $C_{i3}(a, a', \partial)$ |
|---:|---|
| **1** | $\dfrac{10H^2\big(257aa'H(a-a')\partial_0 - 2(4a^2-181aa'+4a'^2)\partial_0^2 + 2aa'(54a^2-125aa'+54a'^2)H^2\big)\partial^4 + 20aa'H^3\big(144aa'H^2(a-a')\partial_0 + H(108a^2+7aa'+108a'^2)\partial_0^2 + 61(a-a')\partial_0^3 + 144a^2a'^2H^3\big)\partial^2 - 5H\big(30(a-a')\partial_0+a'H(3a'-142a)+3a^2H\big)\partial^6 + 40a^2a'^2H^4\big(48Ha'(aH-\partial_0)+\partial_0(29\partial_0+48aH)\big)\partial_0^2 - 46\partial^8}{2^{12}\cdot 3\cdot 5\cdot \pi^4}$ |
| **2** | $-\dfrac{10H^2\big(122aa'H(a'-a)\partial_0 + (-5a^2+72aa'-5a'^2)\partial_0^2 + aa'H^2(36a^2+41aa'+36a'^2)\big)\partial^4 + 20aa'H^3\big(144aH^2a'(a-a')\partial_0 - 3H(4a^2-11aa'+4a'^2)\partial_0^2 + 4(a-a')\partial_0^3 + 168a^2a'^2H^3\big)\partial^2 + 5H\big(8(a-a')\partial_0+a'H(57a'+50a)+57a^2H\big)\partial^6 + 40a^2a'^2H^4\big(24H(a-a')\partial_0+72aa'H^2+11\partial_0^2\big)\partial_0^2 + 61\partial^8}{2^{11}\cdot 3\cdot 5\cdot \pi^4}$ |
| **3** | $\dfrac{H^2\big(8aa'^2H^2(12a'(a^2H^2-4\partial_0^2)+a(79\partial_0+156aH)\partial_0)\partial^2 + 2aa'(21H\partial_0(18a'+a)+4H^2a'(24a'+101a)+18\partial_0^2)\partial^4 + 192a^2a'^3H^3(\partial_0+aH)\partial_0^2 + (-11a^2+199aa'+179a'^2)\partial^6\big)}{2^{11}\cdot 3\cdot \pi^4}$ |
| **5** | $\dfrac{2aa'H^3\big(H(-60a^2+139aa'-108a'^2)\partial_0+(7a'-31a)\partial_0^2+48a^2a'H^2\big)\partial^2 - 4a^2a'^2H^4\big(48H(a-2a')+11\partial_0\big)\partial_0^2 + \big(-H^2(4(-2a^2+62aa'+19a'^2)\partial_0+15aa'H(4a'+9a)) - 2H(26a'+3a)\partial^2\big)\partial^4}{2^{10}\cdot 3\cdot \pi^4}$ |
| **7** | $-\dfrac{10aa'H^2\big(8H(3a-2a')\partial_0+H^2(72a^2-91aa'+108a'^2)-2\partial_0^2\big)\partial^2 + 5H\big(-2(19a'+10a)\partial_0+a'H(61a'+41a)+7a^2H\big)\partial^4 + 20a^2a'^2H^4\big(48H(a-2a')+29\partial_0\big)\partial_0 - 23\partial^6}{2^{11}\cdot 3\cdot 5\cdot \pi^4}$ |
| **9** | $\dfrac{H^2\big(2aa'(117H(a'-a)\partial_0+H^2(36a^2-103aa'+36a'^2)-72\partial_0^2)\partial^4 + 4a^2a'^2H^2(204H(a'-a)\partial_0-168aa'H^2+91\partial_0^2)\partial^2 - 576a^3a'^3H^4\partial_0^2 + (-31a^2+12aa'-31a'^2)\partial^6\big)}{2^{10}\cdot 3\cdot \pi^4}$ |
| **11** | $\dfrac{H\big(-8aa'H^2(3H(2a^2+3aa'-7a'^2)\partial_0-(11a'+2a)\partial_0^2+30a^2a'H^2)\partial^2 + 2H(2aa'(8\partial_0-51aH)+a'^2(23\partial_0+64aH)-5a^2\partial_0)\partial^4 + 8a^2H^3a'^2\partial_0^2(-36Ha'+11\partial_0+24aH) + \partial^6(13a'-5a)\big)}{2^{10}\cdot 3\cdot \pi^4}$ |
| **12** | $\dfrac{20aa'H^2\big(11H(a'-a)\partial_0+42H^2(a^2-aa'+a'^2)-5\partial_0^2\big)\partial^2 + 10H\big(7(a-a')\partial_0+4H(7a^2+4aa'+7a'^2)\big)\partial^4 + 240a^2a'^2H^4(-6Ha'+\partial_0+6aH)\partial_0 + 61\partial^6}{2^{10}\cdot 3\cdot 5\cdot \pi^4}$ |
| **13** | $\dfrac{aa'H^2\big(-168aa'H^3(3(a-a')\partial_0+2aa'H)\partial^2 + H(9(a'-a)\partial_0+2a'H(42a'-155a)+84a^2H)\partial^4 - 96a^2a'^2H^4\partial_0^2 - 18\partial^6\big)}{2^9\cdot 3\cdot \pi^4}$ |
| **14** | $\dfrac{aa'H^2\big(6aH^2(3(4a-7a')\partial_0+4a'H(5a'-3a))\partial^2 + (146Ha'+237aH+36\partial_0)\partial^4 - 96a^2a'H^3\partial_0^2\big)}{2^9\cdot 3\cdot \pi^4}$ |
| **16** | $\dfrac{2aa'H^3\big(4a'\partial_0+26a\partial_0-59aa'H+12a'^2H+24a^2H\big)\partial^2 + H^2\big(-4a^2H^2a'^2(24H(a-a')+11\partial_0)\partial_0 + (-75a^2-112aa'+5a'^2)\partial^4\big)}{2^{10}\cdot 3\cdot \pi^4}$ |
| **18** | $\dfrac{16(2a^2-aa'+2a'^2)H^2\partial^4 + 31aa'(a-a')H^3\partial_0\partial^2\big] - aa'H^4\big[(42a^2-73aa'+42a'^2)\partial^2 + 52aa'\partial_0^2 - 48aa'(a-a')H\partial_0\big]}{2^8\cdot 3\cdot \pi^4}$ *(unmatched `]`)* |
| **19** | $-\dfrac{\big[19a+6a')H\partial^4 + 6aa'H^2(\partial_0+aH)\partial^2 + 24(aa')^2H^4\partial_0\big]}{2^9\cdot 3\cdot \pi^4}$ *(mismatched `[... )`)* |
| **21** | $-\dfrac{7\partial^4}{2^9\cdot \pi^4}$ |

> **Unmatched bracket in Table 7, row 18.** On PDF page 21 the first fraction in row 18 has the numerator $16(2a^2-aa'+2a'^2)H^2\partial^4 + 31aa'(a-a')H^3\partial_0\partial^2]$. It contains a closing `]` and no opening `[`. Since $\partial^4 f_3 = 16\pi^2 i\delta^4(x-x') = 0$ at $x \neq x'$, the first term vanishes at separated points. The second derivative expression satisfies $\partial_0\partial^2 f_3 \neq 0$, so it matters whether the factor $16$ also multiplies $31$. The calculation tests **both readings** separately (coefficient in `reading A`, $31$, and in `reading B`, $16\times 31 = 496$).

---

## 4. Equations (84)–(86), sign conventions and differentiation before coordinate substitution

### 4.1. The Ward operator and the two-leg identity
On paper p. 21 (PDF p. 22, [v1 PDF, page 22](https://arxiv.org/pdf/2611.02120v1#page=22)), `YTW26` gives the Ward operator and the two-leg Ward identity as follows, with the trace indices interpreted as explained below.
$$\mathcal{W}^\mu_{\ \alpha\beta}(x) \equiv \delta^\mu_{(\alpha}\partial_{\beta)} + a H \delta^\mu_0 \eta_{\alpha\beta} \qquad \text{(Eq. (84))},$$
$$\mathcal{W}^\mu_{\ \alpha\beta}(x) \times \mathcal{W}'^\rho_{\ \gamma\delta}(x') \times \Big(-i\big[{}^{\alpha\beta}\Sigma^{\gamma\delta}_{\mathrm{grav}}\big](x; x')\Big) = 0 \qquad \text{(Eq. (86))}.$$

> **Trace indices in Eq. (84).** The final term on PDF p. 22 is printed as $+ a H \delta^\mu_0 \eta_{\mu\nu}$. The free and contracted indices on the left-hand side, $\mathcal{W}^\mu_{\ \alpha\beta}$, require the trace metric on the two contracted indices. Integration by parts in the linearized diffeomorphism $\delta h_{\alpha\beta} = 2\partial_{(\alpha}\xi_{\beta)} + 2aH\eta_{\alpha\beta}\xi^0$, with $\xi^0 = -\delta^\mu_0\xi_\mu$, likewise gives $\eta_{\alpha\beta}$ and the positive sign in `$+ a H \delta^\mu_0 \eta_{\alpha\beta}$`.

### 4.2. Indices, metric, scale factors and operator ordering
- **Metric and raised derivatives.** With $\eta_{\mu\nu} = \eta^{\mu\nu} = \mathrm{diag}(-1, +1, +1, +1)$ we have $\partial^0 = -\partial_0$, $\partial^k = +\partial_k$ ($k=1,2,3$) and $\partial^2 \equiv \eta^{\alpha\beta}\partial_\alpha\partial_\beta = -\partial_0^2 + \nabla^2$.
- **Conformal time and scale factors.** From $a(\eta) = -1/(H\eta)$ and $a'(\eta') = -1/(H\eta')$ for $\eta, \eta' < 0$, it follows that
  $$\partial_0 a = +a^2 H, \qquad \partial'_0 a' = +a'^2 H, \qquad \partial_k a = \partial'_k a' = 0.$$
- **Internal derivatives** (`YTW26`, p. 7, below Eq. (36)). *“The factors within the various $C_{ij}(a, a', \partial)$ have any derivatives standing to the right, so that they can be reflected (31).”* In $-i[{}^{\alpha\beta}\Sigma^{\gamma\delta}]$ all factors of $a, a'$ stand **to the left** of every internal derivative. The internal $\partial_0, \partial^2$ and tensor-operator $[{}^{\alpha\beta}D_i^{\gamma\delta}]$ derivatives act only on $f_j(x - x')$.
- **Outer Ward operators.** The operators $\mathcal{W}^\mu_{\ \alpha\beta}(x)$ and $\mathcal{W}'^\rho_{\ \gamma\delta}(x')$ act **from the left** on the entire kernel $-i[{}^{\alpha\beta}\Sigma^{\gamma\delta}](x; x')$. For a term $P(a, a', \partial) f_j(x - x')$ with $a, a'$ ordered to the left, the product rule and Eq. (31), $\partial'_\delta f_j = -\partial_\delta f_j$, give the following **symbolic** action of the outer derivatives.
  $$\hat{\partial}_\beta\big[P\big] = \partial_\beta \cdot P + \delta^0_\beta\, a^2 H \frac{\partial P}{\partial a}, \qquad \hat{\partial}'_\delta\big[P\big] = -\partial_\delta \cdot P + \delta^0_\delta\, a'^2 H \frac{\partial P}{\partial a'}.$$
  The operators $[{}^{\alpha\beta}D_i^{\gamma\delta}]$ are symmetric under both $(\alpha\leftrightarrow\beta)$ and $(\gamma\leftrightarrow\delta)$. The symmetrized contractions therefore reduce to $\delta^\mu_{(\alpha}\hat{\partial}_{\beta)} P^{\alpha\beta} = \sum_{\beta=0}^3 \hat{\partial}_\beta P^{\mu\beta}$ and $\delta^\rho_{(\gamma}\hat{\partial}'_{\delta)} Q^{\gamma\delta} = \sum_{\delta=0}^3 \hat{\partial}'_\delta Q^{\rho\delta}$. The two operators act on different coordinates and commute ($\mathcal{W}(x)\mathcal{W}'(x') = \mathcal{W}'(x')\mathcal{W}(x)$).
- **Symbolic differentiation, coordinate substitution and an eight-coordinate cross-check.** For each row $i = 1,\dots,21$, the script first constructs the symbolic differential polynomial $P_{i,j}^{(\mu,\rho)}(a, a', \partial_0, \partial_1, \partial_2, \partial_3)$. It then substitutes the values of $a, a'$ and evaluates the derivatives of $f_2, f_3$ from an exact rational multivariate Taylor expansion through total degree ten. An internal check compares this calculation with direct differentiation of a test polynomial acting on $D_{18}$ in the eight coordinates $(x^0,\dots,x^3, x'^0,\dots,x'^3)$ using `sympy.diff`. The two methods give the same exact rational value (`-4149248/243`). The script also verifies the reflection rules of Eqs. (38)–(39) on every self-reflecting row of Tables 6 and 7 ($i \in \{1,2,9,12,13,18,21\}$) and checks the differential identities (35a), (36a) and (36b). *For Eq. (35b), direct differentiation gives $-4\partial_0\partial^2 f_3$ in place of the printed $-2\partial_0\partial^2 f_3$. This internal observation is independent of the Ward calculation, which does not use Eq. (35b).*

---

## 5. The point pair, free indices and regularity of the test

- **Units.** We set $H = 1$. By dimensional analysis each term scales as $\kappa^2 H^{10}/\pi^4$. To restore $H$ at fixed dimensionless coordinates, multiply the reported result by $H^{10}$.
- **Coordinates**
  $$x^\mu = \left(-\tfrac{1}{2},\, 1,\, 0,\, 0\right), \qquad x'^\mu = (-1,\, 0,\, 0,\, 0).$$
- **Derived quantities**
  $$a = -\frac{1}{H\eta} = 2, \qquad a' = -\frac{1}{H\eta'} = 1, \qquad \Delta x^\mu = x^\mu - x'^\mu = \left(\tfrac{1}{2},\, 1,\, 0,\, 0\right),$$
  $$\Delta x^2 = |\Delta\vec x|^2 - (\Delta\eta)^2 = 1^2 - \left(\tfrac{1}{2}\right)^2 = \frac{3}{4} > 0, \qquad \frac{1}{4}H^2\Delta x^2 = \frac{3}{16}.$$
- **Free-index component.** $(\mu, \rho) = (0, 0)$.
- **Regularity and choice of component**
  1. $x \neq x'$, with both $\Delta\eta = 1/2 \neq 0$ and $|\Delta\vec x| = 1 \neq 0$. All coincidence-supported $\delta^4(x - x')$ terms vanish identically in an open neighborhood of this pair.
  2. The separation is strictly spacelike ($\Delta x^2 = 3/4 > 0$) and lies off the light cone ($\Delta x^2 = 0$). The $-i\varepsilon$ prescription in Eq. (33) can therefore be dropped here. The functions $f_2(x - x'), f_3(x - x')$ are real analytic, hence $C^\infty$, in this neighborhood.
  3. Both $\eta = -1/2 < 0$ and $\eta' = -1 < 0$ lie in the de Sitter Poincaré patch ($a = 2 > 0, a' = 1 > 0$). Since $a \neq a'$, antisymmetric terms proportional to $(a - a')$ are not accidentally suppressed.
  4. Since $\frac{1}{4}H^2\Delta x^2 = \frac{3}{16} \neq 1$, the logarithm $\ln(\frac{3}{16}) \approx -1.6739764336$ is nonzero and transcendental.
  5. Choosing $(\mu, \rho) = (0, 0)$ tests all four terms in the product of Ward operators in Eq. (86) simultaneously: $\partial_\beta\partial'_\delta$, $aH\eta_{\alpha\beta}\partial'_\delta$, $a'H\eta_{\gamma\delta}\partial_\beta$ and $aa'H^2\eta_{\alpha\beta}\eta_{\gamma\delta}$.

---

## 6. Exact rational contributions by row for printed v1 and the proposed corrected tables

The table gives the **exact rational** coefficients contributed by each basis structure $i = 1,\dots,21$ to $\mathcal{R}^{00}(x; x')$, with the factor $\kappa^2/\pi^4$ divided out. In the two-leg expression each surviving differential term from Table 7 ($f_3 = \ln(\tfrac{1}{4}H^2\Delta x^2)$) differentiates the logarithm at least twice. Its $\log^1$ coefficient vanishes in every row. The entire $\log^1$ column therefore comes from Table 6 ($f_2 = \ln^2$).

### 6.1. Printed v1, reading A, with reading B shown separately for row 18

| $i$ | Table 6 ($\log^0$) | Table 6 ($\log^1$) | Table 7 ($\log^0$) | Row total ($\log^0$) | Row total ($\log^1$) |
|---:|---:|---:|---:|---:|---:|
| 1 | $-3973396/3645$ | $7408/81$ | $-447538/729$ | $-2070362/1215$ | $7408/81$ |
| 2 | $-302056/729$ | $-12388/81$ | $-225572/729$ | $-175876/243$ | $-12388/81$ |
| 3 | $55276/243$ | $-6824/81$ | $89288/243$ | $48188/81$ | $-6824/81$ |
| 4 (reflected from 3) | $100900/243$ | $-2288/81$ | $-133192/243$ | $-1196/9$ | $-2288/81$ |
| 5 | $767384/729$ | $-6736/81$ | $164656/729$ | $34520/27$ | $-6736/81$ |
| 6 (reflected from 5) | $2712620/729$ | $-31756/81$ | $-486008/729$ | $742204/243$ | $-31756/81$ |
| 7 | $-1043212/3645$ | $-244/27$ | $26306/729$ | $-33766/135$ | $-244/27$ |
| 8 (reflected from 7) | $-494816/729$ | $4592/27$ | $244424/729$ | $-83464/243$ | $4592/27$ |
| 9 | $556/9$ | $-3224/9$ | $3556/9$ | $4112/9$ | $-3224/9$ |
| 10 (reflected from 11) | $-522160/729$ | $-27448/243$ | $624232/729$ | $34024/243$ | $-27448/243$ |
| 11 | $-255712/729$ | $173312/243$ | $408796/729$ | $51028/243$ | $173312/243$ |
| 12 | $492188/3645$ | $117652/243$ | $-293528/729$ | $-975452/3645$ | $117652/243$ |
| 13 | $944/3$ | $-1216/9$ | $11744/27$ | $20240/27$ | $-1216/9$ |
| 14 | $76160/243$ | $31760/81$ | $37484/81$ | $188612/243$ | $31760/81$ |
| 15 (reflected from 14) | $-288592/243$ | $27152/81$ | $-39316/81$ | $-406540/243$ | $27152/81$ |
| 16 | $-306800/243$ | $-5072/27$ | $18268/243$ | $-288532/243$ | $-5072/27$ |
| 17 (reflected from 16) | $90592/243$ | $-9584/27$ | $-35060/243$ | $55532/243$ | $-9584/27$ |
| **18 (reading A)** | $-556616/2187$ | $-81112/729$ | $-29012/27$ | $-2906588/2187$ | $-81112/729$ |
| *18 (reading B)* | *$-556616/2187$* | *$-81112/729$* | *$-2524108/243$* | *$-23273588/2187$* | *$-81112/729$* |
| **19** | $-200624/729$ | $47008/243$ | $18448/243$ | $-145280/729$ | $47008/243$ |
| **20 (reflected from 19)** | $117040/729$ | $-193376/243$ | $3136/243$ | $126448/729$ | $-193376/243$ |
| **21** | $1254400/243$ | $0$ | $0$ | $1254400/243$ | $0$ |
| **Total (reading A)** | — | — | — | **$+10965700/2187$** | **$-310672/729$** |
| **Total (reading B)** | — | — | — | **$-9401300/2187$** | **$-310672/729$** |

**Exact results for printed v1**
- **Reading A**
  $$\mathcal{R}^{00}_{\mathrm{v1,A}}\!\left(x; x'\right) = \frac{10965700}{2187} - \frac{310672}{729}\ln\!\left(\frac{3}{16}\right) \approx +5727.42241413430956921436358798 \neq 0.$$
  *(Here $+\frac{10965700}{2187} \approx +5014.0375$ and $-\frac{310672}{729}\ln(\frac{3}{16}) \approx +713.3849$ have the same sign.)*
- **Reading B (`16[...]`)**
  $$\mathcal{R}^{00}_{\mathrm{v1,B}}\!\left(x; x'\right) = -\frac{9401300}{2187} - \frac{310672}{729}\ln\!\left(\frac{3}{16}\right) \approx -3585.33478751178096576506028033 \neq 0.$$

### 6.2. Comparison with the proposed corrected tables (`decisive/A`)
Section 3.2 of `decisive/A/RESULT.md` proposes changes to just three independent rows, **18, 19 and 21**. Rows $i = 1,\dots,17$ are **identical** to printed v1.
- **Row 21 (Tables 6 and 7).** Add the proposed missing factor of `5` to the denominators, giving $\frac{7\partial^4}{2^{10}\pi^4} \to \frac{7\partial^4}{2^{10}\cdot 5\cdot\pi^4}$ and $-\frac{7\partial^4}{2^9\pi^4} \to -\frac{7\partial^4}{2^9\cdot 5\cdot\pi^4}$.
- **Row 19 (Table 7).** In the row with the mismatched delimiters `[19a+6a')`, make the replacement $-6aa'H^2(\partial_0+aH)\partial^2 \to -6aa'H^2(-2\partial_0+aH+3a'H)\partial^2$. Reflection also changes row 20.
- **Row 18 (Table 6).** Make the replacements $-(16a^2+3aa'+16a'^2)H^2\partial^4 \to -(16a^2+57aa'+16a'^2)H^2\partial^4$ and $-(aa')^2H^4(28\partial^2+52\partial_0^2-48(a-a')H\partial_0) \to -(aa')^2H^4(60\partial^2+24\partial_0^2-24(a-a')H\partial_0)$.
- **Row 18 (Table 7).** Make the replacements $+31aa'(a-a')H^3\partial_0\partial^2 \to +17aa'(a-a')H^3\partial_0\partial^2$ and $-aa'H^4[(42a^2-73aa'+42a'^2)\partial^2+52aa'\partial_0^2-48aa'(a-a')H\partial_0] \to -aa'H^4[(-42a^2+37aa'-42a'^2)\partial^2+26aa'\partial_0^2-72aa'(a-a')H\partial_0]$.

At the same point pair ($x = (-\tfrac{1}{2}, 1, 0, 0),\, x' = (-1, 0, 0, 0)$) and for the same component $(\mu,\rho) = (0,0)$, the four affected rows and the full sum are as follows.

| $i$ | Printed v1 (reading A) ($\log^0$, $\log^1$) | Proposed correction (`FIXED`) ($\log^0$, $\log^1$) | Difference, printed A $-$ corrected |
|---:|---:|---:|---:|
| $1,\dots,17$ (subtotal) | $\left(+\dfrac{879728}{729},\; +\dfrac{69848}{243}\right)$ | $\left(+\dfrac{879728}{729},\; +\dfrac{69848}{243}\right)$ | $(0,\; 0)$ |
| **18** | $\left(-\dfrac{2906588}{2187},\; -\dfrac{81112}{729}\right)$ | $\left(-\dfrac{1876336}{729},\; +\dfrac{76520}{243}\right)$ | $\left(+\dfrac{2722420}{2187},\; -\dfrac{310672}{729}\right)$ |
| **19** | $\left(-\dfrac{145280}{729},\; +\dfrac{47008}{243}\right)$ | $\left(-\dfrac{249968}{729},\; +\dfrac{47008}{243}\right)$ | $\left(+\dfrac{11632}{81},\; 0\right)$ |
| **20 (reflected from 19)** | $\left(+\dfrac{126448}{729},\; -\dfrac{193376}{243}\right)$ | $\left(+\dfrac{493936}{729},\; -\dfrac{193376}{243}\right)$ | $\left(-\dfrac{40832}{81},\; 0\right)$ |
| **21** | $\left(+\dfrac{1254400}{243},\; 0\right)$ | $\left(+\dfrac{250880}{243},\; 0\right)$ | $\left(+\dfrac{1003520}{243},\; 0\right)$ |
| **Total (21 rows)** | **$\left(+\dfrac{10965700}{2187},\; -\dfrac{310672}{729}\right)$** | **$(0,\; 0)$** | **$\left(+\dfrac{10965700}{2187},\; -\dfrac{310672}{729}\right)$** |

*(The same standalone script was also used to check the pair from the earlier `decisive/A` calculation, $x = (-\tfrac{1}{3}, 2, 1, 3),\, x' = (-\tfrac{1}{5}, 0, 0, 0)$, for which $a=3, a'=5, \Delta x^2 = 3146/225$. The printed results are $\mathcal{R}^{00} \approx +33.5026845477 \neq 0$ for reading A and $\mathcal{R}^{00} \approx +27.9516954559 \neq 0$ for reading B. The proposed corrected tables give exactly $0 + 0\cdot\ln(1573/450) = 0$.)*

---

## 7. Reproducing the calculation

Run the standalone script from this directory.
```bash
python3 verify_ward_ytw26_v1.py
```


---

## 8. Scope of the finding

The symbolically verified, exact nonzero residual at a separated spacelike pair ($x \neq x'$, $\Delta x^2 > 0$) is a counterexample to the claim that the total self-energy as printed in `arXiv:2611.02120v1` (Tables 6 and 7) satisfies Eq. (86). The local terms supported only at coincidence ($x = x'$), proportional to $\delta^4(x - x')$ in Tables 8 and 11 and on the second lines of Eqs. (103)–(104), cannot cancel a residual at this pair. Agreement of the proposed correction at the tested pairs does not establish its uniqueness. This test makes no direct determination about the authors’ unpublished calculations or the coefficient of the two-loop `(2a)` diagram.
