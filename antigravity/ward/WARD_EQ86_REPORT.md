# Yeşilyurt–Tsamis–Woodard (`arXiv:2611.02120v1`) Denklem (86) İki Uçlu Ward Özdeşliğinin Tek Ayrık Nokta ve Tek Bileşen Denetimi

**Kaynak birincil makale:** B. Yeşilyurt, N. C. Tsamis ve R. P. Woodard, *Dimensionally Regulated Graviton Self-Energy from Gravitons on de Sitter*, `arXiv:2611.02120v1` (`YTW26`, proje içi yerel kopya: [2611.02120v1-2.pdf](https://arxiv.org/pdf/2611.02120v1)).  
**Bağımsız çalıştırılabilir betik:** [verify_ward_ytw26_v1.py](verify_ward_ytw26_v1.py) (proje dosyalarına sıfır bağımlılık; yalnız Python 3 + SymPy gerektirir).

---

## 1. Özet Hüküm (Önce Basılı v1, Sonra Düzeltme Karşılaştırması)

Seçilen düzenli, uzay-benzeri, çakışma ve ışık konisi dışındaki nokta çiftinde ($H = 1$ birimlerinde)
$$x = \left(-\tfrac{1}{2},\, 1,\, 0,\, 0\right), \qquad x' = (-1,\, 0,\, 0,\, 0) \qquad \Longrightarrow \qquad a = 2,\;\; a' = 1,\;\; \Delta x^2 = \tfrac{3}{4} > 0,$$
tek serbest indis bileşeni $(\mu, \rho) = (0, 0)$ için iki uçlu Ward özdeşliğinin (Denklem (86)) sol tarafı
$$\mathcal{R}^{00}(x; x') \;\equiv\; \frac{\pi^4}{\kappa^2}\,\mathcal{W}^0_{\ \alpha\beta}(x)\,\mathcal{W}'^0_{\ \gamma\delta}(x')\,\Big(-i\big[{}^{\alpha\beta}\Sigma^{\gamma\delta}_{\mathrm{grav}}\big](x; x')\Big)$$
**önce türevler sembolik olarak alınıp sonra nokta yerine konularak** kesin rasyonel aritmetikle hesaplanmıştır. Sonuçlar yan yana şöyledir:

| Sürüm | $\log^0$ katsayısı (kesin) | $\ln\!\big(\tfrac{3}{16}\big)$ katsayısı (kesin) | Sayısal değer (30 basamak) | Denklem (86) ($=0$?) |
|---|---:|---:|---:|---|
| **Basılı v1 — Okuma A** (Tablo 7 Satır 18: $16(\dots)\partial^4 + 31\dots$) | $+\dfrac{10965700}{2187}$ | $-\dfrac{310672}{729}$ | $+5727.42241413430956921436358798$ | **HAYIR ($\neq 0$)** |
| **Basılı v1 — Okuma B** (Tablo 7 Satır 18: $16[(\dots)\partial^4 + 31\dots]$) | $-\dfrac{9401300}{2187}$ | $-\dfrac{310672}{729}$ | $-3585.33478751178096576506028033$ | **HAYIR ($\neq 0$)** |
| **Önerilen Düzeltilmiş Tablolar** (`decisive/A`, yalnız Satır 18, 19, 21) | **$0$** | **$0$** | **$0$** | **EVET ($= 0$, tam)** |

Her iki basılı parantez okumasında da hem rasyonel sabit terim hem de $\ln(\tfrac{3}{16})$ katsayısı kesin biçimde sıfırdan farklıdır. Lindemann–Weierstrass teoremi gereği $\ln(\tfrac{3}{16})$ aşkın olduğundan $1$ ve $\ln(\tfrac{3}{16})$ sayıları $\mathbb{Q}$ üzerinde doğrusal bağımsızdır; dolayısıyla basılı v1 toplamı için $\mathcal{R}^{00}(x; x') \neq 0$ sonucu hiçbir sayısal yuvarlama hatasına bağlı olmadan **sembolik olarak kesindir**.

---

## 2. Toplam Renormalize Öz-Enerjinin Kapsamı, Yerel Terimler ve Hayalet Muhasebesi

### 2.1. Sonuç Bölümündeki Toplam Renormalize İfade
`YTW26` Bölüm 6 (*Conclusions*, makale s. 36 / PDF s. 37) toplam renormalize graviton öz-enerjisini kelimesi kelimesine şu biçimde tanımlar:
> *"The final, fully renormalized result consists of the nonlocal contributions in Tables 6 and 7, plus the local contributions of Tables 8 and 11, and the important local logarithms terms on the second lines of expressions (103) and (104). This final result obeys the Ward identity (86)."*

### 2.2. Çakışma Dışında ($x \neq x'$) Sıfırlanan Yerel Terimler
Sonuç bölümünde sayılan dört ek parçanın tamamı kaynak metinde açıkça $i\delta^4(x - x')$ çarpanıyla yalnızca çakışma ($x = x'$) üzerinde desteklidir:

1. **Tablo 8** (makale s. 23 / PDF s. 24): Tablo başlığı doğrudan *"Coefficients of $[{}^{\mu\nu} D_i^{\rho\sigma}] i\delta^4(x - x')$ from the finite part of $L_{1b}$ and from $L_{1c}$"* ifadesini taşır (ayrıca Denklem (102) aynı sayfada $i\delta^4(x - x')$ çarpanını açıkça gösterir).
2. **Tablo 11** (makale s. 27 / PDF s. 28): Sütun başlığı doğrudan *"Coefficient of $\frac{\kappa^2}{\pi^2}[{}^{\mu\nu} D_i^{\rho\sigma}] i\delta^4(x - x')$"* biçimindedir.
3. **Denklem (103)'ün ikinci satırı** (makale s. 24 / PDF s. 25):
   $$+\frac{13\kappa^2}{2^6 \cdot 3^2 \cdot \pi^2}\,\mathcal{F}^{\mu\nu} \times \mathcal{F}'^{\rho\sigma}\left\{\ln\!\left(\frac{4\mu^2 a a'}{H^2}\right) i\delta^4(x - x')\right\}.$$
4. **Denklem (104)'ün ikinci satırı** (makale s. 24 / PDF s. 25):
   $$+\frac{61\kappa^2}{2^6 \cdot 3 \cdot 5 \cdot \pi^2}\,\mathcal{C}^{\alpha\beta\gamma\delta\mu\nu} \times \mathcal{C}'_{\alpha\beta\gamma\delta}{}^{\rho\sigma}\left\{\ln\!\left(\frac{4\mu^2 a a'}{H^2}\right) i\delta^4(x - x')\right\}.$$

*(Benzer şekilde ilkel ıraksak Tablo 2, 3, 4 ile Bölüm 5'teki isteğe bağlı sonlu karşı-terim Tablo 13 $\Delta\mathcal{L}_{\mathrm{Extra}}$ da $i\delta^D(x - x')$ / $i\delta^4(x - x')$ çarpanlıdır.)* Dağılımlar kuramı gereği, $x \neq x'$ ayrık noktasının $x = x'$'ten kopuk bir açık komşuluğunda $\delta^4(x - x')$ ve bütün sonlu mertebeden türevleri özdeş sıfırdır. Dolayısıyla bu yerel terimlerin hiçbiri seçilen ayrık noktada katkı veremez.

### 2.3. Hayalet Katkısının Yeri (Çift Saymama Kontrolü)
`YTW26` Bölüm 3.4 (makale s. 18 / PDF s. 19) şunu açıkça belirtir:
> *"Tables 4, 6 and 7 list the total local and nonlocal 3-point contributions from ghost and graviton loops."*

Bölüm 6 (*Conclusions*, s. 36) da yerel olmayan toplamın yalnız Tablo 6 ve Tablo 7'den oluştuğunu teyit eder. Tablo 5 (makale s. 17 / PDF s. 18) yalnızca hayalet döngüsünün ara dökümüdür ve toplam sonuç olan Tablo 6 ile Tablo 7'ye **zaten dahildir**; bu nedenle Tablo 5 kesinlikle ikinci kez eklenmemiştir.

Sonuç olarak $x \neq x'$ için toplam renormalize graviton öz-enerjisi eksiksiz biçimde şu ifadedir (Denklem (30), makale s. 6 / PDF s. 7):
$$-i\big[{}^{\mu\nu}\Sigma^{\rho\sigma}_{\mathrm{grav}}\big](x; x')\Big|_{x \neq x'} = \kappa^2 \sum_{i=1}^{21} \Big[ C_{i2}(a, a', \partial)\, [{}^{\mu\nu} D_i^{\rho\sigma}]\, f_2(x - x') + C_{i3}(a, a', \partial)\, [{}^{\mu\nu} D_i^{\rho\sigma}]\, f_3(x - x') \Big],$$
burada Denklem (34) uyarınca
$$f_2(x - x') \equiv \ln^2\!\left(\tfrac{1}{4} H^2 \Delta x^2\right), \qquad f_3(x - x') \equiv \ln\!\left(\tfrac{1}{4} H^2 \Delta x^2\right),$$
$C_{i2}$ (Tablo 6) ve $C_{i3}$ (Tablo 7) 14 temel satırdan yansıma bağıntılarıyla (Denklemler (38)–(39), makale s. 7 / PDF s. 8) 21 yapıya genişletilir:
$$C_{(i+1)j}(a, a', \partial) = s_i\, C_{ij}(a', a, -\partial), \qquad s_i = \begin{cases} +1, & i \in \{3, 7, 16\}, \\ -1, & i \in \{5, 10, 14, 19\}. \end{cases}$$
*(Not: Tablo 6 ve 7'de $i = 10$ yerine $i = 11$ listelenir; Denklem (38)–(39) tersten okunduğunda $C_{10,j}(a, a', \partial) = -C_{11,j}(a', a, -\partial)$ elde edilir.)*

---

## 3. Basılı v1 Tablo 1, Tablo 6 ve Tablo 7'nin Aynen Aktarımı

### 3.1. Tablo 1 — 21 Temel Tensör Diferansiyel Operatörü (Makale s. 6 / PDF s. 7)

| $i$ | $[{}^{\mu\nu} D_i^{\rho\sigma}]$ | $i$ | $[{}^{\mu\nu} D_i^{\rho\sigma}]$ | $i$ | $[{}^{\mu\nu} D_i^{\rho\sigma}]$ |
|---:|---|---:|---|---:|---|
| 1 | $\eta^{\mu\nu}\eta^{\rho\sigma}$ | 8 | $\partial^\mu\partial^\nu\eta^{\rho\sigma}$ | 15 | $\delta^{(\mu}_0\partial^{\nu)}\delta^\rho_0\delta^\sigma_0$ |
| 2 | $\eta^{\mu(\rho}\eta^{\sigma)\nu}$ | 9 | $\delta^{(\mu}_0\eta^{\nu)(\rho}\delta^{\sigma)}_0$ | 16 | $\delta^\mu_0\delta^\nu_0\partial^\rho\partial^\sigma$ |
| 3 | $\eta^{\mu\nu}\delta^\rho_0\delta^\sigma_0$ | 10 | $\delta^{(\mu}_0\eta^{\nu)(\rho}\partial^{\sigma)}$ | 17 | $\partial^\mu\partial^\nu\delta^\rho_0\delta^\sigma_0$ |
| 4 | $\delta^\mu_0\delta^\nu_0\eta^{\rho\sigma}$ | 11 | $\partial^{(\mu}\eta^{\nu)(\rho}\delta^{\sigma)}_0$ | 18 | $\delta^{(\mu}_0\partial^{\nu)}\delta^{(\rho}_0\partial^{\sigma)}$ |
| 5 | $\eta^{\mu\nu}\delta^{(\rho}_0\partial^{\sigma)}$ | 12 | $\partial^{(\mu}\eta^{\nu)(\rho}\partial^{\sigma)}$ | 19 | $\delta^{(\mu}_0\partial^{\nu)}\partial^\rho\partial^\sigma$ |
| 6 | $\delta^{(\mu}_0\partial^{\nu)}\eta^{\rho\sigma}$ | 13 | $\delta^\mu_0\delta^\nu_0\delta^\rho_0\delta^\sigma_0$ | 20 | $\partial^\mu\partial^\nu\delta^{(\rho}_0\partial^{\sigma)}$ |
| 7 | $\eta^{\mu\nu}\partial^\rho\partial^\sigma$ | 14 | $\delta^\mu_0\delta^\nu_0\delta^{(\rho}_0\partial^{\sigma)}$ | 21 | $\partial^\mu\partial^\nu\partial^\rho\partial^\sigma$ |

*(Burada simetrileştirme standart ağırlık-1 kuralıdır: $A^{(\mu} B^{\nu)} \equiv \frac{1}{2}(A^\mu B^\nu + A^\nu B^\mu)$.)*

### 3.2. Tablo 6 (Basılı v1, Makale s. 19 / PDF s. 20) — $\kappa^2[{}^{\mu\nu}D_i^{\rho\sigma}]\ln^2(\frac{1}{4}H^2\Delta x^2)$ Katsayıları

Her satır PDF sayfa 20 görüntüsü ([ytw_p-20.png](https://arxiv.org/pdf/2611.02120v1#page=20)) üzerinden karakter karakter doğrulanmıştır:

| $i$ | Basılı v1 Katsayı $C_{i2}(a, a', \partial)$ |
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

### 3.3. Tablo 7 (Basılı v1, Makale s. 20 / PDF s. 21) — $\kappa^2[{}^{\mu\nu}D_i^{\rho\sigma}]\ln(\frac{1}{4}H^2\Delta x^2)$ Katsayıları

Her satır PDF sayfa 21 görüntüsü ([ytw_p-21.png](https://arxiv.org/pdf/2611.02120v1#page=21)) üzerinden karakter karakter doğrulanmıştır:

| $i$ | Basılı v1 Katsayı $C_{i3}(a, a', \partial)$ |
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
| **18** | $\dfrac{16(2a^2-aa'+2a'^2)H^2\partial^4 + 31aa'(a-a')H^3\partial_0\partial^2\big] - aa'H^4\big[(42a^2-73aa'+42a'^2)\partial^2 + 52aa'\partial_0^2 - 48aa'(a-a')H\partial_0\big]}{2^8\cdot 3\cdot \pi^4}$ *(eşlenmemiş `]`!)* |
| **19** | $-\dfrac{\big[19a+6a')H\partial^4 + 6aa'H^2(\partial_0+aH)\partial^2 + 24(aa')^2H^4\partial_0\big]}{2^9\cdot 3\cdot \pi^4}$ *(uyumsuz `[... )`!)* |
| **21** | $-\dfrac{7\partial^4}{2^9\cdot \pi^4}$ |

> **Tablo 7 Satır 18'deki eşlenmemiş köşeli parantez notu:** PDF sayfa 21'de Satır 18'in ilk kesri kelimesi kelimesine $16(2a^2-aa'+2a'^2)H^2\partial^4 + 31aa'(a-a')H^3\partial_0\partial^2]$ biçiminde kapanan bir `]` içerir fakat açılan `[` yoktur. $\partial^4 f_3 = 16\pi^2 i\delta^4(x-x') = 0$ ($x \neq x'$) olduğundan ilk terim ayrık noktada sıfırdır; buna karşın $\partial_0\partial^2 f_3 \neq 0$ olduğu için $16$ çarpanının $31$'e dağılıp dağılmaması sonucu etkiler. Tarafsız kalmak adına **her iki okuma da** (`Okuma A`: $31$; `Okuma B`: $16\times 31 = 496$) ayrı ayrı sınanmıştır.

---

## 4. Denklem (84)–(86), İşaret ve Türev Kuralları (Önce Sembolik Türev, Sonra Sayısal Nokta)

### 4.1. Ward Operatörü ve İki Uçlu Özdeşlik
`YTW26` makale s. 21 / PDF s. 22 ([ytw_p-22.png](https://arxiv.org/pdf/2611.02120v1#page=22)) Ward operatörünü ve iki uçlu Ward özdeşliğini şöyle verir:
$$\mathcal{W}^\mu_{\ \alpha\beta}(x) \equiv \delta^\mu_{(\alpha}\partial_{\beta)} + a H \delta^\mu_0 \eta_{\alpha\beta} \qquad \text{(Denklem (84))},$$
$$\mathcal{W}^\mu_{\ \alpha\beta}(x) \times \mathcal{W}'^\rho_{\ \gamma\delta}(x') \times \Big(-i\big[{}^{\alpha\beta}\Sigma^{\gamma\delta}_{\mathrm{grav}}\big](x; x')\Big) = 0 \qquad \text{(Denklem (86))}.$$

> **Denklem (84)'teki açık indis dizgi hatası:** PDF s. 22'de Denklem (84)'ün son terimi kelimesi kelimesine $+ a H \delta^\mu_0 \eta_{\mu\nu}$ olarak basılmıştır; sol taraftaki indis yapısı $\mathcal{W}^\mu_{\ \alpha\beta}$ ile daraltma kuralı (ve doğrusallaştırılmış difeomorfizm $\delta h_{\alpha\beta} = 2\partial_{(\alpha}\xi_{\beta)} + 2aH\eta_{\alpha\beta}\xi^0$, $\xi^0 = -\delta^\mu_0\xi_\mu$ üzerinden kısmi integrasyon) kastedilenin $\eta_{\alpha\beta}$ olduğunu ve `$+ a H \delta^\mu_0 \eta_{\alpha\beta}$` işaretinin tam doğru olduğunu gösterir.

### 4.2. İndis, Metrik, Ölçek Faktörü ve Operatör Sırası Konvansiyonları
- **Metrik ve türev yükseltme:** $\eta_{\mu\nu} = \eta^{\mu\nu} = \mathrm{diag}(-1, +1, +1, +1)$. Dolayısıyla $\partial^0 = -\partial_0$, $\partial^k = +\partial_k$ ($k=1,2,3$) ve $\partial^2 \equiv \eta^{\alpha\beta}\partial_\alpha\partial_\beta = -\partial_0^2 + \nabla^2$.
- **Konformal zaman ve ölçek faktörü:** $a(\eta) = -1/(H\eta)$, $a'(\eta') = -1/(H\eta')$ ($\eta, \eta' < 0$), dolayısıyla
  $$\partial_0 a = +a^2 H, \qquad \partial'_0 a' = +a'^2 H, \qquad \partial_k a = \partial'_k a' = 0.$$
- **İç türevlerin etki alanı (`YTW26` s. 7, Denklem (36) altı):** *"The factors within the various $C_{ij}(a, a', \partial)$ have any derivatives standing to the right, so that they can be reflected (31)."* Yani $-i[{}^{\alpha\beta}\Sigma^{\gamma\delta}]$ içindeki tüm $a, a'$ çarpanları bütün iç türevlerin **solunda** durur; içteki $\partial_0, \partial^2$ ve $[{}^{\alpha\beta}D_i^{\gamma\delta}]$ türevleri yalnızca $f_j(x - x')$'e etki eder.
- **Dış Ward operatörlerinin etki alanı:** $\mathcal{W}^\mu_{\ \alpha\beta}(x)$ ve $\mathcal{W}'^\rho_{\ \gamma\delta}(x')$ tüm $-i[{}^{\alpha\beta}\Sigma^{\gamma\delta}](x; x')$'in **solundan** etki eder. Herhangi bir $P(a, a', \partial) f_j(x - x')$ terimi ($a, a'$ solda) üzerinde çarpım kuralı ve Denklem (31) ($\partial'_\delta f_j = -\partial_\delta f_j$) gereği dış türevlerin **sembolik** eylemi tam olarak şöyledir:
  $$\hat{\partial}_\beta\big[P\big] = \partial_\beta \cdot P + \delta^0_\beta\, a^2 H \frac{\partial P}{\partial a}, \qquad \hat{\partial}'_\delta\big[P\big] = -\partial_\delta \cdot P + \delta^0_\delta\, a'^2 H \frac{\partial P}{\partial a'}.$$
  $[{}^{\alpha\beta}D_i^{\gamma\delta}]$ operatörleri $(\alpha\leftrightarrow\beta)$ ve $(\gamma\leftrightarrow\delta)$ simetrik olduğundan, $\delta^\mu_{(\alpha}\hat{\partial}_{\beta)} P^{\alpha\beta} = \sum_{\beta=0}^3 \hat{\partial}_\beta P^{\mu\beta}$ ve $\delta^\rho_{(\gamma}\hat{\partial}'_{\delta)} Q^{\gamma\delta} = \sum_{\delta=0}^3 \hat{\partial}'_\delta Q^{\rho\delta}$ biçiminde sadeleşir. İki operatör farklı koordinatlara etki ettiğinden birbiriyle değişmelidir ($\mathcal{W}(x)\mathcal{W}'(x') = \mathcal{W}'(x')\mathcal{W}(x)$).
- **Önce sembolik türev, sonra nokta koyma ve bağımsız 8-koordinat çapraz denetimi:** Betik her satır $i = 1,\dots,21$ için önce tamamen sembolik diferansiyel polinomu $P_{i,j}^{(\mu,\rho)}(a, a', \partial_0, \partial_1, \partial_2, \partial_3)$'ü üretir; ardından $a, a'$ değerlerini koyup 10. mertebeye kadar kesin rasyonel çok-değişkenli Taylor jetiyle $f_2, f_3$ türevlerine uygular. Betiğin kendi iç doğrulama bloğu bu diferansiyel cebir + jet düzenini, $D_{18}$ üzerinde 8 koordinatlı $(x^0,\dots,x^3, x'^0,\dots,x'^3)$ ham `sympy.diff` uygulamasıyla karşılaştırarak kesin rasyonel düzeyde (`-4149248/243`) doğrulamıştır. Ayrıca Tablo 6 ve Tablo 7'nin tüm öz-yansımalı satırlarının ($i \in \{1,2,9,12,13,18,21\}$) Denklem (38)–(39) yansıma simetrisini sağladığı ve Denklem (35a), (36a), (36b) türev özdeşliklerinin tuttuğu teyit edilmiştir *(not: basılı Denklem (35b)'deki $-2\partial_0\partial^2 f_3$ katsayısı gerçekte $-4\partial_0\partial^2 f_3$'tür; bu yalnızca bilgilendirici bir iç kontrol notudur ve Ward hesabında (35b) kullanılmamıştır)*.

---

## 5. Seçilen Nokta Çifti, Serbest İndis Bileşeni ve Düzenlilik Gerekçesi

- **Birim seçimi:** $H = 1$ (boyut analizinden her terim $\kappa^2 H^{10}/\pi^4$ ile ölçeklenir; $H$ geri kazanılmak istenirse sonuç $H^{10}$ ile çarpılır).
- **Koordinatlar:**
  $$x^\mu = \left(-\tfrac{1}{2},\, 1,\, 0,\, 0\right), \qquad x'^\mu = (-1,\, 0,\, 0,\, 0).$$
- **Türetilen büyüklükler:**
  $$a = -\frac{1}{H\eta} = 2, \qquad a' = -\frac{1}{H\eta'} = 1, \qquad \Delta x^\mu = x^\mu - x'^\mu = \left(\tfrac{1}{2},\, 1,\, 0,\, 0\right),$$
  $$\Delta x^2 = |\Delta\vec x|^2 - (\Delta\eta)^2 = 1^2 - \left(\tfrac{1}{2}\right)^2 = \frac{3}{4} > 0, \qquad \frac{1}{4}H^2\Delta x^2 = \frac{3}{16}.$$
- **Seçilen serbest indis bileşeni:** $(\mu, \rho) = (0, 0)$.
- **Neden düzenli ve genel bir test noktasıdır?**
  1. $x \neq x'$ (hem $\Delta\eta = 1/2 \neq 0$ hem $|\Delta\vec x| = 1 \neq 0$): tüm çakışma destekli $\delta^4(x - x')$ terimleri bu noktanın bir açık komşuluğunda özdeş sıfırdır.
  2. Kesinlikle uzay-benzeridir ($\Delta x^2 = 3/4 > 0$): ışık konisi ($\Delta x^2 = 0$) tamamen dışındadır; Denklem (33)'teki $-i\varepsilon$ reçetesine gerek yoktur ve $f_2(x - x'), f_3(x - x')$ bu komşulukta reel-analitik $C^\infty$ fonksiyonlardır.
  3. $\eta = -1/2 < 0$ ve $\eta' = -1 < 0$ de Sitter Poincaré yamasındadır ($a = 2 > 0, a' = 1 > 0$) ve $a \neq a'$ olduğundan $(a - a')$'ye orantılı antisimetrik terimler rastlantısal olarak sıfırlanmaz.
  4. $\frac{1}{4}H^2\Delta x^2 = \frac{3}{16} \neq 1$ olduğundan $\ln(\frac{3}{16}) \approx -1.6739764336$ sıfırdan farklı ve aşkındır.
  5. $(\mu, \rho) = (0, 0)$ seçimi Denklem (86)'daki dört bileşenin tamamını ($\partial_\beta\partial'_\delta$, $aH\eta_{\alpha\beta}\partial'_\delta$, $a'H\eta_{\gamma\delta}\partial_\beta$ ve $aa'H^2\eta_{\alpha\beta}\eta_{\gamma\delta}$) aynı anda sınar.

---

## 6. Satır Satır Kesin Rasyonel Katkılar — Basılı v1 ve Düzeltilmiş Karşılaştırma

Aşağıdaki tabloda her bir $i = 1,\dots,21$ temel yapısının $\mathcal{R}^{00}(x; x')$ (yani $\kappa^2/\pi^4$ çarpanı dışarı alınmış değer) üzerindeki katkısı **kesin rasyonel** olarak verilmiştir. Tablo 7 ($f_3 = \ln(\tfrac{1}{4}H^2\Delta x^2)$) en az 2 dış türev aldığı için $\log^1$ katsayısı her satırda özdeş sıfırdır; dolayısıyla $\log^1$ sütunu tamamen Tablo 6'dan ($f_2 = \ln^2$) gelir.

### 6.1. Basılı v1 (Okuma A — ve Satır 18 için Okuma B Notu)

| $i$ | Tablo 6 ($\log^0$) | Tablo 6 ($\log^1$) | Tablo 7 ($\log^0$) | Satır Toplamı ($\log^0$) | Satır Toplamı ($\log^1$) |
|---:|---:|---:|---:|---:|---:|
| 1 | $-3973396/3645$ | $7408/81$ | $-447538/729$ | $-2070362/1215$ | $7408/81$ |
| 2 | $-302056/729$ | $-12388/81$ | $-225572/729$ | $-175876/243$ | $-12388/81$ |
| 3 | $55276/243$ | $-6824/81$ | $89288/243$ | $48188/81$ | $-6824/81$ |
| 4 (yans. 3) | $100900/243$ | $-2288/81$ | $-133192/243$ | $-1196/9$ | $-2288/81$ |
| 5 | $767384/729$ | $-6736/81$ | $164656/729$ | $34520/27$ | $-6736/81$ |
| 6 (yans. 5) | $2712620/729$ | $-31756/81$ | $-486008/729$ | $742204/243$ | $-31756/81$ |
| 7 | $-1043212/3645$ | $-244/27$ | $26306/729$ | $-33766/135$ | $-244/27$ |
| 8 (yans. 7) | $-494816/729$ | $4592/27$ | $244424/729$ | $-83464/243$ | $4592/27$ |
| 9 | $556/9$ | $-3224/9$ | $3556/9$ | $4112/9$ | $-3224/9$ |
| 10 (yans. 11) | $-522160/729$ | $-27448/243$ | $624232/729$ | $34024/243$ | $-27448/243$ |
| 11 | $-255712/729$ | $173312/243$ | $408796/729$ | $51028/243$ | $173312/243$ |
| 12 | $492188/3645$ | $117652/243$ | $-293528/729$ | $-975452/3645$ | $117652/243$ |
| 13 | $944/3$ | $-1216/9$ | $11744/27$ | $20240/27$ | $-1216/9$ |
| 14 | $76160/243$ | $31760/81$ | $37484/81$ | $188612/243$ | $31760/81$ |
| 15 (yans. 14) | $-288592/243$ | $27152/81$ | $-39316/81$ | $-406540/243$ | $27152/81$ |
| 16 | $-306800/243$ | $-5072/27$ | $18268/243$ | $-288532/243$ | $-5072/27$ |
| 17 (yans. 16) | $90592/243$ | $-9584/27$ | $-35060/243$ | $55532/243$ | $-9584/27$ |
| **18 (Okuma A)** | $-556616/2187$ | $-81112/729$ | $-29012/27$ | $-2906588/2187$ | $-81112/729$ |
| *18 (Okuma B)* | *$-556616/2187$* | *$-81112/729$* | *$-2524108/243$* | *$-23273588/2187$* | *$-81112/729$* |
| **19** | $-200624/729$ | $47008/243$ | $18448/243$ | $-145280/729$ | $47008/243$ |
| **20 (yans. 19)** | $117040/729$ | $-193376/243$ | $3136/243$ | $126448/729$ | $-193376/243$ |
| **21** | $1254400/243$ | $0$ | $0$ | $1254400/243$ | $0$ |
| **TOPLAM (Okuma A)** | — | — | — | **$+10965700/2187$** | **$-310672/729$** |
| **TOPLAM (Okuma B)** | — | — | — | **$-9401300/2187$** | **$-310672/729$** |

**Basılı v1 kesin sonuçları:**
- **Okuma A:**
  $$\mathcal{R}^{00}_{\mathrm{v1,A}}\!\left(x; x'\right) = \frac{10965700}{2187} - \frac{310672}{729}\ln\!\left(\frac{3}{16}\right) \approx +5727.42241413430956921436358798 \neq 0.$$
  *(Burada $+\frac{10965700}{2187} \approx +5014.0375$ ve $-\frac{310672}{729}\ln(\frac{3}{16}) \approx +713.3849$ aynı işaretlidir.)*
- **Okuma B (`16[...]`):**
  $$\mathcal{R}^{00}_{\mathrm{v1,B}}\!\left(x; x'\right) = -\frac{9401300}{2187} - \frac{310672}{729}\ln\!\left(\frac{3}{16}\right) \approx -3585.33478751178096576506028033 \neq 0.$$

### 6.2. Önerilen Düzeltilmiş Tablolarla Yan Yana Karşılaştırma (`decisive/A`)
`decisive/A/RESULT.md` Bölüm 3.2'de raporlanan ve yalnızca **Satır 18, Satır 19 ve Satır 21**'i değiştiren düzeltmeler ($i = 1,\dots,17$ basılı v1 ile **birebir aynı** bırakılarak):
- **Satır 21 (Tablo 6 ve 7):** Paydaya eksik `5` çarpanının eklenmesi ($\frac{7\partial^4}{2^{10}\pi^4} \to \frac{7\partial^4}{2^{10}\cdot 5\cdot\pi^4}$ ve $-\frac{7\partial^4}{2^9\pi^4} \to -\frac{7\partial^4}{2^9\cdot 5\cdot\pi^4}$).
- **Satır 19 (Tablo 7):** Bozuk parantezli `[19a+6a')` satırında $-6aa'H^2(\partial_0+aH)\partial^2 \to -6aa'H^2(-2\partial_0+aH+3a'H)\partial^2$ (yansımayla Satır 20'yi de düzeltir).
- **Satır 18 (Tablo 6):** $-(16a^2+3aa'+16a'^2)H^2\partial^4 \to -(16a^2+57aa'+16a'^2)H^2\partial^4$ ve $-(aa')^2H^4(28\partial^2+52\partial_0^2-48(a-a')H\partial_0) \to -(aa')^2H^4(60\partial^2+24\partial_0^2-24(a-a')H\partial_0)$.
- **Satır 18 (Tablo 7):** $+31aa'(a-a')H^3\partial_0\partial^2 \to +17aa'(a-a')H^3\partial_0\partial^2$ ve $-aa'H^4[(42a^2-73aa'+42a'^2)\partial^2+52aa'\partial_0^2-48aa'(a-a')H\partial_0] \to -aa'H^4[(-42a^2+37aa'-42a'^2)\partial^2+26aa'\partial_0^2-72aa'(a-a')H\partial_0]$.

Aynı nokta çiftinde ($x = (-\tfrac{1}{2}, 1, 0, 0),\, x' = (-1, 0, 0, 0)$) ve aynı $(\mu,\rho) = (0,0)$ bileşeninde değişen dört satır ile genel toplam:

| $i$ | Basılı v1 (Okuma A) ($\log^0$, $\log^1$) | Düzeltilmiş (`FIXED`) ($\log^0$, $\log^1$) | Fark: Basılı A $-$ Düzeltilmiş |
|---:|---:|---:|---:|
| $1,\dots,17$ (ara toplam) | $\left(+\dfrac{879728}{729},\; +\dfrac{69848}{243}\right)$ | $\left(+\dfrac{879728}{729},\; +\dfrac{69848}{243}\right)$ | $(0,\; 0)$ |
| **18** | $\left(-\dfrac{2906588}{2187},\; -\dfrac{81112}{729}\right)$ | $\left(-\dfrac{1876336}{729},\; +\dfrac{76520}{243}\right)$ | $\left(+\dfrac{2722420}{2187},\; -\dfrac{310672}{729}\right)$ |
| **19** | $\left(-\dfrac{145280}{729},\; +\dfrac{47008}{243}\right)$ | $\left(-\dfrac{249968}{729},\; +\dfrac{47008}{243}\right)$ | $\left(+\dfrac{11632}{81},\; 0\right)$ |
| **20 (yans. 19)** | $\left(+\dfrac{126448}{729},\; -\dfrac{193376}{243}\right)$ | $\left(+\dfrac{493936}{729},\; -\dfrac{193376}{243}\right)$ | $\left(-\dfrac{40832}{81},\; 0\right)$ |
| **21** | $\left(+\dfrac{1254400}{243},\; 0\right)$ | $\left(+\dfrac{250880}{243},\; 0\right)$ | $\left(+\dfrac{1003520}{243},\; 0\right)$ |
| **GENEL TOPLAM (21 satır)** | **$\left(+\dfrac{10965700}{2187},\; -\dfrac{310672}{729}\right)$** | **$(0,\; 0)$** | **$\left(+\dfrac{10965700}{2187},\; -\dfrac{310672}{729}\right)$** |

*(Önceki `decisive/A` denetimindeki $x = (-\tfrac{1}{3}, 2, 1, 3),\, x' = (-\tfrac{1}{5}, 0, 0, 0)$ noktası ($a=3, a'=5, \Delta x^2 = 3146/225$) da aynı bağımsız betikle çapraz kontrol edilmiştir: Basılı Okuma A için $\mathcal{R}^{00} \approx +33.5026845477 \neq 0$, Basılı Okuma B için $\mathcal{R}^{00} \approx +27.9516954559 \neq 0$, Düzeltilmiş tablolar için kesin $0 + 0\cdot\ln(1573/450) = 0$.)*

---

## 7. Yeniden Çalıştırma Talimatı

Tek başına çalışabilen betiği doğrudan çalıştırmak için:
```bash
python3 verify_ward_ytw26_v1.py
```


---

## 8. Bulgunun Kapsamı

Ayrık bir uzay-benzeri noktada ($x \neq x'$, $\Delta x^2 > 0$) sembolik ve kesin rasyonel olarak doğrulanan bu sıfırdan farklı kalan, `arXiv:2611.02120v1` makalesinde basılı toplam öz-enerjinin (Tablo 6 + Tablo 7) Denklem (86)'yı sağladığı iddiasına karşı doğrudan bir karşıörnektir; yalnızca çakışma ($x = x'$) üzerinde destekli $\delta^4(x - x')$ yerel terimleri (Tablo 8, Tablo 11 ve (103)–(104)'ün ikinci satırları) bu ayrık nokta kalanını gideremez; ancak bu test yazarların yayımlanmamış arka plan hesapları veya iki döngülü `(2a)` diyagramının katsayısı hakkında doğrudan hüküm vermez.
