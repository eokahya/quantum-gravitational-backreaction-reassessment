# Karar Verici Hesap Raporu: `(2b)` ve `(2a)` Diyagramlarının YTW26 Öz-Enerjisiyle Bağımsız Hesabı (`KOD = A`)

**Tarih:** 23 Kasım 2026  
**Çalışma klasörü:** `decisive/A/` (tam yalıtım ve kör kural uyumlu)  
**Birimler:** `[BR]` (3.50) birimleri, $\kappa^4 H^2 / (2^7 \pi^4)$, $u^{-4}$ katsayısı; $L_{UH} \equiv \ln(H u)$, $L_E \equiv \ln(H\epsilon)$; dış çizgi $\delta$ katkıları düzenlenmiş türevler içinde otomatik olarak dahildir.  
**Kapsam:** Yalnız YTW26 (`arXiv:2611.02120v1`) yerel olmayan Tablo 5, 6, 7 kullanılmıştır; yerel tablolar (Tablo 2, 3, 4, 8, 11, 13) ve (103)–(104)'teki $\ln(2\mu a/H)$ terimleri dahil edilmemiştir. Kalibrasyon ve fiziksel karşılaştırma yalnız $L_{UH}^2$ katsayısı üzerindendir; $L_{UH} L_E$ ve $L_E^2$ katsayıları ayrıca raporlanmıştır.

---

## 1. Özet Sonuç Tablosu (`(2b)` Kalibrasyon ve `(2a)` Öngörü)

Tüm sayılar `[BR]` (3.50) birimlerinde ($\kappa^4 H^2 / (2^7 \pi^4)$), $u^{-4}$ katsayısının $\{L_{UH}^2,\, L_{UH} L_E,\, L_E^2\}$ bileşenleridir. Her satırda $L_{UH}^3 = 0$, $u^{-5}, u^{-6}, u^{-7} = 0$, $\partial/\partial\ln\Lambda = 0$, ve $\ln 2, \gamma_E, \pi^2$ kalıntıları sıfırdır.

### 1.1. Adım 1 Doğrulanmış (Düzeltilmiş) YTW26 Tabloları (`FIXED` — Birincil Sonuç)

| Diyagram | Bileşen | $L_{UH}^3$ | $L_{UH}^2$ (kesin) | $L_{UH} L_E$ (kesin) | $L_E^2$ (kesin) | $L_{UH}^2$ (ondalık) |
|---|---|---:|---:|---:|---:|---:|
| **`(2b)` (`2b_fixed`, hayalet)** | $\alpha$ | $0$ | **$234$** | $-460$ | $226$ | $234.0000000000$ |
| **`(2b)` (`2b_fixed`, hayalet)** | $\gamma$ | $0$ | **$-\frac{400}{3}$** | $\frac{668}{3}$ | $-\frac{268}{3}$ | $-133.3333333333$ |
| **`(2b)` türetilenler** | $h = \frac{\alpha+10\gamma}{18}$ | $0$ | **$-\frac{1649}{27}$** | — | — | $-61.0740740741$ |
| **`(2b)` türetilenler** | $\lambda = -\frac{\alpha+4\gamma}{3}$ | $0$ | **$\frac{898}{9}$** | — | — | $+99.7777777778$ |
| **`(2a)` (`2a_fixed`, graviton)** | $\alpha$ | $0$ | **$-576$** | $672$ | $-640$ | $-576.0000000000$ |
| **`(2a)` (`2a_fixed`, graviton)** | $\gamma$ | $0$ | **$\frac{673}{3}$** | $-\frac{1394}{3}$ | $\frac{769}{3}$ | $+224.3333333333$ |
| **`(2a)` türetilenler** | $h = \frac{\alpha+10\gamma}{18}$ | $0$ | **$\frac{2501}{27}$** | — | — | $+92.6296296296$ |
| **`(2a)` türetilenler** | $\lambda = -\frac{\alpha+4\gamma}{3}$ | $0$ | **$-\frac{964}{9}$** | — | — | $-107.1111111111$ |

*(Not: `(2a)` için $L_{UH}^2$ bileşenleri tamamen sembolik/kesin rasyonel olarak elde edilmiştir (`|değer - rasyonel| = 0`). Çift-log (`dlog`) kanallarında `TimeIntegrals.wl` içindeki yüksek hassasiyetli sayısal taban integralleri nedeniyle $L_{UH} L_E$ ve $L_E^2$ katsayıları 44–48 basamak doğrulukla yukarıdaki kesin rasyonellere eşit çıkmaktadır: `|değer - rasyonel| < 10^{-41}`.)*

#### `(2a_fixed)` Tek-Log (`single`) ve Çift-Log (`dlog`) Ayrışımı

| Bileşen | Alt Parça | $L_{UH}^2$ | $L_{UH} L_E$ | $L_E^2$ | Toplam ($L_{UH}^2 + L_{UH} L_E + L_E^2$) |
|---|---|---:|---:|---:|---:|
| $\alpha$ (`2a_fixed`) | Tek-log (`single`) | $-\frac{1144}{3}$ | $\frac{3562}{3}$ | $-806$ | $0$ |
| $\alpha$ (`2a_fixed`) | Çift-log (`dlog`, `wy`/`zy`) | $-\frac{584}{3}$ | $-\frac{1546}{3}$ | $166$ | $-544$ |
| $\alpha$ (`2a_fixed`) | **Toplam** | **$-576$** | **$672$** | **$-640$** | **$-544$** |
| $\gamma$ (`2a_fixed`) | Tek-log (`single`) | $\frac{845}{3}$ | $-683$ | $\frac{1204}{3}$ | $0$ |
| $\gamma$ (`2a_fixed`) | Çift-log (`dlog`, `wy`/`zy`) | $-\frac{172}{3}$ | $\frac{655}{3}$ | $-145$ | $+16$ |
| $\gamma$ (`2a_fixed`) | **Toplam** | **$\frac{673}{3}$** | **$-\frac{1394}{3}$** | **$\frac{769}{3}$** | **$+16$** |

**$(\ln H)^2$ Toplam Kuralı Doğrulaması:** Tek-log terimler en fazla tek $\ln H$ taşıdığından $L_{UH} = L_E$ iken sıfırlanır ($c_{2}+c_{1}+c_{0}=0$). Çift-log terimler $\ln(H^2 w^2)\ln(H^2 y^2) \supset 4(\ln H)^2$ içerdiğinden $c_{2}+c_{1}+c_{0}$ toplamı, `wy`/`zy` ağırlıklarının saf logsuz $4\,\mathrm{master}[\{l,m,n\}, \text{"-"}]$ integraliyle birebir eşit olmalıdır. Bağımsız `decisive/A/check_lnH2_sum.wl` koşusu saf logsuz integralden tam olarak $\alpha \to -544$, $\gamma \to +16$ vererek yukarıdaki toplamları birebir doğrulamıştır.

---

### 1.2. YTW26 PDF Basılı (Düzeltilmemiş) Tablolarıyla Sonuçlar (`PRINTED`)

Baskı hatası kuralı gereğince, YTW26 PDF'indeki düzeltilmemiş (birebir basılı) Tablo 5, 6, 7 ile elde edilen sonuçlar da raporlanmıştır (`2a_printed = 2a_fixed + delta_2a`, burada `delta_2a` tamamen tek-logludur ve çift-log anahtarı içermez):

| Diyagram | Bileşen | $L_{UH}^3$ | $L_{UH}^2$ (kesin) | $L_{UH} L_E$ (kesin) | $L_E^2$ (kesin) | $L_{UH}^2$ (ondalık) |
|---|---|---:|---:|---:|---:|---:|
| `(2b)` (`2b_printed`) | $\alpha$ | $0$ | $103$ | $-94$ | $-9$ | $+103.0000000000$ |
| `(2b)` (`2b_printed`) | $\gamma$ | $0$ | $-\frac{551}{6}$ | $\frac{359}{3}$ | $-\frac{167}{6}$ | $-91.8333333333$ |
| `(2b)` (`2b_printed`) | $h,\; \lambda$ | $0$ | $h = -\frac{1223}{27},\; \lambda = \frac{793}{9}$ | — | — | $-45.2963,\; +88.1111$ |
| `delta_2a` (`printed - fixed`) | $\alpha$ | $0$ | $\frac{943}{3}$ | $-1086$ | $\frac{2315}{3}$ | $+314.3333333333$ |
| `delta_2a` (`printed - fixed`) | $\gamma$ | $0$ | $-\frac{1715}{16}$ | $433$ | $-\frac{5213}{16}$ | $-107.1875000000$ |
| `(2a)` (`2a_printed`) | $\alpha$ | $0$ | $-\frac{785}{3}$ | $-414$ | $\frac{395}{3}$ | $-261.6666666667$ |
| `(2a)` (`2a_printed`) | $\gamma$ | $0$ | $\frac{5623}{48}$ | $-\frac{95}{3}$ | $-\frac{3335}{48}$ | $+117.1458333333$ |
| `(2a)` (`2a_printed`) | $h = \frac{\alpha+10\gamma}{18}$ | $0$ | $\frac{21835}{432}$ | — | — | $+50.5439814815$ |
| `(2a)` (`2a_printed`) | $\lambda = -\frac{\alpha+4\gamma}{3}$ | $0$ | $-\frac{2483}{36}$ | — | — | $-68.9722222222$ |

Basılı Tablo 5 (`2b_printed`), `(2b)` kalibrasyon hedeflerini orantısız biçimde bozar ($\alpha/\alpha_{\text{hedef}} = 103/234 \neq \gamma/\gamma_{\text{hedef}} = 551/800$); bu durum Adım 1'de doğrudan Euler–Lagrange hayalet döngüsüyle bulunan Tablo 5 baskı hatalarını bağımsız olarak teyit etmektedir.

---

## 2. `(2b)` Kalibrasyonu: İlk İlkelerden Türetilen ve Uydurulan Sabit

### 2.1. İlk İlkelerden Normalizasyon Türetimi (`step3_build_integrands.py`, `step3_eval_diagram.wl`)

`[BR]` (3.50) birimlerinde ($\kappa^4 H^2 / (2^7\pi^4)$) dış halka + iç öz-enerji bağlantısı:
- Genlik ve dış kübik köşe çarpanı: $(+i)_{\text{genlik}} \cdot (+i)_{V_x} = -1$.
- Simetri çarpanı $\frac{1}{2}$ ve $u \le u' \le u''$ zaman sıralaması ($x' \leftrightarrow x''$) çarpanı $2$: $\frac{1}{2} \times 2 = 1$.
- Dış köşe ve dış propagatör normalizasyonu: $\kappa$ (dış $E_k$) $\times \frac{1}{H^2}$ ($\Omega^2 = (Hu)^{-2}$'den) $\times \left(\frac{H^2}{8\pi^2}\right)^2$ (iki dış $N/L$ propagatör) $\times \frac{\kappa^2}{\pi^4}$ (YTW26 Tablo 5/6/7'nin $\kappa^2/\pi^4$ çarpanı) $= \frac{\kappa^4 H^2}{2^6 \pi^8}$.
- `[BR]` (3.50) birimi $\frac{\kappa^4 H^2}{2^7 \pi^4}$'e bölünce: $\frac{2}{\pi^4}$.
- Schwinger–Keldysh birleşimi $2\,\mathrm{Re}[T(++) - T(+-)]$ ile çarpınca:
  $$\text{Ön çarpan} = -\frac{4}{\pi^4}\,\mathrm{Re}\big[T(++) - T(+-)\big].$$
- **İlk ilkelerden türetilen kalibrasyon sabiti:** $C_{\text{türetilen}} = 1$.

### 2.2. Kalibrasyon Karşılaştırması (`2b_fixed`)

| Nicelik | `[BR]` (3.50) Hedef ($\delta$-dahil) | `2b_fixed` ($C=1$) | Oran ($C_{\text{uydurulan}}$) | Fark |
|---|---:|---:|---:|---:|
| $\alpha\;(L_{UH}^2)$ | $234$ | $234$ | **$1$ (tam)** | **$0$** |
| $\gamma\;(L_{UH}^2)$ | $-\frac{400}{3}$ | $-\frac{400}{3}$ | **$1$ (tam)** | **$0$** |

- **Uydurulan kalibrasyon sabiti:** $C_{\text{uydurulan}} = 1$ (hem $\alpha$ hem $\gamma$ için özdeş, ayarlama sıfır).
- **`(2a)` için:** Hiçbir sabit ayarlanmadan doğrudan $C = 1$ ile hesaplanmıştır.

---

## 3. Adım 1: YTW26 Tablo 1, 5, 6, 7 Aktarım Denetimleri ve Bulunan Baskı Hataları

Tablo 1, 5, 6, 7 doğrudan `sources/2611.02120v1-2.pdf` dosyasından `decisive/A/ytw_tables.py` içine aktarılmış ve `decisive/A/step1_final_verify.py` ile dört bağımsız sınamadan geçirilmiştir (üç farklı genel $x \neq x'$ noktasında: $(a,a')=(3,5),(2,7),(11,4)$):
- **1A — Yansıma simetrisi (YTW26 (38)–(39)):** 7 öz-yansımalı satır ($i \in \{1,2,9,12,13,18,21\}$).
- **1B — `[BR-SE]` Tablo 4a/4b karşılaştırması:** `code/A3/printed_targets.wl` (yalnız Adım 1 için izinli) ile $x \neq x'$'te 256 tensör bileşeninin hem $\log^0$ hem $\log^1$ kısımları.
- **1C — Doğrudan $D=4$ Euler–Lagrange hayalet döngüsü:** YTW26 (11) ve (13)'ten sıfırdan hesaplanan hayalet döngüsünün $x \neq x'$'te Tablo 5 ile 256 bileşende karşılaştırılması + Tablo 5'te $\log^1$ kısmının tamamen sıfır olduğunun doğrulanması.
- **1D — İki bacaklı Ward özdeşliği (YTW26 (86)):** Toplam öz-enerji (Tablo 6 + Tablo 7) için $x \neq x'$'te 16 bileşenin tamamı.

### 3.1. Sınama Özeti (`step1_final_verify.py`)

| Sürüm | 1A Yansıma | 1B `[BR-SE]` ($\log^0 / \log^1$) | 1C EL Hayalet ($\log^0 / \log^1$) | 1D Ward (86) ($\log^0 / \log^1$) |
|---|---|---|---|---|
| **`PRINTED` (birebir PDF)** | `PASS` (7/7) | `FAIL` (256/256, 49/256 fark) | `FAIL` (232/256, 0/256 fark) | `FAIL` (16/16, 16/16 sıfır değil) |
| **`FIXED` (aşağıdaki baskı hataları düzeltilmiş)** | **`PASS` (7/7)** | **`PASS` (0/256, 0/256 — 3/3 nokta)** | **`PASS` (0/256, 0/256 — 3/3 nokta)** | **`PASS` (0/16, 0/16 — 3/3 nokta)** |

### 3.2. Doğrulanan YTW26 PDF Baskı Hataları (Tümü Yalnız Adım 1 Bağımsız Testleriyle Gerekçelendirilmiştir)

**Tablo 5 (Hayalet döngüsü — YTW26 (11)+(13) doğrudan EL hesabı, düz uzay limiti ve $\ln^2/\ln$ öncü türev $-2\times$ tutarlılığı ile kanıtlanmıştır):**
1. **Satır 1, $\ln^2$:** $-\partial^8 \to -7\partial^8$ (ayrıca düz uzay hayalet döngüsü ve Satır 1 $\ln$ sütunundaki $+\frac{7}{8}\partial^8$ ile $-2\times$ oranı gerektirir) ve $-12(aa')^2 H^4\partial^4 \to +12(aa')^2 H^4\partial^4$.
2. **Satır 7, $\ln^2$:** $+12a'^2 H^2\partial^4 \to +6a'^2 H^2\partial^4$.
3. **Satır 11, $\ln^2$:** $+(a+a')H\partial^6 \to -(a+a')H\partial^6$ (ayrıca Satır 11 $\ln$ sütunuyla $-2\times$ oranı gerektirir) ve $+2aa'(a-a')H^3\partial^4 \to +6aa'(a-3a')H^3\partial^4$.
4. **Satır 12, $\ln$:** Payda $2^{10}\cdot 3\cdot\pi^4 \to 2^9\cdot 3\cdot\pi^4$ (diğer 13 satırın tamamı $2^9\cdot 3\cdot\pi^4$ paydalıdır ve $-2\times$ oranı $2^9\cdot 3$'ü zorunlu kılar).
*(Not: Satır 9 $\ln$ sütununda $\partial^4$ ile $\partial^6$ arasında eksik `$+$` işareti vardır; her iki terim de $x \neq x'$'te sıfırlanır.)*

**Tablo 6 ve 7 (Toplam graviton + hayalet — hem `[BR-SE]` Tablo 4a/4b eşleşmesi 256/256 $\to$ 0/256 hem de iki bacaklı Ward özdeşliği (86) 16/16 $\to$ 0/16 ile bağımsız olarak kanıtlanmıştır):**
5. **Satır 21, $\ln^2$ (Tablo 6) ve $\ln$ (Tablo 7):** Paydada eksik $5$ çarpanı: $2^{10}\cdot\pi^4 \to 2^{10}\cdot 5\cdot\pi^4$ ve $2^9\cdot\pi^4 \to 2^9\cdot 5\cdot\pi^4$.
6. **Satır 19, $\ln$ (Tablo 7):** PDF'te bozuk parantezli `[19a+6a')` satırında $-6aa'(\partial_0 + aH)\partial^2 \to -6aa'(-2\partial_0 + aH + 3a'H)\partial^2$.
7. **Satır 18, $\ln^2$ (Tablo 6):** $-(16a^2+3aa'+16a'^2)H^2\partial^4 \to -(16a^2+57aa'+16a'^2)H^2\partial^4$ ve $-(aa')^2 H^4(28\partial^2 + 52\partial_0^2 - 48(a-a')H\partial_0) \to -(aa')^2 H^4(60\partial^2 + 24\partial_0^2 - 24(a-a')H\partial_0)$.
8. **Satır 18, $\ln$ (Tablo 7):** $+31aa'(a-a')H^3\partial_0\partial^2 \to +17aa'(a-a')H^3\partial_0\partial^2$ ve $-aa'H^2[(42a^2-73aa'+42a'^2)H^2\partial^2 + 52aa'H^2\partial_0^2 - 48aa'(a-a')H^3\partial_0] \to -aa'H^2[(-42a^2+37aa'-42a'^2)H^2\partial^2 + 26aa'H^2\partial_0^2 - 72aa'(a-a')H^3\partial_0]$.

---

## 4. Kapsam, Kullanılan Kütüphaneler, Yöntem ve Epistemik Etiketler

### 4.1. Kullanılan İzinli Kütüphaneler ve Özgün Kod
- **İzinli integral altyapısı (yalnız integral alıcı olarak):** `code/lib/Core.wl`, `code/lib/Spatial.wl`, `code/lib/TimeIntegrals.wl`, `code/lib/Assemble333.wl`.
- **Adım 1 karşılaştırma dosyası (yalnız Adım 1'de):** `code/A3/printed_targets.wl`.
- **Yasak dosyalar:** `code/A4/*`, `code/A5/*`, `code/lib/{Tensor,Vertices,InnerLoop,OuterLoop,SelfEnergy}.wl`, `agy/*` (yalnız Python yorumlayıcısı `agy/py_check/.venv/bin/python` çalıştırıldı), `notes/A5_design.md` §7+, `LEDGER.md` A5 Devam+, `notes/agent_reports/`, `audit_final/` kesinlikle açılmadı, yüklenmedi ve kullanılmadı.
- **Sıfırdan yazılan özgün kodlar (`decisive/A/`):**
  - `ytw_tables.py`, `step1_final_verify.py` (YTW26 aktarımı + 4 bağımsız doğrulama),
  - `step2_props_and_outer.py` ($D=4$ propagatör eşdeğerliği 0/256 + 0/16; `[BR]` (2.4)'ten sıfırdan dış kübik köşe türetimi ve (3.6) ile 5/5 rastgele tensör doğrulaması; dış halka `O_out` inşası ve türevsiz $L(w)L(z)$ bloklarının sıfır olduğunun kanıtı),
  - `step3_build_integrands.py`, `step4_build_2a_integrands.py`, `step4_build_delta_2a.py` (21 `[BR-SE]` bazında tam düzenlenmiş türevlerle $O(3)$-değişmez kasılma ve `++`/`+-` integrand üretimi),
  - `step4_rebuild_masterWY_clean.wl` (çift-loglu 14 uzaysal master $\mathrm{masterWY}[\{l,m,n\}]$ için $\mathrm{Re}(M_w,M_y,M_z) > 0$ bölgesinde **küresel holomorfik** özgün analitik inşaa — yalnızca $\operatorname{Li}_2\!\left(\frac{M_y-M_w-M_z}{2M_y}\right)$, $\ln M_y$, $\ln(M_w+M_y+M_z)$ içerir; sahte $M_y=M_w+M_z$ ve $\beta=2\alpha$ dal kesimleri yoktur; 14/14 master hem $M_y < M_w+M_z$ hem $M_y > M_w+M_z$ rejiminde gerçel ve 1B `NIntegrate` ile $10^{-25}$–$10^{-27}$ uyumludur),
  - `step4_eval_2a_single.wl`, `step4_eval_2a_dlog.wl` (tek-log, çift-log 1-değişkenli ve çift-log 2-değişkenli $\ln\beta\ln(\alpha+\beta)$ tam analitik + 25 basamak `NIntegrate` doğrulamalı değerlendiriciler),
  - `test_polylog_contrib.wl`, `check_lnH2_sum.wl`, `step5_independent_numcheck.wl`, `step5_check5c_timenum.wl`, `step5_direct_2d_nint.wl` (bağımsız sayısal doğrulama ve toplam kuralı denetimleri).

### 4.2. Adım Bazında Epistemik Etiketler

| Adım / Bileşen | Durum | Epistemik Etiket | Doğrulama Kanıtı |
|---|---|---|---|
| YTW26 Tablo 5, 6, 7 aktarımı ve 8 baskı hatası | Tamamlandı | **Hesaplandı & Doğrulandı** | `step1_final_verify.py`: Refl 7/7, `[BR-SE]` 0/256, EL hayalet 0/256, Ward (86) 0/16 (3 nokta) |
| $D=4$ propagatör eşdeğerliği & `[BR]` (2.4) dış köşesi | Tamamlandı | **Türetildi & Hesaplandı** | `step2_props_and_outer.py`: 0/256 graviton, 0/16 hayalet, 5/5 (2.4)=(3.6), 0 türevsiz $L(w)L(z)$ |
| Dış halka × $T_1\dots T_{21}$ düzenlenmiş integrandlar | Tamamlandı | **Hesaplandı** | $O(3)$ değişmezliği tüm kanallarda tam; `(2b_fixed)` ile $C=1$ tam kalibrasyon |
| `(2b)` kalibrasyon (`2b_fixed` ve `2b_printed`) | Tamamlandı | **Hesaplandı** | `2b_fixed`: $\alpha=234, \gamma=-400/3$ (fark $0$, $C_{\text{türetilen}}=C_{\text{uydurulan}}=1$) |
| 14 çift-loglu master (`masterWY_cache.wl`) | Tamamlandı | **Türetildi & Sayısal Doğrulandı** | `step4_rebuild_masterWY_clean.wl`: 14/14 küresel holomorfik, $\partial_{M_w^2}$ ve $M_y=M_w+M_z$ geçişli 1B `NIntegrate` $10^{-25}$ |
| Yüksek-$m$ `Spatial.wl` masterları ($m \le 6$) | Tamamlandı | **Sayısal Doğrulandı** | `step5_independent_numcheck.wl`: ham Bessel `NIntegrate` ile $10^{-17}$–$10^{-25}$ uyum |
| `PolyLog[2, (My-Mw-Mz)/(2 My)]` katkısının $L_{UH}^2$'ye sıfır olması | Tamamlandı | **Analitik & Sayısal Kanıtlandı** | `test_polylog_contrib.wl` + çekişmeci denetim: $k=0$'da saf $O(u^{-4} L^0)$, $k=1$'de saf $O(u^{-3} L^1)$ ($-48 L_{UH}$ ve $+16 L_{UH}$); $L_{UH}^2, L_{UH}L_E, L_E^2$ katkısı kesin $0$ |
| 2-değişkenli $\ln\beta\ln(\alpha+\beta)$ (`++` çift-log) | Tamamlandı | **Analitik & Sayısal Doğrulandı** | `step4_eval_2a_dlog.wl`: her 4 kanalda tam analitik integral vs `NIntegrate` farkı $< 10^{-25}$ |
| `(2a)` tek-log + çift-log + `delta_2a` | Tamamlandı | **Hesaplandı & Doğrulandı** | `step4_assemble_all.wl`: $u^{-5..-7}=0$, $\partial_{\ln\Lambda}=0$, $L_{UH}^3=0$, $(\ln H)^2$ kuralı $-544, +16$ tam eşleşme, 2B ham `NIntegrate` ($10^{-3}$–$3\times 10^{-4}$) |
| YTW26 yerel tablolarının ve $\ln(2\mu a/H)$'nin dışlanması | Kapsam kararı | **Varsayıldı (Görev Tanımı)** | Görev §2 gereği $L_{UH}^2$'yi etkilemeyen $x'=x''$ yerel terimler dahil edilmedi |

### 4.3. Bağımsız Çekişmeci İnceleme (Adversarial Audit) Özeti

Bağımsız bir çekişmeci inceleme alt ajanı (`decisive/A/` dışı ve yasak dosyalara kapalı) tüm `.py`/`.wl` dosyalarını, Adım 1 doğrulamasını, `{1,1,1,"y"}` içindeki atılan $f(r)$ parçasını, çift-log `PolyLog[2, -al/be]` katkısının `t -> 0` ve `t -> 1` asimptotiğini, çift-sert polinom kayma değişmezliğini ve $(\ln H)^2$ toplam kuralını yeniden doğrulamıştır:
- Yasak dosya ithali/yüklemesi: **0**.
- Python betiklerinde yasak değişken adı (`g, X, u, eta, d, f, w, tt`): **0** (yalnız iki yardımcı `.wl` betiğindeki `Module` içinde yerel `w` ve `f` adı saptanmıştır; hiçbir sonucu etkilemez).
- `{1,1,1,"y"}` atılan $f(r)$ parçası ve `PolyLog[2, -al/be]` katkısı: $L_{UH}^2$, $L_{UH}L_E$, $L_E^2$'ye katkıları bağımsız analitik + 2B `NIntegrate` ile kesin sıfır doğrulanmıştır.
- Çift-sert polinom kayması (`(wt*poly)(++) - (wt*poly)(+-)`): tüm 4 kanalda $\epsilon=0$'da özdeş sıfır, payda kutupsuz doğrulanmıştır.
- $(\ln H)^2$ toplam kuralı: bağımsız koşu ile $\alpha \to -544$, $\gamma \to +16$ teyit edilmiştir.
