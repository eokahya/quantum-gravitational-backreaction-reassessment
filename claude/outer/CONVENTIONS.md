# Dış halka (outer), KOD = B: uzlaşımlar, arayüz ve ön çarpan

Etiketler: **[hesaplandı]** kendi kodumuzla tam rasyonel aritmetikle sınandı; **[türetildi]** elle türetildi; **[gözlendi]** çıktıda görüldü; **[varsayıldı]** görev metninden ya da kaynaktan alındı, burada sınanmadı.

Kaynaklar: [BR] = `sources/9602316v3.pdf`; YTW26 = `sources/2611.02120v1-2.pdf`.

## 0. Dosyalar

| Dosya | İçerik |
|---|---|
| `outer_tensor.wl` | Teslim edilen paket: köşe (79), dış çizgiler, soyut indis motoru, 21'lik taban, `otOuter`, `otIntegrand`, `otIntegrandTensor`, `otOrdered`, `otReflect`, `otTSub`, `otLogCensus`, `otLoadCache` |
| `runner333.wl` | İzinli integral alıcılar (`Spatial.wl`, `TimeIntegrals.wl`, `Assemble333.wl`) için küçük koşturucu: `rnTime`, `rnAssemble` |
| `build_outer.wl` → `cache/outer_functions.mx`, `outer_functions.m` | 2 izdüşüm × 2 k × 21 taban = 84 dış fonksiyon (okunur biçim: kütüphane sembolleri) |
| `vertex_check.wl` | (79) ↔ [BR] (2.4) Euler–Lagrange ↔ Einstein–Hilbert, bileşen düzeyinde |
| `test_vertex_abstract.wl` | Soyut indisli köşe = bileşen köşesi |
| `test_322.wl` | Bilinen sonuç: [BR] (3.22) $\gamma_{1,13}$ |
| `test_outer_components.wl` | 84 dış fonksiyonun bağımsız bileşen hesabıyla sınanması |
| `test_outer_props.wl` | Yansıma, log yapısı, H/κ/π içermeme, arayüz tutarlılığı |
| `test_propagator.wl` | YTW26 D=4 propagatörü = [BR] (2.14)–(2.15) |
| `test_runner.wl` | Koşturucu + birim dönüşümü [BR] (3.44)→(3.49)'u veriyor |
| `test_smoke_schemeB.wl` | TW, TY, TZ içeren ağırlıklarla zincirin çalıştığı (bilinen cevap yok) |
| `src/` | PDF'lerden metin ve (79), (9), (3.22), (14)–(15) kırpıntıları (aktarım kanıtı) |

Her `*.wl` için çıktı `*.out` dosyasında. Bütün kontroller PASS (bkz. §9). Çalıştırma: `wolframscript -file X.wl`; `build_outer.wl` ≈ 8 s, `test_runner.wl` ≈ 95 s, diğerleri < 20 s.

## 1. Koordinatlar ve YTW26 → [BR] sözlüğü

- [BR] koordinatları: $x^0=u$ (konform zaman, $u=-\eta_{\rm YTW}$), $\eta={\rm diag}(-1,1,1,1)$, $t^\mu=\delta^\mu_0$, $t_\mu=-\delta^0_\mu$, $\Omega=a=1/(Hu)$, $g=\Omega^2(\eta+\kappa\psi)$, $\kappa^2=16\pi G$. YTW26'nın $h$'si [BR]'nin $\psi$'si (aynı geometrik tensör). **[türetildi]**
- Sözlük (geometrik özdeşlikler, $\partial_\eta=-\partial_u$ olduğundan) **[türetildi; bileşen olarak hesaplandı: `test_propagator.wl`]**:
  - $\delta^0_\mu$ (alt indis, YTW) $= t_\mu$ ([BR]); $\delta^\mu_0$ (üst indis, YTW) $= -t^\mu$; iki tanesinin çarpımında işaret düşer.
  - $h_{\beta0}$ (YTW) $= -\psi_{\beta\rho}t^\rho$; $\partial_0^{\rm YTW}=-\partial_u$; $a^{D-1}H\big|_{D=4}=\Omega^2/u$.
  - YTW $\Delta\eta=\eta-\eta'$, $x\to x'$, $x'\to x''$ için $=u''-u'$ (biçimsel limitte $=TY$).
  - YTW (33) ve (105) $\Delta x^2_{++}$ = [BR] (2.16a); (106) $\Delta x^2_{+-}$ = [BR] (2.16c).
- İndis yazımı konumdan bağımsız: tekrarlanan her indis $\eta$ ile kasılır. Kodda `et[a,b]` $=\eta$, `vec[tV|wV|yV|zV, a]` vektörler, `dot[p,q]` iç çarpım.

## 2. Düzenleme (şema B), nokta çarpımları, varyasyonlar, yansıma

- Ayrımlar ([BR] (3.1)): $w=x-x'$, $y=x'-x''$, $z=x''-x$. Düzenlenmiş kareler $W2, Y2, Z2$ ([BR] (3.2), Tablo 1).
- **Kesin türev kuralı (görev uzlaşımı)** **[varsayıldı]**: düzenlenmiş çizginin türevi düzenlenmiş fonksiyonun kesin türevi. Böylece $\partial_\mu W2=2w_\mu$ ($x$'e göre), $\partial_\mu Z2=-2z_\mu$, $\partial'_\mu Y2=2y_\mu$; vektörlerin zaman bileşenleri düzenlenmiş semboller: $t\cdot w=TW$, $t\cdot y=TY$, $t\cdot z=TZ$. Konform çarpanlar ($u,u_1,u_2$ açık) düzenlenmez.
- Nokta çarpımları (`otDotRules`), uzaysal kapanış $\vec r_w+\vec r_y+\vec r_z=0$'dan **[türetildi]**:
  $t\cdot t=-1$, $w\cdot w=W2$, $y\cdot y=Y2$, $z\cdot z=Z2$,
  $w\cdot z=\tfrac12(Y2-W2-Z2)+\tfrac12(TY^2-(TW+TZ)^2)$,
  $w\cdot y=\tfrac12(Z2-W2-Y2)+\tfrac12(TZ^2-(TW+TY)^2)$,
  $y\cdot z=\tfrac12(W2-Y2-Z2)+\tfrac12(TW^2-(TY+TZ)^2)$.
  Biçimsel limitte ($TW+TY+TZ=0$) [BR] (3.21) geri gelir **[hesaplandı]**.
- Varyasyonlar ($u\le u_1\le u_2$, $\alpha=u_1-u$, $\beta=u_2-u_1$; `otTSub`, `rnTSub`) **[türetildi, [BR] Tablo 1'den]**: $T_X=\sigma_X(d_X-i\epsilon)$, $\sigma_Xd_X$ = biçimsel $t\cdot X$:
  - $++$: $TW=\alpha-i\epsilon$, $TY=\beta-i\epsilon$, $TZ=-\alpha-\beta+i\epsilon$;
  - $+-$: $TW=\alpha-i\epsilon$, $TY=\beta+i\epsilon$, $TZ=-\alpha-\beta-i\epsilon$.
  `Assemble333.wl`'nin `massSub`'ı ile tutarlı: $T_X^2=-M_X^2$, $M_X=i(d_X-i\epsilon)$. $\epsilon\to0$'da $TW=u_1-u$, $TY=u_2-u_1$, $TZ=u-u_2$.
- Yansıma $x'\leftrightarrow x''$ (`otReflect`): $u_1\leftrightarrow u_2$, $W2\leftrightarrow Z2$, $TW\to-TZ$, $TZ\to-TW$, $TY\to-TY$. Kapanış formülleri bu dönüşümle kendi içinde tutarlı **[hesaplandı: `test_outer_props.wl` (1)]**.

## 3. Kübik köşe: YTW26 (79), D = 4

- (79) PDF'ten elle aktarıldı (`src/eq79.png`), [BR] diline sözlükle çevrildi (`outer_tensor.wl` §2, bileşen hali `vertex_check.wl`). $E^{\mu\nu}=\delta S_3/\delta\psi_{\mu\nu}$ (simetrik türev), $E=E_0-\partial_cE_1^c$; (79)'daki $\partial_\alpha\{\dots\}$ terimleri $-\partial_cE_1^c$'dir.
- **Baskı hatası (YTW26 (79), 4. terim)** **[hesaplandı]**: basılı $\;+(\tfrac D2-1)a^{D-1}H\sqrt{-\tilde g}\,\tilde g^{\alpha\gamma}\tilde g^{\delta(\mu}\delta^{\nu)}_0h_{\gamma\delta,\alpha}$
  doğrusu (YTW26'nın kendi (9)'undaki açık $h_{\delta0}$'ın türevi): $\;+(\tfrac D2-1)a^{D-1}H\sqrt{-\tilde g}\,\tilde g^{\alpha(\mu}\delta^{\nu)}_0\,\tilde g^{\gamma\delta}h_{\gamma\delta,\alpha}$.
  Gerekçe, sonuca bakmadan üç bağımsız denetim:
  1. Düzeltilmiş (79) = [BR] (2.4)'ün kübik kısmının Euler–Lagrange ifadesi, rastgele 2-jetlerde, üç tohum; ayrıca $E_0$ ve $E_1$ ayrı ayrı (yani k = 0/1 ayrımı da [BR] ile aynı). Basılı hali tutmuyor (fark yalnız $E^{0\nu}$ bileşenlerinde).
  2. Düzeltilmiş (79) = Einstein–Hilbert eyleminin $\kappa^1$ mertebesi, $-(\Omega^2/\kappa)\sqrt{-g}(G^{\mu\nu}+3H^2g^{\mu\nu})$, iki tohum; arka plan ($\kappa^{-1}$) sıfır. Basılı hali tutmuyor.
  3. Basılı 4. terimle [BR] (3.22) yeniden üretilmiyor; düzeltilmişle üretiliyor (§5).
  Bizim bütün hesabımız düzeltilmiş köşeyle yapıldı. Basılı köşe `otFourth = "printed"` ile seçilebilir (yalnız tanı için).
- Hat normalizasyonu: $E_0=\kappa\Omega^2\hat E_0$, $t_cE_1^c=\kappa\Omega^2\hat E_1$ ($\Omega=\Omega(u)$). Soyut köşe 39 ($\hat E_0$) ve 35 ($E_1^{\mu\nu\alpha}$) terim; bileşen köşesiyle birebir **[hesaplandı: `test_vertex_abstract.wl`]**.
- İki alanlı köşe: simetrik polarizasyon $E(\psi_2,\psi_3)=\tfrac12P(\cdot;2,3)$, her monom $AB\to\tfrac12(A_2B_3+A_3B_2)$.

## 4. Dış çizgiler

- $i[\Delta](x;x')=\frac{H^2}{8\pi^2}\big[p_N\,N-p_L\,L\big]$, $p_N=2uu'/\Delta x^2$, $p_L=\ln(H^2\Delta x^2)$, $N_{ab,cd}=\eta_{ac}\eta_{bd}+\eta_{ad}\eta_{bc}-\eta_{ab}\eta_{cd}$, $L_{ab,cd}=\bar\eta_{ac}\bar\eta_{bd}+\bar\eta_{ad}\bar\eta_{bc}-2\bar\eta_{ab}\bar\eta_{cd}$, $\bar\eta=\eta+tt$ ([BR] (2.14)–(2.15)).
- YTW26 (12)–(15), (21)–(23) D=4'te bununla aynı: $T^A+T^B+T^C=N$, $T^A=L$, $i\Delta_B=i\Delta_C=i\Delta_N$, $i\Delta_A=i\Delta_N-\frac{H^2}{8\pi^2}\ln(\tfrac14H^2\Delta x^2)$; ayrık noktalarda (16) sağlanıyor; hayalet (13) = [BR] (2.15b) **[hesaplandı: `test_propagator.wl`]**.
- Logdaki $\tfrac14$ (yani $L\cdot\frac{H^2}{8\pi^2}\ln4$ sabiti) dış çizgilerde atıldı; dış çizgiler `Log[H^2 W2]`, `Log[H^2 Z2]` taşıyor. Bu sabitin $\ln^2(Hu)$'yu etkilemediği **[varsayıldı]** (görev metni; LEDGER K1). İç çekirdekte de aynı uzlaşım önerilir: $f_3=\ln(H^2Y2)-2\ln2$, $f_2=(\ln(H^2Y2)-2\ln2)^2$; iç ekip sabiti tutarsa bunu açıkça bildirsin.
- Dış çizgilerde yalnız $x$ ucunda, en çok bir türev var (köşeden); $x'$, $x''$ uçlarında türev yok (Σ 1PI). Dolayısıyla dış çizgilerden ne eş-zaman temas terimi ne δ çıkar **[türetildi]**. $x$'te türev: $\partial_c p_N(x,x')=2u_1(-t_c/W2-2u\,w_c/W2^2)$, $\partial_cp_L=2w_c/W2$; $x''$ çizgisi için $\partial_cp_N=2u_2(-t_c/Z2+2u\,z_c/Z2^2)$, $\partial_cp_L=-2z_c/Z2$ ($\partial_cu=-t_c$).

## 5. Dış tensör

- Tanım: $\hat O^{(k)}_{iA\,iB,\,iR\,iS}=\Pi^{\mu\nu}\,\hat E_k(\cdot;2,3)_{\mu\nu}\big[\hat\Delta_{(2)}(x;x')_{\cdot\cdot,iA\,iB}\,\hat\Delta_{(3)}(x;x'')_{\cdot\cdot,iR\,iS}\big]$, $\hat\Delta=p_NN-p_LL$. İzdüşüm $\Pi$: `"alpha"` $=\eta^{\mu\nu}$, `"gamma"` $=t^\mu t^\nu$ ([BR] (3.18)). $k=0$: $\hat E_0$; $k=1$: $t_c\hat E_1^c$, $\partial_u$ integrallerin dışında ([BR] (3.17), (3.26)).
- $\langle E\rangle=\langle E_0\rangle+\partial_u\langle t_cE_1^c\rangle$ (homojenlik; $t_cE_1^c=-E_1^0$) **[türetildi]**.
- $a\bar\eta_{\mu\nu}+c\,t_\mu t_\nu$ için $\alpha=3a-c$, $\gamma=c$; yani $a=\tfrac13(\alpha+\gamma)$, $c=\gamma$ ([BR] (3.27)) **[türetildi]**.
- `otOuter[proj,k,i]` $=\hat O^{(k)}\cdot B_i$: $u$ (iç sembol `uE`), $u_1,u_2,W2,Y2,Z2,TW,TY,TZ$ ve `LW`, `LZ` (= `Log[H^2 W2]`, `Log[H^2 Z2]`) içinde rasyonel. Okunur hali `outer_functions.m` (kütüphane sembolleriyle). Monom sayıları (21 taban toplamı): α $k=0$: 1280, α $k=1$: 410, γ $k=0$: 1441, γ $k=1$: 360 **[gözlendi]**.
- Normalizasyon ve simetri çarpanı: $\tfrac12P$ ile kurulan $\hat O$, $x'\leftrightarrow x''$ altında simetriktir (bütün 84 fonksiyon için $O_i(x;x'',x')=s_iO_{\pi(i)}(x;x',x'')$, $s_i=-1$: (5,6), (10,11), (14,15), (19,20) çiftleri; YTW26 (38)–(39) ile aynı desen) **[hesaplandı]**. [BR]'nin $I$'sı $\sum_iV_i(1;2,3)$ ile kurulmuş ve simetrik değil; integral içinde ikisi eşdeğer: bizim $\hat O = \tfrac12[I_{\rm BR}+I_{\rm BR}^{\rm yans}]$.
- **Bilinen sonuç testi** **[hesaplandı: `test_322.wl`]**: $u^{-2}\hat O^{(k)}_{\gamma,13}$ (biçimsel limit) = [BR] (3.22)'nin $x'\leftrightarrow x''$ simetrikleştirmesi, $k=0$ ve $k=1$ için tam. (3.22)'nin ön çarpanı $\kappa H^2/(2^6\pi^4)=\kappa\Omega^2(H^2/8\pi^2)^2u^2$, yani parantez $=u^{-2}\hat O$. A5_design §6'daki "A4 tensörü iki bağlanmayı içerir, sonuç ½ ile çarpılır" muhasebesiyle uyumlu: bizim $\hat O$ = A4 tensörünün yarısı.
- **Bağımsız bileşen sınaması** **[hesaplandı: `test_outer_components.wl`]**: 84 fonksiyonun hepsi, bileşen köşesinin açık propagatör alanları üzerinde $\tfrac12[E(\psi_2+\psi_3)-E(\psi_2)-E(\psi_3)]$ ile değerlendirilmesine eşit (biçimsel limit, sayısal nokta, log'lar kesin).
- Log yapısı: her dış monomda en çok bir dış log ($\ln W2$ ya da $\ln Z2$, ikisi birden asla) **[hesaplandı]**. Log taşıyan tabanlar: α, γ $k=0$: $\{1,2,7,8,12\}$; α $k=1$: $\ln W2$: $\{1,2,3,5,7,8,12,17,20,21\}$, $\ln Z2$: $\{1,2,4,6,7,8,12,16,19,21\}$; γ $k=1$: ayrıca 11 ($\ln W2$) ve 10 ($\ln Z2$) **[gözlendi]**.

## 6. İç çekirdek arayüzü

- **Girdi:** $K^{iA\,iB,\,iR\,iS}(x',x'')=-i\big[{}^{iA\,iB}\Sigma^{iR\,iS}\big](x';x'')$, YTW26 normalizasyonunda (yani $\kappa^2$, $H$, $\pi$, $a=1/(Hu_1)$, $a'=1/(Hu_2)$ dahil), **$++$ fonksiyonel biçimi, kutupluluk işareti olmadan** (YTW kuralı 4'teki $-1$'ler koşturucuda $2\,{\rm Re}[T(++)-T(+-)]$ ile uygulanır), [BR] koordinatlarında, şema B'de ($y$'nin zaman bileşeni $TY$), ayrık noktalarda (yerel tablolar ve iç T* temas terimleri yok, **[varsayıldı]**, görev metni). $iA\,iB$: $x'$ ucu (dış çizgi 2), $iR\,iS$: $x''$ ucu (dış çizgi 3). YTW'nın türevsiz $\partial$'sı $\partial/\partial x'$'dür, $f_j(x'-x'')$ üzerinde $\partial_\mu F(Y2)=2y_\mu F'$.
- **Taban** (YTW26 Tablo 1 sırası; $\delta_0\to t$, $\partial\to y$; simetrikleştirme birim normlu, ör. $t^{(a}y^{b)}=\tfrac12(t^ay^b+t^by^a)$; $a\,b=iA\,iB$, $r\,s=iR\,iS$):
  1 $\eta^{ab}\eta^{rs}$; 2 $\eta^{a(r}\eta^{s)b}$; 3 $\eta^{ab}t^rt^s$; 4 $t^at^b\eta^{rs}$; 5 $\eta^{ab}t^{(r}y^{s)}$; 6 $t^{(a}y^{b)}\eta^{rs}$; 7 $\eta^{ab}y^ry^s$; 8 $y^ay^b\eta^{rs}$; 9 $t^{(a}\eta^{b)(r}t^{s)}$; 10 $t^{(a}\eta^{b)(r}y^{s)}$; 11 $y^{(a}\eta^{b)(r}t^{s)}$; 12 $y^{(a}\eta^{b)(r}y^{s)}$; 13 $t^at^bt^rt^s$; 14 $t^at^bt^{(r}y^{s)}$; 15 $t^{(a}y^{b)}t^rt^s$; 16 $t^at^by^ry^s$; 17 $y^ay^bt^rt^s$; 18 $t^{(a}y^{b)}t^{(r}y^{s)}$; 19 $t^{(a}y^{b)}y^ry^s$; 20 $y^ay^bt^{(r}y^{s)}$; 21 $y^ay^by^ry^s$.
  Dikkat: YTW'nın $\delta^\mu_0$'ları üst indisli; tek sayıda $\delta_0$ içeren tabanlarda (5, 6, 10, 11, 14, 15, 19, 20) [BR]'ye geçerken $-1$ çıkar, çift sayıdakilerde (3, 4, 9, 13, 16, 17, 18) çıkmaz (§1). $C_{ij}$ içindeki açık $\partial_0$'lar için $\partial_0^{\rm YTW}=-\partial_{u_1}$; kovaryant $\partial^\mu$ işaret değiştirmez.
- **Çağrı:** `otIntegrand[{c1,...,c21}, proj, k]` ($c_i$: $u_1,u_2,Y2,TY$, `Log[H^2 Y2]`, `kappa`, `H`, `Pi` içerebilir) ya da tensör biçimi için `otIntegrandTensor[K, proj, k]` (`et`, `etb`, `vec[tV, .]`, `vec[yV, .]`, serbest `iA iB iR iS`). Çıktı: $I_k$, $u,u_1,u_2,W2,Y2,Z2,TW,TY,TZ$, `Log[H^2 W2|Y2|Z2]` monomları; `Assemble333.wl`'nin `weightsByType` biçiminde. Sıralı bölge için `otOrdered[I] = I + otReflect[I]` ([BR] (3.24b)).
- Sağlama: fiziksel bir $K$ için $I_k$ içinde $\kappa$, $H$ (log dışında) ve $\pi$ kalmamalı.
- **Çok-log uyarısı (önemli)** **[türetildi + gözlendi]**: Bu düzende (türevler Σ'nın içinde) dış çizginin logu ile Σ'nın ayrık noktadaki $\ln(H^2Y2)$ terimleri çarpılınca `Log[H^2 W2] Log[H^2 Y2]` (ya da $Z2\cdot Y2$) monomları doğar. [BR] düzeninde ($\partial'_1,\partial''_1$ dış çizgide) en çok bir log vardır; burada fark, $x'$, $x''$'de kısmi integrasyonla aktarılan türevlerden gelir. `Spatial.wl` ve `TimeIntegrals.wl` monom başına yalnız bir log alıyor; `runner333.wl` (`rnCheck`) böyle monomlarda durur, `otLogCensus`/`otMultiLogQ` sayar. (2b) için sorun yok: hayalet Σ'sı ayrık noktalarda gerçek log içermiyorsa (görev metni; Tablo 5 denetimi iç ekipte) iç log yok. (2a) için iki-loglu masterlar ya da log taşıyan terimlerde türevlerin dış çizgilere geri aktarılması (δ ve başlangıç yüzeyi terimleriyle) gerekir. Hangi $c_i$'lerin tehlikeli olduğu §5'teki log tabanları listesindedir.

## 7. Ön çarpanın ilk ilkelerden türetilmesi **[türetildi]**

1. Amputasyon (Schwinger–Dyson; $S_2=\tfrac12\psi D\psi$): $D^{\alpha\beta}{}_{\mu\nu}\langle\kappa\psi_{\alpha\beta}\rangle=a\bar\eta_{\mu\nu}+c\,t_\mu t_\nu=-\kappa\langle E_{\mu\nu}(x)\rangle$, $E=\delta S_3/\delta\psi$ (LEDGER A2 kuralı).
2. 3-3-3 topolojisinde $\langle E\rangle=\langle Q(\psi,\psi)\rangle$, $\delta\langle\psi(x_2)\psi(x_3)\rangle=\sum_{s's''}\int\!\!\int i\Delta^{+s'}(x_2;x')\,[-i\Sigma^{s's''}](x';x'')\,i\Delta^{s''+}(x'';x_3)$; $-i\Sigma=i^2\langle E'E''\rangle_c$ (YTW (78)), kutupluluk çarpanı $s's''$. Eşdeğer yol: $\tfrac{i^2}{2!}\langle E(x)S_3S_3\rangle$, iki bağlanma $x'\leftrightarrow x''$ ile eşit, $2!$'yi götürür. Sonuç: $\langle E_{\mu\nu}\rangle=\sum s's''\int d^4x'd^4x''\,O^{\rm tam}_{\mu\nu}\cdot K^{s's''}$, $O^{\rm tam}=\tfrac12P[i\Delta\,i\Delta]=\kappa\Omega^2\big(\tfrac{H^2}{8\pi^2}\big)^2\hat O$.
3. Böylece $\alpha_k=-\kappa\cdot\kappa\Omega^2\big(\tfrac{H^2}{8\pi^2}\big)^2\sum s's''(\partial_u)^k\int\!\!\int\hat O_k\cdot K=\frac{\kappa^4H^2}{2^{12}\pi^8}\sum s's''(\partial_u)^k\int\!\!\int(uu_1u_2)^{-2}I_k$ ile
   $$I_k=-\frac{2^6\pi^4}{\kappa^2}\,u_1^2u_2^2\;\hat O_k\cdot K\;=\;-\hat O_k\cdot\hat K,\qquad K=\frac{\kappa^2}{2^6\pi^4u_1^2u_2^2}\hat K,\quad \hat K=-\langle\hat E'\hat E''\rangle .$$
   $\kappa^4H^2/(2^{12}\pi^8)$ = [BR] (3.28). İşaret: $-\kappa\cdot(-\langle E'E''\rangle)=+$, [BR] (3.9a)'nın pozitif işaretiyle aynı; (2b)'de Fermi $-1$'i YTW'nın hayalet $-i\Sigma$'sının içinde.
4. In-in: $x'$ ya da $x''$ $x$'in geçmiş ışık konisi dışındaysa varyasyonlar sadeleşir: $u',u''\in[u,1/H]$, uzaysal $\mathbb R^3$. Sıralama ([BR] (3.24b)): $\int_u^{\Lambda}\!du'\!\int_u^{\Lambda}\!du''\,I=\int_u^\Lambda\!du_1\!\int_{u_1}^\Lambda\!du_2\,[I(x,x',x'')+I(x,x'',x')]$, $\Lambda=1/H$; ek $\tfrac12$ yok.
5. SK: $u\le u_1\le u_2$'de $T(--)=T(++)^*$, $T(-+)=T(+-)^*$ ([BR] s. 40, LEDGER A2 #5) ⇒ $\sum s's''T=2\,{\rm Re}[T(++)-T(+-)]$.
6. **Birim dönüşümü:** $T(v)=\int_u^\Lambda du_1\int_{u_1}^\Lambda du_2\,(uu_1u_2)^{-2}\int d^3r'd^3r''\,[I+I^{\rm yans}]_v$ (masterlar bütün uzaysal çarpanları, $8\pi^2$ ve $(2\pi)^2$ dahil, içeriyor) ise
   $$\frac{\alpha,\gamma}{\kappa^4H^2/(2^7\pi^4)}=\frac{1}{2^5\pi^4}\,(\partial_u)^k\,2\,{\rm Re}\big[T(++)-T(+-)\big].$$
   $k=1$ için $u^{-3}P(L_{UH},L_E)\to u^{-4}[-3P+\partial P/\partial L_{UH}]$ ($L_{UH}=\ln(Hu)$, $L_E=\ln(H\epsilon)$): $L_{UH}^aL_E^b$ ($a+b=2$) katsayısı $-3c_{ab}+(a+1)c_{a+1,b}$; yani $I_1$'in $\ln^3$ terimleri $\ln^2$'ye girer ([BR] (3.48a)→(3.49)).
7. **Sınama** **[hesaplandı]**: (i) dış normalizasyon: (3.22) testi (§5); (ii) zincir + birim dönüşümü: `test_runner.wl`, $I=u_1^2u_2\ln(H^2Y2)/(W2\,Y2^2Z2)$, $k=1$ ⇒ $\ln^3$: $1/16$, $\ln^2$: $7/32+\tfrac3{16}\ln2$ = [BR] (3.49) birebir.
8. **Kalibrasyon sabiti:** $K$ YTW normalizasyonunda verilirse türetilmiş genel sabit tam olarak 1'dir (yukarıdaki $I_k$ formülü ve 6. adımdaki dönüşüm; ek çarpan ya da işaret yok). (2b) için uydurulan sabit bununla karşılaştırılmalı.

## 8. Koşturucu (`runner333.wl`)

- `rnTime[I, k, v]`: `weightsByType` → her master tipinin ağırlığında $TW,TY,TZ$ varyasyona göre yerine konur (`timeIntegrandVar` ağırlıkların kütlesiz olduğunu varsayıyor; görevdeki tuzak) → `timeIntegrandVar` → `fromU` → `timeAsymptotic` ($u^p$, $p\le-4+k$). `rnCheck` çok-loglu monomlarda durur; ağırlıkta $W2,Y2,Z2$ ya da log kalırsa durur.
- `rnAssemble[I, k]`: $2\,{\rm Re}[T(++)-T(+-)]$, `toTW`, $(\partial_u)^k$, $1/(2^5\pi^4)$; $u^{-4}$ katsayılarını {LUH3, LUH2, LUH.LE, LE2, ...} olarak döndürür. Girdi sıralı bölge integrandı: `otOrdered[otIntegrand[...]]`.
- Dahil olmayan: $\{1,1,1,y\}$ masterının sınırlı $f(r)$ kısmı ($u^{-4}\times$ sabit, log yok; A5_design §2). Taban integralleri önbelleği: `cache/basis_integrals_B.mx` (yalnız bizim; `code/A5` önbelleği kullanılmadı).
- Duman testi: TW/TY/TZ içeren ağırlıklarla zincir hatasız çalışıyor, kesme logları sadeleşiyor (sahte çekirdek; bilinen cevap yok) **[gözlendi]**.

## 9. Denetimler

| Denetim | Dosya | Sonuç |
|---|---|---|
| (79) düzeltilmiş = EL[(2.4) kübik], toplam, $E_0$, $E_1$ (3 tohum); negatif kontrol | `vertex_check.wl` | PASS |
| (79) düzeltilmiş = Einstein–Hilbert $\kappa^1$ (2 tohum); arka plan sıfır | `vertex_check.wl` | PASS |
| (79) basılı ≠ EL[(2.4)], ≠ EH (baskı hatası teşhisi) | `vertex_check.wl` | PASS |
| Soyut köşe = bileşen köşesi ($E_0$, $E_1$, 2 tohum); polarizasyon | `test_vertex_abstract.wl` | PASS |
| $\hat O_{\gamma,13}$ = (3.22) simetrikleştirilmiş, $k=0,1$; basılı (79) ile tutmuyor | `test_322.wl` | PASS |
| 84 dış fonksiyon = bağımsız bileşen hesabı | `test_outer_components.wl` | PASS |
| Yansıma (84), tek dış log, H/κ/π yok, arayüz tutarlılığı, kapanışın biçimsel limiti | `test_outer_props.wl` | PASS |
| YTW D=4 propagatörü = [BR] N/L; (16); hayalet | `test_propagator.wl` | PASS |
| Koşturucu + birimler: (3.44)→(3.49) | `test_runner.wl` | PASS |

## 10. Varsayımlar ve açık noktalar

- **[varsayıldı]** Şema B kesin türev kuralı ve iç T* temas terimlerinin (yerel sektör) atılması: görev metni.
- **[varsayıldı]** Logdaki sabit çarpan ($\tfrac14$) ve yerel terimler $\ln^2(Hu)$'yu değiştirmez: görev metni, LEDGER K1/Devam 10.
- **[varsayıldı]** Bu düzende [BR]'nin dış çizgi δ terimleri ((3.52)–(3.53)) ayrı kalem değil (dağılım anlamında kısmi integrasyon özdeşliği); başlangıç yüzeyi ($u'=1/H$) sınır terimlerinin öncü loga girmediği sınanmadı.
- **[türetildi + gözlendi]** (2a)'da çok-loglu monomlar (§6): mevcut masterlarla integre edilemez; integral ekibinin çözmesi gereken yapısal engel.
- Yalnız graviton dış çizgili (2a), (2b) için; (2c) (hayalet dış çizgi) kapsam dışı.
