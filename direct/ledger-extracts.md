# Extracts from the direct four-dimensional calculation ledger

## LEDGER.md, lines 83–113

## A3 — Bir döngülü graviton öz-enerjisi, $`x'\neq x''`$ (tamamlandı, 26 Ekim 2026)

**Kaynak:** N. C. Tsamis, R. P. Woodard, hep-ph/9602317, kısaca **[BR-SE]** (`sources/9602317.pdf`).
**Kod:** `code/A3/derived.wl` (yaklaşık 10 dakika), çıktı `code/A3/expected_output/derived.txt`; yöntem `code/lib/SelfEnergy.wl`'de.
**Sonuç:** 38 kontrolün 38'i geçti; bir dizgi bulgusu (SE-C1). SE-C2 sonradan, A5 Devam 10'da eklendi.

### Yöntem (makaleden bağımsız)

$`\Sigma^{ab,cd}(x';x'')=-i\langle T\,E^{ab}(x')E^{cd}(x'')\rangle_c`$, $`E^{ab}=\delta S_3/\delta\psi_{ab}`$ (graviton döngüsü) ve ghost Lagrangian'ının karşılığı (ghost döngüsü). $`E`$, A1'de türettiğimiz kübik etkileşimlerin Euler–Lagrange türevi; dış türevler böylece kendiliğinden kısmi integrasyonla iç alanlara geçiyor ([BR-SE] (2.23)'teki adım). $`E`$ jetler üzerinde kuadratik form olarak yazılınca $`\langle EE\rangle_c=2\,\mathrm{Tr}(A P B P^T)`$; ghost için $`-\mathrm{Tr}(g_1 Q g_2 R)`$. Hesap noktalarda tam rasyonel aritmetikle yapıldı, sonuç Tablo 3'ün 21 tensörüne ayrıştırıldı. Makale ise kısmi simetrik köşe tabloları ve FeynCalc kullanıyor; ortak olan yalnız Lagrangian ve propagatör.

| # | Kontrol | Sonuç |
|---|---|---|
| 1 | Dört noktada (eksen boyunca uzaysı, genel yönlü uzaysı, zamansı, $`u'<u''`$): $`\Sigma`$ 21 tensörün birleşimi; $`\ln^2`$ yok; Tablo 4a'nın 21 ve Tablo 4b'nin 21 katsayısı birebir | Geçti (rasyonel fonksiyonların rastgele noktalarda tam eşitliği) |
| 2 | Yansıma simetrisi: bizim $`\Sigma`$'mız bir noktada ve yansımış noktada (256 bileşen); tablolardaki çiftler | Geçti |
| 3 | Kendi düz uzay hesabımız ($`\Omega=1`$, $`1/u\to0`$, $`i\Delta=T_N/4\pi^2x^2`$) = (3.4); Tablo 4a'nın düz limiti = (3.4); Tablo 4b'nin düz limiti sıfır | Geçti |
| 4 | (3.5a,b,c) özdeşlikleri; (3.6) = (3.4); Capper'ın $`T_i(D)`$'leriyle (3.15a)'nın $`D=4`$ limiti = (3.4); (4.22a,b) her $`D`$'de | Geçti |
| 5 | (4.9) = (2.15a); (4.8a); (4.12a,b,c); ayar operatörünün propagatörden yansıması (4.13c) | Geçti; (4.8b) için bkz. SE-C1 |
| 6 | Ward özdeşliği (4.14) öz-enerji üzerinde üç noktada; negatif kontrol | Geçti |

### Bulgular

| ID | Sınıf | Yer | Bulgu |
|---|---|---|---|
| SE-C1 | C | [BR-SE] (4.8b) | $`D_B=\Omega^2\partial^2`$ yazılmış; $`i\Delta_B`$'yi yok eden operatör $`\Omega\,\partial^2\,\Omega=\Omega^2(\partial^2+\tfrac{2}{u}\partial_0-\tfrac{2}{u^2})`$. (4.12)–(4.14) ve Ward kontrolü bundan etkilenmiyor. |
| SE-C2 | C | [BR-SE] (4.3), (4.6) | (4.1b) ve (4.2) basıldığı gibi alınınca ağaç özdeşliği $`F'_\mu F''_\nu\langle T\psi\psi\rangle=-i\eta_{\mu\nu}\delta^4`$, basılı $`+i\eta_{\mu\nu}\delta^4`$ değil (A5 Devam 10, `ward_props_eps.wl`: düzenlenmiş propagatörlerle $`-i\eta_{\mu\nu}\delta(\Delta u)\delta^3_\epsilon`$, Ω çarpanlarıyla). Homojen olan (4.14)'ü etkilemiyor. |

Not: (3.5c)'deki $`\eta^{(\mu\nu}\partial^\rho\partial^{\sigma)}`$ ve $`\eta^{(\mu\nu}\eta^{\rho\sigma)}`$ normalize ortalama (1/24) anlamında; basılı katsayılar bu okumayla doğru.

### Sonraki görevlere taşınanlar

- Öz-enerji (Tablo 4a/4b) doğru; A4'te (a)+(b) diyagramlarının iç döngüsü olarak kullanılabilir. $`x'=x''`$'deki yerel terimler bu tablolarda yok; dış propagatörlerdeki ve iç döngüdeki δ terimleri ([BR] (3.52)–(3.53)) ayrıca ele alınacak.

## LEDGER.md, lines 505–545

This historical extract records the scoped scan of local graviton self-energy insertions into the four-dimensional outer integral. The Wolfram programs for this scan are not packaged here. The original distinguishes calculations (hesaplandı), derivations (türetim) and untested statements (sınanmadı). The rank-two result concerns the graviton insertions alone, before the ghost partners discussed in the addendum.


**Soru.** [BR-SE] (4.14) BRS'den geliyor ve dağılım olarak, $`x'=x''`$ dahil tutmalı. A3 yalnız $`x'\neq x''`$'de sınadı. Düzenleyicinin $`x'=x''`$'teki ihlali, onu gideren karşı terim, ve bunların öncü $`\ln^2(Hu)`$'ya etkisi.

**Şema.** İç halkanın propagatörleri (2.14) + K1'in arctan terimi ("tam"); kesin mod toplamının $`2(1-\gamma_E)`$ sabiti, $`k=H`$ alt sınırının $`O(H)`$ terimleri ve N parçasının $`k=0`$ alt sınırı dahil değil (`ward_props_eps.wl` başlığı). İç halka kanonik T çarpımı $`\theta(\Delta u)\Sigma_>+\theta(-\Delta u)\Sigma_<`$ (iç çizgi δ terimi yok, [BR]'nin 3-3-3'ündeki gibi; T* sonlu ε'da tanımsız). Seçim karşı terimi değiştirir (ör. iç çizgi δ terimleri eklenirse onlar kadar); seçimin yerel terimleri ile karşı terimin toplamı ise, özdeşliğin görmediği terimler dışında, seçimden bağımsız. 3-2 yanıtlarında dış çizgiler kapalı biçimde, arctan'sız (`OuterLoop.wl`); şema A biçimsel dış paylar ($`t\cdot w=u''-u`$, motorunki), şema B tam türev payları ($`t\cdot\tilde w=u''-u-i\epsilon`$).

**Sonuçlar.**
- **G1 (yayıcılar).** Tam propagatörler (4.8), (4.12a–c), (4.13c)'yi sonlu ε'da tam sağlıyor; zamanda keskin, uzayda Poisson ile yayılmış δ'nın kesin Green fonksiyonları. Ağaç özdeşliği $`-i\eta_{\mu\nu}\delta(\Delta u)\delta^3_\epsilon`$ (SE-C2). Kapalı biçim $`D_Ai\Delta_A`$'yı, (4.12a,b)'yi, (4.13c)'yi ve ağaç özdeşliğini $`O(\epsilon)`$'da bozuyor; $`D_Bi\Delta_B=0`$ ve (4.12c) yalnız $`i\Delta_B`$ içerdiği için iki biçimde de tam.
- **G2 (hacim).** Tam şemada $`W'W''(\Sigma_{gr}+\Sigma_{gh})=0`$, $`\Delta u\neq0`$'da sonlu ε'da özdeş olarak (simgesel, iki dal). Negatif kontrol: tam şemada hayaletsiz graviton halkası tek başına bozuyor. Kapalı biçimde (motor, [BR]) $`O(\epsilon)`$ hacim ihlali var. **Tam şemada düzenleyici (4.14)'ü yalnız $`\Delta u=0`$'da, yerel olarak bozuyor.**
- **Yerel ihlal sıfır değil.** $`W'W''\Sigma_T=\delta(\Delta u)L_0+\delta'(\Delta u)L_1`$; $`\epsilon^{-4}`$, $`\epsilon^{-2}`$, sonlu ve $`\ln(H\epsilon)`$ terimleri. Bütün momentler kesin, yerel, yansıma simetrik, fazları fiziksel. Yani kanonik T iç halka ([BR]'nin T seçimi; burada tam propagatörlerle) (4.14)'ü $`x'=x''`$'te bozuyor; özdeşliği yerel, kovaryant olmayan bir ek (iç çizgi δ terimleri ve/veya karşı terim) onarıyor. [BR]'nin kapalı biçimli iç halkasında ihlal ayrıca hacimde $`O(\epsilon)`$.
- **Karşı terim var, kuvvet yasası katsayılı; $`L`$'de $`\ln u`$ olmadığından $`\ln u''`$ gerekmiyor** (ama izinli, G3). $`\epsilon^{-4}`$'te tek; $`\epsilon^{-2}`$'de 8, $`\epsilon^0`$'da ve $`\epsilon^0\ln(H\epsilon)`$'da 33 Ward-kör yön (bunların 8'i tek bacakta da). Kapalı biçimin yalnız sıçrama kısmı $`\epsilon^{-4}`$, $`\epsilon^{-2}`$ ve $`\epsilon^0`$ sektörlerinde yerel karşı terimle giderilemiyor ($`\epsilon^0\ln(H\epsilon)`$ sektörü giderilebiliyor; hacimdeki $`O(\epsilon)`$ ihlal eklenmediği için bu, kapalı biçimin tamamı için bir hüküm değil).
- **3-2 yanıtları** ((2a)+(2b) dış halkasına yerel bir çekirdeğin eklenmesi; $`\ln^2(Hu)`$ veren taban elemanı sayısı):

| sınıf | şema A (biçimsel dış paylar, motorunki) | şema B (tam türev payları) |
|---|---|---|
| (a) sonlu, $`u''^{-p}`$ | 0 / 119 | 0 / 119 |
| (b) × $`\ln(Hu'')`$ | 51 / 119 | 51 / 119 (her eleman şema A ile birebir) |
| (c) $`\epsilon^{-1}`$ | 0 / 74 | 0 / 74 |
| (c) $`\epsilon^{-2}`$ | 7 / 42 | 0 / 42 (şema A'nın 7'si dahil) |
| (c) $`\epsilon^{-3}`$ | 0 / 18 | 0 / 18 |
| (c) $`\epsilon^{-4}`$ | 0 / 6 | 0 / 6 |

  - (a)'nın yapısal nedeni (üç inceleme, analitik): x'teki türev bağı bir dış çizgiyi hep "kirli" bırakıyor; onun uzay integrali $`u''`$'de en çok ikinci derece polinom (L kısmının donmuş $`u''^3`$ modu düşüyor), bu yüzden logun katsayısı $`u''=0`$'da en az ikinci mertebe kutuplu, kalıntı yok. Bu, [BR] s. 55'teki "(2e) yalnız tek $`\ln(Hu)`$ verir" iddiasının (gerekçesiz verilmişti) sonlu, boyutla sabit kuvvetli, $`\ln u''`$'suz parça için kanıtı. Taranan taban: 21 yapı × $`k^{2n}`$ ($`n\le3`$) × $`\delta^{(m)}`$ ($`m\le4`$) × $`u''`$-kuvveti ≤ 0; $`H^n`$'li terim yok. Sınıf 3 ($`u'`$ ile büyüyen $`H^n`$ terimleri, K1'in $`k=0`$ alt sınırından) tabanın ve "tam" propagatörün dışında.
  - (c): şema B'de 140 güç ıraksak elemanın hepsi sıfır; doğrusallıkla her güç ıraksak yerel terim tam paylarla kalıntısız.
- **G3 (Ward-kör özgürlük, $`\ln u''`$).** $`W'W''(\ln u''B)=\ln u''\,W'W''B+R(B)`$: $`W'`$ $`u''`$-katsayısını türevlemiyor, $`W''`$ türevliyor. $`R(B)`$ logsuz ve $`W'B=0`$ ise sıfır. Yani $`\ln u''`$'lu bir kör terim $`\ln u''B+A`$ biçiminde: $`B`$ 33 kör yönden biri, $`A`$ aynı $`\epsilon^0`$ ansatzından kuvvet yasası katsayılı bir düzeltme ($`W'W''A=-R(B)`$). Yansıma simetrisi ve fiziksel faz dahil (`ward_blind_joint.wl`).
  - Çözüm uzayı 66 = 33 + 33: **33 kör yönün hepsi $`\ln u''`$ katsayısıyla izinli.**
  - $`A=0`$ ile yetinen 8 yön tam olarak tek bacakta değişmez olanlar (tek bacakta lineer ayar değişmez; hangi değişmez yerel terimlere karşılık geldikleri açıkça eşlenmedi) ve $`\ln^2(Hu)`$ vermiyorlar (ψ birleşimleri tam sıfır).
  - Kalan 25 yön yarı değişmez: iki bacakta kör, tek bacakta değil. **Bunların $`\ln^2(Hu)`$ yanıtının rangı 2:** $`(\alpha,\gamma)`$, dolayısıyla $`h`$ ve $`\lambda`$, her yönde kaydırılabiliyor. Satır indirgenmiş 33 yönün 9'u sıfırdan farklı veriyor. Ör. ($`m=0`$, yapı 10, $`n=0`$) eksenli yön birim katsayıyla $`(\alpha,\gamma)=(-135/2,\,31/2)/\pi^2`$, $`h=175/(36\pi^2)`$, $`\lambda=11/(6\pi^2)`$ ($`2^7`$ birimi; katsayının doğal bir büyüklüğü yok).
  - Şema B'de (b) sınıfının 119 yanıtı şema A'nınkiyle birebir (`ward_lnu_schemeB.wl`), bu yüzden G3'ün bütün sonuçları (rang 2, örnekler, tek bacakta değişmez yönlerin sıfırı) iki şemada aynı. Bir yön (26 $`\ln u''`$ + 38 kuvvet yasası elemanı) doğrudan, doğrusallıksız hesaplandı: şema A'da $`(\alpha,\gamma)=(9/\pi^2,\,0)`$, tahminle birebir; şema B'de de aynı.
  - Yorum: $`\ln(H\epsilon)\,B`$ türü kör bir log ıraksak terimde kesmeyi eş hareketli yerine fiziksel almak ($`\ln(\epsilon/u'')`$) tam bu türden bir $`\ln u''B`$ getirir (kör kalması için kuvvet yasası düzeltmesiyle); eş hareketli ε şeması bu seçimi sabitlemiyor. **Özdeşlik (4.14) öncü logu sabitlemiyor.** Yarı değişmez yönlerin izinli olup olmadığına tek bacak Slavnov–Taylor özdeşliği karar verir (Devam 14).
  - İlk G3 (`ward_blind_linear.wl`, `ward_blind_lnu.wl`) $`A=0`$ istiyordu ve yalnız 8 yönü buldu. Bu koşul yeterli, gerekli değil (yazı incelemesinin engelleyici bulgusu; incelemenin bağımsız mod-p kodu aynı 66'yı verdi; rangı ve örnekleri, taramanın aynı eleman yanıtlarıyla (`ward_response_scan.txt`), aynı çıktı; onun yapıları bizimkinin 4 katı).
  - **Ek (Devam 14):** bu yönler (biri hariç) alan yeniden tanımı. BRS ortaklarıyla (hayalet iki-nokta karşı terimi $`-\Omega FMG_0`$) yanıtın rangı 1'e iniyor: $`\lambda`$ korunuyor, yalnız μ doğrultusu ($`h`$) kalıyor (A5 "Devam 14", K7).
- **Karşı terimin ıraksak kısmının kalıntısı** (`ward_ct_div_response.wl`, `ward_ct_div_schemeB.wl`). $`\epsilon^{-4}`$: 0 (iki şemada). $`\epsilon^{-2}`$, şema A: $`(\alpha,\gamma)=(77/2,\,251)`$, yani $`h`$ +141.6, $`\lambda`$ −347.5 ($`2^7`$ birimi); ~~8 kör yönün kalıntısı 0, yani değer (hedef 0, yalnız kabarcık) özdeşlikle sabit~~. **Düzeltme (Devam 17):** bu bir özel çözüm. Sınanan 8 physPart[b] çekirdeğinin 7'si özdeş olarak 0 (karmaşık NullSpace vektörleri $`i`$ × fiziksel çekirdek); fiziksel kör $`\epsilon^{-2}`$ uzayı gerçel 8 boyutlu ve şema A kalıntı rangı 2, hayalet ortaklarıyla da. Değer özdeşlikle sabitlenmiyor. $`\tfrac14B_J`$ ve seagull'lu hedefle özel çözüm $`h`$ +107.6, $`\lambda`$ −287.5. Şema B: doğrudan 0; doğrusallıkla bütün güç ıraksak kısımlar ve kör yönleri de 0. Karşı terim kabarcığın kendi $`\epsilon^{-2}`$ yerel kısmının eksiği olmalı (kör terimler dışında; denetlenmedi). Yani biçimsel paylı bir hesap iç çökme bölgesinden keyfi büyüklükte bir yapay ürün taşıyabilir (özdeşlik değeri sabitlemiyor; özel çözüm K3 yayılımıyla, yaklaşık 107, aynı büyüklükte). Ama yayılımın yalnız (2b) $`M_w`$ kısmı iç çökmede yerelleştirildi; L türü kaymalar ve (2a)/(2c) yerelleştirilmedi. Motorun iç halkası arctan'sız olduğundan bu sayı motorun düzeltmesi değil; yalnız bir özel çözümün değeri.
- **İncelemeler.** İki betik incelemesi: mantık doğru, küçük sorunlar düzeltildi. 3-2 iddiası ("sonlu yerel terimler $`\ln^2`$ vermez") üç bağımsız merceğin (SK/gerçellik; kısmi integrasyon ve dış δ terimleri; güç sayımı) hiçbiri tarafından çürütülemedi, üçü de yüksek güvenle, analitik türetimle. İki yazı incelemesi: sayılar, süreler, SE-C2 ve C14 (PDF'lere karşı) doğru. Bir engelleyici bulgu: ilk G3'ün koşulu (yukarıda). Ayrıca şema koşulları, kapsam, (2e) iddiası ve K3–K6 ekleri aşırı genellenmişti; düzeltildi.

**Sonuç (Devam 10).**
- Tam ε şemasında (4.14) yalnız temas noktasında bozuluyor ve kovaryant olmayan, kuvvet yasası katsayılı bir yerel terimle (kör yönler dışında) onarılıyor. [BR] bunu içermiyor.
- Dış çizgilerde tam türev paylarıyla (şema B), (2a)+(2b) dış halkasına eklenen ve taranan tabanda kalan yerel terimlerden şunlar öncü logu 3-2 topolojisinde değiştirmiyor: **özdeşliğin gerektirdiği karşı terim (bütün sektörler), $`\ln u''`$'suz kör terimler (sonlu, $`\ln(H\epsilon)`$'lu, güç ıraksak) ve tek bacakta değişmez $`\ln u''`$'lu terimler.**
- **Ama (4.14) öncü logu sabitlemiyor:** özdeşliğin serbest bıraktığı yarı değişmez $`\ln u''`$'lu yerel terimler $`h`$'yi ve $`\lambda`$'yı kaydırıyor (rang 2; şema A ve B'de aynı). Bunlar izinliyse $`h`$ bir yeniden normalizasyon koşuluna bağlı. Karar tek bacak Slavnov–Taylor özdeşliğinde (hayalet öz-enerjisi ve $`\langle\bar\omega G_1\omega\rangle`$ bileşiğiyle $`W'\Sigma`$; Devam 14) ya da kovaryant bir düzenlemede (Aşama C) bekleniyordu. **Ek (Devam 14):** tek bacak özdeşliği bunları dışlamıyor; (biri hariç) alan yeniden tanımı, hayalet ortaklarıyla bir $`O(\kappa^2)`$ ayar değişikliği: $`\lambda`$ korunuyor, $`h`$ μ doğrultusunda kayıyor (K7; dar iddia Devam 17'de S). Aşama C'de karşı terimin $`a^{D-4}`$ çarpanı değişmez karşı terimlerin sonlu $`\ln a`$ kısımlarını sabitliyor, alan yeniden tanımı türü kutuplarınkini değil; onlar için bir uzlaşım gerekiyor (türetim; sınanmadı).
- K6: (b)'nin öncülü (değişmez karşı terimler $`(Ht)^2`$ katsayısını kaydırmıyor) bu topoloji ve taranan taban için gösterildi; Ward'ın sabitlediği kovaryant olmayan karşı terim de, tam paylarla, kaydırmıyor. Kaydıranlar yalnız özdeşliğin sabitlemediği yarı değişmez $`\ln u''`$ terimleri. [BR] s. 7'deki QED benzetmesi bu topolojide ancak tek bacak özdeşliği onları dışlarsa tutuyor; Devam 14'e göre dışlamıyor (K6, K7; geçici).
- Biçimsel paylarla (şema A: A5 motorunun şeması (ii), [BR]'nin $`O(\epsilon)`$ ihmali) bazı güç ıraksak yerel terimler (yalnız $`\epsilon^{-2}`$'de, 42'nin 7'si; Ward karşı teriminin $`\epsilon^{-2}`$ kısmı dahil) sonlu öncü log kalıntısı bırakıyor. K3'ün iç çökme kısmı (Devam 5) büyük olasılıkla bu türden (mekanizma aynı: payların ve düzenlenmiş karelerin ε düzeyindeki uyumsuzluğu; doğrudan sınaması Devam 12). Devam 12'de (2a)+(2b)'nin katsayısının $`x'=x''`$ yerel terimlerinden, $`\ln u''`$ serbestliği dışında, bağımsız çıkması bekleniyor; dış halkanın çökme bölgeleri, K1'in $`k=0`$ alt sınırı ve (2c) ayrıca gerekli. $`h`$'nin değeri ve işareti (K4) açık; Devam 14'e göre dilatasyonu bozan ayar değişiklikleri sayılınca işaretin $`\langle g\rangle`$'den tanımlı $`h`$ için ayardan bağımsız bir anlamı yok [eş hareketli ε] (K7; dar iddia S, Devam 17; Devam 15'e göre düzenleyiciden bağımsız kısım yalnız #17 türü IR bileşeni).
- Kapsam: yalnız (2a)+(2b) dış halkası ve graviton öz-enerjisinin yerel terimleri (3-2 topolojisi). Dışarıda: (2c) (hayalet öz-enerjisi zinciri), dış halkanın kendi çökme bölgeleri ($`x'\to x`$; köşe türü yerel terimler), 1PR ve karşı terim diyagramları. Dış çizgi δ terimleri atlandı (eş hareketli şemada $`\ln(Hu)`$ yok; boyutsal düzenlemede yeniden bakılmalı). 3-2 yanıtlarında dış çizgiler kapalı biçimde, arctan'sız (G1'e göre bu biçim (4.12a,b)'yi $`O(\epsilon)`$'da bozuyor; arctan'lı dış çizgilerle güç ıraksak terimlerin kalıntısı sınanmadı). Taranan taban boyutla sabit $`u''`$-kuvveti ≤ 0, bir de $`\ln u''`$ ile; sınıf 3 terimler dışında.

## LEDGER.md, line 830

- **Tanı (`theory/recipe.md` §4, türetim; öncüller: iki döngülü her tek terimde bir türevsiz L, 1/H sınırlarından $`\ln H`$ yok, iç içe loglarda dönüşüm sezgisel).** TW ayarında A5 (e) (şema A; (2a) ++N/++Nx γ satırlarında 15/32 ihlal hariç) ve A6 (şema A ve B) kontrolleri, LE = LUH'da öncü logların sıfırlandığını, yani ikinci mertebede $`\ln^2H`$ olmadığını gösteriyor (TW'nin kendi sayımı, [BR] §2.7–2.8). Buna göre TW ayarında her öncü terim bir $`\ln(\epsilon/u)`$ çarpanı taşıyor ve eş hareketli → fiziksel dönüşüm $`(Ht)^2`$'yi UV ıraksak katsayılı bir $`Ht\ln(H\epsilon_{\rm ph})`$ terimine taşıyor (öncüller, theory §4: (P1) iki döngü tek terimi başına bir türevsiz L; (P2) $`1/H`$ sınırlarından $`\ln H`$ gelmiyor; (P3) dönüşüm iç içe loglarda da geçerli, orada sezgisel). LUH·LE$`_{\rm ph}`$ katsayıları: A5 (2b) yapısından ($`-2B`$; yalnız 3-3-3 kısmı, δ hariç; $`\kappa^4H^2/(2^7\pi^4)`$ birimi) α −16783/50, γ 4523/25; A6 (2d) a 26/3, c −4. Yani $`h`$ kesme uzlaşımından ayrılamıyor; [BR] bu seçimi bilerek yapıp savunuyor (§2.4, (2.17); s. 18 dipnotu). Hesap hangisinin fiziksel olduğunu karara bağlamıyor; "h_phys = 0" seküler etkiyi kaldırmıyor, UV ıraksak bir tek loga taşıyor. Dayanağın zayıf yanları: şema A (FR eklemelerinin LE ortaklarını göremiyor), TW reçetesi (LE'de kör değil; atılan iç temaslar + seagull (b)'de (−1296, 553) veriyor).

## LEDGER.md, lines 839–855

### Devam 12: 3-3-3'ün şema B'de (tam türevli paylarla) hesabı, kör iç bileşim ve LE eşleri (17 Kasım 2026)

**Soru.** Madde 12 ve K3: A5'in 3-3-3 sonuçlarındaki K3 kaymaları biçimsel payların (şema A) ürünü mü? Devam 16'dan: BRS ile tutarlı kör iç bileşimle (iç T* temasları + seagull dahil) öncü $`u^{-4}`$ katsayıları $`a=\mathrm{LUH}^2`$, $`b=\mathrm{LUH}\cdot\mathrm{LE}`$, $`d=\mathrm{LE}^2`$ ve TW'nin "LE = LUH'da sıfır" tanısı $`P=a+b+d`$. Birimler: $`2^7`$ birimi $`=\kappa^4H^2/(2^7\pi^4)`$ $`=\tilde c`$ ([BR] (3.50) birimi) $`=4\times`$sti; $`f_a=f_b=1/2`$, $`f_c=1`$ dahil. Üçlüler $`\{a,b,d\}`$; diyagram başına $`h=(\alpha+10\gamma)/18`$. Kapsam: [eş hareketli ε \| (2.14) kapalı biçim çizgileri \| TW ayarı, [BR] başlangıç durumu \| $`u^{-4}`$, log derecesi 2].

**Şema B** (`code/A5/devam12/design/engine_route/`, `review12/r0/`). Türev payları düzenlenmiş çizginin kesin türevi: zaman bileşenleri $`t\cdot\tilde X=-i\sigma_XM_X`$, $`M_X=id_X+\epsilon`$ (A6 şema B ve ThreeTwo `numScheme32="B"` ile aynı kural). A4 tensör motorunda yalnız `dotv` değiştirildi ($`t\cdot w=T_W`$, …, karışık çarpımlar kesin); konformal çarpanlar dokunulmadı; varyasyon başına ikame ++: $`(T_W,T_Y,T_Z)=(\alpha-i\epsilon,\beta-i\epsilon,-\alpha-\beta+i\epsilon)`$, +−: $`(\alpha-i\epsilon,\beta+i\epsilon,-\alpha-\beta-i\epsilon)`$; yansıma $`T_W\to-T_Z`$, $`T_Y\to-T_Y`$. Doğrulama: biçimsel limit A4'ü veriyor (12/12 anahtar, 12 iç çekirdek); inceleme integrandları Tensor.wl'siz, açık kaydırılmış çizgilerle bağımsız kurdu (12/12, negatif kontroller sıfırdan farklı); `swapS` doğru; şema A yeniden üretimleri (2b), (2c) {α,0}++'da önbelleklerle 21–33 basamak.

**Sonuçlar** (hesaplandı; δ terimleri dahil).
- (2a): α {−576, 1984, −1408}, γ {673/3, −2555/3, 1882/3} (8/8 anahtar-varyasyon kaba kuvvet, `brute2a/`, `collapse2a/`).
- (2b): α {234, −460, 226}, γ {−400/3, 668/3, −268/3}; LUH² [BR] (3.50) ile birebir.
- (2c): α {216, −204, −12}, γ {−56, 70, −14}; LUH² [BR] ile birebir.
- (2d) (A6, iki şemada aynı): α {−30, 0, 30}, γ {4, 0, −4}.
- Toplam (A7 zinciri, lib/ExternalLeg): **$`h=13`$, $`\lambda=0`$, $`\mu=-78`$** [şema B motoru]; diyagram başına $`h`$: (2a) 2501/27, (2b) −1649/27, (2c) −172/9, (2d) 5/9. Şema A aynı zincirle A7'yi veriyor ($`h=-3769/72`$, $`\lambda=1399/12`$); B − A: $`\Delta h=+4705/72`$, $`\Delta\lambda=-1399/12`$ (şema A'nın $`\lambda`$'sı tam sadeleşiyor).
- Hiçbir diyagramda kübik log yok, ln Λ düşüyor, sanal kısım sıfır.

**K3 mekanizması** (`collapse2a/`, `engine2c/`). B − A sabit ayrıklıkta $`O(\epsilon)`$, yalnız çökme bölgelerinden: iç çökme ($`x''\to x'`$, ++) ve dış çökme ($`x'\to x`$). Motorun kendi integrandının bölge açılımı B − A'yı 24/24 anahtar-varyasyonda derece 2'de 20 basamak veriyor (sabit ve tek LE sektörlerini vermiyor). (2b): iç (−1019/6, 1571/24) + dış (18, 27), ikisi de $`c(\mathrm{LUH}^2-\mathrm{LE}^2)`$; şema B'de iç çökme LUH²'ye, dış çökme LUH² ve LUH·LE'ye 0 veriyor. (2c)'de ve (2a)'da B − A LUH·LE'yi de kaydırıyor (++ varyasyonlarında türevsiz iç L çizgisinden). Üçlü çökme (köşe) bölgesinin B − A'sı derece 2'de sıfır; köşenin kendisi kesin mod toplamıyla karşılaştırılmadı. Sonuç: A5'in K3 kaymaları biçimsel payların ürünü; (2b) ve (2c)'de şema A'nın çökme kalıntıları (A − [BR])'ye tam eşit.

**δ terimleri, K1 yoklamaları** (`delta/`, `singlelog/`). Dış çizgi δ terimlerinin derece 2 katsayıları A5'in Tdelta'sı, şema B'nin [BR] düzeyi ve kör düzey (N ve L parçalarının kesin sıçraması, L kıvrımı dahil, sonlu ε profili) arasında aynı; yalnız tek LE ve sabitler değişiyor. İç çizgi arctan'ı (kAT = 1 − 0) bütün iç parçaların LE, LE², $`\epsilon^{-4}`$ sektörlerinde sıfır, $`\epsilon^{-2}`$ ve sonlu sektörleri derece 2 vermiyor (hesaplandı). Sınıf 3 ($`k=0`$ alt sınırı, öncü $`-H^2u_au_b`$ terimi) (2b)'de bütün $`u^{-4}\Lambda^0`$ katsayılarını değiştirmiyor (hesaplandı; yalnız (2b)). Dış çizgi arctan'ı (2d)'de derece 2'yi değiştirmiyor (hesaplandı; 3-3-3 için türetim: yerelleşmiş sonlu ekleme en çok tek log verir, H'den bağımsızlık tek başına yetmez). K1 sabiti (2b)'de (şema A) derece 2'ye girmiyor (hesaplandı).

## LEDGER.md, lines 856–864

**Kör küme ve tek loglar** (`singlelog/`, `modesumB/`).
- Kuvvet yasalı LE çekirdeklerinin tek log yanıtı: motor (şema B + kesin sıçramalı dış δ) = kesin mod toplamları, bütün parçalarda tam olarak (hesaplandı). Önceki farkların nedeni: motor dış δ'yı atıyordu; mod toplamı kodu (`asym.py`) $`I`$ düzeyindeki $`L^1`$ katsayısını hiç hesaplamıyordu (yeni `asymx.py`, doğrudan sayısal integralle sınandı). Düzeltilmiş: $`\Sigma_{\rm LE}`$ tek LUH (57, −19) sti (önce (12, 0)), tek LE (21, 4).
- Kör eklemeler (iç graviton temasları inGr ve seagull (2e); hayalet iç temasları 0): $`\Delta a=0`$, $`\Delta b=(-1296,553)`$, $`\Delta d=(1296,-553)`$; $`\epsilon^{-n}`$ ve sonlu sektörleri derece 2 vermiyor. Kör toplam: α {−156, 24, 132}, γ {39, −6, −33}, her yuva (4, −1) ile orantılı: $`\lambda=0`$ üç yuvada da ($`\lambda(d)=0`$, $`P=0`$'ın sonucu). $`h`$ eşlemleri 13, −2, −11; zincirden $`h=13`$, $`h_1\supset+2\,\mathrm{LE}`$ (Devam 16 (a) tam 3-3-3 kümesinde doğrulandı), $`h_0\supset-11\,\mathrm{LE}^2`$. TW reçetesinde $`\lambda=0`$ yalnız LUH²'de ($`\lambda(b)=916/3=-\lambda(d)`$).
- $`b`$, ε türev özdeşliğiyle ($`\epsilon\,dA/d\epsilon`$; yalnız UV-yerel bölgeler) kesin mod toplamından: $`b=c_1[\text{kabarcığın LE çekirdeği}]`$; motorla 3 bağımsız eşitlik ((2a) TW (1984, −2555/3), (2b) (−460, 668/3), (2c) (−204, 70)); kör toplam (24, −6).
- $`b`$, $`d`$, $`h_1`$, $`h_0`$ çıplak (iç alt ıraksaklığı çıkarılmamış, (2e) karşı terimsiz) kuramın sayıları; iç yerel karşı terimler $`b`$, $`d`$'yi kaydırır, $`a`$'yı kaydırmaz. Uzlaşımdan bağımsız olan yalnız $`a`$, yani $`h`$ (kuvvet yasalı karşı terimler için; $`\ln u''`$'lular K7).

**$`P=a+b+d`$** her diyagramda, her izdüşümde ve şema A, şema B, kör kümede 0 (hesaplandı; ham anahtar-varyasyonlarda da). Bu P1–P2 sayımının (çizgi başına bir türevsiz L; $`1/H`$ sınırlarından $`\ln H`$ yok) motor düzeyinde teyidi; yeni bir ayırt edici değil. Naif tam dönüşümde (LE → LE_ph + LUH, P3) $`(Ht)^2`$'nin sıfırlanması bunun doğrudan sonucu; seküler terim katsayısı $`b+2d`$ olan bir $`Ht\ln(H\epsilon_{\rm ph})`$'ye geçiyor: kör (288, −72), $`h_1[\mathrm{LE_{ph}}]=24`$, $`\lambda=0`$; TW (−1008, 481). Güç ıraksak sektörler ve karşı terimleri bu dönüşüme dahil değil. Envanterin "$`P_{\rm kör}=(1296,-553)`$" öngörüsü yanlış çıktı (dayandığı $`q_{11}=0`$ öncülü yanlıştı).

## LEDGER.md, lines 901–917


**İntegral** (`code/A5/devam12c/`).
- Uzaysal masterler: şema B (2a)'nın 252 master türünün hepsi (A4'ün doğrulanmış kümesi dışındaki 12 tür ve (2a)'ya özgü 40 tür dahil), lib'den bağımsız konum uzayı kübatürüyle 7 kütle noktasında (şema B noktaları dahil) en çok 2.3e-11 göreli farkla tutuyor. Iraksak türler kütle türevi sınamalarıyla, bağımsız boyutsal düzenleme yeniden türetimiyle (4e-31) ve büyük-M açılımıyla kapatıldı. Uzaydan zamana arayüz (timeIntegrandVar, f(r) ayrımı dahil) 29 basamakta tutuyor (hesaplandı).
- Zaman motoru: (2a)'nın tür başına dökümü, 16 anahtar-varyasyonda kaba kuvvetle 18–33 basamakta aynı. (2a)'ya özgü 40 türün zaman integralleri, motordan bağımsız 150–170 basamaklı Gauss–Legendre karesellemesi ve ε uydurmasıyla 8/8 anahtar-varyasyonda sınandı: ln¹–ln³ ε katsayıları 1e-6 ya da daha iyi; kalan ln⁰ farkının hepsi öncü log sayılsa bile LUH² kayması en çok (0.04, 0.28), farka (−84, 31.5) karşı (hesaplandı). A4 kümesi dışındaki 12 tür LUH², LUH·LE, LE²'ye tam 0 veriyor.
- Sınanmayan: (2b) ve (2c) ile ortak 212 türün (2a) ağırlıklarıyla zaman integrali (en büyük tek katkılar bunlarda; aynı türler (2b) ve (2c)'de [BR]'yi birebir veriyor, ama ağırlıklar farklı).

**[BR]'nin ara sonuçları** (`localize/`). [BR] (2a) için yalnız toplamı ve birkaç çalışılmış örneği veriyor. (3.13) ve (3.15) bağımsız hesapla birebir; (3.16a)'daki "C61" etiketi kaymış (bizim numaralamamızda $`C_{9,1}`$); (3.23b) karışık N–L katsayısını iki kat basmış; (3.23c)'de boyutu yanlış bir terim var; s. 41'deki terim sayıları bizimkinden farklı ({842, 292, 292, 1667} ile {842, 301, 301, 1663}); hiçbir basit sektör değişikliği [BR]'nin sayılarını vermiyor (hesaplandı). δ sınıfı, simetri çarpanı, N–L katlanması ve master blokları hata modelleri olarak elendi.

**λ ve h.** Tanımlar: $`\lambda=-(\alpha+4\gamma)/3`$, $`h=(\alpha+10\gamma)/18`$.
- Diyagram başına λ: (2a) −964/9, (2b) 898/9, (2c) 8/3, (2d) 14/3; toplam 0 (hesaplandı). [BR]'de (2a) −838/9, toplam 14.
- D'nin ayrışımı: λ kısmı (70, −7), yani $`\lambda(D)=-14`$; artı h kısmı (−154, 77/2), yani $`h(D)=+77/6`$.
- **λ kısmı [BR]'nin hatası** (türetildi). Öncü logda kaynak korunumu (K5) λ = 0 istiyor. (2b), (2c), (2d) birebir; dolayısıyla [BR]'nin λ = 14'ü tamamen (2a)'sında.
- **h kısmını hiçbir özdeşlik sınamıyor.** Bizim tarafta bir hata olsaydı, λ'yı bozmadan yalnız (4, −1) doğrultusunda olmak zorundaydı.
  - (2a)'nın 232 (k=0) ve 203 (k=1) master tipinin her birinde λ integrandı ($`I_\alpha+4I_\gamma`$) sıfırdan farklı. λ'ya kör monomlar yalnız 20/11567 ve 69/6411 (hesaplandı).
  - Bu yüzden tek bir master tipiyle sınırlı bir integral hatası, rastlantısal bir sadeleşme olmadıkça λ = 0'ı bozardı (türetildi).
  - Parça taraması: λ = 0 ve h = 77/6 veren tekil parça ya da (±1, ±2, ±½) katsayılı parça çifti yok (hesaplandı). $`h(\delta_{\rm single})=-77/6`$ bir rastlantı; λ'sı tutmuyor (gözlendi).
- **En tutumlu okuma:** D'nin tamamı [BR]'nin (2a)'sındaki tek bir hatadan geliyor (çıkarım, kanıt değil).

## LEDGER.md, lines 939–957

**Soru.** Devam 12b'nin açık maddesi (2) ve Devam 12'nin açık maddesi (2): (i) `(2a)` diyagramının `(2b)`/`(2c)` ile ortak **212 master türünün** (`k=0`: 204 tür; `k=1`: α 183, γ 184 tür) `(2a)` ağırlıklarıyla dış zaman integrali `lib/TimeIntegrals.wl` motorundan bağımsız olarak [BR] farkını $`D=(-84,+63/2)`$ ($`\Delta h=+77/6\approx+12.833`$, $`\Delta\lambda=-14`$) açıklayabilir mi? (ii) Kesin rasyonel mod toplamlarıyla doğrudan $`G_{(D)}=[\Gamma_{3,\rm LE}^{(D)}\times\text{eş nokta çizgisi}]_{\rm LE}`$ ne veriyor; Devam 16'nın FR tamamlama varsayımı ($`G=T_{\rm gr}=(72,-36)`$) tutuyor mu? Kapsam: [eş hareketli ε | (2.14)–(2.15) kapalı biçim çizgileri (zaman integrali) ve kesin mod toplamları (Γ3,LE) | TW ayarı, [BR] başlangıç durumu | şema B | $`u^{-4}`$, log derecesi 2]. Birimler: $`2^7`$ birimi $`=\tilde c=\kappa^4H^2/(2^7\pi^4)`$, $`f_a=f_b=1/2`$, $`f_c=1`$ dahil.

**Ortak 212 türün bağımsız zaman integrali** (`agy/d12d_time212/`).
- **Kapsama (hesaplandı, `review/verify_chain.wl`):** `212` ortak tür + Devam 12c'nin `40` `(2a)`-özgü türü, `(2a)`'nın δ-dışı tüm **252** sıfırdan farklı master türünü örtüşme ve eksik olmadan %100 kapsıyor (`alpha`: 212+30=242, `gamma`: 212+38=250, bileşim: 212+40=252).
- **Yöntem:** `prep.wl` zaman integrandını ve motorun kesin iç integrallerini $`g_I`$ (`Precision = Infinity`) kurar; `compile.wl` → `pfcollect.wl` / `pfchunk.wl` / `assemble5.wl`, $`g(v)`$'yi $`v`$'de kesin kısmi kesirlerle `388–506` kanonik yapıya indirger, katsayı matrislerini ($`E,P`$) ayrı tutar. Dış integral kendi derecelendirilmiş Gauss–Legendre kareselemesiyle (`worker3/5/6/7.wl`: `72` düğüm/aralık, `300` basamak, `64` geometrik ε noktası, $`\Lambda=H=1`$, $`\mathrm{LLAM}=0`$) alınır ve $`\epsilon\to 0`$ en küçük kareler uydurması (`fit.wl`) ile $`P_0`$ (`ln^0..3 ε`) motorun `pertype2.wl` toplamıyla (`engLead`, öncü kuvvet $`p_{\max}=-4,-3`$) karşılaştırılır.
- **İç integrallerin bağımsız noktasal doğrulaması (`inner_check/REPORT.md`, hesaplandı):** Bağımsız alt ajan (`check_inner.wl`), 8 ortak vakanın hepsinde ve 2 `only` kontrolünde $`u=1/100`$, $`\epsilon\in\{10^{-5},10^{-7}\}`$, 6 ayrı $`v`$ noktasında (`3ep`..`Lp-50ep`, uyarlamalı `WP <= 97`) $`g_I`$'yi doğrudan `NIntegrate` ile karşılaştırdı: tüm dış türler ve toplamda en büyük göreli fark **`2.9e-25`**.
- **Zincir ve kareseleme doğrulamaları (hesaplandı):** `worker` vs Claude `num_outer.wl` (`a_alpha_1_pm_only`) birebir; `worker3` vs `worker1` `2.9e-125`; `worker5` vs `worker3` `2.4e-274`; `worker6` vs `worker5` `3.4e-290`; bağımsız `review/verify_chain.wl` (310 basamak) 12/12 vakada (`8 u2 + 4 u3`) çarpanlı indirgemeyi `<= 1.1e-276`, `valE` tekilleştirmesini `<= 1.1e-288` ile doğruladı. `+16` düğüm kareseleme sınaması: en küçük ε'da `|dRe|/|Re| = 4.2e-73 .. 1.1e-56`.
- **Sonuçlar (`u = 1e-2`, 8/8 vaka, birincil model `[7,2,3,4,3]`, `review/refit_u2.txt`; hesaplandı):**
  - Normalize `Re dP0[0]` ($`u^{4\text{ veya }3}/(32\pi^4)`$ birimi) ve `LUH²` üst sınırı (tüm fark öncü $`\ln^2 u`$ hatası sayılırsa; $`k=1`$ türev çarpanı 3):
    - `alpha`: `0++` `+5.51` (motor `−4691`, sınır `0.260`), `0+-` `+5.92` (`+1626`, `0.279`), `1++` `+14.65` (`+12082`, `2.073`), `1+-` `−9.86` (`+1522`, `1.394`).
    - `gamma`: `0++` `−3.94` (`−1668`, `0.186`), `0+-` `−4.15` (`+427`, `0.196`), `1++` `−5.33` (`−11428`, `0.754`), `1+-` `+4.42` (`+159`, `0.626`).
  - $`\ln^3\epsilon`$ farkı 8/8 vakada $`<4\times 10^{-6}`$; $`\ln^1\epsilon`$, $`\ln^2\epsilon`$ farkları da motorla $`O(u)`$ düzeyinde uyuşuyor.
- **`u = 1e-3` ölçek sınaması (4/4 `+-` vakası, `review/refit_u3.txt`; hesaplandı):** $`u=10^{-2}\to 10^{-3}`$ geçişinde `norm Re dP0[0]` dört vakada da **9.87, 9.52, 10.34, 8.95** kat küçüldü (`dP0[1..2]` de `8.3–11.0×`, `alpha_0_pm` `dP0[2]` $`O(u^2)`$ için `95.6×`); bu, `u=1e-2` farklarının `engLead`'de atılan $`O(u)`$ alt-öncü kuvvet terimleri olduğunu doğruluyor. `LUH²` sınırları `u=1e-3`'te `0.0126, 0.0651, 0.0084, 0.0311` (`gamma_0_pm_u3`'te satır ağırlıklı $`1/|y_i|`$ uydurma `[7,2,3,4,3]` için `−0.625`, sınır `0.0131`).
- **Toplam üst sınırlar (hesaplandı):**
  - Yalnız 212 ortak, tümü `u=1e-2` (`[7,2,3,4,3]`): $`|\Delta\alpha|\le 4.01`$, $`|\Delta\gamma|\le 1.76`$ $`\implies`$ $`|\Delta h|\le 1.20`$, $`|\Delta\lambda|\le 3.68`$.
  - 252 tam (`212 ortak + 40 only`, tümü `u=1e-2`): $`|\Delta\alpha|\le 4.05`$, $`|\Delta\gamma|\le 2.04`$ $`\implies`$ $`|\Delta h|\le 1.36`$, $`|\Delta\lambda|\le 4.07`$.
  - 252 tam, hibrit `u=1e-2 (++)` + `u=1e-3 (+-)`: $`|\Delta\alpha|\le 2.45`$, $`|\Delta\gamma|\le 1.26`$ $`\implies`$ $`|\Delta h|\le 0.84`$, $`|\Delta\lambda|\le 2.50`$.
  - [BR] farkına ($`\Delta\alpha=-84`$, $`\Delta\gamma=+31.5`$, $`\Delta h=+77/6\approx+12.833`$, $`\Delta\lambda=-14`$) göre sınırlar $`\Delta h`$'nin **9–15 kat**, $`|\Delta\lambda|`$'nın **3.4–5.6 kat** altında. Zaman motoru (2a) farkını açıklamıyor; **(2a) zinciri öncü logda uçtan uca bağımsız doğrulandı.**
- **Bağımsız inceleme (`agy/d12d_time212/review/REVIEW.md`):** Sonucu onayladı. 700 basamaklı Python `Decimal` yeniden uydurması (`review/refit.py`) `fit.wl` ile 10 basamağa kadar (`<= 5e-10`) uyuşuyor; reel tasarım matrisinde `Re`/`Im` tam ayrışıyor. Saptanan ve çözülen 3 tanı kusuru (ana sınırı etkilemiyor): `0_pm`'deki saf sanal $`\epsilon^{-7}`$ kutbu ($`N=7`$ ile `Im-res` `1.2e-72..2.0e-80`'e indi); karmaşık `check`'in `gamma_0_pm_u3`'teki `1.8e-64` `Re` kareseleme tabanını örtmesi ($`1/|y_i|`$ satır ağırlıklandırmasıyla çözüldü); `assemble5.wl:64` tanı satırında eksik `/. ptN` (`verify_chain.wl` 12/12 doğruladı). Kapsam kısıtları: dört `++` vakası yalnız tek $`u=10^{-2}`$ değerinde (zıt işaretli büyük $`\ln^2 u`/`\ln u`$ sadeleşmesi mantıken dışlanmaz, mekanizma yok); `k=1` `++` noktasal ($`\partial_u`$ sonlu farkı değil); `double_check.wl` çalıştırılmadı (üçgen eşlemesi türetim); δ zaman integralleri, sınıf 3, dış arctan ve üçlü köşe mod toplamı bu sınamanın dışında.

## LEDGER.md, lines 979–988

- $`\Delta N(r,M)=-2H^2u_au_b\int_0^1dx\,x\,\mathrm{sinc}(Hrx)\,e^{-HMx}=H^2u_au_b[-1+\tfrac23HM-\tfrac1{12}H^2(3M^2-r^2)+\dots]`$.
- **Öncü $`-H^2u_au_b`$ (1–4 çizgi, çizgi-değiştirme yöntemi; hesaplandı):**
  - `(2b)` regresyon (`build_class3.wl b`, `combine_class3.wl b`): `p8_class3_integrands.mx` ile **16/16 kesin 0 fark**; `o1..o4` tümü özdeş `0`.
  - `(2c)` (`build_class3.wl c`, 32 zaman integrali): `o1..o4` tümü özdeş `0` (`o1` PolyGamma birleşimi $`\psi(-3/2)-2\psi(-1/2)+\psi(1/2)=-4/3`$ ile analitik 0).
  - `(2a)` (`build_class3_a.wl`, önbellekli `KgrS`, tepe bellek ~121 MB, 32 zaman integrali): `o1..o4` tümü özdeş `0` (`o1` aynı PolyGamma özdeşliğiyle analitik 0; `dh=0, dlambda=0`).
  - `(2e)` martı (`class3_2e.wl`, `Ksg2` regresyonu geçti: Şema A $`(288,0)`$, Şema B $`(0,0)`$): `KsgA4`'ün 6/6 sektöründe hem iç çakışık Sınıf 3 ($`H^2, H^4`$) hem dış çizgi `cK1, cK2, cM1` özdeş $`(0,0)`$; `cK2` $`n=0,l=0`$ polinom terimleri saf sanal ($`2\,\mathrm{Re}=0`$) ve kesin $`k<H`$ topuyla bile kuvvetçe bastırılmış ($`\le u^{-3}H^7`$ veya $`u^{-2}\epsilon^{-4}H^4`$).
- **Yüksek $`H`$ mertebeleri & $`O(H^3M)`$ (`toy_exact_kltH.wl`, `test_H3M.wl`; hesaplandı):**
  - Oyuncak integraller (`Toy A–C2` tüm mertebelerde 0; **`Toy D`** $`W`$ sabit fazı × $`Z`$ eşlenik fazı: öncü `0`, $`O(H^3M)=-2/9`$, kesin $`k<H`$ $`2(\sin 1-\mathrm{Si}(1))\approx-0.2092`$): ilk alt-öncü $`O(H^3M)`$ tehlikesi saptandı.
  - Doğrudan tek-çizgi $`O(H^3M)`$ motor koşusu (`test_H3M.wl {b,c,a}`, tüm 4 çizgi ve 4 anahtar, `swapS` doğrulandı): **`(2b)`, `(2c)` ve `(2a)` üçünde de kesin 0** (`(2c)` `alpha k=0` analitik PolyGamma 0; `(2a)/(2b)` `k=1` tekil `++`/`+-` karmaşık eşlenikleri $`2\,\mathrm{Re}[T(++)-T(+-)]=0`$'da özdeş iptal).
  - **Kapsam:** Kesin mod toplamları (`modesumB`, $`k\ge H`$ tam) $`b`$ ve $`d`$ kanallarını tüm $`H`$ mertebelerinde tam kapatır ($`\Delta b=\Delta d=0`$, hesaplandı). `a` ($`L_{uH}^2`$) kanalı için 3-3-3'te doğrudan hesaplananlar öncü $`O(H^2)`$ (`o1..o4`) ve tek-çizgi $`O(H^3M)`$'dir; $`O(H^4+)`$ / çok-çizgili $`O(H^3M)`$ / kesin $`k<H`$ 3-3-3 integralleri doğrudan çalıştırılmadı ama güçlü biçimde sıfıra kısıtlıdır (türetim).

## LEDGER.md, lines 1202–1212

### Ward tanısı

- **Özdeşlik.** (2.4)'ün kuadratik kısmının arka plan Bianchi özdeşliği $`B(J)=B(D_{\rm GF}\langle\kappa\psi\rangle)`$ veriyor. Homojen kaynak $`J=a\bar\eta+c\,tt`$ için:
  - $`B(J)\propto uc'+c-3a`$;
  - $`F_0=\Omega[-C'/2-3A'/2+2C/u]`$ ile, her homojen $`A`$, $`C`$ için tam olarak $`uc'+c-3a=F_0''/(2H)`$ (kayıtlı kontrol);
  - yani kaynak hacim içinde korunuyorsa $`\langle F_0\rangle`$ serbest denklemi $`F_0''=0`$'ı sağlıyor, çözümler $`\alpha+\beta u`$.
- **Bir döngü** (A2'nin sayıları, yeniden hesaplandı):
  - graviton + hayalet kaynağı hacim içinde tam korunuyor; tek tek korunmuyor ($`\epsilon^{-2}u^{-2}`$ ve $`H^2u^{-2}`$ terimleri birbirini götürüyor);
  - $`\langle F_0\rangle=-(2/H)\,c(1/H)\,(1-Hu)`$, yani yalnız kaynağın $`t=0`$'da açılmasının uyardığı serbest çözüm: $`F_0(1/H)=0`$, $`F_0'(1/H)=2c(1/H)`$. Serbest vakum etkileşimli BRST yükü altında değişmez değil.
- **Kaydırılmış ayar ve C4.** (2.26)–(2.30)'daki ayar değişikliğinin geciktirilmiş tepkisi, C4'ün işaretiyle, her $`z`$ için tam olarak $`F_0[\delta\langle\kappa\psi\rangle]=-\kappa\Omega^{-1}\varphi`$ sağlıyor. Bu, $`F+\delta F`$ ayarının Ward özdeşliği. Basılı (2.28) işaretiyle ters çıkıyor; C4, $`i`$ çarpanları sayılmadan doğrulanmış oluyor.
- **Sıfır nokta çapası.**

## LEDGER.md, lines 1219–1226

- $`(\hat a,\hat c)=\lambda(-3,1)+\mu(1,-1)`$:
    - $`(-3,1)`$, (2.29)–(2.30)'daki c-sayı ayar kaymasının öncü log kısmı. $`(Ht)^2`$ katsayısı $`h`$'yi değiştirmiyor; $`H_{\rm eff}`$'in tamamı yalnız $`\ln^1`$ eşleriyle birlikte tam kaymada değişmez;
    - $`h=-\mu/6`$;
    - $`\mu(1,-1)`$ kısmı bir vakum enerjisi: $`p=-\rho`$ ve $`\rho=(6/\kappa^2)(H_{\rm eff}^2-H^2)`$, [QGSI] (21a) (kayıtlı kontrol). [BR] s. 56 dipnotundaki "$`p=-\rho`$" bu kısım için doğru; amputasyonlu $`J`$'nin kendisi için değil ([BR]'nin toplamında $`p/\rho=\hat a/\hat c=-43/15`$);
    - korunum $`\lambda=0`$ demek. $`u\langle\kappa F_0\rangle/\Omega\to2\lambda K\ln^2(Hu)`$, yani $`\langle\kappa F_0\rangle\approx2\lambda K\ln^2(Hu)/(Hu^2)`$.
  - Öncü logda $`\lambda\neq0`$, (2.5)'in bir c-sayı kaymasının Ward özdeşliğine eşdeğer, $`\varphi\approx-(2\lambda K/\kappa H^2)u^{-3}\ln^2(Hu)`$ ile. Tanı bu yüzden "BRST bozulması" ile "etkin olarak kaydırılmış ayar"ı ayıramıyor; $`\mu`$'ye yapı gereği kör.
  - Yalnız (2a)–(2d) toplamı: bizim $`\lambda=1399/12\approx116.6`$, [BR] $`\lambda=14`$ ($`\mu=-1`$); (2d)'de ikisi de 14/3.
  - O sıradaki dört (2b) varyantı (karışık şema) $`\lambda`$'yı en çok 24.7, $`\mu`$'yü 112.8'e kadar kaydırıyor; yani $`\lambda=0`$ olsa bile $`h`$'yi onaylamazdı. Tek şema satırlarında (A5 Devam 8) $`\lambda`$ −59.3 ile +118.5, $`\mu`$ −474.9 ile +467.5 arasında kayıyor; $`\lambda`$ 57 ile 235 arasında, hiçbirinde sıfır değil. LN/LN'de $`\lambda`$ yalnız −3.9 kayarken $`\mu`$ −474.9 kayıyor ($`h`$ +79.2).

## LEDGER.md, lines 1263–1284

**Amaç.** Tsamis–Woodard 1996 ([BR] = hep-ph/9602316, [BR-SE] = hep-ph/9602317, [QGSI] = hep-ph/9602315) iki döngülü kuantum kütleçekim geri tepkisinin $`D=4`$'te [BR]'nin kendi eş hareketli $`\epsilon`$ şemasında bağımsız yeniden hesabı.

### 1. Nihai sonuç ve kapsam

- **Kapsam:** `[eş hareketli ε | tam mod toplamı / şema B | TW ayarı (2.5), [BR] başlangıç durumu | u⁻⁴, log derecesi 2]`.
- **Nihai değerler** ($`2^7`$ birimi $`=\tilde c=\kappa^4 H^2/(2^7\pi^4)`$; $`H_{\rm eff}=H\{1-(\kappa H/4\pi)^4 h\,(Ht)^2+O(Ht)\}`$; kör iç bileşim):

| Diyagram | $`\alpha`$ $`\{\mathrm{LUH}^2,\ \mathrm{LUH}\cdot\mathrm{LE},\ \mathrm{LE}^2\}`$ | $`\gamma`$ $`\{\mathrm{LUH}^2,\ \mathrm{LUH}\cdot\mathrm{LE},\ \mathrm{LE}^2\}`$ | $`h`$ | $`\lambda`$ | [BR] ile karşılaştırma |
|---|---|---|---|---|---|
| **(2a) TW** | $`\{-576,\ 1984,\ -1408\}`$ | $`\{673/3,\ -2555/3,\ 1882/3\}`$ | $`2501/27`$ | $`-964/9`$ | Fark $`D=(-84,\ +63/2)`$: $`\Delta h=+77/6`$, $`\Delta\lambda=-14`$ |
| **(2b)** | $`\{234,\ -460,\ 226\}`$ | $`\{-400/3,\ 668/3,\ -268/3\}`$ | $`-1649/27`$ | $`+898/9`$ | Birebir ([BR] (3.50)) |
| **(2c)** | $`\{216,\ -204,\ -12\}`$ | $`\{-56,\ 70,\ -14\}`$ | $`-172/9`$ | $`+8/3`$ | Birebir ([BR] (3.50)) |
| **(2d)** | $`\{-30,\ 0,\ 30\}`$ | $`\{4,\ 0,\ -4\}`$ | $`+5/9`$ | $`+14/3`$ | Birebir ([BR] (4.22)) |
| **Kör eklemeler (`inGr` + `(2e)`)** | $`\{0,\ -1296,\ +1296\}`$ | $`\{0,\ +553,\ -553\}`$ | $`0`$ | $`0`$ | $`P`$-nötr; $`\Delta h=\Delta\lambda=0`$ |
| **(2f)** | $`\{0,\ 0,\ 0\}`$ | $`\{0,\ 0,\ 0\}`$ | $`0`$ | $`0`$ | $`u^{-4}`$ terimi yok (doğrudan hesaplandı) |
| **Toplam (kör küme)** | $`\{-156,\ +24,\ +132\}`$ | $`\{+39,\ -6,\ -33\}`$ | **`13`** | **`0`** | [BR]: $`h=1/6`$, $`\lambda=14`$, $`\mu=-1`$; bizde **`h = 13, λ = 0, μ = −78`** |

- **Öncü logda tüm zincir uçtan uca bağımsız doğrulandı (hesaplandı):** `(2a)` integrandı (`devam12b/integ`), iç çekirdekler `Kgr`/`Kgh` (`innergr`), dış δ integrandları (`delta_build`), 252 uzaysal master (`devam12c/spatial`), 40 `(2a)`-özgü türün zaman integrali (`devam12c/time`), ortak 212 türün zaman integrali (`agy/d12d_time212/`, $`\vert\Delta h\vert\le 0.84\text{–}1.36`$, $`\vert\Delta\lambda\vert\le 2.5\text{–}4.1`$), `modesumB` $`b=(24,-6)`$, ve tüm parçaları doğrudan hesaplanan $`G_{\rm all}=(-24,-12)`$ ile $`d=(132,-33)`$ (`agy/py_check`, `agy/d12g_local_pkg/direct_G_2e.py`).
- **Hüküm (K4, K5):** Bu kapsamda **$`h = 13`$, $`\lambda = 0`$, $`\mu = -78`$ kesindir**; [BR]'nin $`\lambda = 14`$ korunmama hatası ve $`\Delta h = +77/6`$ farkı yalnızca (2a)'dadır.
- **Fiziksel yorum sınırları (K6, K7):**
  - **K7 (S, dar iddia):** [BR]'nin kendi eş hareketli $`\epsilon`$ düzenlemesinde $`\langle g\rangle`$'den tanımlı $`H_{\rm eff}`$ dilatasyonu bozan $`O(\kappa^2)`$ alana bağlı ayar değişikliklerine duyarlıdır (`Devam 14, 15, 17`). Düzenleyiciden bağımsız ayar bağımlılığı adayı olan IR parçası ($`\delta h_{\rm IR}=32\,m!\,\tilde c`$, #17 ailesi) Aşama C'de BRS/dilatasyon koruyan düzenleyicide sınanmalıdır.
  - **K6:** Her diyagramda $`P=a+b+d=0`$; iç kesme fiziksel alınınca $`\delta h=-2\tilde c`$, $`\lambda=0`$ (`Devam 16`); tüm halkalar fiziksel alındığında iç dönüşüm parçası $`-24\tilde c`$ (`Devam 12d/12g`). Dolayısıyla $`h`$ kesme uzlaşımından ayrılamaz.
