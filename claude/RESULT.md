# RESULT — KOD = B: (2b) ve (2a) diyagramlarının YTW26 öz-enerjisiyle hesabı

Görev: `PROMPT_karar_verici_2a.md`. Bütün dosyalar `decisive/B/` altında. Birim, [BR] (3.50)'deki gibi κ⁴H²/(2⁷π⁴); sayılar u⁻⁴ katsayıları. LUH = ln(Hu), LE = ln(Hε).

**Düzenleyici notu.** Bu klasördeki hesabı, düzenleyici oturumun başlattığı taze ajanlar yaptı. Ajanlara (2a) için hiçbir hedef değer verilmedi. Düzenleyici oturum, prompt'u kendisi yazdığı için hedef değerleri biliyordu; bu yüzden sayılar yalnız ajanların betiklerinden alındı, düzenleyici hiçbir sayıyı değiştirmedi ya da seçmedi. Kör kural ihlali riski Bölüm 6'da.

## 1. Sonuç

| | α: LUH² / LUH·LE / LE² | γ: LUH² / LUH·LE / LE² |
|---|---|---|
| **(2b)** (`Kghost_corrected`) | **234** / −460 / 226 | **−400/3** / 668/3 / −268/3 |
| **(2a)** (`Kgrav_corrected`) | **−576** / 672 / −640 | **673/3** / −1394/3 / 769/3 |

- **(2a), LUH²'den:** h = (α + 10γ)/18 = **2501/27**, λ = −(α + 4γ)/3 = **−964/9**.
- **Kesinlik:** LUH² katsayıları simgesel olarak tam rasyonel; EulerGamma, ln 2 ve ψ(n+½) terimleri sadeleşiyor (Wolfram ve sympy, `diag2a/exact_check.py`). LUH·LE ve LE² katsayıları ≥ 40 basamaklı sabitlerden geliyor ve 1e-25 içinde rasyonel.
- **Karşılaştırılan yalnız LUH².** LUH·LE ve LE², YTW26'nın yerel tabloları konmadığı için yerel terimlere bağlı; karşılaştırmada kullanılmamalı (prompt §2).

## 2. Kalibrasyon ((2b))

- Tek genel sabit: α'dan uydurulan 1, γ'dan uydurulan 1; ilk ilkelerden türetilen sabit de 1 (`outer/CONVENTIONS.md` §7). Hedefle fark 0.
- Ön çarpan: α, γ = (1/(2⁵π⁴)) (∂_u)^k 2Re[T(++) − T(+−)] u⁴; I_k = −(2⁶π⁴/κ²) u₁²u₂² Ô_k·K.
- Basılı Tablo 5 ile (2b) = (103, −551/6); tek sabitle tutmuyor (Bölüm 4).
- **(2a)'da hiçbir şey ayarlanmadı:** aynı kod, aynı ön çarpan, aynı sabit; yalnız iç çekirdek anahtarı farklı.
- Parçalar: (2b) α₀ = 96, α₁ = 138, γ₀ = −383/6, γ₁ = −139/2; (2a) α₀ = −78, α₁ = −498, γ₀ = 443/6, γ₁ = 301/2.

## 3. Hesabın organizasyonu ve denetimler

**İç çekirdek** (`reconcile/`). YTW26 Tablo 1, 5, 6, 7 iki ajan tarafından birbirinden bağımsız aktarıldı; 56/56 hücre aynı, PDF metin katmanıyla da birebir. Graviton döngüsü = Tablo 6/7 (toplam) − Tablo 5 (hayalet).

**Dış halka** (`outer/`). x'teki kübik köşe YTW26 (79)'dan, dış çizgiler YTW26 propagatöründen (D=4'te [BR] (2.14)–(2.15) N/L biçimine eşit; hesaplandı). Kendi tensör motoru; yasak kütüphane kullanılmadı. Bilinen sonuç testleri: [BR] (3.22)'nin x′↔x″ simetrikleştirmesi (k = 0, 1) tam eşit; [BR] (3.44)→(3.49) çalışılmış örneği birebir (ln³: 1/16, ln²: 7/32 + (3/16) ln 2).

**Organizasyon.** Türevler öz-enerjinin içinde; dış çizgiler x′ ve x″'de türevsiz. Bu, projenin mevcut zincirinden farklı bir ayrışım ve integrandda iki loglu terimler doğuruyor (Log[H²W2]·Log[H²Y2] ve yansıması; anahtar başına 120–306 terim).

**Integral.**
- Tek loglu terimler: izinli `Spatial.wl` ve `TimeIntegrals.wl`, kendi koşturucuyla (`diag2b/run_time.wl`, `twolog/TimeIntegrals2.wl` hızlı kipi).
- İki loglu terimler: yeni iki loglu uzaysal master'lar (`twolog/TwoLogMasters.wl`, 14 tip) ve log çarpımlarını integre eden zaman makinesi (`twolog/TwoLogTime.wl`).
- Master'ların doğrulaması: kütle türevi özyinelemesi 75 basamakta; kütüphanenin 8 tek loglu master'ı yeniden üretiliyor; 6 boyutlu doğrudan sayısal integrale göre bağıl fark 2e-15…3e-8.
- Zaman makinesinin doğrulaması: UV-sonlu 4 tip doğrudan 2B integralle O(u) farkla; UV-duyarlı 3 tip ln ε ikinci farkıyla 3e-6…7e-4.

**Bağımsız sayısal yollar.**
- İki loglu katkı (`twolog_num/`), analitik master'lar kullanılmadan, kendi kübatür ve kendi zaman karesellemesiyle: α −194.666666678 ± 8e-6, γ −57.333333383 ± 3e-6. Analitik değerler −584/3 ve −172/3; fark 1.1e-8 ve 4.9e-8. Anahtar ve tür başına da aynı.
- Tek loglu katkı (`numcheck/`): kütüphanenin zaman integrali, 12 tipte kendi yüksek hassasiyetli dış karesellemeyle (dps 130–200) 1e-10 bağıl düzeyde ya da daha iyi tutuyor. Kapsam: |tip LUH²| toplamının α'da %46'sı, γ'da %31'i; denetlenen tiplerden gelebilecek hata < 1e-9. Denetlenmeyen tipler için ayrı sayısal sınır yok (aynı motor 12 farklı yapıdaki tipte doğrulandı).
- Hızlı kip ile tam kütüphane kipi, tek loglu parçalarda derece ≥ 2'de birebir (k = 1: 23 parça; k = 0: inceleme 24 parça).

**Yapısal denetimler** (her parçada): ln Λ düşüyor; kübik ve dördüncü derece log yok; yalnız u⁻⁴; sanal kısım 0; SK doğrudan sınandı (α k = 1: T(−−) = T(++)*, T(−+) = T(+−)*).

**Sağlamlık.** Öz-enerjinin ayrık noktadan başka bir uzantısıyla (`Kgrav_correctedX`; integrand farklı, terim sayıları farklı) bütün katsayılar ve parçalar aynı. İç logdaki −2 ln 2 sabiti öncü katsayılara girmiyor (inceleme, hesaplandı).

**(LUH − LE) çarpanı.** (2b)'de ve (2a)'nın tek loglu kısmında her parçada tutuyor. (2a)'nın toplamında tutmuyor (α'da LUH² + LUH·LE + LE² = −544, γ'da 16); kaynak yalnız {y,z} türü iki loglu terimler. Bu terimlerin integralleri iki bağımsız yolla doğrulandı. Yerel terimler konmadığından bu çarpan bu organizasyonda geçerli bir sınama değil ve LUH²'yi etkilemiyor (varsayıldı; prompt §2).

## 4. YTW26 aktarım denetimleri ve baskı hataları

- **Tablo 6+7 (toplam, yerel olmayan):** basılı haliyle [BR-SE] Tablo 4a/4b'den 21/21 yapıda ayrılıyor ve YTW26 Ward özdeşliğini (86) 32/32 bileşende bozuyor; [BR-SE] Ward'ı sağlıyor. Kesin baskı hatası: satır 21'de ·5 eksik (7∂⁴/(2¹⁰·5·π⁴)), yalnız düz uzay Ward özdeşliğiyle zorlanıyor. Öteki sapmalar 21 monomluk en küçük düzeltme kümesiyle giderildi; düzeltilmiş toplam ayrık noktalarda [BR-SE]'ye eşit ve Ward'ı sağlıyor. Düzeltmeler tek değil; tek tek monomlar baskı hatası diye iddia edilmiyor.
- **Tablo 5 (hayalet):** doğrudan D=4 hayalet döngüsü hesabından 7 yapıda (1, 2, 7, 8, 10, 11, 12) ayrılıyor. 10 monomluk düzeltmeyle tam tutuyor. Basılı satır 1 (ln) iki kez H³ taşıyor; satır 9 (ln) iki parça arasında işlem işareti yok (ayrık noktada etkisiz).
- **Tablo 7 satır 18:** eşlenmemiş köşeli parantez; iki okuma da bağımsız denetimleri geçmiyor, çözülemedi.
- **(79):** 4. terim g̃^{αγ}g̃^{δ(μ}δ^{ν)}_0 h_{γδ,α} basılmış; doğrusu g̃^{α(μ}δ^{ν)}_0 g̃^{γδ} h_{γδ,α}. Gerekçe: [BR] (2.4) kübik Euler–Lagrange eşitliği, Einstein–Hilbert κ¹ mertebesi ve [BR] (3.22) testi.
- **Başkaları:** (66)'da "−i/2" yerine −1/2; (77)'de D13-ln katsayısı boyutça tutarsız; (35)'in ikinci özdeşliği −4 olmalı; (84)'te η_{μν} yerine η_{αβ}.
- **Sonuç:** basılı tablolarla hesap (2b)'yi vermiyor. Düzeltilmiş çekirdekle (2b) birebir tutuyor. (2a) basılı tabloyla koşulmadı (Bölüm 5).

## 5. Kapsam, varsayımlar ve sınırlar

- **İç graviton çekirdeği YTW26'dan bağımsız bir sınama değil.** Basılı tablolar bağımsız denetimleri geçmediği için, düzeltilmiş çekirdek ayrık noktalarda kurulumu gereği [BR-SE] toplamı eksi doğrudan hayalet döngüsü. Bu hesabın bağımsız olarak sınadığı şeyler: dış halka ve köşe (YTW26 (79)), integrand organizasyonu (türevler öz-enerjinin içinde), SK muhasebesi ve integralin tamamı (yeni iki loglu master'lar dahil).
- **Basılı tabloyla (2a)** (`Kgrav_printed`, `_r18bracket`) ve `Kgrav_correctedB` uzantısıyla koşulmadı (süre). Basılı Tablo 6/7 Ward'ı bozduğu için anlamlı bir sonuç vermesi beklenmiyor.
- **Varsayımlar** (prompt ve dış ekip): iç T* eş-zaman temas terimleri atıldı; YTW26 yerel tabloları ve (103)–(104) konmadı; dış çizgi logundaki ¼ atıldı; {1,1,1,y} master'ının sınırlı f(r) kısmı alınmadı (u⁻⁴ × sabit); u′ = 1/H başlangıç yüzeyi terimleri sınanmadı.
- **Tek loglu kısmın sayısal denetimi** |tip LUH²| toplamının α'da %46'sını, γ'da %31'ini kapsıyor; ek tipler numcheck klasöründe hâlâ koşuyordu.
- **Kullanılan kütüphaneler:** yalnız `code/lib/Core.wl`, `Spatial.wl`, `TimeIntegrals.wl`, `Assemble333.wl` (incelemede grep ile doğrulandı); `code/A3/printed_targets.wl` yalnız [BR-SE] karşılaştırması için okundu.

## 6. Kör kural

- İnceleme, kodda yasak dosya kullanımı ya da LEDGER'ın kör bölümlerine atıf bulmadı.
- **Risk:** dış ekip `outer/src/BR.txt` dosyasına [BR]'nin tam metnini çıkardı; bu metin kör tutulan (3.50), (3.51) ve (5.1)–(5.3)'ü de içeriyor. İnceleme ajanı istemeden (3.51b)'nin bir parçasını gördüğünü bildirdi. (2a)'da hiçbir ayar yapılmadığı ve sayılar tam rasyonel olarak hesaptan çıktığı için bu, sonucu etkileyebilecek bir kanal değil; yine de açıkça kaydediliyor.

## 7. Dosyalar

`transcribe_1/`, `transcribe_2/` (aktarımlar); `ghost_direct/` (doğrudan hayalet döngüsü, [BR-SE] noktasal toplam); `outer/` (dış tensör, CONVENTIONS.md, runner333.wl); `reconcile/` (birleştirme, denetimler, `K_inner_BR.wl`); `diag2b/` ((2b), integrand kurucu, koşturucu, HOWTO_2a.md); `twolog/` (iki loglu master'lar ve zaman makinesi, (2a) koşuları, `logs/assemble_final.log`); `twolog_num/` (bağımsız sayısal iki loglu yol); `diag2a/` (uzlaştırma, `reconcile_results.m`, `exact_check.py`); `numcheck/` (tek loglu sayısal denetim, REPORT.md); `review/` (çekişmeci inceleme).
