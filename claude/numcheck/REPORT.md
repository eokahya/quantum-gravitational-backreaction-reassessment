# numcheck (KOD = B, Adım 7): (2a) tek-log kısmının zaman integralinin bağımsız sayısal denetimi

## Yöntem
- Integrand (hesaplandı): pertype_lib.wl her master tipi/varyasyon için kütüphane yolunu (Spatial.wl, Assemble333 timeIntegrandVar, TimeIntegrals2 innerIntegrate2) üretimdeki gibi koşturur, f(al,be), g(vv), kütüphane T'yi dışa aktarır. Tip toplamları üretim chunk'larını derece >= 2'de tam veriyor (fark 0).
- İç integral g (hesaplandı): inner_check.wl (NIntegrate, 22 varyasyon, bağıl fark <= 2e-10); test_g.py (kendi karesel): alpha_k1_c9_1_3_0_z_pp, 7 noktada 1e-26..1e-30.
- Dış zaman integrali (kendi kod, kütüphane yok): numeval.py + numT.py, Gauss-Legendre, dps 130/n 96 (gerekirse dps 200/n 160); ep 1e-5.5..1e-11 (45 nokta; hp 1e-5..1e-12, 57 nokta), L = 1e16, 1e20 (c9_1_3_0_z: 1e16..1e28).
- ep uydurması final/analyze2.py (~85 taban), karşılaştırma tam-mod kütüphane T ile, tüm Lam^q dahil: D_k = b_k(sayısal) - b_k(kütüphane). Hızlı mod = tam mod (derece >= 2, fark 0).
- u bağımlılığı: f tam homojen (final/homog2.wl); kütüphane u^D Lam^0 polinomu tam kaydırma-değişmez (final/hom_lib.wl); doğrudan u = 1e-3 testi (final/numT_u.py, analyze_u.py; c9_1_3_0_z_pp, L = 1e13, 1e17): |D_0|/|b_0| ~ 2e-17, |D_2|/|b_2| ~ 2e-22.
- Sınır (final/summary2.py): |dc_kj| <= min_L (|D_k|+unc_k)/s^j (varsayım: yok etme yok), ağırlıklar contrib_from_Pi.

## İlk geçiş farkları (hepsi sayısal tarafın eseri)
- gamma c18_2_5_-1_z: yalnız sanal fark; eksik ep^m ln^3 ep tabanı. Genişletilmiş tabanla fark 1e-15 bağıl.
- alpha c12_1_5_0_z_pp: dps 130 karesel duyarlığı yetersiz (T ~ 1e113); dps 200 ile |D|/|b| <= 5e-17.
- gamma c18_2_4_0_z L=1e24: 23 nokta yetersiz; L=1e16,1e20'de 1e-16.
- eski summary.py Lam^q terimlerini atıyordu; summary2.py düzeltildi.

## Sonuçlar (LUH^2, [BR] (3.50) birimi)
| tip | kütüphane LUH^2 | max |D|/|b| | LUH^2 sınırı |
|---|---|---|---|
| alpha_k1_c9_1_3_0_z | -4642.7133 | 1e-16 (4 L) | < 1e-10 |
| alpha_k1_c12_1_5_0_z | 2873.7776 | 5e-17 (hp) | < 1e-10 |
| alpha_k1_c8_1_2_0_z | 1766.2614 | 4e-15 | 7e-17 |
| alpha_k1_c14_2_2_0_z | -1633.2898 | 1e-18 | 3e-20 |
| alpha_k0_c27_2_4_0_n | -1215.6081 | 2e-18 | 2e-19 |
| alpha_k1_c2_0_3_1_w | -1208.4777 | 3e-16 | 2e-16 |
| alpha_k0_c27_2_4_0_y | -554.3919 | 5e-16 | 1e-12 |
| alpha_k1_c9_1_3_1_y | 553.9634 | 3e-16 | 4e-13 |
| gamma_k1_c18_2_5_-1_z | -3384.7249 | 4e-15 (hp, 1 L) | 3e-11 |
| gamma_k1_c18_2_4_0_z | 1815.3066 | 2e-16 | 8e-13 |
| gamma_k1_c10_1_3_0_z | 1676.6163 | 7e-16 | 2e-17 |
| gamma_k1_c17_2_4_-1_z (yalnız ++) | 2171.7717 | 2e-16 | +- koşuyor |

## Kapsam ve sınır
- Üretim tek-log LUH^2: alpha -1144/3, gamma 845/3 (tip katkılarındaki transandantallar toplamda tam yok oluyor: gözlendi).
- Sigma|tip LUH^2| alt sınırı: alpha >= 31367, gamma >= 22311. Denetlenen: alpha 14448.5 (%46), gamma 6876.6 (%31; c17_2_4_-1_z +- bitince %40). Ek tipler arka planda sürüyor (final/analyze2_new.log; final/summary2.py ile eklenir).
- Sınır: denetlenen tiplerden alpha ve gamma LUH^2'ye toplam hata < 1e-9 (hesaplandı, yok-etme-yok varsayımı). Denetlenmemiş tipler için sayısal sınır yok; aynı motor 12 farklı yapıda tipte 1e-14 bağıl düzeyde doğrulandı (varsayım: aynı doğruluk). Uyuşmazlık bulunmadı.
