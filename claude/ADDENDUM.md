# ADDENDUM — KOD = B: tek loglu sayısal denetimin genişletilmesi (25 Kasım 2026)

`RESULT.md` ve `RESULT.sha256` değiştirilmedi. Bu ek yalnız `RESULT.md` §3'teki "Tek loglu katkı (`numcheck/`)" maddesinin kapsamını günceller; hiçbir sonuç sayısı değişmedi.

## Ne yapıldı

- `RESULT.md` yazılırken arka planda süren `numcheck/final/numworker.sh` koşuları bitti (`final/nq_a`, `final/nq_b`; günlük `final/analyze2_new.log`).
- Her tip için `final/summary2.py` (yöntem: `numcheck/REPORT.md`) koşuldu. Komutlar:
  - tek tek: `python final/summary2.py <tip>`;
  - toplu: α için 11 tip, γ için 6 tip birlikte (aşağıdaki tablolar).
- Yorumlayıcı `agy/py_check/.venv/bin/python`. Hiçbir koşu yeniden başlatılmadı; yalnız mevcut `final/an_*.json` çıktıları okundu.

## Yeni sonuçlar

Birim [BR] (3.50), LUH² katkısı. "Sınır", `summary2.py`'nin yok-etme-yok varsayımıyla verdiği hata sınırı.

| tip | kütüphane LUH² | en büyük \|D\|/\|b\| (++ / +−) | LUH² sınırı | durum |
|---|---|---|---|---|
| gamma_k1_c17_2_4_-1_z (+− eklendi) | 2171.7717 | 5.2e-10 / 9.5e-18 | 8.5e-13 | geçti |
| gamma_k1_c17_2_3_0_z | −1461.6679 | 2.5e-16 / 5.8e-18 | 4.6e-13 | geçti |
| gamma_k1_c19_2_5_0_z | 766.2260 | 2.0e-5 / 2.6e-7 | 3.0e-12 | geçti |
| alpha_k1_c8_1_2_1_n | −1116.9716 | 1.9e-18 / 8.9e-19 | 5.4e-20 | geçti |
| alpha_k1_c9_1_3_1_n | −1015.4634 | 8.5e-18 / 9.9e-18 | 8.7e-20 | geçti |
| alpha_k1_c11_1_4_1_n | 918.7528 | 1.0e-19 / 1.9e-5 | 3.8e-14 | geçti |
| gamma_k1_c13_1_5_0_z | −874.7926 | 1.0 / 2.3e-7 | — (3.8e+11) | **denetlenemedi** |
| alpha_k1_c5_0_5_1_w | 806.1127 | 1.0 / 3.7e-15 | — (71) | **denetlenemedi** |

- "Geçti": iki varyasyonda da temiz uydurma ve LUH² sınırı ≤ 3e-12. Tablodaki en büyük |D|/|b|, her L için en iyi analizden alınır; sınır en iyi L'den gelir (`summary2.py` docstring).
- **Denetlenemedi** (iki tip, ikisi de yalnız ++ varyasyonunda): kendi sayısal dış integralimiz ε uydurmasında temiz bir taban bulamadı. Örneğin `alpha_k1_c5_0_5_1_w_pp` L = 1e20'de en küçük artık 9.31, kabul edilen taban 3. Bu bir uyuşmazlık değil; bu iki tip için sınır verilemiyor. +− varyasyonları kütüphaneyle 2.3e-7 ve 3.7e-15 düzeyinde tutuyor.

## Güncellenmiş kapsam (temiz denetlenen tüm tipler)

| | tip sayısı | Σ\|kütüphane LUH²\| | Σ\|tip LUH²\| (REPORT.md alt sınırı) | kapsam | LUH² sınırlarının toplamı |
|---|---|---|---|---|---|
| α | 11 | 17499.67 | ≥ 31367 | ≈ %56 (önce %46) | 1.6e-12 |
| γ | 6 | 11276.31 | ≥ 22311 | ≈ %51 (önce %31) | 3.6e-11 |

- α tipleri: c9_1_3_0_z, c12_1_5_0_z, c8_1_2_0_z, c14_2_2_0_z, c27_2_4_0_n (k0), c2_0_3_1_w, c27_2_4_0_y (k0), c9_1_3_1_y, c8_1_2_1_n, c9_1_3_1_n, c11_1_4_1_n.
- γ tipleri: c18_2_5_-1_z, c18_2_4_0_z, c10_1_3_0_z, c17_2_4_-1_z, c17_2_3_0_z, c19_2_5_0_z.
- Payda REPORT.md'deki Σ|tip LUH²| alt sınırı. Gerçek toplam daha büyükse kapsam oranı daha küçük olur.
- Denetlenen tiplerden α ve γ LUH²'ye gelebilecek toplam hata < 1e-10 (yok-etme-yok varsayımı). Denetlenmeyen tipler için ayrı sayısal sınır yok.

## Sonuç

Uyuşmazlık bulunmadı. `RESULT.md` §1'deki (2a) değerleri (α −576, γ 673/3; tek loglu kısım α −1144/3, γ 845/3) değişmiyor. `RESULT.md` §3 ve §5'teki "%46 / %31" ifadesi bu ekle "≈ %56 / ≈ %51" olarak okunmalı.
