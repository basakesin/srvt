# V6 formal koşu raporu — MY-fixed ile YA-patched eşdeğerliği

**Sonuç: V6 kapısı GEÇTİ.** Her iki astrosit modunda (+ ve −) altı kritik istatistiğin altısı da
±0,20 SD eşdeğerlik marjının içinde kaldı. Kalan istatistiklerin geçme oranı (+) modunda %100,
(−) modunda %95,1 (en az %90 gerekiyor). Hiçbir istatistik "eşdeğer değil" çıkmadı.

| | |
|---|---|
| Spesifikasyon | SRVT v3.0.3 (`spec/SRVT_v3.0.3_Frozen_Specification.md`, SHA-256 `26fdb323…be713ad`) |
| Ön kayıt | `prereg/V6_K4_statistics.md` (değişiklik günlüğü a–d dahil) |
| Kod | commit `87cd86c`, kaynak manifesti `b2011245…dd49d140` (dondurma dosyasıyla aynı) |
| Koşu | 7 Aralık 2026 14:22 → 12 Aralık 2026 18:14 (Europe/Istanbul) |
| Makine | Linux, Intel Xeon W-2223 (4 çekirdek / 8 iş parçacığı), 61 GB RAM |
| Kapı çıktısı | `results/v6_formal_gate.json`, `results/v6_formal_archive_check.json` |

---

## 1. Amaç

SRVT, prematüre retinada damar gelişimini mekanistik olarak simüle eden bir model. Spesifikasyondaki
tüm küresel ve klinik modeller (V7, V8, Faz 0B, SRVT-DS) **MY-fixed** üzerine kuruluyor. MY-fixed,
Yoshimura ve ark. (2025) modelinin bu repoda sıfırdan yazılmış (clean-room) kopyası.

V6'nın sorusu: MY-fixed, yazarların kodunun K3 düzeltmeli hâli olan **YA-patched** ile, kendi
bağımsız rastgele sayılarıyla koşulduğunda istatistiksel olarak aynı sonuçları veriyor mu?
K3 düzeltmesi, orijinal numba çekirdeklerindeki sınır dışı bellek okumasını gideriyor
(spesifikasyon §6).

Pilotta MY-fixed'e yazarların rastgele sayıları verildiğinde 49 tam koşuda YA-patched ile bit
düzeyinde aynı sonuç elde edilmişti (replay). Formal V6 bunun dağılım düzeyindeki karşılığını
kanıtlıyor.

```
 Yoshimura kodu ──K3 yaması──▶ YA-patched ─┐
                                           ├──▶ K4 eşdeğerlik kapısı (her iki mod) ──▶ V7 / V8 ...
 srvt/ (clean-room) ─────────▶ MY-fixed  ──┘
```

## 2. Test tasarımı (ön kayıtlı, değiştirilmedi)

- **Kurulum:** Yoshimura Fig. 5: 512² hücre, dx 0,1, destek maskesi 250 hücre, 20.000 adım
  (PMA 15 → 40 hafta).
- **Kollar:** YA-patched (referans) ve MY-fixed. Kollar bağımsız, seed paylaşımı yok.
- **Astrosit modları:** (+) destek damarlarla birlikte büyür; (−) destek baştan tamamdır
  (negatif kontrol). Kapı her modda ayrı uygulanır, V6 ancak iki mod da geçerse geçer.
- **Koşu sayısı:** kol ve mod başına 1.800, indeks 40–1839, toplam 7.200. Bu sayı, gerçek fark
  0,05 SD olsa bile iki modun birlikte geçmesi için 0,93 güç sağlayacak şekilde varyans pilotundan
  hesaplandı (`results/v6_formal_freeze.json`, 2026-11-30'da donduruldu).
- **Test:** TOST (iki tek yönlü test). Ortalama farkın (MY − YA) %90 güven aralığı
  ±0,20·SD_ref içinde kalmalı; SD_ref, varyans pilotundaki YA-patched SD'si.
  - Geçer: aralık tamamen marjın içinde.
  - Sonuçsuz: aralık marjı kesiyor.
  - Eşdeğer değil: aralık tamamen dışarıda.
- **Karar kuralı:** altı kritik istatistiğin hepsi geçmeli ve kalanların en az %90'ı geçmeli.
  Referans SD'si sıfır olan istatistikler kapıdan çıkarılır, ama kritik istatistikler hiçbir
  zaman çıkarılmaz.
- **Şablon:** Yönelim skorları, pilot koşularından dondurulmuş şablona göre hesaplandı
  (`results/v6_template.json`).

## 3. Nasıl çalıştırıldı

### 3.1 Ortam

```bash
git clone https://github.com/basakesin/srvt.git && cd srvt
uv venv --python 3.13 .venv                       # CPython 3.13.18
uv pip install --python .venv/bin/python -r requirements-lock.txt
```

Paketler kilit dosyasıyla birebir yüklendi: numpy 2.5.3, scipy 1.18.1, numba 0.68.1,
llvmlite 0.50.0, pyamg 5.4.1, pandas 3.0.5, matplotlib 3.11.2.

### 3.2 Ön kontroller

| Kontrol | Komut | Sonuç |
|---|---|---|
| Birim testleri | `NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -q` | 22/22 geçti (168 s) |
| V10 tekrarlanabilirlik | `python scripts/v10_repro.py results/v10_linux_local.json` ve `--compare results/v10_linux.json results/v10_linux_local.json` | **PASS**: MY-fixed ve YA-patched maskeleri bit düzeyinde aynı, istatistik farkı 0, destek T_mean farkı 0 |

V10, bu makinenin repodaki Linux referansıyla aynı sayıları ürettiğini gösteriyor. Bu yüzden
formal koşunun, README_WINDOWS'ta öngörülen Windows dizüstü yerine bu Linux makinesinde yapılması
sonuçları etkilemiyor.

### 3.3 Koşu hattı

Windows `.bat` dosyalarının Linux karşılığı tek bir betikte toplandı: `linux/run_all.sh`.
Betik `setsid nohup systemd-inhibit` ile oturumdan bağımsız başlatıldı; uyku modu engellendi.

```bash
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1        # işçi başına tek iş parçacığı (spesifikasyon §12)
python scripts/v6_fig4_series.py run 6                                  # 1) Fig. 4 serisi
python -m srvt.v6.pilot --arms YA-patched MY-fixed --modes + - \
       --start 40 --n 1800 --jobs 8 --out results/v6_formal             # 2) formal V6
python scripts/v6_archive_check.py results/v6_formal                    # 3) arşiv bütünlüğü
python scripts/v6_formal_summary.py results/v6_formal                   # 4) K4 kapısı
```

**Hız ayarları:**
- İşçi sayısı 8 seçildi, yani her mantıksal çekirdeğe bir işçi. RAM sınırlayıcı değildi:
  işçi başına yaklaşık 1–1,5 GB, toplam yaklaşık 11 GB kullanıldı. Bu yüzden 25 dakikalık
  işçi benchmark'ı atlandı.
- CPU frekans yöneticisi `performance` moduna alındı.

```
 kurulum + testler + V10 ─▶ Fig. 4 serisi (6 koşu) ─▶ formal V6 (7.200 koşu) ─▶ arşiv kontrolü ─▶ K4 kapısı
     ~5 dk                    40 dk                     123 saat                    ~1 dk             ~1 dk
```

### 3.4 Süreler

| Aşama | Başlangıç | Bitiş | Süre |
|---|---|---|---|
| Fig. 4 serisi (1024², 6 koşu, 6 işçi) | 7 Ara 14:22 | 7 Ara 15:02 | 40 dk |
| Formal V6 (7.200 koşu, 8 işçi) | 7 Ara 15:02 | 12 Ara 18:12 | 123,2 saat (saatte 58,5 koşu) |
| Arşiv kontrolü + kapı | 12 Ara 18:12 | 12 Ara 18:14 | 2 dk |

8 işçi aynı anda çalışırken koşu başına süre (`seconds_total`):

| Kol | Mod | n | Medyan | Min | Maks |
|---|---|---:|---:|---:|---:|
| MY-fixed | + | 1800 | 237 s | 226 s | 370 s |
| MY-fixed | − | 1800 | 232 s | 152 s | 370 s |
| YA-patched | + | 1800 | 709 s | 553 s | 1198 s |
| YA-patched | − | 1800 | 767 s | 468 s | 1247 s |

Fig. 4 serisi (1024²): MY-fixed yaklaşık 900 s, YA kolları 2.257–2.413 s.

## 4. Bütünlük kontrolleri

- `v6_archive_check.py`: **7.200 koşu kontrol edildi, 0 sorun.**
- `v6_formal_summary.py`, karar vermeden önce şunları denetledi ve hiçbir sorun bulmadı
  (`integrity_problems: []`):
  - her (kol, mod, indeks) tam bir kez mevcut;
  - kol ve mod içinde yinelenen seed yok, seed'ler beklenen kuralla aynı;
  - spesifikasyon hash'i dondurulmuş dosyayla aynı;
  - tüm koşularda tek kod sürümü, tek istatistik revizyonu ve analizi yapan kopyayla aynı kaynak
    manifesti;
  - her koşu 20.000 adım.
- Analiz dosyalarının (şablon, varyans pilotu, `stats.py`, `power.py`, `pilot.py`, ön kayıt)
  SHA-256 değerleri `v6_formal_freeze.json` ile eşleşti.
- Tüm koşularda kayıtlı ortam: Python 3.13.18, numpy 2.5.3, numba 0.68.1; RNG numpy PCG64
  (SeedSequence).
- **K3 olayları:** YA-patched'te düzeltmenin devreye girdiği uç sayısı (+) modunda 1.845
  (1.800 koşunun 1.162'sinde), (−) modunda 1.787 (1.127 koşuda). Yani orijinal koddaki tanımsız
  davranış koşuların yaklaşık üçte ikisinde tetiklenirdi; düzeltmenin gerekliliği böylece
  doğrulanıyor.

## 5. Sonuçlar

### 5.1 Kritik istatistikler

Değerler referans SD birimindedir: fark = (MY − YA) / SD_ref, marj ±0,20.

| Kod | İstatistik | Mod + fark | Mod + %90 GA | Mod − fark | Mod − %90 GA | Karar |
|---|---|---:|---:|---:|---:|---|
| C1 | Global yönelim skoru G | −0,013 | [−0,062, 0,038] | 0,068 | [0,016, 0,154] | geçti / geçti |
| C2 | FAZ çevresi dikeylik V | −0,010 | [−0,057, 0,039] | 0,057 | [−0,002, 0,098] | geçti / geçti |
| C3 | Radyal hizalanma (ort. cos²) | 0,043 | [−0,009, 0,076] | 0,002 | [−0,059, 0,064] | geçti / geçti |
| C4 | Damar alanı, 20k adım | 0,021 | [−0,026, 0,059] | 0,008 | [−0,038, 0,051] | geçti / geçti |
| C5 | Dal sayısı, 20k adım | 0,061 | [0,006, 0,116] | −0,009 | [−0,076, 0,054] | geçti / geçti |
| C6 | Temporal 150 hücre varış adımı | −0,031 | [−0,076, 0,022] | 0,031 | [−0,023, 0,080] | geçti / geçti |

- C6 sansürü: hiçbir koşu sansürlenmedi; her iki kolda ve her iki modda payı %0. Yani damarlar
  her koşuda 20.000 adımdan önce temporal 150 hücreye ulaştı.
- En büyük kritik fark (−) modunda C1'de: 0,068 SD, güven aralığının üst ucu 0,154 SD.
  Marjın içinde kalıyor.

### 5.2 Kalan istatistikler

| Mod | Değerlendirilen | Geçti | Sonuçsuz | Eşdeğer değil | Geçme oranı |
|---|---:|---:|---:|---:|---:|
| + | 50 (6 kritik + 44) | 50 | 0 | 0 | %100 |
| − | 47 (6 kritik + 41) | 45 | 2 | 0 | %95,1 |

- **(−) modunda 3 istatistik kapı dışında kaldı:** `radial_temporal`, `tA_N150`, `tA_T150`.
  Bu modda destek baştan tamamlandığı için referans SD'leri sıfır; ön kayıt kuralı gereği
  raporlanıp kapıdan çıkarıldılar.
- **Sonuçsuz iki istatistik (−) modunda:** nazal damar uzanımı.
  - `V_N_10k`: fark −0,048 SD, %90 GA [−0,251, 0,027] SD
  - `V_N_20k`: fark −0,055 SD, %90 GA [−0,263, 0,012] SD
- **Neden sonuçsuz kaldılar:** Nokta tahminleri sıfıra çok yakın, ama güven aralıkları alt
  marjı biraz kesiyor. Nazal uzanım tamsayı hücre ölçeğinde küçük bir yayılıma sahip; formal
  koşulardaki SD, pilot SD'sinin yaklaşık 1,17–1,19 katı çıktı (`rms_dev_sd`). Bu da aralığı
  marja göre genişletti.
- Bu iki istatistik kritik değil ve %90 kuralının içinde kalıyor. Ayrıca ön kayıttaki karar
  kuralını değiştirmiyor.

Her istatistiğin farkı, güven aralığı, marjı ve normalize RMSE'si: `results/v6_formal_gate.json`.

## 6. Fig. 4 gelişim serisi ve kör puanlama paketi

- 3 kol (YA-original, YA-patched, MY-fixed) × 2 mod = 6 seri. Her seri 1024², maske 500,
  20.000 adım ve 200 adımda bir kare içeriyor.
- **Puanlama paketi** `results/v6_fig4/rating/` klasöründe: S01–S06 (PNG + TIF) ve
  `README_raters.txt`. Seriler karışık sırada ve etiketsiz.
- Biri dışarıdan iki oftalmolog yedi fenotipi 0/1/2 olarak puanlayacak.
- **Anahtar** (`results/v6_fig4/KEY_open_after_rating.json`) körlüğü korumak için bu commit'e
  **eklenmedi** ve `.gitignore`'a yazıldı. Yalnızca koşuyu yapan makinede duruyor; iki puanlama
  formu gelince eklenebilir.
- Seri başına `.json` dosyaları (`results/v6_fig4/*.json`) yalnızca kaynak bilgisi ve süre içeriyor.

## 7. Windows planından farklar

- **Makine:** Formal koşu, `windows/README_WINDOWS.md`'deki dizüstü yerine bu Linux iş
  istasyonunda yapıldı. V10 bit düzeyinde aynılığı gösterdiği için bunun sonuca etkisi yok.
- **Benchmark:** İşçi benchmark'ı (`v6_benchmark.py`) çalıştırılmadı. İşçi sayısı mantıksal
  çekirdek sayısına (8) eşitlendi, RAM sınırlayıcı değildi. Bu yüzden
  `results/benchmark_windows.json` yok.
- **V10 çıktısı:** Windows karşılaştırması yerine Linux–Linux karşılaştırması yapıldı:
  `results/v10_linux_local.json`.
- **Spesifikasyon ve analiz:** Ön kayıt, dondurulmuş analiz dosyaları, seed'ler ve koşu sayısı
  değişmedi.

## 8. Dosyalar

| Dosya | İçerik |
|---|---|
| `results/V6_FORMAL_RAPOR.md` | bu rapor |
| `results/v6_formal_gate.json` | K4 kararı, her istatistik için fark, GA, marj, karar |
| `results/v6_formal_archive_check.json` | arşiv bütünlüğü (7.200 koşu, 0 sorun) |
| `results/v6_formal/*.json` | koşu başına kayıt: kaynak bilgisi, seed, hash'ler, istatistikler (7.200 dosya) |
| `results/v6_fig4/` | Fig. 4 serisi kayıtları ve kör puanlama paketi (anahtar hariç) |
| `results/v10_linux_local.json` | V10 tekrarlanabilirlik çıktısı |
| `results/run_all.log`, `results/v6_fig4.log`, `results/v6_formal.log` | koşu logları |
| `linux/run_all.sh` | Linux koşu betiği |

**Git'e girmeyenler:** `.npz` ham arşivleri (`results/v6_formal` için yaklaşık 5,3 GB) repo
kuralı gereği git dışında. Koşuyu yapan makinede `results/v6_formal/` ve `results/v6_fig4/`
altında duruyorlar.

## 9. Sonraki adımlar

1. Spesifikasyon §11 tablosunda V6 satırının güncellenmesi. Kalan V6 parçaları: kör fenotip
   puanlaması ve ψ duyarlılık koşusu (makaledeki ±54° dal aralığı).
2. Kör puanlama: `rating/` klasörünün iki oftalmoloğa gönderilmesi; anahtarın formlar gelene kadar
   kapalı tutulması.
3. V7 (küresel taşıma) ve V8 (sonlu eleman çözücü).
