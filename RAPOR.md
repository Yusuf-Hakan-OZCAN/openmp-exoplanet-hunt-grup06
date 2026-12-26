# Ötegezegen Avı: Grup 06 Raporu

| Alan | Değer |
|---|---|
| Grup | 06 |
| Sözcü öğrenci no | 23\*\*\*153 |
| Depo | https://github.com/Yusuf-Hakan-OZCAN/openmp-exoplanet-hunt-grup06 |
| Gerçek veri | Sektör 61, `grup06.lcb` |

## 1. Özet

Son strateji `z4_task`'tır: her yıldız bir task olur, periyot döngüsü `taskloop` ile bloklara bölünür; buna İ1 vektörleştirmesi eklenmiştir. G2'de p = P_fiz = 6 için hızlanma GCC ile 5,54, Clang ile 5,92'dir (Tablo 3). D kümesinde geri bulma oranı seri sürümle aynıdır: 95/124 (0,766) (Tablo 7). Sektör 61 dilimimizdeki 718 yıldızdan 95 güçlü aday çıktı ve dilimdeki 29 TOI'nin 26'sı bulundu (Tablo 8). İncelenen 16 adaydan biri, TIC 445648583, gezegen adayı olarak değerlendirildi (Tablo 9).

## 2. Paralelleştirme stratejisi

### Z1, İ2 ve İ5: Dış döngü ve thread bağlama

Yıldız döngüsü `parallel for` ile paralelleştirildi. Her yıldız seri yoldaki `yildiz_ara_seri` ile hesaplandığı için çıktı seriyle bit düzeyinde aynıdır. GCC ile p = 6'da (Tablo 6) G2'de `static` 11,8 s, `dynamic,1` ve `guided` 10,8 s sürdü: `static` büyük yıldızı başka bir yıldızla aynı thread'e verebilir. İyi bir dağıtım da en büyük yıldızın süresinin altına inemez; bu yıldız tek başına işin yaklaşık yarısıdır. G3'teki tek yıldızda dış döngü hızlanma sağlamaz (10,2 s). Bu sınır, Z4'te iç paralelliğin gerekçesidir. G1'de GCC ile `static` 2,87 s, diğerleri 2,51 s sürdü; Clang'da üçü de 2,2 s olduğundan bu fark schedule'a bağlanamaz. İ2'de yıldızlar n × T maliyetine göre büyükten küçüğe sıralanıp `dynamic,1` ile dağıtıldı (LPT). Süre yine en büyük yıldızla sınırlı kaldığından `dynamic,1`'e göre belirgin kazanç sağlamadı (G2, p = 6: 10,79 / 10,85 s).

İ5'te son strateji dört `OMP_PLACES` / `OMP_PROC_BIND` ayarıyla (cores/threads × close/spread) p = 6 ve 12'de ölçüldü (`olcumler_ek.csv`); ayarlar arasındaki fark her girdide %4'ün altında kaldı. Ölçümler WSL2'de alındığından thread'lerin gerçek çekirdeklere yerleşimini Hyper-V belirler. Makinede P/E ayrımı olmadığı için README'deki static/dynamic yorumu burada geçerli değildir.

### Z2, Z3 ve İ4: İç döngü, indirgeme ve detrend

İç stratejide yıldızlar sırayla işlenir; her yıldızın periyot döngüsü `schedule(dynamic, 32)` ile paylaştırılır. `S` ve `C` tamponları paralel bölgede thread başına bir kez ayrılır. Uzun periyotlarda kutu sayısı arttığından iterasyon yükü eşit değildir. Geliştirme sırasında bir üyenin bilgisayarında (`p = 8`, ölçüm dosyası yok) `static` ve `guided` G1'de yaklaşık 1,8 kat yavaştı; `dynamic`'te chunk 8, 32 ve 128 arasındaki fark yaklaşık %2'ydi, 32 seçildi. SDE toplamları `reduction(+)` ile, en iyi periyot eşitlikte küçük `k`'yı seçen `declare reduction` ile bulunur; `--spektrum` çıktısı seri sürümle bit düzeyinde aynıdır. İ4'te kayan medyan noktalar üzerinde `schedule(static)` ile paralelleştirildi, sıkıştırma seri sırayla yapılır. Paralel detrend G3'te seri payı her `p`'de azaltır (Tablo 5: `p = 6`, GCC 0,117 → 0,086, Clang 0,084 → 0,056).

### Z4: son strateji

Son strateji iç içe görev yapısıdır (`z4_task`): her yıldız bir task olur ve yıldızın periyot döngüsü `taskloop` ile bloklara bölünür. Böylece G1'de yıldızlar, G3'te tek yıldızın periyot blokları, G2'de ikisi birlikte thread'lere dağılır. Blok sayısı sabit `grainsize` yerine takım boyunun 8 katıdır (`num_tasks`): libgomp, takımdaki ve üretilecek task sayısının toplamı takım boyunun 64 katını aşınca blokları üreten thread'de sırayla çalıştırır; sabit `grainsize(64)` G3'te periyot döngüsünü fiilen seri bırakıyordu. G3'te detrend'in seri payı, kayan medyan da `taskloop` ile paralelleştirilerek azaltılmıştır.

Seçim ölçümle yapılmıştır (Tablo 3, Tablo 6, Şekil 1, Şekil 2; p = 6). Dış döngü stratejileri G3'te hızlanmaz (S ≈ 1), çünkü tek yıldız tek thread'e düşer; G2'de en uzun yıldız toplam süreyi belirler (S ≈ 1,6). İç strateji yıldızları sırayla işlediğinden G2'de 3,56'da kalır (GCC). Son strateji G2'de 5,54 (Clang 5,92), G3'te 6,08 (Clang 6,42) hızlanma verir. G1'de stratejiler birbirine yakındır; son strateji en hızlısından GCC'de %11, Clang'da %8 yavaştır. Bu fark `simd` sürümünde ortaya çıkar (§7). Yine de hız notunda kullanılan G1 ve G3 geometrik ortalaması en yüksek olan stratejidir: GCC'de 4,70 (`simd`'siz 4,11, iç 3,87), Clang'da 5,21 (4,62, 4,40).

![Şekil 1. Hızlanma, GCC 13.3](sekil/hizlanma_gcc.png)

![Şekil 2. Hızlanma, Clang 18.1](sekil/hizlanma_clang.png)

*Şekil 1–2. Hızlanma S = T_seri / T_p; T_seri iki derleyicinin en kısa seri süresidir. Gri alan fiziksel çekirdek sayısının (P_fiz = 6) üstüdür.*

### İ1 ve İ3

İ1'de katlama döngüsü ikiye ayrılmıştır: kutu indeksi `#pragma omp simd` ile hesaplanır, saçılımlı toplama ayrı bir döngüdedir; kutu taraması dallanmasızdır. Derleyici raporlarına göre (`sonuc/vektorlesme_gcc.txt`, `sonuc/vektorlesme_clang.txt`) kutu indeksi döngüsü iki derleyicide de vektörleşmiş, saçılımlı toplama ve tarama vektörleşmemiştir. Kazanç G2'de %25–28, G3'te %27–32'dir (Tablo 6). İ3'te `--onbin 10` D kümesinde süreyi %55 kısaltmış, geri bulma değişmemiştir (§5, Tablo 7).

| Döngü (`kod/bls_paralel.c`, satır) | GCC 13.3 | Clang 18.1 |
|---|---|---|
| Kutu indeksi, `omp simd` (550–552) | `optimized: loop vectorized using 32 byte vectors` | `vectorized loop (vectorization width: 4, interleaved count: 4)` |
| Saçılımlı toplama (567) | `missed: couldn't vectorize loop` | `loop not vectorized` |
| Kutu tarama (592) | `missed: couldn't vectorize loop` | `loop not vectorized` |

Derleme komutu bu dosyaların başındadır.

## 3. Ölçüm ortamı

**Tablo 1. Ölçüm ortamı**

| Alan | Değer |
|---|---|
| Sunucu / işlemci modeli | Sunucu kullanılmadı: ölçümler hocanın talimatıyla grubun dizüstü bilgisayarında alındı. Intel Core i5-11400H (Tiger Lake-H, 1 soket); Windows üzerinde WSL2, Ubuntu 24.04.4 LTS, Linux 5.15.167.4-microsoft-standard-WSL2 (Hyper-V hipervizörü altında) |
| Fiziksel çekirdek / mantıksal işlemci / NUMA düğümü | 6 / 12 / 1 (P_fiz = 6, P_mant = 12; ölçülen p = 1, 2, 4, 6, 12) |
| Çekirdek türleri (ör. P/E) ve frekans | Tek tür çekirdek (P/E ayrımı yok), çekirdek başına 2 donanım thread'i; temel frekans 2,70 GHz, tek çekirdekte en çok 4,50 GHz (Intel belirtimi); çalışma frekansı WSL2 içinden okunamıyor |
| Derleyiciler ve sürümleri | GCC 13.3.0 (Ubuntu 13.3.0-6ubuntu2~24.04.2), çalışma zamanı libgomp1 14.2.0-4ubuntu2~24.04.2 paketi; Clang 18.1.3 (Ubuntu 1:18.1.3-1ubuntu1), çalışma zamanı libomp 18.1.3 |
| Derleme bayrakları | `-O3 -march=native -fopenmp` (`-march=native` = `tigerlake`, AVX-512 dahil); son strateji ayrıca `-DBLS_SIMD -DBLS_TARAMA_c` (İ1). Teslim sürümü: `make bls_paralel` (`YONTEM=z4_task SIMD=c` ile aynı) |
| `OMP_PLACES` / `OMP_PROC_BIND` | `cores` / `close`; İ5'te ayrıca `threads` ve `spread` |
| Tekrar sayısı / raporlanan istatistik | 1 ısınma + 5 tekrar / medyan (`ortak/bench.h`, değiştirilmeden) |

## 4. Süre ve hızlanma

Son strateji (Z4) sütunu teslim sürümüdür: z4_task ve İ1 vektörleştirmesi (`SIMD=c`). Bütün değerler `sonuc/olcumler.csv` dosyasından, `dogru = 1`, `cores` / `close`.

**Tablo 2. Süre (s), girdi: G1-ffi , derleyici: GCC 13.3**

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 11,466 | 11,435 | 11,600 | 11,512 | 12,272 |
| 2 | — | 6,040 | 6,141 | 6,169 | 6,561 |
| 4 | — | 3,464 | 3,451 | 3,470 | 3,728 |
| 8 | — | — | — | — | — |
| 16 | — | — | — | — | — |
| P_fiz = 6 | — | 2,868 | 2,509 | 2,505 | 2,725 |
| P_mant = 12 | — | 2,286 | 2,177 | 4,156 | 2,426 |

**Tablo 2. Süre (s), girdi: G1-ffi , derleyici: Clang 18.1**

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 9,917 | 10,073 | 10,104 | 9,907 | 11,479 |
| 2 | — | 5,439 | 5,396 | 5,246 | 6,012 |
| 4 | — | 2,998 | 2,989 | 3,001 | 3,290 |
| 8 | — | — | — | — | — |
| 16 | — | — | — | — | — |
| P_fiz = 6 | — | 2,224 | 2,209 | 2,168 | 2,350 |
| P_mant = 12 | — | 1,970 | 1,949 | 5,022 | 2,078 |

**Tablo 2. Süre (s), girdi: G2-karisik , derleyici: GCC 13.3**

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 19,816 | 19,785 | 19,746 | 19,708 | 14,082 |
| 2 | — | 17,539 | 13,058 | 10,962 | 7,567 |
| 4 | — | 11,808 | 10,910 | 6,501 | 4,303 |
| 8 | — | — | — | — | — |
| 16 | — | — | — | — | — |
| P_fiz = 6 | — | 11,796 | 10,845 | 4,868 | 3,123 |
| P_mant = 12 | — | 10,838 | 10,874 | 4,611 | 2,695 |

**Tablo 2. Süre (s), girdi: G2-karisik , derleyici: Clang 18.1**

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 17,313 | 17,549 | 17,301 | 17,351 | 13,384 |
| 2 | — | 15,373 | 11,900 | 10,008 | 7,242 |
| 4 | — | 10,822 | 10,679 | 5,886 | 4,052 |
| 8 | — | — | — | — | — |
| 16 | — | — | — | — | — |
| P_fiz = 6 | — | 10,736 | 10,161 | 4,410 | 2,923 |
| P_mant = 12 | — | 10,013 | 9,982 | 4,637 | 2,635 |

**Tablo 2. Süre (s), girdi: G3-uzun , derleyici: GCC 13.3**

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 10,228 | 10,247 | 10,208 | 10,244 | 7,087 |
| 2 | — | 10,245 | 10,234 | 5,611 | 3,913 |
| 4 | — | 10,192 | 10,191 | 3,294 | 2,119 |
| 8 | — | — | — | — | — |
| 16 | — | — | — | — | — |
| P_fiz = 6 | — | 10,211 | 10,228 | 2,471 | 1,538 |
| P_mant = 12 | — | 10,206 | 10,220 | 2,230 | 1,360 |

**Tablo 2. Süre (s), girdi: G3-uzun , derleyici: Clang 18.1**

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 9,353 | 9,397 | 9,342 | 9,412 | 6,758 |
| 2 | — | 9,356 | 9,374 | 5,182 | 3,793 |
| 4 | — | 9,378 | 9,415 | 2,968 | 2,071 |
| 8 | — | — | — | — | — |
| 16 | — | — | — | — | — |
| P_fiz = 6 | — | 9,476 | 9,394 | 2,210 | 1,456 |
| P_mant = 12 | — | 9,505 | 9,387 | 2,089 | 1,383 |

p = 8 ve 16 ölçülmedi: makinede 6 fiziksel çekirdek var; ikinin kuvvetleri P_fiz'e kadar alındı (OLCUM_KURALLARI madde 3). Seri kod tek thread'le çalışır; değeri p = 1 satırındadır.

**Tablo 3. Hızlanma S = T_seri / T_p ve verim E = S / p, p = P_fiz = 6, derleyici: GCC 13.3**

| Girdi | T_seri (s) | Dış dyn.: S | Dış dyn.: E | İç: S | İç: E | Son strateji: S | Son strateji: E |
|---|---|---|---|---|---|---|---|
| G1-ffi | 9,917 | 3,95 | 0,66 | 3,96 | 0,66 | 3,64 | 0,61 |
| G2-karisik | 17,313 | 1,60 | 0,27 | 3,56 | 0,59 | 5,54 | 0,92 |
| G3-uzun | 9,353 | 0,91 | 0,15 | 3,79 | 0,63 | 6,08 | 1,01 |

**Tablo 3. Hızlanma S = T_seri / T_p ve verim E = S / p, p = P_fiz = 6, derleyici: Clang 18.1**

| Girdi | T_seri (s) | Dış dyn.: S | Dış dyn.: E | İç: S | İç: E | Son strateji: S | Son strateji: E |
|---|---|---|---|---|---|---|---|
| G1-ffi | 9,917 | 4,49 | 0,75 | 4,58 | 0,76 | 4,22 | 0,70 |
| G2-karisik | 17,313 | 1,70 | 0,28 | 3,93 | 0,65 | 5,92 | 0,99 |
| G3-uzun | 9,353 | 1,00 | 0,17 | 4,23 | 0,71 | 6,42 | 1,07 |

T_seri, iki derleyicideki seri sürelerin (`bls_seri`) en kısasıdır (OLCUM_KURALLARI madde 4); üç girdide de Clang. G3'te E > 1 olması süper doğrusal ölçeklenme değildir, İ1 vektörleştirmesinden gelir (§4 metni).

**Tablo 4. Verim hızı, p = P_fiz = 6, son strateji.** "Katlama hızı" = Σ (n_kullanilan × n_periyot) / süre; çıktı CSV'sinden hesaplanmaktadır.

| Girdi | Derleyici | yıldız/s | katlama hızı (10⁹ nokta·periyot/s) |
|---|---|---|---|
| G1-ffi | GCC 13.3 | 23,49 | 0,485 |
| G1-ffi | Clang 18.1 | 27,23 | 0,562 |
| G2-karisik | GCC 13.3 | 2,56 | 1,647 |
| G2-karisik | Clang 18.1 | 2,74 | 1,759 |
| G3-uzun | GCC 13.3 | 0,65 | 1,828 |
| G3-uzun | Clang 18.1 | 0,69 | 1,931 |

**Tablo 5. Karp–Flatt deneysel seri payı e = (1/S − 1/p) / (1 − 1/p), derleyici: GCC 13.3, S = T_seri / T_p**

| p | G2, son strateji: e | G3, iç: e | G3, iç + paralel detrend (İ4): e |
|---|---|---|---|
| 2 | −0,126 | 0,200 | 0,181 |
| 4 | −0,002 | 0,136 | 0,113 |
| 8 | — | — | — |
| P_fiz = 6 | 0,016 | 0,117 | 0,086 |
| P_mant = 12 | 0,079 | 0,169 | 0,145 |

**Tablo 5. Karp–Flatt deneysel seri payı e = (1/S − 1/p) / (1 − 1/p), derleyici: GCC 13.3, ek: S₁ = T₁ / T_p, T₁ aynı kodun p = 1 süresi**

| p | G2, son strateji: e | G3, iç: e | G3, iç + paralel detrend (İ4): e |
|---|---|---|---|
| 2 | 0,075 | 0,095 | 0,083 |
| 4 | 0,074 | 0,095 | 0,076 |
| 8 | — | — | — |
| P_fiz = 6 | 0,066 | 0,089 | 0,062 |
| P_mant = 12 | 0,118 | 0,147 | 0,126 |

**Tablo 5. Karp–Flatt deneysel seri payı e = (1/S − 1/p) / (1 − 1/p), derleyici: Clang 18.1, S = T_seri / T_p**

| p | G2, son strateji: e | G3, iç: e | G3, iç + paralel detrend (İ4): e |
|---|---|---|---|
| 2 | −0,163 | 0,108 | 0,078 |
| 4 | −0,021 | 0,090 | 0,063 |
| 8 | — | — | — |
| P_fiz = 6 | 0,003 | 0,084 | 0,056 |
| P_mant = 12 | 0,075 | 0,153 | 0,121 |

**Tablo 5. Karp–Flatt deneysel seri payı e = (1/S − 1/p) / (1 − 1/p), derleyici: Clang 18.1, ek: S₁ = T₁ / T_p, T₁ aynı kodun p = 1 süresi**

| p | G2, son strateji: e | G3, iç: e | G3, iç + paralel detrend (İ4): e |
|---|---|---|---|
| 2 | 0,082 | 0,101 | 0,076 |
| 4 | 0,070 | 0,087 | 0,063 |
| 8 | — | — | — |
| P_fiz = 6 | 0,062 | 0,082 | 0,056 |
| P_mant = 12 | 0,124 | 0,151 | 0,121 |

T_seri Tablo 3'teki gibidir (Clang). G2'de son strateji İ1 sayesinde p = 1'de seri koddan hızlı olduğundan e küçük p'de negatiftir; GCC değerleri iki derleyicinin seri süre farkını da içerir. Ek tablolar aynı kodun p = 1 süresini taban alır ve yalnız paralelleştirmenin seri payını gösterir.

**Tablo 6. Schedule ve strateji karşılaştırması, p = P_fiz = 6, süre (s), derleyici: GCC 13.3**

| Strateji | G1-ffi | G2-karisik | G3-uzun |
|---|---|---|---|
| Dış, `static` | 2,868 | 11,796 | 10,211 |
| Dış, `dynamic,1` | 2,509 | 10,845 | 10,228 |
| Dış, `guided` | 2,507 | 10,811 | 10,223 |
| Dış, LPT + `dynamic,1` (İ2) | 2,581 | 10,790 | 10,233 |
| İç, chunk = 32 | 2,505 | 4,868 | 2,471 |
| İç içe / task + taskloop (Z4) | **2,447** | 4,346 | 2,247 |
| + `simd` (İ1) | 2,725 | **3,123** | **1,538** |

**Tablo 6. Schedule ve strateji karşılaştırması, p = P_fiz = 6, süre (s), derleyici: Clang 18.1**

| Strateji | G1-ffi | G2-karisik | G3-uzun |
|---|---|---|---|
| Dış, `static` | 2,224 | 10,736 | 9,476 |
| Dış, `dynamic,1` | 2,209 | 10,161 | 9,394 |
| Dış, `guided` | 2,198 | 9,848 | 9,394 |
| Dış, LPT + `dynamic,1` (İ2) | 2,170 | 9,805 | 9,417 |
| İç, chunk = 32 | **2,168** | 4,410 | 2,210 |
| İç içe / task + taskloop (Z4) | 2,173 | 3,911 | 1,999 |
| + `simd` (İ1) | 2,350 | **2,923** | **1,456** |

Kaynak ve ayarlar Tablo 2'deki gibidir. Z4 satırı z4_task'tır; son satır aynı stratejinin İ1 vektörleştirmesiyle teslim sürümüdür. Her sütunda en kısa süre kalın.

Son strateji G2 ve G3'te P_fiz'e kadar doğrusala yakın ölçeklenir (E = 0,92–1,07, Tablo 3). P_fiz'in üstünde 12 thread 6 çekirdeği paylaşır; süre yalnız %5–14 kısalır (Tablo 2).

Paralel kodun p = 1 süresi, dış ve iç stratejilerde seri koddan en çok %2 farklıdır (OLCUM_KURALLARI madde 4). Son strateji G2 ve G3'te tek thread'de de %23–31 hızlıdır (İ1); G3'teki E > 1 bundan gelir. G1'de ise %7 (GCC) ve %16 (Clang) yavaştır.

Aynı kodun p = 1 süresine göre Karp–Flatt e değeri (Tablo 5, ek tablolar) p = 2'den P_fiz'e hafifçe azalır (GCC, G2 son strateji 0,075 → 0,066): paralel ek yük p ile büyümez, kalan pay sabit seri kısımlardır. İ4'te paralel detrend bu payı G3'te 0,089'dan 0,062'ye indirir. p = 12'de e Tablo 5'in üç sütununda da 0,12–0,15'e çıkar, çünkü ek thread'ler yeni çekirdek getirmez.

## 5. Doğruluk ve geri bulma

**Tablo 7. Geri bulma (D-dogrulama, SDE ≥ 7)**

| Sürüm | S/N 5–10 | S/N 10–15 | S/N 15–25 | Tümü | Yanlış alarm | Süre (s), p = P_fiz |
|---|---|---|---|---|---|---|
| Seri referans | 12/27 | 31/36 | 52/61 | 95/124 (0,766) | 1/70 | — |
| Paralel (son strateji) | 12/27 | 31/36 | 52/61 | 95/124 (0,766) | 1/70 | 51,756 |
| Paralel + `--onbin 10` (İ3) | 12/27 | 31/36 | 52/61 | 95/124 (0,766) | 1/70 | 23,230 |

Paralel sürüm (son strateji) D kümesindeki 240 yıldızın hepsinde seri referansla uyumludur (`dogru = 1`) ve değerlendirme tablosu seriyle birebir aynıdır. Kaçırılan 29 sinyalin 15'i en düşük S/N aralığındadır (5–10); leke aktivitesi altındaki gezegenlerde (`aktif_gezegen`) geri bulma yalnız 9/23'tür. `--onbin 10`, 2 dakikalık eğrileri 10 dakikalık kutulara indirerek süreyi 51,8 s'den 23,2 s'ye, yani %55 kısalttı. Bu adım hesabı değiştirir: 240 yıldızın 126'sında bulunan periyot değişti, 22'sinde %1'den fazla. Yine de aynı 95 gezegen bulundu ve değerlendirme tablosu değişmedi. README'nin istediği gibi referans karşılaştırması `--onbin` olmadan yapıldı.

## 6. Gerçek veri sonucu

**Tablo 8. Dilim sonucu**

| Alan | Sentetik prova | Gerçek sektör |
|---|---|---|
| Grup / sektör | 06 / sentetik (`--grup 06 --toplam 17`) | 06 / 61 |
| Dilimdeki TIC sayısı / indirilen / atlanan | 100 / 100 / 0 ¹ | — |
| Toplam nokta sayısı | 1.738.274 | 11.194.313 |
| Süre (s), p = P_fiz | 29,748 | 107,939 |
| Güçlü aday sayısı | 59 | 95 |
| Bilinen TOI geri bulma (bulunan / dilimdeki) | 39 / 45 | 26 / 29 |
| `yanlis_pozitif_adayi` / `incelenecek` | 8 / 14 | 58 / 16 |

¹ Prova `sentetik_uret.py` ile üretildi; indirme yapılmadı.

Dilimdeki 718 yıldızın 95'i güçlü aday ölçütünü (SDE ≥ 7, S/N ≥ 7, en az 2 geçiş) sağladı. Bunların 21'i bilinen bir TOI'nin periyoduyla ya da harmoniğiyle eşleşti. 58'i en az bir yanlış pozitif bayrağı taşıdığı için ayrıldı; en sık görülenler `ikincil` (34) ve `derin` (25), bir aday birden çok bayrak taşıyabilir. Kalan 16 aday inceleme formuna gitti. Periyodu 0,5–13 g olan 29 TOI'nin 26'sı bulundu. Kaçan üçünde (TOI 6702.01, 788.01, 4403.01) en güçlü tepe başka bir periyotta çıktı ve güçlü aday eşiğinin altında kaldı (SDE 4,3–7,4; S/N ≤ 6,4). `ortak_periyot` bayrağı yalnız kendi dilimimizden hesaplandı; sınıf kataloğunda sayılar değişebilir.

**Tablo 9. İnceleme formları özeti**

| TIC | Periyot (g) | Derinlik (ppm) | SDE | Bayraklar | Grubun kararı |
|---|---|---|---|---|---|
| 238920872 | 6,5367 | 5237,4 | 9,34 | yok | Belirsiz |
| 237969900 | 0,5047 | 325,7 | 9,27 | yok | Aletsel sistematik / yıldız değişkenliği |
| 130613275 | 8,4777 | 4737,4 | 8,93 | yok | Belirsiz |
| 174867843 | 0,6179 | 446,2 | 8,92 | yok | Aletsel sistematik / yıldız değişkenliği |
| 445648583 | 1,8738 | 913,5 | 8,49 | yok | Gezegen adayı |
| 349043273 | 0,5000 | 7923,5 | 8,46 | yok | Aletsel sistematik / yıldız değişkenliği |
| 93723398 | 0,5750 | 26821,9 | 8,45 | yok | Aletsel sistematik / yıldız değişkenliği |
| 150031040 | 9,7335 | 2562,3 | 8,23 | yok | Belirsiz |
| 452845635 | 0,6442 | 5434,1 | 8,21 | yok | Aletsel sistematik / yıldız değişkenliği |
| 149250753 | 0,5315 | 1936,8 | 8,01 | yok | Aletsel sistematik / yıldız değişkenliği |
| 265171778 | 6,1672 | 10099,4 | 7,83 | yok | Aletsel sistematik / yıldız değişkenliği |
| 432042101 | 3,9020 | 2113,5 | 7,73 | yok | Belirsiz |
| 308644598 | 0,5577 | 365,6 | 7,70 | yok | Aletsel sistematik / yıldız değişkenliği |
| 312185839 | 11,9143 | 897,9 | 7,47 | yok | Aletsel sistematik / yıldız değişkenliği |
| 332387247 | 0,6058 | 908,3 | 7,16 | yok | Aletsel sistematik / yıldız değişkenliği |
| 133760004 | 1,8524 | 694,1 | 7,16 | yok | Aletsel sistematik / yıldız değişkenliği |

16 adayın 11'i yıldız değişkenliği ya da aletsel sistematik, 4'ü belirsiz, 1'i gezegen adayı olarak değerlendirildi. Öne çıkan aday TIC 445648583'tür: 1,87 günde bir 12 düzenli geçiş var ve ExoFOP'ta aday kaydı yok; biçimi V'ye yakın olduğundan merkez kayması testi gerekir. TIC 130613275 ve 238920872 ExoFOP'ta topluluk adayı olarak kayıtlıdır; ilki V biçimi ve büyük yarıçapı, ikincisi yüksek kirlenme oranı yüzünden belirsiz bırakıldı. Elenen adayların 7'sinde BLS, 1–5 saat dönemli bir dalgalanmanın tam katını periyot olarak seçti.

**Veri kaynakları ve atıflar**

| Veri / kaynak | Atıf |
|---|---|
| TESS görevi | *This work includes data collected by the TESS mission. Funding for the TESS mission is provided by NASA's Science Mission Directorate.* |
| MAST | *This paper includes data collected with the TESS mission, obtained from the MAST data archive at the Space Telescope Science Institute (STScI). Funding for US Institutions for the TESS mission is provided by the NASA Explorer Program. STScI is operated by the Association of Universities for Research in Astronomy, Inc., under NASA contract NAS5–26555.* |
| Işık eğrileri | TESS SPOC 2 dakikalık ışık eğrileri, MAST, doi:10.17909/t9-nmc8-f686 |
| TESS | G. R. Ricker vd., "Transiting Exoplanet Survey Satellite (TESS)," *JATIS*, 1(1), 014003, 2015 |
| SPOC | J. M. Jenkins vd., "The TESS science processing operations center," *Proc. SPIE* 9913, 2016 |
| ExoFOP | *This research has made use of the Exoplanet Follow-up Observation Program (ExoFOP; doi:10.26134/ExoFOP5) website, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program.* |

## 7. Tartışma

Araştırma eksenleri olarak girdi duyarlılığı, derleyici ve model ile açıklama seçilmiştir (OLCUM_KURALLARI). Stratejilerin sıralaması girdiye göre değişir: G1'de bütün stratejiler birbirine yakındır (GCC'de en yavaşı en hızlısından %17 uzun), G2 ve G3'te dış stratejiler iç ve son stratejinin 2–7 katı sürer (Tablo 6). Clang seri kodda %9–14, son stratejide p = 6'da %5–14 hızlıdır. Model ile açıklama §4'teki Karp–Flatt yorumudur.

İ1 vektörleştirmesi G2 ve G3'te kazandırırken G1'de tek thread'de bile kodu yavaşlattı (GCC %7, Clang %16; §4). Nedenini ölçecek zamanımız olmadı; ilk denenecek iş, bu farkın donanım sayaçlarıyla incelenmesidir. Resmi ölçümler 6 çekirdekli bir dizüstünde, WSL2 altında alındı; sonuçların çok soketli bir sunucuda doğrulanması açık kalan iştir.

Dış döngüde G2 süresini schedule'dan çok en büyük yıldız belirledi (§2). Daha fazla zaman olsaydı LPT sırası son stratejideki yıldız task'larının oluşturulma sırasına uygulanır, n × T maliyet tahmini de yıldızların ölçülen süreleriyle karşılaştırılırdı.

Paralel detrend G3'te seri payı azalttı, ancak sıfırlamadı (Tablo 5); kalan payın hangi adımdan geldiği ayrıca ölçülmedi. Daha fazla zaman olsaydı bu pay adım adım ölçülür, chunk karşılaştırması da resmi ölçüm makinesinde yinelenirdi.

## 8. Görev dağılımı

**Tablo 10. Görev dağılımı**

| Öğrenci (ad, no) | Üstlendiği adımlar (Z/İ) | Ortak işe katkısı (indirme, prova, inceleme) |
|---|---|---|
| Yusuf Hakan Özcan, 23\*\*\*153 | Z4 (`z4_task`), İ1 (`simd`), İ3 (`--onbin` ölçümü), İ4'ün son stratejiye uyarlanması (`detrend_task`); `bls_paralel.c` iskeleti ve `make` hedefi | Resmi ölçüm paketi (Tablo 1–4, 6 ve İ5 ölçümleri), gerçek dilimin işlenmesi (Tablo 8), inceleme formları, ekip PR'larının incelenmesi, teslim |
| Sefa Sunar, 24\*\*\*772 | Z1 (dış döngü, schedule karşılaştırması), İ2 (LPT), İ5 (thread bağlama deney planı ve yorumu) | Sınıf provası ve D kümesi koşuları (`--onbin` karşılaştırması dahil), gerçek dilimin denetimi (her 20. yıldız seri kodla), ekip PR'larının incelenmesi ve testleri; rapor §2 (Z1, İ2, İ5), Tablo 7, Tablo 8 prova sütunu |
| Sude Nur Öztürk, 21\*\*\*673 | Z2 (iç döngü `schedule` ve chunk seçimi), Z3 (`reduction` ve `declare reduction`), İ4 (paralel detrend ve Karp–Flatt) | Rapor §2 (Z2, Z3, İ4) ve Tablo 5 |

## 9. Hazır kod ve yapay zekâ beyanı

**Yusuf H. Özcan.** `kod/bls_paralel.c`, forkladığımız projedeki `kod/bls_seri.c` dosyası temel alınarak yazılmıştır. Bu üyenin kod, betik ve rapor kısımlarında ve inceleme formlarının (`inceleme/`) doldurulmasında Claude Code (Anthropic) kullanılmıştır; bütün değişiklikler üye tarafından incelenmiş ve test edilmiştir.

**Sefa Sunar.** Bu üyenin `kod/bls_paralel.c`'deki Z1 (`isle_dis`) ve İ2 (`isle_lpt`, `lpt_maliyet`) kodunda, test ve ölçüm komutlarında, PR incelemelerinde ve rapor kısımlarında Claude (Anthropic) kullanılmıştır; bütün değişiklikler üye tarafından incelenmiş ve test edilmiştir.

**Sude Nur Öztürk.** Bu üyenin `kod/bls_paralel.c`'deki Z2, Z3 ve İ4 kodunda ve rapor kısımlarında Gemini kullanılmıştır; bütün değişiklikler üye tarafından incelenmiş ve test edilmiştir.
