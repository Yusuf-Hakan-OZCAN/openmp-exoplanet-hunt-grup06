# Ötegezegen avı: seri referans BLS ve veri üreticiler.
# Ortak ölçüm düzeneği ortak/bench.h (değiştirmeden) kullanılır.
CC      ?= gcc
CFLAGS  ?= -O3 -march=native -fopenmp -Wall -Wextra
BENCH   := ../ortak
PY      ?= python3

all: bls_seri

bls_seri: bls_seri.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -o $@ $< -lm

# ---------------------------------------------------------------- sentetik girdiler
# Depoya konmaz; her makinede aynı tohumla aynı dosya üretilir.
veri: kucuk.lcb G1-ffi.lcb G2-karisik.lcb G3-uzun.lcb D-dogrulama.lcb

kucuk.lcb:          # geliştirme için, birkaç saniye
	$(PY) sentetik_uret.py --yildiz 6 --tohum 7 --kadans 10 -o $@ --gercek kucuk_gercek.csv
G1-ffi.lcb:         # 64 kısa yıldız (30 dk FFI, 1 sektör)
	$(PY) sentetik_uret.py --yildiz 64 --tohum 11 --kadans 30 --sektor 1 -o $@ --gercek G1-ffi_gercek.csv
G2-karisik.lcb:     # 8 yıldız, karışık kadans ve sektör sayısı
	$(PY) sentetik_uret.py --yildiz 8 --tohum 3 -o $@ --gercek G2-karisik_gercek.csv
G3-uzun.lcb:        # tek uzun yıldız (2 dk, 3 sektör)
	$(PY) sentetik_uret.py --yildiz 1 --tohum 5 --kadans 2 --sektor 3 -o $@ --gercek G3-uzun_gercek.csv
D-dogrulama.lcb:    # 240 yıldız, geri bulma oranı ve katalog provası için
	$(PY) sentetik_uret.py --yildiz 240 --tohum 2026 -o $@ --gercek D-dogrulama_gercek.csv --toi D-dogrulama_toi.csv

# ---------------------------------------------------------------- seri referans çıktıları
ref: bls_seri G1-ffi.lcb G2-karisik.lcb G3-uzun.lcb
	./bls_seri -i G1-ffi.lcb -o G1-ffi_seri.csv
	./bls_seri -i G2-karisik.lcb -o G2-karisik_seri.csv
	./bls_seri -i G3-uzun.lcb -o G3-uzun_seri.csv

# Hızlı duman testi: küçük küme + geri bulma özeti
dogrula: bls_seri kucuk.lcb
	./bls_seri -i kucuk.lcb -o kucuk_seri.csv
	$(PY) degerlendir.py --aday kucuk_seri.csv --gercek kucuk_gercek.csv

clean:
	rm -f bls_seri *.o

temizle: clean
	rm -f *.lcb *_gercek.csv *_toi.csv *_seri.csv

.PHONY: all veri ref dogrula clean temizle

# ---------------------------------------------------------------- paralel sürüm (grup 06)
# make bls_paralel teslim sürümünü derler: YONTEM=z4_task SIMD=c, yöntem adı z4_task_simd_c.
# Başka strateji derleme anında seçilir: make bls_paralel YONTEM=dis_dinamik [CC=clang]
# YONTEM hem bench.h kaydındaki yöntem adını hem de derlenen stratejiyi belirler (seri
# referansın "seri" adıyla karışmasın diye paralel ikilinin seri yolu seri_yol'dur).
# Hedef her çağrıda yeniden derlenir: YONTEM değiştiğinde eski ikilinin "güncel" sayılıp
# ölçümün yanlış stratejiyle alınmasını önler. Ölçümde ortamda CFLAGS tanımlı olmamalıdır
# (yukarıdaki CFLAGS ?= ödev bayraklarını verir).
# İ1: SIMD=c simd katlamayı ve dallanmasız taramayı ekler (her stratejiyle):
# make bls_paralel YONTEM=ic SIMD=c -> yöntem adı ic_simd_c. YONTEM verilip SIMD verilmezse
# simd'siz sürüm derlenir.
ifndef YONTEM
YONTEM = z4_task
SIMD   = c
endif
YONTEM_KAYIT = $(YONTEM)$(if $(SIMD),_simd_$(SIMD))
SIMD_BAYRAK  = $(if $(SIMD),-DBLS_SIMD -DBLS_TARAMA_$(SIMD))
bls_paralel: bls_paralel.c $(BENCH)/bench.h
	$(CC) $(CFLAGS) -I$(BENCH) -DYONTEM_ADI=\"$(YONTEM_KAYIT)\" -DYONTEM_$(YONTEM) $(SIMD_BAYRAK) -o $@ $< -lm

.PHONY: bls_paralel
