/* bls_paralel.c — TESS ışık eğrilerinde Box Least Squares (BLS) ile geçiş araması.
 * Grup 06 OpenMP sürümü. Ana depodaki kod/bls_seri.c dosyasından türetilmiştir:
 * veri yapıları, detrend, BLS çekirdeği, aday özellikleri, CSV çıktı ve referans
 * karşılaştırması bls_seri.c'den alınmıştır; değişen ve eklenen kısımlar yerinde açıklanır.
 * Kovács, Zucker & Mazeh (2002) yöntemi; faz katlama + binleme.
 *
 * Her yıldız için:
 *   1. Detrend: kayan medyan (pencere W gün) ile normalize, yukarı aykırı noktaları (parlama) at.
 *   2. (isteğe bağlı) Önceden binleme: ardışık noktaları --onbin dakikalık kutularda ortala.
 *   3. BLS: geometrik frekans ızgarası × süre ızgarası × faz (başlangıç kutusu) ızgarası.
 *      Her periyot için en büyük sinyal kalıntısı SR(P) bulunur; SR dizisinin argmax'ı en iyi aday.
 *   4. SDE = (SR_max - ort(SR)) / std(SR) ve aday özellikleri (derinlik, S/N, tek/çift derinlik,
 *      ikincil tutulma derinliği, gözlenen geçiş sayısı).
 *
 * Paralelleştirilecek yerler "TODO(OpenMP)" ile işaretlidir.
 *
 * Derleme : make bls_paralel YONTEM=<yöntem> [CC=clang]
 * Çalıştırma:
 *   ./bls_paralel -i test.lcb -o adaylar.csv                     (tek koşu, süre yazar)
 *   ./bls_paralel -i test.lcb -o adaylar.csv --olc               (bench.h: 1 ısınma + 5 tekrar, CSV'ye kayıt)
 *   ./bls_paralel -i test.lcb -o adaylar.csv --ref adaylar_seri.csv   (referansla karşılaştır)
 */
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "bench.h"

/* ------------------------------------------------------------------ strateji seçimi
 * Strateji derleme anında seçilir: make bls_paralel YONTEM=<ad> hem YONTEM_ADI="<ad>"
 * (bench.h kaydındaki yöntem adı) hem de YONTEM_<ad> makrosunu tanımlar. Böylece kayıttaki
 * ad ile çalışan strateji her zaman eşleşir. Yeni strateji: buraya bir #elif dalı, aşağıya
 * bir isle_* fonksiyonu ve hepsini_isle içine bir case. */
enum { STR_SERI, STR_DIS, STR_IC, STR_LPT, STR_Z4_TASK, STR_Z4_IC_ICE };

#if defined(YONTEM_seri_yol)
#  define STRATEJI STR_SERI
#elif defined(YONTEM_dis_statik)
#  define STRATEJI STR_DIS
#  define DIS_SCHEDULE static
#elif defined(YONTEM_dis_dinamik)
#  define STRATEJI STR_DIS
#  define DIS_SCHEDULE dynamic, 1
#elif defined(YONTEM_dis_guided)
#  define STRATEJI STR_DIS
#  define DIS_SCHEDULE guided
#elif defined(YONTEM_ic)
#  define STRATEJI STR_IC
#elif defined(YONTEM_lpt)
#  define STRATEJI STR_LPT
#elif defined(YONTEM_z4_task)
#  define STRATEJI STR_Z4_TASK
#elif defined(YONTEM_z4_ic_ice)
#  define STRATEJI STR_Z4_IC_ICE
#else
#  error "YONTEM tanımsız ya da bilinmiyor; derleme: make bls_paralel YONTEM=<ad>"
#endif

#ifndef YONTEM_ADI
#  error "YONTEM_ADI tanımsız; derleme: make bls_paralel YONTEM=<ad>"
#endif

/* isle_dis her derlemede derlenir; dış strateji seçilmediğinde de geçerli bir değer alır. */
#ifndef DIS_SCHEDULE
#  define DIS_SCHEDULE static
#endif

/* ------------------------------------------------------------------ veri yapıları */
typedef struct {
    int64_t tic;
    int32_t sektor, n;
    const char *gecersiz;   /* NULL: geçerli; değilse neden (paket_oku, zaman denetimi) */
    double *t;      /* BTJD, gün */
    float *f;       /* normalize akı */
} Yildiz;

#define MAX_SURE 16
#define SPEKTRUM_YARIM 250      /* spektrum düzeltme penceresi: ±250 frekans */
#define SPEKTRUM_ADIM 16        /* medyan her 16 frekansta bir hesaplanır */
typedef struct {
    double pmin, pmax;          /* gün */
    double kutu_gun;            /* faz kutusu genişliği (gün) */
    double detrend_gun;         /* kayan medyan penceresi (gün) */
    double onbin_gun;           /* 0: önceden binleme yok */
    double qmax;                /* en büyük süre / periyot oranı */
    int nsure;
    int kutu_sure[MAX_SURE];    /* süreler, kutu sayısı olarak */
} Ayar;

typedef struct {
    int64_t tic;
    int sektor, n, n_kullanilan, n_periyot, n_gecis;
    double periyot, t0, sure_saat, derinlik_ppm, snr, sde, sr;
    double derinlik_tek_ppm, derinlik_cift_ppm, ikincil_ppm;
} Aday;

/* ------------------------------------------------------------------ bellek */
/* Hesap sırasındaki ölümcül hatada mesajı yazıp programı durdurur. Paralel bölgede birden çok
 * thread exit çağırırsa davranış tanımsızdır (C11 7.22.4.4); bu yüzden bölge içinde mesaj
 * critical içinde yazılır ve _Exit ile durulur: ilk giren thread süreci bitirir, diğerleri
 * critical'da bekler. _Exit stdio tamponlarını boşaltmaz; stderr tamponsuz olduğu için mesaj
 * kaybolmaz, yarım kalan çıktı dosyası zaten geçersizdir. Bölge dışında olağan exit kullanılır. */
static _Noreturn void olumcul(const char *mesaj)
{
    if (omp_in_parallel()) {
        #pragma omp critical(olumcul_hata)
        {
            fprintf(stderr, "%s\n", mesaj);
            _Exit(1);
        }
    }
    fprintf(stderr, "%s\n", mesaj);
    exit(1);
}

/* malloc'un denetimli sarmalayıcısı: çarpım taşmasını ve ayırma hatasını yakalar, hatada
 * neyin ayrılamadığını yazıp programı durdurur (bellek yetmezse sonuç üretilemez).
 * Dönüş hiçbir zaman NULL değildir: 0 bayt istendiğinde de 1 bayt ayrılır.
 * Hata yolu olumcul'dan geçtiği için paralel bölgenin içinden de çağrılabilir. */
static void *bellek_ayir(size_t adet, size_t boy, const char *ne)
{
    char mesaj[256];
    if (boy != 0 && adet > SIZE_MAX / boy) {
        snprintf(mesaj, sizeof mesaj, "bellek: %s için boyut taşması (%zu × %zu)", ne, adet, boy);
        olumcul(mesaj);
    }
    void *p = malloc(adet * boy != 0 ? adet * boy : 1);
    if (!p) {
        snprintf(mesaj, sizeof mesaj, "bellek: %s için %zu bayt ayrılamadı", ne, adet * boy);
        olumcul(mesaj);
    }
    return p;
}

/* ------------------------------------------------------------------ paket okuma
 * bls_seri.c'deki paket_oku'nun doğrulamalı sürümü. Paket güvenilmeyen girdi sayılır:
 * başlıktaki yıldız ve nokta sayıları bellek ayırmadan önce dosyanın kalan baytlarıyla
 * karşılaştırılır, her okuma ve ayırma denetlenir. Geçerli bir pakette sonuç bls_seri.c
 * ile aynıdır. Okuma ölçülen bölgenin dışındadır (README §3). */
#define LCB_BASLIK 16u          /* "TESSLCB1" + uint32 yıldız sayısı + uint32 ayrılmış */
#define LCB_YILDIZ_BASLIK 16u   /* int64 TIC + int32 sektör + int32 n */
#define LCB_NOKTA 12u           /* float64 t + float32 f */

/* Zaman dizisinin içerik denetimi. detrend iki işaretçili kayan pencere için sıralı zaman
 * bekler; izgara ve bls_periyot zamanlardan tamsayı indeks türetir. Sonlu olmayan, sırasız
 * ya da aşırı büyük zaman sınır dışı erişime ve tanımsız dönüşüme yol açar (CERT FLP34-C,
 * ARR30-C). Böyle bir yıldız reddedilmez, sıfırlı satır alır (her TIC için satır, README §6).
 * Akının sonlu olmaması geçerlidir: detrend o noktayı atar. Dönüş: NULL ya da neden. */
#define ZAMAN_UST 1e6           /* gün; BTJD değerleri birkaç bin gün mertebesindedir */
static const char *zaman_denetle(const double *t, int32_t n)
{
    for (int32_t i = 0; i < n; i++) {
        if (!isfinite(t[i]) || fabs(t[i]) > ZAMAN_UST) return "sonlu olmayan ya da aşırı büyük zaman";
        if (i > 0 && t[i] < t[i - 1]) return "zamanlar artan sırada değil";
    }
    return NULL;
}

static void paket_birak(Yildiz *y, uint32_t m)
{
    for (uint32_t k = 0; k < m; k++) { free(y[k].t); free(y[k].f); }
    free(y);
}

/* Hata yolunda kaynakları bırakıp durur. y calloc ile ayrıldığı için doldurulmamış
 * elemanların işaretçileri NULL'dur ve free güvenlidir. */
static void paket_hata(FILE *fp, Yildiz *y, uint32_t m)
{
    if (y) paket_birak(y, m);
    fclose(fp);
    exit(1);
}

static Yildiz *paket_oku(const char *yol, int *m_out)
{
    FILE *fp = fopen(yol, "rb");
    if (!fp) { perror(yol); exit(1); }
    /* Dosya boyutu, başlıktaki sayıları denetlemek için gerekir. fseek(SEEK_END) ikili akışta
     * C standardınca güvenceli değildir (CERT FIO19-C) ama POSIX'te düzenli dosyada çalışır;
     * sonuç olarak boru ya da /dev/stdin girdisi reddedilir (bls_seri.c kabul ediyordu). */
    long boy = -1;
    if (fseek(fp, 0, SEEK_END) == 0) boy = ftell(fp);
    if (boy < 0 || fseek(fp, 0, SEEK_SET) != 0) { perror(yol); paket_hata(fp, NULL, 0); }
    uint64_t kalan = (uint64_t)boy;

    char sihir[8]; uint32_t m, rez;
    if (kalan < LCB_BASLIK) {
        fprintf(stderr, "%s: dosya %llu bayt, paket başlığından (%" PRIu32 " bayt) kısa\n", yol,
                (unsigned long long)kalan, (uint32_t)LCB_BASLIK);
        paket_hata(fp, NULL, 0);
    }
    if (fread(sihir, 1, 8, fp) != 8 || memcmp(sihir, "TESSLCB1", 8) != 0) {
        fprintf(stderr, "%s: TESSLCB1 paketi değil\n", yol); paket_hata(fp, NULL, 0);
    }
    if (fread(&m, 4, 1, fp) != 1 || fread(&rez, 4, 1, fp) != 1) {
        fprintf(stderr, "%s: başlık okunamadı\n", yol); paket_hata(fp, NULL, 0);
    }
    kalan -= LCB_BASLIK;
    if (m > (uint32_t)INT_MAX || (uint64_t)m * LCB_YILDIZ_BASLIK > kalan) {
        fprintf(stderr, "%s: yıldız sayısı %" PRIu32 " dosya boyutuyla uyumsuz\n", yol, m);
        paket_hata(fp, NULL, 0);
    }
    Yildiz *y = calloc(m ? m : 1, sizeof *y);
    if (!y) { fprintf(stderr, "%s: %" PRIu32 " yıldız için bellek ayrılamadı\n", yol, m); paket_hata(fp, NULL, 0); }

    for (uint32_t k = 0; k < m; k++) {
        if (kalan < LCB_YILDIZ_BASLIK || fread(&y[k].tic, 8, 1, fp) != 1 ||
            fread(&y[k].sektor, 4, 1, fp) != 1 || fread(&y[k].n, 4, 1, fp) != 1) {
            fprintf(stderr, "%s: yıldız %" PRIu32 " başlığı okunamadı\n", yol, k); paket_hata(fp, y, m);
        }
        kalan -= LCB_YILDIZ_BASLIK;
        const int32_t n = y[k].n;
        if (n <= 0 || (uint64_t)n * LCB_NOKTA > kalan) {
            fprintf(stderr, "%s: yıldız %" PRIu32 " (TIC %lld): nokta sayısı %d geçersiz ya da dosyadan uzun\n",
                    yol, k, (long long)y[k].tic, n);
            paket_hata(fp, y, m);
        }
        y[k].t = malloc((size_t)n * sizeof(double));
        y[k].f = malloc((size_t)n * sizeof(float));
        if (!y[k].t || !y[k].f) {
            fprintf(stderr, "%s: yıldız %" PRIu32 " için bellek ayrılamadı\n", yol, k); paket_hata(fp, y, m);
        }
        if (fread(y[k].t, sizeof(double), (size_t)n, fp) != (size_t)n ||
            fread(y[k].f, sizeof(float), (size_t)n, fp) != (size_t)n) {
            fprintf(stderr, "%s: yıldız %" PRIu32 " verisi eksik\n", yol, k); paket_hata(fp, y, m);
        }
        kalan -= (uint64_t)n * LCB_NOKTA;
        y[k].gecersiz = zaman_denetle(y[k].t, n);
    }
    if (kalan > 0)
        fprintf(stderr, "uyarı: %s: son yıldızdan sonra %llu bayt fazla\n", yol, (unsigned long long)kalan);
    fclose(fp);
    *m_out = (int)m;
    return y;
}

/* ------------------------------------------------------------------ detrend */
static float secim(float *a, int n, int k)   /* quickselect: a[] karışır, k. küçük eleman */
{
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        float p = a[(lo + hi) / 2];
        int i = lo, j = hi;
        while (i <= j) {
            while (a[i] < p) i++;
            while (a[j] > p) j--;
            if (i <= j) { float s = a[i]; a[i] = a[j]; a[j] = s; i++; j--; }
        }
        if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k];
    }
    return a[k];
}

static double secim_d(double *a, int n, int k)   /* secim()'in double sürümü */
{
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        double p = a[(lo + hi) / 2];
        int i = lo, j = hi;
        while (i <= j) {
            while (a[i] < p) i++;
            while (a[j] > p) j--;
            if (i <= j) { double s = a[i]; a[i] = a[j]; a[j] = s; i++; j--; }
        }
        if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k];
    }
    return a[k];
}

/* Kayan medyanla normalize eder, parlamaları atar, ortalamayı sıfırlar.
 * Çıktı: tt[], x[] (en çok n eleman), dönüş: kalan nokta sayısı. */
static int detrend(const Yildiz *y, double W, double *tt, float *x)
{
    int n = y->n, lo = 0, hi = 0, m = 0;
    float *tampon = bellek_ayir((size_t)n, sizeof(float), "detrend tamponu");
    /* TODO(OpenMP) [İ4]: her noktanın medyanı bağımsızdır. Sıkıştırma (m++) ve iki işaretçi
     * (lo, hi) döngüyü sıralı yapar: önce x[i]'yi paralel hesaplayıp sonra sıkıştırın. */
    for (int i = 0; i < n; i++) {
        while (y->t[lo] < y->t[i] - 0.5 * W) lo++;
        while (hi < n && y->t[hi] <= y->t[i] + 0.5 * W) hi++;
        int w = hi - lo;
        memcpy(tampon, y->f + lo, (size_t)w * sizeof(float));
        float med = secim(tampon, w, w / 2);
        float v = y->f[i] / med - 1.0f;
        if (isfinite(v)) { tt[m] = y->t[i]; x[m] = v; m++; }
    }
    /* Yukarı yönlü aykırı değerler (parlama): 4 × 1,4826 × MAD üstü atılır. */
    for (int i = 0; i < m; i++) tampon[i] = fabsf(x[i]);
    float sig = 1.4826f * secim(tampon, m, m / 2);
    int k = 0;
    double toplam = 0.0;
    for (int i = 0; i < m; i++)
        if (x[i] < 4.0f * sig) { tt[k] = tt[i]; x[k] = x[i]; toplam += x[i]; k++; }
    float ort = (float)(toplam / k);
    for (int i = 0; i < k; i++) x[i] -= ort;
    free(tampon);
    return k;
}

/* Ardışık noktaları genişliği b gün olan zaman kutularında ortalar (yerinde). */
static int onbin(double *tt, float *x, int m, double b)
{
    int k = 0, i = 0;
    while (i < m) {
        double bas = tt[i], st = 0.0, sx = 0.0;
        int c = 0;
        while (i < m && tt[i] < bas + b) { st += tt[i]; sx += x[i]; c++; i++; }
        tt[k] = st / c; x[k] = (float)(sx / c); k++;
    }
    return k;
}

/* ------------------------------------------------------------------ BLS çekirdeği */
typedef struct { double *S, *C; } Tampon;    /* katlanmış kutular + önek toplamları */

/* Frekans ızgarası: f_k = fmin * (1 + eps)^k, eps = kutu / (2 T). Faz kayması tüm taban
 * boyunca yarım kutuyu geçmez. Her f_k doğrudan k'dan hesaplanır (bağımlılık yok). */
static double izgara_boyu(const Ayar *a, double taban, double *fmin, double *lnadim)
{
    double pmax = a->pmax < 0.5 * taban ? a->pmax : 0.5 * taban;
    *fmin = 1.0 / pmax;
    *lnadim = log1p(0.5 * a->kutu_gun / taban);
    return floor(log((1.0 / a->pmin) / *fmin) / *lnadim) + 1;
}

/* bls_seri.c'deki izgara ile aynı değer; periyot sayısı önce double olarak hesaplanır ki
 * egri_yeterli tamsayıya dönüşümden önce aralığı denetleyebilsin (ön koşul). */
static int izgara(const Ayar *a, double taban, double *fmin, double *lnadim)
{
    return (int)izgara_boyu(a, taban, fmin, lnadim);
}

/* Tek periyot için BLS: en iyi güç (s^2 / (r (N - r))), başlangıç kutusu ve süre indeksi. */
static double bls_periyot(const double *tt, const float *x, int m, double P, const Ayar *a,
                          Tampon *tb, int *j_en, int *d_en, double *s_en, double *r_en)
{
    const double f = 1.0 / P, nbf = P / a->kutu_gun, t_ref = tt[0];
    const int nb = (int)ceil(nbf);
    const int kmax = a->kutu_sure[a->nsure - 1];
    double *S = tb->S, *C = tb->C;
    memset(S, 0, (size_t)(nb + kmax + 1) * sizeof(double));
    memset(C, 0, (size_t)(nb + kmax + 1) * sizeof(double));

    /* Katlama: her nokta bir faz kutusuna eklenir.
     * TODO(OpenMP) [simd]: faz/kutu indeksini ayrı bir döngüde #pragma omp simd ile hesaplayın;
     * saçılımlı toplama (S[b] += ...) ayrı döngüde kalsın. */
    for (int i = 0; i < m; i++) {
        double u = (tt[i] - t_ref) * f;
        u -= floor(u);
        int b = (int)(u * nbf);
        if (b >= nb) b = nb - 1;
        S[b + 1] += x[i];
        C[b + 1] += 1.0;
    }
    /* Halka sarması için ilk kmax kutuyu sona kopyala, sonra önek toplamı al. */
    for (int b = 0; b < kmax; b++) { S[nb + 1 + b] = S[1 + b]; C[nb + 1 + b] = C[1 + b]; }
    for (int b = 1; b <= nb + kmax; b++) { S[b] += S[b - 1]; C[b] += C[b - 1]; }

    const double N = (double)m;
    double en = 0.0;
    *j_en = -1;
    for (int d = 0; d < a->nsure; d++) {
        int k = a->kutu_sure[d];
        if (k > a->qmax * nb) break;
        /* TODO(OpenMP) [simd]: bu iç döngü dallanmasız yazılırsa vektörleşir (max indirgemesi). */
        for (int j = 0; j < nb; j++) {
            double s = S[j + k] - S[j], r = C[j + k] - C[j];
            if (s < 0.0 && r >= 3.0 && r < N) {
                double q = r * (N - r);              /* bölme yalnız iyileşmede */
                if (s * s > en * q) { en = s * s / q; *j_en = j; *d_en = d; *s_en = s; *r_en = r; }
            }
        }
    }
    return en;
}

/* Bulunan en iyi (P, t0, süre) için aday özelliklerini hesaplar.
 * bls_seri.c'den tek farkı: ayırma hatası exit yerine olumcul ile durur, çünkü bu fonksiyon
 * paralel stratejilerde bölgenin içinden çağrılır. Hesap aynıdır. */
static void ozellikler(const double *tt, const float *x, int m, Aday *c)
{
    const double P = c->periyot, yarim = 0.5 * c->sure_saat / 24.0;
    double sic = 0, sdis = 0, sdis2 = 0, stek = 0, scift = 0, s2 = 0;
    int nic = 0, ndis = 0, ntek = 0, ncift = 0, n2 = 0;
    int nep = (int)((tt[m - 1] - c->t0) / P) + 3;
    char *gor = calloc((size_t)nep + 2, 1);
    if (!gor) {
        char mesaj[96];
        snprintf(mesaj, sizeof mesaj, "bellek: geçiş sayacı ayrılamadı (TIC %lld)", (long long)c->tic);
        olumcul(mesaj);
    }
    for (int i = 0; i < m; i++) {
        double dt = tt[i] - c->t0 + 0.5 * P;
        double ep = floor(dt / P);
        double ph = dt - ep * P - 0.5 * P;              /* geçiş merkezine uzaklık */
        if (fabs(ph) < yarim) {
            sic += x[i]; nic++;
            int e = (int)ep + 1;
            if (e >= 0 && e < nep + 2) gor[e] = 1;
            if (((long)ep) & 1) { stek += x[i]; ntek++; } else { scift += x[i]; ncift++; }
        } else {
            sdis += x[i]; sdis2 += (double)x[i] * x[i]; ndis++;
            if (fabs(fabs(ph) - 0.5 * P) < yarim) { s2 += x[i]; n2++; }
        }
    }
    double odis = ndis ? sdis / ndis : 0.0;
    double sig = ndis > 1 ? sqrt(fmax(sdis2 / ndis - odis * odis, 0.0)) : 1.0;
    double derin = nic ? odis - sic / nic : 0.0;
    c->derinlik_ppm = 1e6 * derin;
    c->snr = (nic && sig > 0) ? derin / sig * sqrt((double)nic) : 0.0;
    c->derinlik_tek_ppm = ntek ? 1e6 * (odis - stek / ntek) : NAN;
    c->derinlik_cift_ppm = ncift ? 1e6 * (odis - scift / ncift) : NAN;
    c->ikincil_ppm = n2 ? 1e6 * (odis - s2 / n2) : NAN;
    c->n_gecis = 0;
    for (int e = 0; e < nep + 2; e++) c->n_gecis += gor[e];
    free(gor);
}

/* ------------------------------------------------------------------ yıldız parçaları
 * bls_seri.c'deki yildiz_ara bu bölümde parçalara ayrılmıştır. İfadeler ve işlem sırası
 * aynen korunur; böylece seri ve paralel yıldız sürümleri aynı parçaları paylaşır ve
 * spektrum seri sürümle bit düzeyinde aynı kalır (README §6). */

/* Bir yıldızın periyot ızgarası ve spektrumu. */
typedef struct {
    int nf;                 /* periyot sayısı */
    double fmin, lnadim;    /* frekans ızgarası: f_k = fmin * exp(k * lnadim) */
    int kmax, nbmax;        /* Tampon boyutu: nbmax + kmax + 2 */
    double *sr;             /* SR(P_k) */
    double *srd;            /* düzeltilmiş spektrum SR'(P_k) */
} Spektrum;

/* Adayı sıfırlar ve kimlik alanlarını doldurur. Yalnız bu alanları dolu aday (n_periyot = 0)
 * "sıfırlı satır"dır: geçersiz ya da BLS için yetersiz yıldız. */
static void aday_kimlik(const Yildiz *y, int m, Aday *c)
{
    memset(c, 0, sizeof *c);
    c->tic = y->tic; c->sektor = y->sektor; c->n = y->n; c->n_kullanilan = m;
}

/* Detrend ve isteğe bağlı önceden binleme; adayın kimlik alanlarını doldurur.
 * tt ve x en az y->n elemanlıdır. Dönüş: kullanılan nokta sayısı. */
static int yildiz_hazirla(const Yildiz *y, const Ayar *a, double *tt, float *x, Aday *c)
{
    int m = detrend(y, a->detrend_gun, tt, x);
    if (a->onbin_gun > 0) m = onbin(tt, x, m, a->onbin_gun);
    aday_kimlik(y, m, c);
    return m;
}

/* BLS için eğrinin yeterli olup olmadığı. Seri kod yetersiz eğride tanımsız davranır:
 * m = 0'da tt[m - 1] sınır dışıdır; m = 1'de taban 0 olur ve izgara sonsuz/NaN üretir;
 * nf ≤ 0 olduğunda (min(pmax, taban/2) < pmin) boş spektrumda srd[0] okunur; aşırı seçenek
 * değerlerinde nf ya da tampon boyu int'e sığmaz. Periyot sayısı ve tampon boyu bu yüzden
 * tamsayıya çevrilmeden önce double olarak denetlenir. Yetersiz yıldız için çağıran sıfırlı
 * bir aday satırı bırakır (her TIC için satır, README §6 madde 4); uyarı ölçümden sonra
 * main'de yazılır ki G/Ç ölçülen süreye girmesin (README §3). */
static int egri_yeterli(const double *tt, int m, const Ayar *a)
{
    if (m < 2) return 0;
    double fmin, lnadim;
    double nf = izgara_boyu(a, tt[m - 1] - tt[0], &fmin, &lnadim);
    if (!(nf >= 1 && nf <= INT_MAX)) return 0;                  /* NaN da reddedilir */
    double tampon = ceil(1.0 / fmin / a->kutu_gun) + 1 + a->kutu_sure[a->nsure - 1] + 2;
    return tampon <= INT_MAX;
}

/* Periyot ızgarasını kurar ve spektrum dizilerini ayırır. Ön koşul: egri_yeterli. */
static void spektrum_hazirla(Spektrum *sp, const double *tt, int m, const Ayar *a)
{
    double taban = tt[m - 1] - tt[0];
    sp->nf = izgara(a, taban, &sp->fmin, &sp->lnadim);
    sp->kmax = a->kutu_sure[a->nsure - 1];
    sp->nbmax = (int)ceil(1.0 / sp->fmin / a->kutu_gun) + 1;
    sp->sr = bellek_ayir((size_t)sp->nf, sizeof(double), "spektrum sr");
    sp->srd = bellek_ayir((size_t)sp->nf, sizeof(double), "spektrum srd");
}

static void spektrum_birak(Spektrum *sp)
{
    free(sp->sr); free(sp->srd);
}

/* Spektrum düzeltme: SR(P) uzun periyotlara doğru yükselir (daha çok faz denemesi, daha az
 * geçiş). Her SPEKTRUM_ADIM frekansta bir, ±SPEKTRUM_YARIM komşunun medyanı alınır; aradaki
 * değerler doğrusal ara değerlenir ve SR'den çıkarılır. argmax ve SDE düzeltilmiş spektrumdan.
 * TODO(OpenMP) [iç paralellik]: q döngüsü bağımsızdır; tampon thread'e özel olmalı. */
static void spektrum_duzelt(Spektrum *sp)
{
    const int nf = sp->nf;
    const double *sr = sp->sr;
    double *srd = sp->srd;
    int na = (nf - 1) / SPEKTRUM_ADIM + 1;
    double *med = bellek_ayir((size_t)na, sizeof(double), "spektrum medyanları");
    {
        double *tp = bellek_ayir(2 * SPEKTRUM_YARIM + 1, sizeof(double), "medyan tamponu");
        for (int q = 0; q < na; q++) {
            int k = q * SPEKTRUM_ADIM;
            int lo = k - SPEKTRUM_YARIM < 0 ? 0 : k - SPEKTRUM_YARIM;
            int hi = k + SPEKTRUM_YARIM >= nf ? nf - 1 : k + SPEKTRUM_YARIM;
            memcpy(tp, sr + lo, (size_t)(hi - lo + 1) * sizeof(double));
            med[q] = secim_d(tp, hi - lo + 1, (hi - lo + 1) / 2);
        }
        free(tp);
    }
    for (int k = 0; k < nf; k++) {
        int q = k / SPEKTRUM_ADIM;
        double w = (double)(k - q * SPEKTRUM_ADIM) / SPEKTRUM_ADIM;
        srd[k] = sr[k] - (q + 1 < na ? (1.0 - w) * med[q] + w * med[q + 1] : med[q]);
    }
    free(med);
}

/* En iyi periyot = argmax SR' (eşitlikte küçük k kazanır) ve SDE için toplamlar.
 * TODO(OpenMP) [reduction]: toplamlar reduction(+:...), argmax için kullanıcı tanımlı
 * reduction (declare reduction) ya da thread-yerel en iyi + birleştirme. */
static void en_iyi_bul(const double *srd, int nf, int *k_en_cikis, double *top_cikis,
                       double *top2_cikis)
{
    int k_en = 0;
    double top = 0.0, top2 = 0.0;
    for (int k = 0; k < nf; k++) {
        top += srd[k]; top2 += srd[k] * srd[k];
        if (srd[k] > srd[k_en]) k_en = k;
    }
    *k_en_cikis = k_en; *top_cikis = top; *top2_cikis = top2;
}

/* SDE, en iyi periyotta son BLS çağrısı ve aday özellikleri. */
static void yildiz_bitir(const double *tt, const float *x, int m, const Ayar *a, Tampon *tb,
                         const Spektrum *sp, int k_en, double top, double top2, Aday *c)
{
    const int nf = sp->nf;
    double ort = top / nf, std = sqrt(fmax(top2 / nf - ort * ort, 1e-30));

    double P = 1.0 / (sp->fmin * exp(k_en * sp->lnadim));
    int j, d; double s, r;
    bls_periyot(tt, x, m, P, a, tb, &j, &d, &s, &r);
    if (j < 0) { j = 0; d = 0; }                     /* geçerli kutu yok (çok kısa eğri) */
    int kk = a->kutu_sure[d];
    c->periyot = P;
    c->sure_saat = kk * a->kutu_gun * 24.0;
    c->t0 = tt[0] + (j + 0.5 * kk) * a->kutu_gun;
    c->sr = sp->sr[k_en];
    c->sde = (sp->srd[k_en] - ort) / std;
    c->n_periyot = nf;
    ozellikler(tt, x, m, c);
}

/* Spektrumun sonu: döküm yeri verildiyse (--spektrum) diziler oraya devredilir ve hesap
 * bittikten sonra spektrum_yaz ile yazılır; verilmediyse serbest bırakılır. Bütün yıldız
 * fonksiyonları (seri ve paralel) bu sözleşmeye uyar. */
static void spektrum_teslim(Spektrum *sp, Spektrum *dokum_yeri)
{
    if (dokum_yeri) *dokum_yeri = *sp;
    else spektrum_birak(sp);
}

/* ------------------------------------------------------------------ yıldız (seri yol)
 * bls_seri.c'deki yildiz_ara ile aynı hesap; yukarıdaki parçalarla yazılmıştır.
 * dokum_yeri NULL değilse spektrum oraya devredilir (spektrum_teslim). */
static void yildiz_ara_seri(const Yildiz *y, const Ayar *a, Aday *c, Spektrum *dokum_yeri)
{
    if (y->gecersiz) { aday_kimlik(y, 0, c); return; }      /* zaman denetimi (paket_oku) */
    double *tt = bellek_ayir((size_t)y->n, sizeof(double), "detrend zamanları");
    float *x = bellek_ayir((size_t)y->n, sizeof(float), "detrend akıları");
    int m = yildiz_hazirla(y, a, tt, x, c);
    if (!egri_yeterli(tt, m, a)) { free(tt); free(x); return; }

    Spektrum sp;
    spektrum_hazirla(&sp, tt, m, a);

    /* TODO(OpenMP) [iç paralellik]: periyot döngüsünü paralelleştirin. Tampon her thread'e
     * özel olmalı (paralel bölgenin içinde ayırın). sr[k] her k için bağımsızdır. */
    const size_t tb_boy = (size_t)sp.nbmax + (size_t)sp.kmax + 2;
    Tampon tb = { bellek_ayir(tb_boy, sizeof(double), "BLS tamponu S"),
                  bellek_ayir(tb_boy, sizeof(double), "BLS tamponu C") };
    for (int k = 0; k < sp.nf; k++) {
        double P = 1.0 / (sp.fmin * exp(k * sp.lnadim));
        int j, d; double s, r;
        sp.sr[k] = sqrt(bls_periyot(tt, x, m, P, a, &tb, &j, &d, &s, &r));
    }

    spektrum_duzelt(&sp);
    int k_en; double top, top2;
    en_iyi_bul(sp.srd, sp.nf, &k_en, &top, &top2);
    yildiz_bitir(tt, x, m, a, &tb, &sp, k_en, top, top2, c);

    free(tb.S); free(tb.C); spektrum_teslim(&sp, dokum_yeri); free(tt); free(x);
}

/* ------------------------------------------------------------------ tüm paket */
typedef struct {
    const Yildiz *y; int m; const Ayar *a; Aday *c;
    Spektrum *dokum;    /* --spektrum verildiyse yıldız başına bir eleman, yoksa NULL */
} Is;

/* k. yıldızın döküm yeri (döküm kapalıysa NULL). */
static Spektrum *dokum_yeri(const Is *is, int k)
{
    return is->dokum ? &is->dokum[k] : NULL;
}

/* Stratejiler: her biri paketin tamamını işler. İçi henüz yazılmamış olanlar seri yolu
 * çağırır; ilgili adımlarda doldurulur. Her strateji ayrı fonksiyondadır ki ekip üyeleri
 * aynı satırlarda çakışmadan çalışabilsin. */

/* Seri yol: bls_seri.c ile aynı hesap; doğruluk ve spektrum dökümü için referans. */
static void isle_seri(Is *is)
{
    for (int k = 0; k < is->m; k++)
        yildiz_ara_seri(&is->y[k], is->a, &is->c[k], dokum_yeri(is, k));
}

/* Z1: dış döngü. Schedule YONTEM'den gelir (DIS_SCHEDULE: dis_statik, dis_dinamik, dis_guided).
 * TODO(OpenMP) [dış paralellik]: yıldız döngüsü. Yıldızların nokta sayısı 1.000 ile 55.000
 * arasında değişir ve maliyet ~ n × periyot sayısıdır: hangi schedule? */
static void isle_dis(Is *is)
{
    isle_seri(is);
}

/* Z2 + Z3: iç döngü (yıldızlar sırayla, her yıldızın periyot döngüsü paralel).
 * TODO(OpenMP) [iç paralellik]: yildiz_ara_ic yazılıp burada çağrılacak. */
static void isle_ic(Is *is)
{
    isle_seri(is);
}

/* İ2: LPT sıralaması (yıldızlar tahmini maliyete göre azalan sırada, dynamic,1).
 * TODO(OpenMP) [İ2]. */
static void isle_lpt(Is *is)
{
    isle_seri(is);
}

/* Z4 aday B: yıldız başına task, periyot blokları için taskloop.
 * TODO(OpenMP) [Z4]. */
static void isle_z4_task(Is *is)
{
    isle_seri(is);
}

/* Z4 aday A: iç içe parallel for (dış yıldızlar, iç periyotlar).
 * TODO(OpenMP) [Z4]. */
static void isle_z4_ic_ice(Is *is)
{
    isle_seri(is);
}

/* bench_olc'nin ölçtüğü fonksiyon. STRATEJI derleme anında sabittir; derleyici seçilmeyen
 * dalları atar, ama bütün strateji fonksiyonları her derlemede derlenip denetlenir. */
static void hepsini_isle(void *arg)
{
    Is *is = arg;
    switch (STRATEJI) {
    case STR_SERI:      isle_seri(is);      break;
    case STR_DIS:       isle_dis(is);       break;
    case STR_IC:        isle_ic(is);        break;
    case STR_LPT:       isle_lpt(is);       break;
    case STR_Z4_TASK:   isle_z4_task(is);   break;
    case STR_Z4_IC_ICE: isle_z4_ic_ice(is); break;
    }
}

/* ------------------------------------------------------------------ çıktı ve karşılaştırma */
static void csv_yaz(const char *yol, const Aday *c, int m)
{
    FILE *fp = fopen(yol, "w");
    if (!fp) { perror(yol); exit(1); }
    fprintf(fp, "tic,sektor,n,n_kullanilan,n_periyot,periyot_g,t0_btjd,sure_saat,derinlik_ppm,snr,sde,sr,"
                "n_gecis,derinlik_tek_ppm,derinlik_cift_ppm,ikincil_ppm\n");
    for (int k = 0; k < m; k++)
        fprintf(fp, "%lld,%d,%d,%d,%d,%.7f,%.5f,%.2f,%.1f,%.2f,%.4f,%.9g,%d,%.1f,%.1f,%.1f\n",
                (long long)c[k].tic, c[k].sektor, c[k].n, c[k].n_kullanilan, c[k].n_periyot,
                c[k].periyot, c[k].t0, c[k].sure_saat, c[k].derinlik_ppm, c[k].snr, c[k].sde, c[k].sr,
                c[k].n_gecis, c[k].derinlik_tek_ppm, c[k].derinlik_cift_ppm, c[k].ikincil_ppm);
    fclose(fp);
}

/* Spektrum dökümü (tanı amaçlı, ölçüm dışı): her satır "tic k sr srd". Kayan noktalar %a
 * (onaltılık) biçimindedir; ondalık yuvarlama olmadığı için iki dökümün metin olarak aynı
 * olması bit düzeyinde aynı spektrum demektir (README §6). Yetersiz eğrili yıldızın satırı
 * yoktur (nf = 0). */
static void spektrum_yaz(const char *yol, const Aday *c, const Spektrum *dokum, int m)
{
    FILE *fp = fopen(yol, "w");
    if (!fp) { perror(yol); exit(1); }
    fprintf(fp, "# tic k sr srd\n");
    for (int i = 0; i < m; i++)
        for (int k = 0; k < dokum[i].nf; k++)
            fprintf(fp, "%lld %d %a %a\n", (long long)c[i].tic, k, dokum[i].sr[k], dokum[i].srd[k]);
    if (fclose(fp) != 0) { perror(yol); exit(1); }
}

/* Referans CSV ile karşılaştırma. Aynı yıldız için: periyot göreli farkı < 1e-6 ya da
 * (yakın eşitlik durumunda) SR göreli farkı < 1e-6; SDE mutlak farkı < 1e-3 (README §6;
 * bls_seri.c yorumundaki 1e-9 yazım hatasıdır, kod 1e-6 kullanır). İki tarafta da sıfırlı
 * satır (n_periyot = 0) olan yıldız uyumlu sayılır; aksi hâlde 0/0 karşılaştırması hep
 * yanlış çıkar ve ölçüm dogru = 0 olurdu. */
static int ref_karsilastir(const char *yol, const Aday *c, int m)
{
    FILE *fp = fopen(yol, "r");
    if (!fp) { perror(yol); return 0; }
    char satir[1024];
    if (!fgets(satir, sizeof satir, fp)) { fclose(fp); return 0; }
    int k = 0, hata = 0;
    while (fgets(satir, sizeof satir, fp) && k < m) {
        long long tic; int sek, n, nk, np; double P, t0, D, dp, snr, sde, sr;
        if (sscanf(satir, "%lld,%d,%d,%d,%d,%lf,%lf,%lf,%lf,%lf,%lf,%lf", &tic, &sek, &n, &nk, &np,
                   &P, &t0, &D, &dp, &snr, &sde, &sr) != 12) continue;
        const Aday *a = &c[k++];
        int ok = (tic == a->tic) && np == 0 && a->n_periyot == 0;
        ok = ok || ((tic == a->tic) &&
                    (fabs(P - a->periyot) / P < 1e-6 || fabs(sr - a->sr) / sr < 1e-6) &&
                    fabs(sde - a->sde) < 1e-3);
        if (!ok) {
            if (hata < 5) fprintf(stderr, "uyumsuz: TIC %lld ref P=%.6f SDE=%.3f, bu P=%.6f SDE=%.3f\n",
                                  tic, P, sde, a->periyot, a->sde);
            hata++;
        }
    }
    fclose(fp);
    if (k != m) { fprintf(stderr, "referansta %d satır, bu koşuda %d yıldız\n", k, m); return 0; }
    fprintf(stderr, "referansla karşılaştırma: %d/%d yıldız uyumlu\n", m - hata, m);
    return hata == 0;
}

/* ------------------------------------------------------------------ main */
/* Test kancası: -DBLS_TEST ile derlenen test programı bu dosyayı #include eder ve kendi main'ini
 * verir; böylece gerçek fonksiyonlar (en_iyi_bul, olumcul, ...) doğrudan sınanır. Normal derlemede
 * BLS_TEST tanımsızdır ve bu bölüm aynen derlenir. */
#ifndef BLS_TEST
static void kullanim(const char *p)
{
    fprintf(stderr,
        "Kullanım: %s -i paket.lcb -o adaylar.csv [seçenekler]\n"
        "  --pmin G        en kısa periyot, gün (0.5)\n"
        "  --pmax G        en uzun periyot, gün (13; en çok taban/2)\n"
        "  --kutu DK       faz kutusu genişliği, dakika (15)\n"
        "  --detrend G     kayan medyan penceresi, gün (0.75)\n"
        "  --onbin DK      önceden binleme genişliği, dakika (0 = kapalı)\n"
        "  --olc           bench.h ile ölç (1 ısınma + 5 tekrar), BENCH_CSV'ye kaydet\n"
        "  --ref DOSYA     sonucu referans CSV ile karşılaştır (dogru sütunu)\n"
        "  --spektrum DOSYA  SR ve düzeltilmiş SR spektrumunu %%a biçiminde yaz (tanı; --olc ile verilemez)\n", p);
    exit(1);
}

int main(int argc, char **argv)
{
    const char *giris = NULL, *cikis = NULL, *ref = NULL, *spektrum = NULL;
    int olc = 0;
    Ayar a = { .pmin = 0.5, .pmax = 13.0, .kutu_gun = 15.0 / 1440, .detrend_gun = 0.75,
               .onbin_gun = 0.0, .qmax = 0.15 };
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-i") && i + 1 < argc) giris = argv[++i];
        else if (!strcmp(argv[i], "-o") && i + 1 < argc) cikis = argv[++i];
        else if (!strcmp(argv[i], "--ref") && i + 1 < argc) ref = argv[++i];
        else if (!strcmp(argv[i], "--pmin") && i + 1 < argc) a.pmin = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pmax") && i + 1 < argc) a.pmax = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kutu") && i + 1 < argc) a.kutu_gun = atof(argv[++i]) / 1440;
        else if (!strcmp(argv[i], "--detrend") && i + 1 < argc) a.detrend_gun = atof(argv[++i]);
        else if (!strcmp(argv[i], "--onbin") && i + 1 < argc) a.onbin_gun = atof(argv[++i]) / 1440;
        else if (!strcmp(argv[i], "--olc")) olc = 1;
        else if (!strcmp(argv[i], "--spektrum") && i + 1 < argc) spektrum = argv[++i];
        else kullanim(argv[0]);
    }
    if (!giris || !cikis) kullanim(argv[0]);
    /* Döküm diziler sakladığı için ölçümle birlikte kullanılmaz (ölçülen koşullar değişmesin). */
    if (spektrum && olc) {
        fprintf(stderr, "--spektrum ile --olc birlikte verilemez\n");
        exit(1);
    }
    /* Seçenek değerleri atof ile okunur (bls_seri.c ile aynı); anlamsız değerler burada
     * reddedilir, aksi hâlde ızgara ve tampon boyutları tanımsız olur. !(x > y) NaN'ı da yakalar.
     * Alt sınırlar: kutu genişliği süre ızgarasının lround dönüşümünü sınırlar; onbin genişliği
     * BTJD mertebesindeki zamana eklendiğinde kaybolmamalıdır (aksi hâlde onbin ilerlemez). */
    const double KUTU_ALT_GUN = 0.1 / 1440, ONBIN_ALT_GUN = 1.0 / 1440;   /* 0,1 dk ve 1 dk */
    if (!(a.pmin > 0) || !(a.pmax > a.pmin) || !(a.kutu_gun >= KUTU_ALT_GUN) ||
        !(a.detrend_gun > 0) || !(a.onbin_gun == 0 || a.onbin_gun >= ONBIN_ALT_GUN)) {
        fprintf(stderr, "geçersiz seçenek değeri: pmin > 0, pmax > pmin, kutu >= 0.1 dk, detrend > 0, "
                        "onbin = 0 ya da >= 1 dk olmalı\n");
        exit(1);
    }

    /* Süre ızgarası: 1, 1,5, 2, 3, 4,5, 6 saat (kutu sayısına yuvarlanır, artan sırada). */
    const double saat[] = { 1.0, 1.5, 2.0, 3.0, 4.5, 6.0 };
    a.nsure = 0;
    for (int d = 0; d < 6; d++) {
        int k = (int)lround(saat[d] / 24.0 / a.kutu_gun);
        if (k < 1) k = 1;
        if (a.nsure == 0 || k > a.kutu_sure[a.nsure - 1]) a.kutu_sure[a.nsure++] = k;
    }

    int m;
    Yildiz *y = paket_oku(giris, &m);
    long long npt = 0;
    for (int k = 0; k < m; k++) npt += y[k].n;
    fprintf(stderr, "%s: %d yıldız, %lld nokta, p = %d\n", giris, m, npt, omp_get_max_threads());

    Aday *c = calloc(m ? (size_t)m : 1, sizeof *c);
    if (!c) { fprintf(stderr, "bellek: %d aday için yer ayrılamadı\n", m); exit(1); }
    Spektrum *dokum = NULL;
    if (spektrum) {
        dokum = calloc(m ? (size_t)m : 1, sizeof *dokum);     /* nf = 0: yetersiz eğri */
        if (!dokum) { fprintf(stderr, "bellek: spektrum dökümü için yer ayrılamadı\n"); exit(1); }
    }
    Is is = { y, m, &a, c, dokum };
    double sure;
    if (olc) {
        sure = bench_olc(hepsini_isle, &is);
    } else {
        double t0 = omp_get_wtime();
        hepsini_isle(&is);
        sure = omp_get_wtime() - t0;
    }
    csv_yaz(cikis, c, m);
    if (dokum) {
        spektrum_yaz(spektrum, c, dokum, m);
        for (int k = 0; k < m; k++) spektrum_birak(&dokum[k]);
        free(dokum);
    }
    /* Sıfırlı satır uyarıları ölçümden sonra (README §3: G/Ç ölçülen süreye girmez). */
    for (int k = 0; k < m; k++)
        if (c[k].n_periyot == 0)
            fprintf(stderr, "uyarı: TIC %lld: %s; sıfırlı satır yazıldı\n", (long long)c[k].tic,
                    y[k].gecersiz ? y[k].gecersiz : "detrend sonrası BLS için yetersiz nokta");
    int dogru = ref ? ref_karsilastir(ref, c, m) : 1;
    fprintf(stderr, "süre: %.3f s  (%.2f yıldız/s)\n", sure, m / sure);

    if (olc) {
        const char *ad = strrchr(giris, '/');
        ad = ad ? ad + 1 : giris;
        bench_kaydet("kolektif_otegezegen", YONTEM_ADI, ad, sure, "yildiz/s", m / sure, dogru);
    }
    paket_birak(y, (uint32_t)m);
    free(c);
    return dogru ? 0 : 2;
}
#endif /* BLS_TEST */
