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
 * Paralel stratejiler ayrı isle_* fonksiyonlarındadır; seçim derleme anında yapılır
 * (aşağıdaki "strateji seçimi" bölümü).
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
enum { STR_SERI, STR_DIS, STR_IC, STR_IC_DETREND, STR_LPT, STR_Z4_TASK };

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
#elif defined(YONTEM_ic_detrend)
#  define STRATEJI STR_IC_DETREND
#elif defined(YONTEM_lpt)
#  define STRATEJI STR_LPT
#elif defined(YONTEM_lpt_tarama)
#  define STRATEJI STR_LPT
#  define LPT_ANAHTAR_TARAMA
#elif defined(YONTEM_z4_task)
#  define STRATEJI STR_Z4_TASK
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

/* İ1 (simd) stratejiden bağımsız bir derleme seçeneğidir: make bls_paralel YONTEM=<ad> SIMD=c
 * BLS_SIMD ile dallanmasız tarama varyantını (BLS_TARAMA_c) tanımlar; yöntem adı <ad>_simd_c
 * olur. SIMD verilmezse çekirdek bls_seri.c'dekiyle aynı kalır. İki makro birlikte verilir. */
#if defined(BLS_SIMD) && !defined(BLS_TARAMA_c)
#  error "SIMD değeri bilinmiyor; derleme: make bls_paralel YONTEM=<ad> SIMD=c"
#endif
#if defined(BLS_TARAMA_c) && !defined(BLS_SIMD)
#  error "BLS_TARAMA_c yalnız BLS_SIMD ile kullanılır; derleme: make bls_paralel YONTEM=<ad> SIMD=c"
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

/* Detrendin son parçası (detrend ve detrend_paralel ortak): yukarı yönlü aykırı değerler
 * (parlama) 4 × 1,4826 × MAD üstü atılır, kalanların ortalaması sıfırlanır. tampon en az m
 * elemanlıdır ve karışır. İşlem sırası bls_seri.c'deki detrend ile aynıdır.
 * Dönüş: kalan nokta sayısı. */
static int parlama_at_ortala(double *tt, float *x, int m, float *tampon)
{
    if (m == 0) return 0;   /* sonlu nokta yok: medyan ve ortalama tanımsız, yıldız elenir */
    for (int i = 0; i < m; i++) tampon[i] = fabsf(x[i]);
    float sig = 1.4826f * secim(tampon, m, m / 2);
    int k = 0;
    double toplam = 0.0;
    for (int i = 0; i < m; i++)
        if (x[i] < 4.0f * sig) { tt[k] = tt[i]; x[k] = x[i]; toplam += x[i]; k++; }
    float ort = (float)(toplam / k);
    for (int i = 0; i < k; i++) x[i] -= ort;
    return k;
}

/* Kayan medyanla normalize eder, parlamaları atar, ortalamayı sıfırlar.
 * Çıktı: tt[], x[] (en çok n eleman), dönüş: kalan nokta sayısı. */
static int detrend(const Yildiz *y, double W, double *tt, float *x)
{
    int n = y->n, lo = 0, hi = 0, m = 0;
    float *tampon = bellek_ayir((size_t)n, sizeof(float), "detrend tamponu");
    /* Seri sürüm; İ4 paralel sürümü detrend_paralel. */
    for (int i = 0; i < n; i++) {
        while (y->t[lo] < y->t[i] - 0.5 * W) lo++;
        while (hi < n && y->t[hi] <= y->t[i] + 0.5 * W) hi++;
        int w = hi - lo;
        memcpy(tampon, y->f + lo, (size_t)w * sizeof(float));
        float med = secim(tampon, w, w / 2);
        float v = y->f[i] / med - 1.0f;
        if (isfinite(v)) { tt[m] = y->t[i]; x[m] = v; m++; }
    }
    int k = parlama_at_ortala(tt, x, m, tampon);
    free(tampon);
    return k;
}

/* Paralel detrendlerin seri sonu: sonlu ham değerler seri sırayla sıkıştırılır, sonra
 * parlama_at_ortala (detrend'deki seri döngüyle aynı sıra ve sonuç). tampon en az n elemanlı. */
static int detrend_sikistir(const Yildiz *y, const float *ham_x, double *tt, float *x,
                            float *tampon)
{
    int m = 0;
    for (int i = 0; i < y->n; i++) {
        float v = ham_x[i];
        if (isfinite(v)) { tt[m] = y->t[i]; x[m] = v; m++; }
    }
    return parlama_at_ortala(tt, x, m, tampon);
}

/* İ4: kayan medyanı OpenMP ile paralelleştirir. Her noktanın medyanı bağımsızdır; sıkıştırma
 * (m++), parlama atma ve ortalama toplamı seri sırayla kalır, bu yüzden sonuç detrend ile
 * bit düzeyinde aynıdır. */
static int detrend_paralel(const Yildiz *y, double W, double *tt, float *x)
{
    const int n = y->n;
    float *ham_x = bellek_ayir((size_t)n, sizeof(float), "detrend ham akıları");
    float *tampon = bellek_ayir((size_t)n, sizeof(float), "detrend tamponu");

    /* Paralel: nokta döngüsü. Paylaşılan: y ve W salt okunur, ham_x[i]'ye yalnız i. iterasyon
     * yazar. Her thread kendi medyan tamponunu (tp) ve kendi pencere sınırlarını (lo, hi) tutar.
     * Doğruluk iki koşula dayanır:
     *   1. Zamanlar artan sıradadır: paket_oku'daki zaman_denetle sırasız ya da NaN zamanlı
     *      yıldızı geçersiz sayar ve o yıldız buraya gelmez.
     *   2. Her thread kendi iterasyonlarını artan i sırasıyla koşar. lo ve hi yalnız ileri
     *      gider; 0'dan başlayıp thread'in ilk i'sine kadar ilerlemeleri seri sürümdeki
     *      pencereyi verir.
     * schedule(static) doğruluk için de gereklidir ve değiştirilmemelidir: lo ve hi geri
     * gidemez; bir thread'e daha küçük bir i sonradan düşerse pencere yanlış olur ve sonuç
     * sessizce bozulur. Başarım açısından da yeterlidir: pencere boyu kadansla belirlenir ve
     * noktalar arasında yaklaşık eşittir; her thread'e tek bitişik blok düşer, lo ve hi'yi
     * baştan bulma işi thread başına bir kez yapılır. W > 0 main'de denetlenir. */
    #pragma omp parallel default(none) shared(y, W, n, ham_x)
    {
        float *tp = bellek_ayir((size_t)n, sizeof(float), "detrend thread tamponu");
        int lo = 0, hi = 0;
        #pragma omp for schedule(static)
        for (int i = 0; i < n; i++) {
            while (y->t[lo] < y->t[i] - 0.5 * W) lo++;
            while (hi < n && y->t[hi] <= y->t[i] + 0.5 * W) hi++;
            int w = hi - lo;
            memcpy(tp, y->f + lo, (size_t)w * sizeof(float));
            float med = secim(tp, w, w / 2);
            ham_x[i] = y->f[i] / med - 1.0f;
        }
        free(tp);
    }

    int k = detrend_sikistir(y, ham_x, tt, x, tampon);
    free(ham_x);
    free(tampon);
    return k;
}

/* Pencere sınırları ikili aramayla (detrend_task). t[0..n) artan sıradadır (zaman_denetle).
 * ilk_buyuk_esit: t[j] >= esik olan ilk j; detrend'de 0'dan başlayan
 * "while (t[lo] < esik) lo++" ile aynı indeksi verir (esik <= t[i] olduğundan j <= i).
 * ilk_buyuk: t[j] > esik olan ilk j, yoksa n; "while (hi < n && t[hi] <= esik) hi++" ile aynı.
 * Karşılaştırmalar seri döngüdekilerle aynı olduğundan aynı indeksler bulunur. */
static int ilk_buyuk_esit(const double *t, int n, double esik)
{
    int a = 0, b = n;
    while (a < b) {
        int o = a + (b - a) / 2;
        if (t[o] < esik) a = o + 1; else b = o;
    }
    return a;
}

static int ilk_buyuk(const double *t, int n, double esik)
{
    int a = 0, b = n;
    while (a < b) {
        int o = a + (b - a) / 2;
        if (t[o] <= esik) a = o + 1; else b = o;
    }
    return a;
}

/* detrend_task'ın blok sayısı = DETREND_BLOK_KATSAYI × takım boyu (en çok n): her thread'e birkaç
 * blok düşer. Bu taskloop tek başına libgomp'un task eşiğinin (64 × takım boyu, bkz.
 * Z4_GOREV_KATSAYI) altında kalır; takımda bekleyen öteki task'larla eşik aşılırsa bloklar
 * üreten thread'de sırayla koşar, sonuç değişmez (her blok sınırlarını kendisi bulur).
 * Değer periyot katsayısıyla (Z4_GOREV_KATSAYI) aynı tutuldu; -DDETREND_BLOK_KATSAYI=... yalnız
 * deney içindir. */
#ifndef DETREND_BLOK_KATSAYI
#  define DETREND_BLOK_KATSAYI 8
#endif
#if DETREND_BLOK_KATSAYI < 1
#  error "DETREND_BLOK_KATSAYI en az 1 olmalı"
#endif

/* İ4, z4_task için: kayan medyan yıldız task'ının içinde taskloop ile paralel. Yıldız task'ı
 * içinde iç içe parallel bölge açmak yerine (varsayılan max-active-levels ile pasif kalır ve
 * seri çalışır) noktalar bitişik bloklara
 * bölünür; her blok kendi ilk noktasının pencere sınırlarını ikili aramayla bulur ve blok içini
 * seri döngüyle, artan i sırasıyla koşar. Böylece detrend_paralel'deki "her thread artan sırada
 * koşar" varsayımına gerek kalmaz. Sıkıştırma, parlama atma ve ortalama seri kalır; sonuç detrend
 * ile bit düzeyinde aynıdır. Paylaşılan: y, W salt okunur; ham_x[i]'ye yalnız i'nin bloğu yazar;
 * tp blok başına ayrılır (pencere boyu en çok n). Taskloop'un örtük taskgroup'u bütün blokları
 * bekler. Sayaç unsigned: yildiz_ara_task'taki taskloop ile aynı neden (Clang -Wsign-compare). */
static int detrend_task(const Yildiz *y, double W, double *tt, float *x)
{
    const int n = y->n;
    float *ham_x = bellek_ayir((size_t)n, sizeof(float), "detrend ham akıları");
    int bs = DETREND_BLOK_KATSAYI * omp_get_num_threads();
    if (bs > n) bs = n;                                  /* n >= 1 (paket_oku) */
    const unsigned blok = (unsigned)bs;

    #pragma omp taskloop default(none) num_tasks(blok) shared(y, W, n, ham_x, blok)
    for (unsigned b = 0; b < blok; b++) {
        const int i0 = (int)((long long)n * b / blok);
        const int i1 = (int)((long long)n * (b + 1) / blok);
        float *tp = bellek_ayir((size_t)n, sizeof(float), "detrend blok tamponu");
        int lo = ilk_buyuk_esit(y->t, n, y->t[i0] - 0.5 * W);
        int hi = ilk_buyuk(y->t, n, y->t[i0] + 0.5 * W);
        for (int i = i0; i < i1; i++) {
            while (y->t[lo] < y->t[i] - 0.5 * W) lo++;
            while (hi < n && y->t[hi] <= y->t[i] + 0.5 * W) hi++;
            int w = hi - lo;
            memcpy(tp, y->f + lo, (size_t)w * sizeof(float));
            float med = secim(tp, w, w / 2);
            ham_x[i] = y->f[i] / med - 1.0f;
        }
        free(tp);
    }

    float *tampon = bellek_ayir((size_t)n, sizeof(float), "detrend tamponu");
    int k = detrend_sikistir(y, ham_x, tt, x, tampon);
    free(ham_x);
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
/* S, C: katlanmış kutular + önek toplamları. B: İ1'de nokta başına kutu indeksi (yalnız
 * BLS_SIMD ile ayrılır, yoksa NULL); boyu yıldızın kullanılan nokta sayısından küçük olamaz. */
typedef struct { double *S, *C; int *B; } Tampon;

/* İ1 kutu indeksi tamponu: BLS_SIMD yoksa ayrılmaz (NULL; free(NULL) zararsızdır). */
static int *kutu_indeksi_ayir(size_t nokta)
{
#if defined(BLS_SIMD)
    return bellek_ayir(nokta, sizeof(int), "BLS kutu indeksleri B");
#else
    (void)nokta;
    return NULL;
#endif
}

/* Bir thread'in BLS tamponu: S ve C boy elemanlı, B nokta elemanlı (yalnız BLS_SIMD ile). */
static Tampon tampon_ayir(size_t boy, size_t nokta)
{
    Tampon tb = { bellek_ayir(boy, sizeof(double), "BLS tamponu S"),
                  bellek_ayir(boy, sizeof(double), "BLS tamponu C"),
                  kutu_indeksi_ayir(nokta) };
    return tb;
}

static void tampon_birak(Tampon *tb)
{
    free(tb->S); free(tb->C); free(tb->B);
}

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

#if defined(BLS_SIMD)
/* int'e kesmenin tanımlı olduğu üst sınır (2^31, C11 6.3.1.4). */
#define KESME_UST 2147483648.0

/* İ1 katlama (README §4 İ1): iki döngü.
 * 1. döngü yalnız kutu indeksini hesaplar ve simd ile vektörleşir. GCC 13.3 floor'u ödev
 *    bayraklarıyla vektörleştirmiyor (yalnız -fno-trapping-math ile; deney 2026-12-13), int'e
 *    kesmeyi GCC ve Clang vektörleştiriyor. Bu yüzden floor(u) kesmeyle taklit edilir:
 *    fl = (double)(int)u sıfıra doğru keser; fl > u yalnız tamsayı olmayan negatif u'da olur ve
 *    o zaman fl - 1 alınır. |u| < 2^31 için fl tam olarak floor(u)'dur, u -= fl de seri
 *    koddakiyle aynı işlemdir. Negatif u olasıdır: onbin'de kutu ortalamaları yuvarlamayla
 *    birkaç ulp ters sıralanabilir (tt[1] < tt[0] = t_ref); düz kesme orada floor'dan ayrılır.
 *    Sınır: zamanlar zaman_denetle'den beri artan sıradadır, onbin'in bozabileceği sıra yalnız
 *    yuvarlama düzeyindedir; bu yüzden |u| en çok son noktadaki değerden ihmal edilebilir
 *    ölçüde büyüktür. Denetim yarım sınırla (2^30) yapılır, aşılırsa seri koddaki floor
 *    kullanılır. Diğer işlemler ve sıraları seri katlamayla aynıdır; üst sınır denetimi
 *    dallanma yerine seçmeli atamadır ve tamsayıda aynı sonucu verir.
 * 2. döngü saçılımlı toplamadır: iki nokta aynı kutuya düşebildiği için vektörleşmez ve seri
 *    koddaki i sırasıyla çalışır. B seri indekslerle aynı olduğundan S ve C de bit düzeyinde
 *    aynıdır (README §6). B, S, C çağıran thread'in tamponudur; simd şeritleri yalnız B[i]'ye
 *    yazar. */
static void katla_simd(const double *restrict tt, const float *restrict x, int m, double f,
                       double nbf, double t_ref, int nb, int *restrict B,
                       double *restrict S, double *restrict C)
{
    if ((tt[m - 1] - t_ref) * f < 0.5 * KESME_UST) {
        #pragma omp simd
        for (int i = 0; i < m; i++) {
            double u = (tt[i] - t_ref) * f;
            double fl = (double)(int)u;
            fl -= (fl > u) ? 1.0 : 0.0;
            u -= fl;
            int b = (int)(u * nbf);
            B[i] = (b < nb ? b : nb - 1) + 1;
        }
    } else {
        for (int i = 0; i < m; i++) {
            double u = (tt[i] - t_ref) * f;
            u -= floor(u);
            int b = (int)(u * nbf);
            B[i] = (b < nb ? b : nb - 1) + 1;
        }
    }
    for (int i = 0; i < m; i++) {
        S[B[i]] += x[i];
        C[B[i]] += 1.0;
    }
}

#if defined(BLS_TARAMA_c)
/* İ1 kutu tarama, varyant C: dallanmasız ve sıralı. Seri taramadaki koşullar ve iyileşme
 * karşılaştırması (s^2 > en q, çapraz çarpım) aynı sırayla değerlendirilir, güncelleme seçmeli
 * atamadır; bu yüzden seçilen (j, d) ve en seri sürümle aynıdır. Kaynakta bölme her j'de
 * yazılır, sonucu yalnız iyileşmede kullanılır (geçersiz j'de q = 0 olabilir, sonuç atılır).
 * Makine kodu derleyiciye bağlıdır: 2026-12-13 asm incelemesinde Clang 18 dallanmasız kod
 * (her j'de bölme) üretti, GCC 13.3 seçmeli atamayı yeniden dallanmaya çevirdi (bölme yalnız
 * iyileşmede). Sonuç ikisinde de aynıdır.
 * s ve r en iyi (j, d) için taramadan sonra aynı farklarla yeniden hesaplanır. İyileşme yoksa
 * çıktılardan yalnız *j_en = -1 yazılır (seri sürümde olduğu gibi). */
static double tara_dallanmasiz(const double *S, const double *C, int m, int nb, const Ayar *a,
                               int *j_en, int *d_en, double *s_en, double *r_en)
{
    const double N = (double)m;
    double en = 0.0;
    int j_iyi = -1, d_iyi = 0;
    for (int d = 0; d < a->nsure; d++) {
        int k = a->kutu_sure[d];
        if (k > a->qmax * nb) break;
        for (int j = 0; j < nb; j++) {
            double s = S[j + k] - S[j], r = C[j + k] - C[j];
            double q = r * (N - r);
            int iyi = (s < 0.0) & (r >= 3.0) & (r < N) & (s * s > en * q);
            double g = s * s / q;
            en = iyi ? g : en;
            j_iyi = iyi ? j : j_iyi;
            d_iyi = iyi ? d : d_iyi;
        }
    }
    *j_en = j_iyi;
    if (j_iyi >= 0) {
        int k = a->kutu_sure[d_iyi];
        *d_en = d_iyi;
        *s_en = S[j_iyi + k] - S[j_iyi];
        *r_en = C[j_iyi + k] - C[j_iyi];
    }
    return en;
}
#endif
#endif

/* Tek periyot için BLS: en iyi güç (s^2 / (r (N - r))), başlangıç kutusu ve süre indeksi.
 * BLS_SIMD yoksa gövde bls_seri.c'dekiyle aynıdır; varsa katlama ve tarama İ1 sürümleridir. */
static double bls_periyot(const double *tt, const float *x, int m, double P, const Ayar *a,
                          Tampon *tb, int *j_en, int *d_en, double *s_en, double *r_en)
{
    const double f = 1.0 / P, nbf = P / a->kutu_gun, t_ref = tt[0];
    const int nb = (int)ceil(nbf);
    const int kmax = a->kutu_sure[a->nsure - 1];
    double *S = tb->S, *C = tb->C;
    memset(S, 0, (size_t)(nb + kmax + 1) * sizeof(double));
    memset(C, 0, (size_t)(nb + kmax + 1) * sizeof(double));

#if defined(BLS_SIMD)
    if (!tb->B) olumcul("BLS_SIMD: kutu indeksi tamponu ayrılmamış (kutu_indeksi_ayir)");
    katla_simd(tt, x, m, f, nbf, t_ref, nb, tb->B, S, C);
#else
    /* Katlama: her nokta bir faz kutusuna eklenir (İ1 sürümü katla_simd). */
    for (int i = 0; i < m; i++) {
        double u = (tt[i] - t_ref) * f;
        u -= floor(u);
        int b = (int)(u * nbf);
        if (b >= nb) b = nb - 1;
        S[b + 1] += x[i];
        C[b + 1] += 1.0;
    }
#endif
    /* Halka sarması için ilk kmax kutuyu sona kopyala, sonra önek toplamı al. */
    for (int b = 0; b < kmax; b++) { S[nb + 1 + b] = S[1 + b]; C[nb + 1 + b] = C[1 + b]; }
    for (int b = 1; b <= nb + kmax; b++) { S[b] += S[b - 1]; C[b] += C[b - 1]; }

#if defined(BLS_TARAMA_c)
    return tara_dallanmasiz(S, C, m, nb, a, j_en, d_en, s_en, r_en);
#else
    const double N = (double)m;
    double en = 0.0;
    *j_en = -1;
    for (int d = 0; d < a->nsure; d++) {
        int k = a->kutu_sure[d];
        if (k > a->qmax * nb) break;
        /* İ1 sürümü tara_dallanmasiz (BLS_TARAMA_c). */
        for (int j = 0; j < nb; j++) {
            double s = S[j + k] - S[j], r = C[j + k] - C[j];
            if (s < 0.0 && r >= 3.0 && r < N) {
                double q = r * (N - r);              /* bölme yalnız iyileşmede */
                if (s * s > en * q) { en = s * s / q; *j_en = j; *d_en = d; *s_en = s; *r_en = r; }
            }
        }
    }
    return en;
#endif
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

/* Detrend yolu: seri (detrend), İ4 paralel bölge (detrend_paralel, iç yol) ya da İ4 taskloop
 * (detrend_task, yalnız z4_task'ın yıldız task'ı içinden); sonuç üçünde aynıdır. */
typedef enum { DETREND_SERI, DETREND_PARALEL, DETREND_TASK } DetrendYolu;

/* Detrend ve isteğe bağlı önceden binleme; adayın kimlik alanlarını doldurur.
 * tt ve x en az y->n elemanlıdır. Dönüş: kullanılan nokta sayısı. */
static int yildiz_hazirla(const Yildiz *y, const Ayar *a, DetrendYolu yol, double *tt, float *x,
                          Aday *c)
{
    int m;
    switch (yol) {
    case DETREND_PARALEL: m = detrend_paralel(y, a->detrend_gun, tt, x); break;
    case DETREND_TASK:    m = detrend_task(y, a->detrend_gun, tt, x);    break;
    case DETREND_SERI:    m = detrend(y, a->detrend_gun, tt, x);         break;
    default:              olumcul("yildiz_hazirla: bilinmeyen detrend yolu");
    }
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

/* Izgaranın k. periyodu (gün): f_k = fmin * exp(k * lnadim), P_k = 1 / f_k. */
static double periyot_k(const Spektrum *sp, int k)
{
    return 1.0 / (sp->fmin * exp(k * sp->lnadim));
}

/* Spektrum düzeltme yardımcıları: q. medyan ve k. düzeltilmiş değer. Seri (spektrum_duzelt) ve
 * iç (yildiz_ara_ic) yollar ifadeyi tek kaynaktan kullanır. Derleyici yardımcıları iki yerde de
 * satır içine açabildiğinden bölmek tek başına aynı işlem sırasını garanti etmez; bit eşitliği
 * --spektrum dökümlerinin karşılaştırılmasıyla doğrulanır. */
static double spektrum_medyan_q(const double *sr, int nf, int q, double *tp)
{
    int k = q * SPEKTRUM_ADIM;
    int lo = k - SPEKTRUM_YARIM < 0 ? 0 : k - SPEKTRUM_YARIM;
    int hi = k + SPEKTRUM_YARIM >= nf ? nf - 1 : k + SPEKTRUM_YARIM;
    memcpy(tp, sr + lo, (size_t)(hi - lo + 1) * sizeof(double));
    return secim_d(tp, hi - lo + 1, (hi - lo + 1) / 2);
}

static double spektrum_duzelt_k(const double *sr, const double *med, int na, int k)
{
    int q = k / SPEKTRUM_ADIM;
    double w = (double)(k - q * SPEKTRUM_ADIM) / SPEKTRUM_ADIM;
    return sr[k] - (q + 1 < na ? (1.0 - w) * med[q] + w * med[q + 1] : med[q]);
}

/* Spektrum düzeltme: SR(P) uzun periyotlara doğru yükselir (daha çok faz denemesi, daha az
 * geçiş). Her SPEKTRUM_ADIM frekansta bir, ±SPEKTRUM_YARIM komşunun medyanı alınır; aradaki
 * değerler doğrusal ara değerlenir ve SR'den çıkarılır. argmax ve SDE düzeltilmiş spektrumdan. */
static void spektrum_duzelt(Spektrum *sp)
{
    const int nf = sp->nf;
    const double *sr = sp->sr;
    double *srd = sp->srd;
    int na = (nf - 1) / SPEKTRUM_ADIM + 1;
    double *med = bellek_ayir((size_t)na, sizeof(double), "spektrum medyanları");
    double *tp = bellek_ayir(2 * SPEKTRUM_YARIM + 1, sizeof(double), "medyan tamponu");
    for (int q = 0; q < na; q++)
        med[q] = spektrum_medyan_q(sr, nf, q, tp);
    free(tp);
    for (int k = 0; k < nf; k++)
        srd[k] = spektrum_duzelt_k(sr, med, na, k);
    free(med);
}

/* Z3: argmax indirgemesi için (değer, indeks) çifti ve eşitlikte küçük k kuralı.
 * Thread kopyasının başlangıcı (-∞, INT_MAX) birleştirmenin etkisiz elemanıdır: NaN olmayan
 * hiçbir gerçek (değer, k) çiftini geçemez (srd sonlu varsayılır, yildiz_ara_ic). Paylaşılan
 * başlangıç değeri (yildiz_ara_ic, (-∞, 0)) seri sürümdeki k_en = 0 ile aynıdır. */
typedef struct {
    double deger;
    int indeks;
} ArgMax;

#pragma omp declare reduction(argmax_kucuk : ArgMax : \
    omp_out = (omp_in.deger > omp_out.deger || \
              (omp_in.deger == omp_out.deger && omp_in.indeks < omp_out.indeks)) \
              ? omp_in : omp_out) \
    initializer(omp_priv = { -INFINITY, INT_MAX })

/* En iyi periyot = argmax SR' (eşitlikte küçük k kazanır) ve SDE için toplamlar. */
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

    double P = periyot_k(sp, k_en);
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

/* Yıldızın ortak ön parçası (bütün yıldız fonksiyonları): geçersiz yıldızı eler, detrend ve
 * önceden binleme, yeterlilik denetimi, periyot ızgarası ve spektrum dizileri.
 * Dönüş: kullanılan nokta sayısı m. 0 ise yıldız BLS'e girmez: c'de yalnız kimlik alanları
 * doludur (aday_kimlik; yetersiz eğride n_kullanilan sıfırdan büyük kalabilir) ve bellek
 * bırakılmıştır (egri_yeterli m >= 2 ister, bu yüzden 0 geçerli bir m değildir). m > 0 ise
 * *tt_cikis, *x_cikis ve sp yildiz_birak ile bırakılır. */
static int yildiz_basla(const Yildiz *y, const Ayar *a, DetrendYolu yol, double **tt_cikis,
                        float **x_cikis, Spektrum *sp, Aday *c)
{
    if (y->gecersiz) { aday_kimlik(y, 0, c); return 0; }   /* zaman denetimi (paket_oku) */
    double *tt = bellek_ayir((size_t)y->n, sizeof(double), "detrend zamanları");
    float *x = bellek_ayir((size_t)y->n, sizeof(float), "detrend akıları");
    int m = yildiz_hazirla(y, a, yol, tt, x, c);
    if (!egri_yeterli(tt, m, a)) { free(tt); free(x); return 0; }
    spektrum_hazirla(sp, tt, m, a);
    *tt_cikis = tt; *x_cikis = x;
    return m;
}

/* Yıldızın ortak sonu: spektrum teslim edilir (spektrum_teslim), eğri dizileri bırakılır. */
static void yildiz_birak(Spektrum *sp, Spektrum *dokum_yeri, double *tt, float *x)
{
    spektrum_teslim(sp, dokum_yeri);
    free(tt); free(x);
}

/* SR(P_k). Bütün periyot döngüleri (seri, iç, z4_task) bu fonksiyonu çağırır; böylece her
 * SR(P_k) aynı ifadeyle hesaplanır (README §6). */
static double sr_k(const double *tt, const float *x, int m, const Spektrum *sp, int k,
                   const Ayar *a, Tampon *tb)
{
    int j, d; double s, r;
    return sqrt(bls_periyot(tt, x, m, periyot_k(sp, k), a, tb, &j, &d, &s, &r));
}

/* Seri düzeltme ve indirgeme, en iyi periyotta son BLS ve aday özellikleri (seri yol ve
 * z4_task; iç yol bu adımları paralel yapar, sonra yalnız yildiz_bitir'i çağırır). */
static void yildiz_sonuclandir(const double *tt, const float *x, int m, const Ayar *a,
                               Tampon *tb, Spektrum *sp, Aday *c)
{
    spektrum_duzelt(sp);
    int k_en; double top, top2;
    en_iyi_bul(sp->srd, sp->nf, &k_en, &top, &top2);
    yildiz_bitir(tt, x, m, a, tb, sp, k_en, top, top2, c);
}

/* ------------------------------------------------------------------ yıldız (seri yol)
 * bls_seri.c'deki yildiz_ara ile aynı hesap; yukarıdaki parçalarla yazılmıştır.
 * dokum_yeri NULL değilse spektrum oraya devredilir (spektrum_teslim). */
static void yildiz_ara_seri(const Yildiz *y, const Ayar *a, Aday *c, Spektrum *dokum_yeri)
{
    double *tt; float *x; Spektrum sp;
    const int m = yildiz_basla(y, a, DETREND_SERI, &tt, &x, &sp, c);
    if (m == 0) return;

    /* Periyot döngüsü seri; paralel sürümleri yildiz_ara_ic ve yildiz_ara_task. */
    Tampon tb = tampon_ayir((size_t)sp.nbmax + (size_t)sp.kmax + 2, (size_t)m);
    for (int k = 0; k < sp.nf; k++)
        sp.sr[k] = sr_k(tt, x, m, &sp, k, a, &tb);

    yildiz_sonuclandir(tt, x, m, a, &tb, &sp, c);
    tampon_birak(&tb);
    yildiz_birak(&sp, dokum_yeri, tt, x);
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

/* Stratejiler: her biri paketin tamamını işler. Her strateji ayrı fonksiyondadır ki ekip
 * üyeleri aynı satırlarda çakışmadan çalışabilsin. */

/* Seri yol: bls_seri.c ile aynı hesap; doğruluk ve spektrum dökümü için referans. */
static void isle_seri(Is *is)
{
    for (int k = 0; k < is->m; k++)
        yildiz_ara_seri(&is->y[k], is->a, &is->c[k], dokum_yeri(is, k));
}

/* Z1: dış döngü. Schedule YONTEM'den gelir (DIS_SCHEDULE: dis_statik, dis_dinamik, dis_guided).
 * Yıldızların nokta sayısı yaklaşık 1.200 ile 55.000 arasında değişir (README §5) ve maliyetleri
 * çok farklıdır: G2'de en büyük yıldız toplam işin yaklaşık yarısıdır. static ve guided küçük
 * p'de büyük yıldızı başka yıldızlarla aynı thread'e verebilir; dynamic,1 boşalan thread'e
 * sıradaki yıldızı verir. G1'de yıldızlar neredeyse eşit olduğundan üç schedule pratikte aynıdır.
 * Bir iterasyon bir yıldızın tamamı olduğundan dağıtım yükü önemsizdir, chunk büyütmek dengeyi
 * bozar; bu yüzden Z1 için önerilen schedule dynamic,1'dir (sunucu ölçümüyle doğrulanacak). */
static void isle_dis(Is *is)
{
    /* Yıldızlar birbirinden bağımsızdır: yildiz_ara_seri kendi belleğini kendisi ayırır ve
     * yalnızca c[k]'ya (ve k'nın döküm yerine) yazar. İki thread aynı yere yazmadığı için
     * yarış durumu yoktur. Her yıldız seri yoldaki yildiz_ara_seri ile aynı işlem sırasıyla
     * hesaplanır, paralellik yalnız yıldızlar arasındadır; bu yüzden sonuç seri sürümle bit
     * düzeyinde aynıdır. */
    #pragma omp parallel for default(none) shared(is) schedule(DIS_SCHEDULE)
    for (int k = 0; k < is->m; k++)
        yildiz_ara_seri(&is->y[k], is->a, &is->c[k], dokum_yeri(is, k));
}

/* Z2 + Z3: iç döngü (yıldızlar sırayla, her yıldızın periyot döngüsü paralel).
 * IC_CHUNK periyot döngüsünün dynamic chunk'ıdır. -DIC_CHUNK=... yalnız deney içindir ve
 * yöntem adına yansımaz; ölçüm ikilileri varsayılanla derlenir. */
#ifndef IC_CHUNK
#  define IC_CHUNK 32
#endif
#if IC_CHUNK < 1
#  error "IC_CHUNK en az 1 olmalidir"
#endif

/* Z2 + Z3: tek yıldızın periyot döngüsünü ve argmax/SDE indirgemesini paralelleştirir.
 * Tamponlar (S, C, B) paralel bölge içinde thread başına bir kez ayrılır.
 * Kutu sayısı nb periyotla büyüdüğünden iterasyon yükü k ile azalır: static ve guided ağır
 * ilk periyotları birkaç thread'e yığar. Küçük chunk'lı dynamic bu dengesizliği giderir;
 * 32, dağıtım yükü ile kuyruk dengesizliği arasında orta bir değer olarak seçildi. */
static void yildiz_ara_ic(const Yildiz *y, const Ayar *a, Aday *c, Spektrum *dokum_yeri,
                          DetrendYolu detrend_yolu)
{
    double *tt; float *x; Spektrum sp;
    const int m = yildiz_basla(y, a, detrend_yolu, &tt, &x, &sp, c);
    if (m == 0) return;

    const size_t tb_boy = (size_t)sp.nbmax + (size_t)sp.kmax + 2;
    const int nf = sp.nf;
    const int na = (nf - 1) / SPEKTRUM_ADIM + 1;
    double *med = bellek_ayir((size_t)na, sizeof(double), "spektrum medyanları");

    ArgMax en_iyi = { -INFINITY, 0 };
    double top = 0.0, top2 = 0.0;

    /* Paylaşılan veriler: sp (sr/srd ayrı k indislerine yazılır), tt, x, a, med (q ve k fazları
     * bariyerle ayrılır), c (masked bölgede tek thread yazar). İterasyon yükü k ile azaldığı
     * için periyot döngüsünde dynamic,IC_CHUNK kullanılır. */
    #pragma omp parallel default(none) \
        shared(sp, tt, x, m, a, tb_boy, nf, na, med, en_iyi, top, top2, c)
    {
        Tampon tb = tampon_ayir(tb_boy, (size_t)m);

        /* Z2: periyot döngüsü (her SR(P_k) seri yolla aynı ifadeyle, sr_k) */
        #pragma omp for schedule(dynamic, IC_CHUNK)
        for (int k = 0; k < nf; k++)
            sp.sr[k] = sr_k(tt, x, m, &sp, k, a, &tb);

        /* Spektrum düzeltme: her thread kendi medyan tamponunu kullanır */
        double *tp = bellek_ayir(2 * SPEKTRUM_YARIM + 1, sizeof(double), "medyan tamponu");
        #pragma omp for schedule(static)
        for (int q = 0; q < na; q++)
            med[q] = spektrum_medyan_q(sp.sr, nf, q, tp);
        free(tp);

        #pragma omp for schedule(static)
        for (int k = 0; k < nf; k++)
            sp.srd[k] = spektrum_duzelt_k(sp.sr, med, na, k);

        /* Z3: SDE toplamları (+) ve argmax (declare reduction, srd sonlu varsayılır) */
        #pragma omp for schedule(static) reduction(+:top, top2) reduction(argmax_kucuk:en_iyi)
        for (int k = 0; k < nf; k++) {
            double v = sp.srd[k];
            top += v;
            top2 += v * v;
            ArgMax aday = { v, k };
            if (aday.deger > en_iyi.deger ||
               (aday.deger == en_iyi.deger && aday.indeks < en_iyi.indeks)) {
                en_iyi = aday;
            }
        }

        /* En iyi periyotta son BLS çağrısı ana thread'de (thread 0) yapılır */
        #pragma omp masked
        {
            yildiz_bitir(tt, x, m, a, &tb, &sp, en_iyi.indeks, top, top2, c);
        }

        tampon_birak(&tb);
    }

    free(med);
    yildiz_birak(&sp, dokum_yeri, tt, x);
}

/* Z2 + Z3 yolu: paketteki yıldızları sırayla gezer, her yıldızın içini yildiz_ara_ic ile çözer. */
static void isle_ic(Is *is, DetrendYolu detrend_yolu)
{
    for (int k = 0; k < is->m; k++)
        yildiz_ara_ic(&is->y[k], is->a, &is->c[k], dokum_yeri(is, k), detrend_yolu);
}

/* İ2: LPT sıralaması (yıldızlar tahmini maliyete göre azalan sırada, dynamic,1).
 * En pahalı yıldızlar önce başlatılır; böylece büyük bir yıldız sona kalıp diğer thread'ler
 * boşta beklerken tek başına çalışmaz (liste zamanlaması, Graham'ın LPT kuralı).
 *
 * Maliyet anahtarı yönteme göre seçilir:
 *   YONTEM=lpt         README §4'teki n × T anahtarı (İ2'nin ana sonucu).
 *   YONTEM=lpt_tarama  n × nf + tarama. README §2'deki maliyet ifadesine,
 *                      n_periyot × (N + 6 nb), daha yakındır: n × T yalnız katlama işini sayar,
 *                      her periyottaki kutu taraması ise nokta sayısından bağımsızdır ve
 *                      periyotla büyür. nf: periyot sayısı (izgara_boyu); tarama: bütün periyot
 *                      ve sürelerde taranan kutu sayısı, aşağıdaki kapalı biçimle
 *                      (bls_periyot'taki k <= qmax × nb sınırı dahil).
 * Anahtar ham verinin n'si ve tabanıyla, detrend ve --onbin öncesinde hesaplanır. --onbin
 * açıkken katlama terimi büyür (ör. 2 dk kadans, 10 dk kutu ile ~5 kat); bu yalnız sırayı, yani
 * hızı etkiler, sonucu değil.
 *
 * Sıralama yalnız başlatma sırasını değiştirir: her yıldız yine yildiz_ara_seri ile hesaplanır
 * ve sonucunu c[k]'ya yazar, bu yüzden sonuç seri sürümle bit düzeyinde aynıdır. Eşit maliyette
 * küçük k önce gelir (sıra deterministik). */
typedef struct { double maliyet; int k; } LptSira;

static int lpt_karsilastir(const void *p, const void *q)
{
    const LptSira *a = p, *b = q;
    if (a->maliyet != b->maliyet) return a->maliyet < b->maliyet ? 1 : -1;   /* azalan */
    return (a->k > b->k) - (a->k < b->k);                                   /* eşitlikte küçük k */
}

static double lpt_maliyet(const Yildiz *y, const Ayar *a)
{
    if (y->gecersiz || y->n < 2) return 0.0;               /* bu yıldızlar BLS'e girmez */
    const double taban = y->t[y->n - 1] - y->t[0];         /* zamanlar artan sırada */
    if (!(taban > 0.0)) return 0.0;
#ifndef LPT_ANAHTAR_TARAMA
    (void)a;
    return (double)y->n * taban;
#else
    double fmin, lnadim;
    const double nf = izgara_boyu(a, taban, &fmin, &lnadim);
    /* Böyle bir yıldızı büyük olasılıkla egri_yeterli atlar; yanılırsa yalnız sıra etkilenir. */
    if (!(nf >= 1.0)) return 0.0;
    const double pmax = 1.0 / fmin;
    double tarama = 0.0;
    for (int d = 0; d < a->nsure; d++) {
        double p_alt = a->kutu_sure[d] * a->kutu_gun / a->qmax;   /* süre d'nin taranabildiği en kısa periyot */
        if (p_alt < a->pmin) p_alt = a->pmin;
        if (pmax > p_alt) tarama += pmax - p_alt;
    }
    tarama /= a->kutu_gun * lnadim;
    return (double)y->n * nf + tarama;
#endif
}

static void isle_lpt(Is *is)
{
    int m = is->m;
    LptSira *sira = bellek_ayir((size_t)m, sizeof *sira, "LPT sırası");
    for (int k = 0; k < m; k++) {
        sira[k].maliyet = lpt_maliyet(&is->y[k], is->a);
        sira[k].k = k;
    }
    qsort(sira, (size_t)m, sizeof *sira, lpt_karsilastir);

    /* sira, 0..m-1'in bir permütasyonudur: her c[k] ve döküm yeri tek iterasyonda yazılır,
     * yarış yok. */
    #pragma omp parallel for default(none) shared(is, sira, m) schedule(dynamic, 1)
    for (int i = 0; i < m; i++) {
        const int k = sira[i].k;
        yildiz_ara_seri(&is->y[k], is->a, &is->c[k], dokum_yeri(is, k));
    }
    free(sira);
}

/* ------------------------------------------------------------------ Z4: yıldız task'ı + taskloop
 * Son strateji (z4_task). Yıldız başına bir task; her yıldızın periyot döngüsü taskloop ile
 * bloklara bölünür. Böylece çok yıldızlı girdide (G1) yıldızlar, tek büyük yıldızlı girdide
 * (G3) periyot blokları, karışık girdide (G2) ikisi birlikte thread'lere dağılır. */

/* Yıldız başına taskloop task sayısı = Z4_GOREV_KATSAYI × takım boyu.
 * Sabit grainsize kullanılmaz: libgomp (GCC 13, libgomp/taskloop.c GOMP_taskloop) takımdaki
 * task sayısı ile üretilecek task sayısının toplamı 64 × takım boyunu aşarsa bütün blokları
 * onları üreten thread'de sırayla çalıştırır. grainsize(64) G3'te (nf = 51172) 799 task üretir
 * ve p <= 12'de periyot döngüsü fiilen seri kalır; libomp'ta bu sınır yoktur. Task sayısını
 * takım boyuna bağlamak eşiğin altında kalmayı ve her thread'e birkaç blok düşmesini sağlar.
 * Varsayılan 8: 6–12 thread'lik takımda yıldız başına 48–96 task, eşiğin altında kalır;
 * -DZ4_GOREV_KATSAYI=... yalnız deney içindir. */
#ifndef Z4_GOREV_KATSAYI
#  define Z4_GOREV_KATSAYI 8
#endif
#if Z4_GOREV_KATSAYI < 1
#  error "Z4_GOREV_KATSAYI en az 1 olmalı (taskloop num_tasks pozitif tamsayı ister)"
#endif

/* Ham tabana eklenen pay (kutu sayısı): onbin kutu ortalaması aldığından işlenmiş eğrinin uç
 * zamanları ham uçları yuvarlama kadar aşabilir; detrend ise ham zamanların alt kümesini seçer. */
#define TABAN_PAY_KUTU 2.0

/* Bütün yıldızlara yeten BLS tamponu boyu (paralel bölgeden önce, bir kez).
 * Bir yıldızın ihtiyacı spektrum_hazirla'daki nbmax + kmax + 2'dir; nbmax = ceil(1 / fmin /
 * kutu) + 1 ve fmin = 1 / min(pmax, taban / 2). Aynı ifade, en uzun ham tabanla (artı pay)
 * kırpılmış pmax ile hesaplanır: IEEE bölmesi doğru yuvarlandığından 1 / (1 / x) ve sonraki
 * işlemler x'te tekdüzedir, bu yüzden sonuç hiçbir yıldızın ihtiyacından küçük olmamalıdır.
 * Kırpma, büyük --pmax'ta seri yolla aynı davranışı sağlar (seri yol da taban / 2'ye kırpar).
 * Asıl güvence yildiz_ara_task'taki yıldız başı denetimdir: sınır yetmezse sınır dışına
 * yazmak yerine durulur. Boy int'e sığmazsa bölgeye girmeden durulur (fail fast). */
static size_t tampon_ust_siniri(const Is *is)
{
    const Ayar *a = is->a;
    double taban_ham = 0.0;
    for (int k = 0; k < is->m; k++) {
        const Yildiz *y = &is->y[k];
        if (y->gecersiz || y->n < 2) continue;     /* bu yıldızlar BLS'e girmez */
        double taban = y->t[y->n - 1] - y->t[0];   /* zamanlar artan sırada (zaman_denetle) */
        if (taban > taban_ham) taban_ham = taban;
    }
    double yarim = 0.5 * (taban_ham + TABAN_PAY_KUTU * a->kutu_gun);
    double pmax_ust = a->pmax < yarim ? a->pmax : yarim;
    pmax_ust = 1.0 / (1.0 / pmax_ust);
    double boy = ceil(pmax_ust / a->kutu_gun) + 1 + a->kutu_sure[a->nsure - 1] + 2;
    if (!(boy <= INT_MAX)) olumcul("z4_task: BLS tamponu boyu int sınırını aşıyor (--pmax ya da --kutu)");
    return (size_t)boy;
}

/* İ1 kutu indeksi tamponunun boyu: paketteki en büyük ham nokta sayısı. Bir yıldızın kullanılan
 * nokta sayısı m (detrend ve onbin'den sonra) ham n'yi aşamaz (yildiz_hazirla n'lik dizilere
 * yazar), bu yüzden bu sınır her yıldıza yeter. */
static size_t nokta_ust_siniri(const Is *is)
{
    size_t en_cok = 0;
    for (int k = 0; k < is->m; k++)
        if (!is->y[k].gecersiz && (size_t)is->y[k].n > en_cok) en_cok = (size_t)is->y[k].n;
    return en_cok;
}

/* Tampon kuralı (güvenlik): bir thread'in tamponu yalnız task scheduling point içermeyen kodda
 * kullanılır: taskloop gövdesindeki sr_k (bls_periyot) ve yıldız task'ındaki
 * yildiz_sonuclandir (tamponu yalnız içindeki yildiz_bitir kullanır). Task'lar tied olduğundan
 * (untied kullanılmaz) böyle bir parça başka bir task tarafından kesilemez; aynı thread'de
 * tamponun iki kullanıcısı üst üste binemez. Bu fonksiyonlara scheduling point (task, taskwait,
 * taskyield, barrier, ...) eklenirse kural bozulur. detrend_task'taki taskloop (yildiz_basla
 * içinde) bir scheduling point'tir; tampon ondan önce kullanılmaz, bu yüzden kural korunur. */
static void yildiz_ara_task(const Yildiz *y, const Ayar *a, Aday *c, Spektrum *dokum_yeri,
                            Tampon *tamponlar, size_t tb_boy, size_t nokta_ust)
{
    double *tt; float *x; Spektrum sp;
    const int m = yildiz_basla(y, a, DETREND_TASK, &tt, &x, &sp, c);
    if (m == 0) return;

    /* Paylaşılan tampon bu yıldıza yetmiyorsa sınır dışına yazmak yerine dur (CERT ARR30-C). */
    if ((size_t)sp.nbmax + (size_t)sp.kmax + 2 > tb_boy) {
        char mesaj[128];
        snprintf(mesaj, sizeof mesaj, "z4_task: TIC %lld için BLS tamponu yetersiz (%d > %zu)",
                 (long long)y->tic, sp.nbmax + sp.kmax + 2, tb_boy);
        olumcul(mesaj);
    }
#if defined(BLS_SIMD)
    /* İ1 kutu indeksi tamponu B için aynı denetim (m <= n <= nokta_ust beklenir). */
    if ((size_t)m > nokta_ust) {
        char mesaj[128];
        snprintf(mesaj, sizeof mesaj, "z4_task: TIC %lld için kutu indeksi tamponu yetersiz (%d > %zu)",
                 (long long)y->tic, m, nokta_ust);
        olumcul(mesaj);
    }
#else
    (void)nokta_ust;
#endif

    /* Periyot döngüsü: her sr[k] yildiz_ara_seri'deki ifadeyle (sr_k), tek bir blokta hesaplanır;
     * işlem sırası değişmediği için spektrum seri sürümle bit düzeyinde aynıdır (README §6).
     * sp, tt, x yıldız task'ının yerel verisidir; bloklar yalnız okur, sr[k]'ye tek blok yazar.
     * taskloop'un örtük taskgroup'u bütün blokları bekler.
     * Sayaç unsigned: Clang 18 taskloop'u işaretsiz bir iç sayaçla açar ve int sayaçta
     * -Wsign-compare uyarısı üretir. nf >= 1'dir (egri_yeterli); gövdedeki int k ile periyot
     * ifadesi yildiz_ara_seri'dekiyle aynı kalır. */
    const unsigned nf = (unsigned)sp.nf;
    #pragma omp taskloop default(none) num_tasks(Z4_GOREV_KATSAYI * omp_get_num_threads()) \
        shared(sp, tt, x, m, a, tamponlar, nf)
    for (unsigned ku = 0; ku < nf; ku++) {
        const int k = (int)ku;
        sp.sr[k] = sr_k(tt, x, m, &sp, k, a, &tamponlar[omp_get_thread_num()]);
    }

    /* Düzeltme ve indirgeme yıldız task'ı içinde seri çalışır: toplamlar seri sırayla,
     * argmax eşitlikte küçük k ile (seri sürümle aynı sonuç). */
    yildiz_sonuclandir(tt, x, m, a, &tamponlar[omp_get_thread_num()], &sp, c);
    yildiz_birak(&sp, dokum_yeri, tt, x);
}

static void isle_z4_task(Is *is)
{
    const size_t tb_boy = tampon_ust_siniri(is);
    const size_t nokta_ust = nokta_ust_siniri(is);
    const int ayrilan = omp_get_max_threads();
    /* Yalnız işaretçi dizisi; tamponların kendisi bölgede, her thread'ce ayrılır. */
    Tampon *tamponlar = bellek_ayir((size_t)ayrilan, sizeof(Tampon), "z4_task tampon dizisi");

    /* Paylaşım: is (y, a salt okunur; c[k] ve dokum[k] yalnız k. yıldızın task'ınca yazılır),
     * tamponlar (t. eleman yalnız t. thread'ce yazılır ve kullanılır), tb_boy, nokta_ust ve ayrilan salt
     * okunur. Yıldız task'ları single içinde üretilir; single sonundaki örtük bariyer bütün
     * task'ları (ve taskloop bloklarını) bekler. */
    #pragma omp parallel default(none) shared(is, tamponlar, tb_boy, nokta_ust, ayrilan)
    {
        /* omp_get_max_threads takım boyunun üst sınırıdır; yine de varsayıma dayanmamak için
         * denetlenir, aşılırsa dizinin dışına yazmak yerine durulur. */
        if (omp_get_num_threads() > ayrilan) olumcul("z4_task: takım boyu tampon dizisini aşıyor");
        const int t = omp_get_thread_num();
        tamponlar[t] = tampon_ayir(tb_boy, nokta_ust);
        #pragma omp barrier            /* bütün tamponlar hazır olmadan task başlamaz */

        #pragma omp single
        for (int k = 0; k < is->m; k++) {
            #pragma omp task default(none) firstprivate(k) shared(is, tamponlar, tb_boy, nokta_ust)
            yildiz_ara_task(&is->y[k], is->a, &is->c[k], dokum_yeri(is, k), tamponlar, tb_boy,
                            nokta_ust);
        }

        tampon_birak(&tamponlar[t]);
    }
    free(tamponlar);
}

/* bench_olc'nin ölçtüğü fonksiyon. STRATEJI derleme anında sabittir; derleyici seçilmeyen
 * dalları atar, ama bütün strateji fonksiyonları her derlemede derlenip denetlenir. */
static void hepsini_isle(void *arg)
{
    Is *is = arg;
    switch (STRATEJI) {
    case STR_SERI:       isle_seri(is);      break;
    case STR_DIS:        isle_dis(is);       break;
    case STR_IC:         isle_ic(is, DETREND_SERI);    break;
    case STR_IC_DETREND: isle_ic(is, DETREND_PARALEL); break;
    case STR_LPT:        isle_lpt(is);       break;
    case STR_Z4_TASK:    isle_z4_task(is);   break;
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
