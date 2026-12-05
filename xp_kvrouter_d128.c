/* XPv4 D=128 on the KV-router lifting.
   N=2^20 keys in pages of 256 (4096 pages), D=128. A query q must route to the
   K pages most likely to hold a high-scoring token, i.e. the K pages with the
   largest exact page max score_t <q,K_t>. The XPv4 page bound
       UB(B) = min( sum_d max(Q_d L_B[d], Q_d U_B[d]),  <Q,mu_B> + |Q| R_B )
   is provably >= the exact page max, so scanning pages by decreasing UB and
   stopping once UB < the K-th best exact score yields exactly the brute-force
   top-K, having fetched far fewer pages. Checked against the exhaustive oracle. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define D 128
#define N_TOK (1u << 20)
#define PAGE 256
#define N_PAGES (N_TOK / PAGE)
#define KTOP 8

static uint64_t rng = 0x243F6A8885A308D3ULL;
static uint64_t xs(void) {
    uint64_t z = (rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static float urand(void) { return (float)((xs() >> 40) * (1.0 / 16777216.0)); }
static float nrand(void) { float u = urand(); if (u < 1e-7f) u = 1e-7f; return sqrtf(-2.0f * logf(u)) * cosf(6.283185307f * urand()); }
static double now_ms(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6; }

static float *K;
static float  Q[D], Qn;

typedef struct { float L[D], U[D]; float mu[D]; float radius; } Block;
static Block *pages;

static inline float dot128(const float *a, const float *b) { float s = 0; for (int d = 0; d < D; d++) s += a[d] * b[d]; return s; }
static inline float exact_score(uint32_t t) { return dot128(Q, K + (size_t)t * D); }
static float page_max(uint32_t p) { float m = -1e30f; for (uint32_t i = 0; i < PAGE; i++) { float s = exact_score(p * PAGE + i); if (s > m) m = s; } return m; }
static inline float page_ub(const Block *b) {
    float box = 0, m = 0;
    for (int d = 0; d < D; d++) { float v = (Q[d] >= 0) ? Q[d] * b->U[d] : Q[d] * b->L[d]; box += v; m += Q[d] * b->mu[d]; }
    float ball = m + Qn * b->radius;
    return (box < ball ? box : ball);
}

typedef struct { float s; uint32_t p; } SP;
static int cmp_sp(const void *a, const void *b) {
    const SP *x = a, *y = b;
    if (x->s > y->s) return -1;
    if (x->s < y->s) return 1;
    return (x->p < y->p) ? -1 : (x->p > y->p ? 1 : 0);
}
static int cmp_u32(const void *a, const void *b) { uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b; return (x > y) - (x < y); }

int main(void) {
    double sigma = 0.1;
    if (getenv("SIGMA")) sigma = atof(getenv("SIGMA"));
    int needles = 3;
    if (getenv("NEEDLES")) needles = atoi(getenv("NEEDLES"));

    K = malloc((size_t)N_TOK * D * sizeof(float));
    pages = malloc((size_t)N_PAGES * sizeof(Block));
    if (!K || !pages) { fprintf(stderr, "OOM\n"); return 1; }

    double tb = now_ms();
    for (int d = 0; d < D; d++) Q[d] = nrand();
    Qn = sqrtf(dot128(Q, Q));
    float proto[D];
    for (uint32_t p = 0; p < N_PAGES; p++) {
        for (int d = 0; d < D; d++) proto[d] = nrand();
        for (uint32_t i = 0; i < PAGE; i++) {
            uint32_t t = p * PAGE + i; float *k = K + (size_t)t * D;
            for (int d = 0; d < D; d++) k[d] = proto[d] + (float)sigma * nrand();
        }
    }
    for (int j = 0; j < needles; j++) {
        uint32_t p = (uint32_t)((j + 1) * (N_PAGES / (needles + 1)));
        for (uint32_t i = 0; i < PAGE; i++) { uint32_t t = p * PAGE + i; float *k = K + (size_t)t * D; for (int d = 0; d < D; d++) k[d] = Q[d] + (float)sigma * nrand(); }
    }

    for (uint32_t p = 0; p < N_PAGES; p++) {
        Block *b = &pages[p]; uint32_t first = p * PAGE;
        for (int d = 0; d < D; d++) { b->L[d] = 1e30f; b->U[d] = -1e30f; b->mu[d] = 0; }
        for (uint32_t i = 0; i < PAGE; i++) { const float *k = K + (size_t)(first + i) * D; for (int d = 0; d < D; d++) { if (k[d] < b->L[d]) b->L[d] = k[d]; if (k[d] > b->U[d]) b->U[d] = k[d]; b->mu[d] += k[d]; } }
        for (int d = 0; d < D; d++) b->mu[d] /= PAGE;
        float r2 = 0;
        for (uint32_t i = 0; i < PAGE; i++) { const float *k = K + (size_t)(first + i) * D; float r = 0; for (int d = 0; d < D; d++) { float df = k[d] - b->mu[d]; r += df * df; } if (r > r2) r2 = r; }
        b->radius = sqrtf(r2) * (1.0f + 1e-6f);
    }
    double dtb = now_ms() - tb;

    long viol = 0;
    for (uint32_t p = 0; p < N_PAGES; p++) { float ub = page_ub(&pages[p]); float pm = page_max(p); if (pm > ub + 1e-3f) viol++; }

    /* brute-force top-K pages */
    double t0 = now_ms();
    SP *all = malloc((size_t)N_PAGES * sizeof(SP));
    for (uint32_t p = 0; p < N_PAGES; p++) { all[p].p = p; all[p].s = page_max(p); }
    qsort(all, N_PAGES, sizeof(SP), cmp_sp);
    uint32_t bf_sel[KTOP];
    for (int k = 0; k < KTOP; k++) bf_sel[k] = all[k].p;
    qsort(bf_sel, KTOP, sizeof(uint32_t), cmp_u32);
    double dtbf = now_ms() - t0;

    /* XPv4 router */
    t0 = now_ms();
    SP *ord = malloc((size_t)N_PAGES * sizeof(SP));
    for (uint32_t p = 0; p < N_PAGES; p++) { ord[p].p = p; ord[p].s = page_ub(&pages[p]); }
    qsort(ord, N_PAGES, sizeof(SP), cmp_sp);
    float sel_s[KTOP]; uint32_t sel_p[KTOP]; int cnt = 0; float kth = -1e30f; uint64_t opened = 0;
    for (uint32_t j = 0; j < N_PAGES; j++) {
        if (cnt >= KTOP && ord[j].s < kth - 1e-4f) break;
        uint32_t p = ord[j].p; float s = page_max(p); opened++;
        int pos = cnt < KTOP ? cnt : KTOP - 1;
        if (cnt < KTOP) cnt++;
        else if (s <= sel_s[KTOP - 1]) continue;
        while (pos > 0 && s > sel_s[pos - 1]) { sel_s[pos] = sel_s[pos - 1]; sel_p[pos] = sel_p[pos - 1]; pos--; }
        sel_s[pos] = s; sel_p[pos] = p;
        kth = sel_s[KTOP - 1];
    }
    uint32_t xp_sel[KTOP]; for (int k = 0; k < KTOP; k++) xp_sel[k] = sel_p[k];
    qsort(xp_sel, KTOP, sizeof(uint32_t), cmp_u32);
    double dtxp = now_ms() - t0;

    int same = memcmp(bf_sel, xp_sel, sizeof(bf_sel)) == 0;
    printf("Build+index: %.1f ms (D=%d, N=%u, pages=%d, K=%d, needles=%d, sigma=%.3f)\n", dtb, D, N_TOK, N_PAGES, KTOP, needles, sigma);
    printf("Brute force top-%d: %.1f ms | pages:", KTOP, dtbf); for (int k = 0; k < KTOP; k++) printf(" %u", bf_sel[k]); printf("\n");
    printf("XPv4 router: %.1f ms | pages:", dtxp); for (int k = 0; k < KTOP; k++) printf(" %u", xp_sel[k]);
    printf(" | fetched %llu/%d (%.2f%%) | same_set=%d | bounds %ld viol\n", (unsigned long long)opened, N_PAGES, 100.0 * (double)opened / N_PAGES, same, viol);
    free(all); free(ord);
    return (viol == 0 && same) ? 0 : 1;
}
