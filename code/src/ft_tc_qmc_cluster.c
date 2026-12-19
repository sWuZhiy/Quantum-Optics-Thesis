/* Swendsen-Wang cluster QMC for the Suzuki-Trotter worldline of the mixed-field Ising chain.
 *
 * Model (rotated basis, positive weights):
 *   H~ = J sum_i sz_i sz_{i+1} + (Delta/2) sum_i sz_i - (h/2) sum_i sx_i
 * 2D classical weight on M x L torus (M Trotter slices, dt = beta/M, u = dt h/2):
 *   W = exp(Ks sum_space s s' + Kt sum_time s s' + Hf sum s),
 *   Ks = dt |J|, Kt = 1/2 ln coth(u), Hf = -dt Delta/2, ghost spin = sign(Hf).
 *
 * One sweep: FK bonds (temporal break prob tanh u, spatial break prob exp(-2 Ks),
 * ghost bond if s==ghost_spin w.p. 1-exp(-2|Hf|)), clusters = per-column temporal
 * segments + union-find over segments, flip non-ghost clusters with prob 1/2.
 * Outputs per-sample N (temporal spin kinks) and RB = 0.5 * (# inactive temporal
 * bonds whose endpoint clusters differ) for the Rao-Blackwellised estimator.
 *
 * RNG: xoshiro256** seeded with splitmix64.  Single-threaded (use processes).
 */
#include <stdint.h>
#include <stddef.h>

#define MAXN 8192

#ifdef _WIN32
#define QMC_EXPORT __declspec(dllexport)
#else
#define QMC_EXPORT
#endif

static uint64_t rng_s[4];

static inline uint64_t rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; i++) rng_s[i] = splitmix64(&x);
}
static inline uint64_t rng_next(void) {
    const uint64_t result = rotl64(rng_s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0];
    rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2];
    rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t;
    rng_s[3] = rotl64(rng_s[3], 45);
    return result;
}
static inline double rng_double(void) {
    return (double)(rng_next() >> 11) * (1.0 / 9007199254740992.0);
}

static int8_t  sp[MAXN];
static uint8_t brt[MAXN];
static int     lab[MAXN];
static int     segid[MAXN];
static int     parent[MAXN + 4];
static int     roots[MAXN + 4];
static uint8_t coin[MAXN + 4];

static inline int uf_find(int x) {
    while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    return x;
}

static inline void swap_sweep(int L, int M, double pt_break, double ps_break,
                              double ph, int ghost_spin, int want_rb, int *out_rb) {
    const int N = L * M;
    /* temporal bonds (k,i)-(k+1,i): break if spins differ or rand < pt_break */
    for (int k = 0; k < M; k++) {
        int k1 = (k + 1 == M) ? 0 : k + 1;
        int base = k * L, base1 = k1 * L;
        for (int i = 0; i < L; i++) {
            double r = rng_double();
            brt[base + i] = (uint8_t)((sp[base + i] != sp[base1 + i]) || (r < pt_break));
        }
    }
    /* per-column temporal segment labelling (circular) */
    int off = 0;
    for (int i = 0; i < L; i++) {
        int c = 0;
        lab[i] = 0;
        for (int k = 1; k < M; k++) {
            if (brt[(k - 1) * L + i]) c++;
            lab[k * L + i] = c;
        }
        int mx = lab[(M - 1) * L + i];
        int wrap_ok = !brt[(M - 1) * L + i];
        int cnt;
        if (wrap_ok) {
            if (mx > 0) {
                for (int k = 0; k < M; k++)
                    if (lab[k * L + i] == mx) lab[k * L + i] = 0;
                cnt = mx;
            } else {
                cnt = 1;
            }
        } else {
            cnt = mx + 1;
        }
        for (int k = 0; k < M; k++) segid[k * L + i] = lab[k * L + i] + off;
        off += cnt;
    }
    const int S = off;
    for (int j = 0; j <= S; j++) parent[j] = j;
    /* spatial bonds (k,i)-(k,i+1) */
    for (int k = 0; k < M; k++) {
        int base = k * L;
        for (int i = 0; i < L; i++) {
            int i1 = (i + 1 == L) ? 0 : i + 1;
            double r = rng_double();
            if (sp[base + i] == sp[base + i1] && r >= ps_break) {
                int u = uf_find(segid[base + i]);
                int v = uf_find(segid[base + i1]);
                if (u != v) parent[v] = u;
            }
        }
    }
    /* ghost bonds */
    for (int j = 0; j < N; j++) {
        double r = rng_double();
        if (sp[j] == ghost_spin && r < ph) {
            int u = uf_find(segid[j]);
            int v = uf_find(S);
            if (u != v) parent[u] = v;
        }
    }
    int root_ghost = uf_find(S);
    for (int j = 0; j < S; j++) roots[j] = uf_find(j);
    if (want_rb) {
        int rb = 0;
        for (int k = 0; k < M; k++) {
            int k1 = (k + 1 == M) ? 0 : k + 1;
            int base = k * L, base1 = k1 * L;
            for (int i = 0; i < L; i++) {
                if (brt[base + i] && roots[segid[base + i]] != roots[segid[base1 + i]]) rb++;
            }
        }
        *out_rb = rb;
    } else {
        *out_rb = 0;
    }
    /* flip non-ghost clusters with prob 1/2 */
    for (int j = 0; j <= S; j++) coin[j] = (uint8_t)(rng_double() < 0.5);
    for (int j = 0; j < N; j++) {
        int r = roots[segid[j]];
        if (r != root_ghost && coin[r]) sp[j] = (int8_t)(-sp[j]);
    }
}

/* Run one chain.
 * Returns 0 on success, -1 on bad input.
 * block_N[b], block_RB[b] (length nblocks): sums of N and RB in block b.
 * stats[0..4] = sum N, sum N^2, sum RB, sum RB^2, total_samples.
 */
QMC_EXPORT int run_chain_c(int L, int M, long long samples, int thermal,
                           double pt_break, double ps_break, double ph,
                           int ghost_spin, uint64_t seed, int want_rb, int nblocks,
                           double *block_N, double *block_RB, double *stats) {
    const int N = L * M;
    if (L < 2 || M < 2 || N > MAXN || samples <= 0 || nblocks <= 0) return -1;
    rng_seed(seed);
    for (int j = 0; j < N; j++) sp[j] = (rng_double() < 0.5) ? (int8_t)1 : (int8_t)-1;
    int rb = 0;
    for (int t = 0; t < thermal; t++)
        swap_sweep(L, M, pt_break, ps_break, ph, ghost_spin, 0, &rb);
    const long long per = samples / nblocks;
    if (per <= 0) return -1;
    double sumN = 0.0, sumN2 = 0.0, sumRB = 0.0, sumRB2 = 0.0;
    for (int b = 0; b < nblocks; b++) {
        double bN = 0.0, bRB = 0.0;
        for (long long t = 0; t < per; t++) {
            swap_sweep(L, M, pt_break, ps_break, ph, ghost_spin, want_rb, &rb);
            int n = 0;
            for (int k = 0; k < M; k++) {
                int k1 = (k + 1 == M) ? 0 : k + 1;
                int base = k * L, base1 = k1 * L;
                for (int i = 0; i < L; i++) n += (sp[base + i] != sp[base1 + i]);
            }
            double drb = 0.5 * (double)rb;
            bN += (double)n;
            bRB += drb;
            sumN += (double)n;
            sumN2 += (double)n * (double)n;
            sumRB += drb;
            sumRB2 += drb * drb;
        }
        block_N[b] = bN;
        block_RB[b] = bRB;
    }
    stats[0] = sumN;
    stats[1] = sumN2;
    stats[2] = sumRB;
    stats[3] = sumRB2;
    stats[4] = (double)(per * (long long)nblocks);
    return 0;
}
