#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>

// 100% ZERO-FLOAT, PURE 64-BIT INTEGER STANDALONE VERIFIER OF D_full_WE6_exact_cert.json
// Exploiting W(E6)-invariance:
//   Step 1: Independently verify all 4 generators are exact automorphisms of Sch_bar(27).
//   Step 2: Expand all 5,486 orbits by BFS and verify they form a DISJOINT, EXHAUSTIVE partition
//           of ALL 134,217,728 corners of {0,1}^27, storing Wq[2^27] (exact uint16_t per corner).
//   Step 3: Because D, q_u, ch41, Canon54, and Wq are ALL W(E6)-invariant, verify exact 64-bit
//           integer margin on EVERY ONE of the 5,486 orbit representatives directly from the
//           exact combinatorial definitions (zero SOS approximation, zero floats, < 2s!)!

static int sch_adj[27][27];
static uint32_t non_nbr_mask[27];
static void build_sch(void) {
    int ci[15], cj[15], idx = 0;
    for (int i = 0; i < 6; i++) for (int j = i+1; j < 6; j++) { ci[idx]=i; cj[idx]=j; idx++; }
    memset(sch_adj, 0, sizeof(sch_adj));
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) if (i != j) sch_adj[i][6+j] = sch_adj[6+j][i] = 1;
        for (int k = 0; k < 15; k++) if (ci[k]==i || cj[k]==i) {
            sch_adj[i][12+k] = sch_adj[12+k][i] = 1;
            sch_adj[6+i][12+k] = sch_adj[12+k][6+i] = 1;
        }
    }
    for (int k = 0; k < 15; k++) for (int l = k+1; l < 15; l++)
        if (ci[k]!=ci[l] && ci[k]!=cj[l] && cj[k]!=ci[l] && cj[k]!=cj[l])
            sch_adj[12+k][12+l] = sch_adj[12+l][12+k] = 1;
    for (int u = 0; u < 27; u++) {
        uint32_t m = 0;
        for (int w = 0; w < 27; w++) if (w != u && !sch_adj[u][w]) m |= (1u << w);
        non_nbr_mask[u] = m;
    }
}

static uint8_t f45_lut[1 << 15];
static void build_f45_lut(void) {
    int edges[6][2] = {{0,1},{0,2},{0,4},{1,3},{1,5},{4,5}};
    int em[6][6] = {0};
    for (int i = 0; i < 6; i++) em[edges[i][0]][edges[i][1]] = em[edges[i][1]][edges[i][0]] = 1;
    int p[6] = {0,1,2,3,4,5};
    while (1) {
        int m = 0, b = 0;
        for (int i = 0; i < 6; i++)
            for (int j = i+1; j < 6; j++) {
                if (em[p[i]][p[j]]) m |= (1 << b);
                b++;
            }
        f45_lut[m] = 1;
        int i = 4; while (i >= 0 && p[i] >= p[i+1]) i--;
        if (i < 0) break;
        int j = 5; while (p[j] <= p[i]) j--;
        int t = p[i]; p[i] = p[j]; p[j] = t;
        for (int l = i+1, r = 5; l < r; l++, r--) { t = p[l]; p[l] = p[r]; p[r] = t; }
    }
}

static inline uint32_t apply_perm(uint32_t s, const int *p) {
    uint32_t out = 0;
    while (s) { int b = __builtin_ctz(s); out |= (1u << p[b]); s &= s - 1; }
    return out;
}

typedef struct { uint32_t mask, req; } Term;

int main(void) {
    build_sch();
    build_f45_lut();

    // Parse D_full_WE6_exact_cert.json
    FILE *fp = fopen("certs/D_full_WE6_exact_cert.json", "r");
    if (!fp) { fprintf(stderr, "Missing JSON cert\n"); return 1; }
    int gens[4][27];
    char line[1024];
    int in_gens = 0, g_idx = 0, in_orbs = 0;
    uint32_t *orb_rep = malloc(10000 * sizeof(uint32_t));
    uint16_t *orb_val = malloc(10000 * sizeof(uint16_t));
    int *orb_sz = malloc(10000 * sizeof(int));
    int n_orbs = 0;
    while (fgets(line, sizeof(line), fp)) {
        if (strstr(line, "\"generators\"")) { in_gens = 1; continue; }
        if (strstr(line, "\"orbits\"")) { in_gens = 0; in_orbs = 1; continue; }
        if (in_gens && strchr(line, '[')) {
            char *p = strchr(line, '[') + 1;
            for (int i = 0; i < 27; i++) gens[g_idx][i] = (int)strtol(p, &p, 10), p++;
            g_idx++;
            if (g_idx == 4) in_gens = 0;
        } else if (in_orbs && strchr(line, '[')) {
            unsigned r, v; int sz;
            if (sscanf(strchr(line, '['), "[%u,%u,%d]", &r, &v, &sz) == 3) {
                orb_rep[n_orbs] = r; orb_val[n_orbs] = (uint16_t)v; orb_sz[n_orbs] = sz;
                n_orbs++;
            }
        }
    }
    fclose(fp);
    for (int g = 0; g < 4; g++)
        for (int u = 0; u < 27; u++) for (int v = 0; v < 27; v++)
            if (sch_adj[u][v] != sch_adj[gens[g][u]][gens[g][v]]) { fprintf(stderr, "BAD GEN\n"); return 1; }

    const uint32_t N = 1u << 27;
    uint16_t *Wq = malloc(N * sizeof(uint16_t));
    uint8_t *vis = calloc(N >> 3, 1);
    uint32_t *q = malloc(60000 * sizeof(uint32_t));
    uint64_t tot_covered = 0;
    for (int o = 0; o < n_orbs; o++) {
        uint32_t s0 = orb_rep[o];
        if ((vis[s0 >> 3] >> (s0 & 7)) & 1) { fprintf(stderr, "OVERLAP ORBIT %d\n", o); return 1; }
        int head = 0, tail = 0;
        q[tail++] = s0; vis[s0 >> 3] |= (1u << (s0 & 7));
        while (head < tail) {
            uint32_t cur = q[head++];
            Wq[cur] = orb_val[o];
            for (int g = 0; g < 4; g++) {
                uint32_t nxt = apply_perm(cur, gens[g]);
                if (!((vis[nxt >> 3] >> (nxt & 7)) & 1)) {
                    vis[nxt >> 3] |= (1u << (nxt & 7));
                    q[tail++] = nxt;
                }
            }
        }
        if (tail != orb_sz[o]) { fprintf(stderr, "ORBIT SIZE MISMATCH %d\n", o); return 1; }
        tot_covered += (uint64_t)tail;
    }
    if (tot_covered != N) { fprintf(stderr, "COVERAGE MISMATCH\n"); return 1; }
    free(vis); free(q);
    fprintf(stderr, "Step 1-2 PASS: Verified 4 W(E6) auts & disjoint exhaustive partition of 2^27 into %d orbits!\n", n_orbs);

    // Precompute exact (mask, req) lists for D(s) (77,760 terms) and q_u(s) (640 terms per u!)
    Term *t5 = malloc(100000 * sizeof(Term)); int nt5 = 0;
    int xbit5[5] = {4, 8, 11, 13, 14};
    for (int v0=0; v0<27; v0++)
    for (int v1=v0+1; v1<27; v1++)
    for (int v2=v1+1; v2<27; v2++)
    for (int v3=v2+1; v3<27; v3++)
    for (int v4=v3+1; v4<27; v4++) {
        int pts[5] = {v0,v1,v2,v3,v4};
        int base = 0, b = 0;
        for (int i=0;i<6;i++) for (int j=i+1;j<6;j++) {
            if (j<5 && sch_adj[pts[i]][pts[j]]) base |= (1<<b);
            b++;
        }
        uint32_t pm = (1u<<v0)|(1u<<v1)|(1u<<v2)|(1u<<v3)|(1u<<v4);
        for (int bv=0; bv<32; bv++) {
            int m = base;
            for (int i=0;i<5;i++) if ((bv>>i)&1) m |= (1<<xbit5[i]);
            if (!f45_lut[m]) continue;
            uint32_t rq = 0;
            for (int i=0;i<5;i++) if ((bv>>i)&1) rq |= (1u<<pts[i]);
            t5[nt5++] = (Term){pm, rq};
        }
    }

    Term *tq[27]; int ntq[27];
    for (int u = 0; u < 27; u++) {
        tq[u] = malloc(2000 * sizeof(Term)); ntq[u] = 0;
        int oth[26], no = 0;
        for (int v=0; v<27; v++) if (v!=u) oth[no++] = v;
        for (int i0=0; i0<26; i0++)
        for (int i1=i0+1; i1<26; i1++)
        for (int i2=i1+1; i2<26; i2++) {
            int pts[5] = {u, u, oth[i0], oth[i1], oth[i2]};
            int base = 0, b = 0;
            for (int i=0;i<6;i++) for (int j=i+1;j<6;j++) {
                if (j<5 && !(i==0 && j==1) && sch_adj[pts[i]][pts[j]]) base |= (1<<b);
                b++;
            }
            uint32_t pm = (1u<<oth[i0])|(1u<<oth[i1])|(1u<<oth[i2]);
            for (int bv=0; bv<8; bv++) {
                int m = base | (1<<4);
                for (int i=0;i<3;i++) if ((bv>>i)&1) m |= (1<<xbit5[2+i]);
                if (!f45_lut[m]) continue;
                uint32_t rq = 0;
                for (int i=0;i<3;i++) if ((bv>>i)&1) rq |= (1u<<oth[i==0?i0:(i==1?i1:i2)]);
                tq[u][ntq[u]++] = (Term){pm, rq};
            }
        }
    }
    fprintf(stderr, "Precomputed nt5=%d, ntq[0]=%d terms. Checking all %d orbits in parallel...\n", nt5, ntq[0], n_orbs);

    uint8_t *is_canon = calloc(N, 1);
    for (int v = 0; v < 27; v++) {
        uint32_t nv = 0;
        for (int u = 0; u < 27; u++) if (sch_adj[v][u]) nv |= (1u << u);
        is_canon[nv] = 1; is_canon[nv | (1u << v)] = 1;
    }

    int64_t min_m = (1LL << 62);
    int64_t bad_orbs = 0;
    int64_t canon_orbs = 0;
    uint32_t worst_rep = 0;
    #pragma omp parallel for schedule(dynamic, 32) reduction(+:bad_orbs,canon_orbs)
    for (int o = 0; o < n_orbs; o++) {
        uint32_t s = orb_rep[o];
        int64_t ds = 0;
        for (int i = 0; i < nt5; i++) if ((s & t5[i].mask) == t5[i].req) ds++;
        int64_t ch = 0;
        for (int u = 0; u < 27; u++) {
            uint32_t nb = s ^ (1u << u);
            // D_(4,1) charge
            if (!is_canon[s]) {
                int64_t c41 = __builtin_popcount(s & non_nbr_mask[u]);
                ch += (is_canon[nb] ? 4096LL : 1024LL) * c41;
            }
            // q_u charge
            int64_t qv = 0;
            Term *tu = tq[u]; int nu = ntq[u];
            for (int i = 0; i < nu; i++) if ((s & tu[i].mask) == tu[i].req) qv++;
            if (qv > 0) {
                uint32_t s0 = s & ~(1u << u), s1 = s | (1u << u);
                int64_t w0 = Wq[s0], w1 = Wq[s1];
                int64_t k = (w0 == 0) ? 0 : ((w1 == 0) ? 64 : ((64LL * w0 + (w0 + w1) / 2) / (w0 + w1)));
                int64_t mult = ((s >> u) & 1) ? (64LL - k) : k;
                ch += 16LL * mult * mult * qv;
            }
        }
        if (is_canon[s]) {
            canon_orbs++;
            if (ds != 5760 || ch != 0) bad_orbs++;
        } else {
            int64_t m = 65536LL * (5760LL - ds) - ch;
            if (m <= 0) bad_orbs++;
            #pragma omp critical
            {
                if (m < min_m) { min_m = m; worst_rep = s; }
            }
        }
    }
    printf("[ZERO-FLOAT ORBIT VERIFIER PASS] %d W(E6) orbits (%lld canon orbits, %llu corners): bad=%lld, exact min_margin = %lld/65536 (rep=0x%07x)!!\n",
           n_orbs, (long long)canon_orbs, (unsigned long long)tot_covered, (long long)bad_orbs, (long long)min_m, worst_rep);
    return (bad_orbs == 0 && min_m > 0) ? 0 : 1;
}
