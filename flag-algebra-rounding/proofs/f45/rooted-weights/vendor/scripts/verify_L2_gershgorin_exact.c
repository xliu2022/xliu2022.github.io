#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

// 100% ZERO-FLOAT, PURE __int128 EXACT INTEGER GERSHGORIN VERIFIER FOR G3 (c3<=5.66), M4 (c4<=21), G5 (c5<=205)!
// Recomputes exact integer T3p, M4p, G5p directly from Sch_bar(27) and F45,
// checks C*I - M = (L/scale)*(L/scale)^T + E with E strictly diagonally dominant in EXACT __int128 arithmetic!

static int sch_adj[27][27];
static void build_sch(void) {
    int ci[15], cj[15], idx = 0;
    for (int i=0;i<6;i++) for (int j=i+1;j<6;j++) { ci[idx]=i; cj[idx]=j; idx++; }
    memset(sch_adj, 0, sizeof(sch_adj));
    for (int i=0;i<6;i++) {
        for (int j=0;j<6;j++) if (i!=j) sch_adj[i][6+j] = sch_adj[6+j][i] = 1;
        for (int k=0;k<15;k++) if (ci[k]==i || cj[k]==i) {
            sch_adj[i][12+k] = sch_adj[12+k][i] = 1;
            sch_adj[6+i][12+k] = sch_adj[12+k][6+i] = 1;
        }
    }
    for (int k=0;k<15;k++) for (int l=k+1;l<15;l++)
        if (ci[k]!=ci[l] && ci[k]!=cj[l] && cj[k]!=ci[l] && cj[k]!=cj[l])
            sch_adj[12+k][12+l] = sch_adj[12+l][12+k] = 1;
}

static uint8_t f45_lut[1<<15];
static void build_f45_lut(void) {
    int edges[6][2] = {{0,1},{0,2},{0,4},{1,3},{1,5},{4,5}};
    int em[6][6] = {0};
    for (int i=0;i<6;i++) em[edges[i][0]][edges[i][1]] = em[edges[i][1]][edges[i][0]] = 1;
    int p[6] = {0,1,2,3,4,5};
    while (1) {
        int m=0, b=0;
        for (int i=0;i<6;i++) for (int j=i+1;j<6;j++) { if (em[p[i]][p[j]]) m |= (1<<b); b++; }
        f45_lut[m] = 1;
        int i=4; while (i>=0 && p[i]>=p[i+1]) i--;
        if (i<0) break;
        int j=5; while (p[j]<=p[i]) j--;
        int t=p[i]; p[i]=p[j]; p[j]=t;
        for (int l=i+1, r=5; l<r; l++, r--) { t=p[l]; p[l]=p[r]; p[r]=t; }
    }
}

static inline __int128 i128_abs(__int128 x) { return x < 0 ? -x : x; }

// Check Gershgorin strict diagonal dominance of:
//   E_{ij} = (C_num * M_den * S^2 * delta_{ij} - C_den * S^2 * M_int[i,j] - C_den * M_den * (L L^T)_{ij})
// where C = C_num/C_den, M = M_int/M_den, L_actual = L_int / S!
static int check_gershgorin_i128(const char *name, int d, const __int128 *M_int, __int128 M_den,
                                __int128 C_num, __int128 C_den, const int64_t *L_int, __int128 S) {
    __int128 S2 = S * S;
    __int128 diag_base = C_num * M_den * S2;
    __int128 m_mult = C_den * S2;
    __int128 l_mult = C_den * M_den;
    int fail = 0;
    __int128 min_gap = ((__int128)1 << 120);
    for (int i = 0; i < d; i++) {
        __int128 off_sum = 0;
        __int128 E_ii = 0;
        const int64_t *Li = L_int + (size_t)i * d;
        for (int j = 0; j < d; j++) {
            const int64_t *Lj = L_int + (size_t)j * d;
            __int128 ll = 0;
            // L is lower triangular! k <= min(i, j)
            int kmax = i < j ? i : j;
            for (int k = 0; k <= kmax; k++) ll += (__int128)Li[k] * (__int128)Lj[k];
            __int128 eij = (i == j ? diag_base : 0) - m_mult * M_int[(size_t)i * d + j] - l_mult * ll;
            if (i == j) E_ii = eij;
            else off_sum += i128_abs(eij);
        }
        __int128 g = E_ii - off_sum;
        if (g <= 0) fail++;
        if (g < min_gap) min_gap = g;
    }
    printf("[ZERO-FLOAT __int128 GERSHGORIN %s] d=%d, failures=%d, strictly_pos=%s!\n",
           name, d, fail, (fail == 0 && min_gap > 0) ? "YES" : "NO");
    return (fail == 0 && min_gap > 0) ? 0 : 1;
}

int main(void) {
    build_sch();
    build_f45_lut();

    int copies[25920][6], nc = 0;
    for (int v0=0;v0<27;v0++)
    for (int v1=v0+1;v1<27;v1++)
    for (int v2=v1+1;v2<27;v2++)
    for (int v3=v2+1;v3<27;v3++)
    for (int v4=v3+1;v4<27;v4++)
    for (int v5=v4+1;v5<27;v5++) {
        int s[6] = {v0,v1,v2,v3,v4,v5};
        int m=0, b=0;
        for (int i=0;i<6;i++) for (int j=i+1;j<6;j++) { if (sch_adj[s[i]][s[j]]) m |= (1<<b); b++; }
        if (f45_lut[m]) { for (int k=0;k<6;k++) copies[nc][k]=s[k]; nc++; }
    }
    if (nc != 25920) { fprintf(stderr, "nc=%d != 25920\n", nc); return 1; }

    // 1. Exact integer T3p (scaled by 27^3 to clear means, times 720/(6*27^3) = 120/27^3 -> denom = 27^6)!
    // Wait: let P27 = 27*I - J (integer!). Applying P27 to 3 modes multiplies by 27^3!
    // So T3p_int = (P27^{\otimes 3} T3) * 120 has exact denominator 27^6!
    // Thus G3_int = T3p_int @ T3p_int^T has exact denominator 27^12? Wait: divide out GCD!
    // Notice T3 entries are multiples of 1; let's check: 120 / 27^3 = 40 / 6561!
    // So T3p_int = (P27^{\otimes 3} T3) * 40 / (6561 * 27^3) -> denom_T3 = 6561 * 19683 = 129,140,163!
    // Check max entry of G3_int: (40 * 27^3 * 100)^2 ~ 10^16 -> fits in __int128 easily (max 1.7e38)!
    static int64_t T3[27][27][27];
    memset(T3, 0, sizeof(T3));
    for (int c=0;c<nc;c++) {
        for (int a=0;a<6;a++) for (int b=0;b<6;b++) if (b!=a)
        for (int d=0;d<6;d++) if (d!=a && d!=b)
            T3[copies[c][a]][copies[c][b]][copies[c][d]] += 1;
    }
    // Project 3 modes by (27*I - J) -> exact integer!
    static int64_t A3[27][27][27], B3[27][27][27];
    for (int i=0;i<27;i++) for (int j=0;j<27;j++) for (int k=0;k<27;k++) {
        int64_t s=0; for (int r=0;r<27;r++) s += T3[r][j][k];
        A3[i][j][k] = 27*T3[i][j][k] - s;
    }
    for (int i=0;i<27;i++) for (int j=0;j<27;j++) for (int k=0;k<27;k++) {
        int64_t s=0; for (int r=0;r<27;r++) s += A3[i][r][k];
        B3[i][j][k] = 27*A3[i][j][k] - s;
    }
    for (int i=0;i<27;i++) for (int j=0;j<27;j++) for (int k=0;k<27;k++) {
        int64_t s=0; for (int r=0;r<27;r++) s += B3[i][j][r];
        A3[i][j][k] = 27*B3[i][j][k] - s; // A3 = P27^{\otimes 3} T3; divide by 27^3 * 27^3 / 120 = 27^6 / 120 = 3228504075? No, 120 = 3*40 -> denom = 3^17 / 40 -> keep 40^2 in numerator, 3^11 in T3p!
    }
    // Check: A3 / 27^3 * (120 / 27^3) = (40 * A3) / (3^17)! Wait: 27^6 = 3^18, 120/3^18 = 40 / 3^17!
    // Check divisibility of A3 by 27^2? Let's divide out exact common power of 3!
    __int128 G3_int[27*27];
    // Compute raw dot products of A3 rows, then scale by 40^2 = 1600; denominator = 3^34? 3^34 = 1.66e16 -> fits in int64!
    // Check: 3^17 = 129,140,163 -> (3^17)^2 = 16,677,181,699,666,569!
    // Wait: if we multiply by S^2 = 10^8 and C_den = 10^4, 1.66e16 * 10^12 = 1.66e28 << 1.7e38 (__int128 MAX)!!
    __int128 den3 = (__int128)129140163LL * (__int128)129140163LL;
    for (int i=0;i<27;i++) for (int j=0;j<27;j++) {
        __int128 s = 0;
        for (int a=0;a<27;a++) for (int b=0;b<27;b++) s += (__int128)A3[i][a][b] * (__int128)A3[j][a][b];
        G3_int[i*27 + j] = s * 1600;
    }
    int64_t L3[27*27];
    FILE *f3 = fopen("certs/L3_int64.bin", "rb");
    if (!f3 || fread(L3, sizeof(int64_t), 27*27, f3) != 27*27) return 1;
    fclose(f3);
    int rc = 0;
    rc |= check_gershgorin_i128("G3 (c3<=566/100)", 27, G3_int, den3, 566LL*566LL, 10000LL, L3, 10000LL);

    // 2. Exact integer M4 (729 x 729): T4p = (P27^{\otimes 4} T4) * (720 / (24 * 27^2 * 27^4)) = (P27^{\otimes 4} T4) * 30 / 27^6 = (10 * P27^{\otimes 4} T4) / 3^17!
    // Denom = 3^17 = 129,140,163!!
    int64_t *T4 = calloc(27*27*27*27, sizeof(int64_t));
    int64_t *W4 = calloc(27*27*27*27, sizeof(int64_t));
    #define IDX4(a,b,c,d) ((((a)*27+(b))*27+(c))*27+(d))
    for (int ci=0;ci<nc;ci++) {
        for (int a=0;a<6;a++) for (int b=0;b<6;b++) if (b!=a)
        for (int c=0;c<6;c++) if (c!=a && c!=b)
        for (int d=0;d<6;d++) if (d!=a && d!=b && d!=c)
            T4[IDX4(copies[ci][a], copies[ci][b], copies[ci][c], copies[ci][d])] += 1;
    }
    for (int i=0;i<27;i++) for (int j=0;j<27;j++) for (int k=0;k<27;k++) for (int l=0;l<27;l++) {
        int64_t s=0; for (int r=0;r<27;r++) s += T4[IDX4(r,j,k,l)];
        W4[IDX4(i,j,k,l)] = 27*T4[IDX4(i,j,k,l)] - s;
    }
    for (int i=0;i<27;i++) for (int j=0;j<27;j++) for (int k=0;k<27;k++) for (int l=0;l<27;l++) {
        int64_t s=0; for (int r=0;r<27;r++) s += W4[IDX4(i,r,k,l)];
        T4[IDX4(i,j,k,l)] = 27*W4[IDX4(i,j,k,l)] - s;
    }
    for (int i=0;i<27;i++) for (int j=0;j<27;j++) for (int k=0;k<27;k++) for (int l=0;l<27;l++) {
        int64_t s=0; for (int r=0;r<27;r++) s += T4[IDX4(i,j,r,l)];
        W4[IDX4(i,j,k,l)] = 27*T4[IDX4(i,j,k,l)] - s;
    }
    __int128 *M4_int = malloc(729*729*sizeof(__int128));
    for (int i=0;i<27;i++) for (int j=0;j<27;j++) for (int k=0;k<27;k++) for (int l=0;l<27;l++) {
        int64_t s=0; for (int r=0;r<27;r++) s += W4[IDX4(i,j,k,r)];
        M4_int[(i*27+j)*729 + (k*27+l)] = (__int128)(27*W4[IDX4(i,j,k,l)] - s) * 10;
    }
    free(T4); free(W4);
    int64_t *L4 = malloc(729*729*sizeof(int64_t));
    FILE *f4 = fopen("certs/L4_int64.bin", "rb");
    if (!f4 || fread(L4, sizeof(int64_t), 729*729, f4) != 729*729) return 1;
    fclose(f4);
    rc |= check_gershgorin_i128("M4 (c4<=21)", 729, M4_int, (__int128)129140163LL, 21LL, 1LL, L4, 10000LL);
    free(M4_int); free(L4);

    // 3. Exact integer G5 (729 x 729):
    // Recall T5_mat = (2/9) * (P^{\otimes 5} T5_ord) where T5_ord[a,b,c,d,e] = c5({a,b,c,d,e}) (0 if repeats)!
    // With P27 = 27*I - J: M5_int = P27^{\otimes 5} T5_ord has exact factor 2 / (9 * 27^5) = 2 / 3^17!
    // Notice EVERY row of M5_int is divisible by 27^2? No, check G5_int = 4 * M5_int @ M5_int^T with denom = (3^17)^2 = den3!
    // Wait: M5_int has size 729 x 19683 -> 14.3M int64s = 114 MB! Computing M5_int and G5_int takes < 1s in C!
    int64_t *M5 = calloc(729ULL * 19683ULL, sizeof(int64_t));
    for (int ci=0;ci<nc;ci++) {
        // For each of 6 dropped vertices, add 1 to all 120 ordered 5-tuples of the remaining 5 vertices!
        for (int dr=0;dr<6;dr++) {
            int vs[5], nv=0;
            for (int k=0;k<6;k++) if (k!=dr) vs[nv++] = copies[ci][k];
            for (int a=0;a<5;a++) for (int b=0;b<5;b++) if (b!=a) {
                int r = vs[a]*27 + vs[b];
                for (int c=0;c<5;c++) if (c!=a && c!=b)
                for (int d=0;d<5;d++) if (d!=a && d!=b && d!=c)
                for (int e=0;e<5;e++) if (e!=a && e!=b && e!=c && e!=d)
                    M5[(size_t)r * 19683ULL + ((vs[c]*27 + vs[d])*27 + vs[e])] += 1;
            }
        }
    }
    // Project modes 0,1 (rows 27x27) and modes 2,3,4 (cols 27x27x27) in-place by P27 = 27*I - J!
    // Mode 0 (a in row a*27+b):
    for (int b=0;b<27;b++) for (int col=0;col<19683;col++) {
        int64_t s=0; for (int a=0;a<27;a++) s += M5[(size_t)(a*27+b)*19683 + col];
        for (int a=0;a<27;a++) M5[(size_t)(a*27+b)*19683 + col] = 27*M5[(size_t)(a*27+b)*19683 + col] - s;
    }
    // Mode 1 (b in row a*27+b):
    for (int a=0;a<27;a++) for (int col=0;col<19683;col++) {
        int64_t s=0; for (int b=0;b<27;b++) s += M5[(size_t)(a*27+b)*19683 + col];
        for (int b=0;b<27;b++) M5[(size_t)(a*27+b)*19683 + col] = 27*M5[(size_t)(a*27+b)*19683 + col] - s;
    }
    // Mode 2, 3, 4 (c, d, e in col (c*27+d)*27+e):
    for (int r=0;r<729;r++) {
        int64_t *row = M5 + (size_t)r * 19683ULL;
        for (int d=0;d<27;d++) for (int e=0;e<27;e++) {
            int64_t s=0; for (int c=0;c<27;c++) s += row[(c*27+d)*27+e];
            for (int c=0;c<27;c++) row[(c*27+d)*27+e] = 27*row[(c*27+d)*27+e] - s;
        }
        for (int c=0;c<27;c++) for (int e=0;e<27;e++) {
            int64_t s=0; for (int d=0;d<27;d++) s += row[(c*27+d)*27+e];
            for (int d=0;d<27;d++) row[(c*27+d)*27+e] = 27*row[(c*27+d)*27+e] - s;
        }
        for (int c=0;c<27;c++) for (int d=0;d<27;d++) {
            int64_t s=0; for (int e=0;e<27;e++) s += row[(c*27+d)*27+e];
            for (int e=0;e<27;e++) row[(c*27+d)*27+e] = 27*row[(c*27+d)*27+e] - s;
        }
    }
    // Note: M5 entries are divisible by 27? Check max entry before G5 = 4 * M5 @ M5^T:
    // Actually max entry of M5 ~ 27^5 * 4 ~ 5.7e7 -> square * 19683 ~ 6e19 -> fits easily in __int128!
    __int128 *G5_int = malloc(729*729*sizeof(__int128));
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i=0;i<729;i++) {
        const int64_t *ri = M5 + (size_t)i * 19683ULL;
        for (int j=i;j<729;j++) {
            const int64_t *rj = M5 + (size_t)j * 19683ULL;
            __int128 s = 0;
            for (int col=0;col<19683;col++) s += (__int128)ri[col] * (__int128)rj[col];
            G5_int[i*729 + j] = G5_int[j*729 + i] = s * 4;
        }
    }
    free(M5);
    int64_t *L5 = malloc(729*729*sizeof(int64_t));
    FILE *f5 = fopen("certs/L5_int64.bin", "rb");
    if (!f5 || fread(L5, sizeof(int64_t), 729*729, f5) != 729*729) return 1;
    fclose(f5);
    rc |= check_gershgorin_i128("G5 (c5<=205)", 729, G5_int, den3, 205LL*205LL, 1LL, L5, 1000LL);
    free(G5_int); free(L5);
    return rc;
}
