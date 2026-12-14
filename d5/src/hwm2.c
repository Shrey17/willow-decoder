// q02 hardware-model matcher: cycle-level software model with fixed-width integers.
// One shot = memory-basis detection events on nm vertices (layers 0..nl-1) and one integer weight (1..63) per edge.
// Sliding window (W layers held, C committed, far side open, g08's rule). Inside a window:
//   1. defect list (priority encoder over the window's vertices), at most KMAX get their own distance wave
//   2. boundary wave: synchronous Bellman-Ford from the boundary (spatial boundary edges and open far-side edges), at most H steps
//   3. one wave per listed defect, at most H steps (P waves run in parallel arrays)
//   4. groups: union of pairs with d(u,v) <= dB(u) + dB(v)
//   5. exact subset DP per group of size <= KC, greedy (global minimum first) otherwise
//   6. trace each chosen path by predecessor pointers; committed edges (lmin < base + C, or final window) flip the observable bit
//      and carry parity onto vertices at layer >= base + C.
// Distances are 10-bit saturating (INF = 1023). DP sums are 16-bit. Every choice is a deterministic priority rule.
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define INF 1023
#define MAXK 64
#define MAXV 512

typedef struct {
    int nm, ne;
    const int32_t *eu, *ev;     // ev = -1: spatial boundary edge
    const uint8_t *eL;
    const int32_t *lay;          // layer of each vertex
    const int32_t *astart, *aedge;  // adjacency CSR over vertices: edge ids
    int nl; const int32_t *lstart;
} G;

typedef struct { int W, C, H, KC, KMAX, P, FB; } Par;  // FB: fallback kind (0 greedy)

static inline int sat(int x) { return x > INF ? INF : x; }

// one synchronous Bellman-Ford wave on window layers [lo, hi). src = -1: boundary wave.
// open: far side (edges from layer hi-1 to hi) acts as boundary. Returns iterations used (until no change, at most H).
static int wave(const G *g, const uint8_t *w, int lo, int hi, int open, int src, int H, uint16_t *dist, int32_t *pred, uint16_t *tmp) {
    int v0 = g->lstart[lo], v1 = g->lstart[hi];  // vertex range of the window (vertices are sorted by layer)
    for (int v = v0; v < v1; v++) { dist[v] = INF; pred[v] = -1; }
    if (src >= 0) dist[src] = 0;
    int it;
    for (it = 1; it <= H; it++) {
        int changed = 0;
        for (int v = v0; v < v1; v++) tmp[v] = dist[v];
        for (int v = v0; v < v1; v++) {
            int best = tmp[v], bp = pred[v];
            for (int k = g->astart[v]; k < g->astart[v + 1]; k++) {
                int e = g->aedge[k]; int x = g->eu[e] == v ? g->ev[e] : g->eu[e];
                int cand;
                if (x < 0) { if (src >= 0) continue; cand = w[e]; }               // spatial boundary
                else {
                    int lx = g->lay[x];
                    if (lx < lo) continue;                                          // committed past
                    if (lx >= hi) { if (!open || src >= 0) continue; cand = w[e]; } // open far side
                    else { if (tmp[x] >= INF) continue; cand = sat(tmp[x] + w[e]); }
                }
                if (cand < best) { best = cand; bp = e; }
            }
            if (best < tmp[v]) { dist[v] = (uint16_t)best; pred[v] = bp; changed = 1; }
        }
        if (!changed) break;
    }
    return it > H ? H : it;  // cycles: iterations performed (the last one detects no change)
}

// statistics out: per-window cycles histogram etc.
typedef struct {
    int64_t windows, overflow_k, fallback_groups, groups, maxgroup_hist[MAXK + 1], k_hist[MAXK + 1];
    int64_t cyc_hist[4096]; int64_t hopcap_hits;
} Stats;
#define NPROF 7
static const int PP[NPROF] = {1, 2, 4, 4, 8, 4, 8}, QQ[NPROF] = {1, 4, 8, 16, 16, 1 << 20, 1 << 20}, TT[NPROF] = {1, 2, 4, 4, 8, 4, 8};  // Q = 2^20: pull form, one clock per event

int decode(int nshots, int nm, int ne, const int32_t *eu, const int32_t *ev, const uint8_t *eL, const int32_t *lay, int nl, const int32_t *lstart,
           const int32_t *astart, const int32_t *aedge, const uint8_t *syn_all, const uint8_t *w_all,
           int W, int C, int H, int KC, int KMAX, int P, uint8_t *out, int64_t *stats_out, int32_t *wincyc_max_out) {
    G g = {nm, ne, eu, ev, eL, lay, astart, aedge, nl, lstart};
    if (nm > MAXV * 16) return 1;
    uint8_t *syn = malloc(nm);
    uint16_t *dB = malloc(2 * nm), *tmp = malloc(2 * nm);
    int32_t *pB = malloc(4 * nm);
    uint16_t *dD = malloc(2 * (size_t)nm * MAXK); int32_t *pD = malloc(4 * (size_t)nm * MAXK);
    uint8_t *eflip = calloc(ne, 1);
    Stats st; memset(&st, 0, sizeof st); static int64_t stp[NPROF][4096]; memset(stp, 0, sizeof stp); int pcmax[NPROF] = {0};
    int32_t wcmax = 0;
    for (int s = 0; s < nshots; s++) {
        memcpy(syn, syn_all + (size_t)s * nm, nm);
        const uint8_t *w = w_all + (size_t)s * ne;
        int obs = 0, base = 0;
        while (1) {
            int fin = base + W >= nl; int hi = fin ? nl : base + W; int open = !fin; int commit_hi = fin ? nl : base + C;
            int cyc = 0; int pc[NPROF] = {0}; int wcl[MAXK * 4]; int nwc = 0; int dpw[MAXK * 8]; int ndp = 0; int hp[MAXK * 4]; int nhp = 0;
            // defects in layer order
            int def[MAXK * 4]; int k = 0;
            for (int v = lstart[base]; v < lstart[hi]; v++) if (syn[v]) { if (k < MAXK * 4) def[k++] = v; }
            cyc += k;  // priority encoder: one event per clock
            for (int z = 0; z < NPROF; z++) pc[z] += k;
            int kw = k < KMAX ? k : KMAX;  // events with their own wave
            if (k > KMAX) st.overflow_k++;
            st.k_hist[k > MAXK ? MAXK : k]++;
            // boundary wave
            { int bw = wave(&g, w, base, hi, open, -1, H, dB, pB, tmp); cyc += bw; for (int z = 0; z < NPROF; z++) pc[z] += bw; }
            // defect waves, P in parallel
            int wc[MAXK]; int wmax_round = 0;
            for (int i = 0; i < kw; i++) {
                wc[i] = wave(&g, w, base, hi, open, def[i], H, dD + (size_t)i * nm, pD + (size_t)i * nm, tmp); wcl[nwc++] = wc[i]; if (wc[i] >= H) st.hopcap_hits++;
                if (wc[i] > wmax_round) wmax_round = wc[i];
                if (i % P == P - 1 || i == kw - 1) { cyc += wmax_round; wmax_round = 0; }
            }
            // distances among events (symmetric; pairs among overflow events are unknown = INF)
            static uint16_t D[MAXK * 4][MAXK * 4]; static uint16_t B[MAXK * 4];
            int kk = k;
            for (int i = 0; i < kk; i++) {
                B[i] = dB[def[i]];
                for (int j = 0; j < kk; j++) {
                    int x = INF;
                    if (i < kw) x = dD[(size_t)i * nm + def[j]];
                    else if (j < kw) x = dD[(size_t)j * nm + def[i]];
                    D[i][j] = (uint16_t)x;
                }
            }
            // groups by union-find over admissible pairs
            int grp[MAXK * 4]; for (int i = 0; i < kk; i++) grp[i] = i;
            for (int i = 0; i < kk; i++) for (int j = i + 1; j < kk; j++) {
                int dij = D[i][j];
                if (dij < INF && dij <= B[i] + B[j]) {
                    int a = i, b = j; while (grp[a] != a) a = grp[a]; while (grp[b] != b) b = grp[b];
                    if (a != b) { if (a < b) grp[b] = a; else grp[a] = b; }
                }
            }
            cyc += kk;  // one row of comparisons per clock
            for (int z = 0; z < NPROF; z++) { pc[z] += kk; for (int a = 0; a < nwc; a += PP[z]) { int mx = 0; for (int b = a; b < a + PP[z] && b < nwc; b++) if (wcl[b] > mx) mx = wcl[b]; pc[z] += mx; } }
            int mate[MAXK * 4]; for (int i = 0; i < kk; i++) mate[i] = -2;
            int done[MAXK * 4]; memset(done, 0, sizeof(int) * kk);
            int maxg = 0;
            for (int r0 = 0; r0 < kk; r0++) {
                int root = r0; while (grp[root] != root) root = grp[root];
                if (done[root]) continue; done[root] = 1;
                int mem[MAXK * 4], m = 0;
                for (int i = 0; i < kk; i++) { int a = i; while (grp[a] != a) a = grp[a]; if (a == root) mem[m++] = i; }
                st.groups++; if (m > maxg) maxg = m;
                if (m == 1) { mate[mem[0]] = -1; cyc += 1; for (int z = 0; z < NPROF; z++) pc[z] += 1; continue; }
                for (int z = 0; z < NPROF; z++) pc[z] += m + 1;  // matching unit: start clock and one backtrack clock per event
                if (KC < 0) {  // banded DP over events in layer order (exact while every admissible pair is within BMAX positions)
                    int BM = -KC; if (BM > 20) BM = 20;
                    int last[MAXK * 4], reach = 0; int band_cut = 0;
                    for (int a = 0; a < m; a++) { last[a] = a; for (int b = a + 1; b < m; b++) { int dd = D[mem[a]][mem[b]]; if (dd < INF && dd <= B[mem[a]] + B[mem[b]]) last[a] = b; } }
                    static uint16_t fc[1 << 21], fn[1 << 21]; static int8_t chs[MAXK * 4][1 << 12];
                    // state before step t: bit k = event t+k already consumed; width BM+1
                    int NSmax = 1 << (BM + 1);
                    for (int M2 = 0; M2 < NSmax; M2++) fc[M2] = 65535; fc[0] = 0;
                    int cur_w = 1;  // number of mask bits in use before step t
                    for (int t = 0; t < m; t++) {
                        if (last[t] > reach) reach = last[t];
                        int lim = reach - t; if (lim > BM) { lim = BM; }
                        for (int b = t + 1; b < m; b++) { int dd = D[mem[t]][mem[b]]; if (dd < INF && dd <= B[mem[t]] + B[mem[b]] && b - t > BM) band_cut = 1; }
                        int nb = lim; // bits used after step: offsets 0..lim-1 (relative to t+1)
                        int NSn = 1 << nb; for (int M2 = 0; M2 < NSn; M2++) fn[M2] = 65535;
                        int NSc = 1 << cur_w;
                        cyc += NSc; for (int z = 0; z < NPROF; z++) pc[z] += (NSc + QQ[z] - 1) / QQ[z];
                        for (int M2 = 0; M2 < NSc; M2++) {
                            int fv = fc[M2]; if (fv >= 65535) continue;
                            if (M2 & 1) { int nm2 = M2 >> 1; if (nm2 < NSn && fv < fn[nm2]) { fn[nm2] = fv; if (nb <= 12) chs[t][nm2] = -1; } continue; }
                            int c0 = fv + B[mem[t]]; if (c0 > 65535) c0 = 65535;
                            int nm2 = M2 >> 1;
                            if (nm2 < NSn && c0 < fn[nm2]) { fn[nm2] = c0; if (nb <= 12) chs[t][nm2] = 0; }
                            for (int k = 1; k <= lim && t + k < m; k++) {
                                if (M2 >> k & 1) continue;
                                int dd = D[mem[t]][mem[t + k]]; if (!(dd < INF && dd <= B[mem[t]] + B[mem[t + k]])) continue;
                                int c = fv + dd; if (c > 65535) c = 65535;
                                int n2 = (M2 | (1 << k)) >> 1;
                                if (n2 < NSn && c < fn[n2]) { fn[n2] = c; if (nb <= 12) chs[t][n2] = (int8_t)k; }
                            }
                        }
                        for (int M2 = 0; M2 < NSn; M2++) fc[M2] = fn[M2];
                        for (int M2 = NSn; M2 < (1 << cur_w) && M2 < NSmax; M2++) fc[M2] = 65535;
                        cur_w = nb;
                    }
                    if (band_cut) st.fallback_groups++;
                    // backtrack from final state 0
                    int Mk = 0;
                    for (int t = m - 1; t >= 0; t--) {
                        int c = chs[t][Mk];
                        if (c == -1) { Mk = (Mk << 1) | 1; }
                        else if (c == 0) { mate[mem[t]] = -1; Mk = Mk << 1; }
                        else { mate[mem[t]] = mem[t + c]; mate[mem[t + c]] = mem[t]; Mk = (Mk << 1) & ~(1 << c); }
                    }
                } else if (m <= KC) {
                    int NS = 1 << m; static uint16_t f[1 << 22]; static int8_t ch[1 << 22];
                    f[0] = 0;
                    for (int S = 1; S < NS; S++) {
                        int i = __builtin_ctz(S); int R = S ^ (1 << i);
                        int best = f[R] + B[mem[i]]; if (best > 65535) best = 65535; int bc = -1;
                        for (int j = i + 1; j < m; j++) if (R >> j & 1) {
                            int c = f[R ^ (1 << j)] + D[mem[i]][mem[j]]; if (c > 65535) c = 65535;
                            if (c < best) { best = c; bc = j; }
                        }
                        f[S] = (uint16_t)(best > 65535 ? 65535 : best); ch[S] = (int8_t)bc;
                    }
                    cyc += NS - 1;  // one subset per clock, m comparators in parallel
                    int S = NS - 1;
                    while (S) { int i = __builtin_ctz(S); int j = ch[S]; if (j < 0) { mate[mem[i]] = -1; S ^= 1 << i; } else { mate[mem[i]] = mem[j]; mate[mem[j]] = mem[i]; S ^= (1 << i) | (1 << j); } }
                } else {
                    st.fallback_groups++;
                    int left = m; int un[MAXK * 4]; for (int a = 0; a < m; a++) un[a] = 1;
                    while (left > 0) {  // global minimum first: pairs, then boundary; ties to lowest index
                        int best = 1 << 30, bi = -1, bj = -1;
                        for (int a = 0; a < m; a++) if (un[a]) {
                            if (B[mem[a]] < best) { best = B[mem[a]]; bi = a; bj = -1; }
                            for (int b = a + 1; b < m; b++) if (un[b] && D[mem[a]][mem[b]] < best) { best = D[mem[a]][mem[b]]; bi = a; bj = b; }
                        }
                        if (bj < 0) { mate[mem[bi]] = -1; un[bi] = 0; left--; }
                        else { mate[mem[bi]] = mem[bj]; mate[mem[bj]] = mem[bi]; un[bi] = un[bj] = 0; left -= 2; }
                        cyc += 1;
                    }
                }
            }
            if (maxg > MAXK) maxg = MAXK; st.maxgroup_hist[maxg]++;
            // trace paths, XOR edge use
            int touched[4096]; int nt = 0;
            for (int i = 0; i < kk; i++) {
                if (mate[i] == -1) {   // boundary path from event i
                    int v = def[i]; int hops = 0;
                    while (v >= 0 && hops < 4 * H + 8) {
                        int e = pB[v]; if (e < 0) break;
                        if (!eflip[e] && nt < 4096) touched[nt++] = e; eflip[e] ^= 1; hops++;
                        int x = eu[e] == v ? ev[e] : eu[e];
                        if (x < 0 || lay[x] >= hi) break;
                        v = x;
                    }
                    cyc += hops; hp[nhp++] = hops;
                } else if (mate[i] > i) {
                    int j = mate[i]; int a = i, b = j;
                    if (a >= kw) { a = j; b = i; }  // the wave of the event that has one
                    const int32_t *pr = pD + (size_t)a * nm; int v = def[b]; int hops = 0;
                    while (v != def[a] && hops < 4 * H + 8) {
                        int e = pr[v]; if (e < 0) break;
                        if (!eflip[e] && nt < 4096) touched[nt++] = e; eflip[e] ^= 1; hops++;
                        v = eu[e] == v ? ev[e] : eu[e];
                    }
                    cyc += hops; hp[nhp++] = hops;
                }
            }
            for (int z = 0; z < NPROF; z++) for (int a = 0; a < nhp; a += TT[z]) { int mx = 0; for (int b = a; b < a + TT[z] && b < nhp; b++) if (hp[b] > mx) mx = hp[b]; pc[z] += mx; }
            for (int z = 0; z < NPROF; z++) { stp[z][pc[z] > 4095 ? 4095 : pc[z]]++; if (pc[z] > pcmax[z]) pcmax[z] = pc[z]; }
            // commit
            for (int t = 0; t < nt; t++) {
                int e = touched[t]; if (!eflip[e]) continue; eflip[e] = 0;
                int u = eu[e], x = ev[e];
                int lmin = lay[u], lmax = lay[u];
                if (x >= 0) { if (lay[x] < lmin) lmin = lay[x]; if (lay[x] > lmax) lmax = lay[x]; }
                if (lmax >= hi) continue;              // open far-side edge: never committed (lmin = hi-1 >= commit_hi)
                if (lmin < commit_hi) {
                    obs ^= eL[e];
                    if (!fin) { if (lay[u] >= commit_hi) syn[u] ^= 1; if (x >= 0 && lay[x] >= commit_hi) syn[x] ^= 1; }
                }
            }
            for (int t = 0; t < nt; t++) eflip[touched[t]] = 0;
            st.windows++;
            if (cyc > wcmax) wcmax = cyc;
            st.cyc_hist[cyc > 4095 ? 4095 : cyc]++;
            if (fin) break;
            base += C;
        }
        out[s] = (uint8_t)obs;
    }
    // stats layout: windows, overflow_k, fallback_groups, groups, k_hist[65], maxgroup_hist[65], cyc_hist[4096]
    stats_out[0] = st.windows; stats_out[1] = st.overflow_k; stats_out[2] = st.fallback_groups; stats_out[3] = st.groups;
    memcpy(stats_out + 4, st.k_hist, 8 * (MAXK + 1)); memcpy(stats_out + 4 + MAXK + 1, st.maxgroup_hist, 8 * (MAXK + 1));
    memcpy(stats_out + 4 + 2 * (MAXK + 1), st.cyc_hist, 8 * 4096);
    *wincyc_max_out = wcmax;
    stats_out[4 + 2 * (MAXK + 1) + 4096] = st.hopcap_hits;
    for (int z = 0; z < NPROF; z++) { memcpy(stats_out + 4 + 2 * (MAXK + 1) + 4097 + z * 4097, stp[z], 8 * 4096); stats_out[4 + 2 * (MAXK + 1) + 4097 + z * 4097 + 4096] = pcmax[z]; }
    free(syn); free(dB); free(tmp); free(pB); free(dD); free(pD); free(eflip);
    return 0;
}
