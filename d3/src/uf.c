// Bit-accurate software model of the sliding-window cluster-growth (union-find) decoder.
// The automaton below is exactly what the generated Verilog does, one clock cycle per "cyc++".
#include <stdint.h>
#include <string.h>
#include <stdlib.h>

#define MAXN 2048    /* g08: raised from 512 / 4096 so that a whole shot can be one window in the cluster analysis */
#define MAXE 16384
#define MAXP 16

typedef struct {
    int N, E, h, W, C, T;            // vertices, edges, stabilisers per layer, window layers, commit layers, cycle budget
    const int32_t *eu, *ev, *cap, *caplo, *caplo2, *L, *fut, *lmin, *lmax, *tmpl;
    const int32_t *pstart, *pedge;   // CSR ports per vertex (sorted by edge index)
} graph_t;

// mode 0: control decided combinationally in the same cycle (clock cycles = steps).
// mode 1: "registered control" variant: the chip-wide changed / any-odd / new-full signals are registered before use.
//         Predictions and the step count are identical to mode 0; only the number of clock cycles differs.
static int g_mode = 0;
void set_mode(int m) { g_mode = m; }
// g08 addition (analysis only): if set, the fully-grown flag of every edge is copied out at the end of a shot decoded as ONE window.
// g08 addition: weight mode 1 = the per-shot byte for an edge is its capacity itself (rule R1) instead of a level 0/1/2.
static int g_wmode = 0;
void set_wmode(int m) { g_wmode = m; }
static uint8_t *g_fullout = 0;
void set_fullout(uint8_t *p) { g_fullout = p; }
// state
static int deg[MAXN], pe[MAXN][MAXP], pn[MAXN][MAXP], ppeer[MAXN][MAXP];

static void build(const graph_t *g) {
    for (int v = 0; v < g->N; v++) {
        deg[v] = g->pstart[v + 1] - g->pstart[v];
        for (int k = 0; k < deg[v]; k++) {
            int e = g->pedge[g->pstart[v] + k];
            pe[v][k] = e;
            pn[v][k] = (g->ev[e] < 0) ? -1 : (g->eu[e] == v ? g->ev[e] : g->eu[e]);
        }
    }
    for (int v = 0; v < g->N; v++)
        for (int k = 0; k < deg[v]; k++) {
            int u = pn[v][k]; ppeer[v][k] = -1;
            if (u < 0) continue;
            for (int j = 0; j < deg[u]; j++) if (pe[u][j] == pe[v][k]) ppeer[v][k] = j;
        }
}

// Decode n shots. dets: [n][nl][h] bytes (0/1). boost: NULL or [n][nl][ntmpl] bytes.
// pred[n]: predicted observable flip. cyc_hist[T+2]: histogram of clock cycles per window. stats: [0]=windows, [1]=windows hitting budget,
// [2]=windows with unresolved odd cluster at the end.
int decode2(const graph_t *g, const uint8_t *dets, const uint8_t *boost, int ntmpl, int n, int nl,
           uint8_t *pred, uint64_t *cyc_hist, uint64_t *stats, uint32_t *shot_cyc) {
    int N = g->N, E = g->E, h = g->h, W = g->W, C = g->C, T = g->T;
    if (N > MAXN || E > MAXE) return -1;
    build(g);
    static int root[MAXN], par[MAXN], nroot[MAXN], npar[MAXN], capsel[MAXE], gr[MAXE];
    static uint8_t def[MAXN], s[MAXN], odd[MAXN], ns[MAXN], nodd[MAXN], full[MAXE], en[MAXE], carry[64], ncarry[64];
    for (int i = 0; i < n; i++) {
        const uint8_t *D = dets + (size_t)i * nl * h;
        const uint8_t *B = boost ? boost + (size_t)i * nl * ntmpl : NULL;
        int obs = 0; memset(carry, 0, sizeof carry);
        if (shot_cyc) shot_cyc[i] = 0;
        for (int base = 0;; base += C) {
            int final = (base + W >= nl);
            int nvalid = final ? nl - base : W;
            // LOAD
            for (int v = 0; v < N; v++) {
                int t = v / h, st = v % h;
                def[v] = (t < nvalid) ? (D[(base + t) * h + st] ^ (t == 0 ? carry[st] : 0)) : 0;
                root[v] = v + 1; par[v] = MAXP; s[v] = def[v]; odd[v] = def[v];
            }
            for (int e = 0; e < E; e++) {
                en[e] = (g->lmax[e] < nvalid) && !(g->fut[e] && final);
                gr[e] = 0; full[e] = 0;
                int lo = 0;
                if (B && g->tmpl[e] >= 0) lo = B[(base + g->lmin[e]) * ntmpl + g->tmpl[e]];
                capsel[e] = (lo == 2) ? g->caplo2[e] : lo ? g->caplo[e] : g->cap[e];
                if (g_wmode && B && g->tmpl[e] >= 0) capsel[e] = lo;
            }
            int cyc = 1, clk = 1, settling = 0;
            // RUN: one clock cycle per iteration. cyc counts steps (state-changing settle updates and growth steps) and is
            // what the budget T limits. clk counts clock cycles. In mode 0 they are equal.
            for (;;) {
                if (cyc >= T) break;
                int changed = 0, any = 0, newfull = 0;
                if (g_mode == 0 || settling) {
                    for (int v = 0; v < N; v++) {
                        int cand = root[v], cp = par[v], sx = def[v];
                        for (int k = 0; k < deg[v]; k++) {
                            int e = pe[v][k];
                            if (!full[e]) continue;
                            int u = pn[v][k];
                            int nr = (u < 0) ? 0 : root[u];
                            if (nr < cand) { cand = nr; cp = k; }
                            if (u >= 0 && par[u] == ppeer[v][k]) sx ^= s[u];
                        }
                        int ox;
                        if (root[v] == 0) ox = 0;
                        else if (par[v] == MAXP) ox = s[v];
                        else { int u = pn[v][par[v]]; ox = (u < 0) ? 0 : odd[u]; }
                        nroot[v] = cand; npar[v] = cp; ns[v] = sx; nodd[v] = ox;
                        if (cand != root[v] || cp != par[v] || sx != s[v] || ox != odd[v]) changed = 1;
                    }
                    if (changed) {
                        memcpy(root, nroot, sizeof(int) * N); memcpy(par, npar, sizeof(int) * N);
                        memcpy(s, ns, N); memcpy(odd, nodd, N);
                        cyc++; clk++; settling = 1; continue;
                    }
                    if (g_mode == 1) { settling = 0; clk++; continue; }  // the cycle that only discovers "nothing changed"
                }
                for (int v = 0; v < N; v++) any |= odd[v];
                if (!any) break;
                for (int e = 0; e < E; e++) {  // GROW
                    if (!en[e]) continue;
                    int inc = odd[g->eu[e]] + (g->ev[e] >= 0 ? odd[g->ev[e]] : 0);
                    int x = gr[e] + inc; if (x > capsel[e]) x = capsel[e];
                    int f = (x >= capsel[e]); if (f && !full[e]) newfull = 1;
                    gr[e] = x; full[e] = f;
                }
                cyc++; clk++; settling = newfull;
            }
            // COMMIT
            if (g_fullout && final && base == 0) memcpy(g_fullout + (size_t)i * E, full, E);
            cyc++; clk++;
            memset(ncarry, 0, sizeof ncarry);
            int unres = 0;
            for (int v = 0; v < N; v++) {
                if (par[v] == MAXP) { if (s[v] && root[v] != 0) unres = 1; continue; }
                if (!s[v]) continue;
                int e = pe[v][par[v]];
                if (final || g->lmin[e] < C) {
                    obs ^= g->L[e];
                    if (!final) {
                        int u = pn[v][par[v]];
                        if (v / h >= C) ncarry[v % h] ^= 1;
                        if (u >= 0 && u / h >= C) ncarry[u % h] ^= 1;
                    }
                }
            }
            memcpy(carry, ncarry, sizeof carry);
            if (cyc_hist) cyc_hist[clk > 2 * T + 3 ? 2 * T + 3 : clk]++;
            if (shot_cyc) shot_cyc[i] += clk;
            if (stats) { stats[0]++; if (cyc >= T) stats[1]++; stats[2] += unres; }
            if (final) break;
        }
        pred[i] = (uint8_t)obs;
    }
    return 0;
}

int decode(const graph_t *g, const uint8_t *dets, const uint8_t *boost, int ntmpl, int n, int nl,
           uint8_t *pred, uint64_t *cyc_hist, uint64_t *stats) {
    return decode2(g, dets, boost, ntmpl, n, nl, pred, cyc_hist, stats, 0);
}
