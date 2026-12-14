// Bit-accurate software model of the streaming exact matcher ("trellis matcher").
//
// Minimum-weight matching of the defects of one basis equals the minimum-weight set of edges whose end-point parities equal the
// defect bits. For a decoding graph whose edges join only vertices of the same layer or of adjacent layers, that minimum can be
// found exactly by a dynamic programme that sweeps the layers once: the state is the parity collected so far on the vertices that
// still have unprocessed edges, each state keeps the cheapest way to reach it and the logical parity of that way.
//
// One "step" = one edge of the per-layer template applied to every live state (an add-compare-select per pair of states), or the
// closing of one vertex (keep the states whose parity on that vertex equals its detection bit). The generated Verilog evaluates all
// steps of a layer as combinational logic and registers the 2^h surviving states once per layer, so one clock cycle = one round.
//
// Costs are kept modulo 2^BITS and compared by the sign of their difference (as in Viterbi decoders); exact as long as the spread
// of live costs stays below 2^(BITS-1).
#include <stdint.h>
#include <string.h>
#ifndef BITS
#define BITS 12
#endif
#define CMASK ((1u << BITS) - 1u)
#define CSIGN (1u << (BITS - 1))

typedef struct {
    int h, nsteps, nfinal;                 // stabilisers per layer; steps per layer; steps run on the last layer of a shot
    const int32_t *kind, *a, *ti, *L, *w0, *w1, *w2, *pstart, *p0, *p1, *ptype;
} prog_t;
// kind 0: edge step. pairs (p0,p1): ptype 0 = both states live (two add-compare-selects), ptype 1 = p1 is created from p0.
// kind 1: close vertex a. pairs (p0,p1): p0 := (detection bit of a) ? p1 : p0.

// wmode 0: lev holds correlation levels 0/1/2 that select w0/w1/w2. wmode 1: lev holds the edge weight itself (rule R1).
int trellis(const prog_t *g, const uint8_t *dets, const uint8_t *lev, int ntmpl, int n, int nl, uint8_t *pred, int init_big, int wmode) {
    int h = g->h, H = 1 << h;
    static uint32_t c[1 << 16]; static uint8_t o[1 << 16];
    if (2 * h > 16) return -1;
    for (int i = 0; i < n; i++) {
        const uint8_t *D = dets + (size_t)i * nl * h;
        for (int x = 0; x < H; x++) { c[x] = x ? (uint32_t)init_big : 0; o[x] = 0; }
        for (int t = 0; t < nl; t++) {
            const uint8_t *d = D + (size_t)t * h;
            const uint8_t *lv = lev ? lev + ((size_t)i * nl + t) * ntmpl : 0;
            int ns = (t == nl - 1) ? g->nfinal : g->nsteps;
            for (int s = 0; s < ns; s++) {
                int b = g->pstart[s], e = g->pstart[s + 1];
                if (g->kind[s] == 0) {
                    int l = (lv && g->ti[s] >= 0) ? lv[g->ti[s]] : 0;
                    uint32_t w = (uint32_t)(l == 2 ? g->w2[s] : l == 1 ? g->w1[s] : g->w0[s]);
                    if (wmode && lv && g->ti[s] >= 0) w = lv[g->ti[s]];
                    uint8_t L = (uint8_t)g->L[s];
                    for (int k = b; k < e; k++) {
                        int s0 = g->p0[k], s1 = g->p1[k];
                        uint32_t a0 = c[s0], a1 = c[s1]; uint8_t o0 = o[s0], o1 = o[s1];
                        if (g->ptype[k]) { c[s1] = (a0 + w) & CMASK; o[s1] = o0 ^ L; continue; }
                        if (((a1 + w - a0) & CMASK) & CSIGN) { c[s0] = (a1 + w) & CMASK; o[s0] = o1 ^ L; }
                        if (((a0 + w - a1) & CMASK) & CSIGN) { c[s1] = (a0 + w) & CMASK; o[s1] = o0 ^ L; }
                    }
                } else if (d[g->a[s]]) {
                    for (int k = b; k < e; k++) { c[g->p0[k]] = c[g->p1[k]]; o[g->p0[k]] = o[g->p1[k]]; }
                }
            }
            if (t == nl - 1) { int x = 0; for (int k = 0; k < h; k++) x |= d[k] << k; pred[i] = o[x]; }
            else for (int x = 0; x < H; x++) { c[x] = c[x << h]; o[x] = o[x << h]; }
        }
    }
    return 0;
}

// Same sweep with sums of probabilities instead of minima: the exact maximum-likelihood decision for the same single-basis graph
// and the same per-shot edge probabilities. Software only (floating point); shows what a "soft" version of the hardware could reach.
// q0/q1/q2: edge probability for correlation level 0/1/2. State index = 2*state + logical bit.
// qtab (optional): if given, lev holds the edge weight itself (rule R1) and the edge probability is qtab[weight].
int trellis_ml(const prog_t *g, const double *q0, const double *q1, const double *q2, const uint8_t *dets, const uint8_t *lev, int ntmpl,
               int n, int nl, uint8_t *pred, const double *qtab) {
    int h = g->h, H = 1 << h;
    static double c[1 << 17];
    if (2 * h > 16) return -1;
    for (int i = 0; i < n; i++) {
        const uint8_t *D = dets + (size_t)i * nl * h;
        for (int x = 0; x < 2 * H; x++) c[x] = 0; c[0] = 1.0;
        for (int t = 0; t < nl; t++) {
            const uint8_t *d = D + (size_t)t * h;
            const uint8_t *lv = lev ? lev + ((size_t)i * nl + t) * ntmpl : 0;
            int ns = (t == nl - 1) ? g->nfinal : g->nsteps;
            for (int s = 0; s < ns; s++) {
                int b = g->pstart[s], e = g->pstart[s + 1];
                if (g->kind[s] == 0) {
                    int l = (lv && g->ti[s] >= 0) ? lv[g->ti[s]] : 0;
                    double p = l == 2 ? q2[s] : l == 1 ? q1[s] : q0[s];
                    if (qtab && lv && g->ti[s] >= 0) p = qtab[lv[g->ti[s]]];
                    double np = 1.0 - p; int L = g->L[s];
                    for (int k = b; k < e; k++) {
                        int s0 = g->p0[k], s1 = g->p1[k];
                        double a00 = c[2 * s0], a01 = c[2 * s0 + 1], a10 = c[2 * s1], a11 = c[2 * s1 + 1];
                        if (g->ptype[k]) { a10 = 0; a11 = 0; }
                        c[2 * s0] = a00 * np + (L ? a11 : a10) * p; c[2 * s0 + 1] = a01 * np + (L ? a10 : a11) * p;
                        c[2 * s1] = a10 * np + (L ? a01 : a00) * p; c[2 * s1 + 1] = a11 * np + (L ? a00 : a01) * p;
                    }
                } else if (d[g->a[s]]) {
                    for (int k = b; k < e; k++) { c[2 * g->p0[k]] = c[2 * g->p1[k]]; c[2 * g->p0[k] + 1] = c[2 * g->p1[k] + 1]; }
                }
            }
            if (t == nl - 1) { int x = 0; for (int k = 0; k < h; k++) x |= d[k] << k; pred[i] = c[2 * x + 1] > c[2 * x]; }
            else {
                double tot = 0;
                for (int x = 0; x < H; x++) { c[2 * x] = c[2 * (x << h)]; c[2 * x + 1] = c[2 * (x << h) + 1]; tot += c[2 * x] + c[2 * x + 1]; }
                if (tot > 0) for (int x = 0; x < 2 * H; x++) c[x] /= tot;
            }
        }
    }
    return 0;
}
