// Flooding min-sum belief propagation on a detector-error-model hypergraph, then per-edge matching weights.
// LLR convention: log(P(no error)/P(error)); positive = probably no error.
// Tanner edges are ordered by check: cstart[nc+1], evar[ne]. vstart[nv+1], vedge[ne] list each variable's Tanner edges.
// Memory-basis matching edges: mstart[nme+1], mvar[] = mechanisms (variables) that contain the edge.
// Snapshots: weights are written after snap[i] iterations (0 = priors only). snap must be increasing.
// qstep > 0 switches on fixed-point behaviour: priors, messages and output weights are multiples of qstep, |msg| <= qmax.
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

// Table of phi(x) = -log(tanh(x/2)) (its own inverse), linear interpolation: the standard hardware form of the sum-product check.
#define NT 16384
#define PHI_MAX 24.0f
static float PHI[NT + 2];
static int phi_ready = 0;
static void phi_init(void) {
    for (int i = 0; i <= NT + 1; i++) {
        double x = (double)i * PHI_MAX / NT;
        if (x < 1e-9) x = 1e-9;
        PHI[i] = (float)(-log(tanh(0.5 * x)));
    }
    phi_ready = 1;
}
static inline float phi(float x) {
    if (x >= PHI_MAX) return 0.f;
    if (x < 4 * PHI_MAX / NT) { if (x < 1e-9f) x = 1e-9f; return -logf(tanhf(0.5f * x)); }
    float f = x * (NT / PHI_MAX);
    int i = (int)f;
    return PHI[i] + (PHI[i + 1] - PHI[i]) * (f - i);
}

static inline float quant(float x, float step, float mx) {
    if (x > mx) x = mx;
    if (x < -mx) x = -mx;
    if (step > 0) x = step * roundf(x / step);
    return x;
}

int bp_weights(int nv, int nc, int ne, const int32_t *cstart, const int32_t *evar, const int32_t *vstart, const int32_t *vedge,
               const float *prior, int nshots, const uint8_t *syn, int nsnap, const int32_t *snap, float alpha, float qstep, float qmax,
               int nme, const int32_t *mstart, const int32_t *mvar, int comb, float wmin, float wmax, float *W, const float *cw, const int32_t *echeck) {
    float *v2c = malloc(sizeof(float) * ne), *c2v = malloc(sizeof(float) * ne), *post = malloc(sizeof(float) * nv), *pr = malloc(sizeof(float) * nv);
    if (!v2c || !c2v || !post || !pr) return 1;
    for (int v = 0; v < nv; v++) pr[v] = quant(prior[v], qstep, qmax);
    int maxit = snap[nsnap - 1];
    for (int s = 0; s < nshots; s++) {
        const uint8_t *sy = syn + (size_t)s * nc;
        for (int e = 0; e < ne; e++) v2c[e] = pr[evar[e]];
        int si = 0;
        for (int it = 0; it <= maxit; it++) {
            if (it == snap[si]) {
                if (it > 0 && cw) {
                    for (int v = 0; v < nv; v++) {
                        float sum = pr[v];
                        for (int k = vstart[v]; k < vstart[v + 1]; k++) sum += cw[echeck[vedge[k]]] * c2v[vedge[k]];
                        post[v] = sum;
                    }
                }
                const float *P = it == 0 ? pr : post;
                float *w = W + ((size_t)s * nsnap + si) * nme;
                for (int m = 0; m < nme; m++) {
                    float x;
                    if (comb != 1) {
                        float p = 0;
                        for (int k = mstart[m]; k < mstart[m + 1]; k++) {
                            float pj = 1.f / (1.f + expf(P[mvar[k]]));
                            p = p + pj - 2 * p * pj;
                        }
                        if (p < 1e-7f) p = 1e-7f;
                        if (p > 0.4999f) p = 0.4999f;
                        x = logf((1 - p) / p);
                    } else {
                        x = 1e9f;
                        for (int k = mstart[m]; k < mstart[m + 1]; k++) if (P[mvar[k]] < x) x = P[mvar[k]];
                    }
                    if (x < wmin) x = wmin;
                    if (x > wmax) x = wmax;
                    if (qstep > 0) x = qstep * roundf(x / qstep);
                    w[m] = x;
                }
                si++;
                if (si == nsnap) break;
            }
            if (comb == 3) {  // sum-product check update through the phi table (fast; hardware form)
                if (!phi_ready) phi_init();
                for (int c = 0; c < nc; c++) {
                    int a = cstart[c], b = cstart[c + 1], sg = sy[c];
                    float S = 0;
                    for (int e = a; e < b; e++) {
                        float x = v2c[e];
                        if (x < 0) { sg ^= 1; x = -x; }
                        float t = phi(x);
                        c2v[e] = t; S += t;
                    }
                    for (int e = a; e < b; e++) {
                        int sgn = sg ^ (v2c[e] < 0);
                        float mag = phi(S - c2v[e]) * alpha;
                        if (qstep > 0) mag = qstep * roundf(mag / qstep);
                        if (mag > qmax) mag = qmax;
                        c2v[e] = sgn ? -mag : mag;
                    }
                }
            } else if (comb == 2) {  // sum-product check update (exact tanh rule)
                for (int c = 0; c < nc; c++) {
                    int a = cstart[c], b = cstart[c + 1], sg = sy[c];
                    double prod = 1.0;
                    for (int e = a; e < b; e++) {
                        float x = v2c[e];
                        if (x < 0) { sg ^= 1; x = -x; }
                        float t = tanhf(0.5f * x);
                        if (t < 1e-6f) t = 1e-6f;
                        c2v[e] = t; prod *= t;
                    }
                    for (int e = a; e < b; e++) {
                        int sgn = sg ^ (v2c[e] < 0);
                        double y = prod / c2v[e];
                        if (y > 0.9999999) y = 0.9999999;
                        float mag = (float)log((1 + y) / (1 - y)) * alpha;
                        if (qstep > 0) mag = qstep * roundf(mag / qstep);
                        if (mag > qmax) mag = qmax;
                        c2v[e] = sgn ? -mag : mag;
                    }
                }
            } else
            for (int c = 0; c < nc; c++) {
                int a = cstart[c], b = cstart[c + 1], am = -1, sg = sy[c];
                float m1 = 1e30f, m2 = 1e30f;
                for (int e = a; e < b; e++) {
                    float x = v2c[e];
                    if (x < 0) { sg ^= 1; x = -x; }
                    if (x < m1) { m2 = m1; m1 = x; am = e; } else if (x < m2) m2 = x;
                }
                for (int e = a; e < b; e++) {
                    int sgn = sg ^ (v2c[e] < 0);
                    float mag = (e == am ? m2 : m1) * alpha;
                    if (qstep > 0) mag = qstep * floorf(mag / qstep);
                    if (mag > qmax) mag = qmax;
                    c2v[e] = sgn ? -mag : mag;
                }
            }
            for (int v = 0; v < nv; v++) {
                float sum = pr[v];
                for (int k = vstart[v]; k < vstart[v + 1]; k++) sum += c2v[vedge[k]];
                post[v] = sum;
                for (int k = vstart[v]; k < vstart[v + 1]; k++) {
                    float x = sum - c2v[vedge[k]];
                    if (x > qmax) x = qmax;
                    if (x < -qmax) x = -qmax;
                    v2c[vedge[k]] = x;
                }
            }
        }
    }
    free(v2c); free(c2v); free(post); free(pr);
    return 0;
}
