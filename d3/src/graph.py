"""Build the per-layer decoding-graph template for one (patch, basis) from Google's stored error model,
and the explicit sliding-window graph used by both the C model and the Verilog generator.
Reads the Willow recordings through common/wdata.py."""
import sys, os, json, math, collections
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "common"))
import wdata  # noqa: E402  (common/wdata.py: reads the Willow recordings)
E01 = wdata.DATA
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RL = "correlated_matching_decoder_with_rl_optimized_prior"


def layout(patch, basis, r):
    """detector index -> (kind, layer, stab). kind 0 = memory basis, 1 = other basis."""
    d = int(patch[1]); h = (d * d - 1) // 2
    dem = wdata.dem(patch, basis, r, RL)
    co = dem.get_detector_coordinates()
    nd = dem.num_detectors
    pos0 = {(co[i][0], co[i][1]): i for i in range(h)}
    opos = {}
    info = []
    for i in range(nd):
        c = co[i]
        if i < h: info.append((0, 0, i)); continue
        if i >= nd - h:
            xy = (c[-3], c[-2]); info.append((0, r, pos0[xy])); continue
        xy = (c[0], c[1]); t = int(c[2])
        if xy in pos0: info.append((0, t, pos0[xy]))
        else:
            if xy not in opos: opos[xy] = len(opos)
            info.append((1, t, opos[xy]))
    assert len(opos) == h
    cols = np.zeros((r + 1, h), dtype=np.int64); ocols = np.zeros((r + 1, h), dtype=np.int64) - 1
    for i, (k, t, s) in enumerate(info):
        if k == 0: cols[t, s] = i
        else: ocols[t, s] = i
    return dem, info, cols, ocols


def xor_p(a, b): return a * (1 - b) + b * (1 - a)


def template(patch, basis, r=30):
    """Bulk template: probabilities of every memory-basis edge, averaged over bulk layers.
    Returns dict with intra[(a,b)]=p, inter[(a,b)]=p (a at t, b at t+1), bnd[(a,L)]=p,
    and partner lists for the correlation boost: for each template edge key, list of (other-basis pattern, p_joint)."""
    d = int(patch[1]); h = (d * d - 1) // 2
    dem, info, cols, ocols = layout(patch, basis, r)
    lo, hi = 3, r - 3  # bulk layers used for averaging
    acc = collections.defaultdict(lambda: collections.defaultdict(float))  # key -> layer -> p
    oacc = collections.defaultdict(lambda: collections.defaultdict(float))  # other-basis edge marginals
    joint = collections.defaultdict(lambda: collections.defaultdict(float))  # (key, okey) -> layer -> p

    def key_of(comp_d, L):
        """comp_d: list of (layer, stab) of one basis. returns (key, base layer)"""
        if len(comp_d) == 1:
            (t, a), = comp_d; return ("b", a, int(L)), t
        (t1, a), (t2, b) = sorted(comp_d)
        if t1 == t2: return ("s", min(a, b), max(a, b)), t1
        assert t2 == t1 + 1, comp_d
        return ("t", a, b), t1

    for inst in dem.flattened():
        if inst.type != "error": continue
        p = inst.args_copy()[0]
        comps = [[[], False]]
        for t in inst.targets_copy():
            if t.is_separator(): comps.append([[], False])
            elif t.is_logical_observable_id(): comps[-1][1] = True
            else: comps[-1][0].append(t.val)
        mem, oth = [], []
        for dets, L in comps:
            kinds = {info[i][0] for i in dets}
            assert len(kinds) <= 1, "component mixes bases"
            if not dets: continue
            k, t0 = key_of([(info[i][1], info[i][2]) for i in dets], L)
            if kinds == {0}: mem.append((k, t0))
            else:
                assert not L
                oth.append((k, t0))
        for k, t0 in mem: acc[k][t0] = xor_p(acc[k][t0], p)
        for k, t0 in oth: oacc[k][t0] = xor_p(oacc[k][t0], p)
        for k, t0 in mem:
            for ok, ot0 in oth:
                joint[(k, ok, ot0 - t0)][t0] = xor_p(joint[(k, ok, ot0 - t0)][t0], p)
    def bulk(m):
        v = [m[t] for t in range(lo, hi) if t in m]
        return float(np.mean(v)) if v else None
    T = {"patch": patch, "basis": basis, "d": d, "h": h, "edges": [], "partners": []}
    for k in sorted(acc):
        p = bulk(acc[k])
        if p is None: continue
        T["edges"].append({"kind": k[0], "a": k[1], "b": k[2], "p": p})
    omarg = {k: bulk(m) for k, m in oacc.items()}
    for (k, ok, dt) in sorted(joint):
        pj = bulk(joint[(k, ok, dt)])
        if pj is None or omarg.get(ok) is None: continue
        T["partners"].append({"k": list(k), "ok": list(ok), "dt": dt, "pj": pj, "po": omarg[ok]})
    # spread of probabilities over bulk layers (time-invariance check)
    sp = []
    for k in acc:
        v = [acc[k][t] for t in range(lo, hi) if t in acc[k]]
        if len(v) > 3 and np.mean(v) > 1e-3: sp.append(np.std(v) / np.mean(v))
    T["time_spread_median"] = float(np.median(sp)) if sp else None
    return T


CLASSES = ["time", "space", "diag", "bnd"]
def edge_class(e):
    if e["kind"] == "b": return "bnd"
    if e["kind"] == "s": return "space"
    return "time" if e["a"] == e["b"] else "diag"


def window_graph(T, W, C, scale, cls_scale=None, capmax=15, pmin=0.0, boost=None):
    """Explicit window graph. Vertex v = layer*h + stab. Edge list in a fixed order; ports sorted by edge index.
    cap = clamp(round(scale * cls * ln((1-p)/p)), 1, capmax). Edges with p < pmin are dropped.
    boost: None or dict {(kind,a,b): (weak cap, strong cap)} -> capacities used when the weak / strong correlation bit is set
    (never above the base capacity; strong never above weak)."""
    h = T["h"]; cls_scale = cls_scale or {}
    tm = []
    for i, e in enumerate(T["edges"]):
        if e["p"] < pmin: continue
        w = math.log((1 - e["p"]) / e["p"]) * scale * cls_scale.get(edge_class(e), 1.0)
        cap = int(min(capmax, max(1, round(w))))
        tm.append((e["kind"], e["a"], e["b"], cap, i))
    G = {"h": h, "W": W, "C": C, "N": W * h, "eu": [], "ev": [], "cap": [], "L": [], "fut": [], "lmin": [], "lmax": [],
         "tmpl": [], "caplo": [], "caplo2": []}
    tcap = {}
    for kind, a, b, cap, i in tm:
        if kind == "t" and a == b: tcap[a] = cap
    def add(u, v, cap, L, fut, lmin, lmax, ti):
        G["eu"].append(u); G["ev"].append(v); G["cap"].append(cap); G["L"].append(L); G["fut"].append(fut)
        G["lmin"].append(lmin); G["lmax"].append(lmax); G["tmpl"].append(ti)
        key = None if ti < 0 else (T["edges"][ti]["kind"], T["edges"][ti]["a"], T["edges"][ti]["b"])
        lo, hi = (boost.get(key, (None, None)) if (boost and key) else (None, None))
        lo = cap if lo is None else min(cap, lo); hi = lo if hi is None else min(lo, hi)
        G["caplo"].append(lo); G["caplo2"].append(hi)
    for t in range(W):
        for kind, a, b, cap, i in tm:
            if kind == "s": add(t * h + a, t * h + b, cap, 0, 0, t, t, i)
            elif kind == "b": add(t * h + a, -1, cap, b, 0, t, t, i)
            elif kind == "t" and t + 1 < W: add(t * h + a, (t + 1) * h + b, cap, 0, 0, t, t + 1, i)
    for s in range(h):  # open future boundary on the last layer
        add((W - 1) * h + s, -1, tcap.get(s, capmax), 0, 1, W - 1, W - 1, -1)
    E = len(G["eu"]); G["E"] = E
    ports = [[] for _ in range(G["N"])]
    for e in range(E):
        ports[G["eu"][e]].append(e)
        if G["ev"][e] >= 0: ports[G["ev"][e]].append(e)
    G["ports"] = ports
    G["maxdeg"] = max(len(p) for p in ports)
    G["ntmpl"] = len(T["edges"])
    return G


if __name__ == "__main__":
    for patch, basis in [("d3_at_q4_5", "Z"), ("d5_at_q6_5", "X"), ("d7_at_q6_7", "X")]:
        T = template(patch, basis)
        cc = collections.Counter(edge_class(e) for e in T["edges"])
        ps = sorted(e["p"] for e in T["edges"])
        print(patch, basis, "edges", len(T["edges"]), dict(cc), "partners", len(T["partners"]), "spread", T["time_spread_median"])
        print("  p quantiles", [round(ps[int(q * (len(ps) - 1))], 5) for q in (0, .1, .25, .5, .75, .9, 1)])
        G = window_graph(T, 2 * T["d"], T["d"], 1.0)
        print("  window N", G["N"], "E", G["E"], "maxdeg", G["maxdeg"], "caps", collections.Counter(G["cap"]).most_common(8))
        G = window_graph(T, 2 * T["d"], T["d"], 1.0, pmin=1e-3)
        print("  pmin 1e-3: E", G["E"], "maxdeg", G["maxdeg"])
