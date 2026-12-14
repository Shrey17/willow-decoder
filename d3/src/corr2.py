"""Rule R1: one-pass correlation weights from a posterior, still plain logic on raw other-basis bits.

For a memory-basis edge e with probability p_e, Google's model lists joint mechanisms that fire e together with an other-basis
pattern q (one or two detectors) with probability pj_q. Let f_q be how often pattern q is seen firing (all its raw bits set),
measured on the TUNING shots. Then, given the raw bits of this shot,

    p(e) = [p_e - gamma * sum_q pj_q]  +  alpha * sum_{q fired} min(cap, pj_q / f_q)

so a fired partner pattern lowers the weight (as in g01) and the absence of every partner raises it a little (new: two-sided).
The weight is a small table indexed by the fired bits of the K strongest patterns of the edge."""
import sys, os, math, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import graph

def patterns(T, mode=2):
    """{template edge index: {pattern: summed pj}}; pattern = tuple of (layer offset, other-basis stabiliser)."""
    keyidx = {(e["kind"], e["a"], e["b"]): i for i, e in enumerate(T["edges"])}; out = {}
    for p in T["partners"]:
        k = tuple(p["k"]); ok = p["ok"]; dt = p["dt"]
        if k not in keyidx: continue
        if ok[0] == "b":
            if mode < 2: continue
            pat = ((dt, ok[1]),)
        elif ok[0] == "s": pat = ((dt, ok[1]), (dt, ok[2]))
        else: pat = ((dt, ok[1]), (dt + 1, ok[2]))
        d = out.setdefault(keyidx[k], {}); d[pat] = d.get(pat, 0.0) + p["pj"]
    return out

def fired(oth, pat):
    n, nl, h = oth.shape; pad = np.zeros((n, nl + 4, h), dtype=np.uint8); pad[:, 1:nl + 1] = oth; f = None
    for dl, st in pat:
        x = pad[:, 1 + dl:1 + dl + nl, st]; f = x if f is None else (f & x)
    return f

def frequencies(T, oth_list, mode=2):
    """f_q on tuning shots: fraction of (shot, layer) where the pattern fires."""
    pats = sorted({pat for d in patterns(T, mode).values() for pat in d}); s = {p: 0.0 for p in pats}; tot = 0
    for oth in oth_list:
        n, nl, h = oth.shape; tot += n * nl
        for p in pats: s[p] += float(fired(oth, p).sum())
    return {p: s[p] / tot for p in pats}

def tables(T, freq, R):
    """{ti: (list of patterns (strongest first), weight table of size 2^k)}; and base weights for edges without patterns."""
    out = {}; P = patterns(T, R.get("mode", 2))
    cls = {"time": R["c_time"], "space": R["c_space"], "diag": R["c_diag"], "bnd": R["c_bnd"]}
    def wt(p, e): 
        p = min(max(p, 1e-6), 0.49)
        return int(min(R.get("capmax", 63), max(1, round(R["scale"] * cls[graph.edge_class(e)] * math.log((1 - p) / p)))))
    for ti, e in enumerate(T["edges"]):
        pp = P.get(ti, {}); post = sorted(((min(R["cap"], pj / max(freq[q], 1e-9)), q, pj) for q, pj in pp.items()), reverse=True)
        keep = [(r, q) for r, q, pj in post if r >= R["rmin"]][:R["K"]]
        # optional refinements (default 1.0 = the plain rule): a_single scales the evidence of one-detector patterns, g_<class> scales
        # gamma for one edge class, comb < 1 makes several fired patterns add less than linearly (they often share one cause).
        g = R["gamma"] * R.get("g_" + graph.edge_class(e), 1.0); a1 = R.get("a_single", 1.0); comb = R.get("comb", 1.0)
        ppure = max(e["p"] - g * sum(pp.values()), R.get("pfloor", 0.25) * e["p"])
        def ev(c):
            v = sorted(((a1 if len(q) == 1 else 1.0) * r for b, (r, q) in enumerate(keep) if c >> b & 1), reverse=True)
            return sum(x * comb ** i for i, x in enumerate(v))
        tab = [wt(ppure + R["alpha"] * ev(c), e) for c in range(1 << len(keep))]
        out[ti] = ([q for r, q in keep], tab)
    return out

def weights(T, tabs, oth):
    """uint8 [n, nl, ntmpl]: the weight of every template edge in every layer of every shot."""
    n, nl, h = oth.shape; out = np.zeros((n, nl, len(T["edges"])), dtype=np.uint8)
    for ti, (pats, tab) in tabs.items():
        c = np.zeros((n, nl), dtype=np.int64)
        for b, q in enumerate(pats): c |= fired(oth, q).astype(np.int64) << b
        out[:, :, ti] = np.asarray(tab, dtype=np.uint8)[c]
    return out
