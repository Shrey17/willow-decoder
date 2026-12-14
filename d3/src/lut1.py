"""One-iteration belief-propagation weights as lookup tables (d20's rule) for g08's trellis template at distance 3.

For memory-basis template edge e (key, at a bulk base layer tb of the 30-cycle model):
  mechanisms J_e = DEM error mechanisms whose memory-basis component is e.
  For j in J_e and every OTHER-basis detector c of j: message m_cj = alpha * phi( sum_{j' in N(c), j' != j} phi(prior_j') ),
  sign negative if c's raw detection bit is 1.  post_j = prior_j + sum_c (+/-) m_cj   (memory-basis messages left out, beta = 0).
  p_e = XOR-combination of sigmoid(-post_j) over J_e.   w_e = ln((1 - p_e) / p_e), clipped to [wmin, wmax].
  Integer weight = clamp(round(scale * cls[class] * w_e), 1, capmax).
The inputs of e's table are the other-basis detectors touched by J_e, as (layer offset from tb, stabiliser), so the result has the
same form as g08's rule R1 tables: {ti: (list of single-detector patterns, table of 2^k integer weights)}."""
import sys, os, math, itertools, functools, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import graph


def phi(x):
    x = max(x, 1e-12)
    if x > 40: return 2 * math.exp(-x)
    return -math.log(math.tanh(0.5 * x))


@functools.lru_cache(maxsize=64)
def mechanisms(patch, basis, r=30):
    """List of (p, detectors (frozenset of DEM ids), memory keys [(key, base layer)], other-basis comps?) and the layout info."""
    dem, info, cols, ocols = graph.layout(patch, basis, r)
    def key_of(comp_d, L):
        if len(comp_d) == 1:
            (t, a), = comp_d; return ("b", a, int(L)), t
        (t1, a), (t2, b) = sorted(comp_d)
        if t1 == t2: return ("s", min(a, b), max(a, b)), t1
        assert t2 == t1 + 1, comp_d
        return ("t", a, b), t1
    out = []
    for inst in dem.flattened():
        if inst.type != "error": continue
        p = inst.args_copy()[0]
        comps = [[[], False]]
        for t in inst.targets_copy():
            if t.is_separator(): comps.append([[], False])
            elif t.is_logical_observable_id(): comps[-1][1] = not comps[-1][1]
            else: comps[-1][0].append(t.val)
        alld = set(); mem = []; has_oth = False
        for dets, L in comps:
            for x in dets: alld ^= {x}
            if not dets: continue
            kinds = {info[i][0] for i in dets}
            assert len(kinds) == 1
            if kinds == {0}: mem.append(key_of([(info[i][1], info[i][2]) for i in dets], L))
            else: has_oth = True
        if not alld: continue
        out.append((p, frozenset(alld), mem, has_oth))
    return out, info


def build(patch, basis, R, tb=15, r=30):
    """Returns (tabs {ti: (patterns, table)}, stats). R: alpha, scale, hs, capmax, wmin, wmax, c_time, c_space, c_diag, c_bnd."""
    T = graph.template(patch, basis)
    mech, info = mechanisms(patch, basis, r)
    alpha = R.get("alpha", 0.8); hs = R.get("hs", 1.0)
    P = []
    for p, ds, mem, ho in mech:
        q = p * hs if (mem and ho) else p
        P.append(min(max(q, 1e-9), 0.45))
    prior = [math.log((1 - q) / q) for q in P]
    nbr = {}
    for j, (p, ds, mem, ho) in enumerate(mech):
        for c in ds: nbr.setdefault(c, []).append(j)
    phis = {c: sum(phi(prior[j]) for j in js) for c, js in nbr.items()}
    def msg(c, j): return alpha * phi(max(phis[c] - phi(prior[j]), 1e-12))
    # memory key at base layer tb -> mechanisms
    bykey = {}
    for j, (p, ds, mem, ho) in enumerate(mech):
        for k, t0 in mem:
            if t0 == tb: bykey.setdefault(k, []).append(j)
    cls = {"time": R.get("c_time", 1.0), "space": R.get("c_space", 1.0), "diag": R.get("c_diag", 1.0), "bnd": R.get("c_bnd", 1.0)}
    wmin, wmax, capmax, scale = R.get("wmin", 0.05), R.get("wmax", 25.0), R.get("capmax", 63), R["scale"]
    tabs = {}; nin = []; fl = {}
    for ti, e in enumerate(T["edges"]):
        k = (e["kind"], e["a"], e["b"]); js = bykey.get(k, [])
        assert js, ("template edge without mechanisms at the base layer", k)
        ins = sorted({c for j in js for c in mech[j][1] if info[c][0] == 1}, key=lambda c: (info[c][1], info[c][2]))
        pats = [((info[c][1] - tb, info[c][2]),) for c in ins]
        tab = []; ftab = []
        for bitsv in range(1 << len(ins)):
            on = {c for b, c in enumerate(ins) if bitsv >> b & 1}
            pe = 0.0
            for j in js:
                post = prior[j] + sum((-msg(c, j) if c in on else msg(c, j)) for c in mech[j][1] if info[c][0] == 1)
                pj = 1.0 / (1.0 + math.exp(min(post, 60.0)))
                pe = pe + pj - 2 * pe * pj
            pe = min(max(pe, 1e-12), 0.4999999)
            w = min(wmax, max(wmin, math.log((1 - pe) / pe)))
            ftab.append(w)
            tab.append(int(min(capmax, max(1, round(scale * cls[graph.edge_class(e)] * w)))))
        tabs[ti] = (pats, tab); fl[ti] = ftab; nin.append(len(ins))
    return tabs, {"inputs_per_edge": nin, "float": fl, "T": T}


if __name__ == "__main__":
    import collections
    for patch, basis in [("d3_at_q4_5", "Z"), ("d3_at_q4_5", "X")]:
        tabs, st = build(patch, basis, {"alpha": 0.8, "scale": 9.0})
        T = st["T"]
        print(patch, basis, "edges", len(T["edges"]), "inputs per edge", collections.Counter(st["inputs_per_edge"]))
        print("  layer offsets used", sorted({dl for p, t in tabs.values() for (q,) in p for dl in [q[0]]}))
        for ti in list(tabs)[:6]:
            e = T["edges"][ti]; f = st["float"][ti]
            print("  ", graph.edge_class(e), (e["kind"], e["a"], e["b"]), "p=%.4g w0=%.2f" % (e["p"], math.log((1 - e["p"]) / e["p"])),
                  "quiet %.2f min %.2f max %.2f" % (f[0], min(f), max(f)), "int", tabs[ti][1][:8])
