"""Layer programme for the trellis matcher (src/trellis.c) and a ctypes wrapper.
Weights come from g01's code unchanged (tune.build -> graph.window_graph -> ufmodel.cond_caps), so the edge weights and the
one-pass correlation levels are exactly g01's; only the matcher differs."""
import sys, os, ctypes, subprocess, math, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import graph, ufmodel
from tune import build, bits
from graph import ROOT

def _lib(nbits=12):
    lib = os.path.join(ROOT, "build", f"libtrellis{nbits}.so"); src = os.path.join(ROOT, "src", "trellis.c")
    if not os.path.exists(lib) or os.path.getmtime(lib) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(lib), exist_ok=True)
        subprocess.check_call([os.environ.get("CC", "cc"), "-O3", f"-DBITS={nbits}", "-shared", "-fPIC", "-o", lib + f".{os.getpid()}", src])
        os.replace(lib + f".{os.getpid()}", lib)
    return ctypes.CDLL(lib)

class ProgT(ctypes.Structure):
    _fields_ = [(k, ctypes.c_int) for k in ("h", "nsteps", "nfinal")] + \
               [(k, ctypes.POINTER(ctypes.c_int32)) for k in ("kind", "a", "ti", "L", "w0", "w1", "w2", "pstart", "p0", "p1", "ptype")]

def program(T, P, order=None):
    """Steps of one layer. State index: bits 0..h-1 = parity collected on the current layer, bits h..2h-1 = on the next layer.
    order: the order in which current-layer vertices are closed; by default the order with the fewest state pairs (h <= 4)."""
    h = T["h"]
    if order is None:
        import itertools
        cands = list(itertools.permutations(range(h))) if h <= 4 else [tuple(range(h))]
        return min((program(T, P, o) for o in cands), key=lambda g: sum(len(s["pairs"]) for s in g["steps"]))
    Q = dict(P); Q["W"], Q["C"] = 2, 1
    G = build(T, Q)
    E = [e for e in range(G["E"]) if G["lmin"][e] == 0 and not G["fut"][e]]
    bnd = [e for e in E if G["ev"][e] < 0]; spc = [e for e in E if G["ev"][e] >= 0 and G["ev"][e] < h]
    tim = [e for e in E if G["ev"][e] >= h]
    steps = []; live = set(range(1 << h))
    def edge(e):
        nonlocal live
        u, v = G["eu"][e], G["ev"][e]; mask = (1 << u) | ((1 << v) if v >= 0 else 0)
        pairs = []; done = set(); new = set(live)
        for s in sorted(live):
            if s in done: continue
            t = s ^ mask
            if t in live: pairs.append((min(s, t), max(s, t), 0)); done.add(s); done.add(t)
            else: pairs.append((s, t, 1)); new.add(t)
        live = new
        steps.append({"kind": 0, "a": u, "b": v, "ti": G["tmpl"][e], "L": G["L"][e], "w": (G["cap"][e], G["caplo"][e], G["caplo2"][e]),
                      "mask": mask, "pairs": pairs})
    for e in bnd: edge(e)
    for e in spc: edge(e)
    nfinal = len(steps)
    for a in order:
        for e in tim:
            if G["eu"][e] == a: edge(e)
        bit = 1 << a
        steps.append({"kind": 1, "a": a, "b": -1, "ti": -1, "L": 0, "w": (0, 0, 0), "mask": bit,
                      "pairs": [(s, s | bit, 0) for s in sorted(live) if not s & bit]})
        live = {s for s in live if not s & bit}
    assert live == {x << h for x in range(1 << h)}, "every next-layer vertex needs an edge from the current layer"
    return {"h": h, "order": list(order), "steps": steps, "nfinal": nfinal, "ntmpl": G["ntmpl"], "maxw": max(max(s["w"]) for s in steps)}

def _c(prog):
    keep = []
    def arr(x):
        a = np.ascontiguousarray(np.asarray(x, dtype=np.int32)); keep.append(a); return a.ctypes.data_as(ctypes.POINTER(ctypes.c_int32))
    S = prog["steps"]; ps = np.cumsum([0] + [len(s["pairs"]) for s in S]); pp = [p for s in S for p in s["pairs"]]
    g = ProgT(prog["h"], len(S), prog["nfinal"], arr([s["kind"] for s in S]), arr([s["a"] for s in S]), arr([s["ti"] for s in S]),
              arr([s["L"] for s in S]), arr([s["w"][0] for s in S]), arr([s["w"][1] for s in S]), arr([s["w"][2] for s in S]),
              arr(ps), arr([p[0] for p in pp]), arr([p[1] for p in pp]), arr([p[2] for p in pp]))
    return g, keep

INIT_BIG = 600
def run(prog, dets, lev, nbits=12, init_big=INIT_BIG, wmode=0):
    """dets uint8 [n, nl, h]; lev uint8 [n, nl, ntmpl] or None. Returns predictions [n]."""
    lib = _lib(nbits); g, keep = _c(prog)
    dets = np.ascontiguousarray(dets, dtype=np.uint8); n, nl, h = dets.shape; pred = np.zeros(n, dtype=np.uint8); lp = None
    if lev is not None:
        lev = np.ascontiguousarray(lev, dtype=np.uint8); assert lev.shape == (n, nl, prog["ntmpl"]); lp = lev.ctypes.data_as(ctypes.c_void_p)
    rc = lib.trellis(ctypes.byref(g), dets.ctypes.data_as(ctypes.c_void_p), lp, prog["ntmpl"], n, nl, pred.ctypes.data_as(ctypes.c_void_p), init_big, wmode)
    assert rc == 0; return pred

def run_ml(prog, dets, lev, scale, wmode=0):
    """Sum instead of minimum (exact maximum likelihood on the same graph). Edge probability = 1/(1+exp(weight/scale))."""
    lib = _lib(12); g, keep = _c(prog)
    q = [np.ascontiguousarray([1.0 / (1.0 + math.exp(s["w"][k] / scale)) if s["kind"] == 0 else 0.0 for s in prog["steps"]]) for k in range(3)]
    dets = np.ascontiguousarray(dets, dtype=np.uint8); n, nl, h = dets.shape; pred = np.zeros(n, dtype=np.uint8); lp = None
    if lev is not None:
        lev = np.ascontiguousarray(lev, dtype=np.uint8); lp = lev.ctypes.data_as(ctypes.c_void_p)
    dp = ctypes.POINTER(ctypes.c_double); qt = np.ascontiguousarray([1.0 / (1.0 + math.exp(w / scale)) for w in range(256)])
    rc = lib.trellis_ml(ctypes.byref(g), q[0].ctypes.data_as(dp), q[1].ctypes.data_as(dp), q[2].ctypes.data_as(dp),
                        dets.ctypes.data_as(ctypes.c_void_p), lp, prog["ntmpl"], n, nl, pred.ctypes.data_as(ctypes.c_void_p),
                        qt.ctypes.data_as(dp) if wmode else None)
    assert rc == 0; return pred

if __name__ == "__main__":
    # check against PyMatching on the same integer weights (tuning shots): predictions should differ only on ties
    import json, time, mb
    d = 3; P = json.load(open(os.path.join(ROOT, "results", "final_d3.json")))["P"]
    P.update({"scale": 8, "capmax": 63, "floor": 10, "floor2": 10})
    tot = np.zeros(8, dtype=np.int64); t0 = time.time()
    for patch in ufmodel.patches(d)[:3]:
        for basis in "XZ":
            T = graph.template(patch, basis); prog = program(T, P)
            for r in (30, 50):
                mem, oth, O, idx = ufmodel.load(patch, basis, r, "even", 2000); bb = bits(T, oth, P)
                M = mb.Matcher(T, P, r + 1)
                a = run(prog, mem, None); b = run(prog, mem, bb); a24 = run(prog, mem, None, 24); b24 = run(prog, mem, bb, 24)
                pa = M.decode(mem, None); pb = M.decode(mem, bb); ml = run_ml(prog, mem, bb, P["scale"])
                tot += [len(O), (a != O).sum(), (pa != O).sum(), (a != pa).sum(), (b != O).sum(), (pb != O).sum(), (b != pb).sum(),
                        (a != a24).sum() + (b != b24).sum()]
                tot[0] += 0
            print(patch, basis, "steps", len(prog["steps"]), "pairs", sum(len(s["pairs"]) for s in prog["steps"]), "max weight", prog["maxw"], flush=True)
    print("shots", tot[0], "| plain: trellis errors", tot[1], "pymatching", tot[2], "differ", tot[3],
          "| with bits: trellis", tot[4], "pymatching", tot[5], "differ", tot[6], "| 12-bit vs 24-bit differ", tot[7], f"| {time.time()-t0:.0f}s")
