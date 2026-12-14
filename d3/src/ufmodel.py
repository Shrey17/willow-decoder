"""ctypes wrapper around uf.c plus data loading. Split: even shots = tuning, odd shots = scoring (same as e01)."""
import os, sys, ctypes, subprocess, json, functools
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import graph  # noqa: E402
from graph import wdata, ROOT, E01  # noqa: E402

LIB = os.path.join(ROOT, "build", "libuf.so")
def _lib():
    src = os.path.join(ROOT, "src", "uf.c")
    if not os.path.exists(LIB) or os.path.getmtime(LIB) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(LIB), exist_ok=True)
        subprocess.check_call([os.environ.get("CC", "cc"), "-O3", "-shared", "-fPIC", "-o", LIB + f".{os.getpid()}", src])
        os.replace(LIB + f".{os.getpid()}", LIB)
    return ctypes.CDLL(LIB)

class GraphT(ctypes.Structure):
    _fields_ = [(k, ctypes.c_int) for k in ("N", "E", "h", "W", "C", "T")] + \
               [(k, ctypes.POINTER(ctypes.c_int32)) for k in ("eu", "ev", "cap", "caplo", "caplo2", "L", "fut", "lmin", "lmax", "tmpl", "pstart", "pedge")]

def run(G, dets, T, boost=None, want_cyc=False, regflags=False, wmode=0):
    """dets: uint8 [n, nl, h]. Returns pred [n], cycle histogram [T+2], stats [3] (and clock cycles per shot if want_cyc)."""
    lib = _lib(); lib.set_mode(1 if regflags else 0); lib.set_wmode(wmode)
    keep = []
    def arr(x):
        a = np.ascontiguousarray(np.asarray(x, dtype=np.int32)); keep.append(a)
        return a.ctypes.data_as(ctypes.POINTER(ctypes.c_int32))
    pstart = np.cumsum([0] + [len(p) for p in G["ports"]]); pedge = [e for p in G["ports"] for e in p]
    g = GraphT(G["N"], G["E"], G["h"], G["W"], G["C"], T, arr(G["eu"]), arr(G["ev"]), arr(G["cap"]), arr(G["caplo"]), arr(G["caplo2"]), arr(G["L"]),
               arr(G["fut"]), arr(G["lmin"]), arr(G["lmax"]), arr(G["tmpl"]), arr(pstart), arr(pedge))
    dets = np.ascontiguousarray(dets, dtype=np.uint8); n, nl, h = dets.shape; assert h == G["h"]
    pred = np.zeros(n, dtype=np.uint8); hist = np.zeros(2 * T + 4, dtype=np.uint64); stats = np.zeros(3, dtype=np.uint64)
    bp = None
    if boost is not None:
        boost = np.ascontiguousarray(boost, dtype=np.uint8); assert boost.shape == (n, nl, G["ntmpl"])
        bp = boost.ctypes.data_as(ctypes.c_void_p)
    sc = np.zeros(n, dtype=np.uint32)
    rc = lib.decode2(ctypes.byref(g), dets.ctypes.data_as(ctypes.c_void_p), bp, G["ntmpl"], n, nl,
                     pred.ctypes.data_as(ctypes.c_void_p), hist.ctypes.data_as(ctypes.c_void_p), stats.ctypes.data_as(ctypes.c_void_p),
                     sc.ctypes.data_as(ctypes.c_void_p))
    assert rc == 0
    return (pred, hist, stats, sc) if want_cyc else (pred, hist, stats)

@functools.lru_cache(maxsize=4)
def _layout(patch, basis, r):
    _, info, cols, ocols = graph.layout(patch, basis, r)
    return cols, ocols

def load(patch, basis, r, split="even", maxshots=None, offset=0):
    """Returns (mem dets [n, r+1, h], other dets [n, r+1, h] (zero where no detector), actual obs [n], shot indices)."""
    cols, ocols = _layout(patch, basis, r)
    D = wdata.dets(patch, basis, r); O = wdata.obs(patch, basis, r)
    idx = np.arange(len(O)); idx = idx[idx % 2 == (0 if split == "even" else 1)] if split in ("even", "odd") else idx
    idx = idx[offset:]
    if maxshots: idx = idx[:maxshots]
    D = D[idx]
    mem = D[:, cols]
    oc = np.where(ocols < 0, 0, ocols)
    oth = D[:, oc] * (ocols >= 0).astype(np.uint8)[None]
    return mem, oth, O[idx], idx

def partner_patterns(T, mode, ratio, ratio2=9.0):
    """{template edge index: (weak patterns, strong patterns)}; a pattern is a tuple of (layer offset from the edge's base layer,
    other-basis stab). A partner is weak if ratio <= pj/po < ratio2 and strong if pj/po >= ratio2. An edge's weak (strong) bit is the
    OR over its weak (strong) patterns of the AND of the pattern's raw other-basis detection bits."""
    keyidx = {(e["kind"], e["a"], e["b"]): i for i, e in enumerate(T["edges"])}
    out = {}
    for p in T["partners"]:
        k = tuple(p["k"]); ok = p["ok"]; dt = p["dt"]; pc = p["pj"] / p["po"]
        if k not in keyidx or pc < ratio: continue
        if ok[0] == "b":
            if mode < 2: continue
            pat = ((dt, ok[1]),)
        elif ok[0] == "s": pat = ((dt, ok[1]), (dt, ok[2]))
        else: pat = ((dt, ok[1]), (dt + 1, ok[2]))
        out.setdefault(keyidx[k], (set(), set()))[1 if pc >= ratio2 else 0].add(pat)
    return {k: (sorted(v[0]), sorted(v[1])) for k, v in out.items()}

def boost_bits(T, oth, mode=1, ratio=0.0, ratio2=9.0):
    """Correlation level per (shot, layer, template edge): 0 none, 1 weak, 2 strong. Layers outside the shot read as 0."""
    n, nl, h = oth.shape
    out = np.zeros((n, nl, len(T["edges"])), dtype=np.uint8)
    pad = np.zeros((n, nl + 4, h), dtype=np.uint8); pad[:, 1:nl + 1] = oth  # layer t stored at t+1
    for ti, levels in partner_patterns(T, mode, ratio, ratio2).items():
        for lvl, pats in ((1, levels[0]), (2, levels[1])):
            for pat in pats:
                fired = None
                for dl, st in pat:
                    x = pad[:, 1 + dl:1 + dl + nl, st]
                    fired = x if fired is None else (fired & x)
                np.maximum(out[:, :, ti], fired * lvl, out=out[:, :, ti])
    return out

def cond_caps(T, P, capmax=None):
    """{edge key: (weak cap, strong cap)} from the largest conditional probability pj/po in each class (None if the class is empty)."""
    import math
    capmax = capmax or P.get("capmax", 15)
    best = {}
    for p in T["partners"]:
        if p["ok"][0] == "b" and P["mode"] < 2: continue
        pc = p["pj"] / p["po"]
        if pc < P["ratio"]: continue
        k = tuple(p["k"]); b = best.setdefault(k, [0.0, 0.0]); i = 1 if pc >= P["ratio2"] else 0; b[i] = max(b[i], pc)
    def cap(pc, bs, fl):
        if pc <= 0: return None
        pc = min(pc, 0.49); return int(min(capmax, max(fl, round(P["scale"] * bs * math.log((1 - pc) / pc)))))
    return {k: (cap(b[0], P["bscale"], P["floor"]), cap(b[1], P["bscale2"], P["floor2"])) for k, b in best.items()}

def patches(d): return {3: ["d3_at_q10_7", "d3_at_q2_7", "d3_at_q4_5", "d3_at_q4_9", "d3_at_q6_11", "d3_at_q6_3", "d3_at_q6_7", "d3_at_q8_5", "d3_at_q8_9"], 5: ["d5_at_q4_7", "d5_at_q6_5", "d5_at_q6_9", "d5_at_q8_7"]}[d]
RUNS = [10, 13, 30, 50, 70, 90, 110, 130, 150, 170, 190, 210, 230, 250]
