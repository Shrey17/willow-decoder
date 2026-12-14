"""Driver. For each d=5 run: d20's frozen one-iteration weights (sum-product, scale 0.8, other-basis messages only), rounded to integer
steps, then the hardware-model matcher (src/hwm.c). Reference decoders on the same weights: PyMatching whole shot (float and integer).
Usage:
  run.py tune  NPROC NSHOTS "name:W,C,H,KC,KMAX,P,step;..." [refs]      even shots of runs 30, 50 -> results/tune_<tag>.json
  run.py score NPROC START N TAG                                           odd shots, frozen settings in results/frozen.json
"""
import sys, os, json, time, ctypes, subprocess
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import model as M
import pymatching
PATCHES = os.environ.get("Q02_PATCHES", "d5_at_q4_7,d5_at_q6_5,d5_at_q6_9,d5_at_q8_7").split(",")
NSTAT = 4 + 2 * 65 + 4096 + 1 + 7 * 4097
PROFILES = ["P1Q1T1", "P2Q4T2", "P4Q8T4", "P4Q16T4", "P8Q16T8", "P4pullT4", "P8pullT8"]

def lib():
    src = os.path.join(HERE, "hwm2.c"); so = os.path.join(ROOT, "build", "libhwm2.so")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(so), exist_ok=True); tmp = so + f".{os.getpid()}"; subprocess.check_call([os.environ.get("CC", "cc"), "-O3", "-shared", "-fPIC", "-o", tmp, src]); os.replace(tmp, so)
    return ctypes.CDLL(so)

class Graph:
    def __init__(self, m):
        self.eu = np.array([u for u, v, L in m.medges], dtype=np.int32); self.ev = np.array([v for u, v, L in m.medges], dtype=np.int32)
        self.eL = np.array([L for u, v, L in m.medges], dtype=np.uint8)
        lay = m.layer[m.memdets].astype(np.int32); assert (np.diff(lay) >= 0).all(); self.lay = lay; self.nl = int(lay.max()) + 1
        self.lstart = np.searchsorted(lay, np.arange(self.nl + 1)).astype(np.int32)
        nm = len(lay); self.nm = nm; adj = [[] for _ in range(nm)]
        for e, (u, v) in enumerate(zip(self.eu, self.ev)):
            adj[u].append(e)
            if v >= 0: adj[v].append(e)
        self.astart = np.cumsum([0] + [len(a) for a in adj]).astype(np.int32); self.aedge = np.array([e for a in adj for e in a], dtype=np.int32)

def hw_decode(L, g, syn, wq, W, C, H, KC, KMAX, P):
    n = len(syn); out = np.zeros(n, dtype=np.uint8); st = np.zeros(NSTAT, dtype=np.int64); wmax = ctypes.c_int32(0)
    syn = np.ascontiguousarray(syn, dtype=np.uint8); wq = np.ascontiguousarray(wq, dtype=np.uint8)
    ip = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    rc = L.decode(ctypes.c_int(n), ctypes.c_int(g.nm), ctypes.c_int(len(g.eu)), ip(g.eu), ip(g.ev), ip(g.eL), ip(g.lay), ctypes.c_int(g.nl), ip(g.lstart),
                  ip(g.astart), ip(g.aedge), ip(syn), ip(wq), ctypes.c_int(W), ctypes.c_int(C), ctypes.c_int(H), ctypes.c_int(KC), ctypes.c_int(KMAX),
                  ctypes.c_int(P), ip(out), ip(st), ctypes.byref(wmax))
    assert rc == 0
    return out, st, wmax.value

def weights(m, D, chunk=250):
    p = m.probs(); out = []
    for lo in range(0, len(D), chunk):
        out.append(m.bp_weights(D[lo:lo + chunk], p, [1], alpha=0.8, comb=3, beta=0.0)[:, 0])
    return np.concatenate(out)

def task(a):
    patch, basis, r, split, start, n, cfgs, refs = a; t = time.time()
    m = M.Model(basis, r, patch); g = Graph(m); L = lib()
    D, O, idx = M.load(basis, r, split, start, n, patch=patch)
    syn = D[:, m.memdets]; Wf = weights(m, D)
    res = {"patch": patch, "basis": basis, "r": r, "n": len(O), "idx": idx, "actual": O, "pred": {}, "stats": {}}
    qcache = {}
    for name, (W, C, H, KC, KMAX, P, step) in cfgs.items():
        if step not in qcache: qcache[step] = np.clip(np.round(Wf / step), 1, 63).astype(np.uint8)
        Wc, Cc = (r + 1, r + 1) if W == 0 else (W, C)
        pr, st, wm = hw_decode(L, g, syn, qcache[step], Wc, Cc, H, KC, KMAX, P)
        res["pred"][name] = pr; res["stats"][name] = (st, wm)
    for ref in refs:  # whole-shot exact matching on the same weights
        kind, step = ref.split("@") if "@" in ref else (ref, None)
        pr = np.zeros(len(O), dtype=np.uint8)
        for i in range(len(O)):
            w = Wf[i] if step is None else np.clip(np.round(Wf[i] / float(step)), 1, 63) * float(step)
            pr[i] = pymatching.Matching.from_check_matrix(m.Hm, weights=w, faults_matrix=m.Fm).decode(syn[i])[0]
        res["pred"]["pm_" + ref] = pr
    st_ = np.load(os.path.join(M.E01, "results", "preds", f"{patch}_{basis}_r{r}.npz"))
    assert (st_["actual"][idx] == O).all()
    for k_, key in (("pm_corr", "pm_corr_rl"), ("google_corr", "g_" + M.RL), ("pm_plain", "pm_plain_rl")):
        res["pred"]["stored_" + k_] = st_[key][idx]
    res["secs"] = time.time() - t
    return res

def summarize(results, names):
    tot = {k: 0 for k in names}; N = 0; agg = {}
    for res in results:
        N += res["n"]
        for k in names: tot[k] += int((res["pred"][k] != res["actual"]).sum())
        for k, (st, wm) in res["stats"].items():
            a = agg.setdefault(k, {"st": np.zeros(NSTAT, dtype=np.int64), "wmax": 0}); a["st"] += st; a["wmax"] = max(a["wmax"], wm)
            for z in range(7):  # profile maxima are maxima, not sums
                j = 4 + 130 + 4096 + 1 + z * 4097 + 4096; a.setdefault("pmax", [0] * 7); a["pmax"][z] = max(a["pmax"][z], int(st[j]))
    for a in agg.values():
        for z in range(7): a["st"][4 + 130 + 4096 + 1 + z * 4097 + 4096] = a["pmax"][z]
    return N, tot, agg

def hist_summary(h, mx):
    c = np.cumsum(h); n = c[-1]; q = lambda f: int(np.searchsorted(c, f * n))
    return {"mean": float((h * np.arange(len(h))).sum() / n), "p99": q(0.99), "p999": q(0.999), "p99999": q(0.99999), "max": int(mx)}

def cyc_summary(st, wm):
    base = 4 + 130 + 4096
    prof = {PROFILES[z]: hist_summary(st[base + 1 + z * 4097: base + 1 + z * 4097 + 4096], st[base + 1 + z * 4097 + 4096]) for z in range(7)}
    h = st[4 + 130:4 + 130 + 4096]; c = np.cumsum(h); n = c[-1]
    q = lambda f: int(np.searchsorted(c, f * n))
    mean = float((h * np.arange(len(h))).sum() / n)
    kh = st[4:4 + 65]; gh = st[4 + 65:4 + 130]
    return {"windows": int(st[0]), "overflow_k": int(st[1]), "fallback_groups": int(st[2]), "groups": int(st[3]), "cyc_mean": mean,
            "cyc_p99": q(0.99), "cyc_p999": q(0.999), "cyc_p99999": q(0.99999), "cyc_max": int(wm),
            "k_mean": float((kh * np.arange(65)).sum() / kh.sum()), "k_max": int(np.nonzero(kh)[0].max()),
            "maxgroup_max": int(np.nonzero(gh)[0].max()), "maxgroup_hist": {int(i): int(x) for i, x in enumerate(gh) if x},
            "k_hist": {int(i): int(x) for i, x in enumerate(kh) if x}, "hopcap_hits": int(st[base]), "profiles": prof}

if __name__ == "__main__":
    import multiprocessing as mp
    mode = sys.argv[1]; nproc = int(sys.argv[2])
    if mode == "tune":
        n = int(sys.argv[3]); cfgs = {}
        for s in sys.argv[4].split(";"):
            nm_, v = s.split(":"); x = v.split(","); cfgs[nm_] = tuple(int(y) for y in x[:6]) + (float(x[6]),)
        refs = sys.argv[5].split(",") if len(sys.argv) > 5 and sys.argv[5] else []
        tag = sys.argv[6] if len(sys.argv) > 6 else "t"
        items = [(p, b, r, "even", 0, n, cfgs, refs) for p in PATCHES for b in "XZ" for r in (30, 50)]
    else:
        start = int(sys.argv[3]); n = int(sys.argv[4]); tag = sys.argv[5]
        fz = json.load(open(os.path.join(ROOT, "results", os.environ.get("Q02_FROZEN", "frozen.json")))); cfgs = {k: tuple(v) for k, v in fz["cfgs"].items()}; refs = []
        if os.environ.get("Q02_ONLY"): cfgs = {k: v for k, v in cfgs.items() if k in os.environ["Q02_ONLY"].split(",")}
        items = [(p, b, r, "odd", start, n, cfgs, refs) for p in PATCHES for b in "XZ" for r in sorted(M.RUNS, reverse=True)]
    t0 = time.time(); results = []
    os.makedirs(os.path.join(ROOT, "results", "preds"), exist_ok=True)
    with mp.Pool(nproc) as pool:
        for res in pool.imap_unordered(task, items, chunksize=1):
            results.append(res)
            if mode == "score":
                np.savez_compressed(os.path.join(ROOT, "results", "preds", f"{tag}_{res['patch']}_{res['basis']}_r{res['r']}.npz"), idx=res["idx"], actual=res["actual"], **res["pred"])
                cyc = {k: v[0] for k, v in res["stats"].items()}
                np.savez_compressed(os.path.join(ROOT, "results", "preds", f"{tag}stats_{res['patch']}_{res['basis']}_r{res['r']}.npz"), **cyc)
            print(res["patch"], res["basis"], res["r"], res["n"], {k: int((v != res["actual"]).sum()) for k, v in res["pred"].items()}, f"{res['secs']:.0f}s total {time.time()-t0:.0f}s", flush=True)
    names = list(results[0]["pred"]); N, tot, agg = summarize(results, names)
    # paired against the first reference (or first config)
    ref = os.environ.get("Q02_REF", "stored_pm_corr")
    out = {"mode": mode, "shots": N, "errors": tot, "cycles": {k: cyc_summary(v["st"], v["wmax"]) for k, v in agg.items()}, "paired_vs": ref, "paired": {}}
    for k in names:
        a = sum(int(((res["pred"][k] != res["actual"]) & (res["pred"][ref] == res["actual"])).sum()) for res in results)
        b = sum(int(((res["pred"][k] == res["actual"]) & (res["pred"][ref] != res["actual"])).sum()) for res in results)
        out["paired"][k] = [a, b, (a - b) / max(1, (a + b)) ** 0.5]
    print(json.dumps({k: out[k] for k in ("shots", "errors", "paired")}, indent=0))
    for k, v in out["cycles"].items(): print(k, {x: v[x] for x in ("cyc_mean", "cyc_p99", "cyc_p999", "cyc_max", "k_mean", "k_max", "overflow_k", "fallback_groups", "hopcap_hits")}, {z: (round(p["mean"], 1), p["p999"], p["max"]) for z, p in v["profiles"].items()})
    json.dump(out, open(os.path.join(ROOT, "results", f"{mode}_{tag}.json"), "w"), indent=1)
    print("done", round(time.time() - t0), "s")
