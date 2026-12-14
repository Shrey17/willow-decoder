"""Coordinate search of decoder settings on EVEN shots of the 30- and 50-cycle runs. One setting per distance.
Usage: tune.py D NPROC SHOTS_PER_RUN  -> results/tune_d{D}.json"""
import sys, os, json, time, functools, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import graph, ufmodel
from graph import ROOT

@functools.lru_cache(maxsize=64)
def _data(patch, basis, r, n): return ufmodel.load(patch, basis, r, "even", n)
@functools.lru_cache(maxsize=64)
def _tmpl(patch, basis): return graph.template(patch, basis)

def build(T, P):
    cls = {"time": P["c_time"], "space": P["c_space"], "diag": P["c_diag"], "bnd": P["c_bnd"]}
    boost = ufmodel.cond_caps(T, P) if P["mode"] else None
    return graph.window_graph(T, P["W"], P["C"], P["scale"], cls, boost=boost, pmin=P.get("pmin", 0.0), capmax=P.get("capmax", 15))
def bits(T, oth, P): return ufmodel.boost_bits(T, oth, P["mode"], P["ratio"], P["ratio2"]) if P["mode"] else None

def task(a):
    patch, basis, r, n, P, Tb = a
    T = _tmpl(patch, basis); mem, oth, O, idx = _data(patch, basis, r, n)
    pred, hist, st = ufmodel.run(build(T, P), mem, Tb, bits(T, oth, P))
    return int((pred != O).sum()), len(O), hist, st

def evaluate(pool, items, n, P, Tb=4000):
    res = pool.map(task, [(p, b, r, n, P, Tb) for (p, b, r) in items])
    return sum(x[0] for x in res), sum(x[1] for x in res), sum(x[2] for x in res), sum(x[3] for x in res)

P0 = dict(scale=2.0, mode=2, ratio=0.045, ratio2=0.4, bscale=1.2, bscale2=1.0, floor=3, floor2=2, c_time=0.84, c_space=1.0, c_diag=1.0, c_bnd=1.0)
GRID = [("ratio2", [0.15, 0.4, 9.0]), ("floor2", [1, 3]), ("bscale2", [0.7, 1.4]), ("ratio", [0.03, 0.045, 0.09]), ("floor", [2, 4]),
        ("bscale", [0.9, 1.6]), ("c_time", [0.7, 1.0]), ("scale", [2.5, 1.6]), ("c_bnd", [0.84, 1.19]), ("c_diag", [0.84, 1.19]),
        ("c_space", [0.84, 1.19]), ("mode", [1]), ("ratio2", [0.15, 0.2, 0.3, 0.4]), ("floor2", [1, 2, 3])]
if __name__ == "__main__":
    import multiprocessing as mp
    d = int(sys.argv[1]); nproc = int(sys.argv[2]); n = int(sys.argv[3]); skip = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    items = [(p, b, r) for p in ufmodel.patches(d) for b in "XZ" for r in (30, 50)]
    P = dict(P0); P["W"], P["C"] = 2 * d, d
    grid = GRID[skip:]; tag = ""
    if len(sys.argv) > 5:  # extension pass: start point and grid from a JSON file
        X = json.load(open(sys.argv[5])); P.update(X["P"]); grid = X["grid"]; tag = X.get("tag", "_ext")
    log = []; t0 = time.time()
    with mp.Pool(nproc) as pool:
        best, tot, _, _ = evaluate(pool, items, n, P); print("start", best, tot, P, flush=True)
        for name, vals in grid:
            for v in vals:
                if P[name] == v: continue
                Q = dict(P); Q[name] = v
                e, _, _, _ = evaluate(pool, items, n, Q)
                log.append((name, v, e)); print(f"  {name}={v}: {e}  (best {best})  {time.time()-t0:.0f}s", flush=True)
                if e < best: best, P = e, Q
        print("BEST", best, tot, P, flush=True)
        out = {"d": d, "best": best, "shots": tot, "P": P, "log": log, "windows": {}}
        Q = dict(P); Q["mode"] = 0; e, _, _, _ = evaluate(pool, items, n, Q); out["no_boost"] = e; print("no boost", e, flush=True)
        for pm in (0.0015, 0.002, 0.003):  # prune weak edges (hardware saving)
            Tm = _tmpl(*items[0][:2]); kept = sum(1 for e in Tm["edges"] if e["p"] >= pm)
            Q = dict(P); Q["pmin"] = pm; e, _, _, _ = evaluate(pool, items, n, Q); out.setdefault("prune", {})[str(pm)] = e
            print(f"  pmin={pm}: errors {e}  (template edges kept {kept}/{len(Tm['edges'])})", flush=True)
        for W, C in sorted({(2 * d, d), (d + 3, (d + 1) // 2), (d + 1, (d + 1) // 2), (d + 3, 2)}):
            Q = dict(P); Q["W"], Q["C"] = W, C
            e, _, hist, st = evaluate(pool, items, n, Q)
            cyc = np.cumsum(hist) / hist.sum()
            q = {f"p{k}": int(np.searchsorted(cyc, x)) for k, x in (("50", .5), ("99", .99), ("9999", .9999), ("100", 1.0))}
            mean = float((np.arange(len(hist)) * hist).sum() / hist.sum())
            out["windows"][f"{W},{C}"] = {"errors": e, "cycles_mean": mean, **q}
            print(f"  W={W} C={C}: errors {e}  cycles mean {mean:.1f} {q}  mean cycles per round {mean/C:.1f}", flush=True)
        json.dump(out, open(os.path.join(ROOT, "results", f"tune_d{d}{tag}.json"), "w"), indent=1)
    print("done", round(time.time() - t0), "s")
