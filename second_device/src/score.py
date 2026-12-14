"""Score, on the held-out ODD shots of the Shenzhen distance-3 memory data (archive 01), on identical shots:
  ours      table + trellis decoder: willow-decoder d3 code (lut1.build -> corr2.weights -> trellis.run, the C model that the
            Verilog matches bit for bit), settings frozen on Willow (d3/frozen.json); tables rebuilt from the fitted model
  pm_corr   PyMatching 2.4 correlated matching (two passes), same fitted model
  pm_plain  PyMatching 2.4 plain matching, same fitted model
  nn        the authors' FPGA neural-network decoder: its recorded final-round flip output in the file
Controls: --control shuffle (actual flips permuted within each run) or --control broken (every weight-table entry replaced by a
random weight, fixed seed), or --control notable (ablation: tables frozen at their no-correlation entry). Usage: python -I src/score.py ARR_DIR FIT_JSON REPO OUT_DIR [--control X] [--nproc 6]"""
import sys, os, json, math, argparse, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import model
FILES = {"Z": {"0_L": 42669, "1_L": 42689}, "X": {"+_L": 42709, "-_L": 42729}}  # first file index; N rounds = index offset + 1
INIT = {"0_L": 0, "1_L": 1, "+_L": 0, "-_L": 1}
PATCH = "d3_sz"; RT = 20; TB = 10
PG = dict(scale=9.0, mode=0, c_time=1, c_space=1, c_diag=1, c_bnd=1, capmax=63)  # as in willow-decoder d3/score.py

def setup(repo, fit):
    sys.path.insert(0, os.path.join(repo, "d3", "src")); sys.dont_write_bytecode = True
    import graph, lut1, trellis, corr2
    P = {b: fit["chosen"][b]["params"] for b in "ZX"}; S = {b: fit["chosen"][b]["sched"] for b in "ZX"}
    class W:  # stands in for common/wdata.py: hands the fitted model to the unchanged decoder code
        @staticmethod
        def dem(patch, basis, r, dec=None): return model.dem(basis, r, P[basis], S[basis])
    graph.wdata = W; graph.template.__defaults__ = (RT,)
    return graph, lut1, trellis, corr2, P, S

def load(arr, basis, N):
    D, O, NN, idx_all = [], [], [], []
    for st, i0 in FILES[basis].items():
        z = np.load(os.path.join(arr, f"{i0 + N - 1}.npz")); assert z["anc"].shape[1] == N
        odd = np.arange(len(z["logic"])) % 2 == 1
        D.append(model.detections(z, basis)[odd]); act = model.observable(z, basis) ^ INIT[st]
        assert (model.observable(z, basis) == z["logic"]).all()
        O.append(act[odd]); NN.append(z["pre"][odd, -1, 0 if basis == "Z" else 1])
    return np.concatenate(D), np.concatenate(O).astype(np.uint8), np.concatenate(NN).astype(np.uint8)

def task(a):
    basis, N, arr, repo, fit, control = a
    import pymatching
    graph, lut1, trellis, corr2, P, S = setup(repo, fit)
    R = json.load(open(os.path.join(repo, "d3", "frozen.json")))["R"]
    T = graph.template(PATCH, basis); tabs, _ = lut1.build(PATCH, basis, R, tb=TB, r=RT); prog = trellis.program(T, PG)
    if control == "broken":
        rng = np.random.default_rng(12345); tabs = {ti: (pats, list(rng.integers(1, R["capmax"] + 1, len(tab)))) for ti, (pats, tab) in tabs.items()}
    if control == "notable":  # ablation: every table entry set to its no-correlation value (entry 0), so no other-basis input is used
        tabs = {ti: (pats, [tab[0]] * len(tab)) for ti, (pats, tab) in tabs.items()}
    D, O, NN = load(arr, basis, N)
    if control == "shuffle": O = np.random.default_rng(1000 + N).permutation(O)
    if N >= 2: _, info, cols, ocols = graph.layout(PATCH, basis, N)
    else:  # one round: only the round-0 and final memory-basis detectors exist (graph.layout asserts other-basis ones)
        cols = np.array([[0, 1, 2, 3], [4, 5, 6, 7]]); ocols = -np.ones((2, 4), dtype=np.int64)
    mem = D[:, cols]; oth = D[:, np.where(ocols < 0, 0, ocols)] * (ocols >= 0).astype(np.uint8)[None]
    ours = trellis.run(prog, mem, corr2.weights(T, tabs, oth), wmode=1)
    dem = model.dem(basis, N, P[basis], S[basis])
    pmc = pymatching.Matching.from_detector_error_model(dem, enable_correlations=True).decode_batch(D, enable_correlations=True)[:, 0]
    pmp = pymatching.Matching.from_detector_error_model(dem).decode_batch(D)[:, 0]
    return basis, N, {"ours": ours != O, "pm_corr": pmc != O, "pm_plain": pmp != O, "nn": NN != O}

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("arr"); ap.add_argument("fit"); ap.add_argument("repo"); ap.add_argument("out")
    ap.add_argument("--control", default=""); ap.add_argument("--nproc", type=int, default=6); a = ap.parse_args()
    sys.path.insert(0, os.path.join(a.repo, "d3", "src")); import fit as fitmod
    fit = json.load(open(a.fit)); jobs = [(b, N, a.arr, a.repo, fit, a.control) for b in "ZX" for N in range(1, 21)]
    import multiprocessing as mp
    with mp.Pool(a.nproc) as pool: res = pool.map(task, jobs)
    E = {(b, N): o for b, N, o in res}; names = ["ours", "nn", "pm_corr", "pm_plain"]
    os.makedirs(a.out, exist_ok=True); tag = a.control or "main"
    np.savez_compressed(os.path.join(a.out, f"errors_{tag}.npz"), **{f"{b}_N{N}_{k}": v for (b, N), o in E.items() for k, v in o.items()})
    L = [f"control: {tag}; held-out (odd) shots: {sum(len(o['ours']) for o in E.values()):,} (2 bases x 20 run lengths x 10,000)", ""]
    L.append(f"{'decoder':10s} {'Z eps %':>14s} {'X eps %':>14s} {'mean eps %':>11s} {'wrong shots':>12s}")
    summ = {"control": tag, "decoders": {}}
    for k in names:
        eps = {}
        for b in "ZX":
            rs = list(range(1, 21)); ks = [int(E[(b, N)][k].sum()) for N in rs]; ns = [len(E[(b, N)][k]) for N in rs]
            eps[b] = fitmod.fit_eps(rs, ks, ns)
        tot = int(sum(o[k].sum() for o in E.values())); mean = (eps["Z"][0] + eps["X"][0]) / 2; se = math.hypot(eps["Z"][1], eps["X"][1]) / 2
        summ["decoders"][k] = {"eps": {b: list(map(float, eps[b])) for b in "ZX"}, "mean_eps": float(mean), "mean_se": float(se), "wrong": tot,
                               "per_N": {b: [int(E[(b, N)][k].sum()) for N in range(1, 21)] for b in "ZX"}}
        L.append(f"{k:10s} {100*eps['Z'][0]:8.3f} ({100*eps['Z'][1]:.3f}) {100*eps['X'][0]:8.3f} ({100*eps['X'][1]:.3f}) {100*mean:8.3f} ({100*se:.3f}) {tot:12d}")
    L.append("")
    for k in names[1:]:
        for scope, keys in (("all", list(E)), ("Z", [x for x in E if x[0] == "Z"]), ("X", [x for x in E if x[0] == "X"]), ("N<=10", [x for x in E if x[1] <= 10])):
            oa = sum(int((E[x]["ours"] & ~E[x][k]).sum()) for x in keys); ob = sum(int((~E[x]["ours"] & E[x][k]).sum()) for x in keys)
            z = (oa - ob) / math.sqrt(max(1, oa + ob)); summ["decoders"][k].setdefault("paired", {})[scope] = [oa, ob, z]
            L.append(f"paired ours vs {k:8s} [{scope:5s}]: only ours wrong {oa:7d}, only {k} wrong {ob:7d}, z = {z:+.2f}")
    txt = "\n".join(L); print(txt); open(os.path.join(a.out, f"table_{tag}.txt"), "w").write(txt + "\n")
    json.dump(summ, open(os.path.join(a.out, f"table_{tag}.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
