"""Score one rival decoder on the paper's d=5 held-out shots (odd shots 1..2999 of every run), using Google's stored
error model (correlated_matching_decoder_with_rl_optimized_prior), the same model every row of paper Table 4 uses.
Nothing is tuned. Usage: run_rival.py METHOD PATCH BASIS [RUNS] [NSHOTS]
METHOD: pw (one-pass preweight correlations, rebuilt from the Willow paper's supplement III.D.2.a), plain (same graph,
no preweight; sanity check vs PyMatching plain), uf (weighted union-find, ldpc peeling), bposd (ldpc BP+OSD, hypergraph)."""
import sys, os, time, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import wdata, DEC, RUNS, heldout_d5
from scipy.sparse import csc_matrix
import pymatching

def parse(dem):
    """Graph edges from decomposed components; hyperedge co-occurrence for conditional (implied) probabilities."""
    eid, ep, eobs, joint = {}, [], [], {}
    def key(c): return (c[0], -1) if len(c) == 1 else (min(c), max(c))
    hyper = []
    for inst in dem.flattened():
        if inst.type != "error": continue
        q = inst.args_copy()[0]
        comps, cur, ob = [], set(), 0
        for t in inst.targets_copy() + [None]:
            if t is None or t.is_separator():
                if cur: comps.append((tuple(sorted(cur)), ob))
                cur, ob = set(), 0
            elif t.is_relative_detector_id(): cur ^= {t.val}
            elif t.is_logical_observable_id(): ob ^= 1
        ks = []
        for c, ob in comps:
            assert len(c) <= 2, c
            k = key(c)
            if k not in eid: eid[k] = len(ep); ep.append(0.0); eobs.append(ob)
            i = eid[k]; ep[i] = ep[i] * (1 - q) + q * (1 - ep[i]); ks.append(i)
        if len(ks) > 1: hyper.append((ks, q))
    for ks, q in hyper:
        for a in ks:
            for b in ks:
                if a != b: joint[(a, b)] = joint.get((a, b), 0.0) + q
    ep = np.array(ep); keys = [None] * len(ep)
    for k, i in eid.items(): keys[i] = k
    implied = {}
    for (a, b), q in joint.items():
        implied.setdefault(a, []).append((b, min(0.5, q / ep[a])))
    return keys, ep, np.array(eobs, dtype=np.uint8), implied

def w(p): p = np.clip(p, 1e-12, 0.5); return np.log((1 - p) / p)

def main():
    meth, patch, basis = sys.argv[1], sys.argv[2], sys.argv[3]
    runs = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else RUNS
    nsh = int(sys.argv[5]) if len(sys.argv) > 5 else 1500
    out = os.path.join(os.path.dirname(__file__), "..", "results", "preds"); os.makedirs(out, exist_ok=True)
    for r in runs:
        fn = os.path.join(out, f"{meth}_{patch}_{basis}_r{r}.npz")
        if os.path.exists(fn): continue
        t0 = time.time()
        idx, D, a = heldout_d5(patch, basis, r); idx, D, a = idx[:nsh], D[:nsh], a[:nsh]
        dem = wdata.dem(patch, basis, r, DEC); nd = dem.num_detectors
        pred = np.zeros(len(idx), dtype=np.uint8)
        if meth in ("pw", "plain"):
            keys, ep, eobs, implied = parse(dem)
            m = pymatching.Matching()
            for i, (u, v) in enumerate(keys):
                fid = {0} if eobs[i] else set()
                if v < 0: m.add_boundary_edge(u, fault_ids=fid, weight=float(w(ep[i])), error_probability=float(ep[i]))
                else: m.add_edge(u, v, fault_ids=fid, weight=float(w(ep[i])), error_probability=float(ep[i]))
            if m.num_detectors < nd: m.set_boundary_nodes(set())
            nbr = [[] for _ in range(nd)]; bnd = {}
            for i, (u, v) in enumerate(keys):
                if v < 0: bnd[u] = i
                else: nbr[u].append((v, i)); nbr[v].append((u, i))
            base = w(ep)
            for s in range(len(idx)):
                syn = D[s]
                if meth == "plain":
                    pred[s] = m.decode(np.r_[syn, np.zeros(max(0, m.num_detectors - nd), np.uint8)])[0]; continue
                ev = np.flatnonzero(syn); fired = set(ev.tolist()); C = set()
                for u in ev:
                    adj = False
                    for v, i in nbr[u]:
                        if v in fired: adj = True; C.add(i)
                    if not adj and u in bnd: C.add(bnd[u])
                newp = {}
                for e in C:
                    for f, pc in implied.get(e, ()):
                        if pc > ep[f] and pc > newp.get(f, 0): newp[f] = pc
                for f, pc in newp.items():
                    u, v = keys[f]; fid = {0} if eobs[f] else set()
                    if v < 0: m.add_boundary_edge(u, fault_ids=fid, weight=float(w(pc)), error_probability=float(pc), merge_strategy="replace")
                    else: m.add_edge(u, v, fault_ids=fid, weight=float(w(pc)), error_probability=float(pc), merge_strategy="replace")
                pred[s] = m.decode(syn)[0]
                for f in newp:
                    u, v = keys[f]; fid = {0} if eobs[f] else set()
                    if v < 0: m.add_boundary_edge(u, fault_ids=fid, weight=float(base[f]), error_probability=float(ep[f]), merge_strategy="replace")
                    else: m.add_edge(u, v, fault_ids=fid, weight=float(base[f]), error_probability=float(ep[f]), merge_strategy="replace")
        elif meth == "uf":
            from ldpc import UnionFindDecoder
            keys, ep, eobs, implied = parse(dem)
            rows, cols = [], []
            for i, (u, v) in enumerate(keys):
                rows.append(u); cols.append(i)
                if v >= 0: rows.append(v); cols.append(i)
            H = csc_matrix((np.ones(len(rows), np.uint8), (rows, cols)), shape=(nd, len(keys)))
            dec = UnionFindDecoder(H, uf_method="peeling")
            llr = w(ep)
            for s in range(len(idx)):
                e = dec.decode(D[s].astype(np.uint8), llrs=llr)
                pred[s] = int(eobs @ e) & 1
        elif meth == "bposd":
            from ldpc import BpOsdDecoder
            rows, cols, pri, L = [], [], [], []
            j = 0
            for inst in dem.flattened():
                if inst.type != "error": continue
                ds, ob = set(), 0
                for t in inst.targets_copy():
                    if t.is_relative_detector_id(): ds ^= {t.val}
                    elif t.is_logical_observable_id(): ob ^= 1
                for d_ in ds: rows.append(d_); cols.append(j)
                pri.append(inst.args_copy()[0]); L.append(ob); j += 1
            H = csc_matrix((np.ones(len(rows), np.uint8), (rows, cols)), shape=(nd, j)); L = np.array(L, np.uint8)
            dec = BpOsdDecoder(H, error_channel=list(pri), max_iter=100, bp_method="minimum_sum", ms_scaling_factor=0.625,
                               osd_method="osd_cs", osd_order=7, schedule="parallel")
            for s in range(len(idx)):
                pred[s] = int(L @ dec.decode(D[s].astype(np.uint8))) & 1
        np.savez(fn, idx=idx, actual=a, pred=pred)
        print(meth, patch, basis, r, "shots", len(idx), "errors", int((pred != a).sum()), "s", round(time.time() - t0, 1), flush=True)
main()
