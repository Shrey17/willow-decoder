"""Same-shot table at d=5. Shots: the paper's held-out set (odd shots 1..2999 of all 112 runs, 168,000 shots).
Error per cycle: the fit in d3/src/fit.py (weighted log-linear, free intercept, 3-sigma cut) per circuit, mean over the 8 circuits, SE of mean.
Paired z = (a-b)/sqrt(a+b), a = shots only this decoder gets wrong. Reads results/preds/ (written by ours.py and run_rival.py).
Usage: table.py [--partial]"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import wdata, RUNS, circuits, REPO, has_decoder
sys.path.insert(0, os.path.join(REPO, "d3", "src"))
import fit
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results")
OURS = os.path.join(RES, "preds")
partial = "--partial" in sys.argv
NAMES = {"F": "This work (F, Verilog-exact)", "google": "Google correlated matching (stored)",
         "harmony": "Google Harmony, 51-matcher ensemble (stored)", "libra": "Google Libra, matching synthesis (stored)",
         "pw": "Google one-pass preweight matcher (our rebuild)", "pm2": "PyMatching 2.4 two-pass correlated",
         "pmplain": "PyMatching 2.4 plain", "uf": "Union-find (ldpc 2.4.1, weights barely used)", "bposd": "BP+OSD-CS7 (ldpc 2.4.1)"}
W = {}   # W[dec][(patch,basis,r)] = wrong bool vector over shots (aligned to idx)
IDX = {}
for patch, basis in circuits(5):
    for r in RUNS:
        key = (patch, basis, r)
        h = np.load(os.path.join(OURS, f"h_{patch}_{basis}_r{r}.npz"))
        a = h["actual"]; IDX[key] = h["idx"]
        assert (wdata.obs(patch, basis, r)[h["idx"]] == a).all()
        for k, col in (("F", "F"), ("google", "stored_google_corr"), ("pm2", "stored_pm_corr"), ("pmplain", "stored_pm_plain")):
            W.setdefault(k, {})[key] = h[col] != a
        for k, dec in (("harmony", "harmony_decoder_with_rl_optimized_prior"), ("libra", "libra_decoder_with_rl_optimized_prior")):
            if has_decoder(patch, basis, r, dec):
                W.setdefault(k, {})[key] = wdata.pred(patch, basis, r, dec)[h["idx"]] != a
        for k in ("pw", "uf", "bposd"):
            fn = os.path.join(RES, "preds", f"{k}_{patch}_{basis}_r{r}.npz")
            if os.path.exists(fn):
                z = np.load(fn); n = len(z["idx"]); assert (z["idx"] == h["idx"][:n]).all() and (z["actual"] == a[:n]).all()
                W.setdefault(k, {})[key] = z["pred"] != z["actual"]

def eps(dec, keys, nsh=None):
    per = []
    for patch, basis in circuits(5):
        rs = [r for r in RUNS if (patch, basis, r) in keys]
        if len(rs) < 3: continue
        ks = [int(W[dec][(patch, basis, r)][:nsh].sum()) for r in rs]; ns = [len(W[dec][(patch, basis, r)][:nsh]) for r in rs]
        per.append(fit.fit_eps(rs, ks, ns))
    e = [x[0] for x in per]; se = [x[1] for x in per]
    return 100 * float(np.mean(e)), 100 * float(np.sqrt(np.sum(np.square(se))) / len(se)), len(per)

def paired(d1, d2, keys, nsh=None):
    a = sum(int((W[d1][k][:nsh] & ~W[d2][k][:nsh]).sum()) for k in keys)
    b = sum(int((W[d2][k][:nsh] & ~W[d1][k][:nsh]).sum()) for k in keys)
    return a, b, (a - b) / np.sqrt(a + b) if a + b else 0.0

out = {"main": [], "subset": []}
allkeys = list(W["F"].keys())
print("== Main table: 168,000 held-out d=5 shots (all 112 runs) ==")
for d in ("harmony", "libra", "F", "google", "pw", "pm2", "pmplain", "uf"):
    if d not in W: continue
    keys = [k for k in allkeys if k in W[d]]
    if d not in ("libra",) and len(keys) < len(allkeys) and not partial: print("skip incomplete", d, len(keys)); continue
    e, se, nf = eps(d, keys)
    err = sum(int(W[d][k].sum()) for k in keys); n = sum(len(W[d][k]) for k in keys)
    a, b, z = paired(d, "F", keys); a2, b2, z2 = paired(d, "google", keys)
    row = dict(key=d, decoder=NAMES[d], per_cycle_pct=e, se_pct=se, fits=nf, errors=err, shots=n, runs=len(keys),
               vs_F=dict(only_this=a, only_F=b, z=z), vs_google=dict(only_this=a2, only_google=b2, z=z2))
    out["main"].append(row)
    print(f"{NAMES[d]:48s} {e:.4f} ({se:.4f})  errors {err:6d}/{n}  runs {len(keys):3d}  z vs F {z:+6.2f}  z vs Google {z2:+6.2f}")

if "bposd" in W:
    sk = [k for k in W["bposd"]]; nsh = 500
    print(f"\n== BP+OSD subset: first 500 held-out shots of the 10-, 13- and 30-cycle runs, {len(sk)} runs ==")
    for d in ("harmony", "F", "google", "pw", "pm2", "pmplain", "uf", "bposd"):
        if d not in W or any(k not in W[d] for k in sk): continue
        e, se, nf = eps(d, sk, nsh)
        err = sum(int(W[d][k][:nsh].sum()) for k in sk); n = sum(len(W[d][k][:nsh]) for k in sk)
        a, b, z = paired(d, "F", sk, nsh)
        out["subset"].append(dict(key=d, decoder=NAMES[d], per_cycle_pct=e, se_pct=se, fits=nf, errors=err, shots=n,
                                  vs_F=dict(only_this=a, only_F=b, z=z)))
        print(f"{NAMES[d]:48s} {e:.4f} ({se:.4f})  errors {err:5d}/{n} ({100*err/n:.2f}% per shot)  z vs F {z:+6.2f}")
json.dump(out, open(os.path.join(RES, "table_d5.json"), "w"), indent=1, default=float)
