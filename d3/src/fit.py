"""Logical error per cycle from per-experiment predictions.
For each (patch, basis): fit p_L(r) = 0.5*(1 - A*(1-2*eps)^r) over rounds >= RMIN by weighted least squares, then average eps
over bases and patches (the Willow paper: 'we fit each individual code and basis separately and report their average').
Usage: fit.py [split]   split in {all, odd, even}"""
import sys, os, json, glob, numpy as np
from scipy.optimize import curve_fit
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def fit_eps(rs, ks, ns):
    """Weighted straight-line fit of log(1 - 2 p_L) against the number of cycles, free intercept (state-preparation and
    measurement error). eps = (1 - exp(slope)) / 2. Points whose fidelity is not 3 sigma above zero are dropped.
    This convention reproduces the published Libra numbers (0.712 / 0.349 / 0.171 %) to within 0.3 % relative."""
    rs, ks, ns = map(np.asarray, (rs, ks, ns)); p = ks / ns
    F = 1 - 2 * p; sF = 2 * np.sqrt(np.maximum(p * (1 - p), 1e-9) / ns); m = F > 3 * sF
    if m.sum() < 3: return np.nan, np.nan
    coef, cov = np.polyfit(rs[m], np.log(F[m]), 1, w=F[m] / sF[m], cov="unscaled")
    return (1 - np.exp(coef[0])) / 2, np.exp(coef[0]) / 2 * np.sqrt(cov[0, 0])
def fit_eps_nonlinear(rs, ks, ns):
    """Alternative: weighted nonlinear fit of p_L(r) = 0.5*(1 - A*(1-2*eps)^r). Gives values 0.5 to 2.5 % higher."""
    rs, ks, ns = map(np.asarray, (rs, ks, ns)); p = ks / ns
    sig = np.sqrt(np.maximum(p * (1 - p), 1e-6) / ns)
    f = lambda r, A, e: 0.5 * (1 - A * (1 - 2 * e) ** r)
    try:
        (A, e), cov = curve_fit(f, rs, p, p0=[0.98, 0.003], sigma=sig, absolute_sigma=True, maxfev=20000)
        return e, np.sqrt(cov[1, 1])
    except Exception:
        return np.nan, np.nan
def collect(split="all", rmin=10, extra_dirs=()):
    """returns {method: {(patch,basis): {r: (errors, n)}}}"""
    tab = {}
    dirs = [os.path.join(ROOT, "results", "preds")] + list(extra_dirs)
    for d in dirs:
        for fn in glob.glob(os.path.join(d, "*.npz")):
            b = os.path.basename(fn)[:-4]; patch, basis, r = b.rsplit("_", 2); r = int(r[1:])
            z = np.load(fn)
            act = np.load(os.path.join(ROOT, "results", "preds", b + ".npz"))["actual"]
            idx = np.arange(len(act)); sel = {"all": idx >= 0, "odd": idx % 2 == 1, "even": idx % 2 == 0}[split]
            for k in z.files:
                if k == "actual": continue
                if k.startswith("idx_"): continue
                pr = z[k]
                if ("idx_" + k) in z.files:  # predictions only for a subset of shots
                    ii = z["idx_" + k]; m = sel[ii]; err = int((pr[m] != act[ii][m]).sum()); n = int(m.sum())
                else:
                    err = int((pr[sel] != act[sel]).sum()); n = int(sel.sum())
                tab.setdefault(k, {}).setdefault((patch, basis), {})[r] = (err, n)
    return tab
def per_cycle(tab_m, rmin=10, rmax=250):
    """tab_m: {(patch,basis): {r:(k,n)}} -> {d: (mean eps, stat err, n_fits)}"""
    out = {}
    for (patch, basis), rr in tab_m.items():
        rs = sorted(r for r in rr if rmin <= r <= rmax)
        if len(rs) < 3: continue
        e, se = fit_eps(rs, [rr[r][0] for r in rs], [rr[r][1] for r in rs])
        out.setdefault(int(patch[1]), []).append((e, se))
    return {d: (float(np.mean([x[0] for x in v])), float(np.sqrt(np.sum([x[1] ** 2 for x in v])) / len(v)), len(v)) for d, v in out.items()}
if __name__ == "__main__":
    split = sys.argv[1] if len(sys.argv) > 1 else "all"
    rmax = int(sys.argv[2]) if len(sys.argv) > 2 else 250
    extra = sys.argv[3:]
    tab = collect(split, extra_dirs=extra)
    res = {}
    print(f"split={split} rmax={rmax}  logical error per cycle, % (stat. error), [#fits]")
    for m in sorted(tab):
        pc = per_cycle(tab[m], rmax=rmax); res[m] = pc
        print(f"{m:55s}", "  ".join(f"d{d}: {100*pc[d][0]:.4f} ({100*pc[d][1]:.4f}) [{pc[d][2]}]" for d in sorted(pc)))
    json.dump({m: {str(d): v for d, v in pc.items()} for m, pc in res.items()}, open(os.path.join(ROOT, "results", f"eps_{split}_rmax{rmax}.json"), "w"), indent=1)
