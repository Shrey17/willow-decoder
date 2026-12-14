"""Decoding model for one Willow run, built straight from Google's stored detector error model (both bases).
Reads the Willow recordings through common/wdata.py. Split helpers: even shots = tuning / validation, odd shots = held-out."""
import sys, os, math, ctypes, subprocess, functools
import numpy as np
import scipy.sparse as sp
sys.dont_write_bytecode = True
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(ROOT), "common"))
import wdata  # noqa: E402  (common/wdata.py: reads the Willow recordings)
E01 = wdata.DATA
RL = "correlated_matching_decoder_with_rl_optimized_prior"
PATCH = os.environ.get("D20_PATCH", "d7_at_q6_7")  # distance-7 patch unless overridden (addendum 3)
RUNS = [10, 13, 30, 50, 70, 90, 110, 130, 150, 170, 190, 210, 230, 250]


def xor_p(a, b): return a * (1 - b) + b * (1 - a)


def _lib():
    src = os.path.join(ROOT, "src", "bp.c"); lib = os.path.join(ROOT, "build", "libbp.so")
    if not os.path.exists(lib) or os.path.getmtime(lib) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(lib), exist_ok=True); tmp = lib + f".{os.getpid()}"
        subprocess.check_call([os.environ.get("CC", "cc"), "-O3", "-ffast-math", "-shared", "-fPIC", "-o", tmp, src]); os.replace(tmp, lib)
    L = ctypes.CDLL(lib); L.bp_weights.restype = ctypes.c_int
    return L


class Model:
    """mech: list of (p, detector set, memory edge ids, other edge ids). Memory / other edges are (u, v, L) with v = -1 for boundary,
    node numbers local to the basis."""

    def __init__(self, basis, r, patch=PATCH):
        self.basis, self.r, self.patch = basis, r, patch
        d = int(patch[1]); h = (d * d - 1) // 2; self.h = h
        dem = wdata.dem(patch, basis, r, RL); co = dem.get_detector_coordinates(); nd = dem.num_detectors; self.nd = nd
        pos0 = {(co[i][0], co[i][1]) for i in range(h)}
        def xyt(i):  # final-layer detectors store data-qubit coordinates first; the stabiliser is in the last three entries
            c = co[i]; return (c[-3], c[-2], int(c[-1]) + 1) if i >= nd - h else (c[0], c[1], int(c[2]))
        kind = np.array([0 if xyt(i)[:2] in pos0 else 1 for i in range(nd)])
        assert kind[:h].sum() == 0 and kind[nd - h:].sum() == 0 and (kind == 0).sum() == h * (r + 1), "layout"
        self.kind = kind
        self.memdets = np.nonzero(kind == 0)[0]; self.othdets = np.nonzero(kind == 1)[0]
        loc = np.zeros(nd, dtype=np.int64); loc[self.memdets] = np.arange(len(self.memdets)); loc[self.othdets] = np.arange(len(self.othdets))
        self.loc = loc
        self.layer = np.array([xyt(i)[2] for i in range(nd)])
        self.xy = [xyt(i)[:2] for i in range(nd)]
        medge, oedge = {}, {}
        P, DETS, MEM, OTH = [], [], [], []
        for inst in dem.flattened():
            if inst.type != "error": continue
            p = inst.args_copy()[0]
            comps = [[[], 0]]
            for t in inst.targets_copy():
                if t.is_separator(): comps.append([[], 0])
                elif t.is_logical_observable_id(): comps[-1][1] ^= 1
                else: comps[-1][0].append(t.val)
            alld = set(); mem = []; oth = []
            for dets, L in comps:
                for x in dets: alld ^= {x}
                if not dets: continue
                ks = {int(kind[x]) for x in dets}
                assert len(ks) == 1 and len(dets) <= 2, (dets, ks)
                u = sorted(int(loc[x]) for x in dets); key = (u[0], u[1] if len(u) == 2 else -1, L)
                if ks == {0}: mem.append(medge.setdefault(key, len(medge)))
                else:
                    assert L == 0
                    oth.append(oedge.setdefault(key, len(oedge)))
            if not alld: continue
            P.append(p); DETS.append(sorted(alld)); MEM.append(mem); OTH.append(oth)
        self.p = np.array(P); self.dets = DETS; self.mem = MEM; self.oth = OTH
        self.medges = sorted(medge, key=medge.get); self.oedges = sorted(oedge, key=oedge.get)
        self.nv = len(P); self.nme = len(self.medges); self.noe = len(self.oedges)
        self.cross = np.array([bool(m) and bool(o) for m, o in zip(MEM, OTH)])
        self.Hm, self.Fm = self._hmat(self.medges, len(self.memdets)); self.Ho, _ = self._hmat(self.oedges, len(self.othdets))

    @staticmethod
    def _hmat(edges, n):
        rows, cols, fr, fc = [], [], [], []
        for j, (u, v, L) in enumerate(edges):
            rows.append(u); cols.append(j)
            if v >= 0: rows.append(v); cols.append(j)
            if L: fr.append(0); fc.append(j)
        H = sp.csc_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)), shape=(n, len(edges)))
        F = sp.csc_matrix((np.ones(len(fr), dtype=np.uint8), (fr, fc)), shape=(1, len(edges)))
        return H, F

    def probs(self, hs=1.0, gs=1.0, detscale=None):
        """Mechanism probabilities after the learned scalings: gs on all, hs on two-basis mechanisms, detscale per detector."""
        p = self.p * gs
        p = np.where(self.cross, p * hs, p)
        if detscale is not None:
            f = np.array([math.exp(np.mean([math.log(detscale[x]) for x in ds])) for ds in self.dets]); p = p * f
        return np.clip(p, 1e-9, 0.45)

    def template_probs(self, p, margin=3):
        """Time-invariant version of the model, as a streaming hardware decoder would hold it: every mechanism whose detectors all lie
        in bulk layers (margin .. r - margin) gets the mean probability of its class, where a class is the same pattern of
        (basis kind, stabiliser position, layer offset) and the same logical flag. Returns (p_template, number of classes, median relative spread)."""
        r = self.r; cls = {}; keys = []
        for j, ds in enumerate(self.dets):
            t0 = min(self.layer[c] for c in ds); t1 = max(self.layer[c] for c in ds)
            if t0 < margin or t1 > r - margin: keys.append(None); continue
            Lm = tuple(sorted(self.medges[e][2] for e in self.mem[j]))
            k = (tuple(sorted((int(self.kind[c]), self.xy[c], int(self.layer[c] - t0)) for c in ds)), Lm, len(self.mem[j]), len(self.oth[j]))
            keys.append(k); cls.setdefault(k, []).append(j)
        out = p.copy(); spread = []
        for k, js in cls.items():
            v = p[js]; out[js] = v.mean()
            if len(js) > 3 and v.mean() > 1e-4: spread.append(v.std() / v.mean())
        return out, len(cls), float(np.median(spread)) if spread else 0.0

    def edge_p(self, p, which="mem"):
        lists = self.mem if which == "mem" else self.oth; n = self.nme if which == "mem" else self.noe
        out = np.zeros(n)
        for j, es in enumerate(lists):
            for e in es: out[e] = xor_p(out[e], p[j])
        return out

    def tanner(self):
        if hasattr(self, "_tan"): return self._tan
        ev, ec = [], []
        for j, ds in enumerate(self.dets):
            for c in ds: ev.append(j); ec.append(c)
        ev = np.array(ev, dtype=np.int32); ec = np.array(ec, dtype=np.int32)
        o = np.argsort(ec, kind="stable"); ev, ec = ev[o], ec[o]
        cstart = np.zeros(self.nd + 1, dtype=np.int32); np.add.at(cstart, ec + 1, 1); cstart = np.cumsum(cstart).astype(np.int32)
        o2 = np.argsort(ev, kind="stable"); vedge = o2.astype(np.int32)
        vstart = np.zeros(self.nv + 1, dtype=np.int32); np.add.at(vstart, ev + 1, 1); vstart = np.cumsum(vstart).astype(np.int32)
        ms, mv = [0], []
        inv = [[] for _ in range(self.nme)]
        for j, es in enumerate(self.mem):
            for e in es: inv[e].append(j)
        for e in range(self.nme): mv += inv[e]; ms.append(len(mv))
        os_, ov = [0], []
        invo = [[] for _ in range(self.noe)]
        for j, es in enumerate(self.oth):
            for e in es: invo[e].append(j)
        for e in range(self.noe): ov += invo[e]; os_.append(len(ov))
        self._ec = ec
        self._tan = dict(ec=ec, ev=ev, cstart=cstart, vstart=vstart, vedge=vedge, mstart=np.array(ms, dtype=np.int32), mvar=np.array(mv, dtype=np.int32),
                         ostart=np.array(os_, dtype=np.int32), ovar=np.array(ov, dtype=np.int32), ne=len(ev))
        return self._tan

    def edge_class(self):
        """class of every memory edge: 0 time, 1 space, 2 diagonal, 3 boundary"""
        out = np.zeros(self.nme, dtype=np.int64)
        for j, (u, v, L) in enumerate(self.medges):
            if v < 0: out[j] = 3; continue
            a, b = self.memdets[u], self.memdets[v]
            out[j] = 1 if self.layer[a] == self.layer[b] else (0 if self.xy[a] == self.xy[b] else 2)
        return out

    def bp_weights(self, D, p, snaps, alpha=0.8, qstep=0.0, qmax=25.0, comb=0, wmin=0.05, wmax=25.0, which="mem", beta=1.0):
        """beta: weight of same-basis check messages in the output (1 = full posterior, 0 = evidence from the other basis only)."""
        """D: uint8 [n, nd] all detectors. Returns float32 [n, len(snaps), n_edges] matching weights for the chosen basis."""
        T = self.tanner(); L = _lib()
        prior = np.log((1 - p) / p).astype(np.float32)
        st, mv, ne_out = (T["mstart"], T["mvar"], self.nme) if which == "mem" else (T["ostart"], T["ovar"], self.noe)
        D = np.ascontiguousarray(D, dtype=np.uint8); n = len(D); snaps = np.array(snaps, dtype=np.int32)
        cw = None
        if beta != 1.0:
            same = (self.kind == (0 if which == "mem" else 1)); cw = np.where(same, beta, 1.0).astype(np.float32)
        W = np.zeros((n, len(snaps), ne_out), dtype=np.float32)
        ip = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_int32))
        rc = L.bp_weights(ctypes.c_int(self.nv), ctypes.c_int(self.nd), ctypes.c_int(T["ne"]), ip(T["cstart"]), ip(T["ev"]), ip(T["vstart"]), ip(T["vedge"]),
                          prior.ctypes.data_as(ctypes.c_void_p), ctypes.c_int(n), D.ctypes.data_as(ctypes.c_void_p), ctypes.c_int(len(snaps)), ip(snaps),
                          ctypes.c_float(alpha), ctypes.c_float(qstep), ctypes.c_float(qmax), ctypes.c_int(ne_out), ip(st), ip(mv), ctypes.c_int(comb),
                          ctypes.c_float(wmin), ctypes.c_float(wmax), W.ctypes.data_as(ctypes.c_void_p),
                          cw.ctypes.data_as(ctypes.c_void_p) if cw is not None else None, ip(T["ec"]))
        assert rc == 0
        return W

    def implied(self, p, cap=0.45, gamma=1.0, both=False):
        """Two-pass tables. For each other-basis edge o: memory edges e with conditional probability P(e | o) = joint / P(o).
        Returns CSR (start, edge, weight). With both=True also the reverse table (memory edge -> other edges)."""
        def table(src, dst, nsrc):
            joint = {}
            for j in np.nonzero(self.cross)[0]:
                for o in src[j]:
                    for e in dst[j]: joint[(o, e)] = xor_p(joint.get((o, e), 0.0), p[j])
            psrc = self.edge_p(p, "oth" if src is self.oth else "mem")
            lists = [[] for _ in range(nsrc)]
            for (o, e), pj in joint.items():
                pc = min(cap, gamma * pj / psrc[o]); lists[o].append((e, math.log((1 - pc) / pc)))
            start = [0]; ed = []; w = []
            for l in lists:
                for e, x in l: ed.append(e); w.append(x)
                start.append(len(ed))
            return np.array(start), np.array(ed, dtype=np.int64), np.array(w, dtype=np.float32)
        a = table(self.oth, self.mem, self.noe)
        return (a, table(self.mem, self.oth, self.nme)) if both else a


@functools.lru_cache(maxsize=8)
def model(basis, r): return Model(basis, r)


def load(basis, r, split, start=0, n=None, patch=PATCH):
    """(all detection events [n, nd] uint8, actual observable [n], shot indices). split 'even' or 'odd'; start / n index within the split."""
    D = wdata.dets(patch, basis, r); O = wdata.obs(patch, basis, r)
    idx = np.arange(len(O)); idx = idx[idx % 2 == (0 if split == "even" else 1)][start:]
    if n: idx = idx[:n]
    return D[idx], O[idx], idx
