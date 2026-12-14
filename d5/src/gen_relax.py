"""Generate the relaxation array (one synchronous Bellman-Ford step per clock) for a bulk d=5 window of W layers, plus a self-checking
testbench with random weights and sources compared against a Python copy of hwm.c's wave() (same tie rule: first edge in adjacency
order that is strictly better). Usage: gen_relax.py PATCH BASIS R BASE W NTEST -> rtl/relax_<tag>.v, tb/tb_relax_<tag>.v"""
import sys, os, random
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import model as M
from run import Graph
INF = 1023

def window(g, base, W):
    lo, hi = base, base + W; v0, v1 = int(g.lstart[lo]), int(g.lstart[hi]); V = v1 - v0
    cand = [[] for _ in range(V)]   # per local vertex: list of (edge id, neighbour local index or -1 for boundary/open)
    edges = set()
    for v in range(v0, v1):
        for k in range(g.astart[v], g.astart[v + 1]):
            e = int(g.aedge[k]); x = int(g.ev[e]) if int(g.eu[e]) == v else int(g.eu[e])
            if x < 0: cand[v - v0].append((e, -1)); edges.add(e); continue
            lx = int(g.lay[x])
            if lx < lo: continue
            if lx >= hi: cand[v - v0].append((e, -2)); edges.add(e); continue
            cand[v - v0].append((e, x - v0)); edges.add(e)
    eid = {e: i for i, e in enumerate(sorted(edges))}
    return V, cand, eid

def ref_wave(V, cand, eid, w, src, H):
    """Python copy of hwm.c wave(): returns dist, pred (index into cand list, 15 = none), iterations."""
    dist = [INF] * V; pred = [15] * V
    if src >= 0: dist[src] = 0
    it = 0
    for it in range(1, H + 1):
        tmp = dist[:]; ch = False
        for v in range(V):
            best = tmp[v]; bp = pred[v]
            for j, (e, x) in enumerate(cand[v]):
                if x < 0:
                    if src >= 0: continue
                    c = w[eid[e]]
                else:
                    if tmp[x] >= INF: continue
                    c = min(INF, tmp[x] + w[eid[e]])
                if c < best: best = c; bp = j
            if best < tmp[v]: dist[v] = best; pred[v] = bp; ch = True
        if not ch: break
    return dist, pred, min(it, H)

def gen(V, cand, eid, tag):
    E = len(eid); L = []
    L.append(f"// Relaxation array, {V} vertices, {E} edges (window of a d=5 Willow graph). One Bellman-Ford step per clock.")
    L.append("// start: load source (bnd=1: boundary wave, all INF; else dist[src]=0). busy until a step changes nothing.")
    L.append(f"module relax_{tag}(input clk, input start, input halt, input bnd, input [6:0] src, input [{6*E-1}:0] w,")
    L.append(f"  output reg busy, output reg [{10*V-1}:0] dist, output reg [{4*V-1}:0] pred);")
    for v in range(V):
        n = len(cand[v]); assert n <= 14
        L.append(f"  // vertex {v}: {n} candidates")
        terms = []
        for j, (e, x) in enumerate(cand[v]):
            we = f"{{4'd0, w[{6*eid[e]+5}:{6*eid[e]}]}}"
            if x < 0: expr = f"(bnd ? {we} : 10'd1023)"
            else: expr = f"((dist[{10*x+9}:{10*x}] == 10'd1023) ? 10'd1023 : sat(dist[{10*x+9}:{10*x}] + {we}))"
            L.append(f"  wire [9:0] c{v}_{j} = {expr};")
            terms.append((f"c{v}_{j}", f"4'd{j}"))
        # left-preferring min tree
        lvl = 0
        while len(terms) > 1:
            nxt = []
            for a in range(0, len(terms), 2):
                if a + 1 == len(terms): nxt.append(terms[a]); continue
                (va, ia), (vb, ib) = terms[a], terms[a + 1]; nm = f"m{v}_{lvl}_{a//2}"
                L.append(f"  wire [9:0] {nm}v = ({vb} < {va}) ? {vb} : {va}; wire [3:0] {nm}i = ({vb} < {va}) ? {ib} : {ia};")
                nxt.append((f"{nm}v", f"{nm}i"))
            terms = nxt; lvl += 1
        L.append(f"  wire [9:0] best{v} = {terms[0][0]}; wire [3:0] bi{v} = {terms[0][1]};")
        L.append(f"  wire imp{v} = best{v} < dist[{10*v+9}:{10*v}];")
    L.append("  function [9:0] sat(input [10:0] s); sat = s[10] ? 10'd1023 : s[9:0]; endfunction")
    L.append("  wire any = " + " | ".join(f"imp{v}" for v in range(V)) + ";")
    L.append("  always @(posedge clk) begin")
    L.append("    if (start) begin busy <= 1'b1;")
    for v in range(V):
        L.append(f"      dist[{10*v+9}:{10*v}] <= (!bnd && src == 7'd{v}) ? 10'd0 : 10'd1023; pred[{4*v+3}:{4*v}] <= 4'd15;")
    L.append("    end else if (busy) begin")
    L.append("      if (halt) busy <= 1'b0; else begin busy <= any;")
    for v in range(V):
        L.append(f"      if (imp{v}) begin dist[{10*v+9}:{10*v}] <= best{v}; pred[{4*v+3}:{4*v}] <= bi{v}; end")
    L.append("    end end")
    L.append("  end")
    L.append("endmodule")
    return "\n".join(L) + "\n"

def gen_tb(V, cand, eid, tag, ntest, H, seed=1):
    E = len(eid); rng = random.Random(seed); L = []
    L.append("`timescale 1ns/1ps"); L.append(f"module tb; reg clk = 0; reg start = 0; reg bnd = 0; reg [6:0] src = 0; reg [{6*E-1}:0] w;")
    L.append(f"  wire busy; wire [{10*V-1}:0] dist; wire [{4*V-1}:0] pred; integer errs = 0; integer cyc;")
    L.append(f"  relax_{tag} dut(.clk(clk), .start(start), .halt(1'b0), .bnd(bnd), .src(src), .w(w), .busy(busy), .dist(dist), .pred(pred));")
    L.append("  always #5 clk = ~clk;")
    L.append("  initial begin")
    for t in range(ntest):
        wv = [rng.randint(1, 63) if rng.random() < 0.5 else rng.randint(4, 24) for _ in range(E)]
        b = t % 4 == 0; s = -1 if b else rng.randrange(V)
        dist, pred, it = ref_wave(V, cand, eid, wv, s, 64)
        wbits = "".join(format(x, "06b") for x in reversed(wv))
        dbits = "".join(format(x, "010b") for x in reversed(dist)); pbits = "".join(format(x, "04b") for x in reversed(pred))
        L.append(f"    w = {6*E}'b{wbits}; bnd = {int(b)}; src = {max(s,0)}; @(negedge clk) start = 1; @(negedge clk) start = 0; cyc = 0;")
        L.append(f"    while (busy) begin @(negedge clk); cyc = cyc + 1; end")
        L.append(f"    if (dist !== {10*V}'b{dbits} || pred !== {4*V}'b{pbits} || cyc != {it}) begin errs = errs + 1; $display(\"MISMATCH test {t} cyc %0d expected {it}\", cyc); end")
    L.append(f"    $display(\"tests {ntest} mismatches %0d\", errs); $finish;")
    L.append("  end")
    L.append("endmodule")
    return "\n".join(L) + "\n"

if __name__ == "__main__":
    patch, basis, r, base, W, ntest = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    m = M.Model(basis, r, patch); g = Graph(m); V, cand, eid = window(g, base, W)
    tag = f"{patch}_{basis}_W{W}"
    os.makedirs(os.path.join(ROOT, "rtl"), exist_ok=True); os.makedirs(os.path.join(ROOT, "tb"), exist_ok=True)
    open(os.path.join(ROOT, "rtl", f"relax_{tag}.v"), "w").write(gen(V, cand, eid, tag))
    open(os.path.join(ROOT, "tb", f"tb_relax_{tag}.v"), "w").write(gen_tb(V, cand, eid, tag, ntest, 64))
    deg = [len(c) for c in cand]
    print(f"{tag}: vertices {V}, edges {len(eid)}, candidates {sum(deg)}, max degree {max(deg)}")
