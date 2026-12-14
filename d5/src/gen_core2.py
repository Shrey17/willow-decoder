"""q09: complete distance-5 decoder in Verilog, one design per patch and basis.

Differences from q02's bulk-window core (src/gen_core.py there, copied here unchanged):
  * one superset window graph covers all four window shapes (first window, bulk window, final 7-layer window, final 6-layer
    window); a one-hot `mode` input enables each candidate edge only in the shapes where it exists. Candidate order per vertex is
    a merge of the model's adjacency orders, checked to be consistent, so the left-preferring minimum tree breaks ties exactly as
    the model does in every shape.
  * P relaxation arrays run event waves in parallel; the boundary wave runs while the event list is being built.
  * R event distances are copied out of each array per clock (q02: one per clock).
  * groups: singletons are settled in one clock, each group is gathered in one clock (prefix count), two-event groups are
    decided directly (pair iff d < dB(a) + dB(b), the DP's own tie rule), larger groups go to the pull-form banded matcher.
  * glue (`dec_<tag>`): carries the cut parities into the next window, accumulates the logical flip over the shot.
Usage: gen_core2.py PATCH BASIS P R   -> rtl/dec_<patch>_<basis>_P<P>R<R>.v and build/map_<patch>_<basis>.npz
"""
import sys, os, json, numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import model as M, run
from gen_relax import window
from gen_core import keys_of
W, C, H, KMAX, KL = 8, 4, 8, 24, 32
NL = 12  # vertices per layer
SHAPES = [("first", 50, 0, 8, True), ("bulk", 50, 20, 8, True), ("fin7", 50, 44, 7, False), ("fin6", 13, 8, 6, False)]

def shape_info(patch, basis):
    """per shape: model, graph, base, Wn, open flag, keys (key -> global edge), order (per local vertex: list of keys)"""
    out = []
    cache = {}
    for name, r, base, Wn, opn in SHAPES:
        if r not in cache: m = M.Model(basis, r, patch); cache[r] = (m, run.Graph(m))
        m, g = cache[r]
        if not opn: assert base + Wn == g.nl, (name, base, Wn, g.nl)
        V, cand, eid = window(g, base, Wn); ks, order = keys_of(g, base, V, cand)
        out.append(dict(name=name, r=r, base=base, Wn=Wn, open=opn, V=V, keys=ks, order=order, g=g))
    return out

def merge(lists):
    """superset order: the bulk shape's order first, then keys of other shapes in order of first appearance. Ties are broken by a
    per-shape rank where a shape's own order differs from the superset order (see gen_relax2)."""
    res = list(lists[1])
    for L in lists:
        for kx in L:
            if kx not in res: res.append(kx)
    return res

def build(patch, basis):
    sh = shape_info(patch, basis)
    V = W * NL
    cand = []  # per vertex: list of (key, nbr local or -1 boundary / -2 open, modemask)
    for v in range(V):
        lists = [s["order"][v] if v < s["V"] else [] for s in sh]
        mg = merge(lists)
        row = []
        for kx in mg:
            mask = sum(1 << si for si, s in enumerate(sh) if v < s["V"] and kx in s["order"][v])
            a, b, L = kx
            if b == -1: nb = -1
            elif b >= V or (a == v and b >= V): nb = -2
            else: nb = b if a == v else a
            if b >= V: nb = -2
            ranks = tuple((s["order"][v].index(kx) if (v < s["V"] and kx in s["order"][v]) else 15) for s in sh)
            row.append((kx, nb, mask, ranks))
        cand.append(row)
    keys = sorted({kx for row in cand for (kx, nb, mk, rk) in row}, key=lambda k: (k[0], k[1], k[2]))
    eid = {kx: i for i, kx in enumerate(keys)}
    E = len(keys)
    # per-shape commit masks and carry masks
    LM, CM = [], []
    for si, s in enumerate(sh):
        lm = [0] * E; cm = [[0] * E for _ in range(NL)]
        for kx in s["keys"]:
            a, b, L = kx; i = eid[kx]
            la = a // NL; lb = (b // NL) if b >= 0 else la
            lmin, lmax = min(la, lb), max(la, lb)
            if s["open"]:
                com = lmax < W and lmin < C
                if com:
                    lm[i] = L
                    for y in (a, b):
                        if y >= 0 and y < V and y // NL >= C:
                            assert y // NL == C, ("edge spans past the commit line", kx)
                            cm[y - C * NL][i] = 1
            else:
                lm[i] = L
        LM.append(lm); CM.append(cm)
    return sh, cand, keys, eid, LM, CM

def gen_relax2(tag, V, cand, eid, PW):
    E = len(eid); L = []
    L.append(f"// Relaxation array over the superset window graph: {V} vertices, {E} edges; candidates enabled per window shape.")
    L.append(f"module relax2_{tag}(input clk, input start, input halt, input bnd, input [6:0] src, input [{6*E-1}:0] w, input [3:0] mode,")
    L.append(f"  output reg busy, output reg [{10*V-1}:0] dist, output reg [{PW*V-1}:0] pred);")
    L.append("  function [9:0] sat(input [10:0] s); sat = s[10] ? 10'd1023 : s[9:0]; endfunction")
    nrank = 0
    for v in range(V):
        terms = []
        # does every shape's order agree with the superset order? if not, compare (value, per-shape rank)
        cons = all([rk[si] for (kx, x, mk, rk) in cand[v] if rk[si] != 15] == sorted(rk[si] for (kx, x, mk, rk) in cand[v] if rk[si] != 15) for si in range(4))
        if os.environ.get("Q09_NORANK"): cons = True  # ablation: ignore per-shape tie order
        for j, (kx, x, mk, rk) in enumerate(cand[v]):
            i = eid[kx]; we = f"{{4'd0, w[{6*i+5}:{6*i}]}}"
            en = "1'b1" if mk == 15 else f"(|(mode & 4'd{mk}))"
            if x < 0: expr = f"(bnd ? {we} : 10'd1023)"
            else: expr = f"((dist[{10*x+9}:{10*x}] == 10'd1023) ? 10'd1023 : sat(dist[{10*x+9}:{10*x}] + {we}))"
            if mk != 15: expr = f"({en} ? {expr} : 10'd1023)"
            if cons:
                L.append(f"  wire [9:0] c{v}_{j} = {expr};")
            else:
                rr = [r if r != 15 else 15 for r in rk]
                rexpr = f"(mode[0] ? 4'd{rr[0]} : mode[1] ? 4'd{rr[1]} : mode[2] ? 4'd{rr[2]} : 4'd{rr[3]})"
                L.append(f"  wire [13:0] c{v}_{j} = {{{expr}, {rexpr}}};")
            terms.append((f"c{v}_{j}", f"{PW}'d{j}"))
        if not cons: nrank += 1
        wd = 10 if cons else 14
        lvl = 0
        while len(terms) > 1:
            nxt = []
            for a in range(0, len(terms), 2):
                if a + 1 == len(terms): nxt.append(terms[a]); continue
                (va, ia), (vb, ib) = terms[a], terms[a + 1]; nm = f"m{v}_{lvl}_{a//2}"
                L.append(f"  wire [{wd-1}:0] {nm}v = ({vb} < {va}) ? {vb} : {va}; wire [{PW-1}:0] {nm}i = ({vb} < {va}) ? {ib} : {ia};")
                nxt.append((f"{nm}v", f"{nm}i"))
            terms = nxt; lvl += 1
        if not cons: terms = [(terms[0][0] + "[13:4]", terms[0][1])]
        L.append(f"  wire [9:0] best{v} = {terms[0][0]}; wire [{PW-1}:0] bi{v} = {terms[0][1]};")
        L.append(f"  wire imp{v} = best{v} < dist[{10*v+9}:{10*v}];")
    L.append("  wire any = " + " | ".join(f"imp{v}" for v in range(V)) + ";")
    L.append(f"  // vertices with per-shape tie ranks: {nrank}")
    print("vertices needing per-shape tie ranks:", nrank)
    L.append("  always @(posedge clk) begin")
    L.append("    if (start) begin busy <= 1'b1;")
    for v in range(V):
        L.append(f"      dist[{10*v+9}:{10*v}] <= (!bnd && src == 7'd{v}) ? 10'd0 : 10'd1023; pred[{PW*v+PW-1}:{PW*v}] <= {PW}'d{(1<<PW)-1};")
    L.append("    end else if (busy) begin")
    L.append("      if (halt) busy <= 1'b0; else begin busy <= any;")
    for v in range(V):
        L.append(f"      if (imp{v}) begin dist[{10*v+9}:{10*v}] <= best{v}; pred[{PW*v+PW-1}:{PW*v}] <= bi{v}; end")
    L.append("    end end")
    L.append("  end")
    L.append("endmodule")
    return "\n".join(L) + "\n"

def gen_core2(tag, cand, eid, LM, CM, P, R, dpmod):
    V = W * NL; E = len(eid); h = NL
    maxc = max(len(r) for r in cand); PW = 4 if maxc <= 15 else 5; NONE = (1 << PW) - 1
    out = []; A = out.append
    A(gen_relax2(tag, V, cand, eid, PW))
    A(f"module core2_{tag}(input clk, input start, input [3:0] mode, input [{V-1}:0] syn, input [{6*E-1}:0] w,")
    A(f"  output reg done, output reg obs, output reg [{h-1}:0] carry, output reg [15:0] ncyc, output reg ovf);")
    A(f"  localparam V = {V}, E = {E}, H = {H}, KMAX = {KMAX}, KL = {KL}, P = {P}, R = {R};")
    A("  reg [4:0] stt; reg [5:0] k, kw, i, j, gi, m, t, jb; reg [95:0] rem; reg lst;")
    A(f"  reg [6:0] ev [0:31]; reg [9:0] DB [0:31]; reg [9:0] DD [0:23][0:31]; reg [{PW*V-1}:0] pmem [0:23]; reg [{PW*V-1}:0] predB;")
    A("  reg [31:0] adm [0:31]; reg [4:0] lab [0:31]; reg [5:0] mate [0:31]; reg [4:0] mem [0:31]; reg [5:0] pos [0:31]; reg [31:0] todo;")
    A(f"  reg [{E-1}:0] eflip; reg [6:0] tv, tgt; reg [5:0] pa; reg useB;")
    # arrays
    for p in range(P):
        A(f"  reg r_start{p}, r_bnd{p}; reg [6:0] r_src{p}; wire r_busy{p}; wire [{10*V-1}:0] r_dist{p}; wire [{PW*V-1}:0] r_pred{p};")
        A(f"  reg [1:0] aph{p}; reg [3:0] wc{p}; wire r_halt{p} = (wc{p} == H);")
        A(f"  relax2_{tag} RX{p}(.clk(clk), .start(r_start{p}), .halt(r_halt{p}), .bnd(r_bnd{p}), .src(r_src{p}), .w(w), .mode(mode), .busy(r_busy{p}), .dist(r_dist{p}), .pred(r_pred{p}));")
        A(f"  always @(posedge clk) begin if (r_start{p}) begin aph{p} <= 2'd1; wc{p} <= 0; end else if (aph{p} == 2'd1) aph{p} <= 2'd2;")
        A(f"    else if (aph{p} == 2'd2) begin if (r_busy{p}) wc{p} <= wc{p} + 1; else aph{p} <= 2'd3; end end")
    A("  wire alldone = " + " && ".join(f"(aph{p} == 2'd3 || aph{p} == 2'd0)" for p in range(P)) + ";")
    # DP
    ROW = "r" in os.environ.get("Q09_OPT", "")
    if ROW:
        A("  reg d_start; reg [5:0] d_m; reg [9:0] d_B; reg [59:0] d_D; reg [5:0] d_A; reg [4:0] d_L; wire d_done; wire [191:0] d_mate; wire [15:0] d_cyc;")
        A("  dppull6r DP(.clk(clk), .start(d_start), .m(d_m), .rB(d_B), .rD(d_D), .rA(d_A), .rL(d_L), .done(d_done), .matev(d_mate), .dpcyc(d_cyc));")
    else:
        A("  reg d_start; reg [5:0] d_m; reg [319:0] d_B; reg [1919:0] d_D; reg [191:0] d_A; reg [159:0] d_L; wire d_done; wire [191:0] d_mate; wire [15:0] d_cyc;")
        A(f"  {dpmod} DP(.clk(clk), .start(d_start), .m(d_m), .Bv(d_B), .Dv(d_D), .Av(d_A), .Lv(d_L), .done(d_done), .matev(d_mate), .dpcyc(d_cyc));")
    A("  function [9:0] dsym(input [5:0] a, input [5:0] b); begin")
    A("    if (a < kw) dsym = DD[a][b]; else if (b < kw) dsym = DD[b][a]; else dsym = 10'd1023; end endfunction")
    A("  function isadm(input [5:0] a, input [5:0] b); reg [9:0] x; begin x = dsym(a, b); isadm = (x != 10'd1023) && ({1'b0, x} <= {1'b0, DB[a]} + {1'b0, DB[b]}); end endfunction")
    A(f"  function [9:0] cedge(input [6:0] v, input [{PW-1}:0] c); begin cedge = 10'd1023; case ({{v, c}})")
    for v in range(V):
        for c, (kx, x, mk, rk) in enumerate(cand[v]): A(f"    {{7'd{v}, {PW}'d{c}}}: cedge = 10'd{eid[kx]};")
    A("    default: cedge = 10'd1023; endcase end endfunction")
    A(f"  function [7:0] cnbr(input [6:0] v, input [{PW-1}:0] c); begin cnbr = 8'd255; case ({{v, c}})")
    for v in range(V):
        for c, (kx, x, mk, rk) in enumerate(cand[v]): A(f"    {{7'd{v}, {PW}'d{c}}}: cnbr = 8'd{x if x >= 0 else 255};")
    A("    default: cnbr = 8'd255; endcase end endfunction")
    bits = lambda arr: f"{E}'b" + "".join(str(arr[i]) for i in reversed(range(E)))
    for si in range(4): A(f"  wire [{E-1}:0] LM{si} = {bits(LM[si])};")
    A(f"  wire [{E-1}:0] LMASK = " + " | ".join(f"({{{E}{{mode[{si}]}}}} & LM{si})" for si in range(4)) + ";")
    for q in range(h):
        for si in range(2): A(f"  wire [{E-1}:0] CM{q}_{si} = {bits(CM[si][q])};")
        A(f"  wire [{E-1}:0] CM{q} = ({{{E}{{mode[0]}}}} & CM{q}_0) | ({{{E}{{mode[1]}}}} & CM{q}_1);")
    A(f"  wire [{PW-1}:0] curp = useB ? predB[tv*{PW} +: {PW}] : pmem[pa][tv*{PW} +: {PW}];")
    A("  wire [9:0] cure = cedge(tv, curp); wire [7:0] curn = cnbr(tv, curp);")
    A("  integer a, b, z, q, cnt; reg [5:0] lastb; reg chg; reg [31:0] memb; reg [9:0] dab; reg [9:0] dcap;")
    if "t" in os.environ.get("Q09_OPT", ""):
        A(f"  reg [5:0] i2; reg [1:0] tA, tB; reg [{E-1}:0] ef;")
        for X in "AB":
            A(f"  reg [6:0] tv{X}, tgt{X}; reg [5:0] pa{X}; reg useB{X};")
            A(f"  wire [{PW-1}:0] curp{X} = useB{X} ? predB[tv{X}*{PW} +: {PW}] : pmem[pa{X}][tv{X}*{PW} +: {PW}];")
            A(f"  wire [9:0] cure{X} = cedge(tv{X}, curp{X}); wire [7:0] curn{X} = cnbr(tv{X}, curp{X});")
    A("  integer zl; reg [6:0] lsb; reg any; always @* begin lsb = 0; any = 0; for (zl = V - 1; zl >= 0; zl = zl - 1) if (rem[zl]) begin lsb = zl; any = 1; end end")
    A("  integer zr; reg [4:0] rlsb; always @* begin rlsb = 0; for (zr = 31; zr >= 0; zr = zr - 1) if (todo[zr]) rlsb = zr; end")
    A("  always @(posedge clk) begin")
    A("    " + " ".join(f"r_start{p} <= 0;" for p in range(P)) + " d_start <= 0;")
    A("    if (start) begin stt <= 1; rem <= syn; k <= 0; ncyc <= 0; done <= 0; ovf <= 0; eflip <= 0; lst <= 0;")
    A("      r_bnd0 <= 1; r_start0 <= 1; end")
    A("    else if (stt != 0 && stt != 31) begin ncyc <= ncyc + 1;")
    A("    case (stt)")
    # 1: list events while boundary wave runs on array 0
    OPT = os.environ.get("Q09_OPT", "")
    EARLY = "e" in OPT and P > 1
    A("      1: if (any) begin if (k < KL) begin ev[k] <= lsb; k <= k + 1; end else ovf <= 1; rem[lsb] <= 1'b0; end")
    if EARLY:  # idle arrays 1..P-1 take events 0..P-2 while the boundary wave is still running on array 0
        A("         else begin kw <= (k < KMAX) ? k : KMAX; stt <= 5'd20;")
        for p in range(1, P):
            A(f"           if ({p - 1} < k) begin r_bnd{p} <= 0; r_src{p} <= ev[{p - 1}]; r_start{p} <= 1; adm[{p - 1}] <= 32'd0; end")
        A("         end")
        A("      20: stt <= 2;")
    else:
        A("         else begin kw <= (k < KMAX) ? k : KMAX; stt <= 2; end")
    def start_batch(ix, ind):
        for p in range(P):
            A(f"{ind}if ({ix} + {p} < kw) begin r_bnd{p} <= 0; r_src{p} <= ev[{ix} + {p}]; r_start{p} <= 1;" + (f" adm[{ix} + {p}] <= 32'd0;" if "a" in OPT else "") + " end")
    if EARLY:
        A("      2: if (aph0 == 2'd3 && alldone) begin predB <= r_pred0; jb <= 0; stt <= 3;")
        for p in range(1, P): A(f"           if ({p - 1} < kw) pmem[{p - 1}] <= r_pred{p};")
        A("         end")
    else:
        A("      2: if (aph0 == 2'd3) begin predB <= r_pred0; jb <= 0; stt <= 3; end")
    A("      3: begin for (z = 0; z < R; z = z + 1) if (jb + z < k) DB[jb + z] <= r_dist0[ev[jb + z]*10 +: 10];")
    A("           for (a = 0; a < 32; a = a + 1) lab[a] <= a;")
    if EARLY:  # 3 -> 21: copy the early waves' distances (DB is ready now), then start the batch at event P-1
        A("           if (jb + R >= k) begin jb <= 0; stt <= 5'd21; end else jb <= jb + R; end")
        A("      21: begin")
        for p in range(1, P):
            A(f"           if ({p - 1} < kw) for (z = 0; z < R; z = z + 1) if (jb + z < k) begin dcap = r_dist{p}[ev[jb + z]*10 +: 10]; DD[{p - 1}][jb + z] <= dcap;")
            A(f"             adm[{p - 1}][jb + z] <= (jb + z != {p - 1}) && (dcap != 10'd1023) && ({{1'b0, dcap}} <= {{1'b0, DB[{p - 1}]}} + {{1'b0, DB[jb + z]}}); end")
        A(f"           if (jb + R >= k) begin i <= {P - 1}; if ({P - 1} < kw) begin")
        start_batch(f"{P - 1}", "             ")
        A("             stt <= 5; end else begin i <= kw; stt <= 9; end end else jb <= jb + R; end")
    elif "b" in OPT:  # start the first batch in the same clock as the last DB copy
        A("           if (jb + R >= k) begin i <= 0; if (kw != 0) begin")
        start_batch("0", "             ")
        A("             stt <= 5; end else begin i <= kw; stt <= 9; end end else jb <= jb + R; end")
    else:
        A("           if (jb + R >= k) begin i <= 0; stt <= 4; end else jb <= jb + R; end")
    # 4: start a batch of P waves
    A("      4: if (i < kw) begin")
    start_batch("i", "           ")
    A("           stt <= 5; end else begin i <= " + ("kw" if "a" in OPT else "0") + "; stt <= 9; end")
    A("      5: stt <= 6;")  # arrays enter phase 1 this clock
    A("      6: if (alldone) begin")
    for p in range(P):
        A(f"           if (i + {p} < kw) pmem[i + {p}] <= r_pred{p};")
    A("           jb <= 0; stt <= 7; end")
    A("      7: begin")
    for p in range(P):
        A(f"           if (i + {p} < kw) for (z = 0; z < R; z = z + 1) if (jb + z < k) begin dcap = r_dist{p}[ev[jb + z]*10 +: 10]; DD[i + {p}][jb + z] <= dcap;")
        if "a" in OPT:
            A(f"             adm[i + {p}][jb + z] <= (jb + z != i + {p}) && (dcap != 10'd1023) && ({{1'b0, dcap}} <= {{1'b0, DB[i + {p}]}} + {{1'b0, DB[jb + z]}});")
        A("           end")
    if "b" in OPT:
        A("           if (jb + R >= k) begin i <= i + P; if (i + P < kw) begin")
        start_batch("i + P", "             ")
        A("             stt <= 5; end else begin i <= " + ("kw" if "a" in OPT else "0") + "; stt <= 9; end end else jb <= jb + R; end")
    else:
        A("           if (jb + R >= k) begin i <= i + P; stt <= 4; end else jb <= jb + R; end")
    # 9: admissibility rows (one per clock), as q02 (with 'a': only rows of events without a wave, k > KMAX)
    A("      9: if (i < k) begin for (b = 0; b < 32; b = b + 1) adm[i][b] <= (b < k) && (b != i) && isadm(i, b); i <= i + 1; end")
    A("         else stt <= 10;")
    A("      10: begin chg = 0; for (a = 0; a < 32; a = a + 1) if (a < k) for (b = 0; b < 32; b = b + 1) if (b < k && adm[a][b] && lab[b] < lab[a]) begin lab[a] <= lab[b]; chg = 1; end")
    A("            if (!chg) begin")
    A("              for (a = 0; a < 32; a = a + 1) if (a < k && adm[a] == 32'd0) mate[a] <= 6'd62;")
    A("              for (a = 0; a < 32; a = a + 1) todo[a] <= (a < k) && (lab[a] == a) && (adm[a] != 32'd0);")
    A("              stt <= 11; end end")
    A("      11: if (todo != 32'd0) begin gi <= {1'b0, rlsb}; todo[rlsb] <= 1'b0;")
    A("            cnt = 0; for (b = 0; b < 32; b = b + 1) if (b < k && lab[b] == rlsb) begin mem[cnt] <= b; pos[b] <= cnt; cnt = cnt + 1; end")
    if "d" in OPT:  # start the matcher now; it consumes row t one clock after row t is written
        A("            m <= cnt; d_m <= cnt; t <= 0; if (cnt == 2) stt <= 5'd19; else begin d_start <= 1; stt <= 5'd13; end end")
    else:
        A("            m <= cnt; t <= 0; stt <= (cnt == 2) ? 5'd19 : 5'd13; end")
    TR2 = "t" in OPT
    A("          else begin i <= 0; " + ("i2 <= (k + 1) >> 1; tA <= 0; tB <= 0; " if TR2 else "") + "stt <= 16; end")
    A("      19: begin dab = dsym(mem[0], mem[1]);")
    A("            if ({1'b0, dab} < {1'b0, DB[mem[0]]} + {1'b0, DB[mem[1]]}) begin mate[mem[0]] <= {1'b0, mem[1]}; mate[mem[1]] <= {1'b0, mem[0]}; end")
    A("            else begin mate[mem[0]] <= 6'd62; mate[mem[1]] <= 6'd62; end stt <= 11; end")
    A("      13: if (t < m) begin d_m <= m;")
    RI = "" if ROW else "t*10 +: "
    A("            d_B" + ("" if ROW else "[t*10 +: 10]") + " <= DB[mem[t]];")
    A("            lastb = t; for (b = 0; b < 32; b = b + 1) if (b < k && adm[mem[t]][b] && lab[b] == gi && b > mem[t]) lastb = pos[b];")
    A("            d_L" + ("" if ROW else "[t*5 +: 5]") + " <= lastb - t;")
    A("            for (z = 1; z <= 6; z = z + 1) begin")
    A("              d_D[(" + ("" if ROW else "t*6 + ") + "z - 1)*10 +: 10] <= (t + z < m) ? dsym(mem[t], mem[t + z]) : 10'd0;")
    A("              d_A[" + ("" if ROW else "t*6 + ") + "z - 1] <= (t + z < m) ? adm[mem[t]][mem[t + z]] : 1'b0; end")
    A("            t <= t + 1; end")
    A("          else begin " + ("stt <= 15; end" if "d" in OPT else "d_start <= 1; stt <= 14; end"))
    A("      14: stt <= 15;")
    A("      15: if (d_done) begin for (z = 0; z < 32; z = z + 1) if (z < m) mate[mem[z]] <= (d_mate[z*6 +: 6] == 6'd62) ? 6'd62 : mem[d_mate[z*6 +: 6]];")
    A("            stt <= 11; end")
    if not TR2:
        A("      16: if (i < k) begin")
        A("            if (mate[i] == 6'd62) begin useB <= 1; tv <= ev[i]; tgt <= 7'd127; stt <= 17; end")
        A("            else if (mate[i] > i) begin if (i < kw) begin useB <= 0; pa <= i; tv <= ev[mate[i]]; tgt <= ev[i]; end")
        A("                                         else begin useB <= 0; pa <= mate[i]; tv <= ev[i]; tgt <= ev[mate[i]]; end stt <= 17; end")
        A("            else i <= i + 1; end")
        A("          else stt <= 18;")
        A(f"      17: if (tv == tgt || curp == {PW}'d{NONE}) begin i <= i + 1; stt <= 16; end")
        A("          else begin eflip[cure] <= ~eflip[cure]; if (curn == 8'd255) begin i <= i + 1; stt <= 16; end else tv <= curn[6:0]; end")
    else:
        # two tracers: A takes events [0, ceil(k/2)), B takes [ceil(k/2), k). tX = 0 pick next event, 1 walking, 2 finished.
        A("      16: begin ef = eflip;")
        for X, ix, lim in (("A", "i", "((k + 1) >> 1)"), ("B", "i2", "k")):
            A(f"            if (t{X} == 2'd0) begin")
            A(f"              if ({ix} < {lim}) begin")
            A(f"                if (mate[{ix}] == 6'd62) begin useB{X} <= 1; tv{X} <= ev[{ix}]; tgt{X} <= 7'd127; t{X} <= 2'd1; end")
            A(f"                else if (mate[{ix}] > {ix}) begin if ({ix} < kw) begin useB{X} <= 0; pa{X} <= {ix}; tv{X} <= ev[mate[{ix}]]; tgt{X} <= ev[{ix}]; end")
            A(f"                  else begin useB{X} <= 0; pa{X} <= mate[{ix}]; tv{X} <= ev[{ix}]; tgt{X} <= ev[mate[{ix}]]; end t{X} <= 2'd1; end")
            A(f"                else {ix} <= {ix} + 1; end")
            A(f"              else t{X} <= 2'd2; end")
            A(f"            else if (t{X} == 2'd1) begin")
            A(f"              if (tv{X} == tgt{X} || curp{X} == {PW}'d{NONE}) begin {ix} <= {ix} + 1; t{X} <= 2'd0; end")
            A(f"              else begin ef[cure{X}] = ~ef[cure{X}]; if (curn{X} == 8'd255) begin {ix} <= {ix} + 1; t{X} <= 2'd0; end else tv{X} <= curn{X}[6:0]; end end")
        A("            eflip <= ef; if (tA == 2'd2 && tB == 2'd2) stt <= 18; end")
    A("      18: begin obs <= ^(eflip & LMASK);")
    for q in range(h): A(f"            carry[{q}] <= ^(eflip & CM{q});")
    A("            done <= 1; stt <= 31; end")
    A("      default: ;")
    A("    endcase end")
    A("  end")
    A("endmodule")
    # glue
    A(f"module dec_{tag}(input clk, input wstart, input [3:0] mode, input [{V-1}:0] syn_raw, input [{6*E-1}:0] w,")
    A("  output done, output reg obs_acc, output [15:0] ncyc, output ovf);")
    A(f"  reg [{h-1}:0] carry_r; wire cobs; wire [{h-1}:0] ccar; reg pend; reg [3:0] mreg;")
    A(f"  wire [{V-1}:0] syn_in = mode[0] ? syn_raw : (syn_raw ^ {{{V-h}'d0, carry_r}});")
    A(f"  core2_{tag} CORE(.clk(clk), .start(wstart), .mode(mode), .syn(syn_in), .w(w), .done(done), .obs(cobs), .carry(ccar), .ncyc(ncyc), .ovf(ovf));")
    A("  always @(posedge clk) begin")
    A("    if (wstart) begin pend <= 1; mreg <= mode; end")
    A("    else if (pend && done) begin pend <= 0; obs_acc <= (mreg[0] ? 1'b0 : obs_acc) ^ cobs; carry_r <= (mreg[2] | mreg[3]) ? {" + str(h) + "{1'b0}} : ccar; end")
    A("  end")
    A("endmodule")
    return "\n".join(out) + "\n"

if __name__ == "__main__":
    patch, basis, P, R = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    dpmod = os.environ.get("Q09_DP", "dppull6t")
    sh, cand, keys, eid, LM, CM = build(patch, basis)
    tag = f"{patch}_{basis}_P{P}R{R}" + os.environ.get("Q09_SFX", "")
    neg = os.environ.get("Q09_NEG")  # negative control: flip the logical-flip bit of one bulk-shape edge entry
    if neg:
        i = int(neg); LM[1][i] ^= 1
    open(os.path.join(ROOT, "rtl", f"dec_{tag}.v"), "w").write(gen_core2(tag, cand, eid, LM, CM, P, R, dpmod))
    # map: superset edge keys and per-shape key lists for the stimulus writer
    json.dump({"keys": [list(k) for k in keys], "ncand": [len(r) for r in cand],
               "shapes": [{"name": s["name"], "Wn": s["Wn"], "V": s["V"], "nkeys": len(s["keys"])} for s in sh]},
              open(os.path.join(ROOT, "build", f"map_{patch}_{basis}.json"), "w"))
    print(tag, "superset edges", len(keys), "max candidates", max(len(r) for r in cand),
          "per-shape edges", [len(s["keys"]) for s in sh], "candidates total", sum(len(r) for r in cand))
