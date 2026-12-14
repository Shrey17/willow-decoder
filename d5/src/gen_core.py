"""Generate the full window core for one bulk window shape (open far side, W layers, commit C) and a test bench that replays windows
dumped from the model (src/hwm3.c). The core: event list -> boundary wave -> one wave per event (<= KMAX, <= H steps) -> distances at
events -> admissible pairs -> groups (label propagation, min index) -> banded matching unit per group -> path trace -> committed
logical flip and carry bits. Usage: gen_core.py PATCH BASIS R SPLIT NSHOTS [START]  (dumps windows of those shots, tests bulk ones)"""
import sys, os, ctypes, numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import model as M, run
from gen_relax import window, gen as gen_relax
W, C, H, KMAX, BAND, KL = 8, 4, 8, 24, 6, 32
INF = 1023

def keys_of(g, base, V, cand):
    """structural key per window edge: (local u, local x or -1 boundary / -2 open, L), and candidate order per vertex"""
    v0 = int(g.lstart[base]); ks = {}; order = []
    for v in range(V):
        row = []
        for e, x in cand[v]:
            a = v; b = x
            if b == -2:  # open far-side edge: keep the outside vertex so that edges to different outside vertices stay distinct
                o = int(g.ev[e]) if int(g.eu[e]) == v + v0 else int(g.eu[e]); b = o - v0
            k = (min(a, b), max(a, b), int(g.eL[e])) if b >= 0 else (a, b, int(g.eL[e]))
            ks[k] = e; row.append(k)
        order.append(row)
    return ks, order

def gen_core(tag, V, cand, eid, g, base):
    E = len(eid); h = (V // W); inv = {i: e for e, i in eid.items()}
    lay = lambda gv: int(g.lay[gv]) - base
    v0 = int(g.lstart[base])
    # per-edge constants
    Lc, carry_of = [], [[] for _ in range(h)]
    for i in range(E):
        e = inv[i]; u, x = int(g.eu[e]), int(g.ev[e])
        lu = lay(u); lx = lay(x) if x >= 0 else lu
        lmin, lmax = min(lu, lx), max(lu, lx)
        com = lmax < W and lmin < C
        Lc.append(1 if (com and g.eL[e]) else 0)
        if com:
            for y in (u, x):
                if y >= 0 and lay(y) == C: carry_of[(y - v0) - C * h].append(i)
    out = []
    A = out.append
    A(gen_relax(V, cand, eid, tag))
    A(f"module core_{tag}(input clk, input start, input [{V-1}:0] syn, input [{6*E-1}:0] w,")
    A(f"  output reg done, output reg obs, output reg [{h-1}:0] carry, output reg [15:0] ncyc, output reg ovf);")
    A(f"  localparam V = {V}, E = {E}, H = {H}, KMAX = {KMAX}, KL = {KL};")
    A("  reg [4:0] stt; reg [5:0] k, kw, i, j, gi, m, t; reg [3:0] wc; reg [95:0] rem;")
    A("  reg [6:0] ev [0:31]; reg [9:0] DB [0:31]; reg [9:0] DD [0:23][0:31]; reg [383:0] pmem [0:23]; reg [383:0] predB;")
    A("  reg [31:0] adm [0:31]; reg [4:0] lab [0:31]; reg [5:0] mate [0:31]; reg [4:0] mem [0:31]; reg [5:0] pos [0:31];")
    A(f"  reg [{E-1}:0] eflip; reg [6:0] tv, tgt; reg tracing; reg [5:0] pa; reg useB;")
    # relax instance
    A("  reg r_start, r_bnd; reg [6:0] r_src; wire r_busy; wire [959:0] r_dist; wire [383:0] r_pred; wire r_halt = (wc == H);")
    A(f"  relax_{tag} RX(.clk(clk), .start(r_start), .halt(r_halt), .bnd(r_bnd), .src(r_src), .w(w), .busy(r_busy), .dist(r_dist), .pred(r_pred));")
    # DP instance
    A("  reg d_start; reg [5:0] d_m; reg [319:0] d_B; reg [1919:0] d_D; reg [191:0] d_A; reg [159:0] d_L; wire d_done; wire [191:0] d_mate; wire [15:0] d_cyc;")
    A(f"  {os.environ.get('Q02_DP', 'dpband6')} DP(.clk(clk), .start(d_start), .m(d_m), .Bv(d_B), .Dv(d_D), .Av(d_A), .Lv(d_L), .done(d_done), .matev(d_mate), .dpcyc(d_cyc));")
    # symmetric distance
    A("  function [9:0] dsym(input [5:0] a, input [5:0] b); begin")
    A("    if (a < kw) dsym = DD[a][b]; else if (b < kw) dsym = DD[b][a]; else dsym = 10'd1023; end endfunction")
    A("  function isadm(input [5:0] a, input [5:0] b); reg [9:0] x; begin x = dsym(a, b); isadm = (x != 10'd1023) && ({1'b0, x} <= {1'b0, DB[a]} + {1'b0, DB[b]}); end endfunction")
    # candidate tables
    A("  function [9:0] cedge(input [6:0] v, input [3:0] c); begin cedge = 10'd1023; case ({v, c})")
    for v in range(V):
        for c, (e, x) in enumerate(cand[v]): A(f"    {{7'd{v}, 4'd{c}}}: cedge = 10'd{eid[e]};")
    A("    default: cedge = 10'd1023; endcase end endfunction")
    A("  function [7:0] cnbr(input [6:0] v, input [3:0] c); begin cnbr = 8'd255; case ({v, c})")
    for v in range(V):
        for c, (e, x) in enumerate(cand[v]): A(f"    {{7'd{v}, 4'd{c}}}: cnbr = 8'd{x if x >= 0 else 255};")
    A("    default: cnbr = 8'd255; endcase end endfunction")
    A(f"  wire [{E-1}:0] LMASK = {E}'b" + "".join(str(Lc[i]) for i in reversed(range(E))) + ";")
    for q in range(h):
        A(f"  wire [{E-1}:0] CM{q} = {E}'b" + "".join("1" if i in carry_of[q] else "0" for i in reversed(range(E))) + ";")
    A("  wire [3:0] curp = useB ? predB[tv*4 +: 4] : pmem[pa][tv*4 +: 4];")
    A("  wire [9:0] cure = cedge(tv, curp); wire [7:0] curn = cnbr(tv, curp);")
    A("  integer a, b, z; reg [5:0] lastb; reg chg;")
    # lowest set bit of rem
    A("  integer zl; reg [6:0] lsb; reg any; always @* begin lsb = 0; any = 0; for (zl = V - 1; zl >= 0; zl = zl - 1) if (rem[zl]) begin lsb = zl; any = 1; end end")
    A("  always @(posedge clk) begin")
    A("    r_start <= 0; d_start <= 0;")
    A("    if (start) begin stt <= 1; rem <= syn; k <= 0; ncyc <= 0; done <= 0; ovf <= 0; eflip <= 0; wc <= 0; end")
    A("    else if (stt != 0 && stt != 31) begin ncyc <= ncyc + 1;")
    A("    case (stt)")
    # 1: list events
    A("      1: if (any) begin if (k < KL) begin ev[k] <= lsb; k <= k + 1; end else ovf <= 1; rem[lsb] <= 1'b0; end")
    A("         else begin kw <= (k < KMAX) ? k : KMAX; r_bnd <= 1; r_start <= 1; wc <= 0; stt <= 2; end")
    # 2: boundary wave running (one clock after start the array is loaded)
    A("      2: stt <= 3;")
    A("      3: if (r_busy) wc <= wc + 1; else begin predB <= r_pred; i <= 0; stt <= 4; end")
    A("      4: if (i < k) begin DB[i] <= r_dist[ev[i]*10 +: 10]; i <= i + 1; end else begin i <= 0; stt <= 5; end")
    # 5: start wave i
    A("      5: if (i < kw) begin r_bnd <= 0; r_src <= ev[i]; r_start <= 1; wc <= 0; stt <= 6; end else begin i <= 0; stt <= 9; end")
    A("      6: stt <= 7;")
    A("      7: if (r_busy) wc <= wc + 1; else begin pmem[i] <= r_pred; j <= 0; stt <= 8; end")
    A("      8: if (j < k) begin DD[i][j] <= r_dist[ev[j]*10 +: 10]; j <= j + 1; end else begin i <= i + 1; stt <= 5; end")
    # 9: admissibility rows
    A("      9: if (i < k) begin for (b = 0; b < 32; b = b + 1) adm[i][b] <= (b < k) && (b != i) && isadm(i, b); lab[i] <= i; i <= i + 1; end")
    A("         else stt <= 10;")
    # 10: label propagation until stable
    A("      10: begin chg = 0; for (a = 0; a < 32; a = a + 1) if (a < k) for (b = 0; b < 32; b = b + 1) if (b < k && adm[a][b] && lab[b] < lab[a]) begin lab[a] <= lab[b]; chg = 1; end")
    A("            if (!chg) begin gi <= 0; stt <= 11; end end")
    # 11: next group root
    A("      11: if (gi < k) begin if (lab[gi] == gi) begin m <= 0; j <= 0; stt <= 12; end else gi <= gi + 1; end else begin i <= 0; stt <= 16; end")
    # 12: gather members of group gi
    A("      12: if (j < k) begin if (lab[j] == gi) begin mem[m] <= j; pos[j] <= m; m <= m + 1; end j <= j + 1; end")
    A("          else if (m == 1) begin mate[gi] <= 6'd62; gi <= gi + 1; stt <= 11; end else begin t <= 0; d_m <= m; stt <= 13; end")
    # 13: build DP inputs row by row
    A("      13: if (t < m) begin")
    A("            d_B[t*10 +: 10] <= DB[mem[t]];")
    A("            lastb = t; for (b = 0; b < 32; b = b + 1) if (b < k && adm[mem[t]][b] && lab[b] == gi && b > mem[t]) lastb = pos[b];")
    A("            d_L[t*5 +: 5] <= lastb - t;")
    A("            for (z = 1; z <= 6; z = z + 1) begin")
    A("              d_D[(t*6 + z - 1)*10 +: 10] <= (t + z < m) ? dsym(mem[t], mem[t + z]) : 10'd0;")
    A("              d_A[t*6 + z - 1] <= (t + z < m) ? adm[mem[t]][mem[t + z]] : 1'b0; end")
    A("            t <= t + 1; end")
    A("          else begin d_start <= 1; stt <= 14; end")
    A("      14: stt <= 15;")
    A("      15: if (d_done) begin for (z = 0; z < 32; z = z + 1) if (z < m) mate[mem[z]] <= (d_mate[z*6 +: 6] == 6'd62) ? 6'd62 : mem[d_mate[z*6 +: 6]];")
    A("            gi <= gi + 1; stt <= 11; end")
    # 16: trace paths, event by event
    A("      16: if (i < k) begin")
    A("            if (mate[i] == 6'd62) begin useB <= 1; tv <= ev[i]; tgt <= 7'd127; stt <= 17; end")
    A("            else if (mate[i] > i) begin if (i < kw) begin useB <= 0; pa <= i; tv <= ev[mate[i]]; tgt <= ev[i]; end")
    A("                                         else begin useB <= 0; pa <= mate[i]; tv <= ev[i]; tgt <= ev[mate[i]]; end stt <= 17; end")
    A("            else i <= i + 1; end")
    A("          else stt <= 18;")
    A("      17: if (tv == tgt || curp == 4'd15) begin i <= i + 1; stt <= 16; end")
    A("          else begin eflip[cure] <= ~eflip[cure]; if (curn == 8'd255) begin i <= i + 1; stt <= 16; end else tv <= curn[6:0]; end")
    # 18: commit
    A("      18: begin obs <= ^(eflip & LMASK);")
    for q in range(h): A(f"            carry[{q}] <= ^(eflip & CM{q});")
    A("            done <= 1; stt <= 31; end")
    A("    endcase end")
    A("  end")
    A("endmodule")
    return "\n".join(out) + "\n"

if __name__ == "__main__":
    patch, basis, r, split, nsh = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5])
    start = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    m = M.Model(basis, r, patch); g = run.Graph(m)
    base_ref = 20 if r >= 40 else 8
    V, cand, eid = window(g, base_ref, W); tag = f"{patch}_{basis}_W{W}c" + ("" if os.environ.get("Q02_DP", "dpband6") == "dpband6" else "p")
    kref, oref = keys_of(g, base_ref, V, cand)
    open(os.path.join(ROOT, "rtl", f"core_{tag}.v"), "w").write(gen_core(tag, V, cand, eid, g, base_ref))
    # dump windows from the model
    L = ctypes.CDLL(os.path.join(ROOT, "build", "libhwm3.so")); L.decode.restype = ctypes.c_int
    vt = f"{patch}_{basis}_r{r}_{split}{start}_{nsh}" + ("" if os.environ.get("Q02_DP", "dpband6") == "dpband6" else "p")
    wd = os.path.join(ROOT, "build", f"core_windows_{vt}.bin"); L.set_wdump(wd.encode(), ctypes.c_long(10 ** 9))
    D, O, idx = M.load(basis, r, split, start, nsh, patch=patch); syn = D[:, m.memdets]
    wq = np.clip(np.round(run.weights(m, D) / 0.25), 1, 63).astype(np.uint8)
    pr, st, wm = run.hw_decode(L, g, syn, wq, W, C, H, -BAND, KMAX, 1)
    nw = L.close_wdump()
    raw = open(wd, "rb").read(); q = 0; vec = []; exp = []; skipped = {"topology": 0, "k>32": 0}; kmaxs = 0
    E = len(eid); inv = {i: e for e, i in eid.items()}
    cache = {}
    assert len(kref) == len(eid), (len(kref), len(eid))
    while q < len(raw):
        s, base, kk, of, cm, nv = np.frombuffer(raw[q:q + 24], dtype=np.int32); q += 24; sw = np.frombuffer(raw[q:q + nv], dtype=np.uint8); q += nv
        if base not in cache:
            Vb, cb, eb = window(g, int(base), W); kb, ob = keys_of(g, int(base), Vb, cb)
            cache[base] = (kb if (Vb == V and ob == oref and set(kb) == set(kref)) else None)
        kb = cache[base]
        if kb is None: skipped["topology"] += 1; continue
        if kk > 32: skipped["k>32"] += 1; continue
        # weights in reference local order: reference local edge i has key kr -> this window's global edge
        wl = [int(wq[s, kb[kr]]) for kr in (sorted(kref, key=lambda kr: eid[kref[kr]]))]
        wbits = 0
        for i_, x in enumerate(wl): wbits |= x << (6 * i_)
        sbits = 0
        for v_, x in enumerate(sw): sbits |= int(x) << v_
        vec.append(format((sbits << (6 * E)) | wbits, f"0{(V + 6 * E + 3) // 4}x")); exp.append(format((int(cm) << 1) | int(of), "04x")); kmaxs = max(kmaxs, int(kk))
    open(os.path.join(ROOT, "tb", f"core_vec_{vt}.hex"), "w").write("\n".join(vec) + "\n")
    open(os.path.join(ROOT, "tb", f"core_exp_{vt}.hex"), "w").write("\n".join(exp) + "\n")
    N = len(vec); h = V // W
    tb = f"""`timescale 1ns/1ps
module tb; reg clk = 0; always #5 clk = ~clk;
  reg start = 0; reg [{V-1}:0] syn; reg [{6*E-1}:0] w; wire done, obs, ovf; wire [{h-1}:0] carry; wire [15:0] ncyc;
  reg [{V + 6*E - 1}:0] vec [0:{N-1}]; reg [15:0] exp [0:{N-1}]; integer n, errs = 0, maxc = 0; reg [15:0] e; real sumc = 0;
  core_{tag} dut(.clk(clk), .start(start), .syn(syn), .w(w), .done(done), .obs(obs), .carry(carry), .ncyc(ncyc), .ovf(ovf));
  initial begin
    $readmemh("../tb/core_vec_{vt}.hex", vec); $readmemh("../tb/core_exp_{vt}.hex", exp);
    for (n = 0; n < {N}; n = n + 1) begin
      {{syn, w}} = vec[n]; e = exp[n];
      @(negedge clk) start = 1; @(negedge clk) start = 0;
      while (!done) @(negedge clk);
      if (obs !== e[0] || carry !== e[{h}:1]) begin errs = errs + 1; if (errs < 6) $display("MISMATCH window %0d obs %0d/%0d carry %h/%h", n, obs, e[0], carry, e[{h}:1]); end
      sumc = sumc + ncyc; if (ncyc > maxc) maxc = ncyc;
    end
    $display("windows %0d mismatches %0d core clocks mean %0.1f max %0d", {N}, errs, sumc / {N}, maxc); $finish;
  end
endmodule
"""
    open(os.path.join(ROOT, "tb", f"tb_core_{vt}.v"), "w").write(tb)
    print(f"{tag}: model windows dumped {nw}, tested {N}, skipped {skipped}, max events {kmaxs}, model errors on these shots {int((pr != O).sum())} of {len(O)}")
