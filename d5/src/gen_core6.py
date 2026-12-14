"""q14: q13's decoder (gen_core3, q13c) with the controller's long priority chains replaced by balanced logic and a few
reads moved into registers kept equal to the value they replace (checked in simulation every clock). Same clocks.
q13 notes follow.
q13: q09's decoder (gen_core2.py, options abdtr) with the controller's large memories restructured so that synthesis does not
build multi-port memories out of logic. The algorithm, the state machine and every clock are unchanged; only how the
controller stores and reads its tables differs:

  * DD (24 x 32 distances), adm (32 x 32 admissibility bits), DB (32 boundary distances) and pmem (24 predecessor rows) are
    flat registers written only at constant positions. Row i+p is always written by array p and column jb+z by copy lane z,
    because i steps by P and jb by R; so every register has exactly one write source (q09: 32 variable-index write ports).
  * stt 13 (matcher rows) reads one DD row (row mem[t]) and picks six columns, instead of six arbitrary 2-D reads. This is exact
    because group members are listed in increasing order, so when mem[t] >= kw every later member is too and dsym = 1023.
  * stt 9 (rows of events without a wave) only ever runs with i in [24, 31] (i starts at kw, and runs only when k > 24 = KMAX),
    so dsym(i, b) = DD[b][i] for b < kw, an 8-way column read per row.
  * stt 19 reads the same port as the first matcher row (t = 0 there), so dsym(mem[0], mem[1]) needs no extra read.
  * the path tracers read the predecessor row through a case on pa, then the vertex nibble. With Q13_PMEM=bram the predecessor
    rows instead live in block RAM addressed by the tracer's next state (see gen_tracer_bram), so reads stay one per clock.
Simulation-only checks (`ifdef VERILATOR, $stop) assert each of the facts above on every replayed window.
Usage: gen_core3.py PATCH BASIS P R   -> rtl/dec_<patch>_<basis>_P<P>R<R>q13.v
"""
import sys, os, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
os.environ["Q09_OPT"] = "abdtr"
import gen_core2 as G
from gen_core2 import W, C, H, KMAX, KL, NL, build, gen_relax2


def bor(ts):
    """OR of terms: flat (as q13/q14a-d) or, with Q14_BAL=1, bracketed as a balanced tree so synthesis maps it in log depth."""
    ts = list(ts)
    if not ts: return ""
    if os.environ.get("Q14_BAL") != "1": return " | ".join(ts)
    while len(ts) > 1:
        ts = [f"({ts[i]} | {ts[i+1]})" if i + 1 < len(ts) else ts[i] for i in range(0, len(ts), 2)]
    return ts[0]


def tree(A, name, items, dw):
    """Balanced priority select. items: list of (valid_expr, data_expr) in increasing priority (the last valid one wins,
    as in a for-loop of if-assignments). Emits wires {name}_v (any valid) and {name}_d (winning data, 0 if none)."""
    lvl = 0
    for n, (v, d) in enumerate(items):
        A(f"  wire {name}_v0_{n} = {v}; wire [{dw-1}:0] {name}_d0_{n} = {d};")
    cnt = len(items)
    while cnt > 1:
        nxt = (cnt + 1) // 2
        for n in range(nxt):
            lo, hi = 2 * n, 2 * n + 1
            if hi < cnt:
                A(f"  wire {name}_v{lvl+1}_{n} = {name}_v{lvl}_{hi} | {name}_v{lvl}_{lo}; wire [{dw-1}:0] {name}_d{lvl+1}_{n} = {name}_v{lvl}_{hi} ? {name}_d{lvl}_{hi} : {name}_d{lvl}_{lo};")
            else:
                A(f"  wire {name}_v{lvl+1}_{n} = {name}_v{lvl}_{lo}; wire [{dw-1}:0] {name}_d{lvl+1}_{n} = {name}_d{lvl}_{lo};")
        lvl += 1; cnt = nxt
    A(f"  wire {name}_v = {name}_v{lvl}_0; wire [{dw-1}:0] {name}_d = {name}_d{lvl}_0;")


def gen_core3(tag, cand, eid, LM, CM, P, R):
    V = W * NL; E = len(eid); h = NL
    assert 32 % R == 0 and KMAX % P == 0
    maxc = max(len(r) for r in cand); PW = 4 if maxc <= 15 else 5; NONE = (1 << PW) - 1
    NB = 32 // R  # column blocks
    out = []; A = out.append
    A(gen_relax2(tag, V, cand, eid, PW))
    A(f"module core2_{tag}(input clk, input start, input [3:0] mode, input [{V-1}:0] syn, input [{6*E-1}:0] w,")
    A(f"  output reg done, output reg obs, output reg [{h-1}:0] carry, output reg [15:0] ncyc, output reg ovf, output fin, output pre, output obs_c, output [{h-1}:0] carry_c, output afree);")
    A(f"  localparam V = {V}, E = {E}, H = {H}, KMAX = {KMAX}, KL = {KL}, P = {P}, R = {R};")
    A("  reg [4:0] stt; reg [5:0] k, kw, i, j, gi, m, t, jb; reg [95:0] rem; reg lst; reg [3:0] mode_q;")
    A(f"  reg [6:0] ev [0:31]; reg [319:0] DBf; reg [7679:0] DDf; reg [{PW*V-1}:0] predB; reg [1023:0] admf;")
    DDB = os.environ.get("Q14_DDB") == "1"
    OH = os.environ.get("Q14_OH") == "1"; MB = os.environ.get("Q14_MB") == "1"
    BR = os.environ.get("Q13_PMEM") == "bram"; LP = {1: 0, 2: 1, 4: 2}[P]
    if not BR:
        for r in range(KMAX): A(f"  reg [{PW*V-1}:0] pm{r};")
    else:  # predecessor rows in block RAM: bank p holds rows p, p+P, ...; one write port (stt 6), registered reads per tracer
        for p in range(P):
            A(f"  (* ram_style = \"block\" *) reg [{PW*V-1}:0] pmb{p} [0:{KMAX//P - 1}];")
            A(f"  always @(posedge clk) if (!start && stt == 5'd6 && alldone && i + {p} < kw) pmb{p}[i >> {LP}] <= r_pred{p};")
    A("  reg [4:0] lab [0:31]; reg [5:0] mate [0:31]; reg [4:0] mem [0:31]; reg [5:0] pos [0:31]; reg [31:0] todo;")
    A(f"  reg [{E-1}:0] eflip;")
    for p in range(P):
        A(f"  reg r_start{p}, r_bnd{p}; reg [6:0] r_src{p}; wire r_busy{p}; wire [{10*V-1}:0] r_dist{p}; wire [{PW*V-1}:0] r_pred{p};")
        A(f"  reg [1:0] aph{p}; reg [3:0] wc{p}; wire r_halt{p} = (wc{p} == H);")
        A(f"  relax2_{tag} RX{p}(.clk(clk), .start(r_start{p}), .halt(r_halt{p}), .bnd(r_bnd{p}), .src(r_src{p}), .w(w), .mode(mode), .busy(r_busy{p}), .dist(r_dist{p}), .pred(r_pred{p}));")
        A(f"  always @(posedge clk) begin if (r_start{p}) begin aph{p} <= 2'd1; wc{p} <= 0; end else if (aph{p} == 2'd1) aph{p} <= 2'd2;")
        A(f"    else if (aph{p} == 2'd2) begin if (r_busy{p}) wc{p} <= wc{p} + 1; else aph{p} <= 2'd3; end end")
    A("  wire alldone = " + " && ".join(f"(aph{p} == 2'd3 || aph{p} == 2'd0)" for p in range(P)) + ";")
    A("  reg d_start; reg [5:0] d_m; reg [9:0] d_B; reg [59:0] d_D; reg [5:0] d_A; reg [4:0] d_L; wire d_done; wire [191:0] d_mate; wire [15:0] d_cyc;")
    A("  " + ("dppull6q" if os.environ.get("Q14_DPQ") == "1" else "dppull6r") + " DP(.clk(clk), .start(d_start), .m(d_m), .rB(d_B), .rD(d_D), .rA(d_A), .rL(d_L), .done(d_done), .matev(d_mate), .dpcyc(d_cyc));")
    # ---- copy lanes: distance of event jb+z from array p's source, and its admissibility bit
    for z in range(R): A(f"  reg [6:0] evz{z}; reg [9:0] DBjz{z};  // q14: kept equal to ev[jb+{z}] and DBf column jb+{z} (checked below)")
    for p in range(P):
        A(f"  wire [9:0] DBip{p} = DBf[(i + {p})*10 +: 10];")
        for z in range(R):
            A(f"  wire [9:0] dc{p}_{z} = r_dist{p}[evz{z}*10 +: 10];")
            A(f"  wire ad{p}_{z} = (({{1'b0, jb}} + 7'd{z}) != ({{1'b0, i}} + 7'd{p})) && (dc{p}_{z} != 10'd1023) && ({{1'b0, dc{p}_{z}}} <= {{1'b0, DBip{p}}} + {{1'b0, DBjz{z}}});")
    # ---- stt 9: rows i in [24, 31]; dsym(i, b) = DD[b][i] for b < kw
    A("  wire [9:0] DBi = DBf[i*10 +: 10]; wire [31:0] adm9;")
    for b in range(32):
        if b < KMAX:
            if DDB: A(f"  wire [9:0] x9_{b} = (6'd{b} < kw) ? DDc[({b*8} + i[2:0])*10 +: 10] : 10'd1023;")
            else: A(f"  wire [9:0] x9_{b} = (6'd{b} < kw) ? DDf[({b*32} + {{2'b11, i[2:0]}})*10 +: 10] : 10'd1023;")
            A(f"  assign adm9[{b}] = (6'd{b} < k) && (6'd{b} != i) && (x9_{b} != 10'd1023) && ({{1'b0, x9_{b}}} <= {{1'b0, DBi}} + {{1'b0, DBf[{b*10} +: 10]}});")
        else:
            A(f"  assign adm9[{b}] = 1'b0;  // b >= KMAX >= kw: dsym = 1023")
    # ---- stt 13 / 19: one DD row (row mem[t]) and six columns
    A("  reg [4:0] mt; wire mtv = ({1'b0, mt} < kw); reg [319:0] ddrow;  // q14: mt kept equal to mem[t]")
    if not DDB:
        A("  always @* case (mt)")
        for r in range(KMAX): A(f"    5'd{r}: ddrow = DDf[{r*320} +: 320];")
        A("    default: ddrow = {32{10'd1023}}; endcase")
    else:
        A("  reg [1919:0] DDc;  // q14f: columns 24..31 of DD in flip-flops, for stt 9")
        A("  wire [4:0] mt_nx = (!start && stt == 5'd11 && todo != 32'd0) ? ((gcnt > 6'd0) ? mnew0 : mem[0]) : ((!start && stt == 5'd13 && t < m) ? mz1 : mt);")
        for cb in range(NB):
            A(f"  (* ram_style = \"block\" *) reg [{10*R-1}:0] ddb{cb} [0:31]; reg [{10*R-1}:0] ddq{cb};")
            A(f"  always @(posedge clk) if (!start && stt == 5'd7 && jb == 6'd{cb*R} && i < kw) ddb{cb}[i[4:0]] <= {{" + ", ".join(f"dc0_{z}" for z in reversed(range(R))) + "};")
            A(f"  always @(posedge clk) ddq{cb} <= ddb{cb}[mt_nx];")
        A("  always @* ddrow = {" + ", ".join(f"ddq{cb}" for cb in reversed(range(NB))) + "};")
        A("`ifdef VERILATOR")
        A("  reg [319:0] ddrow_ref; always @* case (mt)")
        for r in range(KMAX): A(f"    5'd{r}: ddrow_ref = DDf[{r*320} +: 320];")
        A("    default: ddrow_ref = {32{10'd1023}}; endcase")
        A("  always @(posedge clk) if (!start && ((stt == 5'd13 && t < m) || stt == 5'd19) && mtv) begin")
        for c in range(32):
            A(f"    if (6'd{c} < k && ddrow[{c*10} +: 10] != ddrow_ref[{c*10} +: 10]) begin $display(\"Q14ASSERT ddrow col {c}\"); $stop; end")
        A("  end")
        A("`endif")
    A("  wire [31:0] admrow = admf[mt*32 +: 32]; wire [9:0] DBmt = DBf[mt*10 +: 10];")
    for z in range(1, 7):
        A(f"  reg [4:0] mz{z}; wire [9:0] dz{z} = mtv ? ddrow[mz{z}*10 +: 10] : 10'd1023;  // q14: mz{z} kept equal to mem[t+{z}]")
    A("  wire [9:0] DBm1 = DBf[mz1*10 +: 10]; wire [4:0] mem_t7 = mem[t + 7];")
    # ---- ROM functions for the tracers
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
    A(f"  wire [{E-1}:0] LMASK = " + bor(f"({{{E}{{mode_q[{si}]}}}} & LM{si})" for si in range(4)) + ";")
    for q in range(h):
        for si in range(2): A(f"  wire [{E-1}:0] CM{q}_{si} = {bits(CM[si][q])};")
        A(f"  wire [{E-1}:0] CM{q} = ({{{E}{{mode_q[0]}}}} & CM{q}_0) | ({{{E}{{mode_q[1]}}}} & CM{q}_1);")
    A("  integer a, b, z, q, cnt; reg [5:0] lastb; reg chg; reg [31:0] memb; reg [9:0] dab;")
    A(f"  reg [5:0] i2; reg [1:0] tA, tB; reg [{E-1}:0] ef;")
    for X in "AB":
        A(f"  reg [6:0] tv{X}, tgt{X}; reg [5:0] pa{X}; reg useB{X}; reg [{PW*V-1}:0] prow{X};")
        if not BR:
            A(f"  always @* case (pa{X})")
            for r in range(KMAX): A(f"    6'd{r}: prow{X} = pm{r};")
            A(f"    default: prow{X} = {PW*V}'d0; endcase")
        else:  # the block RAM is addressed by the tracer's next row, so its registered output always belongs to the current pa
            ix, lim = ("i", "((k + 1) >> 1)") if X == "A" else ("i2", "k")
            A(f"  reg [5:0] pa{X}_n; always @* begin pa{X}_n = pa{X};")
            A(f"    if (!start && stt == 5'd16 && t{X} == 2'd0 && {ix} < {lim} && mate[{ix}] != 6'd62 && mate[{ix}] > {ix}) pa{X}_n = ({ix} < kw) ? {ix} : mate[{ix}]; end")
            for p in range(P):
                A(f"  reg [{PW*V-1}:0] rd{X}{p}; always @(posedge clk) rd{X}{p} <= pmb{p}[pa{X}_n >> {LP}];")
            if P == 1: A(f"  always @* prow{X} = rd{X}0;")
            else:
                A(f"  always @* case (pa{X}[{LP-1}:0])")
                for p in range(P): A(f"    {LP}'d{p}: prow{X} = rd{X}{p};")
                A(f"    default: prow{X} = rd{X}0; endcase")
        if not OH:
            A(f"  wire [{PW-1}:0] curp{X} = useB{X} ? predB[tv{X}*{PW} +: {PW}] : prow{X}[tv{X}*{PW} +: {PW}];")
            A(f"  wire [9:0] cure{X} = cedge(tv{X}, curp{X}); wire [7:0] curn{X} = cnbr(tv{X}, curp{X});")
            A(f"  wire cnone{X} = (curp{X} == {PW}'d{NONE}); wire teq{X} = (tv{X} == tgt{X});")
        else:
            A(f"  reg [{V-1}:0] tvo{X}, tgo{X};  // q14b: one-hot copies of tv{X} and tgt{X} (tgt 127 -> 0)")
            for v in range(V):
                A(f"  wire [{PW-1}:0] cv{X}_{v} = useB{X} ? predB[{v*PW} +: {PW}] : prow{X}[{v*PW} +: {PW}];")
                ed = " : ".join(f"(cv{X}_{v} == {PW}'d{c}) ? 10'd{eid[kx]}" for c, (kx, x, mk, rk) in enumerate(cand[v]))
                nb = " : ".join(f"(cv{X}_{v} == {PW}'d{c}) ? 8'd{x if x >= 0 else 255}" for c, (kx, x, mk, rk) in enumerate(cand[v]))
                A(f"  wire [9:0] ed{X}_{v} = " + (ed + " : 10'd1023;" if ed else "10'd1023;"))
                A(f"  wire [7:0] nb{X}_{v} = " + (nb + " : 8'd255;" if nb else "8'd255;"))
            A(f"  wire [9:0] cure{X} = " + bor(f"({{10{{tvo{X}[{v}]}}}} & ed{X}_{v})" for v in range(V)) + ";")
            A(f"  wire [7:0] curn{X} = " + bor(f"({{8{{tvo{X}[{v}]}}}} & nb{X}_{v})" for v in range(V)) + ";")
            A(f"  wire cnone{X} = " + bor(f"(tvo{X}[{v}] & (cv{X}_{v} == {PW}'d{NONE}))" for v in range(V)) + ";")
            A(f"  wire teq{X} = " + (bor(f"(tvo{X}[{v}] & tgo{X}[{v}])" for v in range(V)) if os.environ.get("Q14_BAL") == "1" else f"|(tvo{X} & tgo{X})") + ";")
            ix = "i" if X == "A" else "i2"
            A(f"  wire [6:0] oev{X} = ev[{ix}]; wire [6:0] oem{X} = ev[mate[{ix}]]; wire [{V-1}:0] ohev{X}, ohem{X}, ohcn{X};")
            for v in range(V):
                A(f"  assign ohev{X}[{v}] = (oev{X} == 7'd{v}); assign ohem{X}[{v}] = (oem{X} == 7'd{v}); assign ohcn{X}[{v}] = (curn{X}[6:0] == 7'd{v});")
    for X in "AB":  # q14: the edge toggled by tracer X this clock (stt 16), one compare per edge
        A(f"  wire tog{X} = (t{X} == 2'd1) && !(teq{X} || cnone{X}); wire [{E-1}:0] tg{X};")
        for e in range(E): A(f"  assign tg{X}[{e}] = tog{X} && (cure{X} == 10'd{e});")
    LITE = os.environ.get("Q13_LITE") == "1"
    if LITE:
        # gather: members of group rlsb, exclusive prefix counts (Kogge-Stone), j-th member by OR over the unique match
        A("  wire [31:0] mbv;")
        for b in range(32): A(f"  assign mbv[{b}] = (6'd{b} < k) && (lab[{b}] == rlsb);")
        if MB:
            A("  reg [31:0] mbvr; wire [31:0] mbu = mbvr;  // q14c: kept equal to mbv in stt 11 (checked below)")
            A("  wire [31:0] td10;")
            for a in range(32): A(f"  assign td10[{a}] = (6'd{a} < k) && (lab[{a}] == 5'd{a}) && (admf[{a*32} +: 32] != 32'd0);")
            A("  wire [31:0] tdn = (stt == 5'd10) ? td10 : (todo & ~toh); wire [31:0] tohn = tdn & (~tdn + 32'd1); wire [4:0] rlsbn; wire [31:0] mbvn;")
            for j in range(5): A(f"  assign rlsbn[{j}] = " + bor(f"tohn[{zr}]" for zr in range(32) if (zr >> j) & 1) + ";")
            for b in range(32): A(f"  assign mbvn[{b}] = (6'd{b} < k) && (lab[{b}] == rlsbn);")
        else:
            A("  wire [31:0] mbu = mbv;")
        for b in range(32): A(f"  wire [5:0] ps0_{b} = {{5'd0, mbu[{b}]}};")
        for d in range(1, 6):
            sh_ = 1 << (d - 1)
            for b in range(32):
                A(f"  wire [5:0] ps{d}_{b} = ps{d-1}_{b}" + (f" + ps{d-1}_{b - sh_};" if b >= sh_ else ";"))
        for b in range(32): A(f"  wire [5:0] pc_{b} = " + ("6'd0;" if b == 0 else f"ps5_{b-1};"))
        A("  wire [5:0] gcnt = ps5_31;")
        for j in range(32):
            A(f"  wire [4:0] mnew{j} = " + bor(f"((mbu[{b}] && pc_{b} == 6'd{j}) ? 5'd{b} : 5'd0)" for b in range(j, 32)) + ";")
        # scatter: the matcher's result for member a sits at its rank pos[a]
        A("  wire [5:0] fzv [0:31];")
        for z in range(32): A(f"  assign fzv[{z}] = (d_mate[{z*6+5}:{z*6}] == 6'd62) ? 6'd62 : {{1'b0, mem[d_mate[{z*6+5}:{z*6}]]}};")
    A(f"  wire [{V-1}:0] remv = rem[{V-1}:0]; wire [{V-1}:0] loh = remv & (~remv + {V}'d1); wire any = |remv;  // q14: lowest set bit, one-hot")
    A("  wire [6:0] lsb;")
    for j in range(7):
        A(f"  assign lsb[{j}] = " + (bor(f"loh[{zl}]" for zl in range(V) if (zl >> j) & 1) or "1'b0") + ";")
    A("  wire [31:0] toh = todo & (~todo + 32'd1); wire [4:0] rlsb;  // q14: lowest set bit of todo, one-hot")
    for j in range(5):
        A(f"  assign rlsb[{j}] = " + bor(f"toh[{zr}]" for zr in range(32) if (zr >> j) & 1) + ";")
    for a in range(32):  # q14: label propagation (stt 10): for each a the last b wins, as a balanced tree
        tree(A, f"lp{a}", [(f"(6'd{b} < k) && admf[{a*32+b}] && (lab[{b}] < lab[{a}])", f"lab[{b}]") for b in range(32)], 5)
    A("  wire lpchg = " + bor(f"((6'd{a} < k) && lp{a}_v)" for a in range(32)) + ";")
    # q14: stt 13 lastb: the last b wins, default t
    tree(A, "lb", [(f"(6'd{b} < k) && admrow[{b}] && ({{1'b0, lab[{b}]}} == gi) && (5'd{b} > mt)", f"pos[{b}]") for b in range(32)], 6)
    A("  wire [5:0] lastbw = lb_v ? lb_d : t;")
    # ---- simulation-only checks of the facts the restructuring relies on
    A("`ifdef VERILATOR")
    A("  always @(posedge clk) if (stt != 0 && stt != 31) begin")
    A("    if (stt == 5'd9 && i < k && i < 6'd24) begin $display(\"Q13ASSERT stt9 row below 24\"); $stop; end")
    A("    if (stt == 5'd19 && t != 6'd0) begin $display(\"Q13ASSERT stt19 t != 0\"); $stop; end")
    A("    if ((stt == 5'd19 || (stt == 5'd13 && t < m)) && t + 1 < m && mz1 <= mt) begin $display(\"Q13ASSERT members not increasing\"); $stop; end")
    for z in range(2, 7):
        A(f"    if (stt == 5'd13 && t + {z} < m && mz{z} <= mz{z-1}) begin $display(\"Q13ASSERT members not increasing\"); $stop; end")
    A("    if (stt == 5'd7 && (i % P != 0 || jb % R != 0)) begin $display(\"Q13ASSERT copy alignment\"); $stop; end")
    for z in range(R):
        A(f"    if ((stt == 5'd3 || stt == 5'd7) && jb + {z} < k && evz{z} != ev[jb + {z}]) begin $display(\"Q14ASSERT evz{z}\"); $stop; end")
        A(f"    if (stt == 5'd7 && jb + {z} < k && DBjz{z} != DBf[(jb + {z})*10 +: 10]) begin $display(\"Q14ASSERT DBjz{z}\"); $stop; end")
    A("    if ((stt == 5'd13 || stt == 5'd19) && t < m && mt != mem[t]) begin $display(\"Q14ASSERT mt\"); $stop; end")
    if MB: A("    if (stt == 5'd11 && todo != 32'd0 && mbvr != mbv) begin $display(\"Q14ASSERT mbvr\"); $stop; end")
    if OH:
        for X in "AB":
            A(f"    if (stt == 5'd16 && t{X} == 2'd1 && (tvo{X} != ({V}'d1 << tv{X}) || tgo{X} != ((tgt{X} == 7'd127) ? {V}'d0 : ({V}'d1 << tgt{X})))) begin $display(\"Q14ASSERT onehot {X}\"); $stop; end")
    for z in range(1, 7):
        A(f"    if ((stt == 5'd13 || stt == 5'd19) && t + {z} < m && mz{z} != mem[t + {z}]) begin $display(\"Q14ASSERT mz{z}\"); $stop; end")
    A("    if (stt == 5'd6 && alldone && i % P != 0) begin $display(\"Q13ASSERT pmem alignment\"); $stop; end")
    A("    if (stt == 5'd16 && ((tA == 2'd1 && !useBA && paA >= kw) || (tB == 2'd1 && !useBB && paB >= kw))) begin $display(\"Q13ASSERT tracer row\"); $stop; end")
    A("  end")
    A("`endif")
    A("  assign afree = !(stt == 5'd1 || stt == 5'd2 || stt == 5'd3 || stt == 5'd5 || stt == 5'd6 || stt == 5'd7);")
    A("  assign fin = (stt == 5'd18); assign pre = (stt == 5'd16) && (tA == 2'd2) && (tB == 2'd2); assign obs_c = ^(eflip & LMASK);")
    for q in range(h): A(f"  assign carry_c[{q}] = ^(eflip & CM{q});")
    A("  always @(posedge clk) begin")
    A("    " + " ".join(f"r_start{p} <= 0;" for p in range(P)) + " d_start <= 0;")
    A("    if (start) begin stt <= 1; rem <= syn; k <= 0; ncyc <= 0; done <= 0; ovf <= 0; eflip <= 0; lst <= 0; mode_q <= mode;")
    A("      r_bnd0 <= 1; r_start0 <= 1; end")
    A("    else if (stt != 0 && stt != 31) begin ncyc <= ncyc + 1;")
    A("    case (stt)")
    A(f"      1: if (any) begin if (k < KL) begin ev[k] <= lsb; k <= k + 1; end else ovf <= 1; rem[{V-1}:0] <= remv & ~loh; end")
    A("         else begin kw <= (k < KMAX) ? k : KMAX; stt <= 2; end")
    A("      2: if (aph0 == 2'd3) begin predB <= r_pred0; jb <= 0; stt <= 3;" + "".join(f" evz{z} <= ev[{z}];" for z in range(R)) + " end")
    # stt 3: DB copy (lane z of array 0 -> column jb+z), then first batch (rows 0..P-1 cleared)
    A("      3: begin")
    for c in range(32):
        A(f"           if (jb == 6'd{c - c % R} && 6'd{c} < k) DBf[{c*10} +: 10] <= dc0_{c % R};")
    A("           for (a = 0; a < 32; a = a + 1) lab[a] <= a;")
    A("           if (jb + R >= k) begin i <= 0; if (kw != 0) begin")
    for p in range(P):
        A(f"             if (6'd{p} < kw) begin r_bnd{p} <= 0; r_src{p} <= ev[{p}]; r_start{p} <= 1; admf[{p*32} +: 32] <= 32'd0; end")
    A("             stt <= 5; end else begin i <= kw; stt <= 9; end end else begin jb <= jb + R;" + "".join(f" evz{z} <= ev[jb + {R + z}];" for z in range(R)) + " end end")
    A("      5: stt <= 6;")
    A("      6: if (alldone) begin")
    if not BR:
        for r in range(KMAX):
            A(f"           if (i == 6'd{r - r % P} && 6'd{r} < kw) pm{r} <= r_pred{r % P};")
    A("           jb <= 0; stt <= 7;" + "".join(f" evz{z} <= ev[{z}]; DBjz{z} <= DBf[{z*10} +: 10];" for z in range(R)) + " end")
    A("      7: begin")
    for r in range(KMAX):
        p = r % P
        for cb in range(NB):
            A(f"           if (i == 6'd{r - p} && jb == 6'd{cb*R} && 6'd{r} < kw) begin")
            for z in range(R):
                c = cb * R + z
                if not DDB:
                    A(f"             if (6'd{c} < k) begin DDf[{(r*32 + c)*10} +: 10] <= dc{p}_{z}; admf[{r*32 + c}] <= ad{p}_{z}; end")
                else:
                    A(f"             if (6'd{c} < k) begin admf[{r*32 + c}] <= ad{p}_{z};" + (f" DDc[{(r*8 + c - 24)*10} +: 10] <= dc{p}_{z};" if c >= 24 else "") + " end")
                    A("`ifdef VERILATOR")
                    A(f"             if (6'd{c} < k) DDf[{(r*32 + c)*10} +: 10] <= dc{p}_{z};")
                    A("`endif")
            A("           end")
    A("           if (jb + R >= k) begin i <= i + P; if (i + P < kw) begin")
    for p in range(P):
        A(f"             if (i + {P + p} < kw) begin r_bnd{p} <= 0; r_src{p} <= ev[i + {P + p}]; r_start{p} <= 1; end")
    for r in range(P, KMAX):
        A(f"             if (i + {P} == 6'd{r - r % P} && 6'd{r} < kw) admf[{r*32} +: 32] <= 32'd0;")
    A("             stt <= 5; end else begin i <= kw; stt <= 9; end end else begin jb <= jb + R;" + "".join(f" evz{z} <= ev[jb + {R + z}]; DBjz{z} <= DBf[(jb + {R + z})*10 +: 10];" for z in range(R)) + " end end")
    A("      9: if (i < k) begin")
    for r in range(24, 32):
        A(f"           if (i == 6'd{r}) admf[{r*32} +: 32] <= adm9;")
    A("           i <= i + 1; end")
    A("         else stt <= 10;")
    A("      10: begin")
    for a in range(32): A(f"            if (6'd{a} < k && lp{a}_v) lab[{a}] <= lp{a}_d;")
    A("            if (!lpchg) begin")
    A("              for (a = 0; a < 32; a = a + 1) if (a < k && admf[a*32 +: 32] == 32'd0) mate[a] <= 6'd62;")
    A("              for (a = 0; a < 32; a = a + 1) todo[a] <= (a < k) && (lab[a] == a) && (admf[a*32 +: 32] != 32'd0);" + (" mbvr <= mbvn;" if MB else ""))
    A("              stt <= 11; end end")
    A("      11: if (todo != 32'd0) begin gi <= {1'b0, rlsb}; todo[rlsb] <= 1'b0;")
    if not LITE:
        A("            cnt = 0; for (b = 0; b < 32; b = b + 1) if (b < k && lab[b] == rlsb) begin mem[cnt] <= b; pos[b] <= cnt; cnt = cnt + 1; end")
        A("            m <= cnt; d_m <= cnt; t <= 0; if (cnt == 2) stt <= 5'd19; else begin d_start <= 1; stt <= 5'd13; end end")
    else:
        for j in range(32): A(f"            if (gcnt > 6'd{j}) mem[{j}] <= mnew{j};")
        for b in range(32): A(f"            if (mbu[{b}]) pos[{b}] <= pc_{b};")
        if MB: A("            mbvr <= mbvn;")
        A("            mt <= (gcnt > 6'd0) ? mnew0 : mem[0];" + "".join(f" mz{z} <= (gcnt > 6'd{z}) ? mnew{z} : mem[{z}];" for z in range(1, 7)))
        A("            m <= gcnt; d_m <= gcnt; t <= 0; if (gcnt == 6'd2) stt <= 5'd19; else begin d_start <= 1; stt <= 5'd13; end end")
    A("          else begin i <= 0; i2 <= (k + 1) >> 1; tA <= 0; tB <= 0; stt <= 16; end")
    A("      19: begin dab = dz1;")
    A("            if ({1'b0, dab} < {1'b0, DBmt} + {1'b0, DBm1}) begin mate[mem[0]] <= {1'b0, mem[1]}; mate[mem[1]] <= {1'b0, mem[0]}; end")
    A("            else begin mate[mem[0]] <= 6'd62; mate[mem[1]] <= 6'd62; end stt <= 11; end")
    A("      13: if (t < m) begin d_m <= m;")
    A("            d_B <= DBmt;")
    A("            d_L <= lastbw - t;")
    for z in range(1, 7):
        A(f"            d_D[{(z-1)*10} +: 10] <= (t + {z} < m) ? dz{z} : 10'd0; d_A[{z-1}] <= (t + {z} < m) ? admrow[mz{z}] : 1'b0;")
    A("            t <= t + 1; mt <= mz1; mz1 <= mz2; mz2 <= mz3; mz3 <= mz4; mz4 <= mz5; mz5 <= mz6; mz6 <= mem_t7; end")
    A("          else begin stt <= 15; end")
    if not LITE:
        A("      15: if (d_done) begin for (z = 0; z < 32; z = z + 1) if (z < m) mate[mem[z]] <= (d_mate[z*6 +: 6] == 6'd62) ? 6'd62 : mem[d_mate[z*6 +: 6]];")
    else:
        A("      15: if (d_done) begin")
        for a in range(32): A(f"            if (6'd{a} < k && lab[{a}] == gi[4:0]) mate[{a}] <= fzv[pos[{a}][4:0]];")
    A("            stt <= 11; end")
    A("      16: begin")
    for X, ix, lim in (("A", "i", "((k + 1) >> 1)"), ("B", "i2", "k")):
        A(f"            if (t{X} == 2'd0) begin")
        A(f"              if ({ix} < {lim}) begin")
        o1, o2, o3 = (f" tvo{X} <= ohev{X}; tgo{X} <= {V}'d0;", f" tvo{X} <= ohem{X}; tgo{X} <= ohev{X};", f" tvo{X} <= ohev{X}; tgo{X} <= ohem{X};") if OH else ("", "", "")
        A(f"                if (mate[{ix}] == 6'd62) begin useB{X} <= 1; tv{X} <= ev[{ix}]; tgt{X} <= 7'd127; t{X} <= 2'd1;{o1} end")
        A(f"                else if (mate[{ix}] > {ix}) begin if ({ix} < kw) begin useB{X} <= 0; pa{X} <= {ix}; tv{X} <= ev[mate[{ix}]]; tgt{X} <= ev[{ix}];{o2} end")
        A(f"                  else begin useB{X} <= 0; pa{X} <= mate[{ix}]; tv{X} <= ev[{ix}]; tgt{X} <= ev[mate[{ix}]];{o3} end t{X} <= 2'd1; end")
        A(f"                else {ix} <= {ix} + 1; end")
        A(f"              else t{X} <= 2'd2; end")
        A(f"            else if (t{X} == 2'd1) begin")
        A(f"              if (teq{X} || cnone{X}) begin {ix} <= {ix} + 1; t{X} <= 2'd0; end")
        A(f"              else begin if (curn{X} == 8'd255) begin {ix} <= {ix} + 1; t{X} <= 2'd0; end else begin tv{X} <= curn{X}[6:0];" + (f" tvo{X} <= ohcn{X};" if OH else "") + " end end end")
    A("            eflip <= eflip ^ tgA ^ tgB; if (tA == 2'd2 && tB == 2'd2) stt <= 18; end")
    A("      18: begin obs <= ^(eflip & LMASK);")
    for q in range(h): A(f"            carry[{q}] <= ^(eflip & CM{q});")
    A("            done <= 1; stt <= 31; end")
    A("      default: ;")
    A("    endcase end")
    A("  end")
    A("endmodule")
    # glue, unchanged from q09
    A(f"module dec_{tag}(input clk, input wstart, input [3:0] mode, input [{V-1}:0] syn_raw, input [{6*E-1}:0] w,")
    A("  output done, output fin, output pre, output afree, output reg obs_acc, output [15:0] ncyc, output ovf);")
    A(f"  reg [{h-1}:0] carry_r; wire cobs, cobs_c; wire [{h-1}:0] ccar, ccar_c; reg pend; reg [3:0] mreg;")
    A("  wire lat = fin && pend;  // q15: the window's last clock; its results are latched at this edge")
    A(f"  wire [{h-1}:0] carry_nx = (mreg[2] | mreg[3]) ? {{{h}{{1'b0}}}} : ccar_c;")
    A(f"  wire [{h-1}:0] carry_eff = lat ? carry_nx : carry_r;  // a start in the last clock takes the carry directly")
    A(f"  wire [{V-1}:0] syn_in = mode[0] ? syn_raw : (syn_raw ^ {{{V-h}'d0, carry_eff}});")
    A(f"  core2_{tag} CORE(.clk(clk), .start(wstart), .mode(mode), .syn(syn_in), .w(w), .done(done), .obs(cobs), .carry(ccar), .ncyc(ncyc), .ovf(ovf), .fin(fin), .pre(pre), .obs_c(cobs_c), .carry_c(ccar_c), .afree(afree));")
    A("  always @(posedge clk) begin")
    A("    if (lat) begin obs_acc <= (mreg[0] ? 1'b0 : obs_acc) ^ cobs_c; carry_r <= carry_nx; end")
    A("    if (wstart) begin pend <= 1; mreg <= mode; end else if (lat) pend <= 0;")
    A("  end")
    A("endmodule")
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    patch, basis, P, R = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    sh, cand, keys, eid, LM, CM = build(patch, basis)
    e = os.environ.get
    dflt = "q15b" if 1 else ((("q14f" if e("Q14_DDB") == "1" else "q14e") if e("Q14_BAL") == "1" else "q14d") if e("Q14_DPQ") == "1" else "q14c") if e("Q14_MB") == "1" else ("q14b" if e("Q14_OH") == "1" else "q14a")
    tag = f"{patch}_{basis}_P{P}R{R}" + e("Q13_SFX", dflt)
    neg = os.environ.get("Q13_NEG")  # negative control: flip the logical-flip bit of one bulk-shape edge entry
    if neg:
        LM[1][int(neg)] ^= 1
    open(os.path.join(ROOT, "rtl", f"dec_{tag}.v"), "w").write(gen_core3(tag, cand, eid, LM, CM, P, R))
    print(tag, "superset edges", len(keys), "max candidates", max(len(r) for r in cand))
