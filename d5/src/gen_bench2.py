"""q15b board design: UART shell + record memory + feeder that loads each window straight into the decoder's input registers
(no staging register). A window record (mode 4, syndrome 96, weights 6 x 448 bits = 2,788 bits) is 4 rows of 704 bits. The feeder
writes the next window's rows into mode_r/syn_r/w_r only while the decoder reports `afree` (its current window has no more array
runs) and not in the clock the decoder starts; the next window starts on the current window's last clock (`pre` -> wstart).
Commands as gen_bench.py except 'W' takes 88 bytes (one 704-bit row); 512 windows per batch (2,048 rows).
Usage: gen_bench2.py TAG CPB"""
import sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
tag, CPB = sys.argv[1], int(sys.argv[2]); RW = 11; RB = 704; NR = 4; E = 448
v = f"""
module benchcore2_{tag}(input clk, input [7:0] rxb, input rxv, output reg [7:0] txb = 8'd0, output reg txv = 1'b0, input tx_busy);
  // ---- command parser
  reg [1:0] cs = 2'd0; reg [6:0] bc = 7'd0; reg [{RB-1}:0] wrow; reg wr_go = 1'b0; reg [{RW}:0] wptr = {RW+1}'d0;
  reg [7:0] cpr = 8'd44; reg paced = 1'b0, stream = 1'b0; reg go_cmd = 1'b0, q_cmd = 1'b0;
  (* ram_style = "block", no_rw_check *) reg [{RB-1}:0] rec [0:{(1 << RW) - 1}];
  always @(posedge clk) begin
    wr_go <= 1'b0; go_cmd <= 1'b0; q_cmd <= 1'b0;
    if (wr_go) begin rec[wptr[{RW-1}:0]] <= wrow; wptr <= wptr + 1'b1; end
    else if (rxv && cs == 2'd0 && rxb == 8'h5A) wptr <= {RW+1}'d0;
    if (rxv) case (cs)
      2'd0: begin bc <= 7'd0; if (rxb == 8'h57) cs <= 2'd1; else if (rxb == 8'h43) cs <= 2'd2; else if (rxb == 8'h47) go_cmd <= 1'b1; else if (rxb == 8'h51) q_cmd <= 1'b1; end
      2'd1: begin wrow <= {{rxb, wrow[{RB-1}:8]}}; bc <= bc + 7'd1; if (bc == 7'd{RB//8 - 1}) begin cs <= 2'd0; wr_go <= 1'b1; end end
      2'd2: begin bc <= bc + 7'd1; if (bc == 7'd0) cpr <= rxb; else begin paced <= rxb[0]; stream <= rxb[1]; cs <= 2'd0; end end
      default: cs <= 2'd0;
    endcase
  end
  // ---- decoder and its input registers
  reg [3:0] mode_r; reg [95:0] syn_r; reg [{6*E-1}:0] w_r; reg wstart = 1'b0; reg run = 1'b0; reg loaded = 1'b0;
  wire done, fin, pre, afree, obs, ovf; wire [15:0] ncyc;
  dec_{tag} DEC(.clk(clk), .wstart(wstart), .mode(mode_r), .syn_raw(syn_r), .w(w_r), .done(done), .fin(fin), .pre(pre), .afree(afree), .obs_acc(obs), .ncyc(ncyc), .ovf(ovf));
  // ---- feeder: rd_q always holds rec[p]
  reg [{RW}:0] p = {RW+1}'d0; reg [{RB-1}:0] rd_q; reg [1:0] fs = 2'd0; reg [1:0] rr = 2'd0;
  reg running = 1'b0; reg first_shot = 1'b0; reg bdone = 1'b0; reg [5:0] wprev = 6'd0; reg [8:0] Rprev = 9'd0;
  reg [15:0] rnd = 16'd0; reg [7:0] sub = 8'd0; reg [31:0] ts = 32'd0; reg [10:0] outst = 11'd0;
  wire [3:0] hm = rd_q[3:0];
  wire [3:0] Wn = hm[2] ? 4'd7 : (hm[3] ? 4'd6 : 4'd8);
  wire [5:0] wcur = hm[0] ? 6'd0 : wprev + 6'd1;
  wire [8:0] need = {{1'b0, wcur, 2'b00}} + {{5'd0, Wn}};
  wire more = (p != wptr);
  wire bnd_ok = !hm[0] || bdone;
  wire ldok = afree && !wstart && !loaded;   // decoder's inputs may be overwritten
  wire rel = (fs == 2'd2) && more && ldok && bnd_ok && (!paced || {{7'd0, rnd}} >= {{14'd0, need}});
  wire adv = rel || (fs == 2'd3);
  wire [{RW}:0] p_nx = go_cmd ? {RW+1}'d0 : (adv ? p + 1'b1 : p);
  always @(posedge clk) begin rd_q <= rec[p_nx[{RW-1}:0]]; p <= p_nx; end
  wire bact = (fs == 2'd2) && more && hm[0] && !bdone && (first_shot || stream || outst == 11'd0);
  wire tick = (sub == cpr - 8'd1);
  wire go = loaded && !wstart && (pre || !run);
  (* ram_style = "block", no_rw_check *) reg [31:0] slog [0:511]; reg [9:0] nslog = 10'd0;
  (* ram_style = "block", no_rw_check *) reg [63:0] res [0:511]; reg [11:0] ridx = 12'd0;
  reg rv = 1'b0; reg rovf; reg [15:0] rcyc; reg dv = 1'b0; reg [31:0] dq;
  always @(posedge clk) begin
    // load the next window's rows straight into the decoder inputs
    if (adv) case (rel ? 2'd0 : rr)
      2'd0: begin mode_r <= rd_q[3:0]; syn_r <= rd_q[99:4]; w_r[{RB-101}:0] <= rd_q[{RB-1}:100]; end
      2'd1: w_r[{2*RB-101}:{RB-100}] <= rd_q;
      2'd2: w_r[{3*RB-101}:{2*RB-100}] <= rd_q;
      default: w_r[{6*E-1}:{3*RB-100}] <= rd_q[{6*E-1-(3*RB-100)}:0];
    endcase
    wstart <= 1'b0;
    if (go) begin wstart <= 1'b1; loaded <= 1'b0; run <= 1'b1; end
    else begin if (fin && !wstart) run <= 1'b0; if (fs == 2'd3 && rr == 2'd{NR-1}) loaded <= 1'b1; end
    rv <= fin; dv <= 1'b0;
    if (fin) begin rcyc <= ncyc + 16'd1; rovf <= ovf; end
    if (rv) begin dv <= 1'b1; dq <= {{obs, rovf, 14'd0, rcyc}}; end
    if (go_cmd) begin fs <= 2'd1; running <= 1'b1; first_shot <= 1'b1; bdone <= 1'b0; ts <= 32'd0; ridx <= 12'd0; nslog <= 10'd0; rnd <= 16'd0; sub <= 8'd0; end
    else begin
      if (running) ts <= ts + 32'd1;
      if (bact && (first_shot || !stream)) begin rnd <= 16'd0; sub <= 8'd0; end
      else begin sub <= tick ? 8'd0 : sub + 8'd1; rnd <= rnd + {{15'd0, tick}} - ((bact && stream) ? {{7'd0, Rprev}} : 16'd0); end
      if (bact) begin bdone <= 1'b1; first_shot <= 1'b0; if (first_shot || !stream) begin slog[nslog[8:0]] <= ts; nslog <= nslog + 10'd1; end end
      case (fs)
        2'd1: fs <= 2'd2;
        2'd2: if (!more) begin if (outst == 11'd0 && !loaded && !run && !rv && !dv) begin fs <= 2'd0; running <= 1'b0; end end
              else if (rel) begin fs <= 2'd3; rr <= 2'd1; wprev <= wcur; bdone <= 1'b0; if (hm[2] | hm[3]) Rprev <= need; end
        2'd3: begin rr <= rr + 2'd1; if (rr == 2'd{NR-1}) fs <= 2'd2; end
        default: ;
      endcase
      if (dv) begin res[ridx[8:0]] <= {{dq, ts}}; ridx <= ridx + 12'd1; end
    end
    if (!go_cmd) outst <= outst + {{10'd0, rel}} - {{10'd0, dv}};
  end
  // ---- readout (as gen_bench.py)
  reg [2:0] qs = 3'd0; reg [1:0] ph = 2'd0; reg [11:0] qi = 12'd0; reg [63:0] sh; reg [3:0] nb = 4'd0; reg [63:0] res_q; reg [31:0] slog_q;
  always @(posedge clk) begin
    res_q <= res[qi[8:0]]; slog_q <= slog[qi[8:0]]; txv <= 1'b0;
    case (qs)
      3'd0: if (q_cmd) begin qs <= 3'd1; ph <= 2'd0; qi <= 12'd0; end
      3'd1: if (!running) qs <= 3'd2;
      3'd2: begin
              if (ph == 2'd0 && qi == ridx) begin ph <= 2'd1; qi <= 12'd0; end
              else if (ph == 2'd1 && qi == {{2'd0, nslog}}) begin ph <= 2'd2; end
              else qs <= 3'd3; end
      3'd3: qs <= 3'd4;
      3'd4: begin sh <= (ph == 2'd0) ? res_q : (ph == 2'd1) ? {{32'd0, slog_q}} : {{6'd0, nslog, 4'd0, ridx, ts}}; nb <= (ph == 2'd1) ? 4'd4 : 4'd8; qs <= 3'd5; end
      3'd5: if (nb == 4'd0) begin if (ph == 2'd2) qs <= 3'd0; else begin qi <= qi + 12'd1; qs <= 3'd2; end end
            else if (!tx_busy && !txv) begin txb <= sh[7:0]; txv <= 1'b1; sh <= sh >> 8; nb <= nb - 4'd1; end
      default: qs <= 3'd0;
    endcase
  end
endmodule
"""
src = open(os.path.join(ROOT, "src", "gen_bench.py")).read()
uart = src[src.index("module uart_rx_{tag}"):src.index('"""\nopen(')]
uart = uart.replace("benchcore_{tag} CORE", "benchcore2_{tag} CORE").replace("module bench_{tag}", "module bench2_{tag}").replace("uart_rx_{tag}", "uart_rx2_{tag}").replace("uart_tx_{tag}", "uart_tx2_{tag}")
uart = uart.replace("{CPB // 2}", str(CPB // 2)).replace("{CPB - 1}", str(CPB - 1)).replace("{{", "{").replace("}}", "}").replace("{tag}", tag)
open(os.path.join(ROOT, "rtl", f"bench2_{tag}.v"), "w").write(v + "\n" + uart); print("bench2 written", tag)
