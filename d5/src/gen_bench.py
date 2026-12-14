"""q15 board shell around the lean wrapper top_<tag> (gen_top5.py, DW = 256). Writes rtl/bench_<tag>.v with:
  benchcore_<tag>: byte-level host interface (rxb/rxv in, txb/txv out, tx_busy in), record memory (2^RW rows x 256 bits, block RAM)
    that feeds the wrapper one row per clock, a round timer that releases each window once its last round has arrived, and
    result memories (512 windows per batch). Commands (one byte, then payload):
      'Z'                clear the record write pointer
      'W' + 32 bytes     append one 256-bit row (little-endian); a window record is NWD = 11 rows
      'C' + 2 bytes      clocks per round (8 bits); flags (bit0 paced, bit1 endless stream: shots follow in round time)
      'G'                run all rows written; results and timestamps go to on-chip memories
      'Q'                when the run has finished, send: per window 8 bytes {dout (32), clock of result (32)}, per logged shot
                         4 bytes (clock at which the shot's round 0 began; per-shot mode logs every shot, stream mode only the
                         first), then trailer 8 bytes {run clocks (32), windows (16), logged shots (16)}
  bench_<tag>: clk, rx, tx (UART 8N1, CPB clocks per bit) around benchcore.
Usage: gen_bench.py TAG CPB [RW]"""
import sys, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
tag, CPB = sys.argv[1], int(sys.argv[2]); RW = int(sys.argv[3]) if len(sys.argv) > 3 else 12
NWD = 11; NBK = 1 << (RW - 9)
BANKS = "\n".join(f"""  (* ram_style = "block", no_rw_check *) reg [255:0] rb{b} [0:511]; reg [255:0] rq{b};
  always @(posedge clk) begin if (wr_go && wptr[{RW-1}:9] == {RW-9}'d{b}) rb{b}[wptr[8:0]] <= wrow; rq{b} <= rb{b}[p_nx[8:0]]; end""" for b in range(NBK))
BANKS += "\n  reg [255:0] rdm; always @* case (p[" + str(RW - 1) + ":9]) " + " ".join(f"{RW-9}'d{b}: rdm = rq{b};" for b in range(NBK)) + " default: rdm = 256'd0; endcase\n  assign rd_q = rdm;"
v = f"""
module benchcore_{tag}(input clk, input [7:0] rxb, input rxv, output reg [7:0] txb = 8'd0, output reg txv = 1'b0, input tx_busy);
  // ---- command parser
  reg [1:0] cs = 2'd0; reg [4:0] bc = 5'd0; reg [255:0] wrow; reg wr_go = 1'b0; reg [{RW}:0] wptr = {RW+1}'d0;
  reg [7:0] cpr = 8'd44; reg paced = 1'b0, stream = 1'b0; reg go_cmd = 1'b0, q_cmd = 1'b0;
  always @(posedge clk) begin
    wr_go <= 1'b0; go_cmd <= 1'b0; q_cmd <= 1'b0;
    if (wr_go) wptr <= wptr + 1'b1;
    else if (rxv && cs == 2'd0 && rxb == 8'h5A) wptr <= {RW+1}'d0;
    if (rxv) case (cs)
      2'd0: begin bc <= 5'd0; if (rxb == 8'h57) cs <= 2'd1; else if (rxb == 8'h43) cs <= 2'd2; else if (rxb == 8'h47) go_cmd <= 1'b1; else if (rxb == 8'h51) q_cmd <= 1'b1; end
      2'd1: begin wrow <= {{rxb, wrow[255:8]}}; bc <= bc + 5'd1; if (bc == 5'd31) begin cs <= 2'd0; wr_go <= 1'b1; end end
      2'd2: begin bc <= bc + 5'd1; if (bc == 5'd0) cpr <= rxb; else begin paced <= rxb[0]; stream <= rxb[1]; cs <= 2'd0; end end
      default: cs <= 2'd0;
    endcase
  end
  // ---- feeder: rd_q always holds rec[p]; a window streams as {NWD} consecutive rows, one per clock
  reg [{RW}:0] p = {RW+1}'d0; wire [255:0] rd_q; reg [1:0] fs = 2'd0; reg [3:0] cnt = 4'd0;
  reg running = 1'b0; reg first_shot = 1'b0; reg bdone = 1'b0; reg [5:0] wprev = 6'd0; reg [8:0] Rprev = 9'd0;
  reg [15:0] rnd = 16'd0; reg [7:0] sub = 8'd0; reg [31:0] ts = 32'd0; reg [10:0] outst = 11'd0;
  wire busy, dv; wire [31:0] dq;
  wire [3:0] hm = rd_q[3:0];
  wire [3:0] Wn = hm[2] ? 4'd7 : (hm[3] ? 4'd6 : 4'd8);
  wire [5:0] wcur = hm[0] ? 6'd0 : wprev + 6'd1;
  wire [8:0] need = {{1'b0, wcur, 2'b00}} + {{5'd0, Wn}};
  wire more = (p != wptr);
  wire bnd_ok = !hm[0] || bdone;
  wire rel = (fs == 2'd2) && more && !busy && bnd_ok && (!paced || {{7'd0, rnd}} >= {{14'd0, need}} || rnd[15:9] != 7'd0);
  wire adv = rel || (fs == 2'd3);
  wire [{RW}:0] p_nx = go_cmd ? {RW+1}'d0 : (adv ? p + 1'b1 : p);
  always @(posedge clk) p <= p_nx;
  // record memory: {NBK} banks of 512 rows x 256 bits (each maps to simple dual-port block RAMs); rd_q = row p
{BANKS}
  // shot boundary (first window's header waiting): per-shot mode waits for all results, then restarts the round clock;
  // stream mode moves the round clock back by the previous shot's length, so shots follow each other in round time
  wire bact = (fs == 2'd2) && more && hm[0] && !bdone && (first_shot || stream || outst == 11'd0);
  wire tick = (sub == cpr - 8'd1);
  (* ram_style = "block", no_rw_check *) reg [31:0] slog [0:511]; reg [9:0] nslog = 10'd0;
  (* ram_style = "block", no_rw_check *) reg [63:0] res [0:511]; reg [11:0] ridx = 12'd0;
  always @(posedge clk) begin
    if (go_cmd) begin fs <= 2'd1; running <= 1'b1; first_shot <= 1'b1; bdone <= 1'b0; ts <= 32'd0; ridx <= 12'd0; nslog <= 10'd0; rnd <= 16'd0; sub <= 8'd0; end
    else begin
      if (running) ts <= ts + 32'd1;
      if (bact && (first_shot || !stream)) begin rnd <= 16'd0; sub <= 8'd0; end
      else begin sub <= tick ? 8'd0 : sub + 8'd1; rnd <= rnd + {{15'd0, tick}} - ((bact && stream) ? {{7'd0, Rprev}} : 16'd0); end
      if (bact) begin bdone <= 1'b1; first_shot <= 1'b0; if (first_shot || !stream) begin slog[nslog[8:0]] <= ts; nslog <= nslog + 10'd1; end end
      case (fs)
        2'd1: fs <= 2'd2;
        2'd2: if (!more) begin if (outst == 11'd0) begin fs <= 2'd0; running <= 1'b0; end end
              else if (rel) begin fs <= 2'd3; cnt <= 4'd1; wprev <= wcur; bdone <= 1'b0; if (hm[2] | hm[3]) Rprev <= need; end
        2'd3: begin cnt <= cnt + 4'd1; if (cnt == 4'd{NWD-1}) fs <= 2'd2; end
        default: ;
      endcase
      if (dv) begin res[ridx[8:0]] <= {{dq, ts}}; ridx <= ridx + 12'd1; end
    end
    if (!go_cmd) outst <= outst + {{10'd0, rel}} - {{10'd0, dv}};
  end
  top_{tag} WR(.clk(clk), .din(rd_q), .din_valid(adv), .dout_valid(dv), .dout(dq), .busy(busy));
  // ---- readout
  reg [2:0] qs = 3'd0; reg [1:0] ph = 2'd0; reg [11:0] qi = 12'd0; reg [63:0] sh; reg [3:0] nb = 4'd0; reg [63:0] res_q; reg [31:0] slog_q;
  always @(posedge clk) begin
    res_q <= res[qi[8:0]]; slog_q <= slog[qi[8:0]]; txv <= 1'b0;
    case (qs)
      3'd0: if (q_cmd) begin qs <= 3'd1; ph <= 2'd0; qi <= 12'd0; end
      3'd1: if (!running) qs <= 3'd2;
      3'd2: begin  // choose the next item
              if (ph == 2'd0 && qi == ridx) begin ph <= 2'd1; qi <= 12'd0; end
              else if (ph == 2'd1 && qi == {{2'd0, nslog}}) begin ph <= 2'd2; end
              else qs <= 3'd3; end
      3'd3: qs <= 3'd4;  // memory read latency
      3'd4: begin sh <= (ph == 2'd0) ? res_q : (ph == 2'd1) ? {{32'd0, slog_q}} : {{6'd0, nslog, 4'd0, ridx, ts}}; nb <= (ph == 2'd1) ? 4'd4 : 4'd8; qs <= 3'd5; end
      3'd5: if (nb == 4'd0) begin if (ph == 2'd2) qs <= 3'd0; else begin qi <= qi + 12'd1; qs <= 3'd2; end end
            else if (!tx_busy && !txv) begin txb <= sh[7:0]; txv <= 1'b1; sh <= sh >> 8; nb <= nb - 4'd1; end
      default: qs <= 3'd0;
    endcase
  end
endmodule

module uart_rx_{tag}(input clk, input rx, output reg [7:0] b = 8'd0, output reg v = 1'b0);
  reg [1:0] s = 2'd0; reg [15:0] c = 16'd0; reg [2:0] i = 3'd0; reg r1 = 1'b1, r2 = 1'b1;
  always @(posedge clk) begin
    r1 <= rx; r2 <= r1; v <= 1'b0;
    case (s)
      2'd0: if (!r2) begin s <= 2'd1; c <= 16'd{CPB // 2}; end
      2'd1: if (c == 16'd0) begin if (!r2) begin s <= 2'd2; c <= 16'd{CPB - 1}; i <= 3'd0; end else s <= 2'd0; end else c <= c - 16'd1;
      2'd2: if (c == 16'd0) begin b <= {{r2, b[7:1]}}; c <= 16'd{CPB - 1}; if (i == 3'd7) s <= 2'd3; else i <= i + 3'd1; end else c <= c - 16'd1;
      2'd3: if (c == 16'd0) begin v <= r2; s <= 2'd0; end else c <= c - 16'd1;
    endcase
  end
endmodule

module uart_tx_{tag}(input clk, input [7:0] b, input v, output reg tx = 1'b1, output busy);
  reg [9:0] sh = 10'h3FF; reg [3:0] n = 4'd0; reg [15:0] c = 16'd0;
  assign busy = (n != 4'd0);
  always @(posedge clk) begin
    if (n == 4'd0) begin if (v) begin sh <= {{1'b1, b, 1'b0}}; n <= 4'd11; c <= 16'd0; end end
    else if (c == 16'd0) begin tx <= sh[0]; sh <= {{1'b1, sh[9:1]}}; c <= 16'd{CPB - 1}; n <= n - 4'd1; end
    else c <= c - 16'd1;
  end
endmodule

module bench_{tag}(input clk, input rx, output tx);
  wire [7:0] rb, tb; wire rv, tv, tbusy;
  uart_rx_{tag} URX(.clk(clk), .rx(rx), .b(rb), .v(rv));
  benchcore_{tag} CORE(.clk(clk), .rxb(rb), .rxv(rv), .txb(tb), .txv(tv), .tx_busy(tbusy));
  uart_tx_{tag} UTX(.clk(clk), .b(tb), .v(tv), .tx(tx), .busy(tbusy));
endmodule
"""
open(os.path.join(ROOT, "rtl", f"bench_{tag}.v"), "w").write(v); print("bench shell written, record rows", 1 << RW, "CPB", CPB)
