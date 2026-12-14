
module benchcore2_d5_at_q6_5_X_P1R8q15b(input clk, input [7:0] rxb, input rxv, output reg [7:0] txb = 8'd0, output reg txv = 1'b0, input tx_busy);
  // ---- command parser
  reg [1:0] cs = 2'd0; reg [6:0] bc = 7'd0; reg [703:0] wrow; reg wr_go = 1'b0; reg [11:0] wptr = 12'd0;
  reg [7:0] cpr = 8'd44; reg paced = 1'b0, stream = 1'b0; reg go_cmd = 1'b0, q_cmd = 1'b0;
  (* ram_style = "block", no_rw_check *) reg [703:0] rec [0:2047];
  always @(posedge clk) begin
    wr_go <= 1'b0; go_cmd <= 1'b0; q_cmd <= 1'b0;
    if (wr_go) begin rec[wptr[10:0]] <= wrow; wptr <= wptr + 1'b1; end
    else if (rxv && cs == 2'd0 && rxb == 8'h5A) wptr <= 12'd0;
    if (rxv) case (cs)
      2'd0: begin bc <= 7'd0; if (rxb == 8'h57) cs <= 2'd1; else if (rxb == 8'h43) cs <= 2'd2; else if (rxb == 8'h47) go_cmd <= 1'b1; else if (rxb == 8'h51) q_cmd <= 1'b1; end
      2'd1: begin wrow <= {rxb, wrow[703:8]}; bc <= bc + 7'd1; if (bc == 7'd87) begin cs <= 2'd0; wr_go <= 1'b1; end end
      2'd2: begin bc <= bc + 7'd1; if (bc == 7'd0) cpr <= rxb; else begin paced <= rxb[0]; stream <= rxb[1]; cs <= 2'd0; end end
      default: cs <= 2'd0;
    endcase
  end
  // ---- decoder and its input registers
  reg [3:0] mode_r; reg [95:0] syn_r; reg [2687:0] w_r; reg wstart = 1'b0; reg run = 1'b0; reg loaded = 1'b0;
  wire done, fin, pre, afree, obs, ovf; wire [15:0] ncyc;
  dec_d5_at_q6_5_X_P1R8q15b DEC(.clk(clk), .wstart(wstart), .mode(mode_r), .syn_raw(syn_r), .w(w_r), .done(done), .fin(fin), .pre(pre), .afree(afree), .obs_acc(obs), .ncyc(ncyc), .ovf(ovf));
  // ---- feeder: rd_q always holds rec[p]
  reg [11:0] p = 12'd0; reg [703:0] rd_q; reg [1:0] fs = 2'd0; reg [1:0] rr = 2'd0;
  reg running = 1'b0; reg first_shot = 1'b0; reg bdone = 1'b0; reg [5:0] wprev = 6'd0; reg [8:0] Rprev = 9'd0;
  reg [15:0] rnd = 16'd0; reg [7:0] sub = 8'd0; reg [31:0] ts = 32'd0; reg [10:0] outst = 11'd0;
  wire [3:0] hm = rd_q[3:0];
  wire [3:0] Wn = hm[2] ? 4'd7 : (hm[3] ? 4'd6 : 4'd8);
  wire [5:0] wcur = hm[0] ? 6'd0 : wprev + 6'd1;
  wire [8:0] need = {1'b0, wcur, 2'b00} + {5'd0, Wn};
  wire more = (p != wptr);
  wire bnd_ok = !hm[0] || bdone;
  wire ldok = afree && !wstart && !loaded;   // decoder's inputs may be overwritten
  wire rel = (fs == 2'd2) && more && ldok && bnd_ok && (!paced || {7'd0, rnd} >= {14'd0, need});
  wire adv = rel || (fs == 2'd3);
  wire [11:0] p_nx = go_cmd ? 12'd0 : (adv ? p + 1'b1 : p);
  always @(posedge clk) begin rd_q <= rec[p_nx[10:0]]; p <= p_nx; end
  wire bact = (fs == 2'd2) && more && hm[0] && !bdone && (first_shot || stream || outst == 11'd0);
  wire tick = (sub == cpr - 8'd1);
  wire go = loaded && !wstart && (pre || !run);
  (* ram_style = "block", no_rw_check *) reg [31:0] slog [0:511]; reg [9:0] nslog = 10'd0;
  (* ram_style = "block", no_rw_check *) reg [63:0] res [0:511]; reg [11:0] ridx = 12'd0;
  reg rv = 1'b0; reg rovf; reg [15:0] rcyc; reg dv = 1'b0; reg [31:0] dq;
  always @(posedge clk) begin
    // load the next window's rows straight into the decoder inputs
    if (adv) case (rel ? 2'd0 : rr)
      2'd0: begin mode_r <= rd_q[3:0]; syn_r <= rd_q[99:4]; w_r[603:0] <= rd_q[703:100]; end
      2'd1: w_r[1307:604] <= rd_q;
      2'd2: w_r[2011:1308] <= rd_q;
      default: w_r[2687:2012] <= rd_q[675:0];
    endcase
    wstart <= 1'b0;
    if (go) begin wstart <= 1'b1; loaded <= 1'b0; run <= 1'b1; end
    else begin if (fin && !wstart) run <= 1'b0; if (fs == 2'd3 && rr == 2'd3) loaded <= 1'b1; end
    rv <= fin; dv <= 1'b0;
    if (fin) begin rcyc <= ncyc + 16'd1; rovf <= ovf; end
    if (rv) begin dv <= 1'b1; dq <= {obs, rovf, 14'd0, rcyc}; end
    if (go_cmd) begin fs <= 2'd1; running <= 1'b1; first_shot <= 1'b1; bdone <= 1'b0; ts <= 32'd0; ridx <= 12'd0; nslog <= 10'd0; rnd <= 16'd0; sub <= 8'd0; end
    else begin
      if (running) ts <= ts + 32'd1;
      if (bact && (first_shot || !stream)) begin rnd <= 16'd0; sub <= 8'd0; end
      else begin sub <= tick ? 8'd0 : sub + 8'd1; rnd <= rnd + {15'd0, tick} - ((bact && stream) ? {7'd0, Rprev} : 16'd0); end
      if (bact) begin bdone <= 1'b1; first_shot <= 1'b0; if (first_shot || !stream) begin slog[nslog[8:0]] <= ts; nslog <= nslog + 10'd1; end end
      case (fs)
        2'd1: fs <= 2'd2;
        2'd2: if (!more) begin if (outst == 11'd0 && !loaded && !run && !rv && !dv) begin fs <= 2'd0; running <= 1'b0; end end
              else if (rel) begin fs <= 2'd3; rr <= 2'd1; wprev <= wcur; bdone <= 1'b0; if (hm[2] | hm[3]) Rprev <= need; end
        2'd3: begin rr <= rr + 2'd1; if (rr == 2'd3) fs <= 2'd2; end
        default: ;
      endcase
      if (dv) begin res[ridx[8:0]] <= {dq, ts}; ridx <= ridx + 12'd1; end
    end
    if (!go_cmd) outst <= outst + {10'd0, rel} - {10'd0, dv};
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
              else if (ph == 2'd1 && qi == {2'd0, nslog}) begin ph <= 2'd2; end
              else qs <= 3'd3; end
      3'd3: qs <= 3'd4;
      3'd4: begin sh <= (ph == 2'd0) ? res_q : (ph == 2'd1) ? {32'd0, slog_q} : {6'd0, nslog, 4'd0, ridx, ts}; nb <= (ph == 2'd1) ? 4'd4 : 4'd8; qs <= 3'd5; end
      3'd5: if (nb == 4'd0) begin if (ph == 2'd2) qs <= 3'd0; else begin qi <= qi + 12'd1; qs <= 3'd2; end end
            else if (!tx_busy && !txv) begin txb <= sh[7:0]; txv <= 1'b1; sh <= sh >> 8; nb <= nb - 4'd1; end
      default: qs <= 3'd0;
    endcase
  end
endmodule

module uart_rx2_d5_at_q6_5_X_P1R8q15b(input clk, input rx, output reg [7:0] b = 8'd0, output reg v = 1'b0);
  reg [1:0] s = 2'd0; reg [15:0] c = 16'd0; reg [2:0] i = 3'd0; reg r1 = 1'b1, r2 = 1'b1;
  always @(posedge clk) begin
    r1 <= rx; r2 <= r1; v <= 1'b0;
    case (s)
      2'd0: if (!r2) begin s <= 2'd1; c <= 16'd6; end
      2'd1: if (c == 16'd0) begin if (!r2) begin s <= 2'd2; c <= 16'd11; i <= 3'd0; end else s <= 2'd0; end else c <= c - 16'd1;
      2'd2: if (c == 16'd0) begin b <= {r2, b[7:1]}; c <= 16'd11; if (i == 3'd7) s <= 2'd3; else i <= i + 3'd1; end else c <= c - 16'd1;
      2'd3: if (c == 16'd0) begin v <= r2; s <= 2'd0; end else c <= c - 16'd1;
    endcase
  end
endmodule

module uart_tx2_d5_at_q6_5_X_P1R8q15b(input clk, input [7:0] b, input v, output reg tx = 1'b1, output busy);
  reg [9:0] sh = 10'h3FF; reg [3:0] n = 4'd0; reg [15:0] c = 16'd0;
  assign busy = (n != 4'd0);
  always @(posedge clk) begin
    if (n == 4'd0) begin if (v) begin sh <= {1'b1, b, 1'b0}; n <= 4'd11; c <= 16'd0; end end
    else if (c == 16'd0) begin tx <= sh[0]; sh <= {1'b1, sh[9:1]}; c <= 16'd11; n <= n - 4'd1; end
    else c <= c - 16'd1;
  end
endmodule

module bench2_d5_at_q6_5_X_P1R8q15b(input clk, input rx, output tx);
  wire [7:0] rb, tb; wire rv, tv, tbusy;
  uart_rx2_d5_at_q6_5_X_P1R8q15b URX(.clk(clk), .rx(rx), .b(rb), .v(rv));
  benchcore2_d5_at_q6_5_X_P1R8q15b CORE(.clk(clk), .rxb(rb), .rxv(rv), .txb(tb), .txv(tv), .tx_busy(tbusy));
  uart_tx2_d5_at_q6_5_X_P1R8q15b UTX(.clk(clk), .b(tb), .v(tv), .tx(tx), .busy(tbusy));
endmodule
