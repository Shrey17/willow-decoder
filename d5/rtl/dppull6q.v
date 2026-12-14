// q14 variant of dppull6r: keeps rr = reach - t (7-bit two's complement) in a register, so the band limit is
// lim = min(max(Lt, rr), 6) instead of t + Lt -> max with reach -> subtract t -> min. Exact: span = max(t + Lt, reach) - t =
// max(Lt, reach - t), and no 6-bit value overflows (t <= 31, Lt <= 31). reach is kept only for the simulation check.
// q09 row-input variant of q02's dppull6t: the core writes the current event's row (B, L, six D, six A) into registers one clock
// before the sweep step that uses it, so no 32-way row selection sits in the sweep path. Otherwise identical to dppull6t.
// Tree variant of dppull6: the 8 candidates of each state are compared in a left-preferring tree (3 levels) instead of a chain.
// Banded exact matching, pull form: one event per clock. Every one of the 64 target states takes the minimum over its fixed
// predecessors (pairs k = lim..1, then boundary, then "already used"), in increasing order of source state, strict less-than.
// This is the same winner as dpband6.v (which pushes from source states in increasing order), so pairings are identical.
// Same ports as dpband6; dpcyc counts the sweep clocks (= m).
module dppull6q(input clk, input start, input [5:0] m, input [9:0] rB, input [59:0] rD, input [5:0] rA, input [4:0] rL,
               output reg done, output reg [191:0] matev, output reg [15:0] dpcyc);
  localparam BM = 6;
  reg [1:0] st; reg [4:0] t; reg [2:0] curw; reg [5:0] reach; reg [6:0] Mk;
  reg [1023:0] f;                 // 64 states x 16 bits
  reg [191:0] chmem [0:31];
  integer n, k;

  wire [9:0] Bt = rB;
  wire [4:0] Lt = rL;
  wire [5:0] tl = {1'b0, t} + {1'b0, Lt};
  wire [5:0] rnew = (tl > reach) ? tl : reach;
  reg [6:0] rr;  // q14: reach - t
  wire [5:0] span = ($signed({2'b00, Lt}) > $signed(rr)) ? {1'b0, Lt} : rr[5:0];
  wire [2:0] lim = (span > BM) ? 3'd6 : span[2:0];
  wire [6:0] NSn = 7'd1 << lim;
  function [15:0] sat16(input [16:0] x); sat16 = x[16] ? 16'hFFFF : x[15:0]; endfunction
  function [15:0] fget(input [7:0] idx); fget = (idx < 64) ? f[idx[5:0]*16 +: 16] : 16'hFFFF; endfunction

  reg [1023:0] fnew; reg [191:0] row;
  reg [15:0] cv [0:7]; reg [2:0] cd [0:7]; reg [15:0] src; reg [7:0] M;
  reg [15:0] l1v [0:3]; reg [2:0] l1c [0:3]; reg [15:0] l2v [0:1]; reg [2:0] l2c [0:1]; reg [15:0] l3v; reg [2:0] l3c;
  integer q;
  always @* begin
    for (n = 0; n < 64; n = n + 1) begin
      // candidates in increasing order of source state: pairs k = 6..1, boundary, already used
      for (q = 0; q < 8; q = q + 1) begin cv[q] = 16'hFFFF; cd[q] = 3'd0; end
      M = 8'd0; src = 16'hFFFF;
      if (n < NSn) begin
        for (k = 6; k >= 1; k = k - 1) begin
          cd[6 - k] = k;
          if (k <= lim && n[k-1] && ({1'b0, t} + k < m) && rA[k - 1]) begin
            M = (n << 1) & ~(8'd1 << k); src = fget(M);
            cv[6 - k] = (src == 16'hFFFF) ? 16'hFFFF : sat16({1'b0, src} + {7'd0, rD[(k - 1)*10 +: 10]});
          end
        end
        M = n << 1; src = fget(M); cd[6] = 3'd0;
        cv[6] = (src == 16'hFFFF) ? 16'hFFFF : sat16({1'b0, src} + {7'd0, Bt});
        M = (n << 1) | 1; src = fget(M); cd[7] = 3'd7; cv[7] = src;
      end
      for (q = 0; q < 4; q = q + 1) begin
        if (cv[2*q+1] < cv[2*q]) begin l1v[q] = cv[2*q+1]; l1c[q] = cd[2*q+1]; end else begin l1v[q] = cv[2*q]; l1c[q] = cd[2*q]; end
      end
      for (q = 0; q < 2; q = q + 1) begin
        if (l1v[2*q+1] < l1v[2*q]) begin l2v[q] = l1v[2*q+1]; l2c[q] = l1c[2*q+1]; end else begin l2v[q] = l1v[2*q]; l2c[q] = l1c[2*q]; end
      end
      if (l2v[1] < l2v[0]) begin l3v = l2v[1]; l3c = l2c[1]; end else begin l3v = l2v[0]; l3c = l2c[0]; end
      fnew[n*16 +: 16] = l3v; row[n*3 +: 3] = (l3v == 16'hFFFF) ? 3'd0 : l3c;
    end
  end

  wire [2:0] bcode = chmem[t][Mk[5:0]*3 +: 3];

  always @(posedge clk) begin
    if (start) begin
      st <= 2'd1; t <= 0; curw <= 3'd1; reach <= 0; rr <= 7'd0; done <= 1'b0; dpcyc <= 0; matev <= {32{6'd63}};
      f <= {{63{16'hFFFF}}, 16'd0};
    end else if (st == 2'd1) begin
      dpcyc <= dpcyc + 1; f <= fnew; chmem[t] <= row; curw <= lim; reach <= rnew;
      if ({1'b0, t} == m - 1) begin st <= 2'd2; Mk <= 0; rr <= {1'b0, span}; end else begin t <= t + 1; rr <= {1'b0, span} - 7'd1; end
    end else if (st == 2'd2) begin
      if (bcode == 3'd7) Mk <= {Mk[5:0], 1'b1};
      else if (bcode == 3'd0) begin matev[t*6 +: 6] <= 6'd62; Mk <= {Mk[5:0], 1'b0}; end
      else begin
        matev[t*6 +: 6] <= {1'b0, t} + bcode; matev[({1'b0, t} + bcode)*6 +: 6] <= {1'b0, t};
        Mk <= {Mk[5:0], 1'b0} & ~(7'd1 << bcode);
      end
      if (t == 0) begin st <= 2'd0; done <= 1'b1; end else t <= t - 1;
    end
  end
`ifdef VERILATOR
  always @(posedge clk) if (st == 2'd1 && !start && (rr != ({1'b0, reach} - {2'b00, t}) || span != rnew - {1'b0, t})) begin $display("Q14ASSERT matcher rr"); $stop; end
`endif
endmodule
