/*
 * Copyright (c) 2026
 * SPDX-License-Identifier: Apache-2.0
 *
 * Distance-3 surface-code decoder (exact minimum-weight matching with one-pass correlation), serialised:
 * one trellis step per clock, about 23 clocks per syndrome round. Weights are fixed at build time for one
 * patch and basis of Google's Willow d=3 data (d3_at_q4_5, X basis), 9-bit path costs.
 *
 * Pins
 *   ui_in[3:0]  detection events of the decoded basis for one round (4 stabilisers)
 *   ui_in[7:4]  detection events of the other basis for the same round (used for correlation weights)
 *   uio_in[0]   valid: a rising edge presents one round (only when ready is high)
 *   uio_in[1]   eos: held with valid on the final round of a shot
 *   uio_in[2]   start: a rising edge clears the decoder for a new shot
 *   uo_out[0]   obs: predicted logical flip (meaningful when done is high)
 *   uo_out[1]   done: the prediction for the current shot is ready
 *   uo_out[2]   busy
 *   uo_out[3]   ready: the host may present the next round
 *
 * Change from m05's tt_um_m05_d3ser: valid and start act on their rising edge, so a host may hold them high for
 * any number of clocks. With one-clock pulses the behaviour is identical to m05's wrapper.
 */
`default_nettype none
module tt_um_qec_d3ser (
    input  wire [7:0] ui_in,
    output wire [7:0] uo_out,
    input  wire [7:0] uio_in,
    output wire [7:0] uio_out,
    output wire [7:0] uio_oe,
    input  wire       ena,
    input  wire       clk,
    input  wire       rst_n
);
  reg [7:0] r_d; reg r_valid, r_eos, r_start, p_valid, p_start;
  reg [2:0] k; reg [1:0] flush; reg done;
  wire rst = ~rst_n;
  wire core_busy, obs, obs_valid;
  wire v_edge = r_valid & ~p_valid;
  wire s_edge = r_start & ~p_start;
  wire idle = ~core_busy;
  wire take = v_edge & idle & (flush == 2'd0) & ~s_edge;
  wire fgo = (flush != 2'd0) & idle & ~s_edge;
  wire shift = take | fgo;
  wire step = shift & (k >= 3'd3);
  wire first = shift & (k == 3'd3);
  wire last = fgo & (flush == 2'd1);
  always @(posedge clk) begin
    if (rst) begin
      r_d <= 8'd0; r_valid <= 1'b0; r_eos <= 1'b0; r_start <= 1'b0; p_valid <= 1'b0; p_start <= 1'b0;
      k <= 3'd0; flush <= 2'd0; done <= 1'b0;
    end else begin
      r_d <= ui_in; r_valid <= uio_in[0]; r_eos <= uio_in[1]; r_start <= uio_in[2];
      p_valid <= r_valid; p_start <= r_start;
      if (s_edge) begin k <= 3'd0; flush <= 2'd0; done <= 1'b0; end
      else begin
        if (shift && k != 3'd4) k <= k + 3'd1;
        if (take && r_eos) flush <= 2'd3;
        else if (fgo) flush <= flush - 2'd1;
        if (obs_valid) done <= 1'b1;
      end
    end
  end
  trserstream dec(.clk(clk), .rst(rst), .clear(s_edge), .shift(shift), .step(step), .first(first), .last(last),
                  .mem_layer(take ? r_d[3:0] : 4'd0), .oth_layer(take ? r_d[7:4] : 4'd0),
                  .obs(obs), .obs_valid(obs_valid), .busy(core_busy));
  wire busy = core_busy | (flush != 2'd0);
  wire ready = ~(busy | v_edge | s_edge);
  assign uo_out = {4'd0, ready, busy, done, obs};
  assign uio_out = 8'd0;
  assign uio_oe = 8'd0;
  wire _unused = &{ena, uio_in[7:3], 1'b0};
endmodule
`default_nettype wire
