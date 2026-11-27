// sig_post.v -- signature post-processing: rounding of the iFFT outputs, squared-norm test, Falcon compression of s2.
// STATUS: NOT SIMULATED, NOT SYNTHESISED, NOT EVEN SYNTAX-CHECKED (no Verilog tool was available).
//         Its arithmetic is mirrored in rtl_mirror_check.py and compared with the Python model there.
// Input stream (one pair per accepted cycle, coefficient order j = 0 .. n-1 of s2; s1 in the same order or any order):
//   s1_raw, s2_raw : Q.(SH) fixed-point words produced by the iFFT of the datapath (value * 2^(42-SC)),
//                    i.e. integer = (raw + 2^(SH-1)) >>> SH with SH = 42 - SC (SC = 11 -> SH = 31).
// Output: compressed bytes of s2 (Falcon format: sign, 7 low bits, unary high part), at byte index ob_idx.
//   The consumer's memory is expected to be zero-initialised: only non-padding bytes are emitted.
module sig_post #(parameter SH = 31)(
  input  wire        clk, rst_n,
  input  wire        clear,                 // start of a signature
  input  wire [31:0] beta2,                 // floor(beta^2): 34034726 (n=512), 70265242 (n=1024)
  input  wire [15:0] nbytes_max,            // size of the compressed field: 625 (n=512), 1239 (n=1024)
  input  wire        in_valid,
  input  wire signed [63:0] s1_raw, s2_raw,
  input  wire        in_last,
  output wire        in_ready,
  output reg         ob_valid,
  output reg  [7:0]  ob_data,
  output reg  [15:0] ob_idx,
  output reg         done, norm_ok, comp_ok
);
  localparam [1:0] S_IN = 0, S_DR = 1, S_FL = 2, S_FIN = 3;
  reg [1:0]  fsm;
  assign in_ready = (fsm == S_IN);

  // rounding (round-half-up) and range detection
  wire signed [64:0] r1 = {s1_raw[63], s1_raw} + (65'sd1 <<< (SH-1));
  wire signed [64:0] r2 = {s2_raw[63], s2_raw} + (65'sd1 <<< (SH-1));
  wire signed [64:0] v1 = r1 >>> SH;
  wire signed [64:0] v2 = r2 >>> SH;
  wire big1 = (v1 > 65'sd16383) || (v1 < -65'sd16383);     // |s| >= 2^14 already violates the norm bound
  wire big2 = (v2 > 65'sd16383) || (v2 < -65'sd16383);
  wire signed [15:0] w1 = v1[15:0];
  wire signed [15:0] w2 = v2[15:0];
  wire [15:0] a2   = (w2 < 0) ? -w2 : w2;                  // |s2|
  wire        sg   = (w2 < 0);
  wire        c_ok = ~big2 && (a2 <= 16'd2047);
  wire [3:0]  kk   = a2[10:7];
  wire [6:0]  lo   = a2[6:0];
  wire [4:0]  cl   = 5'd9 + kk;                            // codeword length
  wire [23:0] cw   = ({23'd0, sg} << (8 + kk)) | ({17'd0, lo} << (1 + kk)) | 24'd1;
  wire [31:0] sq1  = w1 * w1;
  wire [31:0] sq2  = w2 * w2;

  reg [47:0] buf_r;  reg [6:0] bl;  reg [15:0] cnt;  reg [47:0] acc;
  reg big_seen, comp_bad, pend_last;
  wire [47:0] buf_n = (buf_r << cl) | {24'd0, cw};

  always @(posedge clk or negedge rst_n) begin
    if (!rst_n) begin
      fsm <= S_IN; ob_valid <= 0; ob_data <= 0; ob_idx <= 0; done <= 0; norm_ok <= 0; comp_ok <= 0;
      buf_r <= 0; bl <= 0; cnt <= 0; acc <= 0; big_seen <= 0; comp_bad <= 0; pend_last <= 0;
    end else begin
      ob_valid <= 0; done <= 0;
      if (clear) begin
        fsm <= S_IN; buf_r <= 0; bl <= 0; cnt <= 0; acc <= 0; big_seen <= 0; comp_bad <= 0; pend_last <= 0;
      end else case (fsm)
        S_IN: if (in_valid) begin
          acc      <= acc + {16'd0, sq1} + {16'd0, sq2};
          big_seen <= big_seen | big1 | big2;
          comp_bad <= comp_bad | ~c_ok;
          buf_r    <= buf_n;
          bl       <= bl + {2'd0, cl};
          pend_last <= in_last;
          fsm      <= S_DR;
        end
        S_DR: begin
          if (bl >= 7'd8) begin
            if (cnt < nbytes_max) begin ob_valid <= 1; ob_data <= buf_r[bl-7'd8 +: 8]; ob_idx <= cnt; end
            else comp_bad <= 1;
            cnt <= cnt + 1; bl <= bl - 7'd8;
          end else fsm <= pend_last ? S_FL : S_IN;
        end
        S_FL: begin                                         // flush the last partial byte, zero-padded on the right
          if (bl != 0) begin
            if (cnt < nbytes_max) begin ob_valid <= 1; ob_data <= (buf_r << (7'd8 - bl)); ob_idx <= cnt; end
            else comp_bad <= 1;
            cnt <= cnt + 1;
          end
          fsm <= S_FIN;
        end
        S_FIN: begin
          norm_ok <= ~big_seen & (acc <= {16'd0, beta2});
          comp_ok <= ~comp_bad;
          done    <= 1;
          fsm     <= S_IN;
        end
      endcase
    end
  end
endmodule
