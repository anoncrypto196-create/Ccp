// shake256_h2p.v -- SHAKE-256 (Keccak-f[1600], one round per cycle) + Falcon hash-to-point.
// STATUS: NOT SIMULATED, NOT SYNTHESISED, NOT EVEN SYNTAX-CHECKED (no Verilog tool was available).
//         The algorithm it implements is mirrored in rtl_mirror_check.py and checked against hashlib there.
// Absorbs ONE block: nonce(40 bytes) || message, total length <= 135 bytes (rate 136). Longer messages are
// not supported (hash the message first, or extend the absorb loop).
// Output: Falcon hash-to-point, c_i = t mod q for 16-bit big-endian words t < 5q, one word per cycle.
// No back-pressure: the consumer must accept out_valid in the cycle it is raised.
module shake256_h2p (
  input  wire        clk, rst_n,
  input  wire        init,                         // idle only: clear the sponge state
  input  wire        ld_en,                        // idle only: write byte ld_byte at index ld_addr (0..134)
  input  wire [7:0]  ld_addr, ld_byte,
  input  wire        start,
  input  wire [7:0]  len,                          // number of loaded bytes (nonce + message), <= 135
  input  wire [15:0] ncoef,                        // n (512 or 1024)
  output reg         out_valid,
  output reg  [13:0] out_coef,
  output reg  [15:0] out_idx,
  output reg         busy, done
);
  localparam [15:0] Q = 16'd12289;
  localparam [3:0] S_IDLE = 0, S_PAD1 = 1, S_PAD2 = 2, S_PERM = 3, S_SQ = 4, S_DONE = 5;

  function [63:0] rc(input [4:0] r);
    case (r)
      5'd0:  rc = 64'h0000000000000001; 5'd1:  rc = 64'h0000000000008082;
      5'd2:  rc = 64'h800000000000808A; 5'd3:  rc = 64'h8000000080008000;
      5'd4:  rc = 64'h000000000000808B; 5'd5:  rc = 64'h0000000080000001;
      5'd6:  rc = 64'h8000000080008081; 5'd7:  rc = 64'h8000000000008009;
      5'd8:  rc = 64'h000000000000008A; 5'd9:  rc = 64'h0000000000000088;
      5'd10: rc = 64'h0000000080008009; 5'd11: rc = 64'h000000008000000A;
      5'd12: rc = 64'h000000008000808B; 5'd13: rc = 64'h800000000000008B;
      5'd14: rc = 64'h8000000000008089; 5'd15: rc = 64'h8000000000008003;
      5'd16: rc = 64'h8000000000008002; 5'd17: rc = 64'h8000000000000080;
      5'd18: rc = 64'h000000000000800A; 5'd19: rc = 64'h800000008000000A;
      5'd20: rc = 64'h8000000080008081; 5'd21: rc = 64'h8000000000008080;
      5'd22: rc = 64'h0000000080000001; 5'd23: rc = 64'h8000000080008008;
      default: rc = 64'h0;
    endcase
  endfunction
  // rotation offset of lane x+5y
  function [5:0] rho(input [4:0] i);
    case (i)
      0: rho=0;  1: rho=1;  2: rho=62; 3: rho=28; 4: rho=27;
      5: rho=36; 6: rho=44; 7: rho=6;  8: rho=55; 9: rho=20;
      10: rho=3; 11: rho=10; 12: rho=43; 13: rho=25; 14: rho=39;
      15: rho=41; 16: rho=45; 17: rho=15; 18: rho=21; 19: rho=8;
      20: rho=18; 21: rho=2; 22: rho=61; 23: rho=56; 24: rho=14;
      default: rho=0;
    endcase
  endfunction
  function [63:0] rol(input [63:0] x, input [5:0] r);
    rol = (r == 0) ? x : ((x << r) | (x >> (7'd64 - r)));
  endfunction

  function [1599:0] kround(input [1599:0] s, input [4:0] r);
    reg [63:0] A [0:24]; reg [63:0] B [0:24]; reg [63:0] C [0:4]; reg [63:0] D [0:4];
    integer i, x, y;
    begin
      for (i = 0; i < 25; i = i + 1) A[i] = s[64*i +: 64];
      for (x = 0; x < 5; x = x + 1) C[x] = A[x] ^ A[x+5] ^ A[x+10] ^ A[x+15] ^ A[x+20];
      for (x = 0; x < 5; x = x + 1) D[x] = C[(x+4)%5] ^ rol(C[(x+1)%5], 6'd1);
      for (i = 0; i < 25; i = i + 1) A[i] = A[i] ^ D[i%5];
      for (x = 0; x < 5; x = x + 1)
        for (y = 0; y < 5; y = y + 1)
          B[y + 5*((2*x + 3*y) % 5)] = rol(A[x + 5*y], rho(x + 5*y));
      for (y = 0; y < 5; y = y + 1)
        for (x = 0; x < 5; x = x + 1)
          A[x + 5*y] = B[x + 5*y] ^ (~B[(x+1)%5 + 5*y] & B[(x+2)%5 + 5*y]);
      A[0] = A[0] ^ rc(r);
      for (i = 0; i < 25; i = i + 1) kround[64*i +: 64] = A[i];
    end
  endfunction

  reg [1599:0] st;
  reg [3:0]  fsm;
  reg [4:0]  rnd;
  reg [7:0]  plen, bp;
  reg [15:0] cnt, nco;

  wire [15:0] t  = {st[8*bp +: 8], st[8*(bp+8'd1) +: 8]};     // big-endian pair of squeezed bytes
  wire        ok = (t < 16'd61445);                          // 5q
  wire [15:0] cr = (t >= 4*Q) ? t - 4*Q : (t >= 3*Q) ? t - 3*Q : (t >= 2*Q) ? t - 2*Q : (t >= Q) ? t - Q : t;

  always @(posedge clk or negedge rst_n) begin
    if (!rst_n) begin
      fsm <= S_IDLE; busy <= 0; done <= 0; out_valid <= 0; out_coef <= 0; out_idx <= 0;
      st <= 1600'd0; rnd <= 0; plen <= 0; bp <= 0; cnt <= 0; nco <= 0;
    end else begin
      done <= 1'b0; out_valid <= 1'b0;
      case (fsm)
        S_IDLE: begin
          if (init) st <= 1600'd0;
          if (ld_en) st[8*ld_addr +: 8] <= ld_byte;
          if (start) begin plen <= len; nco <= ncoef; cnt <= 0; busy <= 1; fsm <= S_PAD1; end
        end
        S_PAD1: begin st[8*plen +: 8] <= st[8*plen +: 8] ^ 8'h1F; fsm <= S_PAD2; end
        S_PAD2: begin st[8*135 +: 8] <= st[8*135 +: 8] ^ 8'h80; rnd <= 0; fsm <= S_PERM; end
        S_PERM: begin
          st <= kround(st, rnd); rnd <= rnd + 1;
          if (rnd == 5'd23) begin bp <= 0; fsm <= S_SQ; end
        end
        S_SQ: begin
          if (ok) begin
            out_valid <= 1; out_coef <= cr[13:0]; out_idx <= cnt; cnt <= cnt + 1;
          end
          if (ok && (cnt + 16'd1 == nco)) fsm <= S_DONE;
          else if (bp == 8'd134) begin rnd <= 0; fsm <= S_PERM; end
          bp <= bp + 8'd2;
        end
        S_DONE: begin done <= 1; busy <= 0; fsm <= S_IDLE; end
        default: fsm <= S_IDLE;
      endcase
    end
  end
endmodule
