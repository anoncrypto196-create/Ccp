// fxp_butterfly_k.v -- pipelined butterfly with a 3-multiplication complex product (W = 64 only),
// bit-exact with fxp_butterfly. X = A + w*B, Y = A - w*B.
//   k1 = w_re*(b_re + b_im), k2 = b_re*(w_im - w_re), k3 = b_im*(w_re + w_im)
//   re(w*b) = k1 - k3 ,  im(w*b) = k1 + k2          (exact integer identities)
// Each product is split into 16-bit limbs (18x18 signed partial products, one DSP/MULT18x18 each):
// 3 x 16 = 48 partial products instead of 4 x 16 = 64. Latency LAT = 10 register ranks, throughput 1/cycle.
module mul65_groups (
    input  wire               clk,
    input  wire signed [64:0] a, b,
    output reg  signed [37:0] g0, g1, g2, g3, g4, g5, g6
);
    wire signed [17:0] al [0:3];
    wire signed [17:0] bl [0:3];
    genvar i;
    generate for (i = 0; i < 3; i = i + 1) begin : L
        assign al[i] = {2'b00, a[16*i +: 16]};
        assign bl[i] = {2'b00, b[16*i +: 16]};
    end endgenerate
    assign al[3] = {a[64], a[64:48]};
    assign bl[3] = {b[64], b[64:48]};
    reg signed [35:0] pp [0:15];
    integer p, q;
    always @(posedge clk) begin
        for (p = 0; p < 4; p = p + 1)
            for (q = 0; q < 4; q = q + 1)
                pp[4*p+q] <= al[p] * bl[q];
        g0 <= pp[0];
        g1 <= pp[1] + pp[4];
        g2 <= pp[2] + pp[5] + pp[8];
        g3 <= pp[3] + pp[6] + pp[9] + pp[12];
        g4 <= pp[7] + pp[10] + pp[13];
        g5 <= pp[11] + pp[14];
        g6 <= pp[15];
    end
endmodule

module combine7w #(parameter PW = 129, parameter TF = 62, parameter IW = 39) (
    input  wire                 clk,
    input  wire signed [IW-1:0] G0, G1, G2, G3, G4, G5, G6,
    output reg  signed [PW-1:0] S
);
    localparam signed [PW-1:0] RND = ({{(PW-1){1'b0}},1'b1}) <<< (TF-1);
    reg signed [PW-1:0] A, B, C, D, E, Fv;
    wire signed [PW-1:0] e0 = G0, e1 = G1, e2 = G2, e3 = G3, e4 = G4, e5 = G5, e6 = G6;
    always @(posedge clk) begin
        A  <= e0 + (e1 <<< 16);
        B  <= (e2 <<< 32) + (e3 <<< 48);
        C  <= (e4 <<< 64) + (e5 <<< 80);
        D  <= (e6 <<< 96);
        E  <= A + B;
        Fv <= C + D;
        S  <= E + Fv + RND;
    end
endmodule

module fxp_butterfly_k #(
    parameter W  = 64,
    parameter TF = 62
)(
    input  wire                 clk, rst_n, clr_ovf, in_valid,
    input  wire signed [W-1:0]  a_re, a_im, b_re, b_im, w_re, w_im,
    output reg                  out_valid,
    output reg  signed [W-1:0]  x_re, x_im, y_re, y_im,
    output reg                  ovf
);
    localparam PW = 2*W + 1;
    // R0: input registers
    reg signed [W-1:0] a0r, a0i, b0r, b0i, w0r, w0i;
    always @(posedge clk) begin
        a0r <= a_re; a0i <= a_im; b0r <= b_re; b0i <= b_im; w0r <= w_re; w0i <= w_im;
    end
    // R1: pre-additions (65-bit) and aligned operands
    reg signed [W:0] s1, d2, s3, w1, b1r_, b1i_;
    always @(posedge clk) begin
        s1 <= {b0r[W-1], b0r} + {b0i[W-1], b0i};
        d2 <= {w0i[W-1], w0i} - {w0r[W-1], w0r};
        s3 <= {w0r[W-1], w0r} + {w0i[W-1], w0i};
        w1 <= {w0r[W-1], w0r};  b1r_ <= {b0r[W-1], b0r};  b1i_ <= {b0i[W-1], b0i};
    end
    // R2,R3: three limb multipliers
    wire signed [37:0] p0,p1,p2,p3,p4,p5,p6, q0,q1,q2,q3,q4,q5,q6, r0,r1,r2,r3,r4,r5,r6;
    mul65_groups m1(clk, w1,   s1, p0,p1,p2,p3,p4,p5,p6);   // k1 = w_re   * (b_re + b_im)
    mul65_groups m2(clk, b1r_, d2, q0,q1,q2,q3,q4,q5,q6);   // k2 = b_re   * (w_im - w_re)
    mul65_groups m3(clk, b1i_, s3, r0,r1,r2,r3,r4,r5,r6);   // k3 = b_im   * (w_re + w_im)
    // R4: real = k1 - k3 ; imag = k1 + k2  (at group level)
    reg signed [38:0] Gr0,Gr1,Gr2,Gr3,Gr4,Gr5,Gr6, Gi0,Gi1,Gi2,Gi3,Gi4,Gi5,Gi6;
    always @(posedge clk) begin
        Gr0<=p0-r0; Gr1<=p1-r1; Gr2<=p2-r2; Gr3<=p3-r3; Gr4<=p4-r4; Gr5<=p5-r5; Gr6<=p6-r6;
        Gi0<=p0+q0; Gi1<=p1+q1; Gi2<=p2+q2; Gi3<=p3+q3; Gi4<=p4+q4; Gi5<=p5+q5; Gi6<=p6+q6;
    end
    // R5,R6,R7: adder tree + rounding constant
    wire signed [PW-1:0] s_re, s_im;
    combine7w #(.PW(PW), .TF(TF), .IW(39)) c_re(clk, Gr0,Gr1,Gr2,Gr3,Gr4,Gr5,Gr6, s_re);
    combine7w #(.PW(PW), .TF(TF), .IW(39)) c_im(clk, Gi0,Gi1,Gi2,Gi3,Gi4,Gi5,Gi6, s_im);
    // R8: rescale and fit check
    wire signed [PW-1:0] sh_re = s_re >>> TF;
    wire signed [PW-1:0] sh_im = s_im >>> TF;
    wire fit_re = &sh_re[PW-1:W-1] | ~|sh_re[PW-1:W-1];
    wire fit_im = &sh_im[PW-1:W-1] | ~|sh_im[PW-1:W-1];
    reg signed [W-1:0] m8r, m8i; reg m8ovf;
    always @(posedge clk) begin m8r <= sh_re[W-1:0]; m8i <= sh_im[W-1:0]; m8ovf <= ~(fit_re & fit_im); end
    // A operand delayed to R8 (8 ranks after R0)
    reg signed [W-1:0] adr [1:8], adi [1:8];
    integer d;
    always @(posedge clk) begin
        adr[1] <= a0r; adi[1] <= a0i;
        for (d = 2; d < 9; d = d + 1) begin adr[d] <= adr[d-1]; adi[d] <= adi[d-1]; end
    end
    reg [8:0] vp;
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin vp <= 0; out_valid <= 0; ovf <= 0; end
        else begin vp <= {vp[7:0], in_valid}; out_valid <= vp[8]; if (clr_ovf) ovf <= 0; end
    end
    // R9: final add/subtract
    wire signed [W:0] xr = {adr[8][W-1],adr[8]} + {m8r[W-1],m8r};
    wire signed [W:0] xi = {adi[8][W-1],adi[8]} + {m8i[W-1],m8i};
    wire signed [W:0] yr = {adr[8][W-1],adr[8]} - {m8r[W-1],m8r};
    wire signed [W:0] yi = {adi[8][W-1],adi[8]} - {m8i[W-1],m8i};
    wire ovf_add = (xr[W]^xr[W-1]) | (xi[W]^xi[W-1]) | (yr[W]^yr[W-1]) | (yi[W]^yi[W-1]);
    always @(posedge clk) begin
        x_re <= xr[W-1:0]; x_im <= xi[W-1:0]; y_re <= yr[W-1:0]; y_im <= yi[W-1:0];
        if (vp[8] & (ovf_add | m8ovf)) ovf <= 1'b1;
    end
endmodule
