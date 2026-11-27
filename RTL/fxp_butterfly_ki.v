// fxp_butterfly_ki.v -- pipelined butterfly, forward and inverse (W = 64 only), three-multiplication complex product.
// inv = 0 (forward) : X = A + w*B ,            Y = A - w*B                       (shift TF, one rounding)
// inv = 1 (inverse) : X = (A + B)/2 ,          Y = (A - B)*conj(w)/2             (per-stage halving, one rounding)
// 'inv' is static during an FFT run. The multiplier is shared: in inverse mode its operands are d = A - B and conj(w).
// Rounding: forward round-half-up of P/2^TF ; inverse round-half-up of (A+B)/2 and of P/2^(TF+1).
// Latency LAT = 11 register ranks, throughput 1/cycle. Needs mul65_groups (fxp_butterfly_k.v).
module combine7r #(parameter PW = 129, parameter IW = 39) (
    input  wire                 clk,
    input  wire signed [PW-1:0] rnd,
    input  wire signed [IW-1:0] G0, G1, G2, G3, G4, G5, G6,
    output reg  signed [PW-1:0] S
);
    reg signed [PW-1:0] A, B, C, D, E, Fv;
    wire signed [PW-1:0] e0 = G0, e1 = G1, e2 = G2, e3 = G3, e4 = G4, e5 = G5, e6 = G6;
    always @(posedge clk) begin
        A  <= e0 + (e1 <<< 16);
        B  <= (e2 <<< 32) + (e3 <<< 48);
        C  <= (e4 <<< 64) + (e5 <<< 80);
        D  <= (e6 <<< 96);
        E  <= A + B;
        Fv <= C + D;
        S  <= E + Fv + rnd;
    end
endmodule

module fxp_butterfly_ki #(
    parameter W  = 64,
    parameter TF = 62
)(
    input  wire                 clk, rst_n, clr_ovf, in_valid, inv,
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
    // R1: mode-dependent operands (inverse: d = A-B for the multiplier, (A+B+1)>>1 carried as the "A" operand, conj(w))
    wire signed [W:0] dr = {a0r[W-1],a0r} - {b0r[W-1],b0r};
    wire signed [W:0] di = {a0i[W-1],a0i} - {b0i[W-1],b0i};
    wire signed [W:0] sr = {a0r[W-1],a0r} + {b0r[W-1],b0r} + 1;
    wire signed [W:0] si = {a0i[W-1],a0i} + {b0i[W-1],b0i} + 1;
    wire signed [W:0] hr = sr >>> 1;
    wire signed [W:0] hi = si >>> 1;
    reg signed [W-1:0] A1r, A1i, B1r, B1i, Wr1, Wi1;
    reg                pre_ovf;
    always @(posedge clk) begin
        A1r <= inv ? hr[W-1:0] : a0r;      A1i <= inv ? hi[W-1:0] : a0i;
        B1r <= inv ? dr[W-1:0] : b0r;      B1i <= inv ? di[W-1:0] : b0i;
        Wr1 <= w0r;                         Wi1 <= inv ? -w0i : w0i;
        pre_ovf <= inv & ((dr[W]^dr[W-1]) | (di[W]^di[W-1]));
    end
    // R2: pre-additions of the three-multiplication product
    reg signed [W:0] s1, d2, s3, w2, b2r, b2i;
    always @(posedge clk) begin
        s1 <= {B1r[W-1], B1r} + {B1i[W-1], B1i};
        d2 <= {Wi1[W-1], Wi1} - {Wr1[W-1], Wr1};
        s3 <= {Wr1[W-1], Wr1} + {Wi1[W-1], Wi1};
        w2 <= {Wr1[W-1], Wr1};  b2r <= {B1r[W-1], B1r};  b2i <= {B1i[W-1], B1i};
    end
    // R3,R4: limb multipliers
    wire signed [37:0] p0,p1,p2,p3,p4,p5,p6, q0,q1,q2,q3,q4,q5,q6, r0,r1,r2,r3,r4,r5,r6;
    mul65_groups m1(clk, w2,  s1, p0,p1,p2,p3,p4,p5,p6);
    mul65_groups m2(clk, b2r, d2, q0,q1,q2,q3,q4,q5,q6);
    mul65_groups m3(clk, b2i, s3, r0,r1,r2,r3,r4,r5,r6);
    // R5: group combination
    reg signed [38:0] Gr0,Gr1,Gr2,Gr3,Gr4,Gr5,Gr6, Gi0,Gi1,Gi2,Gi3,Gi4,Gi5,Gi6;
    always @(posedge clk) begin
        Gr0<=p0-r0; Gr1<=p1-r1; Gr2<=p2-r2; Gr3<=p3-r3; Gr4<=p4-r4; Gr5<=p5-r5; Gr6<=p6-r6;
        Gi0<=p0+q0; Gi1<=p1+q1; Gi2<=p2+q2; Gi3<=p3+q3; Gi4<=p4+q4; Gi5<=p5+q5; Gi6<=p6+q6;
    end
    // R6,R7,R8: adder tree + mode-dependent rounding constant
    wire signed [PW-1:0] rnd = inv ? ({{(PW-1){1'b0}},1'b1} <<< TF) : ({{(PW-1){1'b0}},1'b1} <<< (TF-1));
    wire signed [PW-1:0] s_re, s_im;
    combine7r #(.PW(PW), .IW(39)) c_re(clk, rnd, Gr0,Gr1,Gr2,Gr3,Gr4,Gr5,Gr6, s_re);
    combine7r #(.PW(PW), .IW(39)) c_im(clk, rnd, Gi0,Gi1,Gi2,Gi3,Gi4,Gi5,Gi6, s_im);
    // R9: rescale (TF forward, TF+1 inverse) and fit check
    wire signed [PW-1:0] sh_re = inv ? (s_re >>> (TF+1)) : (s_re >>> TF);
    wire signed [PW-1:0] sh_im = inv ? (s_im >>> (TF+1)) : (s_im >>> TF);
    wire fit_re = &sh_re[PW-1:W-1] | ~|sh_re[PW-1:W-1];
    wire fit_im = &sh_im[PW-1:W-1] | ~|sh_im[PW-1:W-1];
    reg signed [W-1:0] m9r, m9i; reg m9ovf;
    always @(posedge clk) begin m9r <= sh_re[W-1:0]; m9i <= sh_im[W-1:0]; m9ovf <= ~(fit_re & fit_im); end
    // "A" operand and pre-overflow flag delayed to R9
    reg signed [W-1:0] adr [2:9], adi [2:9];
    reg [9:2]          po;
    integer d;
    always @(posedge clk) begin
        adr[2] <= A1r; adi[2] <= A1i; po[2] <= pre_ovf;
        for (d = 3; d < 10; d = d + 1) begin adr[d] <= adr[d-1]; adi[d] <= adi[d-1]; po[d] <= po[d-1]; end
    end
    reg [9:0] vp;
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin vp <= 0; out_valid <= 0; ovf <= 0; end
        else begin vp <= {vp[8:0], in_valid}; out_valid <= vp[9]; if (clr_ovf) ovf <= 0; end
    end
    // R10: forward: A +/- m ; inverse: X = A (already (A+B)/2), Y = m
    wire signed [W:0] xr = {adr[9][W-1],adr[9]} + {m9r[W-1],m9r};
    wire signed [W:0] xi = {adi[9][W-1],adi[9]} + {m9i[W-1],m9i};
    wire signed [W:0] yr = {adr[9][W-1],adr[9]} - {m9r[W-1],m9r};
    wire signed [W:0] yi = {adi[9][W-1],adi[9]} - {m9i[W-1],m9i};
    wire ovf_add = (xr[W]^xr[W-1]) | (xi[W]^xi[W-1]) | (yr[W]^yr[W-1]) | (yi[W]^yi[W-1]);
    always @(posedge clk) begin
        x_re <= inv ? adr[9] : xr[W-1:0];  x_im <= inv ? adi[9] : xi[W-1:0];
        y_re <= inv ? m9r    : yr[W-1:0];  y_im <= inv ? m9i    : yi[W-1:0];
        if (vp[9] & ((~inv & ovf_add) | m9ovf | po[9])) ovf <= 1'b1;
    end
endmodule
