// fxp_butterfly_p.v -- pipelined butterfly, four-multiplication complex product (W = 64 only), bit-exact with fxp_butterfly.
// X = A + w*B , Y = A - w*B.  Each 65x65 product is split into 16-bit limbs (18x18 signed partial products, 16 per product),
// summed by weight in a registered adder tree before the single rounding.  Latency LAT = 9 register ranks, throughput 1/cycle.
// Needs mul65_groups and combine7w (fxp_butterfly_k.v).
module fxp_butterfly_p #(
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
    // R1,R2: four limb multipliers
    wire signed [37:0] p0,p1,p2,p3,p4,p5,p6, q0,q1,q2,q3,q4,q5,q6, r0,r1,r2,r3,r4,r5,r6, t0,t1,t2,t3,t4,t5,t6;
    mul65_groups m1(clk, {w0r[W-1], w0r}, {b0r[W-1], b0r}, p0,p1,p2,p3,p4,p5,p6);   // w_re * b_re
    mul65_groups m2(clk, {w0i[W-1], w0i}, {b0i[W-1], b0i}, q0,q1,q2,q3,q4,q5,q6);   // w_im * b_im
    mul65_groups m3(clk, {w0r[W-1], w0r}, {b0i[W-1], b0i}, r0,r1,r2,r3,r4,r5,r6);   // w_re * b_im
    mul65_groups m4(clk, {w0i[W-1], w0i}, {b0r[W-1], b0r}, t0,t1,t2,t3,t4,t5,t6);   // w_im * b_re
    // R3: group level: real = w_re*b_re - w_im*b_im ; imag = w_re*b_im + w_im*b_re
    reg signed [38:0] Gr0,Gr1,Gr2,Gr3,Gr4,Gr5,Gr6, Gi0,Gi1,Gi2,Gi3,Gi4,Gi5,Gi6;
    always @(posedge clk) begin
        Gr0<=p0-q0; Gr1<=p1-q1; Gr2<=p2-q2; Gr3<=p3-q3; Gr4<=p4-q4; Gr5<=p5-q5; Gr6<=p6-q6;
        Gi0<=r0+t0; Gi1<=r1+t1; Gi2<=r2+t2; Gi3<=r3+t3; Gi4<=r4+t4; Gi5<=r5+t5; Gi6<=r6+t6;
    end
    // R4,R5,R6: adder tree + rounding constant
    wire signed [PW-1:0] s_re, s_im;
    combine7w #(.PW(PW), .TF(TF), .IW(39)) c_re(clk, Gr0,Gr1,Gr2,Gr3,Gr4,Gr5,Gr6, s_re);
    combine7w #(.PW(PW), .TF(TF), .IW(39)) c_im(clk, Gi0,Gi1,Gi2,Gi3,Gi4,Gi5,Gi6, s_im);
    // R7: rescale and fit check
    wire signed [PW-1:0] sh_re = s_re >>> TF;
    wire signed [PW-1:0] sh_im = s_im >>> TF;
    wire fit_re = &sh_re[PW-1:W-1] | ~|sh_re[PW-1:W-1];
    wire fit_im = &sh_im[PW-1:W-1] | ~|sh_im[PW-1:W-1];
    reg signed [W-1:0] m7r, m7i; reg m7ovf;
    always @(posedge clk) begin m7r <= sh_re[W-1:0]; m7i <= sh_im[W-1:0]; m7ovf <= ~(fit_re & fit_im); end
    // A operand delayed to R7
    reg signed [W-1:0] adr [1:7], adi [1:7];
    integer d;
    always @(posedge clk) begin
        adr[1] <= a0r; adi[1] <= a0i;
        for (d = 2; d < 8; d = d + 1) begin adr[d] <= adr[d-1]; adi[d] <= adi[d-1]; end
    end
    reg [7:0] vp;
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin vp <= 0; out_valid <= 0; ovf <= 0; end
        else begin vp <= {vp[6:0], in_valid}; out_valid <= vp[7]; if (clr_ovf) ovf <= 0; end
    end
    // R8: final add / subtract
    wire signed [W:0] xr = {adr[7][W-1],adr[7]} + {m7r[W-1],m7r};
    wire signed [W:0] xi = {adi[7][W-1],adi[7]} + {m7i[W-1],m7i};
    wire signed [W:0] yr = {adr[7][W-1],adr[7]} - {m7r[W-1],m7r};
    wire signed [W:0] yi = {adi[7][W-1],adi[7]} - {m7i[W-1],m7i};
    wire ovf_add = (xr[W]^xr[W-1]) | (xi[W]^xi[W-1]) | (yr[W]^yr[W-1]) | (yi[W]^yi[W-1]);
    always @(posedge clk) begin
        x_re <= xr[W-1:0]; x_im <= xi[W-1:0]; y_re <= yr[W-1:0]; y_im <= yi[W-1:0];
        if (vp[7] & (ovf_add | m7ovf)) ovf <= 1'b1;
    end
endmodule
