// fxp_butterfly.v -- reference fixed-point complex butterfly, 3 register ranks, throughput 1/cycle.
// X = A + w*B , Y = A - w*B.  Data Q(W-F).F signed, twiddle Q2.TF signed (W bits).
// w*B is computed exactly (4 real products), rounded once (round-half-up, shift TF), then added to / subtracted from A.
// ovf (sticky, cleared by clr_ovf) is raised when the rescaled product or one of the sums does not fit in W bits.
module fxp_butterfly #(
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
    localparam signed [PW-1:0] RND = ({{(PW-1){1'b0}},1'b1}) <<< (TF-1);
    // R1: the four real products, A delayed
    reg signed [2*W-1:0] p_rr, p_ii, p_ri, p_ir;
    reg signed [W-1:0]   a1r, a1i;
    always @(posedge clk) begin
        p_rr <= w_re * b_re;  p_ii <= w_im * b_im;
        p_ri <= w_re * b_im;  p_ir <= w_im * b_re;
        a1r <= a_re; a1i <= a_im;
    end
    // R2: combine, round once, rescale, fit check
    wire signed [PW-1:0] s_re = {p_rr[2*W-1], p_rr} - {p_ii[2*W-1], p_ii} + RND;
    wire signed [PW-1:0] s_im = {p_ri[2*W-1], p_ri} + {p_ir[2*W-1], p_ir} + RND;
    wire signed [PW-1:0] sh_re = s_re >>> TF;
    wire signed [PW-1:0] sh_im = s_im >>> TF;
    wire fit_re = &sh_re[PW-1:W-1] | ~|sh_re[PW-1:W-1];
    wire fit_im = &sh_im[PW-1:W-1] | ~|sh_im[PW-1:W-1];
    reg signed [W-1:0] m2r, m2i, a2r, a2i;
    reg                m2ovf;
    always @(posedge clk) begin
        m2r <= sh_re[W-1:0]; m2i <= sh_im[W-1:0]; m2ovf <= ~(fit_re & fit_im);
        a2r <= a1r; a2i <= a1i;
    end
    reg [1:0] vp;
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin vp <= 0; out_valid <= 0; ovf <= 0; end
        else begin vp <= {vp[0], in_valid}; out_valid <= vp[1]; if (clr_ovf) ovf <= 0; end
    end
    // R3: final add / subtract
    wire signed [W:0] xr = {a2r[W-1],a2r} + {m2r[W-1],m2r};
    wire signed [W:0] xi = {a2i[W-1],a2i} + {m2i[W-1],m2i};
    wire signed [W:0] yr = {a2r[W-1],a2r} - {m2r[W-1],m2r};
    wire signed [W:0] yi = {a2i[W-1],a2i} - {m2i[W-1],m2i};
    wire ovf_add = (xr[W]^xr[W-1]) | (xi[W]^xi[W-1]) | (yr[W]^yr[W-1]) | (yi[W]^yi[W-1]);
    always @(posedge clk) begin
        x_re <= xr[W-1:0]; x_im <= xi[W-1:0]; y_re <= yr[W-1:0]; y_im <= yi[W-1:0];
        if (vp[1] & (ovf_add | m2ovf)) ovf <= 1'b1;
    end
endmodule
