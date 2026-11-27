// fft_core.v -- fixed-point FFT / inverse FFT core: two simple-dual-port RAM banks (in place), twiddle ROM, sequencer.
// Schedule of the Falcon reference FFT (fft.c). LOGP = log2(number of complex points held in the RAM).
//   native  (Z[i]-native / reference code): NPTS = n/2 complex points, LOGP = log2(n) - 1
//   nominal (n complex points):             NPTS = n,                  LOGP = log2(n)
// Each stage performs NPTS/2 butterflies, one per cycle; there are LOGP stages, separated by a drain gap of D = LAT+2 cycles
// (D idle issue slots: the first read of a stage happens after the last write of the previous one).
// Word = {re, im}, each W bits (Q(W-F).F); twiddles Q2.TF read from the compact ROM GMFILE (2W-bit words,
// 2^LOGP - 1 entries: entry (2^s - 1 + group) holds the twiddle of group `group` of stage s).
// VAR selects the butterfly: 0 fxp_butterfly (LAT 3) | 1 fxp_butterfly_p (LAT 9, W=64) | 2 fxp_butterfly_k (LAT 10, W=64)
//                            3 fxp_butterfly_ki (LAT 11, W=64, forward and inverse). `inv` selects the direction when VAR = 3
// (it must be static during a run); the inverse runs the stages in reverse order with (A+B)/2, (A-B)*conj(w)/2.
// Cycle count (start to done) = LOGP*(NPTS/2 + D) + 2.
module fft_core #(
    parameter W = 64, TF = 62, LOGP = 8, VAR = 3,
    parameter GMFILE = "gmc.hex"
)(
    input  wire              clk, rst_n, start, inv,
    output reg               done,
    output wire              busy,
    input  wire              ld_en,
    input  wire [LOGP-1:0]   ld_addr,
    input  wire [2*W-1:0]    ld_data,
    input  wire [LOGP-1:0]   rd_addr,
    output wire [2*W-1:0]    rd_data,
    output wire              ovf
);
    localparam NPTS = 1 << LOGP;
    localparam NB   = NPTS / 2;
    localparam NGM  = (1 << LOGP) - 1;
    localparam LAT  = (VAR == 0) ? 3 : (VAR == 1) ? 9 : (VAR == 2) ? 10 : 11;
    localparam D    = LAT + 2;                  // issue slots skipped between stages
    localparam PL   = LAT + 3;                  // issue-to-write delay line length

    // ---------------- memories ----------------
    // bank(addr) = XOR of the address bits, index = addr >> 1: the operands j and j+ht of a butterfly differ in exactly
    // one bit, hence lie in different banks; each bank has one read and one write access per cycle.
    reg [2*W-1:0] m0 [0:NPTS/2-1];
    reg [2*W-1:0] m1 [0:NPTS/2-1];
    reg [2*W-1:0] q0, q1, tw;
    reg [2*W-1:0] rom [0:NGM-1];
    initial $readmemh(GMFILE, rom);
    wire [LOGP-2:0] ra0, ra1, wa0, wa1;
    wire            we0, we1;
    wire [2*W-1:0]  d0, d1;
    always @(posedge clk) begin if (we0) m0[wa0] <= d0; q0 <= m0[ra0]; end
    always @(posedge clk) begin if (we1) m1[wa1] <= d1; q1 <= m1[ra1]; end

    // ---------------- sequencer ----------------
    reg                run, last, drain;
    reg [3:0]          s;
    reg [LOGP-1:0]     k;
    reg [4:0]          gap;
    wire [3:0]         sh   = LOGP - 1 - s;
    wire [LOGP-1:0]    i1   = k >> sh;
    wire [LOGP-1:0]    jj   = k & ((({{(LOGP-1){1'b0}},1'b1}) << sh) - 1);
    wire [LOGP-1:0]    j    = (i1 << (sh + 1)) + jj;
    wire [LOGP-1:0]    jh   = j + (({{(LOGP-1){1'b0}},1'b1}) << sh);
    wire [LOGP-1:0]    twa  = ((({{(LOGP-1){1'b0}},1'b1}) << s) - 1) + i1;
    wire               issue = run & (gap == 0) & ~last;
    wire [3:0]         s_first = inv ? (LOGP - 1) : 4'd0;
    wire               s_end   = inv ? (s == 0) : (s == LOGP - 1);

    reg [LOGP-1:0]     j_q, jh_q, twa_q;
    always @(posedge clk) begin j_q <= j; jh_q <= jh; twa_q <= twa; end
    reg [PL-1:0]       vs;                      // vs[i] : an issue happened i+1 cycles ago
    reg [LOGP-1:0]     dl_a [0:PL-1];
    reg [LOGP-1:0]     dl_b [0:PL-1];
    integer ii;

    wire                bf_ov, bf_ovf;
    wire signed [W-1:0] xr, xi, yr, yi;
    wire [2*W-1:0]      opa, opb;
    reg  [2*W-1:0]      wx, wy;
    wire                bf_in = vs[1];
    wire                clr   = start & ~run;
    generate
        if (VAR == 0) begin : G_R
            fxp_butterfly #(.W(W), .TF(TF)) bf (.clk(clk), .rst_n(rst_n), .clr_ovf(clr), .in_valid(bf_in),
                .a_re(opa[2*W-1:W]), .a_im(opa[W-1:0]), .b_re(opb[2*W-1:W]), .b_im(opb[W-1:0]),
                .w_re(tw[2*W-1:W]), .w_im(tw[W-1:0]), .out_valid(bf_ov), .x_re(xr), .x_im(xi), .y_re(yr), .y_im(yi), .ovf(bf_ovf));
        end else if (VAR == 1) begin : G_P
            fxp_butterfly_p #(.W(W), .TF(TF)) bf (.clk(clk), .rst_n(rst_n), .clr_ovf(clr), .in_valid(bf_in),
                .a_re(opa[2*W-1:W]), .a_im(opa[W-1:0]), .b_re(opb[2*W-1:W]), .b_im(opb[W-1:0]),
                .w_re(tw[2*W-1:W]), .w_im(tw[W-1:0]), .out_valid(bf_ov), .x_re(xr), .x_im(xi), .y_re(yr), .y_im(yi), .ovf(bf_ovf));
        end else if (VAR == 2) begin : G_K
            fxp_butterfly_k #(.W(W), .TF(TF)) bf (.clk(clk), .rst_n(rst_n), .clr_ovf(clr), .in_valid(bf_in),
                .a_re(opa[2*W-1:W]), .a_im(opa[W-1:0]), .b_re(opb[2*W-1:W]), .b_im(opb[W-1:0]),
                .w_re(tw[2*W-1:W]), .w_im(tw[W-1:0]), .out_valid(bf_ov), .x_re(xr), .x_im(xi), .y_re(yr), .y_im(yi), .ovf(bf_ovf));
        end else begin : G_KI
            fxp_butterfly_ki #(.W(W), .TF(TF)) bf (.clk(clk), .rst_n(rst_n), .clr_ovf(clr), .in_valid(bf_in), .inv(inv),
                .a_re(opa[2*W-1:W]), .a_im(opa[W-1:0]), .b_re(opb[2*W-1:W]), .b_im(opb[W-1:0]),
                .w_re(tw[2*W-1:W]), .w_im(tw[W-1:0]), .out_valid(bf_ov), .x_re(xr), .x_im(xi), .y_re(yr), .y_im(yi), .ovf(bf_ovf));
        end
    endgenerate
    assign ovf  = bf_ovf;
    assign busy = run;

    wire            wr_v = vs[PL-1];
    wire            pj   = ^j_q;                 // bank of operand A at the read cycle
    reg             pj_q, pr_q;
    wire            pw   = ^dl_a[PL-2];          // bank of operand A at write time
    wire            pl   = ^ld_addr;
    always @(posedge clk) begin pj_q <= pj; pr_q <= ^rd_addr; end
    assign opa = pj_q ? q1 : q0;
    assign opb = pj_q ? q0 : q1;
    wire [LOGP-2:0] rj  = j_q[LOGP-1:1],  rjh = jh_q[LOGP-1:1];
    wire [LOGP-2:0] wja = dl_a[PL-2][LOGP-1:1], wjb = dl_b[PL-2][LOGP-1:1];
    // read port: sequencer while running, external read otherwise; write port: butterfly results / external load
    assign ra0 = run ? (pj ? rjh : rj)  : rd_addr[LOGP-1:1];
    assign ra1 = run ? (pj ? rj  : rjh) : rd_addr[LOGP-1:1];
    assign we0 = run ? wr_v : (ld_en & ~pl);
    assign we1 = run ? wr_v : (ld_en &  pl);
    assign wa0 = run ? (pw ? wjb : wja) : ld_addr[LOGP-1:1];
    assign wa1 = run ? (pw ? wja : wjb) : ld_addr[LOGP-1:1];
    assign d0  = run ? (pw ? wy : wx) : ld_data;
    assign d1  = run ? (pw ? wx : wy) : ld_data;
    assign rd_data = pr_q ? q1 : q0;

    always @(posedge clk) tw <= rom[twa_q];

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            run <= 0; last <= 0; drain <= 0; s <= 0; k <= 0; gap <= 0; done <= 0; vs <= 0;
        end else begin
            done <= 1'b0;
            if (start && !run) begin
                run <= 1; last <= 0; drain <= 0; s <= s_first; k <= 0; gap <= 0;
            end
            if (run) begin
                vs[0] <= issue;
                for (ii = 1; ii < PL; ii = ii + 1) vs[ii] <= vs[ii-1];
                dl_a[0] <= j_q;  dl_b[0] <= jh_q;
                for (ii = 1; ii < PL; ii = ii + 1) begin dl_a[ii] <= dl_a[ii-1]; dl_b[ii] <= dl_b[ii-1]; end
                if (bf_ov) begin wx <= {xr, xi}; wy <= {yr, yi}; end
                if (gap != 0) gap <= gap - 1;
                if (issue) begin
                    if (k == NB - 1) begin
                        k <= 0;
                        if (s_end) begin last <= 1; drain <= 1; end
                        else begin s <= inv ? s - 1 : s + 1; gap <= D; end
                    end else k <= k + 1;
                end
                if (drain && vs == 0 && !issue) begin run <= 0; drain <= 0; done <= 1; end
            end else vs <= 0;
        end
    end
endmodule
