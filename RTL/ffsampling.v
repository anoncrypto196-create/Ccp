// ffsampling.v -- Falcon ffSampling (Algorithm 11, FFT representation) as a sequential hardware module.
// It connects the stack-free cursor (ffs_cursor), the integer Gaussian sampler (samplerz) and one bidirectional
// butterfly (fxp_butterfly_ki) that performs the three vector operations of the algorithm:
//   splitfft : f0[u] = (f[2u]+f[2u+1])/2 ,  f1[u] = (f[2u]-f[2u+1])*conj(GM[h+u])/2        (inverse butterfly)
//   mergefft : f[2u] = f0[u]+GM[h+u]*f1[u] , f[2u+1] = f0[u]-GM[h+u]*f1[u]                  (forward butterfly)
//   t0' = t0 + (t1 - z1)*l10            : forward butterfly with A = t0, B = t1-z1, w = l10 (only X is used)
// h = number of complex points of the polynomial; for h = 1 (degree 2) split/merge only move the real and imaginary parts.
// Data words are {re,im} in Q22.42 (64 bits each); tree words l10 are {re,im} in Q2.62; a leaf word holds 1/sigma' (Q0.64) in its low half.
// Working memory: arrays T0, T1, Z0, Z1 per depth; depth d holds h_d = 2^(LOGN-1-d) complex points, the leaf depth LOGN one real value.
// Tree memory layout (see ffs_cursor): node (d,p) at d*N/2 + (p << (LOGN-1-d)), leaf p at (N/2)*LOGN + p, N = 2^LOGN.
// The twiddle ROM is the compact ROM of fft_core (entry 2^s-1+g = GM[2^(s+1)+g]); split/merge on h points use entry h/2-1+u.
// One operation at a time (no overlap, about 18 cycles per butterfly): this design is sized for area, not for speed.
module ffsampling #(
    parameter LOGN = 9,
    parameter [63:0] SIGMIN62 = 64'd5892967794330279211,
    parameter GMFILE = "gmc.hex"
)(
    input  wire                clk, rst_n, start,
    output reg                 done,
    output wire                busy,
    // load the target (kind 0 = t0, 1 = t1), 2^(LOGN-1) complex points each; only while idle
    input  wire                t_ld_en,
    input  wire                t_ld_kind,
    input  wire [LOGN-2:0]     t_ld_addr,
    input  wire [127:0]        t_ld_data,
    // load the tree memory; only while idle
    input  wire                tr_ld_en,
    input  wire [11:0]         tr_ld_addr,
    input  wire [127:0]        tr_ld_data,
    // read the result (kind 0 = z0, 1 = z1); the data appear one cycle after the address; only while idle
    input  wire                z_rd_kind,
    input  wire [LOGN-2:0]     z_rd_addr,
    output wire [127:0]        z_rd_data,
    // randomness for the sampler (137 bits per rejection iteration)
    output wire                rnd_req,
    input  wire                rnd_valid,
    input  wire [136:0]        rnd,
    output wire                ovf
);
    localparam NW   = 1 << LOGN;
    localparam TN   = (NW / 2) * LOGN + NW;
    localparam AW   = LOGN + 2;
    localparam NROM = (1 << (LOGN - 1)) - 1;

    // ------------------------------------------------------------ memories
    reg [127:0] wm [0:4*NW-1];
    reg [127:0] tm [0:TN-1];
    reg [127:0] rom [0:NROM-1];
    initial $readmemh(GMFILE, rom);
    reg [127:0] wq, tq, rq;
    wire [AW-1:0] wra, wwa; wire [127:0] wwd; wire wwe;
    wire [11:0] tra; wire [LOGN-2:0] roma;
    always @(posedge clk) begin if (wwe) wm[wwa] <= wwd; wq <= wm[wra]; end
    always @(posedge clk) begin if (tr_ld_en) tm[tr_ld_addr] <= tr_ld_data; tq <= tm[tra]; end
    always @(posedge clk) rq <= rom[roma];
    assign z_rd_data = wq;

    // address of word i of array `kind` (0 T0, 1 T1, 2 Z0, 3 Z1) at depth d
    function [AW-1:0] maddr(input [1:0] kind, input [4:0] d, input [LOGN:0] i);
        maddr = (kind * NW) + (NW - (NW >> d)) + i;
    endfunction

    // ------------------------------------------------------------ cursor
    wire dp_start, smp_start; wire [1:0] dp_op; reg dp_done, smp_done;
    wire [LOGN:0] idx; wire [3:0] depth; wire [15:0] node_addr, leaf_addr; wire cur_done;
    ffs_cursor #(.LOGN(LOGN)) cur (.clk(clk), .rst_n(rst_n), .start(start), .done(cur_done), .dp_start(dp_start), .dp_op(dp_op),
        .dp_done(dp_done), .smp_start(smp_start), .smp_done(smp_done), .idx(idx), .depth(depth), .node_addr(node_addr), .leaf_addr(leaf_addr));
    reg run;
    assign busy = run;
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin run <= 0; done <= 0; end
        else begin done <= 0; if (start && !run) run <= 1; if (cur_done) begin run <= 0; done <= 1; end end
    end

    // ------------------------------------------------------------ butterfly
    reg  inv_mode, fire, comb_sel, clr;
    reg  [127:0] ra_, rb_, rw_, rc_;                    // operands captured from the memories
    wire signed [64:0] d_re = $signed({rb_[127], rb_[127:64]}) - $signed({rc_[127], rc_[127:64]});
    wire signed [64:0] d_im = $signed({rb_[63],  rb_[63:0]})   - $signed({rc_[63],  rc_[63:0]});
    wire sub_ovf = (d_re[64] ^ d_re[63]) | (d_im[64] ^ d_im[63]);
    wire [127:0] b_op = comb_sel ? {d_re[63:0], d_im[63:0]} : rb_;
    wire bf_ov, bf_ovf; wire signed [63:0] xr, xi, yr, yi;
    fxp_butterfly_ki #(.W(64), .TF(62)) bf (.clk(clk), .rst_n(rst_n), .clr_ovf(clr), .in_valid(fire), .inv(inv_mode),
        .a_re(ra_[127:64]), .a_im(ra_[63:0]), .b_re(b_op[127:64]), .b_im(b_op[63:0]), .w_re(rw_[127:64]), .w_im(rw_[63:0]),
        .out_valid(bf_ov), .x_re(xr), .x_im(xi), .y_re(yr), .y_im(yi), .ovf(bf_ovf));
    reg sub_ovf_r;
    assign ovf = bf_ovf | sub_ovf_r;
    always @(posedge clk) begin
        clr <= start & ~run;
        if (start && !run) sub_ovf_r <= 0; else if (fire && comb_sel && sub_ovf) sub_ovf_r <= 1;
    end

    // ------------------------------------------------------------ vector-operation engine
    localparam [3:0] E_IDLE = 0, J_INIT = 1, E_R0 = 2, E_R1 = 3, E_R2 = 4, E_R3 = 5, E_FIRE = 6, E_WAIT = 7, E_W0 = 8, E_W1 = 9, E_FIN = 10;
    reg [3:0] es;
    reg [1:0] op, jn, jmode;                             // operation, job number, job kind (0 split, 1 merge, 2 combination)
    reg [3:0] dd; reg [15:0] nodea;
    reg [LOGN:0] e;                                      // element counter
    reg [127:0] xreg, yreg;
    wire [LOGN:0] hh   = NW >> (dd + 1);                 // complex points of the polynomial at depth dd
    wire [LOGN:0] hn   = (jmode == 2'd2) ? hh : (hh == 1) ? 1 : (hh >> 1);   // elements of the job
    wire special = (hh == 1) && (jmode != 2'd2);
    wire last_el = (e == hn - 1);
    wire last_job = (op == 2'd1) ? (jn == 2'd2) : 1'b1 & (jn == 2'd0);
    wire [LOGN:0] e2 = {e[LOGN-1:0], 1'b0};
    wire [4:0] d5 = {1'b0, dd}, d6 = {1'b0, dd} + 5'd1;
    reg [AW-1:0] a0, a1, a2, w0, w1;
    always @(*) begin
        a0 = 0; a1 = 0; a2 = 0; w0 = 0; w1 = 0;
        case (jmode)
            2'd0: begin  // split: source T1[dd] (op 0) or T0[dd] (op 1); destinations T0[dd+1], T1[dd+1]
                a0 = maddr((op == 2'd0) ? 2'd1 : 2'd0, d5, e2); a1 = maddr((op == 2'd0) ? 2'd1 : 2'd0, d5, e2 + 1);
                w0 = maddr(2'd0, d6, e); w1 = maddr(2'd1, d6, e);
            end
            2'd1: begin  // merge: Z0[dd+1], Z1[dd+1] -> Z1[dd] (op 1) or Z0[dd] (op 2)
                a0 = maddr(2'd2, d6, e); a1 = maddr(2'd3, d6, e);
                w0 = maddr((op == 2'd1) ? 2'd3 : 2'd2, d5, e2); w1 = maddr((op == 2'd1) ? 2'd3 : 2'd2, d5, e2 + 1);
            end
            default: begin  // t0' = t0 + (t1 - z1) l10, in place in T0[dd]
                a0 = maddr(2'd0, d5, e); a1 = maddr(2'd1, d5, e); a2 = maddr(2'd3, d5, e); w0 = a0;
            end
        endcase
    end

    // ------------------------------------------------------------ leaf wrapper : two samples with the same sigma
    localparam [3:0] L_IDLE = 0, L_R0 = 1, L_R1 = 2, L_R2 = 3, L_C0 = 4, L_W0 = 5, L_C1 = 6, L_W1 = 7, L_WR0 = 8, L_WR1 = 9, L_DONE = 10;
    reg [3:0] ls; reg [63:0] mu0, mu1, isg; reg signed [31:0] zs0, zs1;
    reg smp_go; wire smp_dn; wire signed [31:0] smp_z;
    wire [63:0] smp_mu = (ls == L_W0) ? mu0 : mu1;   // smp_go is high while ls is L_W0 (first call) or L_W1 (second call)
    samplerz #(.SIGMIN62(SIGMIN62)) sam (.clk(clk), .rst(~rst_n), .start(smp_go), .mu(smp_mu), .isig(isg), .rnd_req(rnd_req),
        .rnd_valid(rnd_valid), .rnd(rnd), .done(smp_dn), .sample(smp_z));
    wire signed [63:0] zs0x = zs0, zs1x = zs1;

    // ------------------------------------------------------------ memory port arbitration
    wire eng_act = (es != E_IDLE), leaf_act = (ls != L_IDLE);
    wire [AW-1:0] eng_ra  = (es == E_R0) ? a0 : (es == E_R1) ? a1 : a2;
    wire [AW-1:0] leaf_ra = (ls == L_R0) ? maddr(2'd0, LOGN[4:0], 0) : maddr(2'd1, LOGN[4:0], 0);
    wire [AW-1:0] ext_ra  = maddr(2'd2 + {1'b0, z_rd_kind}, 5'd0, z_rd_addr);
    assign wra  = eng_act ? eng_ra : leaf_act ? leaf_ra : ext_ra;
    assign roma = (hh >> 1) - 1 + e;
    wire [11:0] e12 = e;
    assign tra  = leaf_act ? leaf_addr[11:0] : (nodea[11:0] + e12);
    wire eng_we  = (es == E_W0) | (es == E_W1);
    wire leaf_we = (ls == L_WR0) | (ls == L_WR1);
    assign wwe = eng_we | leaf_we | (t_ld_en & ~run);
    assign wwa = eng_we ? ((es == E_W0) ? w0 : w1) :
                 leaf_we ? ((ls == L_WR0) ? maddr(2'd2, LOGN[4:0], 0) : maddr(2'd3, LOGN[4:0], 0)) :
                 maddr({1'b0, t_ld_kind}, 5'd0, t_ld_addr);
    assign wwd = eng_we ? ((es == E_W0) ? xreg : yreg) :
                 leaf_we ? ((ls == L_WR0) ? {zs0x <<< 42, 64'd0} : {zs1x <<< 42, 64'd0}) : t_ld_data;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            es <= E_IDLE; ls <= L_IDLE; dp_done <= 0; smp_done <= 0; fire <= 0; smp_go <= 0; comb_sel <= 0; inv_mode <= 0;
        end else begin
            dp_done <= 0; smp_done <= 0; fire <= 0; smp_go <= 0;
            // ---------------- leaf wrapper
            case (ls)
                L_IDLE: if (smp_start) ls <= L_R0;
                L_R0:   ls <= L_R1;                                     // T0 leaf address and tree address presented
                L_R1:   begin mu0 <= wq[127:64]; isg <= tq[63:0]; ls <= L_R2; end   // T1 leaf address presented
                L_R2:   begin mu1 <= wq[127:64]; ls <= L_C0; end
                L_C0:   begin smp_go <= 1'b1; ls <= L_W0; end
                L_W0:   if (smp_dn) begin zs0 <= smp_z; ls <= L_C1; end
                L_C1:   begin smp_go <= 1'b1; ls <= L_W1; end
                L_W1:   if (smp_dn) begin zs1 <= smp_z; ls <= L_WR0; end
                L_WR0:  ls <= L_WR1;
                L_WR1:  ls <= L_DONE;
                L_DONE: begin smp_done <= 1'b1; ls <= L_IDLE; end
                default: ls <= L_IDLE;
            endcase
            // ---------------- vector operations
            case (es)
                E_IDLE: if (dp_start) begin dd <= depth; nodea <= node_addr; op <= dp_op; jn <= 2'd0; es <= J_INIT; end
                J_INIT: begin
                    case (op)
                        2'd1:    jmode <= (jn == 2'd0) ? 2'd1 : (jn == 2'd1) ? 2'd2 : 2'd0;
                        2'd2:    jmode <= 2'd1;
                        default: jmode <= 2'd0;
                    endcase
                    inv_mode <= (op == 2'd0) || ((op == 2'd1) && (jn == 2'd2));
                    comb_sel <= (op == 2'd1) && (jn == 2'd1);
                    e <= 0; es <= E_R0;
                end
                E_R0: es <= E_R1;
                E_R1: begin ra_ <= wq; rw_ <= (jmode == 2'd2) ? tq : rq; es <= E_R2; end
                E_R2: begin rb_ <= wq; es <= E_R3; end
                E_R3: begin
                    rc_ <= wq;
                    if (special) begin
                        if (jmode == 2'd0) begin xreg <= {ra_[127:64], 64'd0}; yreg <= {ra_[63:0], 64'd0}; end
                        else               xreg <= {ra_[127:64], rb_[127:64]};
                        es <= E_W0;
                    end else es <= E_FIRE;
                end
                E_FIRE: begin fire <= 1'b1; es <= E_WAIT; end
                E_WAIT: if (bf_ov) begin xreg <= {xr, xi}; yreg <= {yr, yi}; es <= E_W0; end
                E_W0, E_W1: begin
                    if ((es == E_W0) && (jmode == 2'd0)) es <= E_W1;     // split writes two words
                    else if ((es == E_W0) && (jmode == 2'd1) && !special) es <= E_W1;   // merge writes two words
                    else begin
                        if (!last_el) begin e <= e + 1; es <= E_R0; end
                        else if (last_job) es <= E_FIN;
                        else begin jn <= jn + 2'd1; es <= J_INIT; end
                    end
                end
                E_FIN: begin dp_done <= 1'b1; es <= E_IDLE; end
                default: es <= E_IDLE;
            endcase
        end
    end
endmodule
