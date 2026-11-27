// SamplerZ: fixed-point Falcon integer Gaussian sampler, sequential datapath with one shared multiplier.
// Bit-for-bit mirror of model.py.  mu: Q22.42 signed, isig = 1/sigma': Q0.64 unsigned.
// Randomness: one 137-bit word per rejection iteration {72-bit CDT word, 1 sign bit, 64-bit Bernoulli word},
// requested through rnd_req / rnd_valid (the PRNG, e.g. SHAKE-256, is outside this module).
module samplerz #(parameter [63:0] SIGMIN62 = 64'd5892967794330279211) (
    input  wire               clk,
    input  wire               rst,
    input  wire               start,
    input  wire signed [63:0] mu,
    input  wire        [63:0] isig,
    output wire               rnd_req,
    input  wire               rnd_valid,
    input  wire       [136:0] rnd,
    output reg                done,
    output reg  signed [31:0] sample
);
    localparam [71:0] T0 = 72'd3024686241123004913674;
    localparam [71:0] T1 = 72'd1564742784480091954057;
    localparam [71:0] T2 = 72'd636254429462080897542;
    localparam [71:0] T3 = 72'd199560484645026482922;
    localparam [71:0] T4 = 72'd47667343854657281909;
    localparam [71:0] T5 = 72'd8595902006365044068;
    localparam [71:0] T6 = 72'd1163297957344668393;
    localparam [71:0] T7 = 72'd117656387352093662;
    localparam [71:0] T8 = 72'd8867391802663980;
    localparam [71:0] T9 = 72'd496969357462636;
    localparam [71:0] T10 = 72'd20680885154302;
    localparam [71:0] T11 = 72'd638331848993;
    localparam [71:0] T12 = 72'd14602316185;
    localparam [71:0] T13 = 72'd247426748;
    localparam [71:0] T14 = 72'd3104126;
    localparam [71:0] T15 = 72'd28824;
    localparam [71:0] T16 = 72'd198;
    localparam [71:0] T17 = 72'd1;
    localparam [63:0] C0     = 64'd2782968946271683606;
    localparam [63:0] LN2    = 64'd49946518145322874;
    localparam [63:0] INVLN2 = 64'd6653256548922161246;

    // degree-12 Chebyshev coefficients of exp(-t) on [0, ln 2], Q1.62 signed, c[0] = highest degree
    function signed [63:0] coef(input [3:0] i);
        case (i)
        4'd0: coef = 64'sd6822431942;
        4'd1: coef = -64'sd110272142501;
        4'd2: coef = 64'sd1264936312875;
        4'd3: coef = -64'sd12704218773933;
        4'd4: coef = 64'sd114374961279448;
        4'd5: coef = -64'sd915016320376526;
        4'd6: coef = 64'sd6405119293969450;
        4'd7: coef = -64'sd38430716792376592;
        4'd8: coef = 64'sd192153584098310699;
        4'd9: coef = -64'sd768614336404393347;
        4'd10: coef = 64'sd2305843009213688562;
        4'd11: coef = -64'sd4611686018427387837;
        4'd12: coef = 64'sd4611686018427387904;
            default: coef = 64'sd0;
        endcase
    endfunction

    // shared multiplier, two register ranks (operands, product): result usable two cycles after the operands
    reg  signed [64:0]  opa, opb, ma, mb;
    reg  signed [129:0] mp;
    always @(posedge clk) begin
        ma <= opa; mb <= opb; mp <= ma * mb;
    end

    localparam [4:0] IDLE=0, PRE1=1, PRE2=2, RND=3, CDT=4, DIF=5, SQ=6, X1=7, X2=8, XS=9,
                     QM=10, RM=11, FIX=12, HOR=13, ACM=14, CMP=15;
    reg [4:0]  st;
    reg [1:0]  ph;                      // 0: operands presented, 1: wait, 2: product used
    reg signed [21:0] s_int;
    reg [41:0] r_frac;
    reg [63:0] isig_r, isig2, ccs;
    reg [71:0] u72;
    reg [63:0] u64;
    reg        b;
    reg [4:0]  z0;
    reg signed [6:0]  zz;
    reg signed [63:0] d;
    reg [63:0] d2, x1, x2, x;
    reg [7:0]  sq;
    reg signed [64:0] rr0;
    reg [63:0] rr;
    reg [5:0]  se;
    reg signed [63:0] y;
    reg [3:0]  k;
    reg [63:0] acc;

    assign rnd_req = (st == RND);
    wire [4:0] z0n = (u72 < T0) + (u72 < T1) + (u72 < T2) + (u72 < T3) + (u72 < T4) + (u72 < T5) + (u72 < T6) + (u72 < T7) + (u72 < T8) + (u72 < T9) + (u72 < T10) + (u72 < T11) + (u72 < T12) + (u72 < T13) + (u72 < T14) + (u72 < T15) + (u72 < T16) + (u72 < T17);
    wire [9:0] z0sq = z0 * z0;
    wire signed [129:0] sh62 = mp >>> 62;
    wire        [129:0] ush  = mp >> 62;
    wire        [63:0]  thr  = acc >> se;
    wire signed [63:0]  zz64 = zz;
    wire signed [63:0]  yc   = (y < 0) ? 64'sd0 : (y > 64'sd4611686018427387904) ? 64'sd4611686018427387904 : y;
    wire signed [64:0]  ln2s = {1'b0, LN2};
    wire        [64:0]  r62  = {3'b000, rr[55:0], 6'b000000};
    wire signed [8:0]   adj  = (rr0 < 0) ? $signed({1'b0, sq}) - 9'sd1 : (rr0 >= ln2s) ? $signed({1'b0, sq}) + 9'sd1 : $signed({1'b0, sq});

    always @(*) begin
        opa = 65'sd0; opb = 65'sd0;
        case (st)
            PRE1: begin opa = {1'b0, isig_r}; opb = {1'b0, isig_r}; end
            PRE2: begin opa = {1'b0, isig_r}; opb = {1'b0, SIGMIN62}; end
            SQ:   begin opa = {d[63], d};     opb = {d[63], d}; end
            X1:   begin opa = {1'b0, d2};     opb = {1'b0, isig2}; end
            X2:   begin opa = {55'd0, z0sq};  opb = {1'b0, C0}; end
            QM:   begin opa = {1'b0, x};      opb = {1'b0, INVLN2}; end
            RM:   begin opa = {57'd0, sq};    opb = {1'b0, LN2}; end
            HOR:  begin opa = r62;            opb = {y[63], y}; end
            ACM:  begin opa = {1'b0, ccs};    opb = {yc[63], yc}; end
            default: ;
        endcase
    end

    always @(posedge clk) begin
        done <= 1'b0;
        if (rst) begin st <= IDLE; ph <= 2'd0; end
        else case (st)
            IDLE: if (start) begin
                s_int <= mu[63:42]; r_frac <= mu[41:0]; isig_r <= isig; st <= PRE1; ph <= 2'd0;
            end
            PRE1, PRE2, SQ, X1, X2, QM, RM, HOR, ACM: begin
                if (ph != 2'd2) ph <= ph + 2'd1;
                else begin
                    ph <= 2'd0;
                    case (st)
                        PRE1: begin isig2 <= mp[127:64]; st <= PRE2; end
                        PRE2: begin ccs <= (|ush[129:64]) ? {64{1'b1}} : ush[63:0]; st <= RND; end
                        SQ:   begin d2 <= mp[105:42]; st <= X1; end
                        X1:   begin x1 <= mp[114:51]; st <= X2; end
                        X2:   begin x2 <= mp[71:8]; st <= XS; end
                        QM:   begin sq <= mp[125:118]; st <= RM; end
                        RM:   begin rr0 <= $signed({1'b0, x}) - $signed(mp[64:0]); st <= FIX; end
                        HOR:  begin
                            y <= coef(k) + sh62[63:0];
                            if (k == 4'd12) st <= ACM; else k <= k + 4'd1;
                        end
                        ACM:  begin acc <= (|ush[129:64]) ? {64{1'b1}} : ush[63:0]; st <= CMP; end
                        default: ;
                    endcase
                end
            end
            RND: if (rnd_valid) begin
                u72 <= rnd[136:65]; b <= rnd[64]; u64 <= rnd[63:0]; st <= CDT;
            end
            CDT: begin
                z0 <= z0n;
                zz <= b ? $signed({2'b00, z0n}) + 7'sd1 : -$signed({2'b00, z0n});
                st <= DIF;
            end
            DIF: begin d <= (zz64 <<< 42) - $signed({22'd0, r_frac}); st <= SQ; end
            XS:  begin x <= (x1 > x2) ? (x1 - x2) : 64'd0; st <= QM; end
            FIX: begin
                rr <= (rr0 < 0) ? (rr0[63:0] + LN2) : (rr0 >= ln2s) ? (rr0[63:0] - LN2) : rr0[63:0];
                se <= (adj > 9'sd63) ? 6'd63 : adj[5:0];
                y <= coef(4'd0); k <= 4'd1; st <= HOR;
            end
            CMP: begin
                if (u64 < thr) begin
                    sample <= $signed({{25{zz[6]}}, zz}) + $signed({{10{s_int[21]}}, s_int});
                    done <= 1'b1; st <= IDLE;
                end else st <= RND;
            end
            default: st <= IDLE;
        endcase
    end
endmodule
