// ffs_cursor.v -- stack-free traversal controller of the Falcon tree for ffSampling.
// cursor = (depth, idx), heap numbering (root = 1, children 2i and 2i+1), leaves at depth LOGN.
// Right child first.  At a node: SPLIT_R (split t1, descend right); when the right child returns (idx[0] = 1): COMB_L
// (merge z1, t0' = t0 + (t1 - z1)*L, split t0', descend left); when the left child returns (idx[0] = 0): MERGE (merge z0),
// the node is finished.  A leaf issues one request to the sampler (two samples).  No control stack: the parent is idx >> 1.
// BRAM layout: level l occupies [l*N/2, (l+1)*N/2); node of rank p = idx - 2^l is at offset p << (LOGN-1-l);
// the leaf sigma-values follow at (N/2)*LOGN + p.
module ffs_cursor #(
    parameter LOGN = 9,
    parameter AW   = 16
)(
    input  wire          clk, rst_n, start,
    output reg           done,
    // data-path handshake: dp_op = 0 SPLIT_R, 1 COMB_L, 2 MERGE ; the operation concerns the node (depth, idx)
    output reg           dp_start,
    output reg  [1:0]    dp_op,
    input  wire          dp_done,
    // sampler handshake (one request per leaf)
    output reg           smp_start,
    input  wire          smp_done,
    // cursor and BRAM addresses
    output reg  [LOGN:0] idx,
    output reg  [3:0]    depth,
    output wire [AW-1:0] node_addr,
    output wire [AW-1:0] leaf_addr
);
    localparam [3:0] IDLE = 0, ENTER = 1, WAIT_DESC = 2, LEAF = 3, RET = 4, COMB = 5, WAIT_COMB = 6, MERGE = 7, WAIT_MERGE = 8, DONE = 9;
    localparam [1:0] OP_SPLIT_R = 2'd0, OP_COMB_L = 2'd1, OP_MERGE = 2'd2;
    reg [3:0] st;
    // addr(l, p) = l * N/2 + (p << (LOGN-1-l)),  p = idx - 2^l ;  leaf: N/2 * LOGN + p, p = idx - N
    wire [LOGN:0] p_node = idx - ({{LOGN{1'b0}}, 1'b1} << depth);
    assign node_addr = (depth << (LOGN - 1)) + (p_node << (LOGN - 1 - depth));
    assign leaf_addr = (LOGN << (LOGN - 1)) + (idx - ({{LOGN{1'b0}}, 1'b1} << LOGN));

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            st <= IDLE; done <= 1'b0; dp_start <= 1'b0; dp_op <= 2'd0; smp_start <= 1'b0; idx <= 0; depth <= 0;
        end else begin
            done <= 1'b0; dp_start <= 1'b0; smp_start <= 1'b0;
            case (st)
                IDLE: if (start) begin idx <= 1; depth <= 4'd0; st <= ENTER; end
                ENTER: begin
                    if (depth == LOGN) begin smp_start <= 1'b1; st <= LEAF; end
                    else begin dp_start <= 1'b1; dp_op <= OP_SPLIT_R; st <= WAIT_DESC; end
                end
                WAIT_DESC: if (dp_done) begin idx <= {idx[LOGN-1:0], 1'b1}; depth <= depth + 4'd1; st <= ENTER; end   // right child
                LEAF: if (smp_done) st <= RET;
                RET: begin
                    if (depth == 0) st <= DONE;
                    else begin
                        idx <= idx >> 1; depth <= depth - 4'd1;
                        st <= idx[0] ? COMB : MERGE;          // came back from a right child: step 2 ; from a left child: step 3
                    end
                end
                COMB: begin dp_start <= 1'b1; dp_op <= OP_COMB_L; st <= WAIT_COMB; end
                WAIT_COMB: if (dp_done) begin idx <= {idx[LOGN-1:0], 1'b0}; depth <= depth + 4'd1; st <= ENTER; end   // left child
                MERGE: begin dp_start <= 1'b1; dp_op <= OP_MERGE; st <= WAIT_MERGE; end
                WAIT_MERGE: if (dp_done) st <= RET;
                DONE: begin done <= 1'b1; st <= IDLE; end
                default: st <= IDLE;
            endcase
        end
    end
endmodule
