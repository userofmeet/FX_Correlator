// r2sdf_stage.v : one radix-2 DIF single-path-delay-feedback stage
//
//   LOGD : log2 of the feedback delay D (5,4,3,2,1,0 for stages 1..6)
//   MODE : 0 = general twiddle multiplier (3-cycle pipelined, stages 1-4)
//          2 = twiddle is 1 or -j  (stage 5, no multiplier)
//          1 = twiddle is 1        (stage 6, no multiplier)
//
// Per frame position fc (0..63):  bfly = fc[LOGD]
//   bfly = 0 : output the delay-line value, store the input
//   bfly = 1 : output old+in, store (old-in)*W   (W = twiddle[(fc mod D) << (5-LOGD)])
// The multiplier adds P = 3 cycles in the feedback path, so the delay line is
// only D-P long and the "store the input" path is delayed by P to line up.
// Through-latency of the stage = D + 1 (output register).
// ce freezes the whole stage (used to stall the pipeline when no input sample).
module r2sdf_stage #(
    parameter W    = 16,
    parameter LOGD = 5,
    parameter MODE = 0
)(
    input  wire                 clk,
    input  wire                 rst_n,
    input  wire                 ce,
    input  wire                 in_sof,        // first sample of a frame at this stage's input
    input  wire signed [W-1:0]  in_re,
    input  wire signed [W-1:0]  in_im,
    output reg                  out_valid,
    output reg                  out_sof,
    output reg  signed [W-1:0]  out_re,
    output reg  signed [W-1:0]  out_im
);
    localparam D = 1 << LOGD;
    localparam P = (MODE == 0) ? 3 : 0;
    localparam L = D - P;                       // delay-line registers
    localparam PW = W + 10;                     // product width (moved out of generate scope)

    // ---------------- frame position / control ----------------
    reg  [5:0] fc;
    reg        started;
    wire [5:0] fcur        = in_sof ? 6'd0 : fc;
    wire       started_cur = started | in_sof;
    wire       bfly        = fcur[LOGD];
    wire       hit         = started_cur & (fcur == D);   // first valid output sample

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            fc <= 6'd0;  started <= 1'b0;  out_valid <= 1'b0;  out_sof <= 1'b0;
        end else if (ce) begin
            fc        <= fcur + 6'd1;
            started   <= started_cur;
            out_sof   <= hit;
            out_valid <= out_valid | hit;
        end
    end

    // ---------------- delay line and butterfly ----------------
    reg  [2*W-1:0] sr [0:L-1];
    wire [2*W-1:0] old = sr[L-1];
    wire signed [W-1:0] old_re = old[2*W-1:W];
    wire signed [W-1:0] old_im = old[W-1:0];

    wire signed [W-1:0] sum_re = old_re + in_re;
    wire signed [W-1:0] sum_im = old_im + in_im;
    wire signed [W-1:0] dif_re = old_re - in_re;
    wire signed [W-1:0] dif_im = old_im - in_im;
    wire        [2*W-1:0] vin  = {in_re, in_im};

    wire [2*W-1:0] entry;                       // value written into the delay line

    generate
    if (MODE == 0) begin : g_mult
        wire [4:0] tidx = fcur[LOGD-1:0] << (5-LOGD);
        wire signed [9:0] wr, wi;
        twiddle_rom u_rom (.idx(tidx), .wr(wr), .wi(wi));

        reg signed [W-1:0]  a_re, a_im;                 // pipeline 1: difference + twiddle
        reg signed [9:0]    a_wr, a_wi;
        reg signed [PW-1:0] b_rr, b_ii, b_ri, b_ir;     // pipeline 2: four products
        reg signed [W-1:0]  c_re, c_im;                 // pipeline 3: add + round (>>8)
        reg [2*W-1:0]       v1, v2, v3;                 // "store the input" path, delayed by P
        reg                 f1, f2, f3;

        wire signed [PW:0] t_re = b_rr - b_ii + 27'sd128;
        wire signed [PW:0] t_im = b_ri + b_ir + 27'sd128;

        always @(posedge clk) if (ce) begin
            a_re <= dif_re;  a_im <= dif_im;  a_wr <= wr;  a_wi <= wi;
            b_rr <= a_re * a_wr;   b_ii <= a_im * a_wi;
            b_ri <= a_re * a_wi;   b_ir <= a_im * a_wr;
            c_re <= t_re[8 +: W];  c_im <= t_im[8 +: W];
            v1 <= vin;  v2 <= v1;  v3 <= v2;
            f1 <= bfly; f2 <= f1;  f3 <= f2;
        end
        assign entry = f3 ? {c_re, c_im} : v3;
    end else if (MODE == 2) begin : g_mj
        // W = 1 (fc[0]=0) or W = -j (fc[0]=1):  (a+jb)(-j) = b - ja
        assign entry = bfly ? (fcur[0] ? {dif_im, -dif_re} : {dif_re, dif_im}) : vin;
    end else begin : g_one
        assign entry = bfly ? {dif_re, dif_im} : vin;
    end
    endgenerate

    integer i;
    always @(posedge clk) if (ce) begin
        for (i = 1; i < L; i = i + 1) sr[i] <= sr[i-1];
        sr[0]  <= entry;
        out_re <= bfly ? sum_re : old_re;
        out_im <= bfly ? sum_im : old_im;
    end

    // simulation only: start from zero instead of X
    // synopsys translate_off
    integer k;
    initial begin
        for (k = 0; k < L; k = k + 1) sr[k] = 0;
        out_re = 0; out_im = 0;
    end
    // synopsys translate_on
endmodule
