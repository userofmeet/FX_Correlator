// fft64_r2sdf.v : 64-point radix-2 DIF FFT, pipelined R2SDF, 6 stages (delays 32/16/8/4/2/1)
// Input: one 8-bit complex sample per enabled clock. Output: bit-reversed order, full precision (W bits).
module fft64_r2sdf #(
    parameter W = 16
)(
    input  wire                clk,
    input  wire                rst_n,
    input  wire                ce,
    input  wire                in_sof,
    input  wire signed [7:0]   in_re,
    input  wire signed [7:0]   in_im,
    output wire                out_valid,
    output wire                out_sof,
    output wire signed [W-1:0] out_re,
    output wire signed [W-1:0] out_im
);
    wire signed [W-1:0] c_re [0:6];
    wire signed [W-1:0] c_im [0:6];
    wire                c_sof[0:6];
    wire                c_val[0:6];

    assign c_re[0]  = {{(W-8){in_re[7]}}, in_re};
    assign c_im[0]  = {{(W-8){in_im[7]}}, in_im};
    assign c_sof[0] = in_sof;
    assign c_val[0] = 1'b1;

    genvar s;
    generate
        for (s = 1; s <= 6; s = s + 1) begin : g_stage
            r2sdf_stage #(
                .W   (W),
                .LOGD(6 - s),
                .MODE((s <= 4) ? 0 : ((s == 5) ? 2 : 1))
            ) u_stage (
                .clk(clk), .rst_n(rst_n), .ce(ce),
                .in_sof(c_sof[s-1]),
                .in_re (c_re[s-1]),  .in_im(c_im[s-1]),
                .out_valid(c_val[s]), .out_sof(c_sof[s]),
                .out_re(c_re[s]),    .out_im(c_im[s])
            );
        end
    endgenerate

    assign out_valid = c_val[6];
    assign out_sof   = c_sof[6];
    assign out_re    = c_re[6];
    assign out_im    = c_im[6];
endmodule
