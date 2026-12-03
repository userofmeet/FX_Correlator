// fx_correlator_top.v : 4-antenna FX correlator
//   4 x (64-pt radix-2 DIF R2SDF FFT) -> >>4 / 16-bit scaling -> 6 cross + 4 auto products per bin
//   -> accumulate NINT spectra -> read out 64 bins x 16 words, then clear and restart.
//
// Input : in_valid must be high for every sample of a run (1 sample/clk, all 4 antennas in lock step).
//         in_re/in_im = {A3,A2,A1,A0}, 8 bits signed each. Samples 0,64,128.. are frame starts.
// Output: out_valid / out_bin (natural order) / out_word / out_data (ACC_W signed), 1024 words per integration
//         word 2p   = Re(sum Xi*conj(Xj)) , word 2p+1 = Im(...) for pair p = (0,1),(0,2),(0,3),(1,2),(1,3),(2,3)
//         word 12+a = sum |Xa|^2  (auto power of antenna a)
module fx_correlator_top #(
    parameter N     = 64,
    parameter NINT  = 256,
    parameter ACC_W = 28,
    parameter W     = 16,        // FFT internal / output width
    parameter OUT_SH= 4
)(
    input  wire                     clk,
    input  wire                     rst_n,
    input  wire                     in_valid,
    input  wire [31:0]              in_re,
    input  wire [31:0]              in_im,
    output reg                      out_valid,
    output reg  [5:0]               out_bin,
    output reg  [3:0]               out_word,
    output reg  signed [ACC_W-1:0]  out_data,
    output reg                      int_done,
    output wire                     busy
);
    localparam NA = 4;
    localparam NP = 6;
    localparam NW = 2*NP + NA;   // 16 accumulator words per bin

    function integer pair_i(input integer p);
        begin case (p) 0,1,2: pair_i = 0; 3,4: pair_i = 1; default: pair_i = 2; endcase end
    endfunction
    function integer pair_j(input integer p);
        begin case (p) 0: pair_j = 1; 1: pair_j = 2; 3: pair_j = 2; default: pair_j = 3; endcase end
    endfunction
    function [5:0] bitrev6(input [5:0] x);
        bitrev6 = {x[0], x[1], x[2], x[3], x[4], x[5]};
    endfunction
    // (x + 2^(sh-1)) >>> sh, saturated to +/-(2^(w-1)-1)   [same as MATLAB scale_out]
    function signed [W-1:0] scale_sat(input signed [W-1:0] x);
        reg signed [W:0] t, s, lim;
        begin
            t   = x;
            t   = t + (1 << (OUT_SH-1));
            s   = t >>> OUT_SH;
            lim = (1 << (W-1)) - 1;
            if (s > lim)       scale_sat = lim;
            else if (s < -lim) scale_sat = -lim;
            else               scale_sat = s;
        end
    endfunction

    // ---------------- input frame counter ----------------
    reg [5:0] scnt;
    wire in_sof = (scnt == 6'd0);
    wire ce     = in_valid;
    always @(posedge clk or negedge rst_n)
        if (!rst_n) scnt <= 6'd0; else if (ce) scnt <= scnt + 6'd1;

    // ---------------- four FFTs ----------------
    wire [W*NA-1:0] F_RE, F_IM;
    wire [NA-1:0]   F_VAL, F_SOF;
    genvar a, p, w;
    generate
        for (a = 0; a < NA; a = a + 1) begin : g_fft
            fft64_r2sdf #(.W(W)) u_fft (
                .clk(clk), .rst_n(rst_n), .ce(ce), .in_sof(in_sof),
                .in_re(in_re[8*a +: 8]), .in_im(in_im[8*a +: 8]),
                .out_valid(F_VAL[a]), .out_sof(F_SOF[a]),
                .out_re(F_RE[W*a +: W]), .out_im(F_IM[W*a +: W])
            );
        end
    endgenerate

    // FFT output index (bit-reversed bin number) of the sample currently at the FFT outputs
    wire       x_valid = F_VAL[0] & ce;
    reg  [5:0] idx_r;
    wire [5:0] idx     = F_SOF[0] ? 6'd0 : idx_r;
    always @(posedge clk or negedge rst_n)
        if (!rst_n) idx_r <= 6'd0; else if (x_valid) idx_r <= idx + 6'd1;

    // ---------------- control FSM ----------------
    localparam S_INIT = 3'd0, S_WAIT = 3'd1, S_ACC = 3'd2, S_DRAIN = 3'd3, S_PRE = 3'd4, S_RUN = 3'd5;
    reg [2:0] state;
    reg [5:0] icnt;       // clear counter after reset
    reg [8:0] spec;       // spectra accumulated so far
    reg [3:0] dcnt;       // pipeline drain counter
    reg [5:0] rbin;       // bin being read out
    reg [3:0] rw;         // word being read out

    wire first    = x_valid & (idx == 6'd0);
    wire last_bin = x_valid & (idx == 6'd63);
    wire take     = x_valid & ((state == S_ACC) | ((state == S_WAIT) & first));

    wire ro_state = (state == S_PRE) | (state == S_RUN);
    wire ro_load  = (state == S_PRE) | ((state == S_RUN) & (rw == 4'd15) & (rbin != 6'd63));
    wire [5:0] nbin = (state == S_PRE) ? 6'd0 : (rbin + 6'd1);

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            state <= S_INIT; icnt <= 6'd0; spec <= 9'd0; dcnt <= 4'd0; rbin <= 6'd0; rw <= 4'd0;
        end else begin
            case (state)
                S_INIT : begin icnt <= icnt + 6'd1; if (icnt == 6'd63) state <= S_WAIT; end
                S_WAIT : if (first) state <= S_ACC;
                S_ACC  : if (last_bin) begin
                             if (spec == NINT-1) begin spec <= 9'd0; dcnt <= 4'd0; state <= S_DRAIN; end
                             else spec <= spec + 9'd1;
                         end
                S_DRAIN: begin dcnt <= dcnt + 4'd1; if (dcnt == 4'd7) state <= S_PRE; end
                S_PRE  : begin rbin <= 6'd0; rw <= 4'd0; state <= S_RUN; end
                S_RUN  : begin
                             rw <= rw + 4'd1;
                             if (rw == 4'd15) begin
                                 if (rbin == 6'd63) begin rbin <= 6'd0; state <= S_WAIT; end
                                 else rbin <= rbin + 6'd1;
                             end
                         end
                default: state <= S_INIT;
            endcase
        end
    end
    assign busy = (state == S_DRAIN) | ro_state;

    // ---------------- E1: scale (>>4, 16-bit) ----------------
    wire [W*NA-1:0] XS_RE, XS_IM;
    reg        v1, v2, v3, v4;
    reg [5:0]  i1, i2, i3, i4;
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin v1 <= 1'b0; v2 <= 1'b0; v3 <= 1'b0; v4 <= 1'b0; end
        else begin v1 <= take; v2 <= v1; v3 <= v2; v4 <= v3; end
    end
    always @(posedge clk) begin i1 <= idx; i2 <= i1; i3 <= i2; i4 <= i3; end

    generate
        for (a = 0; a < NA; a = a + 1) begin : g_scale
            reg signed [W-1:0] r_re, r_im;
            always @(posedge clk) begin
                r_re <= scale_sat(F_RE[W*a +: W]);
                r_im <= scale_sat(F_IM[W*a +: W]);
            end
            assign XS_RE[W*a +: W] = r_re;
            assign XS_IM[W*a +: W] = r_im;
        end
    endgenerate

    // ---------------- E2/E3: products then sums ----------------
    // Products are kept to ACC_W bits: |X| <= 724 for 8-bit inputs, so |product| <= 2^19.
    wire [NW*ACC_W-1:0] S3;
    generate
        for (p = 0; p < NP; p = p + 1) begin : g_cross
            wire signed [W-1:0] ar = XS_RE[W*pair_i(p) +: W];
	    wire signed [W-1:0] ai = XS_IM[W*pair_i(p) +: W];
	    wire signed [W-1:0] br = XS_RE[W*pair_j(p) +: W];
	    wire signed [W-1:0] bi = XS_IM[W*pair_j(p) +: W];
            reg signed [ACC_W-1:0] m_rr, m_ii, m_ir, m_ri, s_re, s_im;
            always @(posedge clk) begin
                m_rr <= ar * br;   m_ii <= ai * bi;        // Xi * conj(Xj)
                m_ir <= ai * br;   m_ri <= ar * bi;
                s_re <= m_rr + m_ii;                       // ar*br + ai*bi
                s_im <= m_ir - m_ri;                       // ai*br - ar*bi
            end
            assign S3[(2*p)   * ACC_W +: ACC_W] = s_re;
            assign S3[(2*p+1) * ACC_W +: ACC_W] = s_im;
        end
        for (a = 0; a < NA; a = a + 1) begin : g_auto
            wire signed [W-1:0] ar = XS_RE[W*a +: W];
            wire signed [W-1:0] ai = XS_IM[W*a +: W];
            reg signed [ACC_W-1:0] m_r, m_i, s_a;
            always @(posedge clk) begin
                m_r <= ar * ar;  m_i <= ai * ai;
                s_a <= m_r + m_i;
            end
            assign S3[(2*NP + a) * ACC_W +: ACC_W] = s_a;
        end
    endgenerate

    // ---------------- E4/E5: accumulator memories (one 64-deep array per word) ----------------
    wire [NW*ACC_W-1:0] RD;
    wire [5:0] raddr = ro_state ? bitrev6(nbin) : i3;
    wire [5:0] caddr = (state == S_INIT) ? icnt : bitrev6(nbin);
    wire       rd_en  = ~ro_state | ro_load;
    wire       we_clr = (state == S_INIT) | ro_load;
    wire       we_acc = v4;

    generate
        for (w = 0; w < NW; w = w + 1) begin : g_mem
            reg [ACC_W-1:0] mem [0:N-1];
            reg [ACC_W-1:0] rd, s4;
            always @(posedge clk) begin
                if (rd_en) rd <= mem[raddr];                   // E4: read (parallel read-and-clear at readout)
                s4 <= S3[w*ACC_W +: ACC_W];
                if (we_acc)       mem[i4]    <= rd + s4;       // E5: accumulate
                else if (we_clr)  mem[caddr] <= {ACC_W{1'b0}};
            end
            assign RD[w*ACC_W +: ACC_W] = rd;
        end
    endgenerate

    // ---------------- readout ----------------
    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin out_valid <= 1'b0; int_done <= 1'b0; end
        else begin
            out_valid <= (state == S_RUN);
            int_done  <= (state == S_RUN) & (rw == 4'd15) & (rbin == 6'd63);
        end
    end
    always @(posedge clk) begin
        out_bin  <= rbin;
        out_word <= rw;
        out_data <= RD[rw*ACC_W +: ACC_W];
    end
endmodule
