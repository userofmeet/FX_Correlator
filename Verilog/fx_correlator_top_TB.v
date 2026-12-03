// tb_fx_correlator.v : feeds MATLAB-generated stimulus, compares all 1024 accumulator words with golden.hex
`timescale 1ns/1ps
module tb_fx_correlator;
    localparam N = 64, NINT = 256, NW = 16, ACC_W = 28;
    localparam NSAMP = N*NINT;
    integer fd, kk;
    reg clk = 1'b0, rst_n = 1'b0;
    always #2 clk = ~clk;                      // 4 ns period = 250 MHz

    reg         in_valid = 1'b0;
    reg  [31:0] in_re = 0, in_im = 0;
    wire        out_valid, int_done, busy;
    wire [5:0]  out_bin;
    wire [3:0]  out_word;
    wire signed [ACC_W-1:0] out_data;

    fx_correlator_top #(.N(N), .NINT(NINT), .ACC_W(ACC_W)) dut (
        .clk(clk), .rst_n(rst_n), .in_valid(in_valid), .in_re(in_re), .in_im(in_im),
        .out_valid(out_valid), .out_bin(out_bin), .out_word(out_word),
        .out_data(out_data), .int_done(int_done), .busy(busy));

    reg [31:0] stim_re [0:NSAMP-1];
    reg [31:0] stim_im [0:NSAMP-1];
    reg [31:0] gold    [0:N*NW-1];
    reg signed [31:0] got [0:N*NW-1];
    integer si = 0, nout = 0, nerr = 0, k;
    integer cyc = 0;

    reg go = 1'b0;
    initial begin
        $readmemh("hex_files/stim_re.hex", stim_re);
        $readmemh("hex_files/stim_im.hex", stim_im);
        $readmemh("hex_files/golden.hex",  gold);
        repeat (5) @(negedge clk);
        rst_n = 1'b1;
        repeat (2) @(negedge clk);
        go = 1'b1;                              // changes away from the active clock edge: no race
    end

    // stream the stimulus (one sample per clock), then zeros so the last spectra flush out of the pipeline
    always @(posedge clk) begin
        
        if (!go) in_valid <= 1'b0;
        else begin
            in_valid <= 1'b1;
            if (si < NSAMP) begin in_re <= stim_re[si]; in_im <= stim_im[si]; end
            else            begin in_re <= 32'd0;       in_im <= 32'd0;       end
            si <= si + 1;
        end
    end

    always @(posedge clk) if (out_valid) begin
        got[out_bin*NW + out_word] <= out_data;     // sign-extends to 32 bit
        nout <= nout + 1;
    end

    always @(posedge clk) begin
        cyc <= cyc + 1;
        if (int_done) begin
            #1;
            for (k = 0; k < N*NW; k = k + 1)
                if (got[k] !== $signed(gold[k])) begin
                    nerr = nerr + 1;
                    if (nerr <= 20)
                        $display("MISMATCH bin %0d word %0d : got %0d expected %0d",
                                 k/NW, k%NW, got[k], $signed(gold[k]));
                end
            $display("words read: %0d, mismatches: %0d, cycles: %0d", nout, nerr, cyc);
            if (nerr == 0 && nout == N*NW) $display("*** PASS: RTL matches MATLAB model ***");
            else                              $display("*** FAIL ***");
            fd = $fopen("hex_files/rtl_out.txt", "w");
	    for (kk = 0; kk < N*NW; kk = kk + 1)
	        $fdisplay(fd, "%0d %0d %0d", kk/NW, kk%NW, got[kk]);
	        $fclose(fd);
            $finish;
        end
        if (cyc > (NSAMP + 20*N + 4000)) begin
            $display("*** FAIL: timeout, no int_done ***");
            $finish;
        end
    end
initial begin
    $dumpfile("wave.vcd");
    $dumpvars(0, tb_fx_correlator);
end

    // ---- direct FFT check: frame 1, all 4 antennas, compared at the FFT outputs ----
    reg [31:0] fgold [0:255];
    integer fcnt = 0, ferr = 0, fa;
    initial $readmemh("hex_files/fft_gold.hex", fgold);
    always @(posedge clk) if (dut.x_valid && fcnt < 64) begin
        for (fa = 0; fa < 4; fa = fa + 1)
            if ({dut.F_RE[16*fa +: 16], dut.F_IM[16*fa +: 16]} !== fgold[fa*64 + dut.idx])
                ferr = ferr + 1;
        fcnt = fcnt + 1;
        if (fcnt == 64)
            $display("FFT check (frame 1, 4 antennas, 256 values): mismatches = %0d  %s",
                     ferr, (ferr == 0) ? "PASS" : "FAIL");
    end
endmodule
