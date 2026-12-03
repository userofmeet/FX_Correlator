// twiddle_rom.v : W^k = exp(-j*2*pi*k/64), k = 0..31, Q2.8 (x256), rounded like MATLAB round()
module twiddle_rom (
    input  wire [4:0]        idx,
    output reg  signed [9:0] wr,   // cos
    output reg  signed [9:0] wi    // -sin
);
    always @* begin
        case (idx)
            5'd0 : begin wr =  256; wi =    0; end
            5'd1 : begin wr =  255; wi =  -25; end
            5'd2 : begin wr =  251; wi =  -50; end
            5'd3 : begin wr =  245; wi =  -74; end
            5'd4 : begin wr =  237; wi =  -98; end
            5'd5 : begin wr =  226; wi = -121; end
            5'd6 : begin wr =  213; wi = -142; end
            5'd7 : begin wr =  198; wi = -162; end
            5'd8 : begin wr =  181; wi = -181; end
            5'd9 : begin wr =  162; wi = -198; end
            5'd10: begin wr =  142; wi = -213; end
            5'd11: begin wr =  121; wi = -226; end
            5'd12: begin wr =   98; wi = -237; end
            5'd13: begin wr =   74; wi = -245; end
            5'd14: begin wr =   50; wi = -251; end
            5'd15: begin wr =   25; wi = -255; end
            5'd16: begin wr =    0; wi = -256; end
            5'd17: begin wr =  -25; wi = -255; end
            5'd18: begin wr =  -50; wi = -251; end
            5'd19: begin wr =  -74; wi = -245; end
            5'd20: begin wr =  -98; wi = -237; end
            5'd21: begin wr = -121; wi = -226; end
            5'd22: begin wr = -142; wi = -213; end
            5'd23: begin wr = -162; wi = -198; end
            5'd24: begin wr = -181; wi = -181; end
            5'd25: begin wr = -198; wi = -162; end
            5'd26: begin wr = -213; wi = -142; end
            5'd27: begin wr = -226; wi = -121; end
            5'd28: begin wr = -237; wi =  -98; end
            5'd29: begin wr = -245; wi =  -74; end
            5'd30: begin wr = -251; wi =  -50; end
            default: begin wr = -255; wi = -25; end   // 31
        endcase
    end
endmodule
