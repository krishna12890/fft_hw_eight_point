/* 
LUT of Twiddle factors for 8-point FFT in Q1.15 (16-bit signed) format.
W_8^k = cos(2*pi*k/8) - j*sin(2*pi*k/8). 
In Radix-2 DIF butterflies, only the entires for k = 0..3 (half circle) are going to be used for Real FFT computation. 
*/ 

module twiddle_rom_8_16 (
    input  wire [2:0] addr,
    output reg  signed [15:0] re,
    output reg  signed [15:0] im
);
    always @(*) begin
        case (addr)
            3'd0: begin re = 16'sd32767; im =  16'sd0;     end  // W^0= 1
            3'd1: begin re =  16'sd23170; im = -16'sd23170; end  // W^1= 0.7071 - j0.7071
            3'd2: begin re =  16'sd0; im = -16'sd32767; end  // W^2= -j
            3'd3: begin re = -16'sd23170; im = -16'sd23170; end  // W^3= -0.7071 - j0.7071
            3'd4: begin re = -16'sd32767; im =  16'sd0;     end  // W^4= -1
            3'd5: begin re = -16'sd23170; im =  16'sd23170; end  // W^5= -0.7071 + j0.7071
            3'd6: begin re = 16'sd0; im =  16'sd32767; end  // W^6= +j
            3'd7: begin re = 16'sd23170; im =  16'sd23170; end  // W^7= 0.7071 + j0.7071
            default: begin re = 16'sd0; im = 16'sd0; end
        endcase
    end
endmodule
